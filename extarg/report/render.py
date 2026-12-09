"""报告渲染入口：读取既有 score/evidence/hits 产物并输出三类报告文件。"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from extarg.evidence import arg, domain, mge, mrg, synteny, taxonomy
from extarg.report import html as html_renderer
from extarg.report import schema
from extarg.report import svg as svg_renderer
from extarg.score import attribution

NA = "NA"

_REPORT_FILENAMES: dict[str, str] = {
    "result_json": "result.json",
    "neighborhood_svg": "neighborhood.svg",
    "report_html": "report.html",
}

_EVIDENCE_KINDS: tuple[str, ...] = (
    "arg_hits",
    "mge_hits",
    "mrg_hits",
    "tax_hits",
    "domain_hits",
)


class ReportRenderError(RuntimeError):
    """报告输入缺失或产物不可读时抛出。"""


def required_paths(run_dir: str | Path) -> dict[str, Path]:
    """返回渲染报告所需的全部输入路径，全部由 run_dir 推导。"""
    root = Path(run_dir)
    score_dir = root / "score"
    hits_dir = root / "hits"
    return {
        "features": score_dir / "features.json",
        "attribution": score_dir / "attribution_result.tsv",
        "confidence": score_dir / "confidence.json",
        "synteny_profile": root / "evidence" / "synteny_profile.tsv",
        "arg_hits": hits_dir / "arg_hits.tsv",
        "mge_hits": hits_dir / "mge_hits.tsv",
        "mrg_hits": hits_dir / "mrg_hits.tsv",
        "tax_hits": hits_dir / "tax_hits.tsv",
        "tax_profile": hits_dir / "tax_profile.tsv",
        "domain_hits": hits_dir / "domain_hits.tsv",
    }


def optional_hit_paths(run_dir: str | Path) -> dict[str, Path]:
    """返回可选 hits 输入路径，可能因 --no-domain/--no-tax 缺失。"""
    root = Path(run_dir)
    hits_dir = root / "hits"
    return {
        "tax_hits": hits_dir / "tax_hits.tsv",
        "tax_profile": hits_dir / "tax_profile.tsv",
        "domain_hits": hits_dir / "domain_hits.tsv",
    }


def report_paths(run_dir: str | Path) -> dict[str, Path]:
    """返回三类报告产物路径，全部由 run_dir 推导。"""
    report_dir = Path(run_dir) / "report"
    return {
        key: report_dir / filename for key, filename in _REPORT_FILENAMES.items()
    }


def validate_inputs(run_dir: str | Path) -> dict[str, Path]:
    """检查必需输入文件存在；tax/domain hits 为可选，缺失时不报错。"""
    paths = required_paths(run_dir)
    optional = set(optional_hit_paths(run_dir))
    missing = [
        str(path) for name, path in paths.items()
        if name not in optional and not path.is_file()
    ]
    if missing:
        raise ReportRenderError("报告输入缺失：" + "、".join(sorted(missing)))
    return paths


def report_outputs_valid(run_dir: str | Path) -> bool:
    """检查 report 三份产物均存在且非空，用于幂等跳过。"""
    paths = report_paths(run_dir)
    return all(path.is_file() and path.stat().st_size > 0 for path in paths.values())


def _read_json(path: Path) -> Any:
    """读取 JSON 输入，解析失败时给出明确路径。"""
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except Exception as exc:
        raise ReportRenderError(f"报告输入 JSON 解析失败：{path}：{exc}") from exc


def _load_inputs(paths: dict[str, Path]) -> dict[str, Any]:
    """加载 score/evidence/hits 输入；缺失的可选 hits 以空列表降级。"""
    try:
        return {
            "features": _read_json(paths["features"]),
            "confidence": _read_json(paths["confidence"]),
            "records": attribution.load_attribution_results(paths["attribution"]),
            "profiles": synteny.load_synteny_profiles(paths["synteny_profile"]),
            "arg_hits": arg.load_arg_hits(paths["arg_hits"]),
            "mge_hits": mge.load_mge_hits(paths["mge_hits"]),
            "mrg_hits": mrg.load_mrg_hits(paths["mrg_hits"]),
            "tax_hits": taxonomy.load_tax_hits(paths["tax_hits"]) if paths["tax_hits"].is_file() else [],
            "tax_profile": taxonomy.load_sample_tax_profile(paths["tax_profile"]) if paths["tax_profile"].is_file() else [],
            "domain_hits": domain.load_domain_hits(paths["domain_hits"]) if paths["domain_hits"].is_file() else [],
        }
    except ReportRenderError:
        raise
    except Exception as exc:
        raise ReportRenderError(f"报告输入读取失败：{exc}") from exc


def _format_optional(value: Any) -> str:
    """空值写 NA，布尔写小写 true/false，其他值保持字符串。"""
    if value is None:
        return NA
    if isinstance(value, bool):
        return "true" if value else "false"
    return str(value)


def _enum_value(value: Any) -> str:
    """读取枚举 value，普通值转为字符串。"""
    return str(getattr(value, "value", value))


def _locus_id(sample: str, contig_id: str) -> str:
    """生成稳定的 locus 标识；样本名为空时退回 contig_id。"""
    return f"{sample}:{contig_id}" if sample else contig_id


def _judgment_result(record: attribution.AttributionRecord) -> str:
    """把 score 字段拼成可读结论文本，不产生新判定。"""
    return "; ".join(
        (
            f"ARG={_format_optional(record.arg_family)}/{_format_optional(record.arg_allele)}",
            f"tax={_format_optional(record.tax_assignment)}",
            f"mge_linked={_format_optional(record.mge_linked)}",
            f"mrg_cooccur={_format_optional(record.mrg_cooccur)}",
        )
    )


def _key_evidence(
    record: attribution.AttributionRecord, feature: dict[str, Any]
) -> dict[str, Any]:
    """汇总 score 字段与 features.json 原始证据数量，不重新计算分数。"""
    raw_evidence = feature.get("raw_evidence") or {}
    summary: dict[str, Any] = {
        "evalue": _format_optional(record.evalue),
        "identity": _format_optional(record.identity),
        "coverage": _format_optional(record.coverage),
        "tax_confidence": _format_optional(record.tax_confidence),
        "mge_linked": _format_optional(record.mge_linked),
        "mrg_cooccur": _format_optional(record.mrg_cooccur),
        "synteny_score": _format_optional(record.synteny_score),
    }
    for kind in _EVIDENCE_KINDS:
        summary[f"{kind}_count"] = len(raw_evidence.get(kind) or [])
    return summary


def build_result_document(inputs: dict[str, Any]) -> dict[str, Any]:
    """把 score 三份产物整理为 result.json 文档，字段逐项对齐，不重算置信。"""
    confidence_summary = inputs["confidence"]
    features_payload = inputs["features"]
    sample = str(features_payload.get("sample") or "")
    if not sample and isinstance(confidence_summary.get("sample"), str):
        sample = confidence_summary["sample"]
    features_by_contig = {
        str(feature.get("contig_id", "")): feature
        for feature in features_payload.get("loci") or []
    }

    loci: list[dict[str, Any]] = []
    for record in inputs["records"]:
        feature = features_by_contig.get(record.contig_id, {})
        key_evidence = _key_evidence(record, feature)
        loci.append(
            {
                "locus_id": _locus_id(sample, record.contig_id),
                "contig_id": record.contig_id,
                "judgment_result": _judgment_result(record),
                "confidence": record.final_confidence,
                "key_evidence": key_evidence,
                "key_evidence_summary": [
                    f"ARG evalue={key_evidence['evalue']} identity={key_evidence['identity']} coverage={key_evidence['coverage']}",
                    f"tax={_format_optional(record.tax_assignment)} confidence={key_evidence['tax_confidence']}",
                    f"MGE linked={key_evidence['mge_linked']} MRG cooccur={key_evidence['mrg_cooccur']}",
                    f"synteny score={key_evidence['synteny_score']}",
                ],
                "score_fields": record.as_row(),
            }
        )
    return {
        "sample": sample,
        "locus_count": len(loci),
        "confidence_summary": confidence_summary,
        "sample_tax_profile": [
            profile.as_row() for profile in inputs.get("tax_profile") or []
        ],
        "loci": loci,
    }


def build_display_records(
    inputs: dict[str, Any], *, sample: str = ""
) -> tuple[list[schema.ScoreRecord], list[schema.ConfidenceRecord]]:
    """生成 HTML 表格展示记录；只复制 score 字段，不重新判定。"""
    confidence_summary = inputs["confidence"]
    effective_sample = str(sample or confidence_summary.get("sample") or "")
    summary_sample = confidence_summary.get("sample")
    sample_grade = str(
        summary_sample.get("grade", NA)
        if isinstance(summary_sample, dict)
        else NA
    )
    score_records: list[schema.ScoreRecord] = []
    confidence_records: list[schema.ConfidenceRecord] = []
    for record in inputs["records"]:
        score_records.append(
            schema.ScoreRecord(
                sample=effective_sample,
                contig_id=record.contig_id,
                gene_family=_format_optional(record.arg_family),
                species=_format_optional(record.tax_assignment),
                replicon=NA,
                mobility_class=_format_optional(record.mge_linked),
                raw_score=record.final_confidence,
            )
        )
        confidence_records.append(
            schema.ConfidenceRecord(
                sample=effective_sample,
                contig_id=_locus_id(effective_sample, record.contig_id),
                grade=sample_grade,
                value=record.final_confidence,
                basis="attribution_result.tsv:final_confidence",
            )
        )
    return score_records, confidence_records


def build_evidence_summary(inputs: dict[str, Any]) -> dict[str, Any]:
    """统计画像与命中数量，仅用于展示，不参与任何评分。"""
    hit_counts = {
        kind: len(inputs.get(kind) or ())
        for kind in _EVIDENCE_KINDS
    }
    profiles = [
        {
            "contig_id": profile.contig_id,
            "evidence_count": profile.evidence_count,
            "signal": _enum_value(profile.score.signal),
            "composite": profile.score.composite,
        }
        for profile in sorted(
            inputs["profiles"], key=lambda item: item.contig_id
        )
    ]
    return {
        "hit_counts": hit_counts,
        "profiles": profiles,
        "sample_tax_profile": [
            profile.as_row() for profile in inputs.get("tax_profile") or []
        ],
    }


def render_report(
    run_dir: str | Path, *, overwrite: bool = False
) -> dict[str, Path]:
    """渲染 result.json、neighborhood.svg 与 report.html 并返回输出路径。"""
    root = Path(run_dir)
    paths = report_paths(root)
    if not overwrite and report_outputs_valid(root):
        return paths

    validate_inputs(root)
    inputs = _load_inputs(required_paths(root))
    document = build_result_document(inputs)
    evidence_summary = build_evidence_summary(inputs)
    sample = str(document["sample"])
    score_records, confidence_records = build_display_records(inputs, sample=sample)

    result_path = paths["result_json"]
    result_path.parent.mkdir(parents=True, exist_ok=True)
    result_path.write_text(
        schema.to_json(document) + "\n", encoding="utf-8"
    )

    tracks = svg_renderer.build_tracks(
        inputs["arg_hits"],
        inputs["mge_hits"],
        inputs["mrg_hits"],
        inputs["domain_hits"],
        inputs["tax_hits"],
        inputs["profiles"],
    )
    svg_renderer.render_neighborhood_svg(
        tracks,
        paths["neighborhood_svg"],
        sample=sample,
        profiles=inputs["profiles"],
    )
    html_renderer.render_report_html(
        score_records,
        confidence_records,
        paths["neighborhood_svg"],
        paths["report_html"],
        sample=sample,
        evidence_summary=evidence_summary,
    )
    return paths


__all__ = [
    "NA",
    "ReportRenderError",
    "required_paths",
    "report_paths",
    "validate_inputs",
    "report_outputs_valid",
    "build_result_document",
    "build_display_records",
    "build_evidence_summary",
    "render_report",
]
