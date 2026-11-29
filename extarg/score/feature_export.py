"""ARG 位点证据特征导出与样本级置信汇总。"""

from __future__ import annotations

import json
from collections.abc import Sequence
from dataclasses import fields, is_dataclass
from enum import Enum
from pathlib import Path
from typing import Any

from extarg.common import journal
from extarg.score import attribution, confidence
from extarg.score.attribution import AttributionRecord, EvidenceBundle
from extarg.score.features import FeatureVector, ValidationRecord, extract_features

HIGH_CONFIDENCE_THRESHOLD = 0.7
MEDIUM_CONFIDENCE_THRESHOLD = 0.4


def _jsonable(value: Any) -> Any:
    """把数据类、枚举、集合与路径递归转为可 JSON 序列化对象。"""
    if value is None or isinstance(value, (str, int, float, bool)):
        return value
    if isinstance(value, Enum):
        return value.value
    if isinstance(value, Path):
        return str(value)
    if is_dataclass(value) and not isinstance(value, type):
        return {
            field.name: _jsonable(getattr(value, field.name))
            for field in fields(value)
        }
    if isinstance(value, dict):
        return {str(key): _jsonable(item) for key, item in value.items()}
    if isinstance(value, (set, frozenset)):
        return sorted((_jsonable(item) for item in value), key=str)
    if isinstance(value, (list, tuple)):
        return [_jsonable(item) for item in value]
    return str(value)


def _write_json(path: str | Path, payload: Any) -> None:
    """写出缩进稳定的 UTF-8 JSON 文件。"""
    destination = Path(path)
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text(
        json.dumps(payload, ensure_ascii=False, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )


def dump_features_json(
    bundles: Sequence[EvidenceBundle],
    records: Sequence[AttributionRecord],
    path: str | Path,
    *,
    sample: str = "",
    arg_panel: str | Path | Sequence[Any] | None = None,
    journal_path: str | Path | None = None,
) -> dict[str, Any]:
    """把每个 ARG 候选位点的原始证据、归一化信号与特征向量写入 features.json。"""
    records_by_contig = {record.contig_id: record for record in records}
    loci: list[dict[str, Any]] = []
    for bundle in sorted(bundles, key=lambda item: item.contig_id):
        record = records_by_contig.get(bundle.contig_id)
        if record is None:
            continue
        profile_feature = bundle.profile_feature
        arg_call = profile_feature.arg if profile_feature is not None else None
        feature_vector = extract_features(
            bundle,
            arg_call=arg_call,
            arg_panel=arg_panel,
            taxonomy_label=(
                record.tax_assignment if record.tax_assignment != attribution.NA else ""
            ),
        )
        loci.append(
            {
                "contig_id": bundle.contig_id,
                "sample": sample,
                "arg_family": record.arg_family,
                "arg_allele": record.arg_allele,
                "raw_evidence": {
                    "arg_hits": [_jsonable(hit) for hit in bundle.arg_hits],
                    "mge_hits": [_jsonable(hit) for hit in bundle.mge_hits],
                    "mrg_hits": [_jsonable(hit) for hit in bundle.mrg_hits],
                    "tax_hits": [_jsonable(hit) for hit in bundle.tax_hits],
                    "domain_hits": [_jsonable(hit) for hit in bundle.domain_hits],
                    "synteny_profile": _jsonable(bundle.synteny_profile),
                    "synteny_feature": (
                        _jsonable(profile_feature.synteny_feature)
                        if profile_feature is not None
                        else None
                    ),
                    "feature_bundle": (
                        _jsonable(profile_feature.feature)
                        if profile_feature is not None
                        else None
                    ),
                },
                "features": attribution.evidence_signals(bundle),
                "feature_vector": feature_vector.as_dict(),
                "final_confidence": record.final_confidence,
            }
        )

    payload: dict[str, Any] = {
        "sample": sample,
        "locus_count": len(loci),
        "loci": loci,
    }
    _write_json(path, payload)
    if journal_path is not None:
        log_path = str(journal_path)
        journal.log_start(log_path, "score", f"features:{sample}:start")
        journal.log_complete(
            log_path, "score", f"features:{sample}:loci={len(loci)}"
        )
    return payload


def _stats(values: Sequence[float]) -> dict[str, float | int]:
    """计算一组置信度的数量、均值、极值、高置信数量与等级。"""
    if not values:
        return {
            "count": 0,
            "mean": 0.0,
            "min": 0.0,
            "max": 0.0,
            "high_confidence_count": 0,
            "grade": "low",
        }
    mean = sum(values) / len(values)
    if mean >= HIGH_CONFIDENCE_THRESHOLD:
        grade = "high"
    elif mean >= MEDIUM_CONFIDENCE_THRESHOLD:
        grade = "medium"
    else:
        grade = "low"
    return {
        "count": len(values),
        "mean": round(mean, 6),
        "min": round(min(values), 6),
        "max": round(max(values), 6),
        "high_confidence_count": sum(
            1 for value in values if value >= HIGH_CONFIDENCE_THRESHOLD
        ),
        "grade": grade,
    }


def compute_confidence_summary(
    records: Sequence[AttributionRecord],
    path: str | Path,
    *,
    sample: str = "",
    bundles: Sequence[EvidenceBundle] | None = None,
    validation_records: Sequence[ValidationRecord] | None = None,
    arg_panel: str | Path | Sequence[Any] | None = None,
    use_sklearn: bool = True,
    journal_path: str | Path | None = None,
) -> dict[str, Any]:
    """汇总原始置信统计并追加验证集校准后的置信数值与分级。"""
    values = [record.final_confidence for record in records]
    by_contig: dict[str, list[float]] = {}
    for record in records:
        by_contig.setdefault(record.contig_id, []).append(record.final_confidence)

    bundles_by_contig = {bundle.contig_id: bundle for bundle in bundles or ()}
    calibration_table = confidence.build_calibration_table(validation_records or ())
    calibrated_values: list[float] = []
    calibrated_loci: list[dict[str, Any]] = []
    backends: set[str] = set()
    for record in records:
        bundle = bundles_by_contig.get(record.contig_id)
        if bundle is None:
            vector = FeatureVector()
        else:
            arg_call = bundle.profile_feature.arg if bundle.profile_feature is not None else None
            vector = extract_features(
                bundle,
                arg_call=arg_call,
                arg_panel=arg_panel,
                taxonomy_label=(
                    record.tax_assignment if record.tax_assignment != attribution.NA else ""
                ),
            )
        grade = confidence.calibrate_confidence(
            record.final_confidence,
            vector,
            calibration_table,
            validation_records=validation_records,
            use_sklearn=use_sklearn,
        )
        calibrated_values.append(grade.value)
        backends.add(grade.backend)
        calibrated_loci.append(
            {
                "contig_id": record.contig_id,
                "calibrated_confidence": grade.value,
                "confidence_tier": grade.tier,
                "basis": grade.basis,
                "backend": grade.backend,
            }
        )

    backend = "heuristic"
    if "sklearn" in backends:
        backend = "sklearn"
    elif "pure_python" in backends:
        backend = "pure_python"

    summary: dict[str, Any] = {
        "sample": sample,
        "thresholds": {
            "high": HIGH_CONFIDENCE_THRESHOLD,
            "medium": MEDIUM_CONFIDENCE_THRESHOLD,
        },
        "locus": _stats(values),
        "contig": _stats([max(group) for group in by_contig.values()]),
        "sample": _stats(values),
        "calibration": {
            "mode": "validation" if validation_records else "heuristic",
            "backend": backend,
            "validation_count": len(validation_records or ()),
            "thresholds": calibration_table,
            "locus": _stats(calibrated_values),
        },
        "calibrated_loci": calibrated_loci,
    }
    _write_json(path, summary)
    if journal_path is not None:
        journal.log_complete(
            str(journal_path),
            "score",
            f"confidence:{sample}:candidates={len(values)};high={summary['locus']['high_confidence_count']}",
        )
    return summary


__all__ = [
    "HIGH_CONFIDENCE_THRESHOLD",
    "MEDIUM_CONFIDENCE_THRESHOLD",
    "dump_features_json",
    "compute_confidence_summary",
]
