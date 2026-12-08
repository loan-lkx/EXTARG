"""report 渲染层：三类产物、幂等覆盖、缺失输入与端到端展示测试。"""

from __future__ import annotations

import json
from pathlib import Path
from xml.etree import ElementTree as ET

import pytest

from extarg.common import journal
from extarg.evidence import arg, domain, mge, mrg, synteny, taxonomy
from extarg.evidence.domain import DomainHit, DomainSource
from extarg.evidence.mge import MGEHit, MGEType
from extarg.evidence.mrg import MRGHit, MRGType
from extarg.evidence.synteny import SyntenyProfile, SyntenyScore, SyntenySignal
from extarg.evidence.taxonomy import TaxonCandidate
from extarg.report import (
    ReportRenderError,
    render_report,
    report_outputs_valid,
    required_paths,
)
from extarg.score import ATTRIBUTION_FIELDS, attribution, feature_export


def _write_inputs(tmp_path: Path) -> Path:
    """构造完整 score/evidence/hits 输入并返回 run_dir。"""
    run_dir = tmp_path / "S1"
    hits_dir = run_dir / "hits"
    hits_dir.mkdir(parents=True)
    arg_hits = [
        arg.ARGHit("c1", "bla", "blaA1", 1, 60, 1, 60, 0.95, 0.9, 1e-20)
    ]
    mge_hits = [MGEHit("c1", MGEType.IS, "IS1", 70, 120, "+", 0.9, 0.8)]
    mrg_hits = [MRGHit("c1", MRGType.EFFLUX, "e1", 130, 170, "-", 0.85, 0.7)]
    tax_hits = [TaxonCandidate("c1", "Acidithiobacillus sp.", "chromosome", 0.9)]
    domain_hits = [
        DomainHit(
            "c1", "PF00001", "ABC_transporter", DomainSource.PFAM, 10, 60, 1e-20, 90.0
        )
    ]
    profiles = [
        SyntenyProfile(
            contig_id="c1",
            mge=None,
            mrg=None,
            tax=None,
            domain=None,
            score=SyntenyScore(
                contig_id="c1",
                mge_score=0.8,
                mrg_score=0.7,
                tax_score=0.9,
                domain_score=0.8,
                composite=0.82,
                signal=SyntenySignal.STRONG,
            ),
        )
    ]
    arg.write_arg_hits(arg_hits, hits_dir / "arg_hits.tsv")
    mge.write_mge_hits(mge_hits, hits_dir / "mge_hits.tsv")
    mrg.write_mrg_hits(mrg_hits, hits_dir / "mrg_hits.tsv")
    taxonomy.write_tax_hits(tax_hits, hits_dir / "tax_hits.tsv")
    domain.write_domain_hits(domain_hits, hits_dir / "domain_hits.tsv")
    profile_path = run_dir / "evidence" / "synteny_profile.tsv"
    synteny.write_synteny_profiles(profiles, profile_path)

    bundles = attribution.merge_all_evidence(
        arg_hits, mge_hits, mrg_hits, tax_hits, domain_hits, profiles
    )
    records = attribution.assign_argin_locus(bundles)
    score_dir = run_dir / "score"
    score_dir.mkdir(parents=True)
    attribution.write_attribution_results(
        records, score_dir / "attribution_result.tsv"
    )
    feature_export.dump_features_json(
        bundles, records, score_dir / "features.json", sample="S1"
    )
    feature_export.compute_confidence_summary(
        records, score_dir / "confidence.json", sample="S1"
    )
    return run_dir


def test_render_report_writes_three_artifacts(tmp_path: Path) -> None:
    """完整输入应产出 JSON、可解析 SVG 与自包含 HTML。"""
    run_dir = _write_inputs(tmp_path)
    outputs = render_report(run_dir)

    assert set(outputs) == {"result_json", "neighborhood_svg", "report_html"}
    assert all(path.is_file() for path in outputs.values())
    assert report_outputs_valid(run_dir)

    document = json.loads(outputs["result_json"].read_text(encoding="utf-8"))
    assert document["sample"] == "S1"
    assert document["locus_count"] == 1
    locus = document["loci"][0]
    assert locus["locus_id"] == "S1:c1"
    assert tuple(locus["score_fields"]) == ATTRIBUTION_FIELDS
    assert all(
        key in locus["score_fields"]
        for key in (
            "mobility_level",
            "mobility_evidence",
            "replicon_type",
            "replicon_confidence",
        )
    )
    assert not any(key.startswith("_") for key in document)

    root = ET.parse(outputs["neighborhood_svg"]).getroot()
    assert root.tag.endswith("svg")
    svg_text = outputs["neighborhood_svg"].read_text(encoding="utf-8")
    assert all(
        category in svg_text for category in ("ARG locus", "MGE element", "MRG helper gene", "protein domain", "taxonomy marker")
    )

    html_text = outputs["report_html"].read_text(encoding="utf-8")
    assert "<style>" in html_text and "</html>" in html_text
    assert "attribution_result.tsv" in html_text
    assert "<svg" in html_text
    assert "PF00001" in html_text
    assert 'src="http' not in html_text and 'href="http' not in html_text


def test_render_report_copies_confidence_without_recomputation(tmp_path: Path) -> None:
    """result.json 中的置信度应逐项来自 score 产物。"""
    run_dir = _write_inputs(tmp_path)
    score_records = attribution.load_attribution_results(
        run_dir / "score" / "attribution_result.tsv"
    )
    outputs = render_report(run_dir)
    document = json.loads(outputs["result_json"].read_text(encoding="utf-8"))
    locus = document["loci"][0]
    assert locus["confidence"] == score_records[0].final_confidence
    assert locus["score_fields"]["final_confidence"] == score_records[0].final_confidence


def test_render_report_rejects_missing_inputs(tmp_path: Path) -> None:
    """缺少 score 产物时应明确报错，不能静默生成空报告。"""
    run_dir = tmp_path / "S1"
    run_dir.mkdir()
    with pytest.raises(ReportRenderError) as exc_info:
        render_report(run_dir)
    message = str(exc_info.value)
    assert ("??????" in message or "missing" in message.lower() or "ReportRenderError" in message)
    assert str(required_paths(run_dir)["features"]) in message
    assert not (run_dir / "report").exists()


def test_render_report_is_idempotent_and_overwritable(tmp_path: Path) -> None:
    """完整产物默认跳过，--overwrite 等价参数强制重渲染。"""
    run_dir = _write_inputs(tmp_path)
    outputs = render_report(run_dir)
    result_path = outputs["result_json"]
    result_path.write_text("SENTINEL\n", encoding="utf-8")

    render_report(run_dir)
    assert result_path.read_text(encoding="utf-8") == "SENTINEL\n"

    render_report(run_dir, overwrite=True)
    document = json.loads(result_path.read_text(encoding="utf-8"))
    assert document["locus_count"] == 1


def test_pipeline_report_step_logs_journal(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """pipeline report 步应调用渲染并记录 journal。"""
    from extarg import pipeline

    run_dir = _write_inputs(tmp_path)
    params = {"run_dir": run_dir, "journal": run_dir / "journal.tsv"}
    assert pipeline.dispatch_step("report", params) == "executed"
    assert journal.last_status(str(params["journal"]), "report") == journal.COMPLETED
    assert report_outputs_valid(run_dir)
