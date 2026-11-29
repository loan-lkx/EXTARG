"""score 证据融合、ARG 归属与置信导出的单元测试。"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from extarg.common import journal
from extarg.evidence import arg, domain, mge, mrg, synteny, taxonomy
from extarg.evidence.domain import DomainHit, DomainSource
from extarg.evidence.mge import MGEHit, MGEType
from extarg.evidence.mrg import MRGHit, MRGType
from extarg.evidence.synteny import SyntenyProfile, SyntenyScore, SyntenySignal
from extarg.evidence.taxonomy import TaxonCandidate
from extarg.score import (
    ATTRIBUTION_FIELDS,
    NA,
    assign_argin_locus,
    classify_mobility,
    compute_confidence_summary,
    decide_replicon,
    dump_features_json,
    evidence_signals,
    load_attribution_results,
    merge_all_evidence,
    write_attribution_results,
)


def _write_inputs(tmp_path: Path) -> dict[str, Path]:
    """构造五类 hits 与一份 evidence 画像。"""
    hits_dir = tmp_path / "hits"
    hits_dir.mkdir(parents=True)
    paths = {
        "arg": hits_dir / "arg_hits.tsv",
        "mge": hits_dir / "mge_hits.tsv",
        "mrg": hits_dir / "mrg_hits.tsv",
        "tax": hits_dir / "tax_hits.tsv",
        "domain": hits_dir / "domain_hits.tsv",
        "synteny": tmp_path / "evidence" / "synteny_profile.tsv",
    }
    arg.write_arg_hits(
        [arg.ARGHit("c1", "bla", "blaA1", 1, 60, 1, 60, 0.95, 0.9, 1e-20)],
        paths["arg"],
    )
    mge.write_mge_hits(
        [MGEHit("c1", MGEType.IS, "IS1", 70, 120, "+", 0.9, 0.8)],
        paths["mge"],
    )
    mrg.write_mrg_hits(
        [MRGHit("c1", MRGType.EFFLUX, "e1", 130, 170, "-", 0.85, 0.7)],
        paths["mrg"],
    )
    taxonomy.write_tax_hits(
        [TaxonCandidate("c1", "Acidithiobacillus sp.", "chromosome", 0.9)],
        paths["tax"],
    )
    domain.write_domain_hits(
        [
            DomainHit(
                "c1", "PF00001", "ABC_transporter", DomainSource.PFAM, 10, 60, 1e-20, 90.0
            )
        ],
        paths["domain"],
    )
    synteny.write_synteny_profiles(
        [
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
        ],
        paths["synteny"],
    )
    return paths


def _bundles_and_records(tmp_path: Path):
    """返回按标准输入构造的证据集合与归属记录。"""
    paths = _write_inputs(tmp_path)
    bundles = merge_all_evidence(
        paths["arg"],
        paths["mge"],
        paths["mrg"],
        paths["tax"],
        paths["domain"],
        paths["synteny"],
    )
    return bundles, assign_argin_locus(bundles)


def test_merge_all_evidence_aligns_old_and_new_synteny(tmp_path: Path) -> None:
    """新旧画像应通过适配器对齐，且保留 evidence 画像分数。"""
    bundles, records = _bundles_and_records(tmp_path)
    assert len(bundles) == 1
    bundle = bundles[0]
    assert bundle.contig_id == "c1"
    assert bundle.profile_feature is not None
    assert bundle.profile_feature.synteny_feature.colinearity == pytest.approx(0.82)
    assert len(records) == 1
    assert records[0].synteny_score == pytest.approx(0.82)


def test_assign_argin_locus_uses_all_evidence(tmp_path: Path) -> None:
    """归属记录应融合五类证据并钳位综合置信度。"""
    _, records = _bundles_and_records(tmp_path)
    record = records[0]
    assert record.arg_family == "bla"
    assert record.arg_allele == "blaA1"
    assert record.evalue == pytest.approx(1e-20)
    assert record.identity == pytest.approx(0.95)
    assert record.coverage == pytest.approx(0.9)
    assert record.tax_assignment == "Acidithiobacillus sp."
    assert record.tax_confidence == pytest.approx(0.9)
    assert record.mge_linked is True
    assert record.mrg_cooccur is True
    assert 0.0 <= record.final_confidence <= 1.0
    assert record.final_confidence > 0.7
    assert record.locus_span == "1-60"


def test_assign_argin_locus_skips_contigs_without_arg_hits(tmp_path: Path) -> None:
    """无 ARG 命中时不生成归属记录。"""
    hits_dir = tmp_path / "hits"
    hits_dir.mkdir(parents=True)
    arg.write_arg_hits([], hits_dir / "arg_hits.tsv")
    mge.write_mge_hits(
        [MGEHit("c9", MGEType.IS, "IS1", 1, 50, "+", 0.9, 0.8)],
        hits_dir / "mge_hits.tsv",
    )
    bundles = merge_all_evidence(
        hits_dir / "arg_hits.tsv", hits_dir / "mge_hits.tsv"
    )
    assert len(bundles) == 1
    assert assign_argin_locus(bundles) == []


def test_missing_tax_evidence_is_na(tmp_path: Path) -> None:
    """分类证据缺失时 tax 字段写 NA，不伪造分类结论。"""
    hits_dir = tmp_path / "hits"
    hits_dir.mkdir(parents=True)
    arg.write_arg_hits(
        [arg.ARGHit("c1", "bla", "blaA1", 1, 60, 1, 60, 0.9, 0.8, 1e-10)],
        hits_dir / "arg_hits.tsv",
    )
    taxonomy.write_tax_hits([], hits_dir / "tax_hits.tsv")
    bundles = merge_all_evidence(
        hits_dir / "arg_hits.tsv", tax_hits=hits_dir / "tax_hits.tsv"
    )
    records = assign_argin_locus(bundles)
    assert records[0].tax_assignment == NA
    assert records[0].tax_confidence is None


def test_confidence_signals_are_clamped(tmp_path: Path) -> None:
    """异常输入不得让 identity、coverage 或综合置信度越界。"""
    hits_dir = tmp_path / "hits"
    hits_dir.mkdir(parents=True)
    arg.write_arg_hits(
        [arg.ARGHit("c1", "bla", "blaA1", 1, 60, 1, 60, 1.5, 3.0, 1e-30)],
        hits_dir / "arg_hits.tsv",
    )
    bundles = merge_all_evidence(hits_dir / "arg_hits.tsv")
    records = assign_argin_locus(bundles)
    assert records[0].identity == 1.0
    assert records[0].coverage == 1.0
    assert 0.0 <= records[0].final_confidence <= 1.0
    assert evidence_signals(bundles[0])["arg"] <= 1.0


def test_attribution_tsv_round_trip(tmp_path: Path) -> None:
    """归属 TSV 字段顺序固定，NA、布尔与浮点可无损往返。"""
    _, records = _bundles_and_records(tmp_path)
    output = tmp_path / "attribution_result.tsv"
    write_attribution_results(records, output)
    header = output.read_text(encoding="utf-8").splitlines()[0].split("\t")
    assert tuple(header) == ATTRIBUTION_FIELDS
    loaded = load_attribution_results(output)
    assert loaded == records


def _arg_probe() -> arg.ARGHit:
    """构造用于邻域距离计算的 ARG 命中。"""
    return arg.ARGHit("c1", "bla", "blaA1", 100, 160, 1, 60, 0.95, 0.9, 1e-20)


def _synteny_profile(mge_score: float = 0.8, composite: float = 0.82) -> SyntenyProfile:
    """构造可控 MGE/综合分数的 synteny 画像。"""
    return SyntenyProfile(
        contig_id="c1",
        mge=None,
        mrg=None,
        tax=None,
        domain=None,
        score=SyntenyScore(
            contig_id="c1",
            mge_score=mge_score,
            mrg_score=0.7,
            tax_score=0.9,
            domain_score=0.8,
            composite=composite,
            signal=SyntenySignal.STRONG,
        ),
    )


def test_classify_mobility_levels_and_conflict() -> None:
    """移动性四档与冲突边界应按 MGE、结构域和邻域画像判定。"""
    near_mge = [MGEHit("c1", MGEType.IS, "IS1", 161, 220, "+", 0.9, 0.8)]
    mobile_domain = [
        DomainHit("c1", "PF01234", "transposase", DomainSource.PFAM, 165, 220, 1e-20, 90.0)
    ]
    high = classify_mobility(near_mge, mobile_domain, _synteny_profile(), arg_hit=_arg_probe())
    assert high.level == "high"
    assert "IS" in high.mge_types

    partial = [MGEHit("c1", MGEType.IS, "IS1", 161, 220, "+", 0.5, 0.4)]
    medium_partial = classify_mobility(partial, [], _synteny_profile(), arg_hit=_arg_probe())
    assert medium_partial.level == "medium"

    conflict = classify_mobility(
        near_mge, [], _synteny_profile(mge_score=0.1), arg_hit=_arg_probe()
    )
    assert conflict.level == "medium"
    assert "conflict" in conflict.evidence_summary

    remote = [MGEHit("c1", MGEType.IS, "IS1", 3000, 3050, "+", 0.9, 0.8)]
    assert classify_mobility(remote, [], _synteny_profile(), arg_hit=_arg_probe()).level == "low"
    assert classify_mobility([], [], _synteny_profile(), arg_hit=_arg_probe()).level == "fixed"


def test_decide_replicon_levels_and_conflict() -> None:
    """复制子三档应按分类标记、synteny 连续性与冲突判定。"""
    plasmid = [TaxonCandidate("c1", "Escherichia coli", "plasmid", 0.9)]
    assert decide_replicon(plasmid, _synteny_profile()).type == "plasmid"

    chromosome = [TaxonCandidate("c1", "Escherichia coli", "chromosome", 0.9)]
    chromosomal = decide_replicon(chromosome, _synteny_profile())
    assert chromosomal.type == "chromosome"
    assert chromosomal.confidence == pytest.approx(0.9)

    conflict = decide_replicon(plasmid + chromosome, _synteny_profile())
    assert conflict.type == "uncertain"
    assert "conflict" in conflict.marker_summary

    assert decide_replicon([], _synteny_profile()).type == "uncertain"
    broken = decide_replicon(chromosome, _synteny_profile(composite=0.2))
    assert broken.type == "uncertain"
    assert "synteny_not_contiguous" in broken.marker_summary


def test_assignment_exports_mobility_and_replicon_fields(tmp_path: Path) -> None:
    """归属记录应携带真实移动性与复制子判定字段。"""
    _, records = _bundles_and_records(tmp_path)
    record = records[0]
    assert record.mobility_level == "medium"
    assert "mge_types=IS" in record.mobility_evidence
    assert record.replicon_type == "chromosome"
    assert record.replicon_confidence == pytest.approx(0.9)
    assert all(field in record.as_row() for field in ATTRIBUTION_FIELDS)


def test_feature_export_writes_json_and_journal(tmp_path: Path) -> None:
    """features.json 应含原始证据，confidence.json 应含三级统计。"""
    bundle_records = _bundles_and_records(tmp_path)
    bundles, records = bundle_records
    log_path = tmp_path / "journal.tsv"
    features_path = tmp_path / "score" / "features.json"
    confidence_path = tmp_path / "score" / "confidence.json"
    payload = dump_features_json(
        bundles, records, features_path, sample="S1", journal_path=log_path
    )
    summary = compute_confidence_summary(
        records, confidence_path, sample="S1", journal_path=log_path
    )
    saved = json.loads(features_path.read_text(encoding="utf-8"))
    assert saved == payload
    assert saved["locus_count"] == 1
    assert saved["loci"][0]["raw_evidence"]["arg_hits"][0]["probe_id"] == "c1"
    assert set(saved["loci"][0]["features"]) >= {"arg", "marker", "mge", "mrg", "domain", "synteny"}
    assert saved["loci"][0]["feature_vector"]["arg_identity"] == pytest.approx(0.95)
    saved_summary = json.loads(confidence_path.read_text(encoding="utf-8"))
    assert saved_summary == summary
    assert summary["locus"]["high_confidence_count"] == 1
    assert set(summary) >= {"locus", "contig", "sample"}
    assert summary["calibration"]["mode"] == "heuristic"
    assert summary["calibrated_loci"][0]["confidence_tier"] in {"high", "medium", "low"}
    journal_text = log_path.read_text(encoding="utf-8")
    assert "features:S1:loci=1" in journal_text
    assert "confidence:S1:candidates=1;high=1" in journal_text


def test_fallback_synteny_profile_from_hits(tmp_path: Path) -> None:
    """无 evidence 画像时，score 内部适配器应从 hits 构造降级画像。"""
    hits_dir = tmp_path / "hits"
    hits_dir.mkdir(parents=True)
    arg.write_arg_hits(
        [arg.ARGHit("c1", "bla", "blaA1", 1, 60, 1, 60, 0.9, 0.8, 1e-10)],
        hits_dir / "arg_hits.tsv",
    )
    mge.write_mge_hits(
        [MGEHit("c1", MGEType.IS, "IS1", 70, 120, "+", 0.9, 0.8)],
        hits_dir / "mge_hits.tsv",
    )
    bundles = merge_all_evidence(
        hits_dir / "arg_hits.tsv", hits_dir / "mge_hits.tsv"
    )
    assert bundles[0].synteny_profile is not None
    assert bundles[0].profile_feature is not None
    assert bundles[0].profile_feature.synteny_feature.colinearity > 0
    assert evidence_signals(bundles[0])["mge"] > 0
