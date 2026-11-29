"""score 特征向量提取与验证集加载测试。"""

from __future__ import annotations

from pathlib import Path

from extarg.evidence.arg import ARGHit
from extarg.evidence.domain import DomainHit, DomainSource
from extarg.evidence.mge import MGEHit, MGEType
from extarg.evidence.mrg import MRGHit, MRGType
from extarg.evidence.synteny import SyntenyProfile, SyntenyScore, SyntenySignal
from extarg.evidence.taxonomy import TaxonCandidate
from extarg.score.attribution import EvidenceBundle
from extarg.score.features import (
    FeatureVector,
    extract_features,
    load_validation_set,
)


def _bundle(with_profile: bool = True) -> EvidenceBundle:
    """构造含五类 hit 与可选 evidence 画像的证据集合。"""
    score = SyntenyScore(
        contig_id="c1",
        mge_score=0.8,
        mrg_score=0.7,
        tax_score=0.9,
        domain_score=0.8,
        composite=0.82,
        signal=SyntenySignal.STRONG,
    )
    profile = (
        SyntenyProfile(
            contig_id="c1",
            mge=None,
            mrg=None,
            tax=None,
            domain=None,
            score=score,
        )
        if with_profile
        else None
    )
    return EvidenceBundle(
        contig_id="c1",
        arg_hits=(ARGHit("c1", "bla", "blaA1", 1, 60, 1, 60, 0.95, 0.9, 1e-20),),
        mge_hits=(MGEHit("c1", MGEType.IS, "IS1", 70, 120, "+", 0.9, 0.8),),
        mrg_hits=(
            MRGHit("c1", MRGType.EFFLUX, "e1", 130, 170, "-", 0.85, 0.7),
            MRGHit("c1", MRGType.PORIN, "p1", 180, 210, "+", 0.85, 0.7),
        ),
        tax_hits=(
            TaxonCandidate("c1", "Acidithiobacillus sp.", "chromosome", 0.9),
            TaxonCandidate("c2", "Acidithiobacillus sp.", "chromosome", 0.8),
        ),
        domain_hits=(
            DomainHit(
                "c1", "PF00001", "ABC_transporter", DomainSource.PFAM, 10, 60, 1e-20, 90.0
            ),
            DomainHit(
                "c1", "PF00002", "Resistance", DomainSource.PFAM, 80, 120, 1e-20, 80.0
            ),
        ),
        synteny_profile=profile,
        profile_feature=None,
    )


def test_extract_features_from_five_hits_and_profile() -> None:
    """五类 hits 与画像应产出固定数值特征向量。"""
    vector = extract_features(_bundle())
    assert vector.arg_identity == 0.95
    assert vector.arg_coverage == 0.9
    assert 0.0 < vector.mge_density <= 1.0
    assert vector.mrg_auxiliary_count == 2.0
    assert vector.domain_hit_count == 2.0
    assert vector.taxonomy_consistency == 1.0
    assert vector.synteny_score == 0.82
    assert set(vector.as_dict()) == set(FeatureVector().as_dict())


def test_extract_features_missing_evidence_degrades_to_zero() -> None:
    """证据缺失时返回零值特征，不抛异常。"""
    empty = EvidenceBundle("c2", (), (), (), (), (), None, None)
    assert extract_features(empty) == FeatureVector()


def test_load_validation_set_reads_labels_and_features(tmp_path: Path) -> None:
    """验证集应读取标注、原始分数与可选特征列。"""
    path = tmp_path / "validation.tsv"
    path.write_text(
        "locus_id\ttrue_label\traw_score\targ_identity\tmge_density\n"
        "c1\ttrue\t0.8\t0.95\t0.4\n"
        "c2\tfalse\t0.3\t0.4\t0.1\n",
        encoding="utf-8",
    )
    records = load_validation_set(path)
    assert [record.locus_id for record in records] == ["c1", "c2"]
    assert [record.true_label for record in records] == [True, False]
    assert records[0].raw_score == 0.8
    assert records[0].features is not None
    assert records[0].features.arg_identity == 0.95
    assert records[1].features.mge_density == 0.1


def test_load_validation_set_missing_file_returns_empty(tmp_path: Path) -> None:
    """未提供或文件不存在时按无验证集降级处理。"""
    assert load_validation_set(None) == []
    assert load_validation_set(tmp_path / "missing.tsv") == []
