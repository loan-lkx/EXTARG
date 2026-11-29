"""新旧画像模型适配转换测试。"""

from __future__ import annotations

from extarg.assemble.contigs import LocalContig
from extarg.evidence import adapter
from extarg.evidence.domain import DomainHit, DomainProfile, DomainSource
from extarg.evidence.mge import MGEHit, MGEProfile, MGEType, MgeSegment
from extarg.evidence.mrg import MRGHit, MRGProfile, MRGType, MrgSegment
from extarg.evidence.synteny import SyntenySignal, build_synteny_profiles
from extarg.evidence.taxonomy import TaxAssignment, TaxProfile, TaxRank
from extarg.score.features import FeatureBundle


def _full_profile():
    """构造四类证据齐全的 SyntenyProfile。"""
    contig = LocalContig("c1", "A" * 200, 0, 200, "", "", 0)
    mge = MGEProfile(
        contig_id="c1",
        hits=[MGEHit("c1", MGEType.INTEGRASE, "i1", 10, 90, "+", 0.95, 0.8)],
        regions=[],
        total_mge_length=80,
        mge_fraction=0.4,
    )
    mrg = MRGProfile(
        contig_id="c1",
        hits=[MRGHit("c1", MRGType.EFFLUX, "e1", 100, 150, "-", 0.9, 0.7)],
        mrg_types_found={MRGType.EFFLUX},
        total_mrg_length=50,
        mrg_fraction=0.25,
    )
    tax = TaxProfile(
        contig_id="c1",
        assignments=[
            TaxAssignment(TaxRank.SPECIES, "Acidithiobacillus sp.", "acc1", 0.9, "marker")
        ],
        best_species="Acidithiobacillus sp.",
        best_genus=None,
    )
    domain = DomainProfile(
        contig_id="c1",
        hits=[
            DomainHit(
                "c1", "PF00001", "domain", DomainSource.PFAM, 20, 80, 1e-20, 80.0
            )
        ],
        domain_ids_found={"PF00001"},
        total_domain_length=60,
        domain_fraction=0.3,
    )
    return build_synteny_profiles(
        [contig],
        {"c1": mge},
        {"c1": mrg},
        {"c1": tax},
        {"c1": domain},
    )[0]


def test_profile_to_feature_exposes_legacy_models() -> None:
    """融合画像应转换为旧 Candidate/DomainCall/SyntenyFeature/FeatureBundle。"""
    profile = _full_profile()
    adapted = adapter.profile_to_feature(profile)

    assert adapted.contig_id == "c1"
    assert adapted.feature.mge_signal == profile.score.mge_score
    assert adapted.feature.mrg_signal == profile.score.mrg_score
    assert adapted.feature.marker_strength == profile.score.tax_score
    assert adapted.feature.domain_consistency == profile.score.domain_score
    assert adapted.candidates[0].species == "Acidithiobacillus sp."
    assert adapted.domain_call.label == "PF00001"
    assert adapted.synteny_feature.colinearity == profile.score.composite
    assert len(adapted.mge_segments) == 1
    assert len(adapted.mrg_segments) == 1


def test_feature_to_profile_restores_new_profile() -> None:
    """适配后的旧模型可还原为新 SyntenyProfile，综合分保持一致。"""
    profile = _full_profile()
    adapted = adapter.profile_to_feature(profile)
    restored = adapter.feature_to_profile(adapted)

    assert restored.contig_id == "c1"
    assert restored.mge is not None
    assert restored.mrg is not None
    assert restored.tax is not None
    assert restored.domain is not None
    assert restored.mge.hits[0].mge_type == MGEType.INTEGRASE
    assert restored.mrg.hits[0].mrg_type == MRGType.EFFLUX
    assert restored.score.composite == profile.score.composite
    assert restored.score.signal == SyntenySignal.STRONG


def test_unknown_enum_values_fall_back() -> None:
    """未知枚举值不应导致适配器崩溃，需回退到安全默认值。"""
    bundle = FeatureBundle(0.1, 0.1, 0.0, 0.5, 0.5, 0.5)
    profile = adapter.feature_to_profile(
        bundle,
        contig_id="c1",
        mge_segments=[MgeSegment("s1", "weird-mge", 1, 10, "+", "library", 0.9)],
        mrg_segments=[MrgSegment("s2", "weird-mrg", 2, 12, "+", 10.0)],
    )
    assert profile.mge is not None
    assert profile.mrg is not None
    assert profile.mge.hits[0].mge_type == MGEType.IS
    assert profile.mrg.hits[0].mrg_type == MRGType.EFFLUX

    full = _full_profile()
    full.mge.hits[0].mge_type = "unknown-enum"
    adapted = adapter.profile_to_feature(full)
    assert adapted.mge_segments[0].mge_type == "unknown-enum"


def test_missing_evidence_degrades() -> None:
    """空画像应降级为 unknown/空集合/None，而不是抛异常。"""
    empty_mge = MGEProfile("c1", [], [], 0, 0.0)
    adapted = adapter.profile_to_feature(empty_mge)
    assert adapted.candidates == ()
    assert adapted.domain_call.label == "unknown"
    assert adapted.synteny_feature.nearest_mge_distance is None

    restored = adapter.feature_to_profile(adapted)
    assert restored.mge is None
    assert restored.mrg is None
    assert restored.tax is None
    assert restored.domain is None
    assert restored.score.signal == SyntenySignal.NONE
