"""新旧证据模型适配：新 Profile 与旧 Feature/Candidate 之间双向转换。"""

from __future__ import annotations

import enum
from collections.abc import Sequence
from dataclasses import dataclass

from extarg.evidence.arg import ArgCall
from extarg.evidence.domain import DomainCall, DomainHit, DomainProfile, DomainSource
from extarg.evidence.mge import MGEHit, MGEProfile, MGEType, MgeSegment
from extarg.evidence.mrg import MRGHit, MRGProfile, MRGType, MrgSegment
from extarg.evidence.synteny import (
    SyntenyFeature,
    SyntenyProfile,
    SyntenyScore,
    SyntenySignal,
    classify_signal,
    compute_composite,
    score_domain,
    score_mge,
    score_mrg,
    score_tax,
)
from extarg.evidence.taxonomy import TaxAssignment, TaxProfile, TaxRank, TaxonCandidate
from extarg.score.features import FeatureBundle

Profile = MGEProfile | MRGProfile | TaxProfile | DomainProfile | SyntenyProfile


@dataclass(frozen=True)
class ProfileFeature:
    """适配后的旧模型集合，供 score/ 与 report/ 任选一套模型输入。"""

    contig_id: str
    feature: FeatureBundle
    arg: ArgCall | None
    candidates: tuple[TaxonCandidate, ...]
    domain_call: DomainCall
    synteny_feature: SyntenyFeature
    mge_segments: tuple[MgeSegment, ...]
    mrg_segments: tuple[MrgSegment, ...]


def _clamp(value: float) -> float:
    """把分数钳位到 [0, 1]。"""
    return min(1.0, max(0.0, float(value)))


def _safe_enum_value(value: object, fallback: str) -> str:
    """读取枚举 value；未知枚举对象不崩溃，回退到给定字符串。"""
    candidate = getattr(value, "value", value)
    return str(candidate) if candidate is not None else fallback


def _coerce_enum(enum_cls: type[enum.Enum], value: object, default: enum.Enum) -> enum.Enum:
    """把字符串或枚举安全转为目标枚举，失败时回退到默认值。"""
    if isinstance(value, enum_cls):
        return value
    try:
        return enum_cls(str(value))
    except (ValueError, TypeError):
        return default


def _mge_segments(profile: MGEProfile | None) -> tuple[MgeSegment, ...]:
    """把 MGEProfile 转为旧 MgeSegment 列表。"""
    if profile is None:
        return ()
    segments: list[MgeSegment] = []
    for index, hit in enumerate(profile.hits):
        segments.append(
            MgeSegment(
                segment_id=f"{hit.contig_id}:{index}",
                mge_type=_safe_enum_value(hit.mge_type, "unknown"),
                start=hit.start,
                end=hit.end,
                strand=hit.strand,
                evidence_source="library",
                confidence=_clamp(hit.identity * hit.coverage),
            )
        )
    return tuple(segments)


def _mrg_segments(profile: MRGProfile | None) -> tuple[MrgSegment, ...]:
    """把 MRGProfile 转为旧 MrgSegment 列表。"""
    if profile is None:
        return ()
    segments: list[MrgSegment] = []
    for index, hit in enumerate(profile.hits):
        segments.append(
            MrgSegment(
                segment_id=f"{hit.contig_id}:{index}",
                mrg_family=_safe_enum_value(hit.mrg_type, "unknown"),
                start=hit.start,
                end=hit.end,
                strand=hit.strand,
                bitscore=float(hit.identity * hit.coverage),
            )
        )
    return tuple(segments)


def profile_to_candidates(profile: TaxProfile | None) -> tuple[TaxonCandidate, ...]:
    """把 TaxProfile 的分类指派转为旧 TaxonCandidate 列表。"""
    if profile is None:
        return ()
    candidates: list[TaxonCandidate] = []
    for assignment in profile.assignments:
        candidates.append(
            TaxonCandidate(
                accession=assignment.taxon_id or assignment.taxon_name,
                species=assignment.taxon_name if assignment.rank == TaxRank.SPECIES else "",
                replicon=assignment.taxon_name,
                marker_support=_clamp(assignment.confidence),
            )
        )
    return tuple(candidates)


def profile_to_domain_call(profile: DomainProfile | None) -> DomainCall:
    """把 DomainProfile 转为旧 DomainCall；缺失证据时降级为 unknown。"""
    if profile is None:
        return DomainCall(label="unknown", marker_hits=0, attenuation=1.0)
    label = ",".join(sorted(profile.domain_ids_found)) or "unknown"
    return DomainCall(
        label=label,
        marker_hits=len(profile.hits),
        attenuation=_clamp(1.0 - score_domain(profile)),
    )


def profile_to_synteny_feature(
    profile: SyntenyProfile | None,
    *,
    arg_id: str = "",
) -> SyntenyFeature:
    """把 SyntenyProfile 转为旧距离型 SyntenyFeature；缺失证据时降级。"""
    if profile is None:
        return SyntenyFeature(
            arg_id=arg_id,
            nearest_mge_distance=None,
            nearest_mrg_distance=None,
            same_orientation=None,
            colinearity=0.0,
        )
    mge_distance = (
        min((hit.start for hit in profile.mge.hits), default=None)
        if profile.mge is not None
        else None
    )
    mrg_distance = (
        min((hit.start for hit in profile.mrg.hits), default=None)
        if profile.mrg is not None
        else None
    )
    strands = {
        hit.strand
        for group in (profile.mge, profile.mrg)
        if group is not None
        for hit in group.hits
    }
    same_orientation = True if strands == {"+"} else (False if len(strands) > 1 else None)
    return SyntenyFeature(
        arg_id=arg_id,
        nearest_mge_distance=mge_distance,
        nearest_mrg_distance=mrg_distance,
        same_orientation=same_orientation,
        colinearity=_clamp(profile.score.composite),
    )


def profile_to_feature(
    profile: Profile,
    *,
    arg: ArgCall | None = None,
    abundance_fit: float = 0.0,
    sample: str = "",
) -> ProfileFeature:
    """把任意新画像转为 score/report 可消费的旧特征集合。

    单独的 MGEProfile/MRGProfile/TaxProfile/DomainProfile 会生成只含该类
    证据的 FeatureBundle；SyntenyProfile 会填充全部证据分。未知枚举值通过
    安全回退转换，缺失证据降级为零分或空集合。
    """
    _ = sample
    if isinstance(profile, SyntenyProfile):
        mge = profile.mge
        mrg = profile.mrg
        tax = profile.tax
        domain = profile.domain
        score = profile.score
        feature = FeatureBundle(
            arg_strength=_clamp(arg.coverage * arg.identity) if arg is not None else 0.0,
            marker_strength=_clamp(score.tax_score),
            abundance_fit=_clamp(abundance_fit),
            mge_signal=_clamp(score.mge_score),
            mrg_signal=_clamp(score.mrg_score),
            domain_consistency=_clamp(score.domain_score),
        )
        contig_id = profile.contig_id
    elif isinstance(profile, MGEProfile):
        mge, mrg, tax, domain = profile, None, None, None
        feature = FeatureBundle(
            arg_strength=_clamp(arg.coverage * arg.identity) if arg is not None else 0.0,
            marker_strength=0.0,
            abundance_fit=_clamp(abundance_fit),
            mge_signal=_clamp(score_mge(mge)),
            mrg_signal=0.0,
            domain_consistency=0.0,
        )
        contig_id = profile.contig_id
    elif isinstance(profile, MRGProfile):
        mge, mrg, tax, domain = None, profile, None, None
        feature = FeatureBundle(
            arg_strength=_clamp(arg.coverage * arg.identity) if arg is not None else 0.0,
            marker_strength=0.0,
            abundance_fit=_clamp(abundance_fit),
            mge_signal=0.0,
            mrg_signal=_clamp(score_mrg(mrg)),
            domain_consistency=0.0,
        )
        contig_id = profile.contig_id
    elif isinstance(profile, TaxProfile):
        mge, mrg, tax, domain = None, None, profile, None
        feature = FeatureBundle(
            arg_strength=_clamp(arg.coverage * arg.identity) if arg is not None else 0.0,
            marker_strength=_clamp(score_tax(tax)),
            abundance_fit=_clamp(abundance_fit),
            mge_signal=0.0,
            mrg_signal=0.0,
            domain_consistency=0.0,
        )
        contig_id = profile.contig_id
    elif isinstance(profile, DomainProfile):
        mge, mrg, tax, domain = None, None, None, profile
        feature = FeatureBundle(
            arg_strength=_clamp(arg.coverage * arg.identity) if arg is not None else 0.0,
            marker_strength=0.0,
            abundance_fit=_clamp(abundance_fit),
            mge_signal=0.0,
            mrg_signal=0.0,
            domain_consistency=_clamp(score_domain(domain)),
        )
        contig_id = profile.contig_id
    else:
        raise TypeError(f"不支持的画像类型：{type(profile).__name__}")

    synteny = (
        SyntenyProfile(
            contig_id=contig_id,
            mge=mge,
            mrg=mrg,
            tax=tax,
            domain=domain,
            score=SyntenyScore(
                contig_id=contig_id,
                mge_score=feature.mge_signal,
                mrg_score=feature.mrg_signal,
                tax_score=feature.marker_strength,
                domain_score=feature.domain_consistency,
                composite=compute_composite(
                    feature.mge_signal,
                    feature.mrg_signal,
                    feature.marker_strength,
                    feature.domain_consistency,
                ),
                signal=classify_signal(
                    sum(
                        1
                        for value in (
                            feature.mge_signal,
                            feature.mrg_signal,
                            feature.marker_strength,
                            feature.domain_consistency,
                        )
                        if value > 0
                    )
                ),
            ),
        )
        if not isinstance(profile, SyntenyProfile)
        else profile
    )
    return ProfileFeature(
        contig_id=contig_id,
        feature=feature,
        arg=arg,
        candidates=profile_to_candidates(tax),
        domain_call=profile_to_domain_call(domain),
        synteny_feature=profile_to_synteny_feature(synteny),
        mge_segments=_mge_segments(mge),
        mrg_segments=_mrg_segments(mrg),
    )


def _mge_profile_from_segments(
    contig_id: str,
    segments: Sequence[MgeSegment],
    fraction: float,
) -> MGEProfile | None:
    """把旧 MgeSegment 列表还原为 MGEProfile；无区段返回 None。"""
    if not segments:
        return None
    hits: list[MGEHit] = []
    for segment in segments:
        hits.append(
            MGEHit(
                contig_id=contig_id,
                mge_type=_coerce_enum(MGEType, segment.mge_type, MGEType.IS),
                mge_name=segment.segment_id,
                start=segment.start,
                end=segment.end,
                strand=segment.strand,
                identity=_clamp(segment.confidence),
                coverage=1.0,
            )
        )
    total = sum(max(0, hit.end - hit.start) for hit in hits)
    return MGEProfile(
        contig_id=contig_id,
        hits=hits,
        regions=[],
        total_mge_length=total,
        mge_fraction=_clamp(fraction),
    )


def _mrg_profile_from_segments(
    contig_id: str,
    segments: Sequence[MrgSegment],
    fraction: float,
) -> MRGProfile | None:
    """把旧 MrgSegment 列表还原为 MRGProfile；无区段返回 None。"""
    if not segments:
        return None
    hits: list[MRGHit] = []
    for segment in segments:
        hits.append(
            MRGHit(
                contig_id=contig_id,
                mrg_type=_coerce_enum(MRGType, segment.mrg_family, MRGType.EFFLUX),
                mrg_name=segment.segment_id,
                start=segment.start,
                end=segment.end,
                strand=segment.strand,
                identity=_clamp(segment.bitscore),
                coverage=1.0,
            )
        )
    total = sum(max(0, hit.end - hit.start) for hit in hits)
    return MRGProfile(
        contig_id=contig_id,
        hits=hits,
        mrg_types_found={hit.mrg_type for hit in hits},
        total_mrg_length=total,
        mrg_fraction=_clamp(fraction),
    )


def _tax_profile_from_candidates(
    contig_id: str,
    candidates: Sequence[TaxonCandidate],
    confidence: float,
) -> TaxProfile | None:
    """把旧 TaxonCandidate 列表还原为 TaxProfile；无候选返回 None。"""
    if not candidates:
        return None
    assignments: list[TaxAssignment] = []
    for candidate in candidates:
        rank = TaxRank.SPECIES if candidate.species else TaxRank.GENUS
        assignments.append(
            TaxAssignment(
                rank=rank,
                taxon_name=candidate.species or candidate.replicon or candidate.accession,
                taxon_id=candidate.accession,
                confidence=_clamp(candidate.marker_support),
                method="adapter",
            )
        )
    return TaxProfile(
        contig_id=contig_id,
        assignments=assignments,
        best_species=next(
            (a.taxon_name for a in assignments if a.rank == TaxRank.SPECIES), None
        ),
        best_genus=next(
            (a.taxon_name for a in assignments if a.rank == TaxRank.GENUS), None
        ),
    )


def _domain_profile_from_call(
    contig_id: str,
    call: DomainCall | None,
    fraction: float,
) -> DomainProfile | None:
    """把旧 DomainCall 还原为 DomainProfile；unknown 结论返回 None。"""
    if call is None or call.label == "unknown":
        return None
    hits = [
        DomainHit(
            contig_id=contig_id,
            domain_id=call.label,
            domain_name=call.label,
            source=DomainSource.PFAM,
            start=0,
            end=0,
            evalue=1.0,
            score=float(call.marker_hits),
        )
    ]
    return DomainProfile(
        contig_id=contig_id,
        hits=hits,
        domain_ids_found={call.label},
        total_domain_length=0,
        domain_fraction=_clamp(fraction),
    )


def feature_to_profile(
    feature: FeatureBundle | ProfileFeature,
    *,
    contig_id: str = "",
    candidates: Sequence[TaxonCandidate] = (),
    mge_segments: Sequence[MgeSegment] = (),
    mrg_segments: Sequence[MrgSegment] = (),
    domain_call: DomainCall | None = None,
) -> SyntenyProfile:
    """把旧 FeatureBundle/ProfileFeature 还原为新 SyntenyProfile。

    信息不足的字段按缺失证据降级；未知枚举值回退到各枚举的首个成员。
    """
    if isinstance(feature, ProfileFeature):
        contig_id = contig_id or feature.contig_id
        candidates = candidates or feature.candidates
        mge_segments = mge_segments or feature.mge_segments
        mrg_segments = mrg_segments or feature.mrg_segments
        domain_call = domain_call or feature.domain_call
        bundle = feature.feature
    else:
        bundle = feature

    mge = _mge_profile_from_segments(contig_id, mge_segments, bundle.mge_signal)
    mrg = _mrg_profile_from_segments(contig_id, mrg_segments, bundle.mrg_signal)
    tax = _tax_profile_from_candidates(contig_id, candidates, bundle.marker_strength)
    domain = _domain_profile_from_call(contig_id, domain_call, bundle.domain_consistency)
    mge_score = score_mge(mge) if mge is not None else _clamp(bundle.mge_signal)
    mrg_score = score_mrg(mrg) if mrg is not None else _clamp(bundle.mrg_signal)
    tax_score = score_tax(tax) if tax is not None else _clamp(bundle.marker_strength)
    domain_score = (
        score_domain(domain) if domain is not None else _clamp(bundle.domain_consistency)
    )
    return SyntenyProfile(
        contig_id=contig_id,
        mge=mge,
        mrg=mrg,
        tax=tax,
        domain=domain,
        score=SyntenyScore(
            contig_id=contig_id,
            mge_score=mge_score,
            mrg_score=mrg_score,
            tax_score=tax_score,
            domain_score=domain_score,
            composite=compute_composite(mge_score, mrg_score, tax_score, domain_score),
            signal=classify_signal(
                sum(
                    1
                    for value in (mge_score, mrg_score, tax_score, domain_score)
                    if value > 0
                )
            ),
        ),
    )


__all__ = [
    "ProfileFeature",
    "profile_to_feature",
    "feature_to_profile",
    "profile_to_candidates",
    "profile_to_domain_call",
    "profile_to_synteny_feature",
]
