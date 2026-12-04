"""ARG 位点证据融合、归属判定与综合置信打分。"""

from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Callable, TypeVar

from extarg.evidence import adapter, arg, domain, io_utils, mge, mrg, synteny, taxonomy
from extarg.evidence.arg import ArgCall, ARGHit
from extarg.evidence.domain import DomainCall, DomainHit
from extarg.evidence.mge import MGEHit, MgeSegment
from extarg.evidence.mrg import MRGHit, MrgSegment
from extarg.evidence.synteny import SyntenyProfile
from extarg.evidence.taxonomy import TaxonCandidate
from extarg.score.features import FeatureBundle

NA = "NA"

ATTRIBUTION_FIELDS: tuple[str, ...] = (
    "contig_id",
    "arg_family",
    "arg_allele",
    "evalue",
    "identity",
    "coverage",
    "tax_assignment",
    "tax_confidence",
    "mge_linked",
    "mrg_cooccur",
    "synteny_score",
    "final_confidence",
    "locus_span",
    "mobility_level",
    "mobility_evidence",
    "replicon_type",
    "replicon_confidence",
)

DEFAULT_WEIGHTS: dict[str, float] = {
    "arg": 0.35,
    "marker": 0.20,
    "mge": 0.15,
    "mrg": 0.10,
    "domain": 0.10,
    "synteny": 0.10,
}

T = TypeVar("T")

MOBILITY_NEAR_DISTANCE = 1000
MOBILITY_REMOTE_DISTANCE = 5000
MGE_MIN_IDENTITY = 0.70
MGE_MIN_COVERAGE = 0.60
DOMAIN_MAX_EVALUE = 1e-5
DOMAIN_MIN_SCORE = 30.0
MGE_CONFLICT_MAX_SCORE = 0.20
MOBILE_DOMAIN_KEYWORDS: tuple[str, ...] = (
    "transpos",
    "integrase",
    "insertion",
    "recombinase",
    "conjug",
)
REPLICON_MIN_MARKER_SUPPORT = 0.60
REPLICON_MIN_MARKER_MARGIN = 0.10
REPLICON_CONTIGUOUS_MIN_SCORE = 0.60
REPLICON_CHROMOSOME_KEYWORDS: tuple[str, ...] = (
    "chromosome",
    "chromosomal",
    "bacterial_chromosome",
)
REPLICON_PLASMID_KEYWORDS: tuple[str, ...] = (
    "plasmid",
    "megaplasmid",
    "episome",
)


@dataclass(frozen=True)
class MobilityCall:
    """ARG 位点的移动性判定结论。"""

    level: str
    evidence_summary: str
    mge_types: tuple[str, ...]


@dataclass(frozen=True)
class RepliconCall:
    """ARG 位点的复制子类型判定结论。"""

    type: str
    confidence: float
    marker_summary: str


@dataclass(frozen=True)
class AttributionVerdict:
    """最终归属结论。"""

    species: str
    replicon: str
    mobility_class: str
    tied_candidates: tuple[str, ...]


@dataclass(frozen=True)
class EvidenceBundle:
    """单个 contig 的五类命中与证据画像集合。"""

    contig_id: str
    arg_hits: tuple[ARGHit, ...]
    mge_hits: tuple[MGEHit, ...]
    mrg_hits: tuple[MRGHit, ...]
    tax_hits: tuple[TaxonCandidate, ...]
    domain_hits: tuple[DomainHit, ...]
    synteny_profile: SyntenyProfile | None
    profile_feature: adapter.ProfileFeature | None


@dataclass(frozen=True)
class AttributionRecord:
    """单条 ARG 位点归属记录，字段顺序与 attribution_result.tsv 一致。"""

    contig_id: str
    arg_family: str = NA
    arg_allele: str = NA
    evalue: float | None = None
    identity: float | None = None
    coverage: float | None = None
    tax_assignment: str = NA
    tax_confidence: float | None = None
    mge_linked: bool | None = None
    mrg_cooccur: bool | None = None
    synteny_score: float | None = None
    final_confidence: float = 0.0
    locus_span: str = NA
    mobility_level: str = "fixed"
    mobility_evidence: str = NA
    replicon_type: str = "uncertain"
    replicon_confidence: float = 0.0

    def as_row(self) -> dict[str, Any]:
        """把记录编码为 TSV 行字典；空值统一写 NA。"""
        return {
            "contig_id": self.contig_id or NA,
            "arg_family": self.arg_family or NA,
            "arg_allele": self.arg_allele or NA,
            "evalue": NA if self.evalue is None else self.evalue,
            "identity": NA if self.identity is None else self.identity,
            "coverage": NA if self.coverage is None else self.coverage,
            "tax_assignment": self.tax_assignment or NA,
            "tax_confidence": NA if self.tax_confidence is None else self.tax_confidence,
            "mge_linked": NA if self.mge_linked is None else self.mge_linked,
            "mrg_cooccur": NA if self.mrg_cooccur is None else self.mrg_cooccur,
            "synteny_score": NA if self.synteny_score is None else self.synteny_score,
            "final_confidence": self.final_confidence,
            "locus_span": self.locus_span or NA,
            "mobility_level": self.mobility_level or NA,
            "mobility_evidence": self.mobility_evidence or NA,
            "replicon_type": self.replicon_type or NA,
            "replicon_confidence": self.replicon_confidence,
        }


def _clamp(value: float) -> float:
    """把分数钳位到 [0, 1]。"""
    try:
        number = float(value)
    except (TypeError, ValueError):
        return 0.0
    if number != number or number in (float("inf"), float("-inf")):
        return 0.0
    return min(1.0, max(0.0, number))


def _identity(value: float) -> float:
    """命中表已归一化 identity，仅对异常值做 [0, 1] 钳位。"""
    return _clamp(float(value))


def _enum_value(value: object) -> str:
    """读取枚举 value，普通字符串原样返回。"""
    return str(getattr(value, "value", value))


def _load_source(
    value: str | Path | Sequence[T] | None, loader: Callable[[str | Path], Sequence[T]]
) -> list[T]:
    """路径参数走 loader，序列参数直接物化，None 返回空列表。"""
    if value is None:
        return []
    if isinstance(value, (str, Path)):
        return list(loader(value))
    return list(value)


def _group(items: Sequence[T], key_func: Callable[[T], object]) -> dict[str, list[T]]:
    """按指定键分组，键统一转为字符串。"""
    grouped: dict[str, list[T]] = {}
    for item in items:
        grouped.setdefault(str(key_func(item)), []).append(item)
    return grouped


def _best_arg(hits: Sequence[ARGHit]) -> ARGHit | None:
    """选取最佳 ARG 比对：identity×coverage 优先，E-value 次之。"""
    if not hits:
        return None
    return min(
        hits,
        key=lambda hit: (
            -(_identity(hit.identity) * _clamp(hit.coverage)),
            hit.e_value,
            hit.query_start,
            hit.probe_id,
        ),
    )


def _arg_call(hit: ARGHit | None) -> ArgCall | None:
    """把最佳 ARG 命中转为旧 ArgCall 供适配器使用。"""
    if hit is None:
        return None
    return ArgCall(
        family=hit.arg_family,
        allele=hit.allele,
        coverage=_clamp(hit.coverage),
        identity=_identity(hit.identity),
    )


def _arg_labels(
    hit: ARGHit | None,
    panel: str | Path | Sequence[Any] | None = None,
) -> tuple[str, str]:
    """消费 call_arg_family 结果；无命中或不可判定字段统一回退 NA。"""
    if hit is None:
        return NA, NA
    try:
        call = arg.call_arg_family([hit], panel)
    except (TypeError, ValueError, IndexError):
        return NA, NA
    family = str(getattr(call, "family", "") or "").strip() or NA
    allele = str(getattr(call, "allele", "") or "").strip() or NA
    return family, allele


def _mge_segments(contig_id: str, hits: Sequence[MGEHit]) -> tuple[MgeSegment, ...]:
    """把 MGE hit 转为旧 MgeSegment，供新旧画像适配使用。"""
    return tuple(
        MgeSegment(
            segment_id=f"{contig_id}:mge:{index}",
            mge_type=_enum_value(hit.mge_type),
            start=hit.start,
            end=hit.end,
            strand=hit.strand,
            evidence_source="library",
            confidence=_clamp(hit.identity * hit.coverage),
        )
        for index, hit in enumerate(hits)
    )


def _mrg_segments(contig_id: str, hits: Sequence[MRGHit]) -> tuple[MrgSegment, ...]:
    """把 MRG hit 转为旧 MrgSegment，供新旧画像适配使用。"""
    return tuple(
        MrgSegment(
            segment_id=f"{contig_id}:mrg:{index}",
            mrg_family=_enum_value(hit.mrg_type),
            start=hit.start,
            end=hit.end,
            strand=hit.strand,
            bitscore=float(hit.identity * hit.coverage),
        )
        for index, hit in enumerate(hits)
    )


def _domain_call(contig_id: str, hits: Sequence[DomainHit], signal: float) -> DomainCall:
    """把保守结构域命中转为旧 DomainCall；无命中降级为 unknown。"""
    labels = sorted({hit.domain_id for hit in hits if hit.domain_id})
    return DomainCall(
        label=",".join(labels) if labels else "unknown",
        marker_hits=len(hits),
        attenuation=_clamp(1.0 - signal),
    )


def _hit_signal(hits: Sequence[Any], full: float, partial: float) -> float:
    """按命中有无与可靠性给出证据强度。"""
    if not hits:
        return 0.0
    if any(bool(getattr(hit, "is_reliable", False)) for hit in hits):
        return full
    return partial


def _tax_from_hits(hits: Sequence[TaxonCandidate]) -> tuple[str, float | None, float]:
    """从分类候选里选最佳指派，返回名称、置信度与证据强度。"""
    if not hits:
        return NA, None, 0.0
    best = max(
        hits,
        key=lambda hit: (
            bool(hit.species),
            _clamp(hit.marker_support),
            hit.species or "",
            hit.replicon or "",
            hit.accession or "",
        ),
    )
    name = best.species or best.replicon or best.accession or NA
    confidence = _clamp(best.marker_support)
    return name, confidence, confidence


def _tax_from_profile(
    profile: SyntenyProfile | None,
) -> tuple[str, float | None, float] | None:
    """从 evidence 画像里选分类指派；无有效指派返回 None。"""
    if profile is None or profile.tax is None:
        return None
    assignments = [a for a in profile.tax.assignments if a.taxon_name]
    if not assignments:
        return None
    rank_order = {rank.value: index for index, rank in enumerate(taxonomy.TaxRank)}
    best = min(
        assignments,
        key=lambda a: (rank_order.get(a.rank.value, 99), -_clamp(a.confidence)),
    )
    return best.taxon_name, _clamp(best.confidence), _clamp(best.confidence)


def _tax_evidence(bundle: EvidenceBundle) -> tuple[str, float | None, float]:
    """优先使用 evidence 画像分类，再回退到 tax hits。"""
    from_profile = _tax_from_profile(bundle.synteny_profile)
    return from_profile if from_profile is not None else _tax_from_hits(bundle.tax_hits)


def evidence_signals(bundle: EvidenceBundle) -> dict[str, float]:
    """归一化六类证据信号，全部落在 [0, 1]。"""
    best = _best_arg(bundle.arg_hits)
    arg_signal = 0.0
    if best is not None:
        identity = _identity(best.identity)
        coverage = _clamp(best.coverage)
        evalue = float(best.e_value)
        evalue_signal = 1.0 if evalue <= 0 else _clamp(-math.log10(max(evalue, 1e-300)) / 20.0)
        arg_signal = _clamp(0.7 * identity * coverage + 0.3 * evalue_signal)

    score = bundle.synteny_profile.score if bundle.synteny_profile is not None else None
    _, _, marker_signal = _tax_evidence(bundle)
    signals = {
        "arg": arg_signal,
        "marker": _clamp(score.tax_score) if score is not None else marker_signal,
        "mge": (
            _clamp(score.mge_score)
            if score is not None
            else _hit_signal(bundle.mge_hits, 1.0, 0.5)
        ),
        "mrg": (
            _clamp(score.mrg_score)
            if score is not None
            else _hit_signal(bundle.mrg_hits, 1.0, 0.5)
        ),
        "domain": (
            _clamp(score.domain_score)
            if score is not None
            else _hit_signal(bundle.domain_hits, 1.0, 0.5)
        ),
        "synteny": _clamp(score.composite) if score is not None else 0.0,
    }
    return signals


def combine_confidence(
    signals: dict[str, float], weights: dict[str, float] | None = None
) -> float:
    """按权重融合证据信号，权重非负并归一化，最终钳位到 [0, 1]。"""
    effective: dict[str, float] = {}
    for name, default in DEFAULT_WEIGHTS.items():
        value = default if weights is None else float(weights.get(name, default))
        effective[name] = max(0.0, value)
    total = sum(effective.values())
    if total <= 0:
        return 0.0
    raw = sum(effective[name] * signals.get(name, 0.0) for name in DEFAULT_WEIGHTS)
    return _clamp(raw / total)


def merge_all_evidence(
    arg_hits: str | Path | Sequence[ARGHit] | None,
    mge_hits: str | Path | Sequence[MGEHit] | None = None,
    mrg_hits: str | Path | Sequence[MRGHit] | None = None,
    tax_hits: str | Path | Sequence[TaxonCandidate] | None = None,
    domain_hits: str | Path | Sequence[DomainHit] | None = None,
    synteny_profiles: str | Path | Sequence[SyntenyProfile] | None = None,
) -> list[EvidenceBundle]:
    """读入五类 hit 表与 evidence 画像，按 contig 合并为候选证据集合。"""
    args = _load_source(arg_hits, arg.load_arg_hits)
    mges = _load_source(mge_hits, mge.load_mge_hits)
    mrgs = _load_source(mrg_hits, mrg.load_mrg_hits)
    taxes = _load_source(tax_hits, taxonomy.load_tax_hits)
    domains = _load_source(domain_hits, domain.load_domain_hits)
    profiles = _load_source(synteny_profiles, synteny.load_synteny_profiles)

    grouped_args = _group(args, lambda hit: hit.probe_id)
    grouped_mges = _group(mges, lambda hit: hit.contig_id)
    grouped_mrgs = _group(mrgs, lambda hit: hit.contig_id)
    grouped_taxes = _group(taxes, lambda hit: hit.accession)
    grouped_domains = _group(domains, lambda hit: hit.contig_id)
    profiles_by_contig = {profile.contig_id: profile for profile in profiles}

    contig_ids = sorted(
        set(grouped_args)
        | set(grouped_mges)
        | set(grouped_mrgs)
        | set(grouped_taxes)
        | set(grouped_domains)
        | set(profiles_by_contig)
    )
    bundles: list[EvidenceBundle] = []
    for contig_id in contig_ids:
        contig_args = tuple(grouped_args.get(contig_id, ()))
        contig_mges = tuple(grouped_mges.get(contig_id, ()))
        contig_mrgs = tuple(grouped_mrgs.get(contig_id, ()))
        contig_taxes = tuple(grouped_taxes.get(contig_id, ()))
        contig_domains = tuple(grouped_domains.get(contig_id, ()))
        best = _best_arg(contig_args)
        call = _arg_call(best)

        profile = profiles_by_contig.get(contig_id)
        profile_feature: adapter.ProfileFeature | None = None
        if profile is not None:
            profile_feature = adapter.profile_to_feature(profile, arg=call)
        elif contig_mges or contig_mrgs or contig_taxes or contig_domains:
            signals = evidence_signals(
                EvidenceBundle(
                    contig_id=contig_id,
                    arg_hits=contig_args,
                    mge_hits=contig_mges,
                    mrg_hits=contig_mrgs,
                    tax_hits=contig_taxes,
                    domain_hits=contig_domains,
                    synteny_profile=None,
                    profile_feature=None,
                )
            )
            bundle = FeatureBundle(
                arg_strength=signals["arg"],
                marker_strength=signals["marker"],
                abundance_fit=0.0,
                mge_signal=signals["mge"],
                mrg_signal=signals["mrg"],
                domain_consistency=signals["domain"],
            )
            profile = adapter.feature_to_profile(
                bundle,
                contig_id=contig_id,
                candidates=contig_taxes,
                mge_segments=_mge_segments(contig_id, contig_mges),
                mrg_segments=_mrg_segments(contig_id, contig_mrgs),
                domain_call=_domain_call(contig_id, contig_domains, signals["domain"]),
            )
            profile_feature = adapter.profile_to_feature(profile, arg=call)

        bundles.append(
            EvidenceBundle(
                contig_id=contig_id,
                arg_hits=contig_args,
                mge_hits=contig_mges,
                mrg_hits=contig_mrgs,
                tax_hits=contig_taxes,
                domain_hits=contig_domains,
                synteny_profile=profile,
                profile_feature=profile_feature,
            )
        )
    return bundles


def assign_argin_locus(
    bundles: Sequence[EvidenceBundle],
    *,
    weights: dict[str, float] | None = None,
    arg_panel: str | Path | Sequence[Any] | None = None,
) -> list[AttributionRecord]:
    """为每个 ARG 候选位点生成一条归属与综合置信记录。"""
    records: list[AttributionRecord] = []
    for bundle in sorted(bundles, key=lambda item: item.contig_id):
        best = _best_arg(bundle.arg_hits)
        if best is None:
            continue
        signals = evidence_signals(bundle)
        family, allele = _arg_labels(best, arg_panel)
        tax_assignment, tax_confidence, _ = _tax_evidence(bundle)
        score = bundle.synteny_profile.score if bundle.synteny_profile is not None else None
        start, end = sorted((best.query_start, best.query_end))
        mobility = classify_mobility(
            bundle.mge_hits,
            bundle.domain_hits,
            bundle.synteny_profile or bundle.profile_feature,
            arg_hit=best,
        )
        replicon = decide_replicon(
            bundle.tax_hits,
            bundle.synteny_profile or bundle.profile_feature,
            mobility,
        )
        records.append(
            AttributionRecord(
                contig_id=bundle.contig_id,
                arg_family=family,
                arg_allele=allele,
                evalue=float(best.e_value),
                identity=_identity(best.identity),
                coverage=_clamp(best.coverage),
                tax_assignment=tax_assignment,
                tax_confidence=tax_confidence,
                mge_linked=True if bundle.mge_hits else None,
                mrg_cooccur=True if bundle.mrg_hits else None,
                synteny_score=_clamp(score.composite) if score is not None else None,
                final_confidence=combine_confidence(signals, weights),
                locus_span=f"{start}-{end}",
                mobility_level=mobility.level,
                mobility_evidence=mobility.evidence_summary,
                replicon_type=replicon.type,
                replicon_confidence=replicon.confidence,
            )
        )
    return records


def _parse_optional_float(text: str, field: str) -> float | None:
    """解析可空浮点字段，NA 与点号均视为缺失。"""
    if text in ("", ".", NA):
        return None
    return io_utils.parse_float(text, field)


def _parse_optional_bool(text: str, field: str) -> bool | None:
    """解析可空布尔字段，NA 与点号均视为缺失。"""
    if text in ("", ".", NA):
        return None
    return io_utils.parse_bool(text, field)


def _parse_optional_label(text: str, field: str) -> str:
    """解析可空标签字段，缺失统一回填 NA。"""
    if text in ("", ".", NA):
        return NA
    return io_utils.parse_str(text, field)


def iter_attribution_results(path: str | Path):
    """惰性读取 attribution_result.tsv。"""
    for row in io_utils.iter_records(path, ATTRIBUTION_FIELDS):
        yield AttributionRecord(
            contig_id=io_utils.parse_str(row["contig_id"], "contig_id"),
            arg_family=_parse_optional_label(row["arg_family"], "arg_family"),
            arg_allele=_parse_optional_label(row["arg_allele"], "arg_allele"),
            evalue=_parse_optional_float(row["evalue"], "evalue"),
            identity=_parse_optional_float(row["identity"], "identity"),
            coverage=_parse_optional_float(row["coverage"], "coverage"),
            tax_assignment=_parse_optional_label(row["tax_assignment"], "tax_assignment"),
            tax_confidence=_parse_optional_float(row["tax_confidence"], "tax_confidence"),
            mge_linked=_parse_optional_bool(row["mge_linked"], "mge_linked"),
            mrg_cooccur=_parse_optional_bool(row["mrg_cooccur"], "mrg_cooccur"),
            synteny_score=_parse_optional_float(row["synteny_score"], "synteny_score"),
            final_confidence=io_utils.parse_float(
                row["final_confidence"], "final_confidence"
            ),
            locus_span=_parse_optional_label(row["locus_span"], "locus_span"),
            mobility_level=_parse_optional_label(
                row.get("mobility_level", "fixed"), "mobility_level"
            ),
            mobility_evidence=_parse_optional_label(
                row.get("mobility_evidence", NA), "mobility_evidence"
            ),
            replicon_type=_parse_optional_label(
                row.get("replicon_type", "uncertain"), "replicon_type"
            ),
            replicon_confidence=io_utils.parse_float(
                row.get("replicon_confidence", "0"), "replicon_confidence"
            ),
        )


def load_attribution_results(path: str | Path) -> list[AttributionRecord]:
    """读取归属结果 TSV；文件不存在时返回空列表。"""
    return list(iter_attribution_results(path))


def write_attribution_results(
    records: Sequence[AttributionRecord], path: str | Path
) -> None:
    """写出归属结果 TSV，字段顺序固定。"""
    io_utils.write_records(
        path,
        ATTRIBUTION_FIELDS,
        [record.as_row() for record in records],
    )


__all__ = [
    "NA",
    "AttributionVerdict",
    "ATTRIBUTION_FIELDS",
    "DEFAULT_WEIGHTS",
    "AttributionRecord",
    "EvidenceBundle",
    "MobilityCall",
    "RepliconCall",
    "evidence_signals",
    "classify_mobility",
    "decide_replicon",
    "combine_confidence",
    "merge_all_evidence",
    "assign_argin_locus",
    "iter_attribution_results",
    "load_attribution_results",
    "write_attribution_results",
]


def _load_hits(value: Any, loader: Callable[[str | Path], Sequence[T]]) -> list[T]:
    """路径输入走 loader，序列输入直接物化，None 返回空列表。"""
    if value is None:
        return []
    if isinstance(value, (str, Path)):
        return list(loader(value))
    return list(value)


def _synteny_parts(
    value: Any,
) -> tuple[SyntenyProfile | None, adapter.ProfileFeature | None]:
    """统一 SyntenyProfile 与旧 ProfileFeature 输入。"""
    if value is None:
        return None, None
    if isinstance(value, adapter.ProfileFeature):
        return None, value
    if hasattr(value, "score") and hasattr(value, "contig_id"):
        return value, None
    return None, None


def _arg_span(arg_hit: ARGHit | None) -> tuple[int, int] | None:
    """返回 ARG 命中的查询区间。"""
    if arg_hit is None:
        return None
    return tuple(sorted((int(arg_hit.query_start), int(arg_hit.query_end))))


def _interval_distance(start: int, end: int, span: tuple[int, int] | None) -> int:
    """计算区间到 ARG 区间的碱基距离；无 ARG 区间时按邻近处理。"""
    if span is None:
        return 0
    arg_start, arg_end = span
    return max(0, arg_start - end, start - arg_end)


def _mobile_domains(
    hits: Sequence[DomainHit],
    span: tuple[int, int] | None,
    near_distance: int,
    max_evalue: float,
    min_score: float,
) -> tuple[str, ...]:
    """筛选邻近且可靠的移动性相关蛋白保守结构域。"""
    labels: set[str] = set()
    for hit in hits:
        if float(hit.evalue) > max_evalue or float(hit.score) < min_score:
            continue
        text = f"{getattr(hit, 'domain_id', '')} {getattr(hit, 'domain_name', '')}".lower()
        if not any(keyword in text for keyword in MOBILE_DOMAIN_KEYWORDS):
            continue
        if _interval_distance(int(hit.start), int(hit.end), span) > near_distance:
            continue
        label = str(getattr(hit, "domain_id", "") or getattr(hit, "domain_name", ""))
        if label:
            labels.add(label)
    return tuple(sorted(labels))


def classify_mobility(
    mge_hits: Sequence[MGEHit] | str | Path | None = None,
    domain_hits: Sequence[DomainHit] | str | Path | None = None,
    synteny: SyntenyProfile | adapter.ProfileFeature | None = None,
    *,
    arg_hit: ARGHit | None = None,
    near_distance: int = MOBILITY_NEAR_DISTANCE,
    remote_distance: int = MOBILITY_REMOTE_DISTANCE,
    min_identity: float = MGE_MIN_IDENTITY,
    min_coverage: float = MGE_MIN_COVERAGE,
    domain_max_evalue: float = DOMAIN_MAX_EVALUE,
    domain_min_score: float = DOMAIN_MIN_SCORE,
) -> MobilityCall:
    """基于 MGE hits、结构域与邻域画像判定 ARG 位点移动性。"""
    mges = _load_hits(mge_hits, mge.load_mge_hits)
    domains = _load_hits(domain_hits, domain.load_domain_hits)
    profile, feature = _synteny_parts(synteny)
    span = _arg_span(arg_hit)
    nearest_distance = (
        feature.synteny_feature.nearest_mge_distance
        if feature is not None and feature.synteny_feature is not None
        else None
    )

    near_reliable: list[MGEHit] = []
    weak_near: list[MGEHit] = []
    remote: list[MGEHit] = []
    for hit in mges:
        distance = (
            int(nearest_distance)
            if nearest_distance is not None
            else _interval_distance(int(hit.start), int(hit.end), span)
        )
        reliable = float(hit.identity) >= min_identity and float(hit.coverage) >= min_coverage
        if distance <= near_distance:
            (near_reliable if reliable else weak_near).append(hit)
        elif distance <= remote_distance:
            remote.append(hit)

    domain_labels = _mobile_domains(
        domains, span, near_distance, domain_max_evalue, domain_min_score
    )
    mge_types = tuple(sorted({_enum_value(hit.mge_type) for hit in mges}))
    score = profile.score if profile is not None else None
    if score is None and feature is not None and feature.synteny_feature is not None:
        mge_signal = _clamp(feature.synteny_feature.colinearity)
    else:
        mge_signal = _clamp(score.mge_score) if score is not None else 1.0
    conflict = bool(near_reliable) and mge_signal <= MGE_CONFLICT_MAX_SCORE

    summary_parts = [
        f"mge_types={','.join(mge_types) if mge_types else 'none'}",
        f"near_reliable={len(near_reliable)}",
        f"partial={len(weak_near)}",
        f"remote={len(remote)}",
        f"mobile_domains={','.join(domain_labels) if domain_labels else 'none'}",
        f"mge_signal={mge_signal:.3f}",
    ]
    if conflict:
        summary_parts.append("conflict=mge_domain_signal_mismatch")

    if not mges:
        level = "fixed"
        summary_parts.insert(0, "no_mge_hit")
    elif conflict:
        level = "medium"
    elif near_reliable and domain_labels:
        level = "high"
    elif near_reliable or weak_near:
        level = "medium"
    else:
        level = "low"

    return MobilityCall(level, "; ".join(summary_parts), mge_types)


def _replicon_marker(value: Any) -> str | None:
    """从标记文本识别 chromosome/plasmid 类型。"""
    text = str(value).strip().lower()
    if not text:
        return None
    if any(keyword in text for keyword in REPLICON_PLASMID_KEYWORDS):
        return "plasmid"
    if any(keyword in text for keyword in REPLICON_CHROMOSOME_KEYWORDS):
        return "chromosome"
    return None


def decide_replicon(
    tax_hits: Sequence[TaxonCandidate] | str | Path | None = None,
    synteny: SyntenyProfile | adapter.ProfileFeature | None = None,
    mge_context: MobilityCall | Sequence[Any] | None = None,
    *,
    min_support: float = REPLICON_MIN_MARKER_SUPPORT,
    min_margin: float = REPLICON_MIN_MARKER_MARGIN,
    min_synteny_score: float = REPLICON_CONTIGUOUS_MIN_SCORE,
) -> RepliconCall:
    """基于分类标记、邻域 synteny 与 MGE 上下文判定复制子类型。"""
    candidates = _load_hits(tax_hits, taxonomy.load_tax_hits)
    profile, feature = _synteny_parts(synteny)
    supports = {"plasmid": 0.0, "chromosome": 0.0}
    for candidate in candidates:
        marker_text = " ".join(
            str(getattr(candidate, field_name, ""))
            for field_name in ("replicon", "species", "accession")
        )
        kind = _replicon_marker(marker_text)
        if kind is not None:
            supports[kind] = max(
                supports[kind], _clamp(getattr(candidate, "marker_support", 0.0))
            )
    if profile is not None and profile.tax is not None:
        for assignment in profile.tax.assignments:
            marker_text = " ".join(
                (
                    str(getattr(assignment, "taxon_name", "")),
                    str(getattr(assignment, "taxon_id", "")),
                )
            )
            kind = _replicon_marker(marker_text)
            if kind is not None:
                supports[kind] = max(
                    supports[kind], _clamp(getattr(assignment, "confidence", 0.0))
                )

    if profile is not None and profile.score is not None:
        synteny_score = _clamp(profile.score.composite)
    elif feature is not None and feature.synteny_feature is not None:
        synteny_score = _clamp(feature.synteny_feature.colinearity)
    else:
        synteny_score = 0.0
    contiguous = synteny_score >= min_synteny_score
    if isinstance(mge_context, MobilityCall):
        mobility_level = mge_context.level
    elif mge_context:
        mobility_level = "present"
    else:
        mobility_level = "none"

    summary = (
        f"plasmid_support={supports['plasmid']:.3f}; "
        f"chromosome_support={supports['chromosome']:.3f}; "
        f"synteny={synteny_score:.3f}; "
        f"contiguous={'true' if contiguous else 'false'}; "
        f"mge={mobility_level}"
    )
    plasmid = supports["plasmid"]
    chromosome = supports["chromosome"]
    if plasmid >= min_support and chromosome >= min_support:
        return RepliconCall("uncertain", 0.0, f"conflict=marker_both_present; {summary}")
    if plasmid >= min_support:
        if chromosome > 0 and plasmid - chromosome < min_margin:
            return RepliconCall("uncertain", 0.0, f"conflict=chromosome_context; {summary}")
        return RepliconCall("plasmid", _clamp(plasmid), summary)
    if chromosome >= min_support:
        if not contiguous:
            return RepliconCall("uncertain", 0.0, f"conflict=synteny_not_contiguous; {summary}")
        return RepliconCall("chromosome", _clamp(chromosome), summary)
    return RepliconCall("uncertain", 0.0, f"no_marker; {summary}")
