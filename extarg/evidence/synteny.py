"""多类辅助证据的邻域共定位融合打分。"""

from __future__ import annotations

import enum
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional

from extarg.assemble.contigs import LocalContig
from extarg.evidence import io_utils
from extarg.evidence.arg import ArgCall
from extarg.evidence.domain import DomainHit, DomainProfile, DomainSource
from extarg.evidence.mge import MGEHit, MGEProfile, MGERegion, MgeSegment, MGEType
from extarg.evidence.mrg import MRGHit, MRGProfile, MrgSegment, MRGType
from extarg.evidence.taxonomy import TaxAssignment, TaxProfile, TaxRank


class SyntenySignal(enum.Enum):
    """共线性信号强度枚举。"""

    NONE = "none"
    WEAK = "weak"
    MODERATE = "moderate"
    STRONG = "strong"


@dataclass
class SyntenyScore:
    """单个 contig 的共线性综合得分。"""

    contig_id: str
    mge_score: float
    mrg_score: float
    tax_score: float
    domain_score: float
    composite: float
    signal: SyntenySignal

    @property
    def is_high_confidence(self) -> bool:
        """高置信度：composite >= 0.7 且 signal 为 STRONG。"""
        return self.composite >= 0.7 and self.signal == SyntenySignal.STRONG


@dataclass
class SyntenyProfile:
    """单个 contig 的完整共线性画像。"""

    contig_id: str
    mge: Optional[MGEProfile]
    mrg: Optional[MRGProfile]
    tax: Optional[TaxProfile]
    domain: Optional[DomainProfile]
    score: SyntenyScore

    @property
    def evidence_count(self) -> int:
        """有效证据类别数（非 None 且满足对应证据有效条件）。"""
        return _count_evidence(self.mge, self.mrg, self.tax, self.domain)


def _count_evidence(
    mge: Optional[MGEProfile],
    mrg: Optional[MRGProfile],
    tax: Optional[TaxProfile],
    domain: Optional[DomainProfile],
) -> int:
    """统计满足有效性条件的证据类别数。"""
    count = 0
    if mge is not None and mge.has_mge:
        count += 1
    if mrg is not None and mrg.has_mrg:
        count += 1
    if tax is not None and tax.is_classified:
        count += 1
    if domain is not None and domain.has_domain:
        count += 1
    return count


def score_mge(profile: Optional[MGEProfile]) -> float:
    """MGE 证据分：有可靠 MGE 返回 1.0，否则 0.0。"""
    if profile is None:
        return 0.0
    return 1.0 if any(hit.is_reliable for hit in profile.hits) else 0.0


def score_mrg(profile: Optional[MRGProfile]) -> float:
    """MRG 证据分：富集 1.0，有命中 0.5，否则 0.0。"""
    if profile is None:
        return 0.0
    if profile.is_mrg_rich:
        return 1.0
    if profile.has_mrg:
        return 0.5
    return 0.0


def score_tax(profile: Optional[TaxProfile]) -> float:
    """分类证据分：可靠物种级 1.0，仅属级 0.5，否则 0.0。"""
    if profile is None:
        return 0.0
    if any(
        a.rank == TaxRank.SPECIES and a.is_reliable for a in profile.assignments
    ):
        return 1.0
    if any(a.rank == TaxRank.GENUS for a in profile.assignments):
        return 0.5
    return 0.0


def score_domain(profile: Optional[DomainProfile]) -> float:
    """结构域证据分：富集 1.0，有命中 0.5，否则 0.0。"""
    if profile is None:
        return 0.0
    if profile.is_domain_rich:
        return 1.0
    if profile.has_domain:
        return 0.5
    return 0.0


def classify_signal(evidence_count: int) -> SyntenySignal:
    """按有效证据类别数分级：0/1/2/>=3。"""
    if evidence_count <= 0:
        return SyntenySignal.NONE
    if evidence_count == 1:
        return SyntenySignal.WEAK
    if evidence_count == 2:
        return SyntenySignal.MODERATE
    return SyntenySignal.STRONG


_DEFAULT_WEIGHTS = {"mge": 0.35, "mrg": 0.25, "tax": 0.20, "domain": 0.20}


def compute_composite(
    mge: float,
    mrg: float,
    tax: float,
    domain: float,
    weights: Optional[Dict[str, float]] = None,
) -> float:
    """计算加权综合分，权重归一化后钳位到 [0, 1]。"""
    effective = dict(_DEFAULT_WEIGHTS)
    if weights:
        effective.update(weights)
    total = sum(effective.values())
    if total <= 0:
        return 0.0
    values = {"mge": mge, "mrg": mrg, "tax": tax, "domain": domain}
    raw = sum(effective[name] * values[name] for name in _DEFAULT_WEIGHTS)
    return min(1.0, max(0.0, raw / total))


def build_synteny_profiles(
    contigs: List[LocalContig],
    mge_profiles: Dict[str, MGEProfile],
    mrg_profiles: Dict[str, MRGProfile],
    tax_profiles: Dict[str, TaxProfile],
    domain_profiles: Dict[str, DomainProfile],
) -> List[SyntenyProfile]:
    """对一组 contig 批量构建共线性画像，结果按 contig_id 排序。"""
    profiles: List[SyntenyProfile] = []
    for contig in sorted(contigs, key=lambda item: item.contig_id):
        mge = mge_profiles.get(contig.contig_id)
        mrg = mrg_profiles.get(contig.contig_id)
        tax = tax_profiles.get(contig.contig_id)
        domain = domain_profiles.get(contig.contig_id)

        mge_score = score_mge(mge)
        mrg_score = score_mrg(mrg)
        tax_score = score_tax(tax)
        domain_score = score_domain(domain)
        count = _count_evidence(mge, mrg, tax, domain)
        composite = compute_composite(mge_score, mrg_score, tax_score, domain_score)

        profiles.append(
            SyntenyProfile(
                contig_id=contig.contig_id,
                mge=mge,
                mrg=mrg,
                tax=tax,
                domain=domain,
                score=SyntenyScore(
                    contig_id=contig.contig_id,
                    mge_score=mge_score,
                    mrg_score=mrg_score,
                    tax_score=tax_score,
                    domain_score=domain_score,
                    composite=composite,
                    signal=classify_signal(count),
                ),
            )
        )
    return profiles


_SYNTENY_FIELDS = ("contig_id", "mge", "mrg", "tax", "domain", "score")


def _encode_nested(value: object) -> str:
    """嵌套画像为 None 时写空值标记，否则写 JSON。"""
    return io_utils.MISSING if value is None else io_utils.encode_json(value)


def _mge_profile_to_dict(profile: Optional[MGEProfile]) -> Optional[dict]:
    """把 MGEProfile 转为可 JSON 序列化的字典。"""
    if profile is None:
        return None
    return {
        "contig_id": profile.contig_id,
        "hits": [
            {
                "contig_id": hit.contig_id,
                "mge_type": hit.mge_type.value,
                "mge_name": hit.mge_name,
                "start": hit.start,
                "end": hit.end,
                "strand": hit.strand,
                "identity": hit.identity,
                "coverage": hit.coverage,
            }
            for hit in profile.hits
        ],
        "regions": [
            {
                "contig_id": region.contig_id,
                "start": region.start,
                "end": region.end,
                "mge_types": [member.value for member in region.mge_types],
                "hit_count": region.hit_count,
            }
            for region in profile.regions
        ],
        "total_mge_length": profile.total_mge_length,
        "mge_fraction": profile.mge_fraction,
    }


def _mrg_profile_to_dict(profile: Optional[MRGProfile]) -> Optional[dict]:
    """把 MRGProfile 转为可 JSON 序列化的字典。"""
    if profile is None:
        return None
    return {
        "contig_id": profile.contig_id,
        "hits": [
            {
                "contig_id": hit.contig_id,
                "mrg_type": hit.mrg_type.value,
                "mrg_name": hit.mrg_name,
                "start": hit.start,
                "end": hit.end,
                "strand": hit.strand,
                "identity": hit.identity,
                "coverage": hit.coverage,
            }
            for hit in profile.hits
        ],
        "mrg_types_found": [member.value for member in profile.mrg_types_found],
        "total_mrg_length": profile.total_mrg_length,
        "mrg_fraction": profile.mrg_fraction,
    }


def _tax_profile_to_dict(profile: Optional[TaxProfile]) -> Optional[dict]:
    """把 TaxProfile 转为可 JSON 序列化的字典。"""
    if profile is None:
        return None
    return {
        "contig_id": profile.contig_id,
        "assignments": [
            {
                "rank": assignment.rank.value,
                "taxon_name": assignment.taxon_name,
                "taxon_id": assignment.taxon_id,
                "confidence": assignment.confidence,
                "method": assignment.method,
            }
            for assignment in profile.assignments
        ],
        "best_species": profile.best_species,
        "best_genus": profile.best_genus,
    }


def _domain_profile_to_dict(profile: Optional[DomainProfile]) -> Optional[dict]:
    """把 DomainProfile 转为可 JSON 序列化的字典。"""
    if profile is None:
        return None
    return {
        "contig_id": profile.contig_id,
        "hits": [
            {
                "contig_id": hit.contig_id,
                "domain_id": hit.domain_id,
                "domain_name": hit.domain_name,
                "source": hit.source.value,
                "start": hit.start,
                "end": hit.end,
                "evalue": hit.evalue,
                "score": hit.score,
            }
            for hit in profile.hits
        ],
        "domain_ids_found": sorted(profile.domain_ids_found),
        "total_domain_length": profile.total_domain_length,
        "domain_fraction": profile.domain_fraction,
    }


def _score_to_dict(score: SyntenyScore) -> dict:
    """把 SyntenyScore 转为可 JSON 序列化的字典。"""
    return {
        "contig_id": score.contig_id,
        "mge_score": score.mge_score,
        "mrg_score": score.mrg_score,
        "tax_score": score.tax_score,
        "domain_score": score.domain_score,
        "composite": score.composite,
        "signal": score.signal.value,
    }


def _value_str(value: object, field: str) -> str:
    """校验 JSON 值为字符串。"""
    if not isinstance(value, str):
        raise io_utils.EvidenceIOError(f"字段 {field} 应为字符串")
    return value


def _value_optional_str(value: object, field: str) -> Optional[str]:
    """校验 JSON 值为字符串或 None。"""
    if value is None:
        return None
    return _value_str(value, field)


def _value_int(value: object, field: str) -> int:
    """校验并解析 JSON 整数。"""
    if isinstance(value, bool):
        raise io_utils.EvidenceIOError(f"字段 {field} 应为整数")
    return io_utils.parse_int(str(value), field)


def _value_float(value: object, field: str) -> float:
    """校验并解析 JSON 浮点数。"""
    if isinstance(value, bool):
        raise io_utils.EvidenceIOError(f"字段 {field} 应为浮点数")
    return io_utils.parse_float(str(value), field)


def _value_enum(value: object, field: str, enum_cls: type[enum.Enum]) -> enum.Enum:
    """按 value 解析 JSON 枚举字段。"""
    name = _value_str(value, field)
    try:
        return enum_cls(name)
    except ValueError as exc:
        allowed = ", ".join(str(item.value) for item in enum_cls)
        raise io_utils.EvidenceIOError(
            f"字段 {field} 的枚举值未知：{name!r}，可选：{allowed}"
        ) from exc


def _mge_profile_from_dict(value: object) -> Optional[MGEProfile]:
    """从 JSON 字典还原 MGEProfile；None 原样保留。"""
    if value is None:
        return None
    obj = io_utils.require_mapping(value, "mge")
    hits = []
    for index, item in enumerate(io_utils.require_list(obj.get("hits"), "mge.hits")):
        hit = io_utils.require_mapping(item, f"mge.hits[{index}]")
        hits.append(
            MGEHit(
                contig_id=_value_str(hit.get("contig_id"), "mge.hits.contig_id"),
                mge_type=_value_enum(hit.get("mge_type"), "mge.hits.mge_type", MGEType),
                mge_name=_value_str(hit.get("mge_name"), "mge.hits.mge_name"),
                start=_value_int(hit.get("start"), "mge.hits.start"),
                end=_value_int(hit.get("end"), "mge.hits.end"),
                strand=_value_str(hit.get("strand"), "mge.hits.strand"),
                identity=_value_float(hit.get("identity"), "mge.hits.identity"),
                coverage=_value_float(hit.get("coverage"), "mge.hits.coverage"),
            )
        )
    regions = []
    for index, item in enumerate(
        io_utils.require_list(obj.get("regions"), "mge.regions")
    ):
        region = io_utils.require_mapping(item, f"mge.regions[{index}]")
        types = [
            _value_enum(member, "mge.regions.mge_types", MGEType)
            for member in io_utils.require_list(
                region.get("mge_types"), "mge.regions.mge_types"
            )
        ]
        regions.append(
            MGERegion(
                contig_id=_value_str(region.get("contig_id"), "mge.regions.contig_id"),
                start=_value_int(region.get("start"), "mge.regions.start"),
                end=_value_int(region.get("end"), "mge.regions.end"),
                mge_types=set(types),
                hit_count=_value_int(region.get("hit_count"), "mge.regions.hit_count"),
            )
        )
    return MGEProfile(
        contig_id=_value_str(obj.get("contig_id"), "mge.contig_id"),
        hits=hits,
        regions=regions,
        total_mge_length=_value_int(obj.get("total_mge_length"), "mge.total_mge_length"),
        mge_fraction=_value_float(obj.get("mge_fraction"), "mge.mge_fraction"),
    )


def _mrg_profile_from_dict(value: object) -> Optional[MRGProfile]:
    """从 JSON 字典还原 MRGProfile；None 原样保留。"""
    if value is None:
        return None
    obj = io_utils.require_mapping(value, "mrg")
    hits = []
    for index, item in enumerate(io_utils.require_list(obj.get("hits"), "mrg.hits")):
        hit = io_utils.require_mapping(item, f"mrg.hits[{index}]")
        hits.append(
            MRGHit(
                contig_id=_value_str(hit.get("contig_id"), "mrg.hits.contig_id"),
                mrg_type=_value_enum(hit.get("mrg_type"), "mrg.hits.mrg_type", MRGType),
                mrg_name=_value_str(hit.get("mrg_name"), "mrg.hits.mrg_name"),
                start=_value_int(hit.get("start"), "mrg.hits.start"),
                end=_value_int(hit.get("end"), "mrg.hits.end"),
                strand=_value_str(hit.get("strand"), "mrg.hits.strand"),
                identity=_value_float(hit.get("identity"), "mrg.hits.identity"),
                coverage=_value_float(hit.get("coverage"), "mrg.hits.coverage"),
            )
        )
    types = [
        _value_enum(member, "mrg.mrg_types_found", MRGType)
        for member in io_utils.require_list(obj.get("mrg_types_found"), "mrg.mrg_types_found")
    ]
    return MRGProfile(
        contig_id=_value_str(obj.get("contig_id"), "mrg.contig_id"),
        hits=hits,
        mrg_types_found=set(types),
        total_mrg_length=_value_int(obj.get("total_mrg_length"), "mrg.total_mrg_length"),
        mrg_fraction=_value_float(obj.get("mrg_fraction"), "mrg.mrg_fraction"),
    )


def _tax_profile_from_dict(value: object) -> Optional[TaxProfile]:
    """从 JSON 字典还原 TaxProfile；None 原样保留。"""
    if value is None:
        return None
    obj = io_utils.require_mapping(value, "tax")
    assignments = []
    for index, item in enumerate(
        io_utils.require_list(obj.get("assignments"), "tax.assignments")
    ):
        assignment = io_utils.require_mapping(item, f"tax.assignments[{index}]")
        assignments.append(
            TaxAssignment(
                rank=_value_enum(assignment.get("rank"), "tax.assignments.rank", TaxRank),
                taxon_name=_value_str(
                    assignment.get("taxon_name"), "tax.assignments.taxon_name"
                ),
                taxon_id=_value_str(
                    assignment.get("taxon_id"), "tax.assignments.taxon_id"
                ),
                confidence=_value_float(
                    assignment.get("confidence"), "tax.assignments.confidence"
                ),
                method=_value_str(assignment.get("method"), "tax.assignments.method"),
            )
        )
    return TaxProfile(
        contig_id=_value_str(obj.get("contig_id"), "tax.contig_id"),
        assignments=assignments,
        best_species=_value_optional_str(obj.get("best_species"), "tax.best_species"),
        best_genus=_value_optional_str(obj.get("best_genus"), "tax.best_genus"),
    )


def _domain_profile_from_dict(value: object) -> Optional[DomainProfile]:
    """从 JSON 字典还原 DomainProfile；None 原样保留。"""
    if value is None:
        return None
    obj = io_utils.require_mapping(value, "domain")
    hits = []
    for index, item in enumerate(
        io_utils.require_list(obj.get("hits"), "domain.hits")
    ):
        hit = io_utils.require_mapping(item, f"domain.hits[{index}]")
        hits.append(
            DomainHit(
                contig_id=_value_str(hit.get("contig_id"), "domain.hits.contig_id"),
                domain_id=_value_str(hit.get("domain_id"), "domain.hits.domain_id"),
                domain_name=_value_str(
                    hit.get("domain_name"), "domain.hits.domain_name"
                ),
                source=_value_enum(hit.get("source"), "domain.hits.source", DomainSource),
                start=_value_int(hit.get("start"), "domain.hits.start"),
                end=_value_int(hit.get("end"), "domain.hits.end"),
                evalue=_value_float(hit.get("evalue"), "domain.hits.evalue"),
                score=_value_float(hit.get("score"), "domain.hits.score"),
            )
        )
    domain_ids = [
        _value_str(member, "domain.domain_ids_found")
        for member in io_utils.require_list(
            obj.get("domain_ids_found"), "domain.domain_ids_found"
        )
    ]
    return DomainProfile(
        contig_id=_value_str(obj.get("contig_id"), "domain.contig_id"),
        hits=hits,
        domain_ids_found=set(domain_ids),
        total_domain_length=_value_int(
            obj.get("total_domain_length"), "domain.total_domain_length"
        ),
        domain_fraction=_value_float(obj.get("domain_fraction"), "domain.domain_fraction"),
    )


def _score_from_dict(value: object) -> SyntenyScore:
    """从 JSON 字典还原 SyntenyScore。"""
    obj = io_utils.require_mapping(value, "score")
    return SyntenyScore(
        contig_id=_value_str(obj.get("contig_id"), "score.contig_id"),
        mge_score=_value_float(obj.get("mge_score"), "score.mge_score"),
        mrg_score=_value_float(obj.get("mrg_score"), "score.mrg_score"),
        tax_score=_value_float(obj.get("tax_score"), "score.tax_score"),
        domain_score=_value_float(obj.get("domain_score"), "score.domain_score"),
        composite=_value_float(obj.get("composite"), "score.composite"),
        signal=_value_enum(obj.get("signal"), "score.signal", SyntenySignal),
    )


def iter_synteny_profiles(path: str | Path):
    """惰性读取融合画像 TSV。"""
    for row in io_utils.iter_records(path, _SYNTENY_FIELDS):
        yield SyntenyProfile(
            contig_id=io_utils.parse_str(row["contig_id"], "contig_id"),
            mge=_mge_profile_from_dict(io_utils.decode_json(row["mge"], "mge")),
            mrg=_mrg_profile_from_dict(io_utils.decode_json(row["mrg"], "mrg")),
            tax=_tax_profile_from_dict(io_utils.decode_json(row["tax"], "tax")),
            domain=_domain_profile_from_dict(io_utils.decode_json(row["domain"], "domain")),
            score=_score_from_dict(io_utils.decode_json(row["score"], "score")),
        )


def load_synteny_profiles(path: str | Path) -> List[SyntenyProfile]:
    """读取融合画像 TSV；文件不存在时返回空列表。"""
    return list(iter_synteny_profiles(path))


def write_synteny_profiles(
    profiles: List[SyntenyProfile], path: str | Path
) -> None:
    """写出融合画像 TSV；四类证据画像为 None 时写空值标记。"""
    io_utils.write_records(
        path,
        _SYNTENY_FIELDS,
        [
            {
                "contig_id": profile.contig_id,
                "mge": _encode_nested(_mge_profile_to_dict(profile.mge)),
                "mrg": _encode_nested(_mrg_profile_to_dict(profile.mrg)),
                "tax": _encode_nested(_tax_profile_to_dict(profile.tax)),
                "domain": _encode_nested(_domain_profile_to_dict(profile.domain)),
                "score": io_utils.encode_json(_score_to_dict(profile.score)),
            }
            for profile in profiles
        ],
    )


__all__ = [
    "SyntenySignal",
    "SyntenyScore",
    "SyntenyProfile",
    "score_mge",
    "score_mrg",
    "score_tax",
    "score_domain",
    "classify_signal",
    "compute_composite",
    "build_synteny_profiles",
    "iter_synteny_profiles",
    "load_synteny_profiles",
    "write_synteny_profiles",
    "SyntenyFeature",
    "compute_synteny",
]


# Legacy stubs retained for compatibility with existing modules.


@dataclass(frozen=True)
class SyntenyFeature:
    """邻域共线性特征向量。"""

    arg_id: str
    nearest_mge_distance: int | None
    nearest_mrg_distance: int | None
    same_orientation: bool | None
    colinearity: float


def compute_synteny(
    arg: ArgCall,
    mge_segments: list[MgeSegment],
    mrg_segments: list[MrgSegment],
    window: int,
) -> SyntenyFeature:
    """计算距离、方向与共线性；骨架阶段不实现。"""
    raise NotImplementedError("compute_synteny 将在 P1 阶段实现")
