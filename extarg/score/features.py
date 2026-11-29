"""证据特征提取、验证集加载与旧特征容器的归一化实现。"""

from __future__ import annotations

import csv
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING, Any

from extarg.evidence import arg as arg_evidence
from extarg.evidence.abundance import RepliconDepth
from extarg.evidence.arg import ArgCall
from extarg.evidence.domain import DomainCall
from extarg.evidence.synteny import SyntenyFeature
from extarg.evidence.taxonomy import TaxonCandidate

if TYPE_CHECKING:
    from extarg.score.attribution import EvidenceBundle

DEFAULT_DEPTH_SCALE = 50.0
VALIDATION_REQUIRED_FIELDS: tuple[str, ...] = ("locus_id", "true_label")
_TRUE_LABELS = frozenset({"true", "1", "yes", "y", "t", "positive"})
_FALSE_LABELS = frozenset({"false", "0", "no", "n", "f", "negative"})


@dataclass(frozen=True)
class FeatureBundle:
    """送入评分模型的归一化特征集合。"""

    arg_strength: float
    marker_strength: float
    abundance_fit: float
    mge_signal: float
    mrg_signal: float
    domain_consistency: float


@dataclass(frozen=True)
class FeatureVector:
    """由五类 hits、evidence 画像与 ARG 判定结果提取的数值特征向量。"""

    arg_identity: float = 0.0
    arg_coverage: float = 0.0
    mge_density: float = 0.0
    mrg_auxiliary_count: float = 0.0
    domain_hit_count: float = 0.0
    taxonomy_consistency: float = 0.0
    synteny_score: float = 0.0

    def as_dict(self) -> dict[str, float]:
        """按固定字段顺序返回 JSON 可序列化字典。"""
        return {
            "arg_identity": self.arg_identity,
            "arg_coverage": self.arg_coverage,
            "mge_density": self.mge_density,
            "mrg_auxiliary_count": self.mrg_auxiliary_count,
            "domain_hit_count": self.domain_hit_count,
            "taxonomy_consistency": self.taxonomy_consistency,
            "synteny_score": self.synteny_score,
        }


@dataclass(frozen=True)
class ValidationRecord:
    """验证集中的单条带标注位点记录。"""

    locus_id: str
    true_label: bool
    raw_score: float | None = None
    features: FeatureVector | None = None


def _clamp(value: Any) -> float:
    """把数值钳位到 [0, 1]，异常值返回 0。"""
    try:
        number = float(value)
    except (TypeError, ValueError):
        return 0.0
    if number != number or number in (float("inf"), float("-inf")):
        return 0.0
    return min(1.0, max(0.0, number))


def _safe_float(value: Any) -> float | None:
    """解析可空浮点，缺失或非法值返回 None。"""
    if value is None:
        return None
    text = str(value).strip()
    if text in ("", ".", "NA", "na"):
        return None
    try:
        number = float(text)
    except ValueError:
        return None
    if number != number or number in (float("inf"), float("-inf")):
        return None
    return number


def _safe_bool(value: Any) -> bool | None:
    """解析常见布尔标注，未知值返回 None。"""
    text = str(value).strip().lower()
    if text in _TRUE_LABELS:
        return True
    if text in _FALSE_LABELS:
        return False
    return None


def _intervals_length(intervals: Sequence[tuple[int, int]]) -> int:
    """合并闭区间后计算覆盖碱基数，避免重复计数。"""
    merged: list[list[int]] = []
    for start, end in sorted(intervals):
        low, high = sorted((int(start), int(end)))
        if merged and low <= merged[-1][1] + 1:
            merged[-1][1] = max(merged[-1][1], high)
        else:
            merged.append([low, high])
    return sum(high - low + 1 for low, high in merged)


def _span(intervals: Sequence[tuple[int, int]]) -> int:
    """返回区间跨度，空输入返回 1。"""
    if not intervals:
        return 1
    low = min(min(start, end) for start, end in intervals)
    high = max(max(start, end) for start, end in intervals)
    return max(1, high - low + 1)


def _enum_value(value: Any) -> str:
    """安全读取枚举 value。"""
    return str(getattr(value, "value", value))


def _best_arg_hit(hits: Sequence[Any]) -> Any | None:
    """按 identity×coverage 与 E-value 选最佳 ARG 命中。"""
    if not hits:
        return None

    def key(hit: Any) -> tuple[float, float, float]:
        identity = _clamp(getattr(hit, "identity", 0.0))
        coverage = _clamp(getattr(hit, "coverage", 0.0))
        try:
            evalue = float(getattr(hit, "e_value", 1.0))
        except (TypeError, ValueError):
            evalue = 1.0
        return (-identity * coverage, evalue, float(identity))

    return min(hits, key=key)


def _arg_values(
    hits: Sequence[Any],
    call: ArgCall | None,
    panel: str | Path | Sequence[Any] | None,
) -> tuple[float, float]:
    """返回 ARG identity/coverage；call_arg_family 不可用时回退最佳命中。"""
    effective_call = call
    if effective_call is None and hits:
        try:
            effective_call = arg_evidence.call_arg_family(list(hits), panel)
        except (TypeError, ValueError, IndexError):
            effective_call = None
    if effective_call is not None:
        return (
            _clamp(getattr(effective_call, "identity", 0.0)),
            _clamp(getattr(effective_call, "coverage", 0.0)),
        )
    best = _best_arg_hit(hits)
    if best is None:
        return 0.0, 0.0
    return (
        _clamp(getattr(best, "identity", 0.0)),
        _clamp(getattr(best, "coverage", 0.0)),
    )


def _mge_density(bundle: EvidenceBundle) -> float:
    """优先使用 MGE 画像占比，缺失时用命中覆盖跨度计算密度。"""
    profile = bundle.synteny_profile
    if profile is not None and profile.mge is not None:
        return _clamp(profile.mge.mge_fraction)
    hits = list(bundle.mge_hits)
    if not hits:
        return 0.0
    intervals = [
        (int(getattr(hit, "start", 0)), int(getattr(hit, "end", 0))) for hit in hits
    ]
    return _clamp(_intervals_length(intervals) / _span(intervals))


def _unique_count(items: Sequence[Any], field_names: Sequence[str]) -> float:
    """按指定字段组合统计唯一对象数，字段缺失时跳过。"""
    labels: set[str] = set()
    for item in items:
        values = [str(getattr(item, name, "")) for name in field_names]
        label = "|".join(value for value in values if value)
        if label:
            labels.add(label)
    return float(len(labels))


def _mrg_count(bundle: EvidenceBundle) -> float:
    """统计辅助耐药基因数；优先使用 evidence 画像。"""
    profile = bundle.synteny_profile
    if profile is not None and profile.mrg is not None:
        return _unique_count(profile.mrg.hits, ("mrg_type", "mrg_name"))
    return _unique_count(bundle.mrg_hits, ("mrg_type", "mrg_name"))


def _domain_count(bundle: EvidenceBundle) -> float:
    """统计蛋白保守结构域命中数；优先使用 evidence 画像。"""
    profile = bundle.synteny_profile
    if profile is not None and profile.domain is not None:
        return float(len(profile.domain.domain_ids_found))
    return _unique_count(bundle.domain_hits, ("domain_id",))


def _tax_label(bundle: EvidenceBundle, explicit: str) -> str:
    """确定分类一致性比较用的标签。"""
    if explicit:
        return explicit
    profile = bundle.synteny_profile
    if profile is not None and profile.tax is not None:
        return profile.tax.best_species or profile.tax.best_genus or ""
    candidates = [
        hit
        for hit in bundle.tax_hits
        if getattr(hit, "species", "") or getattr(hit, "replicon", "")
    ]
    if not candidates:
        return ""
    best = max(candidates, key=lambda hit: _clamp(getattr(hit, "marker_support", 0.0)))
    return str(getattr(best, "species", "") or getattr(best, "replicon", ""))


def _taxonomy_consistency(bundle: EvidenceBundle, explicit: str) -> float:
    """按分类标记支持度计算标签一致性，缺失证据返回 0。"""
    label = _tax_label(bundle, explicit)
    if not label:
        return 0.0
    profile = bundle.synteny_profile
    if profile is not None and profile.tax is not None:
        matches = [
            _clamp(getattr(assignment, "confidence", 0.0))
            for assignment in profile.tax.assignments
            if getattr(assignment, "taxon_name", "") == label
        ]
        return max(matches, default=0.0)

    supports = [
        _clamp(getattr(hit, "marker_support", 0.0)) for hit in bundle.tax_hits
    ]
    total = sum(supports)
    if total <= 0:
        return 0.0
    matched = sum(
        _clamp(getattr(hit, "marker_support", 0.0))
        for hit in bundle.tax_hits
        if (
            getattr(hit, "species", "")
            or getattr(hit, "replicon", "")
            or getattr(hit, "accession", "")
        )
        == label
    )
    return _clamp(matched / total)


def _synteny_score(bundle: EvidenceBundle) -> float:
    """优先使用画像 composite，缺失时回退旧 SyntenyFeature 共线性。"""
    profile = bundle.synteny_profile
    if profile is not None and profile.score is not None:
        return _clamp(profile.score.composite)
    feature = bundle.profile_feature
    if feature is not None and feature.synteny_feature is not None:
        return _clamp(feature.synteny_feature.colinearity)
    return 0.0


def extract_features(
    bundle: EvidenceBundle,
    *,
    arg_call: ArgCall | None = None,
    arg_panel: str | Path | Sequence[Any] | None = None,
    taxonomy_label: str = "",
) -> FeatureVector:
    """从五类 hits、evidence 画像与 ARG 判定结果提取数值特征。"""
    identity, coverage = _arg_values(bundle.arg_hits, arg_call, arg_panel)
    return FeatureVector(
        arg_identity=identity,
        arg_coverage=coverage,
        mge_density=_mge_density(bundle),
        mrg_auxiliary_count=_mrg_count(bundle),
        domain_hit_count=_domain_count(bundle),
        taxonomy_consistency=_taxonomy_consistency(bundle, taxonomy_label),
        synteny_score=_synteny_score(bundle),
    )


def assemble_features(
    arg: ArgCall,
    taxa: list[TaxonCandidate],
    depth: RepliconDepth | None,
    synteny: SyntenyFeature,
    domain: DomainCall,
) -> FeatureBundle:
    """把旧接口证据项汇总为归一化特征集合。"""
    marker = max((_clamp(getattr(item, "marker_support", 0.0)) for item in taxa), default=0.0)
    abundance = 0.0
    if depth is not None and depth.depth is not None:
        abundance = _clamp(float(depth.depth) / DEFAULT_DEPTH_SCALE)
    mge_signal = _clamp(synteny.colinearity) if synteny.nearest_mge_distance is not None else 0.0
    mrg_signal = _clamp(synteny.colinearity) if synteny.nearest_mrg_distance is not None else 0.0
    domain_signal = 1.0 if str(domain.label) not in ("", "NA", "unknown") else 0.0
    return FeatureBundle(
        arg_strength=_clamp(arg.identity * arg.coverage),
        marker_strength=marker,
        abundance_fit=abundance,
        mge_signal=mge_signal,
        mrg_signal=mrg_signal,
        domain_consistency=domain_signal,
    )


def normalize_features(bundle: FeatureBundle) -> FeatureBundle:
    """把特征集合全部钳位到 [0, 1]。"""
    return FeatureBundle(
        arg_strength=_clamp(bundle.arg_strength),
        marker_strength=_clamp(bundle.marker_strength),
        abundance_fit=_clamp(bundle.abundance_fit),
        mge_signal=_clamp(bundle.mge_signal),
        mrg_signal=_clamp(bundle.mrg_signal),
        domain_consistency=_clamp(bundle.domain_consistency),
    )


def load_validation_set(path: str | Path | None) -> list[ValidationRecord]:
    """加载带标注验证集 TSV；文件不存在时返回空列表。"""
    if path is None:
        return []
    source = Path(path)
    if not source.is_file():
        return []
    records: list[ValidationRecord] = []
    with source.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        header = tuple(reader.fieldnames or ())
        missing = [name for name in VALIDATION_REQUIRED_FIELDS if name not in header]
        if missing:
            raise ValueError(f"验证集缺少必填列：{', '.join(missing)}")
        feature_names = tuple(FeatureVector().as_dict())
        for row in reader:
            locus_id = str(row.get("locus_id", "")).strip()
            label = _safe_bool(row.get("true_label"))
            if not locus_id or label is None:
                continue
            raw_score = _safe_float(
                row.get("raw_score", row.get("final_confidence"))
            )
            values = {
                name: _safe_float(row.get(name)) or 0.0 for name in feature_names
            }
            features = (
                FeatureVector(**values)
                if any(name in header for name in feature_names)
                else None
            )
            records.append(
                ValidationRecord(
                    locus_id=locus_id,
                    true_label=label,
                    raw_score=raw_score,
                    features=features,
                )
            )
    return records


__all__ = [
    "DEFAULT_DEPTH_SCALE",
    "VALIDATION_REQUIRED_FIELDS",
    "FeatureBundle",
    "FeatureVector",
    "ValidationRecord",
    "extract_features",
    "assemble_features",
    "normalize_features",
    "load_validation_set",
]
