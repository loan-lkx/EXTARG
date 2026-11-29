"""证据权重融合与可选后端的等距回归置信校准模型。"""

from __future__ import annotations

import json
from bisect import bisect_right
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from extarg.score.features import (
    FeatureBundle,
    FeatureVector,
    ValidationRecord,
)


@dataclass(frozen=True)
class EvidenceWeights:
    """各证据项权重；缺省值与 score 默认配置一致。"""

    arg: float = 0.35
    marker: float = 0.20
    abundance: float = 0.0
    mge: float = 0.15
    mrg: float = 0.10
    domain: float = 0.10
    synteny: float = 0.10


DEFAULT_EVIDENCE_WEIGHTS = EvidenceWeights()


@dataclass(frozen=True)
class CalibrationPoint:
    """等距回归曲线上的单个锚点。"""

    score: float
    probability: float


@dataclass(frozen=True)
class CalibrationModel:
    """分段线性、单调不减的校准模型。"""

    points: tuple[CalibrationPoint, ...] = ()
    backend: str = "heuristic"

    def predict(self, raw_score: float) -> float:
        """对原始分数做插值校准；空模型回退恒等映射。"""
        value = _clamp(raw_score)
        if not self.points:
            return value
        scores = [point.score for point in self.points]
        index = bisect_right(scores, value) - 1
        if index < 0:
            return _clamp(self.points[0].probability)
        if index >= len(self.points) - 1:
            return _clamp(self.points[-1].probability)
        left = self.points[index]
        right = self.points[index + 1]
        span = right.score - left.score
        if span <= 0:
            return _clamp(right.probability)
        ratio = (value - left.score) / span
        return _clamp(left.probability + ratio * (right.probability - left.probability))


def _clamp(value: Any) -> float:
    """把数值钳位到 [0, 1]，异常值返回 0。"""
    try:
        number = float(value)
    except (TypeError, ValueError):
        return 0.0
    if number != number or number in (float("inf"), float("-inf")):
        return 0.0
    return min(1.0, max(0.0, number))


def _label_value(value: Any) -> float | None:
    """把 bool、数值与常见字符串标注归一化为 0/1。"""
    if isinstance(value, bool):
        return 1.0 if value else 0.0
    if isinstance(value, (int, float)):
        return _clamp(value)
    text = str(value).strip().lower()
    if text in ("true", "1", "yes", "y", "t", "positive"):
        return 1.0
    if text in ("false", "0", "no", "n", "f", "negative"):
        return 0.0
    return None


def _validation_pairs(
    records: Sequence[ValidationRecord | tuple[float, Any] | Sequence[Any]],
) -> list[tuple[float, float]]:
    """统一验证集输入为 (score, label) 数值对。"""
    pairs: list[tuple[float, float]] = []
    for record in records:
        score: Any = None
        label: Any = None
        if isinstance(record, ValidationRecord):
            label = _label_value(record.true_label)
            score = record.raw_score
            if score is None and record.features is not None:
                score = combine_evidence(record.features)
        elif isinstance(record, (tuple, list)) and len(record) >= 2:
            score, label = record[0], record[1]
        else:
            continue
        try:
            number = float(score)
        except (TypeError, ValueError):
            continue
        value = _label_value(label)
        if value is None or number != number or number in (float("inf"), float("-inf")):
            continue
        pairs.append((number, value))
    return pairs


def feature_vector_to_bundle(vector: FeatureVector) -> FeatureBundle:
    """把扩展特征向量映射到旧 FeatureBundle 的六类信号。"""
    count_scale = 3.0
    return FeatureBundle(
        arg_strength=_clamp(vector.arg_identity * vector.arg_coverage),
        marker_strength=_clamp(vector.taxonomy_consistency),
        abundance_fit=0.0,
        mge_signal=_clamp(vector.mge_density),
        mrg_signal=_clamp(vector.mrg_auxiliary_count / count_scale),
        domain_consistency=_clamp(vector.domain_hit_count / count_scale),
    )


def load_weights(path: Path | None) -> EvidenceWeights:
    """读取证据权重 JSON；缺省或非负字段缺失时回退默认值。"""
    if path is None:
        return DEFAULT_EVIDENCE_WEIGHTS
    source = Path(path)
    try:
        payload = json.loads(source.read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        raise ValueError(f"证据权重配置读取失败：{source}：{exc}") from exc
    if not isinstance(payload, dict):
        raise ValueError("证据权重配置必须是 JSON 对象")
    values = payload.get("weights", payload)
    if not isinstance(values, dict):
        raise ValueError("证据权重配置的 weights 必须是 JSON 对象")
    resolved: dict[str, float] = {}
    for name in EvidenceWeights().__dict__:
        raw = values.get(name, getattr(DEFAULT_EVIDENCE_WEIGHTS, name))
        try:
            number = float(raw)
        except (TypeError, ValueError) as exc:
            raise ValueError(f"证据权重 {name} 非法：{raw!r}") from exc
        if number < 0 or number != number or number in (float("inf"), float("-inf")):
            raise ValueError(f"证据权重 {name} 必须为非负有限数")
        resolved[name] = number
    return EvidenceWeights(**resolved)


def combine_evidence(
    bundle: FeatureBundle | FeatureVector,
    weights: EvidenceWeights | None = None,
) -> float:
    """把特征融合为 [0, 1] 原始分数；权重非负并按总和归一化。"""
    effective = DEFAULT_EVIDENCE_WEIGHTS if weights is None else weights
    if isinstance(bundle, FeatureVector):
        feature = feature_vector_to_bundle(bundle)
        synteny = _clamp(bundle.synteny_score)
    else:
        feature = bundle
        synteny = 0.0
    signals = {
        "arg": _clamp(feature.arg_strength),
        "marker": _clamp(feature.marker_strength),
        "abundance": _clamp(feature.abundance_fit),
        "mge": _clamp(feature.mge_signal),
        "mrg": _clamp(feature.mrg_signal),
        "domain": _clamp(feature.domain_consistency),
        "synteny": synteny,
    }
    values = {
        "arg": effective.arg,
        "marker": effective.marker,
        "abundance": effective.abundance,
        "mge": effective.mge,
        "mrg": effective.mrg,
        "domain": effective.domain,
        "synteny": effective.synteny,
    }
    total = sum(max(0.0, value) for value in values.values())
    if total <= 0:
        return 0.0
    raw = sum(max(0.0, values[name]) * signals[name] for name in signals)
    return _clamp(raw / total)


def _pava_points(pairs: Sequence[tuple[float, float]]) -> tuple[CalibrationPoint, ...]:
    """用 pool adjacent violators 算法拟合并行单调回归曲线。"""
    blocks: list[dict[str, float]] = []
    for score, label in sorted(pairs, key=lambda item: item[0]):
        if blocks and abs(blocks[-1]["end"] - score) < 1e-12:
            blocks[-1]["end"] = score
            blocks[-1]["total"] += label
            blocks[-1]["count"] += 1.0
        else:
            blocks.append(
                {"start": score, "end": score, "total": label, "count": 1.0}
            )
    index = 0
    while index < len(blocks) - 1:
        current = blocks[index]
        following = blocks[index + 1]
        if current["total"] / current["count"] <= following["total"] / following["count"] + 1e-12:
            index += 1
            continue
        current["end"] = following["end"]
        current["total"] += following["total"]
        current["count"] += following["count"]
        del blocks[index + 1]
        index = max(0, index - 1)
    points: list[CalibrationPoint] = []
    for block in blocks:
        probability = _clamp(block["total"] / block["count"])
        points.append(CalibrationPoint(block["start"], probability))
        points.append(CalibrationPoint(block["end"], probability))
    return tuple(points)


def _sklearn_points(pairs: Sequence[tuple[float, float]]) -> tuple[CalibrationPoint, ...] | None:
    """可选 sklearn 分支；导入或拟合失败时返回 None。"""
    try:
        from sklearn.isotonic import IsotonicRegression
    except Exception:
        return None
    try:
        model = IsotonicRegression(increasing=True, out_of_bounds="clip")
        model.fit([score for score, _ in pairs], [label for _, label in pairs])
        return tuple(
            CalibrationPoint(float(score), _clamp(probability))
            for score, probability in zip(model.X_thresholds_, model.y_thresholds_)
        )
    except Exception:
        return None


def fit_calibration_model(
    records: Sequence[ValidationRecord | tuple[float, Any] | Sequence[Any]],
    *,
    prefer_sklearn: bool = True,
) -> CalibrationModel:
    """优先用 sklearn 等距回归，缺失或失败时使用纯 Python PAVA。"""
    pairs = _validation_pairs(records)
    if not pairs:
        return CalibrationModel(backend="heuristic")
    if prefer_sklearn:
        points = _sklearn_points(pairs)
        if points:
            return CalibrationModel(points=points, backend="sklearn")
    return CalibrationModel(points=_pava_points(pairs), backend="pure_python")


__all__ = [
    "DEFAULT_EVIDENCE_WEIGHTS",
    "CalibrationPoint",
    "CalibrationModel",
    "EvidenceWeights",
    "combine_evidence",
    "feature_vector_to_bundle",
    "fit_calibration_model",
    "load_weights",
]
