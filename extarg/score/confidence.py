"""独立归属置信分档与验证集校准入口；不参与归属判定。"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from typing import Any

from extarg.score import model
from extarg.score.features import FeatureBundle, ValidationRecord

HIGH_CONFIDENCE_THRESHOLD = 0.7
MEDIUM_CONFIDENCE_THRESHOLD = 0.4
_TRUE_LABELS = frozenset({"true", "1", "yes", "y", "t", "positive"})
_FALSE_LABELS = frozenset({"false", "0", "no", "n", "f", "negative"})


@dataclass(frozen=True)
class ConfidenceGrade:
    """归属置信等级及其依据。"""

    grade: str
    value: float
    basis: str
    tier: str = ""
    backend: str = "heuristic"


def _clamp(value: Any) -> float:
    """把数值钳位到 [0, 1]，异常值返回 0。"""
    try:
        number = float(value)
    except (TypeError, ValueError):
        return 0.0
    if number != number or number in (float("inf"), float("-inf")):
        return 0.0
    return min(1.0, max(0.0, number))


def _label_bool(value: Any) -> bool | None:
    """把标注归一化为布尔值。"""
    if isinstance(value, bool):
        return value
    if isinstance(value, (int, float)):
        if value == 1:
            return True
        if value == 0:
            return False
        return None
    text = str(value).strip().lower()
    if text in _TRUE_LABELS:
        return True
    if text in _FALSE_LABELS:
        return False
    return None


def _validation_labels(
    validation_records: Sequence[ValidationRecord | tuple[float, Any] | Sequence[Any]],
) -> list[bool]:
    """提取验证集标签，忽略无法解析的记录。"""
    labels: list[bool] = []
    for record in validation_records:
        value: Any = None
        if isinstance(record, ValidationRecord):
            value = record.true_label
        elif isinstance(record, (tuple, list)) and len(record) >= 2:
            value = record[1]
        label = _label_bool(value)
        if label is not None:
            labels.append(label)
    return labels


def build_calibration_table(
    validation_records: Sequence[ValidationRecord | tuple[float, Any] | Sequence[Any]],
) -> dict[str, float]:
    """由验证标注统计分档边界与正例率，供向后兼容调用。"""
    labels = _validation_labels(validation_records)
    positive_rate = sum(1 for label in labels if label) / len(labels) if labels else 0.0
    return {
        "high": HIGH_CONFIDENCE_THRESHOLD,
        "medium": MEDIUM_CONFIDENCE_THRESHOLD,
        "count": float(len(labels)),
        "positive_rate": round(positive_rate, 6),
    }


def confidence_tier(value: float, thresholds: Mapping[str, float] | None = None) -> str:
    """按高/中阈值把置信数值划入 high/medium/low。"""
    number = _clamp(value)
    high = _clamp((thresholds or {}).get("high", HIGH_CONFIDENCE_THRESHOLD))
    medium = _clamp((thresholds or {}).get("medium", MEDIUM_CONFIDENCE_THRESHOLD))
    if high < medium:
        high, medium = medium, high
    if number >= high:
        return "high"
    if number >= medium:
        return "medium"
    return "low"


def calibrate_confidence(
    raw_score: float | None,
    features: FeatureBundle | None = None,
    calibration_table: Mapping[str, float] | None = None,
    *,
    validation_records: Sequence[ValidationRecord | tuple[float, Any] | Sequence[Any]] | None = None,
    use_sklearn: bool = True,
) -> ConfidenceGrade:
    """用验证集校准置信数值并分级；无验证集时保持启发式行为。"""
    value = raw_score
    if value is None and features is not None:
        value = model.combine_evidence(features)
    value = _clamp(value)
    backend = "heuristic"
    basis = "heuristic:no_validation"

    if validation_records:
        calibrated = model.fit_calibration_model(
            validation_records, prefer_sklearn=use_sklearn
        )
        if calibrated.points:
            value = calibrated.predict(value)
            backend = calibrated.backend
            basis = f"calibrated:{backend}:n={len(validation_records)}"
        else:
            basis = "heuristic:invalid_validation"

    tier = confidence_tier(value, calibration_table)
    return ConfidenceGrade(
        grade=tier,
        value=value,
        basis=basis,
        tier=tier,
        backend=backend,
    )


__all__ = [
    "HIGH_CONFIDENCE_THRESHOLD",
    "MEDIUM_CONFIDENCE_THRESHOLD",
    "ConfidenceGrade",
    "build_calibration_table",
    "calibrate_confidence",
    "confidence_tier",
]
