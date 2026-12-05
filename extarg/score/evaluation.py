"""验证集评估：二分类指标、ROC AUC 与置信度校准可靠性统计。

本模块只消费“真值标注表”和“预测分数表”，不参与归属判定，也不改写
``attribution_result.tsv``。真值表必须同时包含正例与反例（覆盖全部待评估
位点）；预测表中缺失的位点按分数 0.0（预测为阴性）计入，以如实反映漏检。
"""

from __future__ import annotations

import csv
import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

NA = "NA"
TRUTH_REQUIRED_FIELDS: tuple[str, ...] = ("locus_id", "true_label")
DEFAULT_THRESHOLD = 0.5
DEFAULT_BINS = 10
_TRUE_LABELS = frozenset({"true", "1", "yes", "y", "t", "positive", "pos"})
_FALSE_LABELS = frozenset({"false", "0", "no", "n", "f", "negative", "neg"})
_SCORE_COLUMNS: tuple[str, ...] = (
    "final_confidence",
    "calibrated_confidence",
    "raw_score",
    "score",
)
_LOCUS_COLUMNS: tuple[str, ...] = ("locus_id", "contig_id")


@dataclass(frozen=True)
class TruthRecord:
    """带标注的单个位点记录，可选所属样本。"""

    locus_id: str
    true_label: bool
    sample: str = ""


@dataclass(frozen=True)
class PredictionRecord:
    """单个位点的分数记录，可选所属样本。"""

    locus_id: str
    score: float
    sample: str = ""


@dataclass(frozen=True)
class BinaryMetrics:
    """固定阈值下的二分类混淆矩阵与派生指标。"""

    threshold: float
    true_positive: int
    false_positive: int
    true_negative: int
    false_negative: int
    precision: float
    recall: float
    specificity: float
    f1: float
    accuracy: float
    balanced_accuracy: float
    mcc: float

    @property
    def support(self) -> int:
        """返回参与评估的样本总数。"""
        return (
            self.true_positive
            + self.false_positive
            + self.true_negative
            + self.false_negative
        )

    def as_dict(self) -> dict[str, Any]:
        """返回可直接 JSON 序列化的字典。"""
        return {
            "threshold": self.threshold,
            "true_positive": self.true_positive,
            "false_positive": self.false_positive,
            "true_negative": self.true_negative,
            "false_negative": self.false_negative,
            "support": self.support,
            "precision": self.precision,
            "recall": self.recall,
            "specificity": self.specificity,
            "f1": self.f1,
            "accuracy": self.accuracy,
            "balanced_accuracy": self.balanced_accuracy,
            "mcc": self.mcc,
        }


@dataclass(frozen=True)
class ReliabilityBin:
    """置信度可靠性分箱中的单个区间。"""

    lower: float
    upper: float
    count: int
    mean_score: float | None
    fraction_positive: float | None

    def as_dict(self) -> dict[str, Any]:
        """返回可直接 JSON 序列化的字典。"""
        return {
            "lower": self.lower,
            "upper": self.upper,
            "count": self.count,
            "mean_score": self.mean_score,
            "fraction_positive": self.fraction_positive,
        }


@dataclass(frozen=True)
class CalibrationReport:
    """置信度校准可靠性统计与误差。"""

    n_bins: int
    expected_calibration_error: float
    maximum_calibration_error: float
    bins: tuple[ReliabilityBin, ...] = field(default_factory=tuple)

    def as_dict(self) -> dict[str, Any]:
        """返回可直接 JSON 序列化的字典。"""
        return {
            "n_bins": self.n_bins,
            "expected_calibration_error": self.expected_calibration_error,
            "maximum_calibration_error": self.maximum_calibration_error,
            "bins": [item.as_dict() for item in self.bins],
        }


def parse_label(value: Any) -> bool | None:
    """把常见真值标注解析为布尔值，无法解析返回 None。"""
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


def _safe_float(value: Any) -> float | None:
    """解析可空浮点，缺失或非有限值返回 None。"""
    if value is None:
        return None
    text = str(value).strip()
    if text in ("", ".", NA, "na"):
        return None
    try:
        number = float(text)
    except ValueError:
        return None
    if number != number or number in (float("inf"), float("-inf")):
        return None
    return number


def _clamp01(value: float) -> float:
    """把数值钳位到 [0, 1]。"""
    return min(1.0, max(0.0, float(value)))


def _safe_div(numerator: float, denominator: float) -> float:
    """安全除法，分母为 0 时返回 0.0。"""
    return numerator / denominator if denominator else 0.0


def load_truth_table(path: str | Path) -> dict[str, bool]:
    """读取真值 TSV，返回 ``locus_id -> true_label`` 映射。"""
    source = Path(path)
    with source.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        header = tuple(reader.fieldnames or ())
        missing = [name for name in TRUTH_REQUIRED_FIELDS if name not in header]
        if missing:
            raise ValueError(f"真值表缺少必填列：{', '.join(missing)}")
        truth: dict[str, bool] = {}
        for row in reader:
            locus_id = str(row.get("locus_id", "")).strip()
            label = parse_label(row.get("true_label"))
            if not locus_id or label is None:
                continue
            truth[locus_id] = label
    return truth


def load_prediction_table(
    path: str | Path,
    *,
    locus_column: str | None = None,
    score_column: str | None = None,
) -> dict[str, float]:
    """读取预测 TSV，返回 ``locus_id -> score`` 映射（重复位点取最大值）。"""
    source = Path(path)
    with source.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        header = tuple(reader.fieldnames or ())
        resolved_locus = _resolve_column(header, locus_column, _LOCUS_COLUMNS, "位点标识")
        resolved_score = _resolve_column(header, score_column, _SCORE_COLUMNS, "分数")
        predictions: dict[str, float] = {}
        for row in reader:
            locus_id = str(row.get(resolved_locus, "")).strip()
            score = _safe_float(row.get(resolved_score))
            if not locus_id or score is None:
                continue
            clamped = _clamp01(score)
            previous = predictions.get(locus_id)
            predictions[locus_id] = clamped if previous is None else max(previous, clamped)
    return predictions


def _optional_column(header: Sequence[str], candidates: Sequence[str]) -> str | None:
    """在表头中查找可选列，缺失时返回 None。"""
    for name in candidates:
        if name in header:
            return name
    return None


def load_truth_records(path: str | Path) -> list[TruthRecord]:
    """读取真值 TSV 为记录列表，支持可选 ``sample`` 列。"""
    source = Path(path)
    records: list[TruthRecord] = []
    with source.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        header = tuple(reader.fieldnames or ())
        missing = [name for name in TRUTH_REQUIRED_FIELDS if name not in header]
        if missing:
            raise ValueError(f"真值表缺少必填列：{', '.join(missing)}")
        sample_column = _optional_column(header, ("sample", "sample_id"))
        for row in reader:
            locus_id = str(row.get("locus_id", "")).strip()
            label = parse_label(row.get("true_label"))
            if not locus_id or label is None:
                continue
            sample = str(row.get(sample_column, "")).strip() if sample_column else ""
            records.append(TruthRecord(locus_id=locus_id, true_label=label, sample=sample))
    return records


def load_prediction_records(
    path: str | Path,
    *,
    locus_column: str | None = None,
    score_column: str | None = None,
) -> list[PredictionRecord]:
    """读取预测 TSV 为记录列表，支持可选 ``sample`` 列。"""
    source = Path(path)
    records: list[PredictionRecord] = []
    with source.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        header = tuple(reader.fieldnames or ())
        resolved_locus = _resolve_column(header, locus_column, _LOCUS_COLUMNS, "位点标识")
        resolved_score = _resolve_column(header, score_column, _SCORE_COLUMNS, "分数")
        sample_column = _optional_column(header, ("sample", "sample_id"))
        for row in reader:
            locus_id = str(row.get(resolved_locus, "")).strip()
            score = _safe_float(row.get(resolved_score))
            if not locus_id or score is None:
                continue
            sample = str(row.get(sample_column, "")).strip() if sample_column else ""
            records.append(
                PredictionRecord(
                    locus_id=locus_id,
                    score=_clamp01(score),
                    sample=sample,
                )
            )
    return records


def _resolve_column(
    header: Sequence[str],
    requested: str | None,
    defaults: Sequence[str],
    description: str,
) -> str:
    """按显式指定或候选默认列解析列名。"""
    if requested:
        if requested not in header:
            raise ValueError(f"预测表缺少{description}列：{requested}")
        return requested
    for name in defaults:
        if name in header:
            return name
    raise ValueError(f"预测表缺少{description}列，候选：{', '.join(defaults)}")


def binary_metrics(
    y_true: Sequence[bool],
    y_score: Sequence[float],
    threshold: float = DEFAULT_THRESHOLD,
) -> BinaryMetrics:
    """在给定阈值下计算混淆矩阵与 precision/recall/F1 等指标。"""
    if len(y_true) != len(y_score):
        raise ValueError("y_true 与 y_score 长度必须一致")
    if not y_true:
        raise ValueError("评估至少需要一条标注记录")
    cutoff = float(threshold)
    tp = fp = tn = fn = 0
    for label, score in zip(y_true, y_score):
        predicted = float(score) >= cutoff
        if label and predicted:
            tp += 1
        elif label and not predicted:
            fn += 1
        elif not label and predicted:
            fp += 1
        else:
            tn += 1
    precision = _safe_div(tp, tp + fp)
    recall = _safe_div(tp, tp + fn)
    specificity = _safe_div(tn, tn + fp)
    f1 = _safe_div(2 * precision * recall, precision + recall)
    accuracy = _safe_div(tp + tn, len(y_true))
    balanced = (recall + specificity) / 2.0
    denominator = math.sqrt(
        float(tp + fp) * float(tp + fn) * float(tn + fp) * float(tn + fn)
    )
    mcc = 0.0 if denominator == 0 else (tp * tn - fp * fn) / denominator
    return BinaryMetrics(
        threshold=cutoff,
        true_positive=tp,
        false_positive=fp,
        true_negative=tn,
        false_negative=fn,
        precision=precision,
        recall=recall,
        specificity=specificity,
        f1=f1,
        accuracy=accuracy,
        balanced_accuracy=balanced,
        mcc=mcc,
    )


def roc_auc(y_true: Sequence[bool], y_score: Sequence[float]) -> float | None:
    """用秩和（Mann-Whitney U）法计算 ROC AUC；单一类别返回 None。"""
    if len(y_true) != len(y_score):
        raise ValueError("y_true 与 y_score 长度必须一致")
    n = len(y_true)
    positives = sum(1 for label in y_true if label)
    negatives = n - positives
    if positives == 0 or negatives == 0:
        return None
    scores = [float(score) for score in y_score]
    order = sorted(range(n), key=lambda index: scores[index])
    ranks = [0.0] * n
    index = 0
    while index < n:
        end = index
        while end + 1 < n and scores[order[end + 1]] == scores[order[index]]:
            end += 1
        average_rank = (index + end) / 2.0 + 1.0
        for position in range(index, end + 1):
            ranks[order[position]] = average_rank
        index = end + 1
    positive_rank_sum = sum(ranks[i] for i in range(n) if y_true[i])
    auc = (
        positive_rank_sum - positives * (positives + 1) / 2.0
    ) / (positives * negatives)
    return _clamp01(auc)


def calibration_report(
    y_true: Sequence[bool],
    y_score: Sequence[float],
    n_bins: int = DEFAULT_BINS,
) -> CalibrationReport:
    """按等宽置信区间统计可靠性分箱、ECE 与 MCE。"""
    if len(y_true) != len(y_score):
        raise ValueError("y_true 与 y_score 长度必须一致")
    if not y_true:
        raise ValueError("评估至少需要一条标注记录")
    bins = max(1, int(n_bins))
    buckets: list[list[tuple[float, bool]]] = [[] for _ in range(bins)]
    for label, score in zip(y_true, y_score):
        clamped = _clamp01(float(score))
        slot = min(bins - 1, int(clamped * bins))
        buckets[slot].append((clamped, bool(label)))
    total = len(y_true)
    rows: list[ReliabilityBin] = []
    ece = 0.0
    mce = 0.0
    for slot, items in enumerate(buckets):
        lower = slot / bins
        upper = (slot + 1) / bins
        if items:
            mean_score = sum(score for score, _ in items) / len(items)
            fraction_positive = sum(1 for _, label in items if label) / len(items)
            gap = abs(fraction_positive - mean_score)
            ece += len(items) / total * gap
            mce = max(mce, gap)
        else:
            mean_score = None
            fraction_positive = None
        rows.append(
            ReliabilityBin(
                lower=lower,
                upper=upper,
                count=len(items),
                mean_score=mean_score,
                fraction_positive=fraction_positive,
            )
        )
    return CalibrationReport(
        n_bins=bins,
        expected_calibration_error=ece,
        maximum_calibration_error=mce,
        bins=tuple(rows),
    )


def evaluate_predictions(
    truth: Mapping[str, bool],
    predictions: Mapping[str, float],
    *,
    threshold: float = DEFAULT_THRESHOLD,
    n_bins: int = DEFAULT_BINS,
) -> dict[str, Any]:
    """把真值与预测对齐后返回指标、AUC 与校准报告。"""
    if not truth:
        raise ValueError("真值表为空，无法评估")
    locus_ids = sorted(truth)
    y_true: list[bool] = []
    y_score: list[float] = []
    missing = 0
    for locus_id in locus_ids:
        label = bool(truth[locus_id])
        score = predictions.get(locus_id)
        if score is None:
            missing += 1
            score = 0.0
        y_true.append(label)
        y_score.append(_clamp01(float(score)))
    metrics = binary_metrics(y_true, y_score, threshold)
    auc = roc_auc(y_true, y_score)
    calibration = calibration_report(y_true, y_score, n_bins)
    return {
        "support": len(locus_ids),
        "positives": sum(1 for label in y_true if label),
        "negatives": sum(1 for label in y_true if not label),
        "missing_predictions": missing,
        "metrics": metrics.as_dict(),
        "roc_auc": auc,
        "calibration": calibration.as_dict(),
    }


def _index_predictions(
    records: Sequence[PredictionRecord],
) -> dict[tuple[str, str], float]:
    """按 (样本, 位点) 建立索引，重复位点取最大分数。"""
    index: dict[tuple[str, str], float] = {}
    for record in records:
        key = (record.sample, record.locus_id)
        previous = index.get(key)
        index[key] = record.score if previous is None else max(previous, record.score)
    return index


def evaluate_by_sample(
    truth_records: Sequence[TruthRecord],
    prediction_records: Sequence[PredictionRecord],
    *,
    threshold: float = DEFAULT_THRESHOLD,
    n_bins: int = DEFAULT_BINS,
    evaluation_unit: str = "contig",
) -> dict[str, Any]:
    """按样本输出独立指标（主结果），并附带全部样本合并的全局指标（辅助）。"""
    if not truth_records:
        raise ValueError("真值表为空，无法评估")
    truth_samples = {record.sample for record in truth_records}
    prediction_samples = {record.sample for record in prediction_records}
    has_named_sample = any(sample for sample in prediction_samples)
    if not has_named_sample and len(truth_samples) > 1:
        raise ValueError(
            "真值含多个样本但预测表缺少 sample 列；请按样本分别评估或补充 sample 列"
        )
    if not has_named_sample:
        sole_sample = next(iter(truth_samples))
        prediction_records = [
            PredictionRecord(record.locus_id, record.score, sole_sample)
            for record in prediction_records
        ]
    index = _index_predictions(prediction_records)

    per_sample: dict[str, Any] = {}
    for sample in sorted(truth_samples):
        truth_map = {
            record.locus_id: record.true_label
            for record in truth_records
            if record.sample == sample
        }
        prediction_map = {
            locus_id: score
            for (prediction_sample, locus_id), score in index.items()
            if prediction_sample == sample
        }
        per_sample[sample or "default"] = evaluate_predictions(
            truth_map,
            prediction_map,
            threshold=threshold,
            n_bins=n_bins,
        )

    pooled_truth = {
        f"{record.sample}\x1f{record.locus_id}": record.true_label
        for record in truth_records
    }
    pooled_predictions = {
        f"{sample}\x1f{locus_id}": score
        for (sample, locus_id), score in index.items()
    }
    pooled = evaluate_predictions(
        pooled_truth,
        pooled_predictions,
        threshold=threshold,
        n_bins=n_bins,
    )
    return {
        "evaluation_unit": evaluation_unit,
        "per_sample": per_sample,
        "pooled": pooled,
    }


__all__ = [
    "DEFAULT_BINS",
    "DEFAULT_THRESHOLD",
    "TRUTH_REQUIRED_FIELDS",
    "BinaryMetrics",
    "CalibrationReport",
    "PredictionRecord",
    "ReliabilityBin",
    "TruthRecord",
    "binary_metrics",
    "calibration_report",
    "evaluate_by_sample",
    "evaluate_predictions",
    "load_prediction_records",
    "load_prediction_table",
    "load_truth_records",
    "load_truth_table",
    "parse_label",
    "roc_auc",
]
