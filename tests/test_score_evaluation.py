"""score 评估指标、ROC AUC、校准可靠性与真值/预测读取测试。"""

from __future__ import annotations

from pathlib import Path

import pytest

from extarg.score import evaluation


def test_binary_metrics_confusion_and_scores() -> None:
    """固定阈值下混淆矩阵与派生指标计算正确。"""
    metrics = evaluation.binary_metrics(
        [True, True, False, False],
        [0.9, 0.4, 0.3, 0.1],
        threshold=0.5,
    )
    assert metrics.true_positive == 1
    assert metrics.false_negative == 1
    assert metrics.true_negative == 2
    assert metrics.false_positive == 0
    assert metrics.precision == pytest.approx(1.0)
    assert metrics.recall == pytest.approx(0.5)
    assert metrics.specificity == pytest.approx(1.0)
    assert metrics.f1 == pytest.approx(2 / 3)
    assert metrics.accuracy == pytest.approx(0.75)
    assert metrics.balanced_accuracy == pytest.approx(0.75)
    assert metrics.mcc == pytest.approx(2 / (12**0.5))


def test_binary_metrics_handles_empty_predicted_positive() -> None:
    """没有预测阳性时 precision/f1 归零而不报错。"""
    metrics = evaluation.binary_metrics([False, False], [0.1, 0.2], threshold=0.5)
    assert metrics.precision == 0.0
    assert metrics.f1 == 0.0
    assert metrics.specificity == pytest.approx(1.0)


def test_roc_auc_perfect_reversed_and_single_class() -> None:
    """AUC 对完全可分、完全反向与单类别输入分别给出 1、0、None。"""
    assert evaluation.roc_auc([True, True, False, False], [0.9, 0.8, 0.2, 0.1]) == pytest.approx(1.0)
    assert evaluation.roc_auc([True, True, False, False], [0.1, 0.2, 0.8, 0.9]) == pytest.approx(0.0)
    assert evaluation.roc_auc([False, False], [0.1, 0.2]) is None


def test_roc_auc_handles_ties() -> None:
    """并列分数按平均秩处理，结果落在 (0.5, 1) 之间。"""
    auc = evaluation.roc_auc([True, False, True, False], [0.5, 0.5, 0.9, 0.1])
    assert auc is not None
    assert 0.5 < auc < 1.0


def test_calibration_report_perfect_bins() -> None:
    """完全校准的分箱给出 0 ECE/MCE。"""
    report = evaluation.calibration_report(
        [False, False, True, True], [0.0, 0.0, 1.0, 1.0], n_bins=2
    )
    assert report.n_bins == 2
    assert report.expected_calibration_error == pytest.approx(0.0)
    assert report.maximum_calibration_error == pytest.approx(0.0)
    assert report.bins[0].count == 2
    assert report.bins[1].fraction_positive == pytest.approx(1.0)


def test_load_truth_and_prediction_tables(tmp_path: Path) -> None:
    """真值与预测表可读取，预测重复位点取最大值且跳过空分数。"""
    truth_path = tmp_path / "truth.tsv"
    truth_path.write_text(
        "locus_id\ttrue_label\nA\ttrue\nB\t0\nC\tmaybe\n", encoding="utf-8"
    )
    prediction_path = tmp_path / "predictions.tsv"
    prediction_path.write_text(
        "contig_id\tfinal_confidence\nA\t0.3\nA\t0.8\nB\tNA\n", encoding="utf-8"
    )
    truth = evaluation.load_truth_table(truth_path)
    predictions = evaluation.load_prediction_table(prediction_path)
    assert truth == {"A": True, "B": False}
    assert predictions == {"A": pytest.approx(0.8)}


def test_load_truth_table_requires_columns(tmp_path: Path) -> None:
    """缺少必填列时抛出 ValueError。"""
    path = tmp_path / "truth.tsv"
    path.write_text("locus_id\nA\n", encoding="utf-8")
    with pytest.raises(ValueError, match="true_label"):
        evaluation.load_truth_table(path)


def test_evaluate_predictions_counts_missing_as_negative() -> None:
    """真值中缺失的预测按阴性计入，漏检的正例成为假阴性。"""
    report = evaluation.evaluate_predictions(
        {"a": True, "b": True, "c": False},
        {"a": 0.9, "c": 0.1},
        threshold=0.5,
    )
    assert report["support"] == 3
    assert report["missing_predictions"] == 1
    assert report["metrics"]["true_positive"] == 1
    assert report["metrics"]["false_negative"] == 1
    assert report["metrics"]["true_negative"] == 1


def test_evaluate_predictions_rejects_empty_truth() -> None:
    """空真值表无法评估。"""
    with pytest.raises(ValueError):
        evaluation.evaluate_predictions({}, {})


def test_load_records_capture_optional_sample(tmp_path: Path) -> None:
    """记录读取函数保留可选 sample 列。"""
    truth_path = tmp_path / "truth.tsv"
    truth_path.write_text(
        "locus_id\ttrue_label\tsample\nA\ttrue\tS1\nB\t0\tS2\n", encoding="utf-8"
    )
    prediction_path = tmp_path / "predictions.tsv"
    prediction_path.write_text(
        "contig_id\tfinal_confidence\tsample\nA\t0.9\tS1\nB\t0.2\tS2\n",
        encoding="utf-8",
    )
    truth_records = evaluation.load_truth_records(truth_path)
    prediction_records = evaluation.load_prediction_records(prediction_path)
    assert [record.sample for record in truth_records] == ["S1", "S2"]
    assert [record.sample for record in prediction_records] == ["S1", "S2"]


def test_evaluate_by_sample_reports_per_sample_and_pooled() -> None:
    """按样本给出独立指标，并附带合并指标。"""
    truth = [
        evaluation.TruthRecord("A", True, "S1"),
        evaluation.TruthRecord("B", False, "S1"),
        evaluation.TruthRecord("C", True, "S2"),
        evaluation.TruthRecord("D", False, "S2"),
    ]
    predictions = [
        evaluation.PredictionRecord("A", 0.9, "S1"),
        evaluation.PredictionRecord("B", 0.1, "S1"),
        evaluation.PredictionRecord("C", 0.2, "S2"),
        evaluation.PredictionRecord("D", 0.8, "S2"),
    ]
    report = evaluation.evaluate_by_sample(truth, predictions, threshold=0.5)
    assert report["evaluation_unit"] == "contig"
    assert set(report["per_sample"]) == {"S1", "S2"}
    assert report["per_sample"]["S1"]["metrics"]["true_positive"] == 1
    assert report["per_sample"]["S1"]["metrics"]["true_negative"] == 1
    assert report["per_sample"]["S2"]["metrics"]["false_negative"] == 1
    assert report["per_sample"]["S2"]["metrics"]["false_positive"] == 1
    assert report["pooled"]["support"] == 4
    assert report["pooled"]["roc_auc"] == pytest.approx(0.75)


def test_evaluate_by_sample_requires_sample_column_for_multi_sample() -> None:
    """多样本真值但预测缺 sample 列时拒绝以避免错配。"""
    truth = [
        evaluation.TruthRecord("A", True, "S1"),
        evaluation.TruthRecord("B", True, "S2"),
    ]
    predictions = [evaluation.PredictionRecord("A", 0.9, "")]
    with pytest.raises(ValueError, match="sample"):
        evaluation.evaluate_by_sample(truth, predictions)
