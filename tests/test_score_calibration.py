"""score 置信度校准、三级分档与可选 sklearn 分支测试。"""

from __future__ import annotations

import sys
from pathlib import Path
from types import ModuleType
from typing import Any

import pytest

from extarg.score import confidence, model
from extarg.score.features import FeatureVector, ValidationRecord


def test_pure_python_calibration_is_monotone() -> None:
    """纯 Python 等距回归应在验证集上给出单调不减的置信度。"""
    records = [(0.1, False), (0.3, False), (0.7, True), (0.9, True)]
    calibrated = model.fit_calibration_model(records, prefer_sklearn=False)
    assert calibrated.backend == "pure_python"
    values = [calibrated.predict(value) for value in (0.1, 0.3, 0.7, 0.9)]
    assert values == sorted(values)
    assert values[0] < values[-1]
    assert all(0.0 <= value <= 1.0 for value in values)


def test_confidence_tier_boundaries() -> None:
    """高/中阈值边界分别归入 high/medium，其余归入 low。"""
    assert confidence.confidence_tier(0.7) == "high"
    assert confidence.confidence_tier(0.699999) == "medium"
    assert confidence.confidence_tier(0.4) == "medium"
    assert confidence.confidence_tier(0.399999) == "low"


def test_calibrate_confidence_uses_validation_records() -> None:
    """带验证集时输出校准数值、三级分类与后端依据。"""
    validation = [
        ValidationRecord("c1", False, raw_score=0.2),
        ValidationRecord("c2", True, raw_score=0.8),
    ]
    grade = confidence.calibrate_confidence(
        0.8,
        FeatureVector(),
        validation_records=validation,
        use_sklearn=False,
    )
    assert grade.value > 0.5
    assert grade.tier == "high"
    assert grade.grade == "high"
    assert grade.backend == "pure_python"
    assert "calibrated:pure_python:n=2" in grade.basis


def test_calibrate_confidence_falls_back_without_validation() -> None:
    """无验证集时保持启发式数值与分级，向后兼容。"""
    grade = confidence.calibrate_confidence(0.5, FeatureVector())
    assert grade.value == pytest.approx(0.5)
    assert grade.tier == "medium"
    assert grade.backend == "heuristic"
    assert grade.basis == "heuristic:no_validation"


def test_build_calibration_table_reports_labels() -> None:
    """兼容表保留固定阈值并统计验证标注。"""
    table = confidence.build_calibration_table(
        [ValidationRecord("c1", True), ValidationRecord("c2", False)]
    )
    assert table["high"] == pytest.approx(0.7)
    assert table["medium"] == pytest.approx(0.4)
    assert table["count"] == pytest.approx(2.0)
    assert table["positive_rate"] == pytest.approx(0.5)


def test_sklearn_is_optional_branch(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """提供 sklearn 时使用其等距回归分支。"""
    sklearn_module = ModuleType("sklearn")
    isotonic_module = ModuleType("sklearn.isotonic")

    class FakeIsotonicRegression:
        """最小 sklearn IsotonicRegression 兼容实现。"""

        def __init__(self, **kwargs: Any) -> None:
            self.kwargs = kwargs

        def fit(self, values: list[float], labels: list[float]) -> "FakeIsotonicRegression":
            """记录单调端点，供 predict 插值使用。"""
            self.X_thresholds_ = [min(values), max(values)]
            self.y_thresholds_ = [min(labels), max(labels)]
            return self

    isotonic_module.IsotonicRegression = FakeIsotonicRegression
    monkeypatch.setitem(sys.modules, "sklearn", sklearn_module)
    monkeypatch.setitem(sys.modules, "sklearn.isotonic", isotonic_module)
    calibrated = model.fit_calibration_model(
        [(0.1, False), (0.9, True)], prefer_sklearn=True
    )
    assert calibrated.backend == "sklearn"
    assert calibrated.predict(0.9) > calibrated.predict(0.1)


def test_missing_sklearn_uses_pure_python(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """sklearn 缺失时自动回退纯 Python 校准。"""
    monkeypatch.setitem(sys.modules, "sklearn", None)
    calibrated = model.fit_calibration_model(
        [(0.1, False), (0.9, True)], prefer_sklearn=True
    )
    assert calibrated.backend == "pure_python"


def test_load_weights_and_combine_evidence(tmp_path: Path) -> None:
    """权重 JSON 可覆盖默认配置，融合结果始终钳位。"""
    path = tmp_path / "weights.json"
    path.write_text('{"weights":{"arg":0.5,"synteny":0.25}}', encoding="utf-8")
    weights = model.load_weights(path)
    assert weights.arg == pytest.approx(0.5)
    score = model.combine_evidence(
        FeatureVector(arg_identity=0.9, arg_coverage=0.9, synteny_score=0.8), weights
    )
    assert 0.0 <= score <= 1.0
