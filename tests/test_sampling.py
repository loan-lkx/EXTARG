"""分层采样模块的打分、抽样与统计测试（数据全部内嵌构造）。"""

from __future__ import annotations

import pytest

from extarg.common.fastx import FastxRecord
from extarg.common.sampling import (
    SampledRecord,
    random_subsample,
    representative_score,
    sample_stats,
    stratified_sample,
)


def test_representative_score_common_kmers() -> None:
    """所有 k-mer 在参考库中高频出现时分数低。"""
    record = FastxRecord("common", "ACGTACGTACGT", None, "@common")
    counts = {"ACG": 100, "CGT": 100, "GTA": 100, "TAC": 100}
    assert representative_score(record, counts, k=3) == pytest.approx(0.01)


def test_representative_score_rare_kmers() -> None:
    """k-mer 缺席参考库时按 f=1 计，分数为 1；部分缺席时取几何平均。"""
    record = FastxRecord("rare", "ACGTACGTACGT", None, "@rare")
    assert representative_score(record, {}, k=3) == 1.0
    assert representative_score(record, {"ACG": 100}, k=3) == pytest.approx(
        100 ** (-3 / 10)
    )


def test_representative_score_no_valid_kmers() -> None:
    """全 N 或短于 k 的读段返回 0.0。"""
    all_n = FastxRecord("n", "NNNN", None, "@n")
    too_short = FastxRecord("s", "AC", None, "@s")
    assert representative_score(all_n, {}, k=3) == 0.0
    assert representative_score(too_short, {}, k=3) == 0.0


def test_stratified_sample_topk() -> None:
    """取分数最高的 target_count 条并赋予 0 起始的 rank。"""
    records = [
        FastxRecord("common1", "CCCC", None, "@common1"),
        FastxRecord("rare1", "AAAA", None, "@rare1"),
        FastxRecord("common2", "CCCC", None, "@common2"),
        FastxRecord("rare2", "AAAA", None, "@rare2"),
        FastxRecord("common3", "CCCC", None, "@common3"),
    ]
    sampled = stratified_sample(records, {"CCC": 100}, 2, k=3)
    assert [item.record.id for item in sampled] == ["rare1", "rare2"]
    assert [item.rank for item in sampled] == [0, 1]
    assert [item.score for item in sampled] == [1.0, 1.0]


def test_stratified_sample_insufficient() -> None:
    """有效读段不足 target_count 时返回全部有效读段。"""
    records = [
        FastxRecord("rare", "AAAA", None, "@rare"),
        FastxRecord("common", "CCCC", None, "@common"),
    ]
    sampled = stratified_sample(records, {"CCC": 100}, 5, k=3)
    assert [item.record.id for item in sampled] == ["rare", "common"]
    assert [item.rank for item in sampled] == [0, 1]


def test_stratified_sample_zero_target() -> None:
    """target_count<=0 时返回空列表。"""
    records = [FastxRecord("rare", "AAAA", None, "@rare")]
    assert stratified_sample(records, {}, 0, k=3) == []
    assert stratified_sample(records, {}, -1, k=3) == []


def test_stratified_sample_score_filter() -> None:
    """min_score 与 max_score 按闭区间边界过滤。"""
    records = [
        FastxRecord("rare", "AAAA", None, "@rare"),
        FastxRecord("common", "CCCC", None, "@common"),
    ]
    counts = {"CCC": 100}
    high = stratified_sample(records, counts, 5, k=3, min_score=0.5)
    assert [item.record.id for item in high] == ["rare"]

    low = stratified_sample(records, counts, 5, k=3, max_score=0.5)
    assert [item.record.id for item in low] == ["common"]


def test_random_subsample_reproducible() -> None:
    """相同 seed 的两次随机抽样结果一致。"""
    records = [FastxRecord(f"r{index}", "ACGT", None, f"@r{index}") for index in range(5)]
    first = random_subsample(records, 3, seed=7)
    second = random_subsample(records, 3, seed=7)
    assert [record.id for record in first] == [record.id for record in second]
    assert len(first) == 3


def test_sample_stats_empty() -> None:
    """空采样结果的数值字段为 0。"""
    stats = sample_stats([])
    assert stats == {
        "count": 0,
        "mean_score": 0.0,
        "median_score": 0.0,
        "min_score": 0.0,
        "max_score": 0.0,
        "total_bases": 0,
        "mean_len": 0.0,
    }


def test_sample_stats_nonempty() -> None:
    """分数与长度统计按手工计算值核对。"""
    sampled = [
        SampledRecord(FastxRecord("a", "ACGT", None, "@a"), 1.0, 0),
        SampledRecord(FastxRecord("b", "ACGTAC", None, "@b"), 0.01, 1),
    ]
    stats = sample_stats(sampled)
    assert stats["count"] == 2
    assert stats["mean_score"] == pytest.approx(0.505)
    assert stats["median_score"] == pytest.approx(0.505)
    assert stats["min_score"] == pytest.approx(0.01)
    assert stats["max_score"] == pytest.approx(1.0)
    assert stats["total_bases"] == 10
    assert stats["mean_len"] == pytest.approx(5.0)
