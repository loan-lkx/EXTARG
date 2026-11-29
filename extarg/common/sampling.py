"""基于 k-mer 稀有度的分层采样：代表性打分、top-k 抽取与随机基线。

代表性分数为读段内各有效 k-mer 逆频率的几何平均值，分数越高表示读段越稀有。
分层采样按分数降序取前 target_count 条；随机子采样用固定种子保证可复现。
"""

from __future__ import annotations

import random
from collections.abc import Iterable, Iterator
from dataclasses import dataclass

import numpy as np

from extarg.common.fastx import FastxRecord, SequenceRecord
from extarg.common.kmer import kmers_of


@dataclass
class SampledRecord:
    """一条被抽中的读段及其代表性分数和排序位次。"""

    record: FastxRecord
    score: float
    rank: int


@dataclass(frozen=True)
class SamplePlan:
    """旧签名使用的抽样计划；保留以免破坏其他模块的导入。"""

    seed: int
    capacity: int
    keep_pairs: bool = True


@dataclass(frozen=True)
class SampleSummary:
    """旧签名使用的抽样汇总量。"""

    sampled_pairs: int
    total_pairs: int
    mean_read_length: float


def representative_score(
    record: FastxRecord,
    kmer_counts: dict[str, int],
    k: int = 21,
) -> float:
    """计算读段代表性分数：各 k-mer 逆频率 1/f 的几何平均值。"""
    log_inverses: list[float] = []
    for kmer in kmers_of(record.seq, k):
        frequency = kmer_counts.get(kmer, 1)
        if frequency <= 0:
            frequency = 1
        log_inverses.append(-float(np.log(frequency)))
    if not log_inverses:
        return 0.0
    return float(np.exp(np.mean(log_inverses)))


def stratified_sample(
    records: Iterable[FastxRecord],
    kmer_counts: dict[str, int],
    target_count: int,
    k: int = 21,
    min_score: float = 0.0,
    max_score: float = float("inf"),
) -> list[SampledRecord]:
    """按代表性分数降序抽取最稀有的 target_count 条读段并赋予 rank。"""
    if target_count <= 0:
        return []
    scored: list[tuple[FastxRecord, float]] = []
    for record in records:
        score = representative_score(record, kmer_counts, k)
        if score < min_score or score > max_score:
            continue
        scored.append((record, score))
    scored.sort(key=lambda item: item[1], reverse=True)
    return [
        SampledRecord(record=record, score=score, rank=rank)
        for rank, (record, score) in enumerate(scored[:target_count])
    ]


def random_subsample(
    records: Iterable[FastxRecord],
    target_count: int,
    seed: int = 42,
) -> list[FastxRecord]:
    """固定种子的简单随机抽样，作为分层采样的基线对照。

    TODO: 当前实现仍物化输入列表；超大数据集需改为蓄水池流式抽样。
    """
    if target_count <= 0:
        return []
    items = list(records)
    return random.Random(seed).sample(items, min(target_count, len(items)))


def sample_stats(sampled: list[SampledRecord]) -> dict[str, int | float]:
    """汇总采样结果的分数分布与碱基长度；空输入时数值字段为 0。"""
    count = len(sampled)
    if count == 0:
        return {
            "count": 0,
            "mean_score": 0.0,
            "median_score": 0.0,
            "min_score": 0.0,
            "max_score": 0.0,
            "total_bases": 0,
            "mean_len": 0.0,
        }
    scores = [item.score for item in sampled]
    total_bases = sum(len(item.record.seq) for item in sampled)
    return {
        "count": count,
        "mean_score": float(np.mean(scores)),
        "median_score": float(np.median(scores)),
        "min_score": float(min(scores)),
        "max_score": float(max(scores)),
        "total_bases": total_bases,
        "mean_len": total_bases / count,
    }


def reservoir_sample(
    records: Iterator[SequenceRecord], plan: SamplePlan
) -> tuple[list[SequenceRecord], SampleSummary]:
    """旧签名占位：固定种子蓄水池抽样，实现将在后续模块需要时补齐。"""
    raise NotImplementedError("reservoir_sample 将在 P0 阶段实现")


def extrapolate_depth(
    hits: int,
    summary: SampleSummary,
    unit_length: int,
    mate_count: int,
) -> float:
    """旧签名占位：由抽样命中外推为全样本深度。"""
    raise NotImplementedError("extrapolate_depth 将在 P0 阶段实现")
