"""受控 k-mer 邻域招募：从种子读段逐跳扩展邻近读段。

以种子读段（通常是 ARG 招募得到的 queries.fasta）末端的 k-mer 为边界，流式
扫描原始 reads，按共享 k-mer 数命中后逐跳向外扩展。每一轮只看上一轮新入选
读段的末端 k-mer，因此半径以“跳”为单位，可用 ``max_rounds`` 控制扩展距离，
用 ``max_reads`` 限制内存上限。

为让局部组装能真正接上，入选读段会按与边界一致的方向写出：若正向命中更多
则原样输出，若反向互补命中更多则输出反向互补序列。输出把种子与新增邻域读段
合并为单个 FASTA，供局部组装直接使用。
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Iterator, Sequence

from extarg.common.fastx import FastxRecord, read_fastx
from extarg.common.kmer import kmers_of

_COMPLEMENT = str.maketrans("ACGTacgt", "TGCAtgca")


@dataclass(frozen=True)
class NeighborhoodStats:
    """邻域扩展统计。

    Attributes:
        seed_reads: 种子 FASTA 中去重后的读段数。
        recruited_reads: 新增招募的邻域读段数。
        rounds: 实际执行的扩展轮数。
        scanned_reads: 所有轮次累计扫描的读段次数（含重复扫描）。
        stopped_reason: 停止原因，``radius`` / ``cap`` / ``exhausted``。
    """

    seed_reads: int
    recruited_reads: int
    rounds: int
    scanned_reads: int
    stopped_reason: str


@dataclass(frozen=True)
class NeighborhoodResult:
    """邻域扩展产物：合并后的 FASTA 路径与统计。"""

    output: Path
    stats: NeighborhoodStats


def _iter_records(path: Path) -> Iterator[FastxRecord]:
    """流式读取 FASTA/FASTQ，关闭默认质控以便保留短读段。"""
    return read_fastx(str(path), min_len=1, max_n_ratio=1.0, trim_q=0)


def _reverse_complement(seq: str) -> str:
    """返回序列的反向互补。"""
    return seq.translate(_COMPLEMENT)[::-1]


def _boundary_kmers(seq: str, k: int, flank: int) -> set[str]:
    """提取序列首尾 ``flank`` 个碱基内的正向 k-mer 作为延伸边界。"""
    if len(seq) < k:
        return set()
    edge = max(k, flank)
    left = seq[:edge]
    right = seq[-edge:]
    codes = set(kmers_of(left, k))
    if right != left:
        codes.update(kmers_of(right, k))
    return codes


def _count_orientations(
    seq: str, k: int, forward: set[str], reverse: set[str]
) -> tuple[int, int]:
    """分别统计正向序列与正向/反向边界的共享 k-mer 数。"""
    forward_hits = 0
    reverse_hits = 0
    for kmer in kmers_of(seq, k):
        if kmer in forward:
            forward_hits += 1
        if kmer in reverse:
            reverse_hits += 1
    return forward_hits, reverse_hits


def _same_file(left: Path, right: Path) -> bool:
    """判断两个路径是否指向同一文件；忽略无法解析的路径。"""
    try:
        return left.resolve() == right.resolve()
    except OSError:
        return False


def _add_frontier(
    seq: str,
    k: int,
    flank: int,
    forward: set[str],
    reverse: set[str],
) -> None:
    """把一条定向序列的末端 k-mer 及其反向互补并入下一轮边界。"""
    boundary = _boundary_kmers(seq, k, flank)
    forward.update(boundary)
    reverse.update(_reverse_complement(kmer) for kmer in boundary)


def expand_neighborhood(
    seed_path: Path,
    read_paths: Sequence[Path],
    output: Path,
    *,
    k: int = 31,
    flank: int | None = None,
    min_support: int = 2,
    max_rounds: int = 1,
    max_reads: int | None = None,
) -> NeighborhoodResult:
    """从种子读段出发，按 k-mer 共享逐跳招募邻近读段并写出合并 FASTA。

    Args:
        seed_path: 种子读段 FASTA/FASTQ（通常为 ARG 招募得到的 queries.fasta）。
        read_paths: 原始 reads 文件列表，流式扫描以寻找邻近读段。
        output: 合并种子与邻域读段的输出 FASTA。
        k: 边界 k-mer 长度。
        flank: 首尾参与边界计算的碱基数，默认 ``2 * k``。
        min_support: 判定邻近所需的最少共享 k-mer 数。
        max_rounds: 扩展轮数，即邻域半径（以跳为单位）。
        max_reads: 输出读段总数上限（含种子）；``None`` 表示不限制。

    Returns:
        NeighborhoodResult：输出路径与统计。

    Raises:
        ValueError: k/轮数/支持度非法、种子为空，或输出路径与输入冲突。
    """
    if k <= 0:
        raise ValueError(f"k 必须为正整数：{k}")
    if min_support <= 0:
        raise ValueError(f"min_support 必须为正整数：{min_support}")
    if max_rounds <= 0:
        raise ValueError(f"max_rounds 必须为正整数：{max_rounds}")
    if max_reads is not None and max_reads <= 0:
        raise ValueError(f"max_reads 必须为正整数或 None：{max_reads}")
    for path in (seed_path, *read_paths):
        if _same_file(output, path):
            raise ValueError(f"输出路径不能覆盖输入读段：{output}")
    edge = max(k, int(flank or 2 * k))

    seen: set[str] = set()
    forward: set[str] = set()
    reverse: set[str] = set()
    seed_count = 0
    recruited = 0
    scanned = 0
    rounds = 0
    stopped_reason = "radius"

    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", encoding="utf-8", newline="\n") as handle:
        for record in _iter_records(seed_path):
            if record.id in seen:
                continue
            seen.add(record.id)
            handle.write(f">{record.id}\n{record.seq}\n")
            _add_frontier(record.seq, k, edge, forward, reverse)
            seed_count += 1
        if seed_count == 0:
            raise ValueError(f"种子读段为空：{seed_path}")
        if max_reads is not None and seed_count >= max_reads:
            stopped_reason = "cap"
        else:
            for _ in range(max_rounds):
                rounds += 1
                next_forward: set[str] = set()
                next_reverse: set[str] = set()
                added = 0
                for path in read_paths:
                    for record in _iter_records(path):
                        scanned += 1
                        if record.id in seen:
                            continue
                        forward_hits, reverse_hits = _count_orientations(
                            record.seq, k, forward, reverse
                        )
                        if max(forward_hits, reverse_hits) < min_support:
                            continue
                        seq = record.seq
                        if reverse_hits > forward_hits:
                            seq = _reverse_complement(seq)
                        seen.add(record.id)
                        handle.write(f">{record.id}\n{seq}\n")
                        _add_frontier(seq, k, edge, next_forward, next_reverse)
                        added += 1
                        recruited += 1
                        if max_reads is not None and seed_count + recruited >= max_reads:
                            stopped_reason = "cap"
                            break
                    if stopped_reason == "cap":
                        break
                if stopped_reason == "cap":
                    break
                if added == 0:
                    stopped_reason = "exhausted"
                    break
                forward = next_forward
                reverse = next_reverse

    stats = NeighborhoodStats(
        seed_reads=seed_count,
        recruited_reads=recruited,
        rounds=rounds,
        scanned_reads=scanned,
        stopped_reason=stopped_reason,
    )
    return NeighborhoodResult(output=output, stats=stats)
