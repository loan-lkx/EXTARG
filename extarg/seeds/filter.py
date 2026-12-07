"""Candidate probe filtering utilities."""

from __future__ import annotations

from typing import Any, List, Set, Tuple

from extarg.seeds.probe import Probe

_COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A"}


def _reverse_complement(seq: str) -> str:
    """Return the reverse complement of a DNA sequence.

    Args:
        seq: Input DNA sequence.

    Returns:
        Reverse-complemented sequence.
    """
    return "".join(_COMPLEMENT.get(b, b) for b in reversed(seq))


def _longest_homopolymer(seq: str) -> int:
    """Return the length of the longest homopolymer run in a sequence.

    Args:
        seq: Input sequence.

    Returns:
        Length of the longest contiguous run of identical bases.
    """
    if not seq:
        return 0
    best = 1
    cur = 1
    for i in range(1, len(seq)):
        if seq[i] == seq[i - 1]:
            cur += 1
            if cur > best:
                best = cur
        else:
            cur = 1
    return best


def _longest_contiguous_match(a: str, b: str) -> int:
    """Return the length of the longest contiguous exact match between strings.

    Args:
        a: First sequence.
        b: Second sequence.

    Returns:
        Length of the longest contiguous matching substring.
    """
    if not a or not b:
        return 0
    m = len(b)
    prev = [0] * (m + 1)
    best = 0
    for i in range(1, len(a) + 1):
        curr = [0] * (m + 1)
        ai = a[i - 1]
        prev_row = prev
        for j in range(1, m + 1):
            if ai == b[j - 1]:
                val = prev_row[j - 1] + 1
                curr[j] = val
                if val > best:
                    best = val
        prev = curr
    return best


def filter_low_complexity(
    probes: List[Probe],
    max_homopolymer: int = 6,
    min_gc: float = 0.3,
    max_gc: float = 0.7,
) -> List[Probe]:
    """Filter probes by homopolymer length and GC content.

    Args:
        probes: Candidate probes to filter.
        max_homopolymer: Maximum allowed homopolymer run length.
        min_gc: Minimum allowed GC content (inclusive).
        max_gc: Maximum allowed GC content (inclusive).

    Returns:
        Probes that pass low-complexity and GC constraints.
    """
    res: List[Probe] = []
    for p in probes:
        if _longest_homopolymer(p.seq) > max_homopolymer:
            continue
        gc = p.gc_content
        if gc < min_gc or gc > max_gc:
            continue
        res.append(p)
    return res


def filter_redundant(probes: List[Probe]) -> List[Probe]:
    """Remove probes with duplicate sequences, keeping the first occurrence.

    Args:
        probes: Candidate probes to filter.

    Returns:
        Probes with unique sequences in original order.
    """
    seen: Set[str] = set()
    res: List[Probe] = []
    for p in probes:
        if p.seq in seen:
            continue
        seen.add(p.seq)
        res.append(p)
    return res


def filter_self_complementary(
    probes: List[Probe],
    max_self_match: int = 4,
) -> List[Probe]:
    """Filter probes with long contiguous self-complementary matches.

    Args:
        probes: Candidate probes to filter.
        max_self_match: Maximum allowed contiguous match length between a probe
            and its reverse complement.

    Returns:
        Probes whose self-complementary match length does not exceed
        ``max_self_match``.
    """
    res: List[Probe] = []
    for p in probes:
        rc = _reverse_complement(p.seq)
        if _longest_contiguous_match(p.seq, rc) > max_self_match:
            continue
        res.append(p)
    return res


def deduplicate_probes(probes: List[Probe]) -> List[Probe]:
    """Remove duplicate probes by sequence, source reference, and position.

    Args:
        probes: Candidate probes to deduplicate.

    Returns:
        Probes with unique ``(seq, source_ref, position)`` keys in original order.
    """
    seen: Set[Tuple[str, str, int]] = set()
    res: List[Probe] = []
    for p in probes:
        key = (p.seq, p.source_ref, p.position)
        if key in seen:
            continue
        seen.add(key)
        res.append(p)
    return res


_FILTER_PROBES: List[Probe] = []
_LOWCOMP_MAX_HOMOPOLYMER = 6
_LOWCOMP_MIN_GC = 0.3
_LOWCOMP_MAX_GC = 0.7
_SELF_MAX_MATCH = 4


def _init_filter_worker(
    probes: List[Probe],
    max_homopolymer: int,
    min_gc: float,
    max_gc: float,
    max_self_match: int,
) -> None:
    """向 fork 子进程或串行兜底注入只读探针表与过滤阈值。"""
    import os

    global _FILTER_PROBES, _LOWCOMP_MAX_HOMOPOLYMER, _LOWCOMP_MIN_GC
    global _LOWCOMP_MAX_GC, _SELF_MAX_MATCH
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    _FILTER_PROBES = probes
    _LOWCOMP_MAX_HOMOPOLYMER = int(max_homopolymer)
    _LOWCOMP_MIN_GC = float(min_gc)
    _LOWCOMP_MAX_GC = float(max_gc)
    _SELF_MAX_MATCH = int(max_self_match)


def _low_complexity_index_chunk(indices: List[int]) -> List[int]:
    """返回一个分块中通过低复杂度/GC 过滤的索引，保持原顺序。"""
    return [
        index
        for index in indices
        if _keeps_low_complexity(_FILTER_PROBES[index])
    ]


def _keeps_low_complexity(probe: Probe) -> bool:
    if _longest_homopolymer(probe.seq) > _LOWCOMP_MAX_HOMOPOLYMER:
        return False
    gc = probe.gc_content
    return _LOWCOMP_MIN_GC <= gc <= _LOWCOMP_MAX_GC


def _self_complementary_index_chunk(indices: List[int]) -> List[int]:
    """返回一个分块中通过自互补过滤的索引，保持原顺序。"""
    kept: List[int] = []
    for index in indices:
        seq = _FILTER_PROBES[index].seq
        rc = _reverse_complement(seq)
        if _longest_contiguous_match(seq, rc) > _SELF_MAX_MATCH:
            continue
        kept.append(index)
    return kept


def _parallel_keep(
    probes: List[Probe],
    chunk_func: Any,
    workers: int,
    *,
    max_homopolymer: int,
    min_gc: float,
    max_gc: float,
    max_self_match: int,
) -> List[Probe]:
    """按索引分块并行过滤，并按原始顺序回填保留探针。"""
    from extarg.common.parallel import chunked, ordered_map

    chunk_size = max(64, (len(probes) + workers * 8 - 1) // (workers * 8))
    chunks = chunked(list(range(len(probes))), chunk_size)
    parts = ordered_map(
        chunk_func,
        chunks,
        workers,
        initializer=_init_filter_worker,
        initargs=(probes, max_homopolymer, min_gc, max_gc, max_self_match),
    )
    kept: List[int] = []
    for part in parts:
        kept.extend(part)
    return [probes[index] for index in kept]


def apply_filters(
    probes: List[Probe],
    max_homopolymer: int = 6,
    min_gc: float = 0.3,
    max_gc: float = 0.7,
    remove_self_complementary: bool = True,
    max_self_match: int = 4,
    workers: int = 1,
) -> List[Probe]:
    """Apply the probe filtering pipeline.

    Args:
        probes: Candidate probes to filter.
        max_homopolymer: Maximum allowed homopolymer run length.
        min_gc: Minimum allowed GC content (inclusive).
        max_gc: Maximum allowed GC content (inclusive).
        remove_self_complementary: Whether to apply self-complementarity filtering.
        max_self_match: Maximum allowed contiguous self-complementary match length.
        workers: Worker processes for the order-independent filters. Values above
            1 use fork on Linux and fall back to serial elsewhere.

    Returns:
        Filtered probes in stable order.
    """
    workers = max(1, int(workers or 1))
    probes = deduplicate_probes(probes)
    if workers > 1 and len(probes) > 1:
        probes = _parallel_keep(
            probes,
            _low_complexity_index_chunk,
            workers,
            max_homopolymer=max_homopolymer,
            min_gc=min_gc,
            max_gc=max_gc,
            max_self_match=max_self_match,
        )
    else:
        probes = filter_low_complexity(
            probes, max_homopolymer=max_homopolymer, min_gc=min_gc, max_gc=max_gc
        )
    probes = filter_redundant(probes)
    if remove_self_complementary:
        if workers > 1 and len(probes) > 1:
            probes = _parallel_keep(
                probes,
                _self_complementary_index_chunk,
                workers,
                max_homopolymer=max_homopolymer,
                min_gc=min_gc,
                max_gc=max_gc,
                max_self_match=max_self_match,
            )
        else:
            probes = filter_self_complementary(probes, max_self_match=max_self_match)
    return probes
