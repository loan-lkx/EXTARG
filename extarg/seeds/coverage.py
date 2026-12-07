"""Probe coverage evaluation against a minimizer index."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import List, Optional, Set

from extarg.seeds.index import MinimizerIndex, SeedHit, cluster_seed_hits, query_seeds
from extarg.seeds.probe import Probe

_DEFAULT_MAX_GAP = 50


@dataclass
class ProbeCoverage:
    """Coverage statistics for a probe against an indexed reference set.

    Attributes:
        probe: Evaluated probe.
        ref_id: Reference identifier associated with the evaluation.
        hit_count: Number of clustered hit groups.
        unique: Whether the probe has exactly one clustered hit group.
        covered_positions: Reference offsets covered by clustered hits.
    """

    probe: Probe
    ref_id: str
    hit_count: int
    unique: bool
    covered_positions: Set[int] = field(default_factory=set)

    @property
    def coverage_span(self) -> int:
        """Return the span of covered reference positions.

        Returns:
            ``max(covered_positions) - min(covered_positions) + 1`` when positions
            are present, otherwise ``0``.
        """
        if not self.covered_positions:
            return 0
        return max(self.covered_positions) - min(self.covered_positions) + 1


def _count_clusters_in_ref(hits: List[SeedHit], max_gap: int) -> int:
    """Count proximity clusters within a single reference hit list.

    Args:
        hits: Seed hits for one reference, sorted by reference offset.
        max_gap: Maximum allowed offset gap within a cluster.

    Returns:
        Number of clusters.
    """
    if not hits:
        return 0
    count = 1
    for prev, cur in zip(hits, hits[1:]):
        if cur.ref_offset - prev.ref_offset > max_gap:
            count += 1
    return count


def evaluate_probe_coverage(
    probe: Probe,
    index: MinimizerIndex,
    max_hits: int = 1,
) -> ProbeCoverage:
    """Evaluate coverage and uniqueness of a probe against a minimizer index.

    Args:
        probe: Probe to evaluate.
        index: Minimizer index of reference sequences.
        max_hits: Reserved parameter for compatibility with the current API.

    Returns:
        A ProbeCoverage object describing clustered hit count, uniqueness, and
        covered reference positions.
    """
    raw_hits = list(query_seeds(index, probe.seq))
    grouped = cluster_seed_hits(raw_hits, max_gap=_DEFAULT_MAX_GAP)

    hit_count = 0
    covered_positions: Set[int] = set()
    for ref_hits in grouped.values():
        hit_count += _count_clusters_in_ref(ref_hits, _DEFAULT_MAX_GAP)
        for h in ref_hits:
            covered_positions.add(h.ref_offset)

    unique = hit_count == 1
    if grouped:
        ref_id = next(iter(grouped))
    else:
        ref_id = probe.source_ref

    return ProbeCoverage(
        probe=probe,
        ref_id=ref_id,
        hit_count=hit_count,
        unique=unique,
        covered_positions=covered_positions,
    )


def batch_evaluate_coverage(
    probes: List[Probe],
    index: MinimizerIndex,
    max_hits: int = 1,
) -> List[ProbeCoverage]:
    """Evaluate coverage for a list of probes.

    Args:
        probes: Probes to evaluate.
        index: Minimizer index of reference sequences.
        max_hits: Reserved parameter for compatibility with the current API.

    Returns:
        A list of ProbeCoverage objects in the same order as the input probes.
    """
    return [evaluate_probe_coverage(p, index, max_hits=max_hits) for p in probes]


def filter_by_coverage(
    coverages: List[ProbeCoverage],
    require_unique: bool = True,
    min_span: Optional[int] = None,
    max_span: Optional[int] = None,
) -> List[Probe]:
    """Filter probes based on coverage evaluation results.

    Args:
        coverages: Coverage results to filter.
        require_unique: If True, keep only probes marked as unique.
        min_span: Minimum allowed coverage span, inclusive. If None, no lower
            bound is applied.
        max_span: Maximum allowed coverage span, inclusive. If None, no upper
            bound is applied.

    Returns:
        Probes that satisfy the coverage constraints in original order.
    """
    result: List[Probe] = []
    for cov in coverages:
        if require_unique and not cov.unique:
            continue
        span = cov.coverage_span
        if min_span is not None and span < min_span:
            continue
        if max_span is not None and span > max_span:
            continue
        result.append(cov.probe)
    return result


_COVERAGE_PROBES: List[Probe] = []
_COVERAGE_INDEX: Optional[MinimizerIndex] = None
_COVERAGE_MAX_HITS = 1
_COVERAGE_REQUIRE_UNIQUE = True
_COVERAGE_MIN_SPAN: Optional[int] = None
_COVERAGE_MAX_SPAN: Optional[int] = None


def _init_coverage_worker(
    probes: List[Probe],
    index: MinimizerIndex,
    max_hits: int,
    require_unique: bool,
    min_span: Optional[int],
    max_span: Optional[int],
) -> None:
    """向 fork 子进程注入只读探针表与索引（fork 下不产生额外序列化）。"""
    import os

    global _COVERAGE_PROBES, _COVERAGE_INDEX, _COVERAGE_MAX_HITS
    global _COVERAGE_REQUIRE_UNIQUE, _COVERAGE_MIN_SPAN, _COVERAGE_MAX_SPAN
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    _COVERAGE_PROBES = probes
    _COVERAGE_INDEX = index
    _COVERAGE_MAX_HITS = int(max_hits)
    _COVERAGE_REQUIRE_UNIQUE = bool(require_unique)
    _COVERAGE_MIN_SPAN = min_span
    _COVERAGE_MAX_SPAN = max_span


def _coverage_index_chunk(indices: List[int]) -> List[tuple]:
    """评估一个索引分块，只返回通过覆盖过滤的紧凑结果。"""
    results: List[tuple] = []
    for position in indices:
        coverage = evaluate_probe_coverage(
            _COVERAGE_PROBES[position], _COVERAGE_INDEX, max_hits=_COVERAGE_MAX_HITS
        )
        if _COVERAGE_REQUIRE_UNIQUE and not coverage.unique:
            continue
        span = coverage.coverage_span
        if _COVERAGE_MIN_SPAN is not None and span < _COVERAGE_MIN_SPAN:
            continue
        if _COVERAGE_MAX_SPAN is not None and span > _COVERAGE_MAX_SPAN:
            continue
        results.append(
            (
                position,
                coverage.ref_id,
                coverage.hit_count,
                coverage.unique,
                tuple(sorted(coverage.covered_positions)),
            )
        )
    return results


def parallel_kept_coverages(
    probes: List[Probe],
    index: MinimizerIndex,
    workers: int,
    *,
    max_hits: int = 1,
    require_unique: bool = True,
    min_span: Optional[int] = None,
    max_span: Optional[int] = None,
) -> tuple[List[Probe], List[ProbeCoverage]]:
    """并行评估覆盖并直接返回保序的保留探针与覆盖对象。"""
    from extarg.common.parallel import chunked, ordered_map

    if not probes:
        return [], []
    chunk_size = max(256, (len(probes) + workers * 8 - 1) // (workers * 8))
    chunks = chunked(list(range(len(probes))), chunk_size)
    parts = ordered_map(
        _coverage_index_chunk,
        chunks,
        workers,
        initializer=_init_coverage_worker,
        initargs=(probes, index, max_hits, require_unique, min_span, max_span),
    )
    kept_probes: List[Probe] = []
    kept_coverages: List[ProbeCoverage] = []
    for part in parts:
        for position, ref_id, hit_count, unique, positions in part:
            probe = probes[position]
            kept_probes.append(probe)
            kept_coverages.append(
                ProbeCoverage(
                    probe=probe,
                    ref_id=ref_id,
                    hit_count=hit_count,
                    unique=unique,
                    covered_positions=set(positions),
                )
            )
    return kept_probes, kept_coverages

