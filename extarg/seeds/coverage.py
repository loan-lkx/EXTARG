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
