"""Bidirectional seed-anchored extension on local de Bruijn graphs."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any, List, Optional, Sequence, Set

from extarg.assemble.contigs import LocalContig
from extarg.assemble.graph import DEFAULT_KMER_SIZE, DeBruijnGraph, build_de_bruijn

from extarg.assemble.pathex import PathConstraint
from extarg.common.fastx import ReadFiles, SequenceRecord
from extarg.seeds.probe import Probe

DEFAULT_MAX_RADIUS = 5000
DEFAULT_MIN_FLANK_COVERAGE = 1
DEFAULT_MAX_BRANCHES = 1


class SeedNotFoundError(ValueError):
    """Raised when a seed anchor cannot be located in the local graph."""


@dataclass
class WalkResult:

    """Result of a bidirectional walk from a seed probe.

    Attributes:
        probe_id: Identifier of the probe used as anchor.
        upstream_seq: Upstream extension sequence without seed overlap.
        downstream_seq: Downstream extension sequence without seed overlap.
        total_extended: Total number of extended bases.
        target_extend_len: Target total extension length.
        probe_seq: Seed probe sequence.
    """

    probe_id: str
    upstream_seq: str
    downstream_seq: str
    total_extended: int
    target_extend_len: int
    probe_seq: str

    @property
    def assembled_seq(self) -> str:
        """Return the assembled sequence including flanks and probe.

        Returns:
            Concatenation of upstream sequence, probe sequence, and downstream
            sequence.
        """
        return self.upstream_seq + self.probe_seq + self.downstream_seq

    @property
    def is_complete(self) -> bool:
        """Return whether the target extension length is reached.

        Returns:
            True if ``total_extended`` is greater than or equal to
            ``target_extend_len``.
        """
        return self.total_extended >= self.target_extend_len


def walk_step(
    graph: DeBruijnGraph,
    current_node: str,
    direction: str,
    visited: Set[str],
    min_step_coverage: int = 1,
) -> Optional[str]:
    """Advance one step from a node in the specified direction.

    Args:
        graph: Local de Bruijn graph to traverse.
        current_node: Current (k-1)-mer node label.
        direction: Traversal direction, either ``"upstream"`` or ``"downstream"``.
        visited: Node labels that must not be revisited.
        min_step_coverage: Minimum edge coverage required for a step.

    Returns:
        The next node label, or None if no valid step is available.
    """
    if direction == "downstream":
        candidates = []
        for succ in graph.successors(current_node):
            if succ in visited:
                continue
            cov = graph.edge_counts.get((current_node, succ), 0)
            if cov >= min_step_coverage:
                candidates.append((succ, cov))
    elif direction == "upstream":
        candidates = []
        for pred in graph.predecessors(current_node):
            if pred in visited:
                continue
            cov = graph.edge_counts.get((pred, current_node), 0)
            if cov >= min_step_coverage:
                candidates.append((pred, cov))
    else:
        return None

    if not candidates:
        return None
    candidates.sort(key=lambda item: (-item[1], item[0]))
    return candidates[0][0]


def bidirectional_walk(
    graph: DeBruijnGraph,
    probe: Probe,
    max_steps: int = 100,
    min_step_coverage: int = 1,
    target_extend_len: int = 1000,
) -> WalkResult:
    """Extend upstream and downstream from a probe anchor in a de Bruijn graph.

    Args:
        graph: Local de Bruijn graph to traverse.
        probe: Seed probe providing the anchor sequence.
        max_steps: Maximum number of extension steps per direction.
        min_step_coverage: Minimum edge coverage required for each step.
        target_extend_len: Target total extension length.

    Returns:
        A WalkResult containing upstream and downstream extension sequences.
    """
    seq = probe.seq
    k = probe.k
    if k <= 1 or len(seq) < k:
        return WalkResult(
            probe_id=probe.probe_id,
            upstream_seq="",
            downstream_seq="",
            total_extended=0,
            target_extend_len=target_extend_len,
            probe_seq=seq,
        )

    prefix = seq[: k - 1]
    suffix = seq[-(k - 1) :]
    visited: Set[str] = {prefix, suffix}

    downstream_parts: List[str] = []
    cur = suffix
    steps = 0
    while steps < max_steps:
        nxt = walk_step(graph, cur, "downstream", visited, min_step_coverage)
        if nxt is None:
            break
        downstream_parts.append(nxt[-1])
        visited.add(nxt)
        cur = nxt
        steps += 1

    upstream_chars: List[str] = []
    cur = prefix
    steps = 0
    while steps < max_steps:
        nxt = walk_step(graph, cur, "upstream", visited, min_step_coverage)
        if nxt is None:
            break
        upstream_chars.append(nxt[0])
        visited.add(nxt)
        cur = nxt
        steps += 1

    upstream_seq = "".join(reversed(upstream_chars))
    downstream_seq = "".join(downstream_parts)
    total_extended = len(upstream_seq) + len(downstream_seq)
    return WalkResult(
        probe_id=probe.probe_id,
        upstream_seq=upstream_seq,
        downstream_seq=downstream_seq,
        total_extended=total_extended,
        target_extend_len=target_extend_len,
        probe_seq=seq,
    )


def walk_all_probes(
    graph: DeBruijnGraph,
    probes: List[Probe],
    max_steps: int = 100,
    min_step_coverage: int = 1,
    target_extend_len: int = 1000,
) -> List[WalkResult]:
    """Run bidirectional walks for a list of probes.

    Args:
        graph: Local de Bruijn graph to traverse.
        probes: Seed probes to extend.
        max_steps: Maximum number of extension steps per direction.
        min_step_coverage: Minimum edge coverage required for each step.
        target_extend_len: Target total extension length.

    Returns:
        A list of WalkResult objects in the same order as the input probes.
    """
    return [
        bidirectional_walk(
            graph,
            probe,
            max_steps=max_steps,
            min_step_coverage=min_step_coverage,
            target_extend_len=target_extend_len,
        )
        for probe in probes
    ]


# Legacy stubs retained for compatibility with existing modules.


@dataclass(frozen=True)
class ExtensionResult:
    """Result of a seed extension round."""

    contig: SequenceRecord
    rounds: int
    incomplete: bool = False
    coverage: float = 0.0


def _read_sources(
    reads: ReadFiles | str | Path | Sequence[Any],
) -> ReadFiles | str | Path | Sequence[Any]:
    """Normalize read inputs accepted by the de Bruijn builder."""
    if isinstance(reads, ReadFiles):
        return [source for source in (reads.r1, reads.r2) if source is not None]
    return reads


def _extend_direction(
    graph: DeBruijnGraph,
    start: str,
    direction: str,
    min_coverage: int,
    max_steps: int,
) -> tuple[str, int, int, bool]:
    """Extend one direction until branch, low coverage, or radius limit."""
    visited: Set[str] = {start}
    current = start
    chars: List[str] = []
    coverage_values: List[int] = []
    steps = 0
    stopped_at_branch = False
    while steps < max_steps:
        if direction == "downstream":
            candidates = [
                (node, graph.edge_counts.get((current, node), 0))
                for node in graph.successors(current)
                if node not in visited
            ]
        elif direction == "upstream":
            candidates = [
                (node, graph.edge_counts.get((node, current), 0))
                for node in graph.predecessors(current)
                if node not in visited
            ]
        else:
            break
        candidates = [item for item in candidates if item[1] >= min_coverage]
        if not candidates:
            break
        if len(candidates) > DEFAULT_MAX_BRANCHES:
            stopped_at_branch = True
            break
        nxt, coverage = sorted(candidates, key=lambda item: (-item[1], item[0]))[0]
        if direction == "downstream":
            chars.append(nxt[-1])
        else:
            chars.append(nxt[0])
        coverage_values.append(coverage)
        visited.add(nxt)
        current = nxt
        steps += 1

    sequence = "".join(chars) if direction == "downstream" else "".join(reversed(chars))
    average = sum(coverage_values) / len(coverage_values) if coverage_values else 0.0
    return sequence, steps, int(average), stopped_at_branch


def extend_from_seed(
    seed: SequenceRecord,
    reads: ReadFiles | str | Path | Sequence[Any],
    max_radius: int,
    constraint: PathConstraint,
    *,
    graph: Optional[DeBruijnGraph] = None,
) -> ExtensionResult:
    """Extend bidirectionally from a seed with branch and coverage guards."""
    seq = seed.sequence
    if graph is None:
        k = min(len(seq), DEFAULT_KMER_SIZE)
        if k <= 1:
            raise SeedNotFoundError(f"seed 过短，无法建图：{seed.identifier}")
        graph = build_de_bruijn(_read_sources(reads), k=k)
    else:
        k = graph.k
    if k <= 1:
        raise SeedNotFoundError(f"seed 过短，无法建图：{seed.identifier}")
    prefix = seq[: k - 1]
    suffix = seq[-(k - 1) :]
    if prefix not in graph.nodes or suffix not in graph.nodes:
        raise SeedNotFoundError(f"seed 不在局部图中：{seed.identifier}")

    min_coverage = max(1, int(constraint.flank_coverage))
    radius = max(0, int(max_radius))
    max_steps = max(0, min(radius, int(constraint.mate_distance) or radius))
    downstream, down_steps, down_cov, down_branch = _extend_direction(
        graph, suffix, "downstream", min_coverage, max_steps
    )
    upstream, up_steps, up_cov, up_branch = _extend_direction(
        graph, prefix, "upstream", min_coverage, max_steps
    )
    extended = len(upstream) + len(downstream)
    coverage_values = [value for value in (down_cov, up_cov) if value > 0]
    return ExtensionResult(
        contig=SequenceRecord(
            identifier=seed.identifier,
            sequence=upstream + seq + downstream,
        ),
        rounds=up_steps + down_steps,
        incomplete=extended < radius or down_branch or up_branch,
        coverage=sum(coverage_values) / len(coverage_values) if coverage_values else 0.0,
    )

