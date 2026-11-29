"""Local de Bruijn graph construction, pruning, and bubble merging."""

from __future__ import annotations

from collections import deque
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

from extarg.assemble.contigs import LocalContig
from extarg.common.fastx import read_fastx

DEFAULT_KMER_SIZE = 31
DEFAULT_MIN_COVERAGE = 1
DEFAULT_MAX_TIP_LENGTH = 30
DEFAULT_MAX_BUBBLE_LENGTH = 100


@dataclass(frozen=True)
class GraphNode:

    """A graph node representing a k-mer identifier and coverage."""

    identifier: int
    coverage: float


@dataclass(frozen=True)
class GraphEdge:
    """A graph edge representing source, target, and coverage."""

    source: int
    target: int
    coverage: float


@dataclass(frozen=True)
class LocalGraph:
    """A local graph for a seed neighborhood."""

    nodes: Tuple[GraphNode, ...]
    edges: Tuple[GraphEdge, ...]


@dataclass(frozen=True)
class BubbleResolution:
    """Bubble resolution result with an explicit ambiguity flag."""

    graph: DeBruijnGraph
    ambiguous: bool


class DeBruijnGraph:

    """A local de Bruijn graph where k-mers are edges and (k-1)-mers are nodes."""

    def __init__(self, k: int = 31) -> None:
        """Initialize an empty de Bruijn graph.

        Args:
            k: k-mer length used to build graph edges.
        """
        self.k: int = k
        self.edges: Dict[str, Set[str]] = {}
        self.edge_counts: Dict[Tuple[str, str], int] = {}

    def add_sequence(self, seq: str, coverage: int = 1) -> None:
        """Add a sequence to the graph.

        Args:
            seq: Sequence to split into k-mers.
            coverage: Coverage increment applied to each traversed edge.

        Returns:
            None.
        """
        if len(seq) < self.k:
            return
        for i in range(len(seq) - self.k + 1):
            kmer = seq[i : i + self.k]
            left = kmer[:-1]
            right = kmer[1:]
            self.edges.setdefault(left, set()).add(right)
            self.edges.setdefault(right, self.edges.get(right, set()))
            key = (left, right)
            self.edge_counts[key] = self.edge_counts.get(key, 0) + coverage

    @property
    def nodes(self) -> Set[str]:
        """Return the set of all graph nodes.

        Returns:
            A set of all (k-1)-mer node labels present in the graph.
        """
        node_set: Set[str] = set(self.edges.keys())
        for succs in self.edges.values():
            node_set.update(succs)
        for left, right in self.edge_counts.keys():
            node_set.add(left)
            node_set.add(right)
        return node_set

    @property
    def num_edges(self) -> int:
        """Return the total number of edges.

        Returns:
            The number of directed edges in the graph.
        """
        return len(self.edge_counts)

    def successors(self, node: str) -> Set[str]:
        """Return successor nodes of a node.

        Args:
            node: Node label.

        Returns:
            A set of successor node labels.
        """
        return set(self.edges.get(node, set()))

    def predecessors(self, node: str) -> Set[str]:
        """Return predecessor nodes of a node.

        Args:
            node: Node label.

        Returns:
            A set of predecessor node labels.
        """
        preds: Set[str] = set()
        for (left, right), _ in self.edge_counts.items():
            if right == node:
                preds.add(left)
        return preds


def build_debruijn_graph(
    contigs: List[LocalContig],
    k: int = 31,
) -> DeBruijnGraph:
    """Build a de Bruijn graph from local contigs.

    Args:
        contigs: Local contigs providing sequences for graph construction.
        k: k-mer length used to build graph edges.

    Returns:
        A DeBruijnGraph containing edges from all provided contigs.
    """
    graph = DeBruijnGraph(k=k)
    for contig in contigs:
        graph.add_sequence(contig.seq, coverage=1)
    return graph


def _sequence_text(item: Any) -> Optional[str]:
    """Resolve a sequence string from supported local input objects."""
    if isinstance(item, str):
        return item
    if isinstance(item, LocalContig):
        return item.seq
    seq = getattr(item, "sequence", None)
    if isinstance(seq, str):
        return seq
    seq = getattr(item, "seq", None)
    if isinstance(seq, str):
        return seq
    return None


def build_de_bruijn(
    sequences: Sequence[Any] | str | Path,
    k: int = DEFAULT_KMER_SIZE,
) -> DeBruijnGraph:
    """Build a local de Bruijn graph from reads, contigs, or a FASTA path."""
    graph = DeBruijnGraph(k=k)
    if isinstance(sequences, (str, Path)):
        for record in read_fastx(str(sequences), min_len=1, max_n_ratio=1.0, trim_q=0):
            graph.add_sequence(record.seq, coverage=1)
        return graph
    for item in sequences:
        seq = _sequence_text(item)
        if seq is not None:
            graph.add_sequence(seq, coverage=1)
    return graph


def _copy_graph(graph: DeBruijnGraph) -> DeBruijnGraph:

    """Create a deep copy of a de Bruijn graph.

    Args:
        graph: Source graph.

    Returns:
        A new DeBruijnGraph with copied edges and edge counts.
    """
    new_graph = DeBruijnGraph(k=graph.k)
    for node, succs in graph.edges.items():
        new_graph.edges[node] = set(succs)
    for edge, count in graph.edge_counts.items():
        new_graph.edge_counts[edge] = count
    return new_graph


def prune_low_coverage(
    graph: DeBruijnGraph,
    min_coverage: int = 2,
) -> DeBruijnGraph:
    """Prune low-coverage edges and isolated nodes.

    Args:
        graph: Input de Bruijn graph.
        min_coverage: Minimum edge coverage required to keep an edge.

    Returns:
        A new pruned DeBruijnGraph. The input graph is not modified.
    """
    new_graph = DeBruijnGraph(k=graph.k)
    for (left, right), count in graph.edge_counts.items():
        if count < min_coverage:
            continue
        new_graph.edge_counts[(left, right)] = count
        new_graph.edges.setdefault(left, set()).add(right)
        new_graph.edges.setdefault(right, new_graph.edges.get(right, set()))

    # Remove isolated nodes (no in-edges and no out-edges).
    in_deg: Dict[str, int] = {}
    out_deg: Dict[str, int] = {}
    for left, right in new_graph.edge_counts.keys():
        out_deg[left] = out_deg.get(left, 0) + 1
        in_deg[right] = in_deg.get(right, 0) + 1
    keep: Set[str] = set()
    for node in set(list(new_graph.edges.keys()) + list(in_deg.keys()) + list(out_deg.keys())):
        if in_deg.get(node, 0) > 0 or out_deg.get(node, 0) > 0:
            keep.add(node)
    new_graph.edges = {n: s for n, s in new_graph.edges.items() if n in keep}
    for n in list(new_graph.edges.keys()):
        new_graph.edges[n] = {s for s in new_graph.edges[n] if s in keep}
    # Ensure nodes with outgoing remain present even if filtered oddly
    for left, right in new_graph.edge_counts.keys():
        new_graph.edges.setdefault(left, set())
        new_graph.edges.setdefault(right, set())
    return new_graph


def _path_edge_coverage(graph: DeBruijnGraph, path: List[str]) -> int:
    """Compute total coverage along a node path.

    Args:
        graph: Source graph.
        path: Ordered list of node labels.

    Returns:
        Sum of edge coverages along the path.
    """
    total = 0
    for i in range(len(path) - 1):
        total += graph.edge_counts.get((path[i], path[i + 1]), 0)
    return total


def _trace_bubble_path(
    graph: DeBruijnGraph, start: str, first_step: str, max_edges: int
) -> Optional[List[str]]:
    """Trace a simple path from a split node until a junction is reached.

    Args:
        graph: Source graph.
        start: Split node.
        first_step: First node on the branch.
        max_edges: Maximum number of edges allowed in the path.

    Returns:
        A node path including ``start`` and the terminal junction node, or None
        if the path exceeds the limit or forms an invalid cycle.
    """
    path = [start, first_step]
    visited: Set[str] = {start, first_step}
    cur = first_step
    while True:
        if len(path) - 1 > max_edges:
            return None
        preds = graph.predecessors(cur)
        succs = graph.successors(cur)
        if len(preds) == 1 and len(succs) == 1:
            nxt = next(iter(succs))
            if nxt in visited:
                return None
            path.append(nxt)
            visited.add(nxt)
            cur = nxt
            continue
        return path


def _remove_path(graph: DeBruijnGraph, path: List[str]) -> None:
    """Remove all edges of a path and clean isolated internal nodes.

    Args:
        graph: Graph to modify in place.
        path: Node path whose edges should be removed.

    Returns:
        None.
    """
    for i in range(len(path) - 1):
        forward = (path[i], path[i + 1])
        reverse = (path[i + 1], path[i])
        edge = forward if forward in graph.edge_counts else reverse
        if edge in graph.edge_counts:
            del graph.edge_counts[edge]
        if edge[0] in graph.edges:
            graph.edges[edge[0]].discard(edge[1])
        graph.edges.setdefault(edge[0], graph.edges.get(edge[0], set()))
        graph.edges.setdefault(edge[1], graph.edges.get(edge[1], set()))

    for n in path[1:-1]:
        indeg = len([1 for e in graph.edge_counts if e[1] == n])
        outdeg = len([1 for e in graph.edge_counts if e[0] == n])
        if indeg == 0 and outdeg == 0:
            graph.edges.pop(n, None)


def merge_bubbles(
    graph: DeBruijnGraph,
    max_bubble_length: int = 100,
) -> DeBruijnGraph:
    """Merge simple bubble structures in a de Bruijn graph.

    Args:
        graph: Input de Bruijn graph.
        max_bubble_length: Maximum number of edges allowed in each bubble path.

    Returns:
        A new graph with simple bubbles merged. The input graph is not modified.
    """
    new_graph = _copy_graph(graph)
    changed = True
    while changed:
        changed = False
        for node in sorted(new_graph.nodes):
            succs = sorted(new_graph.successors(node))
            if len(succs) != 2:
                continue
            p1 = _trace_bubble_path(new_graph, node, succs[0], max_bubble_length)
            p2 = _trace_bubble_path(new_graph, node, succs[1], max_bubble_length)
            if p1 is None or p2 is None:
                continue
            if len(p1) < 3 or len(p2) < 3:
                continue
            end = p1[-1]
            if p2[-1] != end or end == node:
                continue
            if len(p1) - 1 > max_bubble_length or len(p2) - 1 > max_bubble_length:
                continue
            preds_end = new_graph.predecessors(end)
            if set(preds_end) != {p1[-2], p2[-2]} or p1[-2] == p2[-2]:
                continue
            if set(p1[1:-1]) & set(p2[1:-1]):
                continue
            valid = True
            for path in (p1, p2):
                for n in path[1:-1]:
                    if len(new_graph.predecessors(n)) != 1 or len(new_graph.successors(n)) != 1:
                        valid = False
                        break
                if not valid:
                    break
            if not valid:
                continue

            c1 = _path_edge_coverage(new_graph, p1)
            c2 = _path_edge_coverage(new_graph, p2)
            remove_path = p2 if c1 >= c2 else p1
            _remove_path(new_graph, remove_path)
            changed = True
            break
    return new_graph


def _trace_tip(
    graph: DeBruijnGraph,
    start: str,
    direction: str,
    min_coverage: float,
    max_length: int,
) -> Optional[List[str]]:
    """Trace a low-coverage terminal tip without crossing coverage or length limits."""
    if direction == "downstream":
        if len(graph.predecessors(start)) != 0 or len(graph.successors(start)) != 1:
            return None
    elif direction == "upstream":
        if len(graph.successors(start)) != 0 or len(graph.predecessors(start)) != 1:
            return None
    else:
        return None

    path = [start]
    cur = start
    while len(path) - 1 < max_length:
        neighbors = sorted(
            graph.successors(cur) if direction == "downstream" else graph.predecessors(cur)
        )
        if len(neighbors) != 1:
            break
        nxt = neighbors[0]
        edge = (cur, nxt) if direction == "downstream" else (nxt, cur)
        if graph.edge_counts.get(edge, 0) >= min_coverage:
            return None
        path.append(nxt)
        cur = nxt
        forward = len(graph.successors(cur))
        backward = len(graph.predecessors(cur))
        if direction == "downstream" and forward > 1:
            break
        if direction == "upstream" and backward > 1:
            break
        if direction == "downstream" and backward > 1:
            break
        if direction == "upstream" and forward > 1:
            break
    return path if len(path) > 1 else None


def trim_tips(
    graph: DeBruijnGraph,
    min_coverage: float = DEFAULT_MIN_COVERAGE,
    max_tip_length: int = DEFAULT_MAX_TIP_LENGTH,
) -> DeBruijnGraph:
    """Trim terminal tips whose edges fall below the coverage floor."""
    new_graph = _copy_graph(graph)
    changed = True
    while changed:
        changed = False
        candidates: List[Tuple[str, str]] = []
        for node in sorted(new_graph.nodes):
            if len(new_graph.predecessors(node)) == 0 and len(new_graph.successors(node)) == 1:
                candidates.append((node, "downstream"))
            if len(new_graph.successors(node)) == 0 and len(new_graph.predecessors(node)) == 1:
                candidates.append((node, "upstream"))
        for node, direction in candidates:
            tip = _trace_tip(new_graph, node, direction, min_coverage, max_tip_length)
            if tip is None:
                continue
            _remove_path(new_graph, tip)
            changed = True
            break
    return new_graph


def _has_branching_bubble(graph: DeBruijnGraph, max_bubble_length: int) -> bool:
    """Return whether the graph still contains a simple branching bubble."""
    for node in sorted(graph.nodes):
        successors = sorted(graph.successors(node))
        if len(successors) < 2:
            continue
        traced = [
            _trace_bubble_path(graph, node, successor, max_bubble_length)
            for successor in successors
        ]
        valid = [path for path in traced if path is not None and len(path) >= 3]
        if len(valid) < 2:
            continue
        endpoints = {path[-1] for path in valid}
        if len(endpoints) != 1:
            continue
        return True
    return False


def resolve_bubbles(
    graph: DeBruijnGraph,
    max_bubble_length: int = DEFAULT_MAX_BUBBLE_LENGTH,
) -> BubbleResolution:
    """Resolve simple bubbles by coverage and flag unresolved branching bubbles."""
    resolved = merge_bubbles(graph, max_bubble_length=max_bubble_length)
    ambiguous = _has_branching_bubble(resolved, max_bubble_length)
    return BubbleResolution(resolved, ambiguous)


# Legacy stubs retained for compatibility with existing modules.



def build_debruijn_graph_legacy(reads: List[object], k: int) -> DeBruijnGraph:
    """Build a local graph from recruited reads using the canonical builder."""
    return build_de_bruijn(reads, k=k)


def trim_tips_legacy(graph: LocalGraph, coverage_floor: float) -> DeBruijnGraph:
    """Trim low-coverage tip branches from an id-based legacy graph."""
    converted = DeBruijnGraph(k=2)
    for edge in graph.edges:
        converted.edge_counts[(str(edge.source), str(edge.target))] = int(coverage_floor)
        converted.edges.setdefault(str(edge.source), set()).add(str(edge.target))
        converted.edges.setdefault(str(edge.target), set())
    return trim_tips(converted, min_coverage=coverage_floor + 1)


def merge_bubbles_legacy(graph: LocalGraph) -> DeBruijnGraph:
    """Merge simple bubble structures in an id-based legacy graph."""
    converted = DeBruijnGraph(k=2)
    for edge in graph.edges:
        converted.edge_counts[(str(edge.source), str(edge.target))] = max(1, int(edge.coverage))
        converted.edges.setdefault(str(edge.source), set()).add(str(edge.target))
        converted.edges.setdefault(str(edge.target), set())
    return merge_bubbles(converted)

