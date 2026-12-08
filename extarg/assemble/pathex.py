"""Branch path enumeration, scoring, and selection on local de Bruijn graphs."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Optional, Set, Tuple

from extarg.assemble.graph import DeBruijnGraph

DEFAULT_LENGTH_WEIGHT = 0.3
DEFAULT_COVERAGE_WEIGHT = 0.7
DEFAULT_MAX_PATHS = 10
DEFAULT_MIN_PATH_SCORE = 0.0
LEGACY_MAX_BRANCH_PATHS = 10


@dataclass
class AssemblyPath:

    """A candidate assembly path through a de Bruijn graph.

    Attributes:
        nodes: Ordered node labels on the path.
        edges: Ordered directed edges on the path.
        total_coverage: Sum of edge coverages along the path.
        path_length: Reconstructed sequence length for the path.
    """

    nodes: List[str]
    edges: List[Tuple[str, str]]
    total_coverage: int
    path_length: int

    @property
    def avg_coverage(self) -> float:
        """Return the average edge coverage of the path.

        Returns:
            Mean edge coverage, or 0.0 when the path has no edges.
        """
        if not self.edges:
            return 0.0
        return self.total_coverage / len(self.edges)


def _build_path(nodes: List[str], graph: DeBruijnGraph) -> AssemblyPath:
    """Build an AssemblyPath object from an ordered node list.

    Args:
        nodes: Ordered node labels.
        graph: Source de Bruijn graph.

    Returns:
        An AssemblyPath with edges, coverage, and path length populated.
    """
    edges: List[Tuple[str, str]] = []
    total_cov = 0
    for i in range(len(nodes) - 1):
        edge = (nodes[i], nodes[i + 1])
        edges.append(edge)
        total_cov += graph.edge_counts.get(edge, 0)
    path_length = (len(nodes) - 1) + graph.k - 1
    return AssemblyPath(
        nodes=list(nodes),
        edges=edges,
        total_coverage=total_cov,
        path_length=path_length,
    )


DEFAULT_MAX_EXPANSIONS = 20000


def enumerate_paths(
    graph: DeBruijnGraph,
    start_node: str,
    end_node: str,
    max_paths: int = 10,
    max_length: int = 500,
    max_expansions: int = DEFAULT_MAX_EXPANSIONS,
) -> List[AssemblyPath]:
    """Enumerate paths between two nodes in a de Bruijn graph.

    Args:
        graph: Local de Bruijn graph to search.
        start_node: Start node label.
        end_node: End node label.
        max_paths: Maximum number of paths to return.
        max_length: Maximum allowed reconstructed sequence length.
        max_expansions: Hard cap on DFS node expansions to bound runtime.

    Returns:
        A list of up to ``max_paths`` AssemblyPath objects sorted by total
        coverage in descending order.
    """
    if max_paths <= 0:
        return []
    nodes_set = graph.nodes
    if start_node not in nodes_set or end_node not in nodes_set:
        return []

    start_len = (0) + graph.k - 1
    if start_len > max_length:
        return []

    results: List[AssemblyPath] = []
    expansions = 0
    limit = max(1, int(max_expansions))

    def dfs(current: str, path_nodes: List[str], visited: Set[str]) -> None:
        nonlocal expansions
        if len(results) >= max_paths or expansions >= limit:
            return
        if current == end_node:
            results.append(_build_path(path_nodes, graph))
            return
        for nxt in sorted(graph.successors(current)):
            if len(results) >= max_paths or expansions >= limit:
                return
            expansions += 1
            if nxt in visited:
                continue
            new_len = (len(path_nodes)) + graph.k - 1
            if new_len > max_length:
                continue
            visited.add(nxt)
            path_nodes.append(nxt)
            dfs(nxt, path_nodes, visited)
            path_nodes.pop()
            visited.remove(nxt)

    dfs(start_node, [start_node], {start_node})
    results.sort(key=lambda p: p.total_coverage, reverse=True)
    return results[:max_paths]


def score_path(
    path: AssemblyPath,
    expected_length: Optional[int] = None,
    length_weight: float = DEFAULT_LENGTH_WEIGHT,
    coverage_weight: float = DEFAULT_COVERAGE_WEIGHT,
) -> float:

    """Compute a composite score for an assembly path.

    Args:
        path: Candidate assembly path.
        expected_length: Expected sequence length used for length scoring.
        length_weight: Weight applied to the length score.
        coverage_weight: Weight applied to the coverage score.

    Returns:
        A weighted composite score.
    """
    avg = path.avg_coverage
    if avg <= 0:
        coverage_score = 0.0
    else:
        coverage_score = avg / (1.0 + avg)

    if expected_length is not None and expected_length > 0:
        length_score = 1.0 - abs(path.path_length - expected_length) / float(expected_length)
    else:
        length_score = 1.0

    return coverage_weight * coverage_score + length_weight * length_score


def rank_paths(
    paths: List[AssemblyPath],
    expected_length: Optional[int] = None,
) -> List[Tuple[AssemblyPath, float]]:
    """Rank candidate paths by composite score.

    Args:
        paths: Candidate assembly paths.
        expected_length: Expected sequence length used for scoring.

    Returns:
        A list of ``(path, score)`` tuples sorted by descending score.
    """
    scored = [(p, score_path(p, expected_length=expected_length)) for p in paths]
    scored.sort(key=lambda item: item[1], reverse=True)
    return scored


def select_best_path(
    graph: DeBruijnGraph,
    start_node: str,
    end_node: str,
    expected_length: Optional[int] = None,
    max_paths: int = 10,
) -> Optional[AssemblyPath]:
    """Select the highest-scoring path between two nodes.

    Args:
        graph: Local de Bruijn graph to search.
        start_node: Start node label.
        end_node: End node label.
        expected_length: Expected sequence length used for scoring.
        max_paths: Maximum number of candidate paths to enumerate.

    Returns:
        The highest-scoring AssemblyPath, or None if no path is available.
    """
    paths = enumerate_paths(graph, start_node, end_node, max_paths=max_paths)
    if not paths:
        return None
    ranked = rank_paths(paths, expected_length=expected_length)
    return ranked[0][0] if ranked else None


def select_paths(
    graph: DeBruijnGraph,
    start_node: str,
    end_node: str,
    *,
    expected_length: Optional[int] = None,
    min_score: float = DEFAULT_MIN_PATH_SCORE,
    max_paths: int = DEFAULT_MAX_PATHS,
) -> List[Tuple[AssemblyPath, float]]:
    """Return ranked paths that satisfy the minimum composite score."""
    if max_paths <= 0:
        return []
    paths = enumerate_paths(graph, start_node, end_node, max_paths=max_paths)
    return [
        item for item in rank_paths(paths, expected_length=expected_length) if item[1] >= min_score
    ]


def _legacy_adjacency(graph: object) -> Dict[int, Set[int]]:
    """Build an adjacency mapping from an id-based legacy graph."""
    adjacency: Dict[int, Set[int]] = {}
    for edge in getattr(graph, "edges", ()):  # type: ignore[union-attr]
        source = int(getattr(edge, "source"))
        target = int(getattr(edge, "target"))
        adjacency.setdefault(source, set()).add(target)
        adjacency.setdefault(target, set())
    return adjacency


def _legacy_path_coverage(graph: object, path: Tuple[int, ...]) -> float:
    """Return the minimum edge coverage along a legacy path."""
    values = [
        float(getattr(edge, "coverage", 0.0))
        for edge in getattr(graph, "edges", ())  # type: ignore[union-attr]
        for index in range(len(path) - 1)
        if (int(getattr(edge, "source")), int(getattr(edge, "target")))
        == (path[index], path[index + 1])
    ]
    return min(values) if values else 0.0


def _rank_legacy_paths(graph: object, seed_node: int, constraint: PathConstraint) -> List[Tuple[int, ...]]:
    """Enumerate and rank simple paths from a seed in a legacy graph."""
    adjacency = _legacy_adjacency(graph)
    if seed_node not in adjacency:
        return []
    results: List[Tuple[int, ...]] = []

    def visit(current: int, path: Tuple[int, ...]) -> None:
        if len(results) >= LEGACY_MAX_BRANCH_PATHS:
            return
        if len(path) - 1 >= constraint.mate_distance:
            results.append(path)
            return
        successors = sorted(adjacency.get(current, set()))
        valid = []
        for successor in successors:
            trial = path + (successor,)
            if _legacy_path_coverage(graph, trial) >= constraint.flank_coverage:
                valid.append(trial)
        if not valid:
            results.append(path)
            return
        for trial in valid:
            if trial[-1] not in trial[:-1]:
                visit(trial[-1], trial)

    visit(seed_node, (seed_node,))
    results.sort(
        key=lambda path: (_legacy_path_coverage(graph, path), len(path)), reverse=True
    )
    return results


# Legacy stubs retained for compatibility with existing modules.



@dataclass(frozen=True)
class PathConstraint:
    """Constraint values used for branch resolution."""

    mate_distance: int
    coverage_ratio: float
    flank_coverage: float


def rank_branches(
    graph: "object", seed_node: int, constraint: PathConstraint
) -> Tuple[Tuple[int, ...], ...]:
    """Rank candidate extension paths in a legacy local graph."""
    return tuple(_rank_legacy_paths(graph, seed_node, constraint))


def select_path(graph: "object", seed_node: int, constraint: PathConstraint) -> Tuple[int, ...]:
    """Select the highest-coverage unique extension path, or an empty path."""
    ranked = rank_branches(graph, seed_node, constraint)
    if not ranked:
        return ()
    best = ranked[0]
    if len(ranked) > 1:
        second = ranked[1]
        if abs(
            _legacy_path_coverage(graph, best) - _legacy_path_coverage(graph, second)
        ) < constraint.coverage_ratio:
            return ()
    return best

