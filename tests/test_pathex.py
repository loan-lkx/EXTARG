from extarg.assemble.graph import DeBruijnGraph, GraphEdge, LocalGraph
from extarg.assemble.pathex import (
    AssemblyPath,
    PathConstraint,
    enumerate_paths,
    rank_branches,
    rank_paths,
    score_path,
    select_best_path,
    select_path,
    select_paths,
)



def linear_graph():
    # k=4, nodes 3-mers: AAA->AAB->ABC->BCD
    g = DeBruijnGraph(k=4)
    g.add_sequence("AAABCD", coverage=2)  # AAAB, AABC, ABCD
    return g


def branching_graph():
    # two paths from AAA to ABC:
    # high: AAA->AAB->ABC cov 5
    # low:  AAA->AAC->ABC cov 1
    g = DeBruijnGraph(k=4)
    for e, c in [
        (("AAA", "AAB"), 5),
        (("AAB", "ABC"), 5),
        (("AAA", "AAC"), 1),
        (("AAC", "ABC"), 1),
    ]:
        g.edge_counts[e] = c
        g.edges.setdefault(e[0], set()).add(e[1])
        g.edges.setdefault(e[1], g.edges.get(e[1], set()))
    return g


def test_enumerate_paths_basic():
    g = linear_graph()
    paths = enumerate_paths(g, "AAA", "BCD")
    assert len(paths) == 1
    p = paths[0]
    assert p.nodes == ["AAA", "AAB", "ABC", "BCD"]
    assert p.edges == [("AAA", "AAB"), ("AAB", "ABC"), ("ABC", "BCD")]
    assert p.total_coverage == 6
    assert p.path_length == (len(p.nodes) - 1) + g.k - 1


def test_enumerate_paths_branching():
    g = branching_graph()
    paths = enumerate_paths(g, "AAA", "ABC")
    assert len(paths) == 2
    assert paths[0].total_coverage >= paths[1].total_coverage
    assert paths[0].nodes == ["AAA", "AAB", "ABC"]
    assert paths[1].nodes == ["AAA", "AAC", "ABC"]


def test_enumerate_paths_no_path():
    g = linear_graph()
    assert enumerate_paths(g, "AAA", "ZZZ") == []
    assert enumerate_paths(g, "ZZZ", "BCD") == []
    # disconnected
    g2 = DeBruijnGraph(k=4)
    g2.add_sequence("AAAB", coverage=1)
    g2.add_sequence("CCCD", coverage=1)
    assert enumerate_paths(g2, "AAA", "CCD") == []


def test_enumerate_paths_max_length():
    g = linear_graph()
    # full path length: (3 edges) + 3 = 6
    assert enumerate_paths(g, "AAA", "BCD", max_length=6)
    assert enumerate_paths(g, "AAA", "BCD", max_length=5) == []


def test_enumerate_paths_max_paths():
    # create graph with 3 parallel branches
    g = DeBruijnGraph(k=4)
    branches = [("AAB", 3), ("AAC", 2), ("AAD", 1)]
    for mid, cov in branches:
        for e in [(("AAA", mid), cov), ((mid, "ABC"), cov)]:
            g.edge_counts[e[0]] = e[1]
            g.edges.setdefault(e[0][0], set()).add(e[0][1])
            g.edges.setdefault(e[0][1], g.edges.get(e[0][1], set()))
    paths = enumerate_paths(g, "AAA", "ABC", max_paths=2)
    assert len(paths) == 2
    # highest coverage first among returned
    assert paths[0].total_coverage >= paths[1].total_coverage
    assert paths[0].total_coverage == 6


def test_enumerate_paths_cycle_protection():
    # cycle: AAA->AAB->ABA->AAA and branch to end
    g = DeBruijnGraph(k=4)
    for e, c in [
        (("AAA", "AAB"), 1),
        (("AAB", "ABA"), 1),
        (("ABA", "AAA"), 1),  # cycle
        (("AAB", "ABC"), 1),
    ]:
        g.edge_counts[e] = c
        g.edges.setdefault(e[0], set()).add(e[1])
        g.edges.setdefault(e[1], g.edges.get(e[1], set()))
    paths = enumerate_paths(g, "AAA", "ABC")
    assert len(paths) == 1
    assert paths[0].nodes[-1] == "ABC"
    assert len(paths[0].nodes) == len(set(paths[0].nodes))


def test_score_path_coverage_weighted():
    hi = AssemblyPath(nodes=["A", "B"], edges=[("A", "B")], total_coverage=10, path_length=5)
    lo = AssemblyPath(nodes=["A", "B"], edges=[("A", "B")], total_coverage=1, path_length=5)
    s_hi = score_path(hi, expected_length=5, coverage_weight=0.9, length_weight=0.1)
    s_lo = score_path(lo, expected_length=5, coverage_weight=0.9, length_weight=0.1)
    assert s_hi > s_lo
    # with zero coverage weight, equal length paths score equal
    s_hi0 = score_path(hi, expected_length=5, coverage_weight=0.0, length_weight=1.0)
    s_lo0 = score_path(lo, expected_length=5, coverage_weight=0.0, length_weight=1.0)
    assert s_hi0 == s_lo0


def test_score_path_length_penalty():
    p = AssemblyPath(nodes=["A", "B"], edges=[("A", "B")], total_coverage=5, path_length=10)
    perfect = score_path(p, expected_length=10, coverage_weight=0.0, length_weight=1.0)
    off = score_path(p, expected_length=20, coverage_weight=0.0, length_weight=1.0)
    assert perfect > off
    assert perfect == 1.0


def test_rank_paths_ordering():
    p1 = AssemblyPath(nodes=["A", "B"], edges=[("A", "B")], total_coverage=10, path_length=10)
    p2 = AssemblyPath(nodes=["A", "C"], edges=[("A", "C")], total_coverage=1, path_length=10)
    p3 = AssemblyPath(nodes=["A", "D"], edges=[("A", "D")], total_coverage=5, path_length=10)
    ranked = rank_paths([p2, p1, p3], expected_length=10)
    assert [p for p, _ in ranked] == [p1, p3, p2]
    assert ranked[0][1] >= ranked[1][1] >= ranked[2][1]


def test_select_best_path_returns_top():
    g = branching_graph()
    best = select_best_path(g, "AAA", "ABC", expected_length=5)
    assert best is not None
    assert best.nodes == ["AAA", "AAB", "ABC"]
    # no path
    assert select_best_path(g, "AAA", "ZZZ") is None


def _legacy_graph(low_coverage=1):
    return LocalGraph(
        nodes=(),
        edges=(
            GraphEdge(1, 2, 5),
            GraphEdge(2, 3, 5),
            GraphEdge(1, 4, low_coverage),
            GraphEdge(4, 3, low_coverage),
        ),
    )


def test_select_paths_filters_by_score():
    ranked = select_paths(
        branching_graph(), "AAA", "ABC", expected_length=5, min_score=0.8, max_paths=1
    )
    assert len(ranked) == 1
    assert ranked[0][0].nodes == ["AAA", "AAB", "ABC"]
    assert ranked[0][1] >= 0.8


def test_rank_branches_returns_coverage_ordered_paths():
    ranked = rank_branches(
        _legacy_graph(), 1, PathConstraint(mate_distance=10, coverage_ratio=0.1, flank_coverage=1)
    )
    assert ranked[0] == (1, 2, 3)
    assert (1, 4, 3) in ranked


def test_select_path_rejects_ambiguous_coverage():
    constraint = PathConstraint(mate_distance=10, coverage_ratio=0.1, flank_coverage=1)
    assert select_path(_legacy_graph(), 1, constraint) == (1, 2, 3)
    equal = LocalGraph(
        nodes=(),
        edges=(
            GraphEdge(1, 2, 2),
            GraphEdge(2, 3, 2),
            GraphEdge(1, 4, 2),
            GraphEdge(4, 3, 2),
        ),
    )
    assert select_path(equal, 1, constraint) == ()

