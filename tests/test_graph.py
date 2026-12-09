from extarg.assemble.contigs import LocalContig
from extarg.assemble.graph import (
    DeBruijnGraph,
    build_de_bruijn,
    build_debruijn_graph,
    merge_bubbles,
    prune_low_coverage,
    resolve_bubbles,
    trim_tips,
)


def C(seq, cid="c1"):
    # seed fields arbitrary for graph tests
    return LocalContig(
        contig_id=cid,
        seq=seq,
        seed_start=0,
        seed_end=min(1, len(seq)),
        flank_left="",
        flank_right=seq[min(1, len(seq)):],
        flank_len=0,
    )


def test_build_debruijn_graph_basic():
    # seq length 6, k=4 -> 3 k-mers, 3 edges, 4 unique (k-1)-mers
    g = build_debruijn_graph([C("ACGTAC")], k=4)
    assert g.k == 4
    assert g.num_edges == 3
    assert len(g.nodes) == 4


def test_build_debruijn_graph_multiple_contigs():
    # same sequence twice -> edges accumulate
    g = build_debruijn_graph([C("ACGTAC", "c1"), C("ACGTAC", "c2")], k=4)
    assert g.num_edges == 3
    for count in g.edge_counts.values():
        assert count == 2


def test_build_debruijn_graph_short_sequence():
    g = build_debruijn_graph([C("ACG")], k=4)
    assert g.num_edges == 0
    assert len(g.nodes) == 0


def test_debruijn_graph_successors_predecessors():
    g = DeBruijnGraph(k=4)
    g.add_sequence("ACGTA")  # ACG->CGT, CGT->GTA
    assert g.successors("ACG") == {"CGT"}
    assert g.successors("CGT") == {"GTA"}
    assert g.successors("GTA") == set()
    assert g.predecessors("CGT") == {"ACG"}
    assert g.predecessors("GTA") == {"CGT"}
    assert g.predecessors("ACG") == set()
    assert g.rev_edges["CGT"] == {"ACG"}
    assert g.rev_edges["GTA"] == {"CGT"}
    assert g.rev_edges["ACG"] == set()


def test_predecessors_does_not_scan_edge_counts():
    class _NoIterDict(dict):
        def __iter__(self):
            raise AssertionError("predecessors must not scan every edge")

        def items(self):
            raise AssertionError("predecessors must not scan every edge")

    g = DeBruijnGraph(k=4)
    g.add_sequence("ACGTA")
    g.edge_counts = _NoIterDict(g.edge_counts)
    assert g.predecessors("GTA") == {"CGT"}


def test_merge_bubbles_updates_reverse_index():
    g = DeBruijnGraph(k=4)
    for e, c in [
        (("AAA", "AAB"), 5),
        (("AAB", "ABC"), 5),
        (("AAA", "AAC"), 1),
        (("AAC", "ABC"), 1),
    ]:
        g.add_edge(e[0], e[1], c)
    merged = merge_bubbles(g, max_bubble_length=10)
    assert merged.predecessors("ABC") == {"AAB"}
    assert merged.predecessors("AAB") == {"AAA"}
    assert merged.predecessors("AAA") == set()


def test_debruijn_graph_num_edges():
    g = DeBruijnGraph(k=4)
    assert g.num_edges == 0
    g.add_sequence("ACGTAC")
    assert g.num_edges == 3
    g.add_sequence("ACGTAC")
    assert g.num_edges == 3  # same edges, counts increased


def test_prune_low_coverage():
    g = DeBruijnGraph(k=4)
    g.add_sequence("ACGTA", coverage=1)
    g.add_sequence("ACGTAC", coverage=2)  # adds ACG->CGT, CGT->GTA, GTA->TAC
    pruned = prune_low_coverage(g, min_coverage=2)
    # edges with total >=2: ACG->CGT (3), CGT->GTA (3), GTA->TAC (2)
    assert pruned.edge_counts[("ACG", "CGT")] >= 2
    assert ("GTA", "TAC") in pruned.edge_counts
    # all kept edges meet threshold
    assert all(c >= 2 for c in pruned.edge_counts.values())


def test_prune_low_coverage_removes_isolated_nodes():
    g = DeBruijnGraph(k=4)
    # ACG->CGT (cov4), CGT->GTA (cov1), CGT->GTG (cov3)
    g.add_sequence("ACGTA", coverage=1)
    g.add_sequence("ACGTG", coverage=3)
    pruned = prune_low_coverage(g, min_coverage=2)
    assert ("CGT", "GTA") not in pruned.edge_counts
    assert ("ACG", "CGT") in pruned.edge_counts
    assert ("CGT", "GTG") in pruned.edge_counts
    # GTA becomes isolated and should be removed
    assert "GTA" not in pruned.nodes


def test_prune_low_coverage_no_mutation():
    g = DeBruijnGraph(k=4)
    g.add_sequence("ACGTA", coverage=1)
    g.add_sequence("ACGTAC", coverage=2)
    orig_edges = dict(g.edge_counts)
    orig_adj = {n: set(s) for n, s in g.edges.items()}
    _ = prune_low_coverage(g, min_coverage=2)
    assert g.edge_counts == orig_edges
    assert {n: set(s) for n, s in g.edges.items()} == orig_adj


def test_merge_bubbles_detect_and_merge():
    # build a simple bubble: A->B->D and A->C->D (k=4 => nodes are 3-mers)
    # k-mers: ACB, CBD, ACD, CDD over nodes AC,CB,BD and AC,CD,DD? easier construct directly
    g = DeBruijnGraph(k=4)
    # path1: AAA->AAB->ABC (k-mers AAAB, AABC)
    # path2: AAA->AAC->ABC (k-mers AAAC, AABC?) adjust to share only ends
    g.add_sequence("AAABC", coverage=5)  # AAA,AAB,ABC
    g.add_sequence("AAACC?")  # bad char ignored? avoid
    # construct clean bubble manually
    g2 = DeBruijnGraph(k=4)
    # edges: S->X, X->E and S->Y, Y->E
    for e, c in [(("AAA", "AAB"), 5), (("AAB", "ABC"), 5), (("AAA", "AAC"), 1), (("AAC", "ABC"), 1)]:
        g2.add_edge(e[0], e[1], c)
    merged = merge_bubbles(g2, max_bubble_length=10)
    # high-coverage path retained
    assert ("AAA", "AAB") in merged.edge_counts
    assert ("AAB", "ABC") in merged.edge_counts
    # low-coverage path removed
    assert ("AAA", "AAC") not in merged.edge_counts
    assert ("AAC", "ABC") not in merged.edge_counts


def test_merge_bubbles_no_bubble():
    g = DeBruijnGraph(k=4)
    g.add_sequence("ACGTACGT", coverage=2)
    orig_edges = dict(g.edge_counts)
    merged = merge_bubbles(g, max_bubble_length=100)
    assert merged.edge_counts == orig_edges
    # original unchanged
    assert g.edge_counts == orig_edges


def test_build_de_bruijn_from_fasta(tmp_path):
    fasta = tmp_path / "reads.fa"
    fasta.write_text(">r1\nACGTAC\n", encoding="utf-8")
    graph = build_de_bruijn(str(fasta), k=4)
    assert graph.k == 4
    assert graph.num_edges == 3
    assert ("ACG", "CGT") in graph.edge_counts


def test_build_de_bruijn_from_local_contig():
    graph = build_de_bruijn([C("ACGTAC")], k=4)
    assert graph.num_edges == 3
    assert ("GTA", "TAC") in graph.edge_counts


def test_trim_tips_removes_low_coverage_terminal_tip():
    graph = DeBruijnGraph(k=4)
    for edge, count in [
        (("AAA", "AAB"), 5),
        (("AAB", "ABC"), 5),
        (("AAB", "ABD"), 1),
    ]:
        graph.add_edge(edge[0], edge[1], count)
    trimmed = trim_tips(graph, min_coverage=2, max_tip_length=2)
    assert ("AAB", "ABD") not in trimmed.edge_counts
    assert ("AAA", "AAB") in trimmed.edge_counts
    assert ("AAB", "ABC") in trimmed.edge_counts
    assert ("AAB", "ABD") in graph.edge_counts


def test_resolve_bubbles_merges_high_coverage_branch():
    graph = DeBruijnGraph(k=4)
    for edge, count in [
        (("AAA", "AAB"), 5),
        (("AAB", "ABC"), 5),
        (("AAA", "AAC"), 1),
        (("AAC", "ABC"), 1),
    ]:
        graph.add_edge(edge[0], edge[1], count)
    resolution = resolve_bubbles(graph, max_bubble_length=10)
    assert resolution.ambiguous is False
    assert ("AAA", "AAB") in resolution.graph.edge_counts
    assert ("AAB", "ABC") in resolution.graph.edge_counts
    assert ("AAA", "AAC") not in resolution.graph.edge_counts


def test_resolve_bubbles_flags_unresolved_branch():
    graph = DeBruijnGraph(k=4)
    for edge, count in [
        (("AAA", "AAB"), 5),
        (("AAB", "ABC"), 5),
        (("ABC", "ABD"), 5),
        (("AAA", "AAC"), 1),
        (("AAC", "ABC"), 1),
        (("AXA", "ABC"), 1),
    ]:
        graph.add_edge(edge[0], edge[1], count)
    resolution = resolve_bubbles(graph, max_bubble_length=10)
    assert resolution.ambiguous is True
    assert ("AAA", "AAC") in resolution.graph.edge_counts

