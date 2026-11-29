import pytest

from extarg.assemble.graph import DeBruijnGraph
from extarg.assemble.pathex import PathConstraint
from extarg.assemble.walk import (
    ExtensionResult,
    SeedNotFoundError,
    WalkResult,
    bidirectional_walk,
    extend_from_seed,
    walk_all_probes,
    walk_step,
)
from extarg.common.fastx import SequenceRecord
from extarg.seeds.probe import Probe



def P(seq, ref="ref", pos=0):
    return Probe(seq=seq, k=len(seq), source_ref=ref, position=pos, strand="+")


def test_walk_step_downstream():
    g = DeBruijnGraph(k=4)
    for e, c in [(("AAA", "AAB"), 5), (("AAA", "AAC"), 2)]:
        g.edge_counts[e] = c
        g.edges.setdefault(e[0], set()).add(e[1])
        g.edges.setdefault(e[1], g.edges.get(e[1], set()))
    assert walk_step(g, "AAA", "downstream", set(), min_step_coverage=1) == "AAB"


def test_walk_step_upstream():
    g = DeBruijnGraph(k=4)
    for e, c in [(("AAB", "ABC"), 5), (("AAC", "ABC"), 2)]:
        g.edge_counts[e] = c
        g.edges.setdefault(e[0], set()).add(e[1])
        g.edges.setdefault(e[1], g.edges.get(e[1], set()))
    assert walk_step(g, "ABC", "upstream", set(), min_step_coverage=1) == "AAB"


def test_walk_step_no_successor():
    g = DeBruijnGraph(k=4)
    g.edges.setdefault("AAA", set())
    assert walk_step(g, "AAA", "downstream", set(), min_step_coverage=1) is None


def test_walk_step_visited_node():
    g = DeBruijnGraph(k=4)
    for e, c in [(("AAA", "AAB"), 5)]:
        g.edge_counts[e] = c
        g.edges.setdefault(e[0], set()).add(e[1])
        g.edges.setdefault(e[1], g.edges.get(e[1], set()))
    assert walk_step(g, "AAA", "downstream", {"AAB"}, min_step_coverage=1) is None


def test_walk_step_tie_breaking():
    g = DeBruijnGraph(k=4)
    for e, c in [(("AAA", "AAC"), 2), (("AAA", "AAB"), 2)]:
        g.edge_counts[e] = c
        g.edges.setdefault(e[0], set()).add(e[1])
        g.edges.setdefault(e[1], g.edges.get(e[1], set()))
    assert walk_step(g, "AAA", "downstream", set(), min_step_coverage=1) == "AAB"


def test_walk_step_filter_low_coverage():
    g = DeBruijnGraph(k=4)
    for e, c in [(("AAA", "AAB"), 1), (("AAA", "AAC"), 1)]:
        g.edge_counts[e] = c
        g.edges.setdefault(e[0], set()).add(e[1])
        g.edges.setdefault(e[1], g.edges.get(e[1], set()))
    assert walk_step(g, "AAA", "downstream", set(), min_step_coverage=2) is None
    g.edge_counts[("AAA", "AAB")] = 3
    assert walk_step(g, "AAA", "downstream", set(), min_step_coverage=2) == "AAB"


def test_bidirectional_walk_basic():
    # linear: TAA -> AAA -> AAB -> ABC -> BCD (k=4, nodes 3-mers)
    # edges: TAA-AAA, AAA-AAB, AAB-ABC, ABC-BCD corresponds to seq TAAABCD
    g = DeBruijnGraph(k=4)
    g.add_sequence("TAAABCD", coverage=2)
    # probe "AAAB" (k=4) -> prefix AAA, suffix AAB
    probe = P("AAAB")
    res = bidirectional_walk(g, probe, max_steps=10, min_step_coverage=1, target_extend_len=10)
    assert res.probe_id == probe.probe_id
    assert res.upstream_seq == "T"
    assert res.downstream_seq == "CD"
    assert res.total_extended == 3
    assert res.assembled_seq == "T" + "AAAB" + "CD"


def test_bidirectional_walk_dead_end():
    # only upstream possible
    g = DeBruijnGraph(k=4)
    g.add_sequence("TAAAB", coverage=1)  # TAA-AAA, AAA-AAB
    probe = P("AAAB")
    res = bidirectional_walk(g, probe, max_steps=10, min_step_coverage=1)
    assert res.upstream_seq == "T"
    assert res.downstream_seq == ""
    assert res.total_extended == 1


def test_bidirectional_walk_max_steps():
    g = DeBruijnGraph(k=4)
    g.add_sequence("TAAABCD", coverage=1)
    probe = P("AAAB")
    res = bidirectional_walk(g, probe, max_steps=1, min_step_coverage=1)
    assert len(res.upstream_seq) <= 1
    assert len(res.downstream_seq) <= 1
    assert res.total_extended <= 2


def test_walk_all_probes_and_result_property():
    g = DeBruijnGraph(k=4)
    g.add_sequence("TAAABCD", coverage=1)
    p1 = P("AAAB", ref="r1", pos=0)
    p2 = P("AABC", ref="r1", pos=1)
    results = walk_all_probes(g, [p1, p2], max_steps=10, min_step_coverage=1, target_extend_len=2)
    assert len(results) == 2
    assert [r.probe_id for r in results] == [p1.probe_id, p2.probe_id]
    assert all(isinstance(r, WalkResult) for r in results)
    for r, p in zip(results, [p1, p2]):
        assert r.assembled_seq == r.upstream_seq + p.seq + r.downstream_seq
        assert r.is_complete == (r.total_extended >= r.target_extend_len)
    # ensure at least one reaches small target in this linear graph
    assert any(r.is_complete for r in results)


def _constraint():
    return PathConstraint(mate_distance=10, coverage_ratio=0.1, flank_coverage=1)


def test_extend_from_seed_builds_partial_contig(tmp_path):
    reads = tmp_path / "reads.fa"
    reads.write_text(">r1\nTAAABCD\n", encoding="utf-8")
    seed = SequenceRecord(identifier="r1:2:+", sequence="AAAB")
    result = extend_from_seed(seed, reads, 10, _constraint())
    assert isinstance(result, ExtensionResult)
    assert result.contig.sequence == "TAAABCD"
    assert result.rounds == 3
    assert result.incomplete is True
    assert result.coverage == 1


def test_extend_from_seed_stops_at_branch(tmp_path):
    reads = tmp_path / "reads.fa"
    reads.write_text(">r1\nTAAABCD\n>r2\nTAAABT\n", encoding="utf-8")
    seed = SequenceRecord(identifier="r1:2:+", sequence="AAAB")
    result = extend_from_seed(seed, reads, 10, _constraint())
    assert result.contig.sequence == "TAAAB"
    assert result.incomplete is True


def test_extend_from_seed_missing_seed(tmp_path):
    reads = tmp_path / "reads.fa"
    reads.write_text(">r1\nTAAABCD\n", encoding="utf-8")
    seed = SequenceRecord(identifier="missing", sequence="GGGG")
    with pytest.raises(SeedNotFoundError):
        extend_from_seed(seed, reads, 10, _constraint())

