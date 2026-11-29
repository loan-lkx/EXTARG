import pytest

from extarg.evidence.arg import ARGAssignment, ARGHit, assign_arg, batch_assign, compute_coverage
from extarg.seeds.probe import Probe


def make_probe(pid="p1", k=100):
    return Probe(seq="A" * k, k=k, source_ref="ref", position=0, strand="+")


def make_hit(
    probe_id="p1",
    arg_family="bla",
    allele="TEM-1",
    qstart=0,
    qend=80,
    sstart=1,
    send=81,
    identity=0.9,
    coverage=0.8,
    e_value=1e-20,
):
    return ARGHit(
        probe_id=probe_id,
        arg_family=arg_family,
        allele=allele,
        query_start=qstart,
        query_end=qend,
        subject_start=sstart,
        subject_end=send,
        identity=identity,
        coverage=coverage,
        e_value=e_value,
    )


def test_compute_coverage_normal():
    assert compute_coverage(50, 100) == 0.5


def test_compute_coverage_full():
    assert compute_coverage(100, 100) == 1.0


def test_compute_coverage_clamp():
    assert compute_coverage(120, 100) == 1.0


def test_compute_coverage_zero_length():
    assert compute_coverage(50, 0) == 0.0


def test_arg_hit_is_high_confidence():
    assert make_hit(identity=0.8, coverage=0.7).is_high_confidence is True
    assert make_hit(identity=0.9, coverage=0.9).is_high_confidence is True
    assert make_hit(identity=0.79, coverage=0.7).is_high_confidence is False
    assert make_hit(identity=0.8, coverage=0.69).is_high_confidence is False


def test_arg_hit_alignment_length():
    hit = make_hit(qstart=10, qend=60)
    assert hit.alignment_length == 50


def test_assign_arg_high_confidence():
    probe = make_probe()
    hit = make_hit(identity=0.9, coverage=0.8, arg_family="famA", allele="A1")
    res = assign_arg(probe, [hit])
    assert res.is_assigned is True
    assert res.confidence == "high"
    assert res.assigned_family == "famA"
    assert res.assigned_allele == "A1"
    assert res.best_hit == hit
    assert res.all_hits == [hit]


def test_assign_arg_medium_confidence():
    probe = make_probe()
    hit = make_hit(identity=0.7, coverage=0.6, arg_family="famM", allele="M1")
    res = assign_arg(probe, [hit])
    assert res.is_assigned is True
    assert res.confidence == "medium"
    assert res.assigned_family == "famM"
    assert res.assigned_allele == "M1"


def test_assign_arg_filtered_out():
    probe = make_probe()
    hits = [make_hit(identity=0.5, coverage=0.8), make_hit(identity=0.9, coverage=0.4)]
    res = assign_arg(probe, hits)
    assert res.is_assigned is False
    assert res.confidence == "unassigned"
    assert res.best_hit is None
    assert res.assigned_family is None
    assert res.assigned_allele is None
    assert res.all_hits == []


def test_assign_arg_no_hits():
    probe = make_probe()
    res = assign_arg(probe, [])
    assert res.is_assigned is False
    assert res.confidence == "unassigned"
    assert res.best_hit is None
    assert res.all_hits == []


def test_batch_assign():
    p1 = Probe(seq="A" * 100, k=100, source_ref="r", position=0, strand="+")
    p2 = Probe(seq="C" * 100, k=100, source_ref="r", position=10, strand="+")
    p3 = Probe(seq="G" * 100, k=100, source_ref="r", position=20, strand="+")
    h1 = make_hit(probe_id=p1.probe_id, identity=0.9, coverage=0.9, arg_family="F1", allele="A1")
    h2 = make_hit(probe_id=p2.probe_id, identity=0.7, coverage=0.6, arg_family="F2", allele="A2")
    all_hits = {p1.probe_id: [h1], p2.probe_id: [h2]}
    results = batch_assign([p1, p2, p3], all_hits)
    assert len(results) == 3
    assert [r.probe_id for r in results] == [p1.probe_id, p2.probe_id, p3.probe_id]
    assert results[0].confidence == "high"
    assert results[1].confidence == "medium"
    assert results[2].confidence == "unassigned"
    assert results[2].is_assigned is False
