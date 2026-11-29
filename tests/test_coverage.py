from extarg.common.fastx import FastxRecord
from extarg.seeds.coverage import (
    ProbeCoverage,
    batch_evaluate_coverage,
    evaluate_probe_coverage,
    filter_by_coverage,
)
from extarg.seeds.index import build_minimizer_index
from extarg.seeds.probe import Probe


def make_index(records, k=4, w=3):
    recs = [
        FastxRecord(id=r[0], seq=r[1], qual=None, raw_id=r[0]) if isinstance(r, tuple) else r
        for r in records
    ]
    return build_minimizer_index(recs, k=k, w=w)


def make_probe(seq, ref="ref", pos=0):
    return Probe(seq=seq, k=len(seq), source_ref=ref, position=pos, strand="+")


def test_evaluate_unique_probe():
    ref_seq = "ACGTACGTACGTACGTACGTACGTACGT"
    idx = make_index([("ref1", ref_seq)], k=4, w=3)
    probe = make_probe(ref_seq[:20], ref="ref1", pos=0)
    cov = evaluate_probe_coverage(probe, idx)
    assert cov.unique is True
    assert cov.hit_count == 1
    assert cov.ref_id == "ref1"
    assert cov.covered_positions


def test_evaluate_multi_hit_probe():
    motif = "ACGTACGTACGTACGTACGT"  # 20bp
    ref_seq = motif + ("T" * 80) + motif  # same motif twice, far apart
    idx = make_index([("ref1", ref_seq)], k=4, w=3)
    probe = make_probe(motif, ref="ref1", pos=0)
    cov = evaluate_probe_coverage(probe, idx)
    assert cov.hit_count >= 2
    assert cov.unique is False


def test_evaluate_no_hit_probe():
    ref_seq = "AAAAAAAAAAAAAAAAAAAAAAAAAAAA"
    idx = make_index([("ref1", ref_seq)], k=4, w=3)
    probe = make_probe("CCCCCCCCCCCCCCCCCCCC", ref="ref1", pos=0)
    cov = evaluate_probe_coverage(probe, idx)
    assert cov.hit_count == 0
    assert cov.unique is False
    assert cov.coverage_span == 0
    assert cov.covered_positions == set()


def test_batch_evaluate_coverage():
    ref_seq = "ACGTACGTACGTACGTACGTACGTACGT"
    idx = make_index([("ref1", ref_seq)], k=4, w=3)
    probes = [
        make_probe(ref_seq[:20], ref="ref1", pos=0),
        make_probe("CCCCCCCCCCCCCCCCCCCC", ref="ref1", pos=1),
        make_probe(ref_seq[4:24], ref="ref1", pos=4),
    ]
    covs = batch_evaluate_coverage(probes, idx)
    assert len(covs) == len(probes)
    assert [c.probe for c in covs] == probes


def test_filter_by_coverage_unique():
    motif = "ACGTACGTACGTACGTACGT"
    ref_seq = motif + ("T" * 80) + motif
    idx = make_index([("ref1", ref_seq)], k=4, w=3)
    unique_probe = make_probe("ACACACACACACACACACAC", ref="ref1", pos=0)
    # build index with unique region by using a different ref containing unique_probe
    ref2 = "ACACACACACACACACACAC" + "G" * 30
    idx2 = make_index([("refU", ref2), ("refM", ref_seq)], k=4, w=3)
    p_unique = make_probe("ACACACACACACACACACAC", ref="refU", pos=0)
    p_multi = make_probe(motif, ref="refM", pos=0)
    covs = batch_evaluate_coverage([p_unique, p_multi], idx2)
    kept = filter_by_coverage(covs, require_unique=True)
    assert p_unique in kept
    assert p_multi not in kept


def test_filter_by_coverage_span():
    ref_seq = "ACGTACGTACGTACGTACGTACGTACGTACGT"
    idx = make_index([("ref1", ref_seq)], k=4, w=3)
    probe = make_probe(ref_seq[:24], ref="ref1", pos=0)
    cov = evaluate_probe_coverage(probe, idx)
    span = cov.coverage_span
    assert probe in filter_by_coverage([cov], require_unique=False, min_span=span)
    assert probe not in filter_by_coverage([cov], require_unique=False, min_span=span + 1000)
    assert probe in filter_by_coverage([cov], require_unique=False, max_span=span + 10)
    assert probe not in filter_by_coverage([cov], require_unique=False, max_span=max(0, span - 1) if span > 1 else -1)


def test_filter_by_coverage_no_require_unique():
    motif = "ACGTACGTACGTACGTACGT"
    ref_seq = motif + ("T" * 80) + motif
    idx = make_index([("ref1", ref_seq)], k=4, w=3)
    p_multi = make_probe(motif, ref="ref1", pos=0)
    p_none = make_probe("CCCCCCCCCCCCCCCCCCCC", ref="ref1", pos=0)
    covs = batch_evaluate_coverage([p_multi, p_none], idx)
    kept = filter_by_coverage(covs, require_unique=False)
    assert kept == [p_multi, p_none]


def test_probe_coverage_span_property():
    p = make_probe("ACGTACGT", ref="r", pos=0)
    cov = ProbeCoverage(probe=p, ref_id="r", hit_count=1, unique=True, covered_positions={10, 15, 20})
    assert cov.coverage_span == 11
    cov2 = ProbeCoverage(probe=p, ref_id="r", hit_count=0, unique=False, covered_positions=set())
    assert cov2.coverage_span == 0
    cov3 = ProbeCoverage(probe=p, ref_id="r", hit_count=1, unique=True, covered_positions={7})
    assert cov3.coverage_span == 1


def test_filter_by_coverage_empty():
    assert filter_by_coverage([]) == []
    assert filter_by_coverage([], require_unique=False, min_span=1) == []


def test_evaluate_coverage_with_N():
    # reference contains N; minimizer extraction/indexing skips windows crossing N
    left = "ACGTACGTACGTACGTACGTACGT"
    right = "TGCATGCATGCATGCATGCATGCA"
    ref_seq = left + "NNNN" + right
    idx = make_index([("ref1", ref_seq)], k=4, w=3)
    # probe entirely in left clean region should be evaluable and found
    probe_left = make_probe(left[:20], ref="ref1", pos=0)
    cov_left = evaluate_probe_coverage(probe_left, idx)
    assert cov_left.hit_count >= 1
    assert cov_left.coverage_span >= 0
    # probe spanning N should have no minimizer hits from the N-crossing windows (index lacks them)
    probe_span_n = make_probe(ref_seq[18:38], ref="ref1", pos=18)  # crosses NNNN
    cov_span = evaluate_probe_coverage(probe_span_n, idx)
    # evaluation runs correctly without error; result reflects available minimizers
    assert isinstance(cov_span.hit_count, int)
    assert cov_span.hit_count >= 0
