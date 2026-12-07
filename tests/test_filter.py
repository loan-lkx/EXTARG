import random

from extarg.seeds.filter import (
    apply_filters,
    deduplicate_probes,
    filter_low_complexity,
    filter_redundant,
    filter_self_complementary,
)
from extarg.seeds.probe import Probe


def P(seq, ref="r", pos=0, strand="+"):
    return Probe(seq=seq, k=len(seq), source_ref=ref, position=pos, strand=strand)


def test_filter_low_complexity_homopolymer():
    bad = P("AAAAAAACGTGC")  # 7 A's, GC ok
    good = P("ACGTACGTACGT")
    out = filter_low_complexity([bad, good], max_homopolymer=6)
    assert out == [good]


def test_filter_low_complexity_gc():
    low_gc = P("ATATATATATAA")   # GC 0.0
    high_gc = P("GCGCGCGCGCGG")  # GC 1.0
    good = P("ACGTACGTACGT")     # GC 0.5
    out = filter_low_complexity([low_gc, high_gc, good], min_gc=0.3, max_gc=0.7)
    assert out == [good]


def test_filter_low_complexity_pass():
    probes = [P("ACGTACGTACGT"), P("ACACACACACAC")]
    assert filter_low_complexity(probes) == probes


def test_filter_redundant_exact_dup():
    p1 = P("ACGTACGTACGT", ref="r1", pos=0)
    p2 = P("ACGTACGTACGT", ref="r2", pos=5)
    p3 = P("ACACACACACAC", ref="r1", pos=1)
    out = filter_redundant([p1, p2, p3])
    assert out == [p1, p3]


def test_filter_redundant_different_seq():
    probes = [P("ACGTACGTACGT"), P("ACACACACACAC"), P("AACCGGTTAACC")]
    assert filter_redundant(probes) == probes


def test_filter_self_complementary():
    bad = P("ACGTACGTACGT")   # self-reverse-complement, long contiguous match
    good = P("ACACACACACAC")  # rc GTGT..., no contiguous match
    out = filter_self_complementary([bad, good], max_self_match=4)
    assert out == [good]


def test_filter_self_complementary_pass():
    probes = [P("ACACACACACAC"), P("AAACCTTTGGAA")]
    out = filter_self_complementary(probes, max_self_match=4)
    assert out == probes


def test_deduplicate_probes():
    p1 = P("ACGTACGTACGT", ref="r1", pos=0)
    p2 = P("ACGTACGTACGT", ref="r1", pos=0)  # same triplet
    p3 = P("ACGTACGTACGT", ref="r1", pos=1)  # different pos
    p4 = P("ACGTACGTACGT", ref="r2", pos=0)  # different ref
    out = deduplicate_probes([p1, p2, p3, p4])
    assert out == [p1, p3, p4]


def test_apply_filters_pipeline():
    good = P("ACACACACACAC", ref="r", pos=0)
    dup_triplet = P("ACACACACACAC", ref="r", pos=0)
    homopolymer = P("AAAAAAACGTGC", ref="r", pos=1)
    redundant_seq = P("ACACACACACAC", ref="r", pos=2)
    self_comp = P("ACGTACGTACGT", ref="r", pos=3)
    inp = [good, dup_triplet, homopolymer, redundant_seq, self_comp]
    out = apply_filters(
        inp,
        max_homopolymer=6,
        min_gc=0.3,
        max_gc=0.7,
        remove_self_complementary=True,
        max_self_match=4,
    )
    assert out == [good]


def test_apply_filters_empty_input():
    assert apply_filters([]) == []


def test_apply_filters_workers_match_serial():
    rng = random.Random(7)
    probes = [
        P(
            "".join(rng.choice("ACGT") for _ in range(31)),
            ref="r",
            pos=index,
        )
        for index in range(600)
    ]
    serial = apply_filters(probes, workers=1)
    parallel = apply_filters(probes, workers=4)
    assert serial == parallel
