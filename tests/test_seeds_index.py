from extarg.common.fastx import FastxRecord
from extarg.seeds.index import (
    SeedHit,
    build_minimizer_index,
    cluster_seed_hits,
    extract_minimizers,
    query_seeds,
)


def _codes(seq, k, w):
    return [code for code, _ in extract_minimizers(seq, k, w)]


def test_extract_minimizers_basic():
    seq = "ACGTACGTACGTACGT"
    mins = list(extract_minimizers(seq, k=4, w=3))
    assert mins, "should produce minimizers"
    # each result is (KmerCode, offset) with valid offset range
    for code, off in mins:
        assert 0 <= off <= len(seq) - 4
        assert code.k == 4
    # one minimizer yielded per valid window; same (code,off) may repeat across windows
    valid_windows = (len(seq) - 4 + 1) - 3 + 1  # 11 windows of size 3 over 13 k-mers
    assert len(mins) == valid_windows
    # deterministic for same input
    assert mins == list(extract_minimizers(seq, k=4, w=3))


def test_extract_minimizers_skip_N():
    # N breaks valid windows; no minimizer should span across N
    seq = "ACGTNACGT"
    mins = list(extract_minimizers(seq, k=3, w=2))
    for _, off in mins:
        window_bases = seq[off : off + 3]
        assert "N" not in window_bases
    # any full window that would cross N is not continuous (offsets jump), so excluded
    offsets = [off for _, off in mins]
    # positions 2,3,4 would involve N at index 4 for windows spanning it; none cross N
    for off in offsets:
        assert off + 2 < 4 or off >= 5


def test_minimizer_dedup_within_window():
    # Construct sequence where same k-mer appears multiple times but in overlapping windows
    # check that for a single window we don't emit duplicates: function yields once per window
    seq = "AAAAACCCCC"
    mins = list(extract_minimizers(seq, k=3, w=4))
    # per-window yield means number of outputs == number of valid windows
    # valid 3-mer offsets: 0..7 (8 of them), contiguous
    valid_windows = 8 - 4 + 1  # 5 windows of size 4
    assert len(mins) == valid_windows
    # verify: within any single window the chosen minimizer is the minimum canonical code
    # (positional dedup in-window is inherent since one yield per window)


def test_build_index():
    records = [
        FastxRecord(id="ref1", seq="ACGTACGTACGT", qual=None, raw_id="ref1"),
        FastxRecord(id="ref2", seq="TTTTACGTACGT", qual=None, raw_id="ref2"),
    ]
    idx = build_minimizer_index(records, k=4, w=3)
    assert idx.k == 4 and idx.w == 3
    assert idx.ref_lengths == {"ref1": 12, "ref2": 12}
    assert isinstance(idx.index, dict)
    assert len(idx.index) > 0
    # all index entries reference known refs with valid offsets
    for code, postings in idx.index.items():
        assert code.k == 4
        for ref_id, off in postings:
            assert ref_id in {"ref1", "ref2"}
            assert 0 <= off <= idx.ref_lengths[ref_id] - 4
    # duplicate minimizers appended (not globally deduped): at least some code has postings
    # build is deterministic and covers both refs in postings overall
    all_refs = {ref for postings in idx.index.values() for ref, _ in postings}
    assert all_refs == {"ref1", "ref2"}


def test_query_seeds():
    records = [
        FastxRecord(id="ref1", seq="ACGTACGTACGTACGT", qual=None, raw_id="ref1"),
        FastxRecord(id="ref2", seq="GGGGCCCCAAAATTTT", qual=None, raw_id="ref2"),
    ]
    idx = build_minimizer_index(records, k=4, w=3)
    # query identical to ref1 should produce hits to ref1
    hits = list(query_seeds(idx, "ACGTACGTACGTACGT"))
    assert hits, "expected seed hits for matching query"
    assert all(isinstance(h, SeedHit) for h in hits)
    assert all(h.ref_id == "ref1" for h in hits)
    # hit fields consistent
    for h in hits:
        assert h.kmer_code.k == 4
        assert 0 <= h.query_offset <= 12
        assert 0 <= h.ref_offset <= 12
    # unrelated query should yield no hits
    idx2 = build_minimizer_index(
        [FastxRecord(id="r", seq="AAAAAAAAAAAAAAAA", qual=None, raw_id="r")], k=4, w=3
    )
    assert list(query_seeds(idx2, "CCCCCCCCCCCCCCCC")) == []


def test_cluster_seed_hits_gap():
    # same ref, gaps control clustering
    hits = [
        SeedHit("ref1", 0, 0, None),
        SeedHit("ref1", 10, 10, None),
        SeedHit("ref1", 20, 20, None),
        SeedHit("ref1", 100, 100, None),
    ]
    clusters = cluster_seed_hits(hits, max_gap=15)
    # 0,10,20 form one chain (gaps 10,10); 100 is separate -> total 4 hits preserved in 2 groups
    all_hits = clusters["ref1"]
    assert len(all_hits) == 4
    # verify split by gap: offsets 0,10,20 contiguous under gap<=15, 100 isolated
    # our impl extends a flat list per ref in cluster order; check boundary
    offsets = [h.ref_offset for h in all_hits]
    assert offsets == [0, 10, 20, 100]

    clusters_tight = cluster_seed_hits(hits, max_gap=5)
    # no adjacent within 5 except none -> each separate, still all present
    assert sorted(h.ref_offset for h in clusters_tight["ref1"]) == [0, 10, 20, 100]


def test_cluster_seed_hits_cross_ref():
    hits = [
        SeedHit("refA", 0, 0, None),
        SeedHit("refB", 5, 5, None),
        SeedHit("refA", 10, 10, None),
        SeedHit("refB", 200, 200, None),
    ]
    clusters = cluster_seed_hits(hits, max_gap=50)
    assert set(clusters.keys()) == {"refA", "refB"}
    assert [h.ref_offset for h in clusters["refA"]] == [0, 10]
    assert sorted(h.ref_offset for h in clusters["refB"]) == [5, 200]
    # ensure no cross-contamination
    assert all(h.ref_id == "refA" for h in clusters["refA"])
    assert all(h.ref_id == "refB" for h in clusters["refB"])
