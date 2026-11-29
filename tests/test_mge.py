import copy

from extarg.assemble.contigs import LocalContig
from extarg.evidence.mge import (
    MGEHit,
    MGEProfile,
    MGERegion,
    MGEType,
    build_mge_profiles,
    filter_mge_hits,
    merge_adjacent_hits,
)


def make_hit(
    contig_id="c1",
    mge_type=MGEType.IS,
    mge_name="IS26",
    start=0,
    end=10,
    strand="+",
    identity=0.9,
    coverage=0.9,
):
    return MGEHit(
        contig_id=contig_id,
        mge_type=mge_type,
        mge_name=mge_name,
        start=start,
        end=end,
        strand=strand,
        identity=identity,
        coverage=coverage,
    )


def make_contig(contig_id, length):
    return LocalContig(
        contig_id=contig_id,
        seq="A" * length,
        seed_start=0,
        seed_end=0,
        flank_left="",
        flank_right="",
        flank_len=0,
    )


def test_mge_hit_is_reliable():
    assert make_hit(identity=0.7, coverage=0.6).is_reliable is True
    assert make_hit(identity=0.69, coverage=0.6).is_reliable is False
    assert make_hit(identity=0.7, coverage=0.59).is_reliable is False


def test_mge_hit_length():
    assert make_hit(start=100, end=120).length == 20


def test_mge_region_is_complex():
    simple = MGERegion("c1", 0, 10, {MGEType.IS}, 1)
    complex_region = MGERegion("c1", 0, 10, {MGEType.IS, MGEType.INTEGRASE}, 2)
    assert simple.is_complex is False
    assert complex_region.is_complex is True
    assert complex_region.length == 10


def test_mge_profile_has_mge():
    with_hit = MGEProfile("c1", [make_hit()], [], 10, 0.1)
    without_hit = MGEProfile("c1", [], [], 0, 0.0)
    assert with_hit.has_mge is True
    assert without_hit.has_mge is False


def test_mge_profile_is_mobile_rich():
    rich = MGEProfile("c1", [], [], 30, 0.3)
    poor = MGEProfile("c1", [], [], 29, 0.29)
    assert rich.is_mobile_rich is True
    assert poor.is_mobile_rich is False


def test_filter_mge_hits():
    hits = [
        make_hit(mge_name="good"),
        make_hit(mge_name="low_identity", identity=0.59),
        make_hit(mge_name="low_coverage", coverage=0.49),
        make_hit(mge_name="borderline", identity=0.6, coverage=0.5),
    ]
    original = copy.deepcopy(hits)
    kept = filter_mge_hits(hits)
    assert [hit.mge_name for hit in kept] == ["good", "borderline"]
    assert kept is not hits
    assert hits == original


def test_filter_mge_hits_all_pass():
    hits = [
        make_hit(mge_name="a", identity=0.55, coverage=0.45),
        make_hit(mge_name="b", identity=0.6, coverage=0.4),
    ]
    kept = filter_mge_hits(hits, min_identity=0.5, min_coverage=0.4)
    assert [hit.mge_name for hit in kept] == ["a", "b"]
    assert kept is not hits


def test_merge_adjacent_hits_basic():
    hits = [
        make_hit(contig_id="c2", start=500, end=510),
        make_hit(
            contig_id="c1",
            mge_type=MGEType.IS,
            start=10,
            end=50,
        ),
        make_hit(
            contig_id="c1",
            mge_type=MGEType.INTEGRASE,
            start=60,
            end=100,
        ),
    ]
    regions = merge_adjacent_hits(hits)
    assert [region.contig_id for region in regions] == ["c1", "c2"]
    assert (regions[0].start, regions[0].end) == (10, 100)
    assert regions[0].hit_count == 2
    assert regions[0].mge_types == {MGEType.IS, MGEType.INTEGRASE}
    assert regions[0].is_complex is True
    assert (regions[1].start, regions[1].end) == (500, 510)


def test_merge_adjacent_hits_gap_too_large():
    hits = [
        make_hit(start=0, end=10),
        make_hit(mge_type=MGEType.CONJUGATION, start=100, end=110),
    ]
    split = merge_adjacent_hits(hits)
    assert [(region.start, region.end) for region in split] == [(0, 10), (100, 110)]
    assert all(region.hit_count == 1 for region in split)

    merged = merge_adjacent_hits(hits, gap_threshold=90)
    assert len(merged) == 1
    assert (merged[0].start, merged[0].end) == (0, 110)
    assert merged[0].mge_types == {MGEType.IS, MGEType.CONJUGATION}


def test_build_mge_profiles():
    contigs = [
        make_contig("c3", 100),
        make_contig("c1", 1000),
        make_contig("c2", 100),
    ]
    all_hits = {
        "c1": [
            make_hit(contig_id="c1", start=0, end=100),
            make_hit(
                contig_id="c1",
                mge_type=MGEType.TRANSPOSASE,
                start=120,
                end=200,
            ),
            make_hit(contig_id="c1", identity=0.3, start=300, end=400),
        ],
        "c2": [
            make_hit(
                contig_id="c2",
                mge_type=MGEType.CONJUGATION,
                start=0,
                end=60,
            ),
            make_hit(
                contig_id="c2",
                mge_type=MGEType.CONJUGATION,
                start=100,
                end=200,
            ),
        ],
    }
    contigs_snapshot = copy.deepcopy(contigs)
    hits_snapshot = copy.deepcopy(all_hits)

    profiles = build_mge_profiles(contigs, all_hits)

    assert [profile.contig_id for profile in profiles] == ["c1", "c2", "c3"]
    assert len(profiles[0].hits) == 2
    assert len(profiles[0].regions) == 1
    assert profiles[0].total_mge_length == 200
    assert profiles[0].mge_fraction == 0.2
    assert profiles[1].total_mge_length == 200
    assert profiles[1].mge_fraction == 1.0
    assert profiles[1].is_mobile_rich is True
    assert profiles[2].has_mge is False
    assert profiles[2].regions == []
    assert profiles[2].total_mge_length == 0
    assert profiles[2].mge_fraction == 0.0
    assert profiles[2].is_mobile_rich is False
    assert contigs == contigs_snapshot
    assert all_hits == hits_snapshot
