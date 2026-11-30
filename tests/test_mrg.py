import copy

from extarg.assemble.contigs import LocalContig
from extarg.common.blast import AlignmentRow
from extarg.evidence.mrg import (
    MRGHit,
    MRGProfile,
    MRGType,
    build_mrg_profiles,
    filter_mrg_hits,
    search_mrg_panel,
)


def make_hit(
    contig_id="c1",
    mrg_type=MRGType.EFFLUX,
    mrg_name="acrB",
    start=0,
    end=10,
    strand="+",
    identity=0.9,
    coverage=0.9,
):
    return MRGHit(
        contig_id=contig_id,
        mrg_type=mrg_type,
        mrg_name=mrg_name,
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


def test_mrg_hit_is_reliable():
    assert make_hit(identity=0.7, coverage=0.6).is_reliable is True
    assert make_hit(identity=0.69, coverage=0.6).is_reliable is False
    assert make_hit(identity=0.7, coverage=0.59).is_reliable is False


def test_mrg_hit_length():
    assert make_hit(start=100, end=130).length == 30


def test_mrg_profile_has_mrg():
    with_hit = MRGProfile("c1", [make_hit()], {MRGType.EFFLUX}, 10, 0.1)
    without_hit = MRGProfile("c1", [], set(), 0, 0.0)
    assert with_hit.has_mrg is True
    assert without_hit.has_mrg is False


def test_mrg_profile_is_mrg_rich():
    rich = MRGProfile("c1", [], set(), 20, 0.2)
    poor = MRGProfile("c1", [], set(), 19, 0.19)
    assert rich.is_mrg_rich is True
    assert poor.is_mrg_rich is False


def test_mrg_profile_type_diversity():
    profile = MRGProfile(
        "c1",
        [],
        {MRGType.EFFLUX, MRGType.PORIN, MRGType.REGULATOR},
        0,
        0.0,
    )
    assert profile.type_diversity == 3
    assert MRGProfile("c1", [], set(), 0, 0.0).type_diversity == 0


def test_filter_mrg_hits():
    hits = [
        make_hit(mrg_name="good"),
        make_hit(mrg_name="low_identity", identity=0.59),
        make_hit(mrg_name="low_coverage", coverage=0.49),
        make_hit(mrg_name="borderline", identity=0.6, coverage=0.5),
    ]
    original = copy.deepcopy(hits)
    kept = filter_mrg_hits(hits)
    assert [hit.mrg_name for hit in kept] == ["good", "borderline"]
    assert kept is not hits
    assert hits == original


def test_filter_mrg_hits_all_pass():
    hits = [
        make_hit(mrg_name="a", identity=0.55, coverage=0.45),
        make_hit(mrg_name="b", identity=0.6, coverage=0.4),
    ]
    kept = filter_mrg_hits(hits, min_identity=0.5, min_coverage=0.4)
    assert [hit.mrg_name for hit in kept] == ["a", "b"]
    assert kept is not hits


def test_build_mrg_profiles():
    contigs = [make_contig("c2", 500), make_contig("c1", 1000)]
    all_hits = {
        "c1": [
            make_hit(contig_id="c1", start=0, end=100),
            make_hit(contig_id="c1", identity=0.3, start=200, end=300),
        ],
        "c2": [
            make_hit(
                contig_id="c2",
                mrg_type=MRGType.PORIN,
                mrg_name="ompA",
                start=0,
                end=100,
            )
        ],
    }
    contigs_snapshot = copy.deepcopy(contigs)
    hits_snapshot = copy.deepcopy(all_hits)

    profiles = build_mrg_profiles(contigs, all_hits)

    assert [profile.contig_id for profile in profiles] == ["c1", "c2"]
    assert len(profiles[0].hits) == 1
    assert profiles[0].mrg_types_found == {MRGType.EFFLUX}
    assert profiles[0].total_mrg_length == 100
    assert profiles[0].mrg_fraction == 0.1
    assert profiles[1].mrg_types_found == {MRGType.PORIN}
    assert profiles[1].total_mrg_length == 100
    assert profiles[1].mrg_fraction == 0.2
    assert profiles[1].is_mrg_rich is True
    assert contigs == contigs_snapshot
    assert all_hits == hits_snapshot


def test_build_mrg_profiles_empty_hits():
    profiles = build_mrg_profiles([make_contig("c9", 100)], {"c1": [make_hit()]})
    assert len(profiles) == 1
    profile = profiles[0]
    assert profile.contig_id == "c9"
    assert profile.hits == []
    assert profile.mrg_types_found == set()
    assert profile.total_mrg_length == 0
    assert profile.mrg_fraction == 0.0
    assert profile.has_mrg is False
    assert profile.is_mrg_rich is False
    assert profile.type_diversity == 0


def test_build_mrg_profiles_multiple_types():
    contig = make_contig("c1", 100)
    all_hits = {
        "c1": [
            make_hit(mrg_type=MRGType.EFFLUX, start=0, end=30),
            make_hit(mrg_type=MRGType.PORIN, start=40, end=70),
            make_hit(mrg_type=MRGType.REGULATOR, start=80, end=100),
            make_hit(mrg_type=MRGType.MODIFIER, start=105, end=130),
        ]
    }
    profile = build_mrg_profiles([contig], all_hits)[0]
    assert profile.mrg_types_found == {
        MRGType.EFFLUX,
        MRGType.PORIN,
        MRGType.REGULATOR,
        MRGType.MODIFIER,
    }
    assert profile.type_diversity == 4
    assert profile.total_mrg_length == 105
    assert profile.mrg_fraction == 1.0


def test_search_mrg_panel_blastx_uses_query_coordinates_for_strand():
    contig = make_contig("c1", 100)
    row = AlignmentRow(
        query_id="c1",
        subject_id="other|BacMet2|BAC0001_test",
        identity=96.0,
        alignment_length=78,
        query_start=77,
        query_end=9,
        subject_start=1,
        subject_end=26,
        evalue=1e-20,
        bitscore=150.0,
    )
    hits = search_mrg_panel(contig, [row], mrg_mode="blastx")
    assert len(hits) == 1
    assert hits[0].start == 9
    assert hits[0].end == 77
    assert hits[0].strand == "-"
    assert hits[0].mrg_type is MRGType.OTHER
    assert hits[0].identity == 0.96


def test_search_mrg_panel_rejects_unknown_mode():
    try:
        search_mrg_panel(make_contig("c1", 100), [], mrg_mode="protein")
    except ValueError as error:
        assert "mrg_mode" in str(error)
    else:
        raise AssertionError("unknown mrg_mode should fail")
