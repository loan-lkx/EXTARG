import copy

from extarg.assemble.contigs import LocalContig
from extarg.evidence.domain import (
    DomainHit,
    DomainProfile,
    DomainSource,
    build_domain_profiles,
    filter_domain_hits,
)


def make_hit(
    contig_id="c1",
    domain_id="PF00001",
    domain_name="ABC transporter",
    source=DomainSource.PFAM,
    start=0,
    end=10,
    evalue=1e-20,
    score=50.0,
):
    return DomainHit(
        contig_id=contig_id,
        domain_id=domain_id,
        domain_name=domain_name,
        source=source,
        start=start,
        end=end,
        evalue=evalue,
        score=score,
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


def test_domain_hit_is_reliable():
    assert make_hit(evalue=1e-5, score=30).is_reliable is True
    assert make_hit(evalue=1e-4, score=30).is_reliable is False
    assert make_hit(evalue=1e-5, score=29).is_reliable is False


def test_domain_hit_length():
    assert make_hit(start=100, end=130).length == 30


def test_domain_profile_has_domain():
    with_hit = DomainProfile("c1", [make_hit()], {"PF00001"}, 10, 0.1)
    without_hit = DomainProfile("c1", [], set(), 0, 0.0)
    assert with_hit.has_domain is True
    assert without_hit.has_domain is False


def test_domain_profile_is_domain_rich():
    rich = DomainProfile("c1", [], set(), 30, 0.3)
    poor = DomainProfile("c1", [], set(), 29, 0.29)
    assert rich.is_domain_rich is True
    assert poor.is_domain_rich is False


def test_domain_profile_source_diversity():
    profile = DomainProfile(
        "c1",
        [
            make_hit(source=DomainSource.PFAM),
            make_hit(source=DomainSource.CDD),
            make_hit(source=DomainSource.PFAM),
        ],
        {"PF00001"},
        30,
        0.3,
    )
    assert profile.source_diversity == 2
    assert DomainProfile("c1", [], set(), 0, 0.0).source_diversity == 0


def test_filter_domain_hits():
    hits = [
        make_hit(domain_id="good"),
        make_hit(domain_id="high_evalue", evalue=1e-2),
        make_hit(domain_id="low_score", score=10),
        make_hit(domain_id="borderline", evalue=1e-3, score=20),
    ]
    original = copy.deepcopy(hits)
    kept = filter_domain_hits(hits)
    assert [hit.domain_id for hit in kept] == ["good", "borderline"]
    assert kept is not hits
    assert hits == original


def test_filter_domain_hits_all_pass():
    hits = [
        make_hit(domain_id="a", evalue=5e-3, score=15),
        make_hit(domain_id="b", evalue=1e-2, score=10),
    ]
    kept = filter_domain_hits(hits, max_evalue=1e-2, min_score=10)
    assert [hit.domain_id for hit in kept] == ["a", "b"]
    assert kept is not hits


def test_build_domain_profiles():
    contigs = [make_contig("c2", 500), make_contig("c1", 1000)]
    all_hits = {
        "c1": [
            make_hit(contig_id="c1", start=0, end=100),
            make_hit(contig_id="c1", evalue=1e-1, start=200, end=300),
        ],
        "c2": [
            make_hit(
                contig_id="c2",
                domain_id="CDD001",
                source=DomainSource.CDD,
                start=0,
                end=100,
            )
        ],
    }
    contigs_snapshot = copy.deepcopy(contigs)
    hits_snapshot = copy.deepcopy(all_hits)

    profiles = build_domain_profiles(contigs, all_hits)

    assert [profile.contig_id for profile in profiles] == ["c1", "c2"]
    assert len(profiles[0].hits) == 1
    assert profiles[0].domain_ids_found == {"PF00001"}
    assert profiles[0].total_domain_length == 100
    assert profiles[0].domain_fraction == 0.1
    assert profiles[1].domain_ids_found == {"CDD001"}
    assert profiles[1].total_domain_length == 100
    assert profiles[1].domain_fraction == 0.2
    assert profiles[1].is_domain_rich is False
    assert contigs == contigs_snapshot
    assert all_hits == hits_snapshot


def test_build_domain_profiles_empty_hits():
    profiles = build_domain_profiles(
        [make_contig("c9", 100)], {"c1": [make_hit()]}
    )
    assert len(profiles) == 1
    profile = profiles[0]
    assert profile.contig_id == "c9"
    assert profile.hits == []
    assert profile.domain_ids_found == set()
    assert profile.total_domain_length == 0
    assert profile.domain_fraction == 0.0
    assert profile.has_domain is False
    assert profile.is_domain_rich is False
    assert profile.source_diversity == 0


def test_build_domain_profiles_multiple_sources():
    contig = make_contig("c1", 100)
    all_hits = {
        "c1": [
            make_hit(domain_id="PF00001", source=DomainSource.PFAM, start=0, end=30),
            make_hit(
                domain_id="TIGR00001",
                source=DomainSource.TIGRFAM,
                start=40,
                end=70,
            ),
            make_hit(domain_id="CDD001", source=DomainSource.CDD, start=80, end=100),
            make_hit(
                domain_id="SSF00001",
                source=DomainSource.SUPERFAMILY,
                start=105,
                end=130,
            ),
        ]
    }
    profile = build_domain_profiles([contig], all_hits)[0]
    assert profile.domain_ids_found == {
        "PF00001",
        "TIGR00001",
        "CDD001",
        "SSF00001",
    }
    assert profile.source_diversity == 4
    assert profile.total_domain_length == 105
    assert profile.domain_fraction == 1.0
