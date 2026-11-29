import copy

from extarg.assemble.contigs import LocalContig
from extarg.evidence.taxonomy import (
    TaxAssignment,
    TaxProfile,
    TaxRank,
    build_tax_profiles,
    filter_reliable_assignments,
    pick_best_species,
)


def make_assignment(rank, name, taxon_id="t1", confidence=0.9, method="blast"):
    return TaxAssignment(
        rank=rank,
        taxon_name=name,
        taxon_id=taxon_id,
        confidence=confidence,
        method=method,
    )


def make_contig(contig_id):
    return LocalContig(
        contig_id=contig_id,
        seq="A" * 100,
        seed_start=0,
        seed_end=0,
        flank_left="",
        flank_right="",
        flank_len=0,
    )


def test_tax_assignment_is_reliable():
    assert make_assignment(TaxRank.GENUS, "Escherichia", confidence=0.8).is_reliable is True
    assert make_assignment(TaxRank.GENUS, "Escherichia", confidence=0.79).is_reliable is False
    assert make_assignment(TaxRank.GENUS, "Escherichia", confidence=-0.2).confidence == 0.0
    assert make_assignment(TaxRank.GENUS, "Escherichia", confidence=1.5).confidence == 1.0


def test_tax_profile_is_classified():
    classified = TaxProfile(
        "c1", [make_assignment(TaxRank.DOMAIN, "Bacteria", confidence=0.8)], None, None
    )
    unclassified = TaxProfile(
        "c1", [make_assignment(TaxRank.DOMAIN, "Bacteria", confidence=0.7)], None, None
    )
    assert classified.is_classified is True
    assert unclassified.is_classified is False


def test_tax_profile_domain():
    profile = TaxProfile(
        "c1",
        [
            make_assignment(TaxRank.GENUS, "Escherichia"),
            make_assignment(TaxRank.DOMAIN, "Bacteria"),
        ],
        None,
        "Escherichia",
    )
    assert profile.domain == "Bacteria"


def test_tax_profile_no_domain():
    profile = TaxProfile(
        "c1",
        [make_assignment(TaxRank.GENUS, "Escherichia")],
        None,
        "Escherichia",
    )
    assert profile.domain is None


def test_filter_reliable_assignments():
    assignments = [
        make_assignment(TaxRank.DOMAIN, "Bacteria", confidence=0.7),
        make_assignment(TaxRank.GENUS, "Low", confidence=0.69),
        make_assignment(TaxRank.SPECIES, "High", confidence=0.95),
    ]
    original = copy.deepcopy(assignments)
    kept = filter_reliable_assignments(assignments)
    assert [a.taxon_name for a in kept] == ["Bacteria", "High"]
    assert kept is not assignments
    assert assignments == original


def test_filter_reliable_assignments_all_pass():
    assignments = [
        make_assignment(TaxRank.DOMAIN, "Bacteria", confidence=0.5),
        make_assignment(TaxRank.GENUS, "Escherichia", confidence=0.6),
    ]
    kept = filter_reliable_assignments(assignments, min_confidence=0.5)
    assert [a.taxon_name for a in kept] == ["Bacteria", "Escherichia"]
    assert kept is not assignments


def test_pick_best_species_has_species():
    assignments = [
        make_assignment(TaxRank.SPECIES, "Species low", confidence=0.85, taxon_id="s1"),
        make_assignment(TaxRank.SPECIES, "Species high", confidence=0.95, taxon_id="s2"),
        make_assignment(TaxRank.GENUS, "Genus", confidence=0.99, taxon_id="g1"),
        make_assignment(TaxRank.SPECIES, "Unreliable", confidence=0.7, taxon_id="s3"),
    ]
    assert pick_best_species(assignments) == "Species high"


def test_pick_best_species_no_species():
    assert (
        pick_best_species(
            [make_assignment(TaxRank.GENUS, "Escherichia", confidence=0.99)]
        )
        is None
    )
    assert (
        pick_best_species(
            [make_assignment(TaxRank.SPECIES, "Unknown sp.", confidence=0.7)]
        )
        is None
    )


def test_build_tax_profiles():
    contigs = [make_contig("c2"), make_contig("c1")]
    all_assignments = {
        "c1": [
            make_assignment(TaxRank.SPECIES, "Escherichia coli", confidence=0.9),
            make_assignment(TaxRank.DOMAIN, "Bacteria", confidence=0.95),
            make_assignment(TaxRank.GENUS, "Escherichia", confidence=0.85),
            make_assignment(TaxRank.SPECIES, "Unknown sp.", confidence=0.4),
            make_assignment(TaxRank.GENUS, "Other genus", confidence=0.6),
        ],
        "c2": [make_assignment(TaxRank.GENUS, "Bacillus", confidence=0.75)],
    }
    contigs_snapshot = copy.deepcopy(contigs)
    assignments_snapshot = copy.deepcopy(all_assignments)

    profiles = build_tax_profiles(contigs, all_assignments)

    assert [profile.contig_id for profile in profiles] == ["c1", "c2"]
    first = profiles[0]
    assert [a.rank for a in first.assignments] == [
        TaxRank.DOMAIN,
        TaxRank.GENUS,
        TaxRank.SPECIES,
    ]
    assert first.best_species == "Escherichia coli"
    assert first.best_genus == "Escherichia"
    assert first.domain == "Bacteria"
    assert first.is_classified is True
    second = profiles[1]
    assert second.best_species is None
    assert second.best_genus == "Bacillus"
    assert second.domain is None
    assert second.is_classified is False
    assert contigs == contigs_snapshot
    assert all_assignments == assignments_snapshot


def test_build_tax_profiles_empty_assignments():
    profiles = build_tax_profiles(
        [make_contig("c9")], {"c1": [make_assignment(TaxRank.DOMAIN, "Bacteria")]}
    )
    assert len(profiles) == 1
    profile = profiles[0]
    assert profile.contig_id == "c9"
    assert profile.assignments == []
    assert profile.best_species is None
    assert profile.best_genus is None
    assert profile.domain is None
    assert profile.is_classified is False
