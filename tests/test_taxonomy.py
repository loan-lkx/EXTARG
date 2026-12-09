import copy

import pytest

from extarg.assemble.contigs import LocalContig
from extarg.common.blast import AlignmentRow
from extarg.evidence.taxonomy import (
    TaxAssignment,
    TaxonCandidate,
    TaxProfile,
    TaxRank,
    build_sample_tax_profile,
    build_tax_profiles,
    candidate_taxa,
    filter_reliable_assignments,
    load_sample_tax_profile,
    pick_best_species,
    write_sample_tax_profile,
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


def make_candidate(accession, species, replicon="chromosome", support=1.0):
    return TaxonCandidate(
        accession=accession,
        species=species,
        replicon=replicon,
        marker_support=support,
    )


def test_build_sample_tax_profile_aggregates_by_species():
    hits = [
        make_candidate("r1", "Escherichia coli", support=0.9),
        make_candidate("r2", "Escherichia coli", replicon="plasmid", support=0.5),
        make_candidate("r3", "Bacillus subtilis", support=1.0),
    ]
    profiles = build_sample_tax_profile(hits)

    assert [profile.species for profile in profiles] == [
        "Escherichia coli",
        "Bacillus subtilis",
    ]
    ecoli = profiles[0]
    assert ecoli.queries == 2
    assert ecoli.replicons == ("chromosome", "plasmid")
    assert ecoli.total_support == pytest.approx(1.4)
    assert ecoli.mean_support == pytest.approx(0.7)
    assert ecoli.max_support == pytest.approx(0.9)
    bacillus = profiles[1]
    assert bacillus.queries == 1
    assert bacillus.total_support == pytest.approx(1.0)


def make_alignment_row(query_id, subject_id="16S|Escherichia coli|chromosome"):
    return AlignmentRow(
        query_id=query_id,
        subject_id=subject_id,
        identity=99.0,
        alignment_length=1500,
        query_start=1,
        query_end=1500,
        subject_start=1,
        subject_end=1500,
        evalue=1e-50,
        bitscore=1000.0,
    )


def test_candidate_taxa_support_cap_for_genome_queries():
    rows = [make_alignment_row("genome1")]
    query_lengths = {"genome1": 5_000_000}

    uncapped = candidate_taxa(rows, {}, query_lengths=query_lengths)
    capped = candidate_taxa(
        rows, {}, query_lengths=query_lengths, support_length_cap=2000
    )

    assert uncapped[0].species == "Escherichia coli"
    assert uncapped[0].marker_support == pytest.approx(0.99 * 1500 / 5_000_000)
    assert capped[0].marker_support == pytest.approx(0.99 * 1500 / 2000)


def test_build_sample_tax_profile_empty(tmp_path):
    assert build_sample_tax_profile([]) == []
    missing = tmp_path / "missing.tsv"
    assert load_sample_tax_profile(missing) == []


def test_sample_tax_profile_roundtrip(tmp_path):
    hits = [
        make_candidate("r1", "Escherichia coli", support=0.9),
        make_candidate("r2", "Escherichia coli", replicon="plasmid", support=0.5),
    ]
    path = tmp_path / "tax_profile.tsv"
    write_sample_tax_profile(build_sample_tax_profile(hits), path)

    loaded = load_sample_tax_profile(path)
    assert [profile.species for profile in loaded] == ["Escherichia coli"]
    assert loaded[0].queries == 2
    assert loaded[0].replicons == ("chromosome", "plasmid")
    assert loaded[0].total_support == pytest.approx(1.4)
    assert loaded[0].mean_support == pytest.approx(0.7)
    assert loaded[0].max_support == pytest.approx(0.9)
