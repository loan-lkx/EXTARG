import copy

from extarg.assemble.contigs import LocalContig
from extarg.evidence.domain import DomainHit, DomainProfile, DomainSource
from extarg.evidence.mge import MGEHit, MGEProfile, MGEType
from extarg.evidence.mrg import MRGHit, MRGProfile, MRGType
from extarg.evidence.synteny import (
    SyntenyProfile,
    SyntenyScore,
    SyntenySignal,
    build_synteny_profiles,
    classify_signal,
    compute_composite,
    score_domain,
    score_mge,
    score_mrg,
    score_tax,
)
from extarg.evidence.taxonomy import TaxAssignment, TaxProfile, TaxRank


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


def make_mge_profile(contig_id="c1", reliable=True, has=True):
    hits = []
    if has:
        hits.append(
            MGEHit(
                contig_id=contig_id,
                mge_type=MGEType.IS,
                mge_name="IS26",
                start=0,
                end=20,
                strand="+",
                identity=0.9 if reliable else 0.5,
                coverage=0.9,
            )
        )
    return MGEProfile(contig_id, hits, [], len(hits) * 20, 0.2 if has else 0.0)


def make_mrg_profile(contig_id="c1", rich=False, has=True):
    hits = []
    if has:
        hits.append(
            MRGHit(
                contig_id=contig_id,
                mrg_type=MRGType.EFFLUX,
                mrg_name="acrB",
                start=0,
                end=20,
                strand="+",
                identity=0.9,
                coverage=0.9,
            )
        )
    return MRGProfile(
        contig_id,
        hits,
        {MRGType.EFFLUX} if has else set(),
        len(hits) * 20,
        0.3 if rich else 0.1,
    )


def make_tax_profile(contig_id="c1", species=False, genus=False):
    assignments = []
    if species:
        assignments.append(
            TaxAssignment(TaxRank.SPECIES, "Escherichia coli", "s1", 0.95, "blast")
        )
    if genus:
        assignments.append(
            TaxAssignment(TaxRank.GENUS, "Escherichia", "g1", 0.75, "blast")
        )
    return TaxProfile(
        contig_id,
        assignments,
        "Escherichia coli" if species else None,
        "Escherichia" if genus else None,
    )


def make_domain_profile(contig_id="c1", rich=False, has=True):
    hits = []
    if has:
        hits.append(
            DomainHit(
                contig_id=contig_id,
                domain_id="PF00001",
                domain_name="ABC transporter",
                source=DomainSource.PFAM,
                start=0,
                end=20,
                evalue=1e-20,
                score=50.0,
            )
        )
    return DomainProfile(
        contig_id, hits, {"PF00001"} if has else set(), len(hits) * 20, 0.3 if rich else 0.1
    )


def test_score_mge_has_mge():
    assert score_mge(make_mge_profile()) == 1.0
    assert score_mge(None) == 0.0


def test_score_mge_no_mge():
    assert score_mge(make_mge_profile(has=False)) == 0.0
    assert score_mge(make_mge_profile(reliable=False)) == 0.0


def test_score_mrg_rich():
    assert score_mrg(make_mrg_profile(rich=True)) == 1.0


def test_score_mrg_has_mrg():
    assert score_mrg(make_mrg_profile()) == 0.5
    assert score_mrg(make_mrg_profile(has=False)) == 0.0


def test_score_tax_species():
    assert score_tax(make_tax_profile(species=True, genus=True)) == 1.0
    assert score_tax(None) == 0.0


def test_score_tax_genus():
    assert score_tax(make_tax_profile(genus=True)) == 0.5
    assert score_tax(make_tax_profile()) == 0.0


def test_score_domain_rich():
    assert score_domain(make_domain_profile(rich=True)) == 1.0
    assert score_domain(make_domain_profile()) == 0.5
    assert score_domain(make_domain_profile(has=False)) == 0.0


def test_classify_signal():
    assert classify_signal(0) == SyntenySignal.NONE
    assert classify_signal(1) == SyntenySignal.WEAK
    assert classify_signal(2) == SyntenySignal.MODERATE
    assert classify_signal(3) == SyntenySignal.STRONG
    assert classify_signal(4) == SyntenySignal.STRONG


def test_compute_composite_default_weights():
    value = compute_composite(1.0, 0.5, 0.0, 1.0)
    assert abs(value - 0.675) < 1e-12
    assert compute_composite(1.0, 1.0, 1.0, 1.0) == 1.0
    assert compute_composite(0.0, 0.0, 0.0, 0.0) == 0.0

    custom = {"mge": 1.0, "mrg": 1.0, "tax": 1.0, "domain": 1.0}
    snapshot = copy.deepcopy(custom)
    assert abs(compute_composite(1.0, 0.0, 0.0, 0.0, custom) - 0.25) < 1e-12
    assert custom == snapshot
    assert (
        compute_composite(
            1.0,
            1.0,
            1.0,
            1.0,
            {"mge": -1.0, "mrg": -1.0, "tax": -1.0, "domain": -1.0},
        )
        == 0.0
    )


def test_build_synteny_profiles():
    contigs = [make_contig("c3"), make_contig("c1"), make_contig("c2")]
    mge_profiles = {"c1": make_mge_profile("c1")}
    mrg_profiles = {"c2": make_mrg_profile("c2", rich=True)}
    tax_profiles = {}
    domain_profiles = {}
    snapshots = [
        copy.deepcopy(contigs),
        copy.deepcopy(mge_profiles),
        copy.deepcopy(mrg_profiles),
        copy.deepcopy(tax_profiles),
        copy.deepcopy(domain_profiles),
    ]

    profiles = build_synteny_profiles(
        contigs, mge_profiles, mrg_profiles, tax_profiles, domain_profiles
    )

    assert [profile.contig_id for profile in profiles] == ["c1", "c2", "c3"]
    assert profiles[0].score.mge_score == 1.0
    assert profiles[0].score.signal == SyntenySignal.WEAK
    assert profiles[1].score.mrg_score == 1.0
    assert profiles[1].score.signal == SyntenySignal.WEAK
    assert profiles[2].mge is None
    assert profiles[2].mrg is None
    assert profiles[2].tax is None
    assert profiles[2].domain is None
    assert profiles[2].score.signal == SyntenySignal.NONE
    assert profiles[2].score.composite == 0.0
    assert contigs == snapshots[0]
    assert mge_profiles == snapshots[1]
    assert mrg_profiles == snapshots[2]
    assert tax_profiles == snapshots[3]
    assert domain_profiles == snapshots[4]


def test_build_synteny_profiles_all_evidence():
    profiles = build_synteny_profiles(
        [make_contig("c1")],
        {"c1": make_mge_profile("c1")},
        {"c1": make_mrg_profile("c1", rich=True)},
        {"c1": make_tax_profile("c1", species=True, genus=True)},
        {"c1": make_domain_profile("c1", rich=True)},
    )
    profile = profiles[0]
    assert profile.score.signal == SyntenySignal.STRONG
    assert profile.score.composite == 1.0
    assert profile.score.is_high_confidence is True
    assert profile.evidence_count == 4


def test_build_synteny_profiles_no_evidence():
    profiles = build_synteny_profiles(
        [make_contig("c1")], {}, {}, {}, {}
    )
    profile = profiles[0]
    assert profile.evidence_count == 0
    assert profile.score.signal == SyntenySignal.NONE
    assert profile.score.composite == 0.0
    assert profile.score.is_high_confidence is False


def test_synteny_score_is_high_confidence():
    strong = SyntenyScore("c1", 1.0, 1.0, 1.0, 1.0, 0.7, SyntenySignal.STRONG)
    borderline = SyntenyScore("c1", 1.0, 1.0, 1.0, 1.0, 0.69, SyntenySignal.STRONG)
    moderate = SyntenyScore("c1", 1.0, 1.0, 0.0, 0.0, 0.7, SyntenySignal.MODERATE)
    assert strong.is_high_confidence is True
    assert borderline.is_high_confidence is False
    assert moderate.is_high_confidence is False


def test_synteny_profile_evidence_count():
    profile = SyntenyProfile(
        "c1",
        make_mge_profile(reliable=False),
        None,
        make_tax_profile(genus=True),
        make_domain_profile(rich=True),
        SyntenyScore("c1", 0.0, 0.0, 0.5, 1.0, 0.45, SyntenySignal.MODERATE),
    )
    assert profile.evidence_count == 2
