import copy

from extarg.assemble.contigs import LocalContig
from extarg.evidence.abundance import (
    RepliconAbundance,
    compute_relative_abundance,
    compute_rpkm,
    estimate_abundance,
)


def make_contig(contig_id, seq, seed_len=4):
    left = seq[:-seed_len] if len(seq) > seed_len else ""
    right = ""
    seed = seq[-seed_len:] if len(seq) >= seed_len else seq
    return LocalContig(
        contig_id=contig_id,
        seq=seq,
        seed_start=len(left),
        seed_end=len(left) + len(seed),
        flank_left=left,
        flank_right=right,
        flank_len=len(left),
    )


def test_compute_rpkm_normal():
    # (10 * 1e9) / (1000 * 1_000_000) = 10
    assert compute_rpkm(10, 1000, 1_000_000) == 10.0


def test_compute_rpkm_zero_length():
    assert compute_rpkm(10, 0, 1_000_000) == 0.0


def test_compute_rpkm_zero_total_reads():
    assert compute_rpkm(10, 1000, 0) == 0.0


def test_compute_rpkm_zero_reads():
    assert compute_rpkm(0, 1000, 1_000_000) == 0.0


def test_replicon_abundance_is_detected():
    assert RepliconAbundance("r1", 100, 1, 0.0, 0.0).is_detected is True
    assert RepliconAbundance("r1", 100, 0, 0.0, 0.0).is_detected is False


def test_compute_relative_abundance_normal():
    a = RepliconAbundance("a", 100, 30, 1.0, 0.0)
    b = RepliconAbundance("b", 100, 70, 2.0, 0.0)
    out = compute_relative_abundance([a, b])
    assert out[0].relative_abundance == 0.3
    assert out[1].relative_abundance == 0.7
    assert a.relative_abundance == 0.0
    assert b.relative_abundance == 0.0
    assert out[0] is not a and out[1] is not b


def test_compute_relative_abundance_zero_total():
    a = RepliconAbundance("a", 100, 0, 0.0, 0.5)
    b = RepliconAbundance("b", 100, 0, 0.0, 0.5)
    out = compute_relative_abundance([a, b])
    assert [x.relative_abundance for x in out] == [0.0, 0.0]


def test_estimate_abundance_basic():
    c2 = make_contig("c2", "A" * 500)
    c1 = make_contig("c1", "C" * 1000)
    read_counts = {"c1": 10, "c2": 10}
    out = estimate_abundance([c2, c1], read_counts, total_reads=1_000_000)
    assert [x.replicon_id for x in out] == ["c1", "c2"]
    assert all(isinstance(x, RepliconAbundance) for x in out)
    assert out[0].rpkm == compute_rpkm(10, 1000, 1_000_000)
    assert out[1].rpkm == compute_rpkm(10, 500, 1_000_000)
    assert abs(sum(x.relative_abundance for x in out) - 1.0) < 1e-12
    assert out[0].relative_abundance == 0.5
    assert out[1].relative_abundance == 0.5


def test_estimate_abundance_missing_read_count():
    c1 = make_contig("c1", "A" * 1000)
    c2 = make_contig("c2", "C" * 1000)
    out = estimate_abundance([c1, c2], {"c1": 5}, total_reads=1_000_000)
    by_id = {x.replicon_id: x for x in out}
    assert by_id["c1"].read_count == 5
    assert by_id["c2"].read_count == 0
    assert by_id["c2"].rpkm == 0.0
    assert by_id["c2"].relative_abundance == 0.0
    assert by_id["c1"].relative_abundance == 1.0


def test_estimate_abundance_returns_new_list():
    c1 = make_contig("c1", "A" * 100)
    original = copy.deepcopy(c1)
    contigs = [c1]
    read_counts = {"c1": 3}
    out = estimate_abundance(contigs, read_counts, total_reads=1000)
    assert out is not contigs
    assert len(out) == 1
    assert contigs[0].contig_id == original.contig_id
    assert contigs[0].seq == original.seq
    assert contigs[0].seed_start == original.seed_start
    assert contigs[0].seed_end == original.seed_end
