import tempfile
from pathlib import Path

from extarg.seeds.probe import (
    Probe,
    extract_probes,
    extract_probes_from_fasta,
)


def test_probe_properties():
    p = Probe(seq="ACGT", k=4, source_ref="ref1", position=10, strand="+")
    assert p.probe_id == "ref1:10:+"
    assert p.gc_content == 0.5
    assert p.melting_temp == 12.0  # 2*(A+T=2) + 4*(G+C=2)


def test_extract_probes_basic():
    seq = "ACGTACG"  # len 7, k=5 -> positions 0,1,2
    probes = extract_probes(seq, "r", k=5, step=1, canonical=False)
    assert len(probes) == 3
    assert [p.position for p in probes] == [0, 1, 2]
    assert [p.seq for p in probes] == ["ACGTA", "CGTAC", "GTACG"]
    assert all(p.source_ref == "r" and p.k == 5 and p.strand == "+" for p in probes)


def test_extract_probes_skip_N():
    seq = "ACNGTAC"  # k=3 windows: ACN, CNG, NGT, GTA, TAC
    probes = extract_probes(seq, "r", k=3, step=1, canonical=False)
    assert [p.seq for p in probes] == ["GTA", "TAC"]
    assert [p.position for p in probes] == [3, 4]


def test_extract_probes_step():
    seq = "ACGTACGTAC"  # len 10, k=3, step=3 -> 0,3,6
    probes = extract_probes(seq, "r", k=3, step=3, canonical=False)
    assert [p.position for p in probes] == [0, 3, 6]
    assert [p.seq for p in probes] == [seq[i : i + 3] for i in (0, 3, 6)]


def test_extract_probes_canonical():
    # "TTTAA" rc is "TTAAA", min is "TTAAA"; strand stays original "+"
    seq = "TTTAA"
    probes = extract_probes(seq, "r", k=5, step=1, canonical=True)
    assert len(probes) == 1
    p = probes[0]
    assert p.seq == "TTAAA"
    assert p.strand == "+"
    assert p.position == 0


def test_extract_probes_non_canonical():
    seq = "TTTAA"
    probes = extract_probes(seq, "r", k=5, step=1, canonical=False)
    assert len(probes) == 1
    p = probes[0]
    assert p.seq == "TTTAA"
    assert p.strand == "+"


def test_extract_probes_from_fasta():
    fasta = ">refA\nACGTACGT\n>refB\nTTTTAAAA\n"
    with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as f:
        f.write(fasta)
        path = f.name
    try:
        probes = extract_probes_from_fasta(path, k=4, step=2, canonical=False)
        refs = [p.source_ref for p in probes]
        assert "refA" in refs and "refB" in refs
        # refA len8 k4 step2 -> 0,2,4; refB -> 0,2,4
        assert refs.count("refA") == 3
        assert refs.count("refB") == 3
        assert len(probes) == 6
    finally:
        Path(path).unlink(missing_ok=True)


def test_extract_probes_max_per_ref():
    fasta = ">a\nACGTACGTACGT\n>b\nTTTTCCCCAAAA\n"
    with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as f:
        f.write(fasta)
        path = f.name
    try:
        probes = extract_probes_from_fasta(path, k=4, step=1, canonical=False, max_probes_per_ref=2)
        refs = [p.source_ref for p in probes]
        assert refs.count("a") == 2
        assert refs.count("b") == 2
        assert len(probes) == 4
    finally:
        Path(path).unlink(missing_ok=True)


def test_extract_probes_empty_sequence():
    assert extract_probes("", "r", k=5) == []
    assert extract_probes("ACG", "r", k=5) == []


def test_probe_gc_content_edge():
    assert Probe(seq="GGCCGG", k=6, source_ref="r", position=0, strand="+").gc_content == 1.0
    assert Probe(seq="AATTAA", k=6, source_ref="r", position=0, strand="+").gc_content == 0.0
