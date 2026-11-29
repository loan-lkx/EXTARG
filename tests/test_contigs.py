import json
import tempfile
from pathlib import Path

from extarg.assemble.contigs import (
    LocalContig,
    extract_local_contigs,
    extract_neighborhood,
    validate_local_contig,
    write_contigs,
    write_local_contigs_fasta,
)
from extarg.common.fastx import SequenceRecord
from extarg.seeds.probe import Probe



def P(seq="ACGT", ref="ref1", pos=0, strand="+"):
    return Probe(seq=seq, k=len(seq), source_ref=ref, position=pos, strand=strand)


def write_fasta(content):
    f = tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False, encoding="utf-8")
    try:
        f.write(content)
        f.flush()
        return f.name
    finally:
        f.close()


def test_extract_local_contigs_basic():
    path = write_fasta(">ref1\nAAAACCCCGGGGTTTT\n")
    try:
        probe = P("CCCC", ref="ref1", pos=4)
        contigs = extract_local_contigs([probe], path, flank_len=2)
        assert len(contigs) == 1
        c = contigs[0]
        assert c.contig_id == probe.probe_id
        assert c.flank_left == "AA"
        assert c.flank_right == "GG"
        assert c.seq == "AACCCCGG"
        assert c.seed_start == 2
        assert c.seed_end == 6
        assert c.flank_len == 2
        assert c.total_span == len(c.seq)
    finally:
        Path(path).unlink(missing_ok=True)


def test_extract_local_contigs_left_boundary():
    path = write_fasta(">ref1\nACGTACGT\n")
    try:
        probe = P("ACG", ref="ref1", pos=0)
        contigs = extract_local_contigs([probe], path, flank_len=5)
        assert len(contigs) == 1
        c = contigs[0]
        assert c.flank_left == ""
        assert c.seed_start == 0
        assert c.seq.startswith("ACG")
        assert c.seed_end == 3
        assert c.flank_right == "TACGT"
    finally:
        Path(path).unlink(missing_ok=True)


def test_extract_local_contigs_right_boundary():
    path = write_fasta(">ref1\nACGTACGT\n")
    try:
        probe = P("CGT", ref="ref1", pos=5)
        contigs = extract_local_contigs([probe], path, flank_len=5)
        assert len(contigs) == 1
        c = contigs[0]
        assert c.flank_right == ""
        assert c.flank_left == "ACGTA"
        assert c.seq.endswith("CGT")
        assert c.seed_end - c.seed_start == 3
    finally:
        Path(path).unlink(missing_ok=True)


def test_extract_local_contigs_missing_ref():
    path = write_fasta(">ref1\nAAAACCCCTTTT\n")
    try:
        probe = P("CCCC", ref="refX", pos=4)
        contigs = extract_local_contigs([probe], path, flank_len=2)
        assert contigs == []
    finally:
        Path(path).unlink(missing_ok=True)


def test_extract_local_contigs_short_sequence():
    path = write_fasta(">ref1\nACG\n")
    try:
        probe = P("ACGT", ref="ref1", pos=0)
        contigs = extract_local_contigs([probe], path, flank_len=2)
        assert contigs == []
    finally:
        Path(path).unlink(missing_ok=True)


def test_validate_local_contig_pass():
    c = LocalContig(
        contig_id="r:0:+",
        seq="AAACGTtt",
        seed_start=3,
        seed_end=6,
        flank_left="AAA",
        flank_right="tt",
        flank_len=3,
    )
    assert validate_local_contig(c, "CGT", min_left_flank=2, min_right_flank=2) is True


def test_validate_local_contig_wrong_seed():
    c = LocalContig(
        contig_id="r:0:+",
        seq="AAACGTtt",
        seed_start=3,
        seed_end=6,
        flank_left="AAA",
        flank_right="tt",
        flank_len=3,
    )
    assert validate_local_contig(c, "cgt") is True
    assert validate_local_contig(c, "TGA") is False


def test_validate_local_contig_insufficient_flank():
    c = LocalContig(
        contig_id="r:0:+",
        seq="AACGTt",
        seed_start=2,
        seed_end=5,
        flank_left="AA",
        flank_right="t",
        flank_len=2,
    )
    assert validate_local_contig(c, "CGT", min_left_flank=3, min_right_flank=0) is False
    assert validate_local_contig(c, "CGT", min_left_flank=0, min_right_flank=2) is False
    assert validate_local_contig(c, "CGT", min_left_flank=2, min_right_flank=1) is True


def test_write_local_contigs_fasta():
    c = LocalContig(
        contig_id="ref1:4:+",
        seq="AACCCCGG",
        seed_start=2,
        seed_end=6,
        flank_left="AA",
        flank_right="GG",
        flank_len=2,
    )
    with tempfile.TemporaryDirectory() as td:
        out = Path(td) / "contigs.fa"
        write_local_contigs_fasta([c], str(out))
        content = out.read_text(encoding="utf-8")
    assert ">ref1:4:+ seed_start=2 seed_end=6 flank_len=2" in content
    assert "AACCCCGG" in content


def test_extract_local_contigs_empty_input():
    path = write_fasta(">ref1\nAAAACCCCTTTT\n")
    try:
        assert extract_local_contigs([], path, flank_len=2) == []
    finally:
        Path(path).unlink(missing_ok=True)


def test_extract_neighborhood_clamps_boundaries():
    record = SequenceRecord(identifier="r1", sequence="AAACCCGGGTTT")
    local = extract_neighborhood(record, 3, 4, 3)
    assert local.contig_id == "r1"
    assert local.seq == "AAACCCGGGT"
    assert local.seed_start == 3
    assert local.seed_end == 6
    assert local.flank_left == "AAA"
    assert local.flank_right == "GGGT"


def test_write_contigs_writes_report(tmp_path):
    local = extract_neighborhood(
        SequenceRecord(identifier="c1", sequence="AAACCCGGGTTT"), 3, 4, 3
    )
    local.coverage = 2.5
    short = LocalContig(
        contig_id="c2",
        seq="ACG",
        seed_start=0,
        seed_end=3,
        flank_left="",
        flank_right="",
        flank_len=0,
        coverage=1.0,
        incomplete=True,
    )
    fasta = tmp_path / "contigs.fasta"
    report = tmp_path / "assembly_report.json"
    write_contigs(fasta, [local, short], report_path=report, seed_success=2, seed_failed=1)
    payload = json.loads(report.read_text(encoding="utf-8"))
    assert ">c1 seed_start=3 seed_end=6 flank_len=4" in fasta.read_text(encoding="utf-8")
    assert payload["contig_count"] == 2
    assert payload["total_bases"] == 13
    assert payload["n50"] == 10
    assert payload["coverage"] == {"c1": 2.5, "c2": 1.0}
    assert payload["incomplete_contigs"] == ["c2"]
    assert payload["seed_success"] == 2
    assert payload["seed_failed"] == 1

