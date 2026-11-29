import csv
import tempfile
from pathlib import Path

import pytest

from extarg.seeds.coverage import ProbeCoverage
from extarg.seeds.export import (
    export_probes,
    export_to_bed,
    export_to_csv,
    export_to_fasta,
)
from extarg.seeds.probe import Probe


def P(seq="ACGTACGT", ref="ref1", pos=0, strand="+"):
    return Probe(seq=seq, k=len(seq), source_ref=ref, position=pos, strand=strand)


def C(probe, ref_id="ref1", hit_count=1, unique=True, positions=None):
    return ProbeCoverage(
        probe=probe,
        ref_id=ref_id,
        hit_count=hit_count,
        unique=unique,
        covered_positions=set(positions or {probe.position}),
    )


def test_export_to_fasta():
    probes = [P("ACGT", "chr1", 10, "+"), P("TTAA", "chr1", 20, "-")]
    with tempfile.TemporaryDirectory() as td:
        out = Path(td) / "p.fa"
        export_to_fasta(probes, str(out))
        content = out.read_text(encoding="utf-8")
    assert f">{probes[0].probe_id} source_ref=chr1 position=10 strand=+" in content
    assert f">{probes[1].probe_id} source_ref=chr1 position=20 strand=-" in content
    assert "\nACGT\n" in content
    assert "\nTTAA\n" in content


def test_export_to_fasta_line_width():
    seq = "ACGTACGTACGT"  # 12
    probes = [P(seq, "r", 0, "+")]
    with tempfile.TemporaryDirectory() as td:
        out = Path(td) / "p.fa"
        export_to_fasta(probes, str(out), line_width=5)
        lines = out.read_text(encoding="utf-8").splitlines()
    assert lines[0].startswith(">")
    assert lines[1] == "ACGTA"
    assert lines[2] == "CGTAC"
    assert lines[3] == "GT"


def test_export_to_csv():
    probes = [P("ACGTACGT", "refA", 5, "+")]
    with tempfile.TemporaryDirectory() as td:
        out = Path(td) / "p.csv"
        export_to_csv(probes, str(out))
        with out.open(newline="", encoding="utf-8") as f:
            rows = list(csv.DictReader(f))
    assert len(rows) == 1
    r = rows[0]
    assert r["probe_id"] == probes[0].probe_id
    assert r["seq"] == "ACGTACGT"
    assert r["k"] == "8"
    assert r["source_ref"] == "refA"
    assert r["position"] == "5"
    assert r["strand"] == "+"
    assert abs(float(r["gc_content"]) - probes[0].gc_content) < 1e-9
    assert abs(float(r["melting_temp"]) - probes[0].melting_temp) < 1e-9


def test_export_to_csv_with_coverage():
    p = P("ACGTACGT", "refA", 5, "+")
    c = C(p, ref_id="refA", hit_count=1, unique=True, positions={5, 7})
    with tempfile.TemporaryDirectory() as td:
        out = Path(td) / "p.csv"
        export_to_csv([p], str(out), include_coverage=True, coverages=[c])
        with out.open(newline="", encoding="utf-8") as f:
            rows = list(csv.DictReader(f))
    assert rows[0]["ref_id"] == "refA"
    assert rows[0]["hit_count"] == "1"
    assert rows[0]["unique"] in ("True", "true", "1")
    assert rows[0]["coverage_span"] == str(c.coverage_span)
    with tempfile.TemporaryDirectory() as td:
        out = Path(td) / "bad.csv"
        with pytest.raises(ValueError):
            export_to_csv([p], str(out), include_coverage=True, coverages=[])
        with pytest.raises(ValueError):
            export_to_csv([p], str(out), include_coverage=True, coverages=None)


def test_export_to_bed():
    p = P("ACGTAC", "chr2", 100, "+")
    with tempfile.TemporaryDirectory() as td:
        out = Path(td) / "p.bed"
        export_to_bed([p], str(out))
        lines = out.read_text(encoding="utf-8").strip().splitlines()
    assert len(lines) == 1
    chrom, start, end, name, score, strand = lines[0].split("\t")
    assert chrom == "chr2"
    assert start == "100"
    assert end == "106"
    assert name == p.probe_id
    assert score == "0"
    assert strand == "+"


def test_export_to_bed_strand():
    probes = [P("ACGT", "c", 0, "+"), P("ACGT", "c", 10, "-")]
    with tempfile.TemporaryDirectory() as td:
        out = Path(td) / "p.bed"
        export_to_bed(probes, str(out))
        lines = out.read_text(encoding="utf-8").strip().splitlines()
    assert lines[0].split("\t")[5] == "+"
    assert lines[1].split("\t")[5] == "-"


def test_export_probes_all_formats():
    probes = [P("ACGTACGT", "r", 0, "+")]
    with tempfile.TemporaryDirectory() as td:
        paths = export_probes(probes, td)
        assert set(paths.keys()) == {"fasta", "csv", "bed"}
        for p in paths.values():
            assert Path(p).exists()
            assert Path(p).stat().st_size >= 0


def test_export_probes_selected_formats():
    probes = [P("ACGTACGT", "r", 0, "+")]
    with tempfile.TemporaryDirectory() as td:
        paths = export_probes(probes, td, formats=["fasta", "csv"])
        assert set(paths.keys()) == {"fasta", "csv"}
        assert not (Path(td) / "probes.bed").exists()
        assert Path(paths["fasta"]).exists()
        assert Path(paths["csv"]).exists()


def test_export_empty_probes():
    with tempfile.TemporaryDirectory() as td:
        fa = Path(td) / "e.fa"
        csvp = Path(td) / "e.csv"
        bed = Path(td) / "e.bed"
        export_to_fasta([], str(fa))
        export_to_csv([], str(csvp))
        export_to_bed([], str(bed))
        assert fa.exists() and fa.read_text(encoding="utf-8") == ""
        assert csvp.exists() and csvp.read_text(encoding="utf-8") == ""
        assert bed.exists() and bed.read_text(encoding="utf-8") == ""


def test_export_creates_output_dir():
    probes = [P("ACGTACGT", "r", 0, "+")]
    with tempfile.TemporaryDirectory() as td:
        out_dir = Path(td) / "nested" / "dir"
        assert not out_dir.exists()
        paths = export_probes(probes, str(out_dir), formats=["fasta"])
        assert out_dir.exists()
        assert Path(paths["fasta"]).exists()
