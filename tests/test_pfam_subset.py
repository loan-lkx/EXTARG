from __future__ import annotations

import gzip

from extarg.common import pfam

METADATA = """\
PF00005\tABC_tran\tDomain\tCL0023\t25\t25\t137\tPF00005.34\tABC transporter
PF00144\tBeta-lactamase\tDomain\tCL0013\t20\t20\t200\tPF00144.22\tBeta-lactamase
PF00440\tTetR_N\tDomain\tCL0123\t18\t18\t60\tPF00440.21\tBacterial regulatory proteins, tetR family
PF00589\tPhage_integrase\tDomain\tCL0021\t22\t22\t150\tPF00589.25\tPhage integrase family
PF99999\tRibosomal_L1\tDomain\tCL0001\t30\t30\t100\tPF99999.1\tRibosomal protein L1
"""

HMM = """\
HMMER3/f
NAME  ABC_tran
ACC   PF00005.34
//
HMMER3/f
NAME  Beta-lactamase
ACC   PF00144.22
//
HMMER3/f
NAME  TetR_N
ACC   PF00440.21
//
HMMER3/f
NAME  Phage_integrase
ACC   PF00589.25
//
HMMER3/f
NAME  Ribosomal_L1
ACC   PF99999.1
//
"""


def test_strip_version() -> None:
    assert pfam.strip_version("PF00001.28") == "PF00001"
    assert pfam.strip_version("PF00001") == "PF00001"


def test_select_pfam_accessions_by_category(tmp_path) -> None:
    metadata = tmp_path / "domain_metadata.tsv"
    metadata.write_text(METADATA, encoding="utf-8")

    entries = pfam.select_pfam_accessions(metadata)
    by_accession = {entry.accession: entry.category for entry in entries}

    assert by_accession == {
        "PF00005": "MRG_transport",
        "PF00144": "ARG_enzyme",
        "PF00440": "MRG_regulator",
        "PF00589": "MGE_mobility",
    }
    assert "PF99999" not in by_accession


def test_select_is_sorted_and_deduplicated(tmp_path) -> None:
    metadata = tmp_path / "domain_metadata.tsv"
    metadata.write_text(METADATA + METADATA, encoding="utf-8")

    accessions = [entry.accession for entry in pfam.select_pfam_accessions(metadata)]
    assert accessions == ["PF00005", "PF00144", "PF00440", "PF00589"]


def test_extract_hmm_records_plain_and_gzip(tmp_path) -> None:
    selected = ["PF00005", "PF00144", "PF00440", "PF00589"]

    plain = tmp_path / "full.hmm"
    plain.write_text(HMM, encoding="utf-8")
    out = tmp_path / "subset.hmm"
    assert pfam.extract_hmm_records(plain, selected, out) == 4
    text = out.read_text(encoding="utf-8")
    assert "PF99999" not in text
    assert text.count("HMMER3/") == 4
    assert text.count("//") == 4

    compressed = tmp_path / "full.hmm.gz"
    with gzip.open(compressed, "wt", encoding="utf-8") as handle:
        handle.write(HMM)
    out_gz = tmp_path / "subset_from_gz.hmm"
    assert pfam.extract_hmm_records(compressed, selected, out_gz) == 4
    assert out_gz.read_text(encoding="utf-8") == text


def test_write_accession_manifest(tmp_path) -> None:
    metadata = tmp_path / "domain_metadata.tsv"
    metadata.write_text(METADATA, encoding="utf-8")
    entries = pfam.select_pfam_accessions(metadata)
    manifest = tmp_path / "manifest.tsv"

    pfam.write_accession_manifest(entries, manifest)

    lines = manifest.read_text(encoding="utf-8").splitlines()
    assert lines[0] == "accession\tname\tcategory\tdescription"
    assert len(lines) == len(entries) + 1
