"""Local contig extraction around seed positions."""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional

from extarg.common.fastx import ReadFiles, SequenceRecord, read_fastx
from extarg.seeds.probe import Probe

DEFAULT_ASSEMBLY_REPORT_NAME = "assembly_report.json"
MIN_NEIGHBORHOOD_RADIUS = 0



@dataclass
class LocalContig:
    """A local neighborhood sequence extracted around a seed site.

    Attributes:
        contig_id: Identifier of the local contig.
        seq: Full contig sequence including flanks and seed.
        seed_start: 0-based start index of the seed within the contig.
        seed_end: 0-based exclusive end index of the seed within the contig.
        flank_left: Left flanking sequence.
        flank_right: Right flanking sequence.
        flank_len: Maximum flank length requested per side.
    """

    contig_id: str
    seq: str
    seed_start: int
    seed_end: int
    flank_left: str
    flank_right: str
    flank_len: int
    coverage: float = 0.0
    incomplete: bool = False

    @property

    def total_span(self) -> int:
        """Return the total length of the local contig sequence.

        Returns:
            Total length of ``flank_left + seed + flank_right``.
        """
        return len(self.flank_left) + (self.seed_end - self.seed_start) + len(self.flank_right)


def _load_reference_sequences(fasta_path: str) -> Dict[str, str]:
    """Load reference sequences from a FASTA file.

    Args:
        fasta_path: Path to the input FASTA file.

    Returns:
        A mapping from sequence identifier to sequence string.
    """
    refs: Dict[str, str] = {}
    for record in read_fastx(fasta_path, min_len=1, max_n_ratio=1.0, trim_q=0):
        refs[record.id] = record.seq
    return refs


def extract_local_contigs(
    probes: List[Probe],
    fasta_path: str,
    flank_len: int = 500,
    min_flank: int = 0,
) -> List[LocalContig]:
    """Extract local neighborhood contigs around probe seed positions.

    Args:
        probes: Probe locations defining seed positions in reference sequences.
        fasta_path: Path to the reference FASTA file.
        flank_len: Maximum number of bases to include on each flank.
        min_flank: Minimum required flank length on each side. Probes whose left
            or right flank is shorter than this value are skipped.

    Returns:
        A list of LocalContig objects in the order of valid input probes.
    """
    refs = _load_reference_sequences(fasta_path)
    contigs: List[LocalContig] = []

    for probe in probes:
        ref_seq = refs.get(probe.source_ref)
        if ref_seq is None:
            continue

        pos = probe.position
        k = probe.k
        if pos < 0 or pos + k > len(ref_seq):
            continue

        left_start = max(0, pos - flank_len)
        right_end = min(len(ref_seq), pos + k + flank_len)

        flank_left = ref_seq[left_start:pos]
        seed_seq = ref_seq[pos : pos + k]
        flank_right = ref_seq[pos + k : right_end]

        if len(flank_left) < min_flank or len(flank_right) < min_flank:
            continue

        seq = flank_left + seed_seq + flank_right
        seed_start = len(flank_left)
        seed_end = seed_start + k
        contig_id = probe.probe_id

        contigs.append(
            LocalContig(
                contig_id=contig_id,
                seq=seq,
                seed_start=seed_start,
                seed_end=seed_end,
                flank_left=flank_left,
                flank_right=flank_right,
                flank_len=flank_len,
            )
        )

    return contigs


def validate_local_contig(
    contig: LocalContig,
    expected_seed: str,
    min_left_flank: int = 0,
    min_right_flank: int = 0,
) -> bool:
    """Validate a local contig seed sequence and flank lengths.

    Args:
        contig: Local contig to validate.
        expected_seed: Expected seed sequence.
        min_left_flank: Minimum required left flank length.
        min_right_flank: Minimum required right flank length.

    Returns:
        True if the contig seed matches the expected seed (case-insensitive) and
        both flanks satisfy the minimum length requirements, otherwise False.
    """
    seed_seq = contig.seq[contig.seed_start : contig.seed_end]
    if seed_seq.upper() != expected_seed.upper():
        return False
    if len(contig.flank_left) < min_left_flank:
        return False
    if len(contig.flank_right) < min_right_flank:
        return False
    return True


def write_local_contigs_fasta(
    contigs: List[LocalContig],
    output_path: str,
) -> None:
    """Write local contigs to a FASTA file.

    Args:
        contigs: Local contigs to write.
        output_path: Destination FASTA file path.

    Returns:
        None.
    """
    path = Path(output_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="\n") as f:
        if not contigs:
            return
        for contig in contigs:
            header = (
                f">{contig.contig_id} seed_start={contig.seed_start} "
                f"seed_end={contig.seed_end} flank_len={contig.flank_len}"
            )
            f.write(header + "\n")
            f.write(contig.seq + "\n")


def extract_neighborhood(
    contig: SequenceRecord,
    seed_position: int,
    radius: int,
    seed_length: int = 0,
) -> LocalContig:
    """Extract a local neighborhood around a seed position in an assembled contig."""
    seq = contig.sequence
    radius = max(MIN_NEIGHBORHOOD_RADIUS, int(radius))
    seed_length = max(0, int(seed_length))
    position = max(0, min(int(seed_position), len(seq)))
    start = max(0, position - radius)
    end = min(len(seq), position + seed_length + radius)
    flank_left = seq[start:position]
    flank_right = seq[position + seed_length : end]
    return LocalContig(
        contig_id=contig.identifier,
        seq=seq[start:end],
        seed_start=position - start,
        seed_end=position - start + seed_length,
        flank_left=flank_left,
        flank_right=flank_right,
        flank_len=radius,
    )


def _compute_n50(lengths: List[int]) -> int:
    """Compute N50 from a list of contig lengths."""
    if not lengths:
        return 0
    ordered = sorted(lengths, reverse=True)
    target = sum(ordered) / 2.0
    cumulative = 0
    for length in ordered:
        cumulative += length
        if cumulative >= target:
            return length
    return ordered[-1]


def write_contigs(
    path: Path,
    contigs: List[LocalContig],
    *,
    report_path: Optional[Path] = None,
    seed_success: Optional[int] = None,
    seed_failed: Optional[int] = None,
) -> None:
    """Write local contigs to FASTA and a JSON assembly QC report."""
    destination = Path(path)
    write_local_contigs_fasta(contigs, str(destination))
    report = (
        Path(report_path)
        if report_path is not None
        else destination.parent / DEFAULT_ASSEMBLY_REPORT_NAME
    )
    lengths = [len(contig.seq) for contig in contigs]
    distribution = [
        {
            "contig_id": contig.contig_id,
            "length": len(contig.seq),
            "coverage": float(contig.coverage),
            "incomplete": bool(contig.incomplete),
        }
        for contig in sorted(contigs, key=lambda item: item.contig_id)
    ]
    payload = {
        "contig_count": len(contigs),
        "total_bases": sum(lengths),
        "n50": _compute_n50(lengths),
        "length_distribution": distribution,
        "coverage": {
            contig.contig_id: float(contig.coverage)
            for contig in sorted(contigs, key=lambda item: item.contig_id)
        },
        "incomplete": any(bool(contig.incomplete) for contig in contigs),
        "incomplete_contigs": [
            contig.contig_id
            for contig in sorted(contigs, key=lambda item: item.contig_id)
            if contig.incomplete
        ],
        "seed_success": len(contigs) if seed_success is None else int(seed_success),
        "seed_failed": 0 if seed_failed is None else int(seed_failed),
    }
    report.parent.mkdir(parents=True, exist_ok=True)
    report.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

