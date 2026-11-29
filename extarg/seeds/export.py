"""Export utilities for filtered probe sets."""

from __future__ import annotations

import csv
from pathlib import Path
from typing import Dict, List, Optional

from extarg.seeds.coverage import ProbeCoverage
from extarg.seeds.probe import Probe


def export_to_fasta(
    probes: List[Probe],
    output_path: str,
    line_width: int = 80,
) -> None:
    """Export probes to a FASTA file.

    Args:
        probes: Probes to export.
        output_path: Destination FASTA file path.
        line_width: Maximum sequence characters per line. Non-positive values are
            treated as 80.

    Returns:
        None.
    """
    path = Path(output_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="\n") as f:
        if not probes:
            return
        width = line_width if line_width and line_width > 0 else 80
        for p in probes:
            header = (
                f">{p.probe_id} source_ref={p.source_ref} "
                f"position={p.position} strand={p.strand}"
            )
            f.write(header + "\n")
            seq = p.seq
            for i in range(0, len(seq), width):
                f.write(seq[i : i + width] + "\n")


def export_to_csv(
    probes: List[Probe],
    output_path: str,
    include_coverage: bool = False,
    coverages: Optional[List[ProbeCoverage]] = None,
) -> None:
    """Export probes to a CSV file.

    Args:
        probes: Probes to export.
        output_path: Destination CSV file path.
        include_coverage: Whether to append coverage columns.
        coverages: Coverage results aligned with ``probes`` when
            ``include_coverage`` is True.

    Returns:
        None.

    Raises:
        ValueError: If ``include_coverage`` is True and ``coverages`` is missing
            or has a different length than ``probes``.
    """
    if include_coverage:
        if coverages is None or len(probes) != len(coverages):
            raise ValueError(
                "include_coverage=True requires coverages with same length as probes"
            )

    path = Path(output_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    base_cols = [
        "probe_id",
        "seq",
        "k",
        "source_ref",
        "position",
        "strand",
        "gc_content",
        "melting_temp",
    ]
    cov_cols = ["ref_id", "hit_count", "unique", "coverage_span"]
    columns = base_cols + cov_cols if include_coverage else base_cols

    with path.open("w", encoding="utf-8", newline="") as f:
        if not probes:
            return
        writer = csv.writer(f)
        writer.writerow(columns)
        for i, p in enumerate(probes):
            row = [
                p.probe_id,
                p.seq,
                p.k,
                p.source_ref,
                p.position,
                p.strand,
                p.gc_content,
                p.melting_temp,
            ]
            if include_coverage and coverages is not None:
                c = coverages[i]
                row.extend([c.ref_id, c.hit_count, c.unique, c.coverage_span])
            writer.writerow(row)


def export_to_bed(
    probes: List[Probe],
    output_path: str,
) -> None:
    """Export probes to a BED6 file.

    Args:
        probes: Probes to export.
        output_path: Destination BED file path.

    Returns:
        None.
    """
    path = Path(output_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="\n") as f:
        if not probes:
            return
        for p in probes:
            chrom = p.source_ref
            start = p.position
            end = p.position + p.k
            name = p.probe_id
            score = 0
            strand = p.strand
            f.write(f"{chrom}\t{start}\t{end}\t{name}\t{score}\t{strand}\n")


def export_probes(
    probes: List[Probe],
    output_dir: str,
    formats: Optional[List[str]] = None,
    coverages: Optional[List[ProbeCoverage]] = None,
) -> Dict[str, str]:
    """Export probes to one or more file formats.

    Args:
        probes: Probes to export.
        output_dir: Directory where output files are written.
        formats: Subset of ``["fasta", "csv", "bed"]`` to export. If None, all
            supported formats are exported.
        coverages: Optional coverage results used to enrich CSV output.

    Returns:
        A mapping from format name to output file path.
    """
    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    fmts = formats if formats is not None else ["fasta", "csv", "bed"]
    result: Dict[str, str] = {}
    for fmt in fmts:
        if fmt == "fasta":
            p = str(out_dir / "probes.fasta")
            export_to_fasta(probes, p)
            result["fasta"] = p
        elif fmt == "csv":
            p = str(out_dir / "probes.csv")
            include_cov = coverages is not None
            export_to_csv(probes, p, include_coverage=include_cov, coverages=coverages)
            result["csv"] = p
        elif fmt == "bed":
            p = str(out_dir / "probes.bed")
            export_to_bed(probes, p)
            result["bed"] = p
    return result
