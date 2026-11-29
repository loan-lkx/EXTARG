"""End-to-end probe construction workflow."""

from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, List, Optional

from extarg.common.fastx import read_fastx
from extarg.seeds.coverage import batch_evaluate_coverage, filter_by_coverage
from extarg.seeds.export import export_probes
from extarg.seeds.filter import apply_filters
from extarg.seeds.index import build_minimizer_index
from extarg.seeds.probe import extract_probes_from_fasta


def build_probes_from_fasta(
    fasta_path: str,
    k: int = 31,
    m: int = 15,
    w: int = 10,
    max_probes_per_ref: Optional[int] = None,
    max_homopolymer: int = 6,
    min_gc: float = 0.3,
    max_gc: float = 0.7,
    require_unique: bool = True,
    max_hits: int = 1,
    output_dir: Optional[str] = None,
    export_formats: Optional[List[str]] = None,
) -> Dict[str, Any]:
    """Build and optionally export probes from a FASTA file.

    Args:
        fasta_path: Path to the input FASTA file.
        k: Probe and minimizer k-mer length.
        m: Reserved minimizer-size parameter. It is intentionally not enabled in
            this round because ``build_minimizer_index`` currently accepts only
            ``k`` and ``w``; enabling it would change index semantics without a
            corresponding index implementation.

        w: Minimizer window size.
        max_probes_per_ref: Maximum probes to extract per reference before
            filtering. If None, no per-reference limit is applied.
        max_homopolymer: Maximum allowed homopolymer run length.
        min_gc: Minimum allowed GC content.
        max_gc: Maximum allowed GC content.
        require_unique: Whether to keep only uniquely covered probes.
        max_hits: Reserved parameter passed to coverage evaluation.
        output_dir: Optional output directory for exported files.
        export_formats: Optional subset of export formats.

    Returns:
        A dictionary with keys ``probes``, ``coverages``, ``index``, and
        ``exported_files``.
    """
    records = list(read_fastx(fasta_path, min_len=1, max_n_ratio=1.0, trim_q=0))

    index = build_minimizer_index(records, k=k, w=w)

    probes = extract_probes_from_fasta(
        fasta_path, k=k, step=1, canonical=True, max_probes_per_ref=max_probes_per_ref
    )

    probes = apply_filters(
        probes,
        max_homopolymer=max_homopolymer,
        min_gc=min_gc,
        max_gc=max_gc,
        remove_self_complementary=True,
        max_self_match=4,
    )

    coverages = batch_evaluate_coverage(probes, index, max_hits=max_hits)
    kept_probes = filter_by_coverage(coverages, require_unique=require_unique)
    kept_set = set(id(p) for p in kept_probes)
    kept_coverages = [c for c in coverages if id(c.probe) in kept_set]

    exported_files = None
    if output_dir is not None:
        exported_files = export_probes(
            kept_probes, output_dir, formats=export_formats, coverages=kept_coverages
        )

    return {
        "probes": kept_probes,
        "coverages": kept_coverages,
        "index": index,
        "exported_files": exported_files,
    }


def build_and_export(
    fasta_path: str,
    output_dir: str,
    k: int = 31,
    formats: Optional[List[str]] = None,
    **kwargs: Any,
) -> Dict[str, str]:
    """Build probes and export them to a directory.

    Args:
        fasta_path: Path to the input FASTA file.
        output_dir: Directory where output files are written.
        k: Probe and minimizer k-mer length.
        formats: Optional subset of export formats.
        **kwargs: Additional keyword arguments forwarded to
            ``build_probes_from_fasta``.

    Returns:
        A mapping from format name to output file path.
    """
    result = build_probes_from_fasta(
        fasta_path, k=k, output_dir=output_dir, export_formats=formats, **kwargs
    )
    exported = result.get("exported_files")
    return exported if exported is not None else {}
