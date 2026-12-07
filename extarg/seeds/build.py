"""End-to-end probe construction workflow."""

from __future__ import annotations

from typing import Any, Dict, List, Optional

from extarg.common.fastx import read_fastx
from extarg.seeds.coverage import (
    batch_evaluate_coverage,
    filter_by_coverage,
    parallel_kept_coverages,
)
from extarg.seeds.export import export_probes
from extarg.seeds.filter import apply_filters
from extarg.seeds.index import build_minimizer_index
from extarg.seeds.probe import extract_probes, extract_probes_from_fasta

_EXTRACT_K = 31
_EXTRACT_LIMIT: Optional[int] = None


def _init_extract_worker(k: int, limit: Optional[int]) -> None:
    """向 fork 子进程注入只读抽取参数。"""
    global _EXTRACT_K, _EXTRACT_LIMIT
    _EXTRACT_K = int(k)
    _EXTRACT_LIMIT = limit


def _extract_record_chunk(chunk: List[tuple[str, str]]) -> List[Any]:
    """按原始顺序抽取一个记录分块的候选探针。"""
    probes: List[Any] = []
    for ref_id, seq in chunk:
        record_probes = extract_probes(seq, ref_id, k=_EXTRACT_K, step=1, canonical=True)
        if _EXTRACT_LIMIT is not None:
            record_probes = record_probes[:_EXTRACT_LIMIT]
        probes.extend(record_probes)
    return probes


def _extract_candidates(
    records: List[Any],
    k: int,
    max_probes_per_ref: Optional[int],
    workers: int,
) -> List[Any]:
    """从已读取的记录中抽取候选探针，可选按记录并行且保持顺序。"""
    if workers <= 1 or len(records) <= 1:
        probes: List[Any] = []
        for record in records:
            record_probes = extract_probes(
                record.seq, record.id, k=k, step=1, canonical=True
            )
            if max_probes_per_ref is not None:
                record_probes = record_probes[:max_probes_per_ref]
            probes.extend(record_probes)
        return probes

    from extarg.common.parallel import ordered_map

    chunk_size = max(1, (len(records) + workers * 4 - 1) // (workers * 4))
    chunks = [
        [(record.id, record.seq) for record in records[index : index + chunk_size]]
        for index in range(0, len(records), chunk_size)
    ]
    parts = ordered_map(
        _extract_record_chunk,
        chunks,
        workers,
        initializer=_init_extract_worker,
        initargs=(k, max_probes_per_ref),
    )
    return [probe for part in parts for probe in part]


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
    workers: int = 1,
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
        workers: Worker processes for extraction and coverage. Values above 1
            use fork on Linux and fall back to serial elsewhere.

    Returns:
        A dictionary with keys ``probes``, ``coverages``, ``index``, and
        ``exported_files``.
    """
    records = list(read_fastx(fasta_path, min_len=1, max_n_ratio=1.0, trim_q=0))
    workers = max(1, int(workers or 1))

    index = build_minimizer_index(records, k=k, w=w)

    if workers > 1 and len(records) > 1:
        probes = _extract_candidates(records, k, max_probes_per_ref, workers)
    else:
        probes = extract_probes_from_fasta(
            fasta_path,
            k=k,
            step=1,
            canonical=True,
            max_probes_per_ref=max_probes_per_ref,
        )

    probes = apply_filters(
        probes,
        max_homopolymer=max_homopolymer,
        min_gc=min_gc,
        max_gc=max_gc,
        remove_self_complementary=True,
        max_self_match=4,
        workers=workers,
    )

    if workers > 1:
        kept_probes, kept_coverages = parallel_kept_coverages(
            probes,
            index,
            workers,
            max_hits=max_hits,
            require_unique=require_unique,
        )
    else:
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
