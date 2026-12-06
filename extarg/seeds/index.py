"""Minimizer-based seed index construction and seed matching."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, Iterable, Iterator, List, Optional, Tuple

from extarg.common.fastx import FastxRecord
from extarg.common.kmer import KmerCode, canonical_code, rolling_iter


@dataclass(frozen=True)
class SeedHit:
    """A seed hit between a query minimizer and an indexed reference minimizer.

    Attributes:
        ref_id: Reference sequence identifier.
        ref_offset: 0-based offset of the minimizer in the reference.
        query_offset: 0-based offset of the minimizer in the query.
        kmer_code: Canonical minimizer code.
    """

    ref_id: str
    ref_offset: int
    query_offset: int
    kmer_code: KmerCode


@dataclass
class MinimizerIndex:
    """Inverted minimizer index for reference sequences.

    Attributes:
        k: k-mer length.
        w: Minimizer window size.
        index: Mapping from minimizer code to reference postings.
        ref_lengths: Mapping from reference identifier to sequence length.
    """

    k: int
    w: int
    index: Dict[KmerCode, List[Tuple[str, int]]] = field(default_factory=dict)
    ref_lengths: Dict[str, int] = field(default_factory=dict)


def _valid_kmer_offsets(seq: str, k: int) -> List[int]:
    """Return start offsets of k-mer windows that contain only A/C/G/T bases.

    Args:
        seq: Input sequence.
        k: k-mer length.

    Returns:
        A list of valid 0-based k-mer start offsets in ascending order.
    """
    if k <= 0 or len(seq) < k:
        return []
    offsets: List[int] = []
    valid = 0
    for i, base in enumerate(seq):
        if base in "ACGT":
            valid += 1
        else:
            valid = 0
        if valid >= k:
            offsets.append(i - k + 1)
    return offsets


def extract_minimizers(
    seq: str,
    k: int,
    w: int,
) -> Iterator[Tuple[KmerCode, int]]:
    """Extract minimizers from a sequence.

    Args:
        seq: Input sequence.
        k: k-mer length.
        w: Number of consecutive k-mer positions per minimizer window.

    Returns:
        An iterator of ``(minimizer_code, offset)`` tuples. One minimizer is
        yielded per valid contiguous window, using the smallest canonical code
        and the first position of that code within the window. Windows spanning
        non-ACGT bases are skipped.
    """
    if k <= 0 or w <= 0:
        return
    seq = seq.upper()
    offsets = _valid_kmer_offsets(seq, k)
    if not offsets:
        return

    codes: Dict[int, KmerCode] = {
        off: canonical_code(code) for off, code in rolling_iter(seq, k, with_offset=True)
    }

    n = len(offsets)
    j = 0
    for i in range(n):
        start = offsets[i]
        end = start + w - 1
        if offsets[n - 1] < end:
            break
        while j < n and offsets[j] <= end:
            j += 1
        window_offsets = offsets[i:j]
        if len(window_offsets) != w or window_offsets[-1] - window_offsets[0] != w - 1:
            continue

        best_code: Optional[KmerCode] = None
        best_off: Optional[int] = None
        for off in window_offsets:
            code = codes[off]
            if best_code is None or code < best_code:
                best_code = code
                best_off = off
        if best_code is not None and best_off is not None:
            yield best_code, best_off


def build_minimizer_index(
    records: Iterable[FastxRecord],
    k: int = 21,
    w: int = 10,
) -> MinimizerIndex:
    """Build a minimizer index from reference records.

    Args:
        records: Iterable of reference FASTA/FASTQ records.
        k: k-mer length.
        w: Minimizer window size.

    Returns:
        A MinimizerIndex containing inverted postings and reference lengths.
    """
    idx: Dict[KmerCode, List[Tuple[str, int]]] = {}
    ref_lengths: Dict[str, int] = {}
    for record in records:
        ref_lengths[record.id] = len(record.seq)
        for code, offset in extract_minimizers(record.seq, k, w):
            idx.setdefault(code, []).append((record.id, offset))
    return MinimizerIndex(k=k, w=w, index=idx, ref_lengths=ref_lengths)


def query_seeds(
    index: MinimizerIndex,
    query_seq: str,
) -> Iterator[SeedHit]:
    """Query a sequence against a minimizer index.

    Args:
        index: Minimizer index to query.
        query_seq: Query sequence.

    Returns:
        An iterator of SeedHit objects for each matching indexed posting.
    """
    for code, q_off in extract_minimizers(query_seq, index.k, index.w):
        hits = index.index.get(code)
        if not hits:
            continue
        for ref_id, ref_off in hits:
            yield SeedHit(
                ref_id=ref_id,
                ref_offset=ref_off,
                query_offset=q_off,
                kmer_code=code,
            )


def count_seed_hits_by_ref(index: MinimizerIndex, query_seq: str) -> Dict[str, int]:
    """Count minimizer seed hits per reference without materializing SeedHit objects."""
    counts: Dict[str, int] = {}
    for code, _q_off in extract_minimizers(query_seq, index.k, index.w):
        hits = index.index.get(code)
        if not hits:
            continue
        for ref_id, _ref_off in hits:
            counts[ref_id] = counts.get(ref_id, 0) + 1
    return counts


def cluster_seed_hits(
    hits: Iterable[SeedHit],
    max_gap: int = 50,
) -> Dict[str, List[SeedHit]]:
    """Group seed hits by reference and cluster them by proximity.

    Args:
        hits: Seed hits to cluster.
        max_gap: Maximum allowed difference in reference offsets between adjacent
            hits within the same cluster.

    Returns:
        A mapping from reference identifier to clustered hits in reference offset
        order.
    """
    by_ref: Dict[str, List[SeedHit]] = {}
    for hit in hits:
        by_ref.setdefault(hit.ref_id, []).append(hit)

    result: Dict[str, List[SeedHit]] = {}
    for ref_id, ref_hits in by_ref.items():
        ref_hits.sort(key=lambda h: h.ref_offset)
        if not ref_hits:
            continue
        current: List[SeedHit] = [ref_hits[0]]
        for hit in ref_hits[1:]:
            if hit.ref_offset - current[-1].ref_offset <= max_gap:
                current.append(hit)
            else:
                result.setdefault(ref_id, []).extend(current)
                current = [hit]
        result.setdefault(ref_id, []).extend(current)
    return result
