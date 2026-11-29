"""Candidate probe filtering utilities."""

from __future__ import annotations

from typing import Dict, List, Set, Tuple

from extarg.seeds.probe import Probe

_COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A"}


def _reverse_complement(seq: str) -> str:
    """Return the reverse complement of a DNA sequence.

    Args:
        seq: Input DNA sequence.

    Returns:
        Reverse-complemented sequence.
    """
    return "".join(_COMPLEMENT.get(b, b) for b in reversed(seq))


def _longest_homopolymer(seq: str) -> int:
    """Return the length of the longest homopolymer run in a sequence.

    Args:
        seq: Input sequence.

    Returns:
        Length of the longest contiguous run of identical bases.
    """
    if not seq:
        return 0
    best = 1
    cur = 1
    for i in range(1, len(seq)):
        if seq[i] == seq[i - 1]:
            cur += 1
            if cur > best:
                best = cur
        else:
            cur = 1
    return best


def _longest_contiguous_match(a: str, b: str) -> int:
    """Return the length of the longest contiguous exact match between strings.

    Args:
        a: First sequence.
        b: Second sequence.

    Returns:
        Length of the longest contiguous matching substring.
    """
    if not a or not b:
        return 0
    m = len(b)
    prev = [0] * (m + 1)
    best = 0
    for i in range(1, len(a) + 1):
        curr = [0] * (m + 1)
        ai = a[i - 1]
        prev_row = prev
        for j in range(1, m + 1):
            if ai == b[j - 1]:
                val = prev_row[j - 1] + 1
                curr[j] = val
                if val > best:
                    best = val
        prev = curr
    return best


def filter_low_complexity(
    probes: List[Probe],
    max_homopolymer: int = 6,
    min_gc: float = 0.3,
    max_gc: float = 0.7,
) -> List[Probe]:
    """Filter probes by homopolymer length and GC content.

    Args:
        probes: Candidate probes to filter.
        max_homopolymer: Maximum allowed homopolymer run length.
        min_gc: Minimum allowed GC content (inclusive).
        max_gc: Maximum allowed GC content (inclusive).

    Returns:
        Probes that pass low-complexity and GC constraints.
    """
    res: List[Probe] = []
    for p in probes:
        if _longest_homopolymer(p.seq) > max_homopolymer:
            continue
        gc = p.gc_content
        if gc < min_gc or gc > max_gc:
            continue
        res.append(p)
    return res


def filter_redundant(probes: List[Probe]) -> List[Probe]:
    """Remove probes with duplicate sequences, keeping the first occurrence.

    Args:
        probes: Candidate probes to filter.

    Returns:
        Probes with unique sequences in original order.
    """
    seen: Set[str] = set()
    res: List[Probe] = []
    for p in probes:
        if p.seq in seen:
            continue
        seen.add(p.seq)
        res.append(p)
    return res


def filter_self_complementary(
    probes: List[Probe],
    max_self_match: int = 4,
) -> List[Probe]:
    """Filter probes with long contiguous self-complementary matches.

    Args:
        probes: Candidate probes to filter.
        max_self_match: Maximum allowed contiguous match length between a probe
            and its reverse complement.

    Returns:
        Probes whose self-complementary match length does not exceed
        ``max_self_match``.
    """
    res: List[Probe] = []
    for p in probes:
        rc = _reverse_complement(p.seq)
        if _longest_contiguous_match(p.seq, rc) > max_self_match:
            continue
        res.append(p)
    return res


def deduplicate_probes(probes: List[Probe]) -> List[Probe]:
    """Remove duplicate probes by sequence, source reference, and position.

    Args:
        probes: Candidate probes to deduplicate.

    Returns:
        Probes with unique ``(seq, source_ref, position)`` keys in original order.
    """
    seen: Set[Tuple[str, str, int]] = set()
    res: List[Probe] = []
    for p in probes:
        key = (p.seq, p.source_ref, p.position)
        if key in seen:
            continue
        seen.add(key)
        res.append(p)
    return res


def apply_filters(
    probes: List[Probe],
    max_homopolymer: int = 6,
    min_gc: float = 0.3,
    max_gc: float = 0.7,
    remove_self_complementary: bool = True,
    max_self_match: int = 4,
) -> List[Probe]:
    """Apply the probe filtering pipeline.

    Args:
        probes: Candidate probes to filter.
        max_homopolymer: Maximum allowed homopolymer run length.
        min_gc: Minimum allowed GC content (inclusive).
        max_gc: Maximum allowed GC content (inclusive).
        remove_self_complementary: Whether to apply self-complementarity filtering.
        max_self_match: Maximum allowed contiguous self-complementary match length.

    Returns:
        Filtered probes in stable order.
    """
    probes = deduplicate_probes(probes)
    probes = filter_low_complexity(
        probes, max_homopolymer=max_homopolymer, min_gc=min_gc, max_gc=max_gc
    )
    probes = filter_redundant(probes)
    if remove_self_complementary:
        probes = filter_self_complementary(probes, max_self_match=max_self_match)
    return probes
