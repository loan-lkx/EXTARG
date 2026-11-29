"""Probe core types and candidate probe extraction."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

from extarg.common.fastx import FastxRecord, ReadFiles, read_fastx
from extarg.common.kmer import canonical as canonical_kmer
from extarg.common.sampling import SamplePlan
from extarg.seeds.panel import SeedEntry

_VALID_BASES = frozenset("ACGT")
_COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A"}


@dataclass(frozen=True)
class Probe:
    """A candidate probe extracted from a reference sequence.

    Attributes:
        seq: Probe sequence in 5'->3' orientation.
        k: Probe length in bases.
        source_ref: Identifier of the source reference sequence.
        position: 0-based start position on the original reference.
        strand: Strand of the original window ("+" or "-").
    """

    seq: str
    k: int
    source_ref: str
    position: int
    strand: str

    @property
    def probe_id(self) -> str:
        """Return a unique probe identifier.

        Returns:
            Identifier in the form ``{source_ref}:{position}:{strand}``.
        """
        return f"{self.source_ref}:{self.position}:{self.strand}"

    @property
    def gc_content(self) -> float:
        """Return GC content ratio of the probe sequence.

        Returns:
            GC fraction in the range [0.0, 1.0].
        """
        if not self.seq:
            return 0.0
        gc = sum(1 for b in self.seq if b in "GC")
        return gc / len(self.seq)

    @property
    def melting_temp(self) -> float:
        """Estimate melting temperature using the Wallace rule.

        Returns:
            Estimated melting temperature as ``2*(A+T) + 4*(G+C)``.
        """
        a_t = sum(1 for b in self.seq if b in "AT")
        g_c = sum(1 for b in self.seq if b in "GC")
        return float(2 * a_t + 4 * g_c)


def _reverse_complement(seq: str) -> str:
    """Return the reverse complement of a DNA sequence.

    Args:
        seq: Input DNA sequence containing A/C/G/T characters.

    Returns:
        Reverse-complemented sequence.
    """
    return "".join(_COMPLEMENT[b] for b in reversed(seq))


def extract_probes(
    sequence: str,
    ref_id: str,
    k: int = 31,
    step: int = 1,
    canonical: bool = True,
) -> List[Probe]:
    """Extract candidate probes from a reference sequence using a sliding window.

    Args:
        sequence: Reference sequence string.
        ref_id: Identifier of the reference sequence.
        k: Probe length.
        step: Sliding window step size.
        canonical: If True, store the lexicographically smaller sequence between
            the window and its reverse complement while keeping the original
            window strand and position.

    Returns:
        A list of extracted Probe objects. Windows containing non-ACGT bases are
        skipped. Returns an empty list when the sequence is shorter than ``k`` or
        parameters are invalid.
    """
    seq = sequence.upper()
    if k <= 0 or step <= 0 or len(seq) < k:
        return []

    probes: List[Probe] = []
    limit = len(seq) - k + 1
    for pos in range(0, limit, step):
        window = seq[pos : pos + k]
        if any(b not in _VALID_BASES for b in window):
            continue
        if canonical:
            out_seq = canonical_kmer(window)
        else:
            out_seq = window
        probes.append(
            Probe(seq=out_seq, k=k, source_ref=ref_id, position=pos, strand="+")
        )
    return probes


def extract_probes_from_fasta(
    fasta_path: str,
    k: int = 31,
    step: int = 1,
    canonical: bool = True,
    max_probes_per_ref: Optional[int] = None,
) -> List[Probe]:
    """Extract candidate probes from all records in a FASTA file.

    Args:
        fasta_path: Path to the input FASTA file.
        k: Probe length.
        step: Sliding window step size.
        canonical: Whether to canonicalize probe sequences.
        max_probes_per_ref: Maximum number of probes to keep per reference record.
            If None, no per-reference limit is applied.

    Returns:
        A flat list of Probe objects extracted from the FASTA records.
    """
    all_probes: List[Probe] = []
    for record in read_fastx(fasta_path, min_len=1, max_n_ratio=1.0, trim_q=0):
        probes = extract_probes(record.seq, record.id, k=k, step=step, canonical=canonical)
        if max_probes_per_ref is not None:
            probes = probes[:max_probes_per_ref]
        all_probes.extend(probes)
    return all_probes


# Legacy stubs retained for compatibility with existing seed modules.


@dataclass(frozen=True)
class ProbeDepth:
    """Estimated long k-mer probe depth and routing decision for a seed.

    Attributes:
        seed_id: Seed identifier.
        long_k_depth: Estimated long k-mer depth.
        routing: Routing label.
    """

    seed_id: str
    long_k_depth: float
    routing: str


def estimate_seed_depths(
    panel: List[SeedEntry],
    reads: ReadFiles,
    k_values: Tuple[int, ...],
    plan: SamplePlan,
    threads: int,
) -> List[ProbeDepth]:
    """Estimate long k-mer probe depths for each seed.

    Args:
        panel: Seed panel entries.
        reads: Input read files.
        k_values: k-mer sizes to evaluate.
        plan: Sampling plan.
        threads: Number of worker threads.

    Returns:
        A list of ProbeDepth results.

    Raises:
        NotImplementedError: This stub is not implemented yet.
    """
    raise NotImplementedError("estimate_seed_depths 将在 P0 阶段实现")


def route_seeds(
    depths: List[ProbeDepth], min_support: int
) -> Dict[str, List[str]]:
    """Assign seeds to recruitment routes by depth.

    Args:
        depths: Probe depth results.
        min_support: Minimum support threshold.

    Returns:
        A mapping from route name to seed identifiers.

    Raises:
        NotImplementedError: This stub is not implemented yet.
    """
    raise NotImplementedError("route_seeds 将在 P0 阶段实现")


def write_probe_table(path: Path, depths: List[ProbeDepth]) -> None:
    """Write a probe detail table.

    Args:
        path: Output file path.
        depths: Probe depth results.

    Returns:
        None.

    Raises:
        NotImplementedError: This stub is not implemented yet.
    """
    raise NotImplementedError("write_probe_table 将在 P0 阶段实现")
