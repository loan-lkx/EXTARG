"""Replicon abundance estimation from aligned read counts."""

from __future__ import annotations

import math
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Dict, List

from extarg.assemble.contigs import LocalContig
from extarg.common.fastx import ReadFiles
from extarg.common.sampling import SamplePlan


@dataclass
class RepliconAbundance:
    """Abundance estimate for a single replicon.

    Attributes:
        replicon_id: Replicon identifier.
        length: Replicon length in base pairs.
        read_count: Number of reads aligned to the replicon.
        rpkm: Reads per kilobase per million.
        relative_abundance: Relative read proportion in [0, 1].
    """

    replicon_id: str
    length: int
    read_count: int
    rpkm: float
    relative_abundance: float

    @property
    def is_detected(self) -> bool:
        """Return whether the replicon is detected.

        Returns:
            True if read_count is greater than 0.
        """
        return self.read_count > 0


def compute_rpkm(read_count: int, length: int, total_reads: int) -> float:
    """Compute RPKM for a replicon.

    Args:
        read_count: Number of reads aligned to the replicon.
        length: Replicon length in base pairs.
        total_reads: Total number of reads in the sample.

    Returns:
        RPKM value, or 0.0 if length or total_reads is 0.
    """
    if length == 0 or total_reads == 0:
        return 0.0
    return (read_count * 1e9) / (length * total_reads)


def compute_relative_abundance(
    abundances: List[RepliconAbundance],
) -> List[RepliconAbundance]:
    """Compute and fill relative abundance for a list of replicons.

    Args:
        abundances: Replicon abundance records.

    Returns:
        A new list of RepliconAbundance objects with relative_abundance filled.
        Original objects are not modified.
    """
    total = sum(a.read_count for a in abundances)
    if total == 0:
        return [replace(a, relative_abundance=0.0) for a in abundances]
    return [replace(a, relative_abundance=a.read_count / total) for a in abundances]


def estimate_abundance(
    contigs: List[LocalContig],
    read_counts: Dict[str, int],
    total_reads: int,
) -> List[RepliconAbundance]:
    """Estimate abundance for a set of contigs.

    Args:
        contigs: Local contigs representing replicon regions.
        read_counts: Mapping from contig identifier to aligned read count.
        total_reads: Total number of reads in the sample.

    Returns:
        A list of RepliconAbundance objects sorted by replicon_id.
    """
    abundances: List[RepliconAbundance] = []
    for contig in contigs:
        count = read_counts.get(contig.contig_id, 0)
        length = len(contig.seq)
        rpkm = compute_rpkm(count, length, total_reads)
        abundances.append(
            RepliconAbundance(
                replicon_id=contig.contig_id,
                length=length,
                read_count=count,
                rpkm=rpkm,
                relative_abundance=0.0,
            )
        )
    abundances = compute_relative_abundance(abundances)
    abundances.sort(key=lambda a: a.replicon_id)
    return abundances


# Legacy stubs retained for compatibility with existing modules.


@dataclass(frozen=True)
class RepliconDepth:
    """Legacy replicon depth and effective length."""

    accession: str
    depth: float | None
    unique_bases: int


def estimate_replicon_depths(
    ref_fasta: Path,
    reads: ReadFiles,
    k: int,
    plan: SamplePlan,
) -> Dict[str, RepliconDepth]:
    """Estimate sample depths for replicons in a reference library.

    Args:
        ref_fasta: Path to reference FASTA.
        reads: Input read files.
        k: k-mer size.
        plan: Sampling plan.

    Returns:
        A mapping from accession to RepliconDepth.

    Raises:
        NotImplementedError: This stub is not implemented yet.
    """
    raise NotImplementedError("estimate_replicon_depths 将在 P0 阶段实现")


def attenuate_low_depth(depth: float | None, variance_floor: float) -> float | None:
    """Attenuate low-depth estimates.

    Args:
        depth: Estimated depth.
        variance_floor: Variance floor for attenuation.

    Returns:
        Attenuated depth value.

    Raises:
        NotImplementedError: This stub is not implemented yet.
    """
    raise NotImplementedError("attenuate_low_depth 将在 P1 阶段实现")
