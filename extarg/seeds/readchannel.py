"""短 k-mer 读段直检通道的数据容器与函数骨架。"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from extarg.common.fastx import ReadFiles
from extarg.common.sampling import SamplePlan
from extarg.seeds.panel import SeedEntry


@dataclass(frozen=True)
class ReadChannelResult:
    """短 k-mer 直检命中与显著性。"""

    seed_id: str
    supporting_pairs: int
    significance: float


def scan_short_kmers(
    panel: list[SeedEntry],
    reads: ReadFiles,
    k: int,
    plan: SamplePlan,
) -> list[ReadChannelResult]:
    """用短 k-mer 扫描读段，捕获远缘或带 indel 的种子；骨架阶段不实现。"""
    raise NotImplementedError("scan_short_kmers 将在 P0 阶段实现")


def control_false_positives(
    results: list[ReadChannelResult], cutoff: float
) -> list[ReadChannelResult]:
    """以统计门控压低短 k-mer 带来的假阳性；骨架阶段不实现。"""
    raise NotImplementedError("control_false_positives 将在 P0 阶段实现")


def write_channel_table(path: Path, results: list[ReadChannelResult]) -> None:
    """输出读段直检明细表；骨架阶段不实现。"""
    raise NotImplementedError("write_channel_table 将在 P0 阶段实现")
