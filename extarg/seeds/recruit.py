"""分层种子招募结果的数据容器与函数骨架。"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from extarg.common.fastx import ReadFiles, SequenceRecord
from extarg.seeds.probe import ProbeDepth
from extarg.seeds.readchannel import ReadChannelResult


@dataclass(frozen=True)
class RecruitmentBundle:
    """招募产物：送检序列与每条种子的支持读段数。"""

    queries: list[SequenceRecord]
    support: dict[str, int]


def merge_recruitment(
    probes: list[ProbeDepth], channel_hits: list[ReadChannelResult]
) -> dict[str, set[str]]:
    """合并长探针与短 k-mer 两路命中；骨架阶段不实现。"""
    raise NotImplementedError("merge_recruitment 将在 P0 阶段实现")


def extend_with_mates(
    hits: dict[str, set[str]], reads: ReadFiles
) -> dict[str, set[str]]:
    """利用双端配对补充侧翼读段；骨架阶段不实现。"""
    raise NotImplementedError("extend_with_mates 将在 P0 阶段实现")


def build_queries(hits: dict[str, set[str]], reads: ReadFiles) -> RecruitmentBundle:
    """由招募读段构造送检序列；骨架阶段不实现。"""
    raise NotImplementedError("build_queries 将在 P0 阶段实现")


def write_recruitment(path: Path, bundle: RecruitmentBundle) -> None:
    """输出招募明细表；骨架阶段不实现。"""
    raise NotImplementedError("write_recruitment 将在 P0 阶段实现")
