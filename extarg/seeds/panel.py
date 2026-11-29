"""ARG 种子面板的数据容器与加载函数骨架。"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class SeedEntry:
    """一条 ARG 种子；source 标注区分环境来源与其他来源。"""

    family: str
    allele: str
    accession: str
    source: str


def load_seed_panel(path: Path) -> list[SeedEntry]:
    """解析 FASTA 头部为种子条目；骨架阶段不实现。"""
    raise NotImplementedError("load_seed_panel 将在 P0 阶段实现")


def subset_by_source(entries: list[SeedEntry], sources: frozenset[str]) -> list[SeedEntry]:
    """按来源标签筛选种子；骨架阶段不实现。"""
    raise NotImplementedError("subset_by_source 将在 P0 阶段实现")


def deduplicate_panel(entries: list[SeedEntry]) -> list[SeedEntry]:
    """按家族与等位去重；骨架阶段不实现。"""
    raise NotImplementedError("deduplicate_panel 将在 P0 阶段实现")
