"""EXTARG 自有结果数据结构与 JSON 序列化。"""

from __future__ import annotations

import json
from collections.abc import Mapping, Sequence
from dataclasses import asdict, dataclass, is_dataclass
from enum import Enum
from pathlib import Path
from typing import Any


@dataclass(frozen=True)
class FeatureRecord:
    """特征 JSON 记录。"""

    sample: str
    contig_id: str
    feature_name: str
    feature_value: float


@dataclass(frozen=True)
class ScoreRecord:
    """归属分数 JSON 记录。"""

    sample: str
    contig_id: str
    gene_family: str
    species: str
    replicon: str
    mobility_class: str
    raw_score: float


@dataclass(frozen=True)
class ConfidenceRecord:
    """置信 JSON 记录。"""

    sample: str
    contig_id: str
    grade: str
    value: float
    basis: str


@dataclass(frozen=True)
class EvidenceRecord:
    """证据明细 JSON 记录。"""

    sample: str
    contig_id: str
    evidence_kind: str
    detail: str


@dataclass(frozen=True)
class LocusReportRecord:
    """单条 locus 的报告展示记录。"""

    locus_id: str
    contig_id: str
    judgment_result: str
    confidence: float
    key_evidence: str


def _jsonable(value: Any) -> Any:
    """把数据类、枚举与路径递归转为可 JSON 序列化对象。"""
    if value is None or isinstance(value, (str, int, float, bool)):
        return value
    if isinstance(value, Enum):
        return value.value
    if isinstance(value, Path):
        return str(value)
    if is_dataclass(value) and not isinstance(value, type):
        return _jsonable(asdict(value))
    if isinstance(value, Mapping):
        return {str(key): _jsonable(item) for key, item in value.items()}
    if isinstance(value, (set, frozenset)):
        return sorted((_jsonable(item) for item in value), key=str)
    if isinstance(value, Sequence) and not isinstance(value, (str, bytes)):
        return [_jsonable(item) for item in value]
    return str(value)


def to_json(record: Any) -> str:
    """把报告记录序列化为 EXTARG 自有字段的 JSON 字符串。"""
    return json.dumps(_jsonable(record), ensure_ascii=False, indent=2)


__all__ = [
    "FeatureRecord",
    "ScoreRecord",
    "ConfidenceRecord",
    "EvidenceRecord",
    "LocusReportRecord",
    "to_json",
]
