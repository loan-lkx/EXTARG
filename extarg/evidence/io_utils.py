"""evidence 模块共用的 TSV 序列化工具。"""

from __future__ import annotations

import csv
import json
from collections.abc import Iterable, Iterator, Sequence
from enum import Enum
from pathlib import Path
from typing import Any, Callable

MISSING = "."


class EvidenceIOError(ValueError):
    """证据文件读写格式错误。"""


def _escape_text(value: str) -> str:
    """转义字面点号与反斜杠，避免与空值标记混淆。"""
    escaped = value.replace("\\", "\\\\")
    return "\\." if escaped == MISSING else escaped


def _unescape_text(value: str) -> str:
    """还原被转义的字面点号与反斜杠。"""
    if value == "\\.":
        return MISSING
    result: list[str] = []
    index = 0
    while index < len(value):
        if value[index] == "\\" and index + 1 < len(value):
            result.append(value[index + 1])
            index += 2
            continue
        result.append(value[index])
        index += 1
    return "".join(result)


def encode_scalar(value: Any) -> str:
    """把数据类字段编码为 TSV 单元格。"""
    if value is None:
        return MISSING
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, Enum):
        return encode_scalar(value.value)
    if isinstance(value, float):
        return repr(value)
    if isinstance(value, int):
        return str(value)
    if isinstance(value, str):
        return _escape_text(value)
    if isinstance(value, (list, tuple, set, dict)):
        return encode_json(value)
    return _escape_text(str(value))


def encode_json(value: Any) -> str:
    """把嵌套画像编码为 JSON 单元格。"""
    return json.dumps(value, ensure_ascii=False, sort_keys=True, default=_json_default)


def _json_default(value: Any) -> Any:
    """JSON 编码时处理枚举与集合。"""
    if isinstance(value, Enum):
        return value.value
    if isinstance(value, (set, tuple)):
        return list(value)
    raise TypeError(f"无法序列化类型：{type(value).__name__}")


def decode_json(text: str, field: str) -> Any:
    """从 JSON 单元格还原嵌套画像；空值标记返回 None。"""
    if text in (MISSING, "\\."):
        return None
    try:
        return json.loads(text)
    except (TypeError, ValueError) as exc:
        raise EvidenceIOError(f"字段 {field} 的 JSON 解析失败：{exc}") from exc


def parse_str(text: str, field: str) -> str:
    """解析必填字符串字段。"""
    if text == MISSING:
        raise EvidenceIOError(f"字段 {field} 不能为空")
    return _unescape_text(text)


def parse_optional_str(text: str, field: str) -> str | None:
    """解析可空字符串字段。"""
    if text == MISSING:
        return None
    return _unescape_text(text)


def parse_int(text: str, field: str) -> int:
    """解析必填整数字段。"""
    if text == MISSING:
        raise EvidenceIOError(f"字段 {field} 不能为空")
    try:
        return int(text)
    except ValueError as exc:
        raise EvidenceIOError(f"字段 {field} 的整数解析失败：{text!r}") from exc


def parse_float(text: str, field: str) -> float:
    """解析必填浮点字段，并拒绝 nan/inf。"""
    if text == MISSING:
        raise EvidenceIOError(f"字段 {field} 不能为空")
    try:
        value = float(text)
    except ValueError as exc:
        raise EvidenceIOError(f"字段 {field} 的浮点数解析失败：{text!r}") from exc
    if value != value or value in (float("inf"), float("-inf")):
        raise EvidenceIOError(f"字段 {field} 的浮点数非法：{text!r}")
    return value


def parse_bool(text: str, field: str) -> bool:
    """解析布尔字段，接受 true/false/1/0。"""
    lowered = text.lower()
    if lowered in ("true", "1"):
        return True
    if lowered in ("false", "0"):
        return False
    raise EvidenceIOError(f"字段 {field} 的布尔值非法：{text!r}")


def parse_enum(text: str, field: str, enum_cls: type[Enum]) -> Enum:
    """按枚举 value 解析字段；未知值直接报错。"""
    value = parse_str(text, field)
    try:
        return enum_cls(value)
    except ValueError as exc:
        allowed = ", ".join(str(item.value) for item in enum_cls)
        raise EvidenceIOError(
            f"字段 {field} 的枚举值未知：{value!r}，可选：{allowed}"
        ) from exc


def write_records(
    path: str | Path,
    fields: Sequence[str],
    records: Iterable[dict[str, Any]],
) -> None:
    """写入表头与记录；父目录不存在时创建。"""
    destination = Path(path)
    destination.parent.mkdir(parents=True, exist_ok=True)
    with destination.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(fields)
        for record in records:
            writer.writerow(
                [encode_scalar(record.get(field)) for field in fields]
            )


def iter_records(path: str | Path, fields: Sequence[str]) -> Iterator[dict[str, str]]:
    """惰性逐行读取 TSV；文件不存在时返回空迭代，表头不匹配时报错。"""
    source = Path(path)
    if not source.is_file():
        return
    with source.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        try:
            header = next(reader)
        except StopIteration as exc:
            raise EvidenceIOError(f"TSV 缺少表头：{source}") from exc
        if tuple(header) != tuple(fields):
            raise EvidenceIOError(
                f"TSV 表头不匹配：{source}，期望 {list(fields)}，实际 {header}"
            )
        for line_number, row in enumerate(reader, start=2):
            if not row or all(not field.strip() for field in row):
                continue
            if len(row) != len(fields):
                raise EvidenceIOError(
                    f"TSV 第 {line_number} 行列数错误：期望 {len(fields)}，实际 {len(row)}"
                )
            yield dict(zip(fields, row))


def require_mapping(value: Any, field: str) -> dict[str, Any]:
    """校验 JSON 单元格解码后为对象。"""
    if not isinstance(value, dict):
        raise EvidenceIOError(f"字段 {field} 应为 JSON 对象")
    return value


def require_list(value: Any, field: str) -> list[Any]:
    """校验 JSON 单元格解码后为数组。"""
    if not isinstance(value, list):
        raise EvidenceIOError(f"字段 {field} 应为 JSON 数组")
    return value
