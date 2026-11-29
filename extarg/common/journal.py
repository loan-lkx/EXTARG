"""追加式 TSV 状态日志，供流程编排判断是否可断点续跑。

每行四列：timestamp<TAB>step<TAB>status<TAB>detail。
status 取值为 started / completed / failed；timestamp 默认使用 UTC 的 ISO 8601 格式。

确定性模式：当环境变量 EXTARG_DETERMINISTIC 取值为 "1" 时，所有写入的时间戳
固定为 "2024-01-01T00:00:00Z"，使 journal.tsv 可逐字节复现，用于可复现测试；
未设置该变量时使用真实 UTC 时间戳。判断发生在每次写入时，因此可在进程运行中切换。

写入采用追加模式并只调用一次 write，依赖文件追加的原子性避免记录互相覆盖；
进程内另用线程锁串行化写入。**本模块不支持多进程并发写入**，多进程场景需由
上层改为集中写入或使用文件锁。detail 中的反斜杠、制表符与换行会被转义，
因此一行记录始终只占一行 TSV。
"""

from __future__ import annotations

import os
from datetime import datetime, timezone
from pathlib import Path
from threading import Lock

STARTED = "started"
COMPLETED = "completed"
FAILED = "failed"

_DETERMINISTIC_TIMESTAMP = "2024-01-01T00:00:00Z"
_WRITE_LOCK = Lock()

_ESCAPES = {"\\": "\\", "t": "\t", "r": "\r", "n": "\n"}


def _encode_field(text: str) -> str:
    """转义单个字段中的反斜杠、制表符与换行。"""
    return (
        text.replace("\\", "\\\\")
        .replace("\t", "\\t")
        .replace("\r", "\\r")
        .replace("\n", "\\n")
    )


def _decode_field(text: str) -> str:
    """还原 _encode_field 转义过的字段。"""
    chars: list[str] = []
    index = 0
    while index < len(text):
        if text[index] == "\\" and index + 1 < len(text):
            following = text[index + 1]
            if following in _ESCAPES:
                chars.append(_ESCAPES[following])
                index += 2
                continue
        chars.append(text[index])
        index += 1
    return "".join(chars)


def _current_timestamp() -> str:
    """按确定性模式开关返回固定时间戳或真实 UTC 时间戳。"""
    if os.environ.get("EXTARG_DETERMINISTIC") == "1":
        return _DETERMINISTIC_TIMESTAMP
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _append_row(log_path: str, step: str, status: str, detail: str) -> None:
    """追加一行状态记录；父目录不存在时创建。"""
    path = Path(log_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    row = "\t".join(
        (_current_timestamp(), _encode_field(step), status, _encode_field(detail))
    )
    with _WRITE_LOCK:
        with path.open("a", encoding="utf-8", newline="") as handle:
            handle.write(row + "\n")


def log_start(log_path: str, step: str, detail: str = "") -> None:
    """记录某步骤开始执行。"""
    _append_row(log_path, step, STARTED, detail)


def log_complete(log_path: str, step: str, detail: str = "") -> None:
    """记录某步骤成功完成。"""
    _append_row(log_path, step, COMPLETED, detail)


def log_fail(log_path: str, step: str, detail: str = "") -> None:
    """记录某步骤失败，使该步骤在查询时不再被视为已完成。"""
    _append_row(log_path, step, FAILED, detail)


def is_step_done(log_path: str, step: str) -> bool:
    """仅当该步骤最后一条记录的 status 为 completed 时返回 True。"""
    return last_status(log_path, step) == COMPLETED


def last_status(log_path: str, step: str) -> str | None:
    """返回某步骤最后一条记录的状态；无记录时返回 None。"""
    return read_last_statuses(log_path).get(step)


def read_last_statuses(log_path: str) -> dict[str, str]:
    """读取每个步骤最后一条状态，返回 step -> status 映射。"""
    path = Path(log_path)
    statuses: dict[str, str] = {}
    if not path.is_file():
        return statuses
    with path.open("r", encoding="utf-8", newline="") as handle:
        for line in handle:
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 4:
                continue
            if fields[2] not in (STARTED, COMPLETED, FAILED):
                continue
            statuses[_decode_field(fields[1])] = fields[2]
    return statuses
