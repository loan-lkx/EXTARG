"""追加式状态日志的写入与断点查询测试。"""

from __future__ import annotations

from pathlib import Path

from extarg.common import journal


def test_start_complete_marks_step_done(tmp_path: Path) -> None:
    """开始不算完成，完成后才可被 is_step_done 查到。"""
    log_path = str(tmp_path / "run.log")
    journal.log_start(log_path, "mine", "开始招募")
    assert not journal.is_step_done(log_path, "mine")

    journal.log_complete(log_path, "mine", "招募完成")
    assert journal.is_step_done(log_path, "mine")
    assert not journal.is_step_done(log_path, "score")

    lines = (tmp_path / "run.log").read_text(encoding="utf-8").splitlines()
    assert len(lines) == 2
    assert lines[0].split("\t")[2] == "started"
    assert lines[1].split("\t")[2] == "completed"


def test_fail_does_not_mark_step_done(tmp_path: Path) -> None:
    """失败记录不使步骤被判定为已完成。"""
    log_path = str(tmp_path / "run.log")
    journal.log_start(log_path, "search")
    journal.log_fail(log_path, "search", "blastn 未找到")
    assert not journal.is_step_done(log_path, "search")

    journal.log_complete(log_path, "search")
    assert journal.is_step_done(log_path, "search")


def test_later_failure_revokes_done_status(tmp_path: Path) -> None:
    """完成后又失败的步骤应被视为未完成。"""
    log_path = str(tmp_path / "run.log")
    journal.log_complete(log_path, "mine")
    assert journal.is_step_done(log_path, "mine")

    journal.log_fail(log_path, "mine", "重跑失败")
    assert not journal.is_step_done(log_path, "mine")


def test_append_preserves_records_and_escapes_detail(tmp_path: Path) -> None:
    """重复写入只追加不覆盖，detail 中的制表符与换行被转义为单行。"""
    log_path = str(tmp_path / "run.log")
    journal.log_start(log_path, "score", "首行\t次行\n第三行\\结尾")
    journal.log_complete(log_path, "score")

    lines = (tmp_path / "run.log").read_text(encoding="utf-8").splitlines()
    assert len(lines) == 2
    assert "\\t" in lines[0] and "\\n" in lines[0] and "\\\\" in lines[0]
    assert journal.is_step_done(log_path, "score")
