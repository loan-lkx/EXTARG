"""pipeline 调度、幂等、断点续跑与状态查询测试。"""

from __future__ import annotations

from pathlib import Path

import pytest

from extarg import pipeline
from extarg.common import blast, journal


def _params(tmp_path: Path, **overrides: object) -> dict[str, object]:
    """构造带独立 journal 的调度参数。"""
    run_dir = tmp_path / "run"
    params: dict[str, object] = {
        "run_dir": run_dir,
        "journal": run_dir / "journal.tsv",
    }
    params.update(overrides)
    return params


def _journal_path(params: dict[str, object]) -> str:
    """返回参数中的 journal 路径字符串。"""
    return str(params["journal"])


def test_dispatch_step_routes_and_logs(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """分发应调用对应 handler 并记录完成。"""
    params = _params(tmp_path)
    calls: list[object] = []

    def handler(received: dict[str, object]) -> None:
        calls.append(received)

    monkeypatch.setitem(pipeline._STEP_HANDLERS, "probe", handler)
    assert pipeline.dispatch_step("probe", params) == "executed"
    assert calls == [params]
    assert journal.last_status(_journal_path(params), "probe") == journal.COMPLETED


def test_dispatch_skips_completed_but_reruns_failed(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """已完成步骤跳过、失败步骤重新执行。"""
    params = _params(tmp_path)
    calls: list[str] = []
    for step in pipeline.STEP_ORDER:
        monkeypatch.setitem(
            pipeline._STEP_HANDLERS, step, lambda received, name=step: calls.append(name)
        )

    journal.log_complete(_journal_path(params), "probe")
    journal.log_fail(_journal_path(params), "mine")

    assert pipeline.dispatch_step("probe", params) == "skipped"
    assert pipeline.dispatch_step("mine", params) == "executed"
    assert calls == ["mine"]


def test_dispatch_force_reruns_failed_step(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """显式 force 时允许重跑失败步骤。"""
    params = _params(tmp_path)
    calls: list[str] = []
    journal.log_fail(_journal_path(params), "probe")
    monkeypatch.setitem(
        pipeline._STEP_HANDLERS, "probe", lambda received: calls.append("probe")
    )

    assert pipeline.dispatch_step("probe", params, force=True) == "executed"
    assert calls == ["probe"]
    assert journal.last_status(_journal_path(params), "probe") == journal.COMPLETED


def test_dispatch_wraps_unexpected_error(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """未知异常应包装为可识别错误并写失败日志。"""
    params = _params(tmp_path)

    def handler(received: dict[str, object]) -> None:
        raise RuntimeError("boom")

    monkeypatch.setitem(pipeline._STEP_HANDLERS, "probe", handler)
    with pytest.raises(pipeline.PipelineStepError) as exc_info:
        pipeline.dispatch_step("probe", params)
    assert exc_info.value.step == "probe"
    assert journal.last_status(_journal_path(params), "probe") == journal.FAILED


def test_dispatch_unknown_step(tmp_path: Path) -> None:
    """未知步骤应直接抛出可识别异常。"""
    with pytest.raises(pipeline.PipelineStepError):
        pipeline.dispatch_step("unknown", _params(tmp_path))


def test_build_reference_db_is_idempotent(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """已存在有效库时跳过，force 时重新调用 makeblastdb。"""
    db_dir = tmp_path / "refdb"
    db_dir.mkdir()
    prefix = db_dir / "ref"
    Path(f"{prefix}.nin").write_text("index", encoding="utf-8")
    ref_fna = tmp_path / "ref.fasta"
    ref_fna.write_text(">r1\nACGT\n", encoding="utf-8")
    params = _params(tmp_path, db=db_dir, ref_fna=ref_fna, threads=2, force=False)

    called: list[dict[str, object]] = []

    def fake_makeblastdb(runner, fasta, output, **kwargs):
        called.append({"fasta": fasta, "output": output, "kwargs": kwargs})
        return output

    monkeypatch.setattr(blast, "run_makeblastdb", fake_makeblastdb)
    assert pipeline.build_reference_db(params) == "skipped"
    assert called == []
    assert pipeline.build_reference_db(params, force=True) == "executed"
    assert len(called) == 1
    assert called[0]["output"] == prefix


def test_build_db_inputs_ignore_domain_mode(tmp_path: Path) -> None:
    """domain_mode 是模式开关，不应单独触发 run 的 build-db。"""
    assert pipeline._has_build_db_inputs({"domain_mode": "hmm"}) is False
    assert pipeline._has_build_db_inputs({"domain_hmm": tmp_path / "Pfam-A.hmm"}) is True
    assert pipeline._has_build_db_inputs({"domain_marker_fasta": tmp_path / "markers.fa"}) is True


def test_run_workflow_respects_journal(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """run_workflow 依据 journal 状态跳过已完成步骤。"""
    params = _params(tmp_path)
    calls: list[str] = []
    for step in pipeline.STEP_ORDER:
        monkeypatch.setitem(
            pipeline._STEP_HANDLERS, step, lambda received, name=step: calls.append(name)
        )

    journal.log_complete(_journal_path(params), "probe")
    journal.log_fail(_journal_path(params), "mine")
    pipeline.run_workflow(params, resume=False)
    assert calls == ["mine", "assemble", "search", "evidence", "score", "report"]

def test_show_status_reads_journal(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    """状态查询应按 STEP_ORDER 输出中文状态。"""
    params = _params(tmp_path)
    journal.log_start(_journal_path(params), "probe")
    journal.log_complete(_journal_path(params), "mine")
    journal.log_fail(_journal_path(params), "search")

    result = pipeline.show_status(params)
    output = capsys.readouterr().out
    assert result["probe"] == "进行中"
    assert result["mine"] == "完成"
    assert result["search"] == "失败"
    assert result["evidence"] == "未开始"
    assert "build-db" in output
    assert "status" in output
