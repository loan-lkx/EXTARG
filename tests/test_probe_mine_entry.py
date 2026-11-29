"""probe/mine 入口接线、CLI 冒烟与一键流程测试。"""

from __future__ import annotations

import random
from pathlib import Path

import pytest

from extarg import cli, pipeline
from extarg.common import journal


def _seq(seed: int, length: int = 180) -> str:
    """构造稳定的随机碱基序列，避免重复 k-mer 影响唯一性过滤。"""
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))


def _write_fasta(path: Path, record_id: str, seq: str) -> Path:
    """写出单条 FASTA 输入。"""
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(f">{record_id}\n{seq}\n", encoding="utf-8")
    return path


def _params(tmp_path: Path, **overrides: object) -> dict[str, object]:
    """构造 probe/mine 调度参数。"""
    run_dir = tmp_path / "S1"
    params: dict[str, object] = {
        "run_dir": run_dir,
        "journal": run_dir / "journal.tsv",
    }
    params.update(overrides)
    return params


def test_probe_entry_writes_table_and_is_idempotent(tmp_path: Path) -> None:
    """probe 入口应调用种子设计并写出可复用的 probe.tsv。"""
    seq = _seq(1)
    reads = _write_fasta(tmp_path / "reads.fasta", "c1", seq)
    ref = _write_fasta(tmp_path / "arg.fasta", "arg1", seq)
    params = _params(tmp_path, input_fasta=reads, ref_db=ref)
    output = tmp_path / "S1" / "probe.tsv"

    assert pipeline.dispatch_step("probe", params) == "executed"
    lines = output.read_text(encoding="utf-8").splitlines()
    assert tuple(lines[0].split("\t")) == pipeline._PROBE_FIELDS
    assert len(lines) > 1
    assert journal.last_status(str(params["journal"]), "probe") == journal.COMPLETED
    original = output.read_text(encoding="utf-8")

    assert pipeline.dispatch_step("probe", params) == "skipped"
    assert output.read_text(encoding="utf-8") == original

    params["overwrite_probe"] = True
    assert pipeline.dispatch_step("probe", params, force=True) == "executed"
    assert output.read_text(encoding="utf-8") == original


def test_mine_entry_writes_recruit_and_queries(tmp_path: Path) -> None:
    """mine 入口应生成 recruit.tsv 与下游送检 FASTA。"""
    seq = _seq(2)
    reads = _write_fasta(tmp_path / "reads.fasta", "c1", seq)
    ref = _write_fasta(tmp_path / "arg.fasta", "arg1", seq)
    params = _params(tmp_path, input_fasta=reads, ref_db=ref)
    assert pipeline.dispatch_step("probe", params) == "executed"
    params["probe"] = tmp_path / "S1" / "probe.tsv"
    recruit = tmp_path / "S1" / "recruit.tsv"
    queries = tmp_path / "S1" / "queries.fasta"

    assert pipeline.dispatch_step("mine", params) == "executed"
    lines = recruit.read_text(encoding="utf-8").splitlines()
    assert tuple(lines[0].split("\t")) == pipeline._RECRUIT_FIELDS
    assert len(lines) > 1
    assert ">c1" in queries.read_text(encoding="utf-8")
    assert params["contigs"] == str(queries)
    assert journal.last_status(str(params["journal"]), "mine") == journal.COMPLETED
    original = recruit.read_text(encoding="utf-8")

    assert pipeline.dispatch_step("mine", params) == "skipped"
    params["overwrite_mine"] = True
    assert pipeline.dispatch_step("mine", params, force=True) == "executed"
    assert recruit.read_text(encoding="utf-8") == original


def test_probe_and_mine_missing_inputs_report_clear_errors(tmp_path: Path) -> None:
    """缺少输入序列或 probe.tsv 时应报告具体步骤错误并写失败日志。"""
    seq = _seq(3)
    reads = _write_fasta(tmp_path / "reads.fasta", "c1", seq)
    ref = _write_fasta(tmp_path / "arg.fasta", "arg1", seq)
    probe_params = _params(
        tmp_path, input_fasta=tmp_path / "missing.fasta", ref_db=ref
    )
    with pytest.raises(pipeline.PipelineStepError) as probe_error:
        pipeline.dispatch_step("probe", probe_params)
    assert "输入序列文件不存在" in str(probe_error.value)
    assert journal.last_status(str(probe_params["journal"]), "probe") == journal.FAILED

    mine_params = _params(
        tmp_path, input_fasta=reads, probe=tmp_path / "S1" / "probe.tsv"
    )
    with pytest.raises(pipeline.PipelineStepError) as mine_error:
        pipeline.dispatch_step("mine", mine_params)
    assert "有效 probe.tsv 不存在" in str(mine_error.value)
    assert journal.last_status(str(mine_params["journal"]), "mine") == journal.FAILED


def test_probe_mine_cli_help_mentions_artifacts(capsys: pytest.CaptureFixture[str]) -> None:
    """probe/mine 帮助应列出 --run-dir 与各自产物路径。"""
    for command, artifact in (("probe", "probe.tsv"), ("mine", "recruit.tsv")):
        with pytest.raises(SystemExit) as exc:
            cli.build_parser().parse_args([command, "--help"])
        assert exc.value.code == 0
        output = capsys.readouterr().out
        assert "--run-dir" in output
        assert "--no-run" in output
        assert artifact in output


def test_probe_mine_cli_writes_artifacts(tmp_path: Path) -> None:
    """独立 probe/mine 子命令应依次产出探针表与招募表。"""
    seq = _seq(4)
    reads = _write_fasta(tmp_path / "reads.fasta", "c1", seq)
    ref = _write_fasta(tmp_path / "arg.fasta", "arg1", seq)
    run_dir = tmp_path / "S1"
    probe_path = run_dir / "probe.tsv"

    assert (
        cli.main(
            [
                "probe",
                "--run-dir",
                str(run_dir),
                "--input-fasta",
                str(reads),
                "--ref-db",
                str(ref),
            ]
        )
        == 0
    )
    assert probe_path.is_file()
    assert (
        cli.main(
            [
                "mine",
                "--run-dir",
                str(run_dir),
                "--input-fasta",
                str(reads),
                "--probe",
                str(probe_path),
            ]
        )
        == 0
    )
    assert (run_dir / "recruit.tsv").is_file()
    assert (run_dir / "queries.fasta").is_file()


def test_pipeline_cli_dispatches_build_db_probe_mine_through_report(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """pipeline 别名应先建库，再按完整步骤顺序分发。"""
    arg_fasta = _write_fasta(tmp_path / "arg.fasta", "arg1", _seq(5))
    reads = _write_fasta(tmp_path / "reads.fastq", "c1", _seq(5))
    calls: list[str] = []
    build_calls: list[str] = []
    for step in pipeline.STEP_ORDER:
        monkeypatch.setitem(
            pipeline._STEP_HANDLERS,
            step,
            lambda received, name=step: calls.append(name),
        )

    def fake_build_db(received: dict[str, object], force: bool | None = None) -> str:
        build_calls.append("build-db")
        return "executed"

    monkeypatch.setattr(pipeline, "build_reference_db", fake_build_db)
    assert (
        cli.main(
            [
                "pipeline",
                "S1",
                "--r1",
                str(reads),
                "--db",
                str(tmp_path / "db"),
                "--workdir",
                str(tmp_path / "out"),
                "--arg-fasta",
                str(arg_fasta),
                "--ref-db",
                str(arg_fasta),
                "--input-fasta",
                str(reads),
            ]
        )
        == 0
    )
    assert build_calls == ["build-db"]
    assert calls == list(pipeline.STEP_ORDER)
