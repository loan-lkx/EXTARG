"""common.blast 外部命令封装的成功与异常行为测试。"""

from __future__ import annotations

import subprocess
from pathlib import Path

import pytest

from extarg.common import blast


def _runner() -> blast.BlastRunner:
    """构造默认比对配置。"""
    return blast.BlastRunner()


def test_makeblastdb_success_and_idempotent(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """建库命令使用列表参数，已存在有效库时跳过。"""
    ref = tmp_path / "ref.fasta"
    ref.write_text(">r1\nACGT\n", encoding="utf-8")
    prefix = tmp_path / "db" / "ref"
    calls: list[list[str]] = []

    def fake_run(command: list[str], **kwargs: object) -> subprocess.CompletedProcess[str]:
        calls.append(command)
        assert kwargs["check"] is True
        assert kwargs["capture_output"] is True
        assert kwargs["text"] is True
        assert kwargs["shell"] is False
        Path(f"{prefix}.nin").write_text("index", encoding="utf-8")
        return subprocess.CompletedProcess(command, 0, "", "")

    monkeypatch.setattr(blast.subprocess, "run", fake_run)
    result = blast.run_makeblastdb(
        _runner(), ref, prefix, program="makeblastdb", threads=2
    )
    assert result == prefix
    assert calls[0][0] == "makeblastdb"
    assert "6" not in calls[0]

    blast.run_makeblastdb(_runner(), ref, prefix, program="makeblastdb")
    assert len(calls) == 1


def test_blastn_parses_tabular_output(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """blastn 输出 outfmt 6 并解析为 AlignmentRow。"""
    query = tmp_path / "queries.fasta"
    query.write_text(">q1\nACGT\n", encoding="utf-8")
    database = tmp_path / "db" / "ref"
    output = tmp_path / "hits.tsv"
    row = "q1\ts1\t95\t80\t0\t0\t1\t80\t100\t21\t1e-20\t150\n"

    def fake_run(command: list[str], **kwargs: object) -> subprocess.CompletedProcess[str]:
        assert kwargs["shell"] is False
        assert command[command.index("-outfmt") + 1] == "6"
        assert command[command.index("-evalue") + 1] == "1e-05"
        Path(command[command.index("-out") + 1]).write_text(row, encoding="utf-8")
        return subprocess.CompletedProcess(command, 0, "", "")

    monkeypatch.setattr(blast.subprocess, "run", fake_run)
    rows = blast.run_blastn(
        _runner(), query, database, output, program="/custom/blastn", evalue=1e-5
    )
    assert len(rows) == 1
    assert rows[0].query_id == "q1"
    assert rows[0].identity == 95.0
    assert rows[0].subject_start == 100
    assert rows[0].subject_end == 21
    assert output.is_file()


@pytest.mark.parametrize(
    ("raised", "expected"),
    [
        (FileNotFoundError("missing"), blast.BlastProgramNotFoundError),
        (
            subprocess.CalledProcessError(2, "blastn", stderr="bad db"),
            blast.BlastCommandFailedError,
        ),
        (subprocess.TimeoutExpired("blastn", 1), blast.BlastTimeoutError),
    ],
)
def test_blastn_failures_raise_and_log(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    raised: Exception,
    expected: type[blast.BlastError],
) -> None:
    """程序缺失、非零退出与超时均抛出可识别异常并写 journal。"""
    query = tmp_path / "q.fasta"
    query.write_text(">q\nACGT\n", encoding="utf-8")
    journal_path = tmp_path / "journal.tsv"

    def fake_run(command: list[str], **kwargs: object) -> subprocess.CompletedProcess[str]:
        raise raised

    monkeypatch.setattr(blast.subprocess, "run", fake_run)
    with pytest.raises(expected):
        blast.run_blastn(
            _runner(),
            query,
            tmp_path / "db",
            journal_path=journal_path,
            step="search",
        )
    assert "failed" in journal_path.read_text(encoding="utf-8")


def test_makeblastdb_protein_dbtype(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """蛋白库使用 -dbtype prot 并通过 .phr 索引判定已存在。"""
    ref = tmp_path / "prot.fasta"
    ref.write_text(">p1\nMAKSGTEGKLIEDGIAKGVEGKGLGKL\n", encoding="utf-8")
    prefix = tmp_path / "db" / "prot"
    calls: list[list[str]] = []

    def fake_run(command: list[str], **kwargs: object) -> subprocess.CompletedProcess[str]:
        calls.append(command)
        Path(f"{prefix}.phr").write_text("index", encoding="utf-8")
        return subprocess.CompletedProcess(command, 0, "", "")

    monkeypatch.setattr(blast.subprocess, "run", fake_run)
    assert blast.run_makeblastdb(_runner(), ref, prefix, dbtype="prot") == prefix
    assert calls[0][calls[0].index("-dbtype") + 1] == "prot"

    blast.run_makeblastdb(_runner(), ref, prefix, dbtype="prot")
    assert len(calls) == 1


def test_blastx_parses_tabular_output(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """blastx 输出 outfmt 6 并保留 query 方向坐标。"""
    query = tmp_path / "queries.fasta"
    query.write_text(">q1\nACGT\n", encoding="utf-8")
    output = tmp_path / "blastx.tsv"
    row = "q1\ts1|efflux|x\t96\t78\t0\t0\t77\t9\t1\t27\t1e-20\t150\n"

    def fake_run(command: list[str], **kwargs: object) -> subprocess.CompletedProcess[str]:
        assert command[0] == blastx_executable
        assert command[command.index("-outfmt") + 1] == "6"
        Path(command[command.index("-out") + 1]).write_text(row, encoding="utf-8")
        return subprocess.CompletedProcess(command, 0, "", "")

    monkeypatch.setattr(blast.subprocess, "run", fake_run)
    blastx_executable = str(Path("/custom/blastx"))
    runner = blast.BlastRunner(blastx=Path(blastx_executable))
    rows = blast.run_blastx(runner, query, tmp_path / "db" / "prot", output)
    assert len(rows) == 1
    assert rows[0].query_start == 77
    assert rows[0].query_end == 9
    assert rows[0].subject_start == 1
    assert output.is_file()
