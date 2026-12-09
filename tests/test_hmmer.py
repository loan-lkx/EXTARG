"""common.hmmer 外部命令封装与 domtblout 解析测试。"""

from __future__ import annotations

import subprocess
from pathlib import Path

import pytest

from extarg.common import hmmer


def _domtblout_row() -> str:
    fields = [
        "7tm_1",
        "PF00001.24",
        "350",
        "orf1|c1",
        "-",
        "100",
        "3.4e-30",
        "110.2",
        "0.1",
        "1",
        "1",
        "1e-31",
        "2e-30",
        "105.0",
        "0.0",
        "1",
        "100",
        "5",
        "90",
        "3",
        "95",
        "0.95",
        "7 transmembrane receptor",
    ]
    return " ".join(fields) + "\n"


@pytest.mark.parametrize(
    ("timeout", "expected"),
    [(None, None), (0, None), (-5, None), (123, 123)],
)
def test_run_hmmscan_timeout_passthrough(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    timeout: int | None,
    expected: int | None,
) -> None:
    """timeout=None/<=0 关闭硬超时，正数按秒传入 subprocess。"""
    hmm = tmp_path / "domain.hmm"
    sequences = tmp_path / "orfs.fasta"
    sequences.write_text(">orf1\nMKT\n", encoding="utf-8")
    captured: dict[str, object] = {}

    def fake_run(command: list[str], **kwargs: object) -> subprocess.CompletedProcess[str]:
        captured.update(kwargs)
        Path(command[command.index("--domtblout") + 1]).write_text(
            _domtblout_row(), encoding="utf-8"
        )
        return subprocess.CompletedProcess(command, 0, "", "")

    monkeypatch.setattr(hmmer.subprocess, "run", fake_run)
    hits = hmmer.run_hmmscan(
        hmmer.HmmerRunner(), hmm, sequences, timeout=timeout
    )

    assert len(hits) == 1
    assert captured["timeout"] is expected


def test_hmmpress_success_and_idempotent(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """hmmpress 使用列表参数建索引，索引完整时跳过。"""
    hmm = tmp_path / "domain.hmm"
    hmm.write_text("HMMER3/f\n", encoding="utf-8")
    calls: list[list[str]] = []

    def fake_run(command: list[str], **kwargs: object) -> subprocess.CompletedProcess[str]:
        calls.append(command)
        assert kwargs["check"] is True
        assert kwargs["shell"] is False
        for suffix in (".h3m", ".h3i", ".h3f", ".h3p"):
            Path(f"{hmm}{suffix}").write_text("index", encoding="utf-8")
        return subprocess.CompletedProcess(command, 0, "", "")

    monkeypatch.setattr(hmmer.subprocess, "run", fake_run)
    assert hmmer.run_hmmpress(hmmer.HmmerRunner(), hmm) == hmm
    assert calls[0] == ["hmmpress", str(hmm)]

    hmmer.run_hmmpress(hmmer.HmmerRunner(), hmm)
    assert len(calls) == 1

    hmmer.run_hmmpress(hmmer.HmmerRunner(), hmm, force=True)
    assert calls[-1] == ["hmmpress", "-f", str(hmm)]


def test_hmmscan_uses_ga_and_parses_domtblout(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """hmmscan 使用 --cut_ga 并解析 domtblout 坐标与元数据。"""
    hmm = tmp_path / "domain"
    sequences = tmp_path / "orfs.fasta"
    sequences.write_text(">orf1|c1\nMKT\n", encoding="utf-8")
    output = tmp_path / "hits.domtblout"

    def fake_run(command: list[str], **kwargs: object) -> subprocess.CompletedProcess[str]:
        assert "--cut_ga" in command
        assert "--noali" in command
        assert command[command.index("--cpu") + 1] == "3"
        assert command[-2:] == [str(hmm), str(sequences)]
        Path(command[command.index("--domtblout") + 1]).write_text(
            _domtblout_row(), encoding="utf-8"
        )
        return subprocess.CompletedProcess(command, 0, "", "")

    monkeypatch.setattr(hmmer.subprocess, "run", fake_run)
    hits = hmmer.run_hmmscan(
        hmmer.HmmerRunner(), hmm, sequences, output, threads=3
    )
    assert len(hits) == 1
    hit = hits[0]
    assert hit.target_name == "7tm_1"
    assert hit.target_accession == "PF00001.24"
    assert hit.query_name == "orf1|c1"
    assert hit.independent_evalue == pytest.approx(2e-30)
    assert (hit.envelope_from, hit.envelope_to) == (3, 95)
    assert output.is_file()


def test_parse_domtblout_skips_comments_and_bad_rows(
    tmp_path: Path,
) -> None:
    """注释和坏行跳过并告警，合法行继续解析。"""
    path = tmp_path / "hits.domtblout"
    path.write_text(
        "# target name\taccession\n"
        "too\tshort\n"
        + _domtblout_row(),
        encoding="utf-8",
    )
    with pytest.warns(UserWarning):
        hits = list(hmmer.parse_domtblout(str(path)))
    assert len(hits) == 1


def test_parse_domtblout_real_whitespace_format(tmp_path: Path) -> None:
    """真实 hmmscan 输出为空白对齐多列，解析器需正确切分并保留含空格描述。"""
    path = tmp_path / "real.domtblout"
    path.write_text(
        "# --- full sequence --- --- best 1 domain ---\n"
        "023R_N    PF51254.1   141 orf0|c1  -  141  "
        "3.5e-70  222.3  1.5  1  1  1.3e-70  3.8e-70  222.2  1.5  "
        "1  141  1  141  1  141 0.99 023R N-terminal domain\n",
        encoding="utf-8",
    )
    hits = list(hmmer.parse_domtblout(str(path)))
    assert len(hits) == 1
    hit = hits[0]
    assert hit.target_name == "023R_N"
    assert hit.target_accession == "PF51254.1"
    assert hit.query_name == "orf0|c1"
    assert hit.description == "023R N-terminal domain"
    assert (hit.envelope_from, hit.envelope_to) == (1, 141)


def test_hmmscan_without_ga_uses_evalue(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """use_ga=False 时用 -E 传递 E-value 阈值。"""
    hmm = tmp_path / "domain"
    sequences = tmp_path / "orfs.fasta"
    sequences.write_text(">orf1\nMKT\n", encoding="utf-8")
    output = tmp_path / "hits.domtblout"

    def fake_run(command: list[str], **kwargs: object) -> subprocess.CompletedProcess[str]:
        assert "--cut_ga" not in command
        assert command[command.index("-E") + 1] == "1e-10"
        Path(command[command.index("--domtblout") + 1]).write_text(
            _domtblout_row(), encoding="utf-8"
        )
        return subprocess.CompletedProcess(command, 0, "", "")

    monkeypatch.setattr(hmmer.subprocess, "run", fake_run)
    hits = hmmer.run_hmmscan(
        hmmer.HmmerRunner(), hmm, sequences, output, use_ga=False, evalue=1e-10
    )
    assert len(hits) == 1


@pytest.mark.parametrize(
    ("raised", "expected"),
    [
        (FileNotFoundError("missing"), hmmer.HmmerProgramNotFoundError),
        (
            subprocess.CalledProcessError(2, "hmmscan", stderr="bad db"),
            hmmer.HmmerCommandFailedError,
        ),
        (subprocess.TimeoutExpired("hmmscan", 1), hmmer.HmmerTimeoutError),
    ],
)
def test_hmmscan_failures_raise_and_log(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    raised: Exception,
    expected: type[hmmer.HmmerError],
) -> None:
    """程序缺失、非零退出与超时均抛出可识别异常并写 journal。"""
    hmm = tmp_path / "domain"
    sequences = tmp_path / "orfs.fasta"
    sequences.write_text(">orf1\nMKT\n", encoding="utf-8")
    journal_path = tmp_path / "journal.tsv"

    def fake_run(command: list[str], **kwargs: object) -> subprocess.CompletedProcess[str]:
        raise raised

    monkeypatch.setattr(hmmer.subprocess, "run", fake_run)
    with pytest.raises(expected):
        hmmer.run_hmmscan(
            hmmer.HmmerRunner(),
            hmm,
            sequences,
            journal_path=journal_path,
            step="search",
        )
    assert "failed" in journal_path.read_text(encoding="utf-8")
