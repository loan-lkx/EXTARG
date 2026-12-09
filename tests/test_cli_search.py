"""build-db 与 search 子命令的路由、五类产出和帮助文本冒烟测试。"""

from __future__ import annotations

import subprocess
from pathlib import Path

import pytest

from extarg import cli
from extarg.common import blast, hmmer
from extarg.evidence import arg, domain, mge, mrg, taxonomy
from extarg.evidence.domain import DomainHit, DomainSource

_BUILD_DB_NAMES = ("arg", "taxonomy", "domain", "mge", "mrg")
_SEARCH_DB_NAMES = ("arg", "mge", "mrg", "taxonomy", "domain")


def _write_build_inputs(tmp_path: Path) -> dict[str, Path]:
    """构造 build-db 所需的六个输入文件。"""
    inputs = {
        "arg": tmp_path / "arg.fasta",
        "tax_markers": tmp_path / "tax_markers.fasta",
        "taxonomy": tmp_path / "taxonomy.tsv",
        "domain_markers": tmp_path / "domain_markers.fasta",
        "mge": tmp_path / "mge.fasta",
        "mrg": tmp_path / "mrg.fasta",
    }
    for key in ("arg", "tax_markers", "domain_markers", "mge", "mrg"):
        inputs[key].write_text(">marker\nACGT\n", encoding="utf-8")
    inputs["taxonomy"].write_text("taxA\tAcidithiobacillus sp.\n", encoding="utf-8")
    return inputs


def _write_run_inputs(tmp_path: Path) -> tuple[Path, Path]:
    """构造 search 所需的 contigs、分类映射和已建库前缀。"""
    workdir = tmp_path / "out"
    run_dir = workdir / "S1"
    run_dir.mkdir(parents=True)
    (run_dir / "contigs.fasta").write_text(">c1\n" + "ACGT" * 50 + "\n", encoding="utf-8")
    mapping = tmp_path / "taxonomy.tsv"
    mapping.write_text("taxA\tAcidithiobacillus sp.\n", encoding="utf-8")
    db_dir = tmp_path / "db"
    db_dir.mkdir(parents=True, exist_ok=True)
    for name in _SEARCH_DB_NAMES:
        Path(f"{db_dir / name}.nin").write_text("index", encoding="utf-8")
    return db_dir, mapping


def _tabular_row(name: str) -> str:
    """按检索库返回一条标准 12 列 blast 命中。"""
    subjects = {
        "arg": "bla|blaA1|ARG0001|env",
        "mge": "IS|IS1",
        "mrg": "efflux|e1",
        "taxonomy": "taxA|Acidithiobacillus sp.|chromosome",
        "domain": "Pfam|PF00001|ABC_transporter",
    }
    return (
        f"c1\t{subjects[name]}\t95\t60\t0\t0\t1\t60\t10\t70\t1e-20\t100\n"
    )


def _fake_blast_run(monkeypatch: pytest.MonkeyPatch, called: list[str]) -> None:
    """用内存中的 tabular 行替代真实 blastn 可执行文件。"""

    def fake_run(command: list[str], **kwargs: object) -> subprocess.CompletedProcess[str]:
        database = Path(command[command.index("-db") + 1]).name
        output = Path(command[command.index("-out") + 1])
        called.append(database)
        output.write_text(_tabular_row(database), encoding="utf-8")
        return subprocess.CompletedProcess(command, 0, "", "")

    monkeypatch.setattr(blast.subprocess, "run", fake_run)


def test_build_db_cli_routes_five_libraries(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """build-db 应路由五套库并逐库写 journal。"""
    inputs = _write_build_inputs(tmp_path)
    db_dir = tmp_path / "refdb"
    outputs: list[Path] = []

    def fake_makeblastdb(runner: object, fasta: Path, output: Path, **kwargs: object) -> Path:
        outputs.append(output)
        return output

    monkeypatch.setattr(blast, "run_makeblastdb", fake_makeblastdb)
    assert (
        cli.main(
            [
                "build-db",
                "--db",
                str(db_dir),
                "--arg-fasta",
                str(inputs["arg"]),
                "--tax-marker-fasta",
                str(inputs["tax_markers"]),
                "--taxonomy",
                str(inputs["taxonomy"]),
                "--domain-marker-fasta",
                str(inputs["domain_markers"]),
                "--domain-mode",
                "blastn",
                "--mge-panel",
                str(inputs["mge"]),
                "--mrg-panel",
                str(inputs["mrg"]),
            ]
        )
        == 0
    )
    assert [path.name for path in outputs] == list(_BUILD_DB_NAMES)
    journal_lines = (db_dir / "journal.tsv").read_text(encoding="utf-8").splitlines()
    assert len(journal_lines) == 10


def test_build_db_cli_routes_hmm_library(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """domain_mode=hmm 应复制 HMM 并调用 hmmpress，而不是 makeblastdb。"""
    inputs = _write_build_inputs(tmp_path)
    inputs["domain_hmm"] = tmp_path / "Pfam-A.hmm"
    inputs["domain_hmm"].write_text("HMMER3/f\n//\n", encoding="utf-8")
    db_dir = tmp_path / "refdb"
    blast_outputs: list[Path] = []
    pressed: list[Path] = []

    def fake_makeblastdb(runner: object, fasta: Path, output: Path, **kwargs: object) -> Path:
        blast_outputs.append(output)
        return output

    def fake_hmmpress(runner: object, hmm: Path, **kwargs: object) -> Path:
        pressed.append(hmm)
        assert hmm.name == "domain.hmm"
        assert hmm.read_text(encoding="utf-8") == "HMMER3/f\n//\n"
        for suffix in (".h3m", ".h3i", ".h3f", ".h3p"):
            Path(f"{hmm}{suffix}").write_text("index", encoding="utf-8")
        return hmm

    monkeypatch.setattr(blast, "run_makeblastdb", fake_makeblastdb)
    monkeypatch.setattr(hmmer, "run_hmmpress", fake_hmmpress)
    assert (
        cli.main(
            [
                "build-db",
                "--db",
                str(db_dir),
                "--arg-fasta",
                str(inputs["arg"]),
                "--tax-marker-fasta",
                str(inputs["tax_markers"]),
                "--taxonomy",
                str(inputs["taxonomy"]),
                "--domain-hmm",
                str(inputs["domain_hmm"]),
                "--domain-mode",
                "hmm",
                "--mge-panel",
                str(inputs["mge"]),
                "--mrg-panel",
                str(inputs["mrg"]),
            ]
        )
        == 0
    )
    assert [path.name for path in blast_outputs] == ["arg", "taxonomy", "mge", "mrg"]
    assert pressed == [db_dir / "domain.hmm"]
    assert hmmer.has_valid_index(db_dir / "domain.hmm")


def test_search_cli_writes_five_hit_tables(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """search 在已建库与 contigs 下产出完整五类 hits.tsv。"""
    db_dir, mapping = _write_run_inputs(tmp_path)
    workdir = tmp_path / "out"
    called: list[str] = []
    _fake_blast_run(monkeypatch, called)

    assert (
        cli.main(
            [
                "search",
                "S1",
                "--db",
                str(db_dir),
                "--workdir",
                str(workdir),
                "--taxonomy-map",
                str(mapping),
                "--domain-mode",
                "blastn",
            ]
        )
        == 0
    )
    assert called == list(_SEARCH_DB_NAMES)
    hits_dir = workdir / "S1" / "hits"
    assert len(arg.load_arg_hits(hits_dir / "arg_hits.tsv")) == 1
    assert len(mge.load_mge_hits(hits_dir / "mge_hits.tsv")) == 1
    assert len(mrg.load_mrg_hits(hits_dir / "mrg_hits.tsv")) == 1
    assert len(taxonomy.load_tax_hits(hits_dir / "tax_hits.tsv")) == 1
    assert len(domain.load_domain_hits(hits_dir / "domain_hits.tsv")) == 1


def test_search_cli_routes_domain_hmm(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """search --domain-mode hmm 应调用 HMM 封装并写出 domain hits。"""
    db_dir, mapping = _write_run_inputs(tmp_path)
    for suffix in (".h3m", ".h3i", ".h3f", ".h3p"):
        Path(f"{db_dir / 'domain.hmm'}{suffix}").write_text("index", encoding="utf-8")
    hmmscan = tmp_path / "hmmscan.exe"
    hmmscan.write_text("", encoding="utf-8")
    workdir = tmp_path / "out"
    called: list[str] = []
    _fake_blast_run(monkeypatch, called)
    captured: dict[str, object] = {}

    def fake_hmm(query, database, **kwargs):
        captured["query"] = Path(query)
        captured["database"] = Path(database)
        captured["kwargs"] = kwargs
        return [
            DomainHit(
                "c1", "PF00001", "ABC transporter", DomainSource.PFAM, 3, 45, 1e-10, 55.0
            )
        ]

    monkeypatch.setattr(domain, "search_domain_hmm", fake_hmm)
    assert (
        cli.main(
            [
                "search",
                "S1",
                "--db",
                str(db_dir),
                "--workdir",
                str(workdir),
                "--taxonomy-map",
                str(mapping),
                "--domain-mode",
                "hmm",
                "--domain-min-orf-aa",
                "10",
                "--hmmscan",
                str(hmmscan),
                "--hmmscan-timeout",
                "0",
            ]
        )
        == 0
    )
    assert called == ["arg", "mge", "mrg", "taxonomy"]
    assert captured["database"] == db_dir / "domain.hmm"
    assert captured["kwargs"]["min_orf_aa"] == 10
    assert captured["kwargs"]["hmmscan"] == hmmscan
    assert captured["kwargs"]["timeout"] == 0
    hits = domain.load_domain_hits(workdir / "S1" / "hits" / "domain_hits.tsv")
    assert hits == [
        DomainHit(
            "c1", "PF00001", "ABC transporter", DomainSource.PFAM, 3, 45, 1e-10, 55.0
        )
    ]


def test_search_cli_honours_no_domain_switch(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """--no-domain 应跳过保守结构域检索。"""
    db_dir, mapping = _write_run_inputs(tmp_path)
    workdir = tmp_path / "out"
    called: list[str] = []
    _fake_blast_run(monkeypatch, called)

    assert (
        cli.main(
            [
                "search",
                "S1",
                "--db",
                str(db_dir),
                "--workdir",
                str(workdir),
                "--taxonomy-map",
                str(mapping),
                "--no-domain",
            ]
        )
        == 0
    )
    assert "domain" not in called
    assert not (workdir / "S1" / "hits" / "domain_hits.tsv").exists()


@pytest.mark.parametrize(
    ("command", "expected"),
    [
        (
            "build-db",
            (
                "--arg-fasta",
                "--tax-marker-fasta",
                "--domain-marker-fasta",
                "--domain-hmm",
                "--hmmpress",
            ),
        ),
        (
            "search",
            (
                "--arg",
                "--no-domain",
                "--taxonomy-map",
                "--tax-profile",
                "--tax-profile-query",
                "--blastn",
                "--hmmscan",
                "--hmmscan-timeout",
                "--domain-mode",
                "--domain-min-orf-aa",
            ),
        ),
    ],
)
def test_cli_help_exposes_new_options(
    capsys: pytest.CaptureFixture[str], command: str, expected: tuple[str, ...]
) -> None:
    """相关子命令帮助文本应暴露新增参数。"""
    parser = cli.build_parser()
    with pytest.raises(SystemExit) as exc_info:
        parser.parse_args([command, "--help"])
    assert exc_info.value.code == 0
    output = capsys.readouterr().out
    for option in expected:
        assert option in output


def test_hmmscan_timeout_accepts_zero_and_rejects_negative() -> None:
    """--hmmscan-timeout accepts 0 (disable) and rejects negative."""
    parser = cli.build_parser()
    args = parser.parse_args(
        [
            "search",
            "S1",
            "--db",
            "db",
            "--workdir",
            "wd",
            "--hmmscan-timeout",
            "0",
        ]
    )
    assert args.hmmscan_timeout == 0
    with pytest.raises(SystemExit):
        parser.parse_args(
            [
                "search",
                "S1",
                "--db",
                "db",
                "--workdir",
                "wd",
                "--hmmscan-timeout",
                "-1",
            ]
        )
