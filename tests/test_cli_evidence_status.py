"""CLI evidence 与 status 子命令的端到端可用性测试。"""

from __future__ import annotations

from pathlib import Path

from extarg import cli
from extarg.common import journal
from extarg.evidence import arg, domain, mge, mrg, synteny, taxonomy
from extarg.evidence.domain import DomainHit, DomainSource
from extarg.evidence.mge import MGEHit, MGEType
from extarg.evidence.mrg import MRGHit, MRGType
from extarg.evidence.taxonomy import TaxonCandidate


def test_evidence_cli_writes_synteny_profile(
    tmp_path: Path, capsys
) -> None:
    """evidence 子命令读取 contigs+hits 并输出融合画像表。"""
    workdir = tmp_path / "out"
    run_dir = workdir / "S1"
    hit_dir = run_dir / "hits"
    hit_dir.mkdir(parents=True)
    contigs = run_dir / "contigs.fasta"
    contigs.write_text(">c1\n" + "ACGT" * 50 + "\n", encoding="utf-8")

    arg.write_arg_hits(
        [arg.ARGHit("p1", "bla", "blaA", 1, 60, 1, 60, 0.95, 0.9, 1e-20)],
        hit_dir / "arg_hits.tsv",
    )
    mge.write_mge_hits(
        [MGEHit("c1", MGEType.IS, "IS1", 70, 120, "+", 0.9, 0.8)],
        hit_dir / "mge_hits.tsv",
    )
    mrg.write_mrg_hits(
        [MRGHit("c1", MRGType.EFFLUX, "e1", 130, 170, "-", 0.85, 0.7)],
        hit_dir / "mrg_hits.tsv",
    )
    taxonomy.write_tax_hits(
        [TaxonCandidate("c1", "Acidithiobacillus sp.", "chromosome", 0.9)],
        hit_dir / "tax_hits.tsv",
    )
    domain.write_domain_hits(
        [
            DomainHit(
                "c1", "PF00001", "domain", DomainSource.PFAM, 10, 60, 1e-20, 90.0
            )
        ],
        hit_dir / "domain_hits.tsv",
    )

    assert (
        cli.main(
            [
                "evidence",
                "S1",
                "--db",
                str(tmp_path / "refdb"),
                "--workdir",
                str(workdir),
                "--contigs",
                str(contigs),
                "--hits-dir",
                str(hit_dir),
            ]
        )
        == 0
    )
    output = run_dir / "evidence" / "synteny_profile.tsv"
    assert output.is_file()
    profiles = synteny.load_synteny_profiles(output)
    assert len(profiles) == 1
    assert profiles[0].contig_id == "c1"
    assert profiles[0].mge is not None
    assert profiles[0].score.composite > 0
    assert "failed" not in capsys.readouterr().out


def test_status_cli_prints_journal_state(
    tmp_path: Path, capsys
) -> None:
    """status 子命令读取 journal.tsv 并打印步骤状态。"""
    workdir = tmp_path / "out"
    log_path = workdir / "S1" / "journal.tsv"
    journal.log_complete(str(log_path), "probe")
    journal.log_fail(str(log_path), "mine")

    assert cli.main(["status", "S1", "--workdir", str(workdir)]) == 0
    output = capsys.readouterr().out
    states = {
        parts[0].strip(): parts[1]
        for line in output.splitlines()
        if len(parts := line.split("\t")) == 2
    }
    assert states["probe"] == "完成"
    assert states["mine"] == "失败"
    assert states["search"] == "未开始"
