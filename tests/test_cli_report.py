"""report 子命令、pipeline 别名与一键流程开关测试。"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from extarg import cli, pipeline
from extarg.common import journal
from extarg.evidence import arg, domain, mge, mrg, synteny, taxonomy
from extarg.report import report_outputs_valid
from extarg.score.attribution import AttributionRecord, write_attribution_results


def _write_score_outputs(tmp_path: Path) -> tuple[Path, Path]:
    """构造 report CLI 所需的 score/evidence/hits 输入。"""
    workdir = tmp_path / "out"
    run_dir = workdir / "S1"
    hits_dir = run_dir / "hits"
    hits_dir.mkdir(parents=True)
    arg.write_arg_hits([], hits_dir / "arg_hits.tsv")
    mge.write_mge_hits([], hits_dir / "mge_hits.tsv")
    mrg.write_mrg_hits([], hits_dir / "mrg_hits.tsv")
    taxonomy.write_tax_hits([], hits_dir / "tax_hits.tsv")
    domain.write_domain_hits([], hits_dir / "domain_hits.tsv")
    synteny.write_synteny_profiles([], run_dir / "evidence" / "synteny_profile.tsv")

    score_dir = run_dir / "score"
    score_dir.mkdir(parents=True)
    record = AttributionRecord(
        contig_id="c1",
        arg_family="bla",
        arg_allele="blaA1",
        evalue=1e-20,
        identity=0.95,
        coverage=0.9,
        tax_assignment="Acidithiobacillus sp.",
        tax_confidence=0.9,
        mge_linked=True,
        mrg_cooccur=False,
        synteny_score=0.82,
        final_confidence=0.75,
        locus_span="1-60",
    )
    write_attribution_results([record], score_dir / "attribution_result.tsv")
    (score_dir / "features.json").write_text(
        json.dumps(
            {
                "sample": "S1",
                "locus_count": 1,
                "loci": [
                    {
                        "contig_id": "c1",
                        "sample": "S1",
                        "raw_evidence": {
                            "arg_hits": [{"probe_id": "c1"}],
                            "mge_hits": [],
                            "mrg_hits": [],
                            "tax_hits": [],
                            "domain_hits": [],
                        },
                        "features": {"arg": 0.9},
                        "final_confidence": 0.75,
                    }
                ],
            },
            ensure_ascii=False,
        ),
        encoding="utf-8",
    )
    (score_dir / "confidence.json").write_text(
        json.dumps(
            {
                "sample": "S1",
                "locus": {"count": 1, "grade": "high"},
                "contig": {"count": 1, "grade": "high"},
            },
            ensure_ascii=False,
        ),
        encoding="utf-8",
    )
    return workdir, run_dir


def test_report_cli_writes_artifacts(tmp_path: Path) -> None:
    """独立 report 命令应生成三份报告并写 journal。"""
    workdir, run_dir = _write_score_outputs(tmp_path)
    assert (
        cli.main(
            [
                "report",
                "S1",
                "--workdir",
                str(workdir),
                "--report-level",
                "locus",
            ]
        )
        == 0
    )
    assert report_outputs_valid(run_dir)
    assert journal.last_status(str(run_dir / "journal.tsv"), "report") == journal.COMPLETED
    document = json.loads(
        (run_dir / "report" / "result.json").read_text(encoding="utf-8")
    )
    assert document["loci"][0]["confidence"] == 0.75


def test_report_cli_supports_run_dir_and_no_run(tmp_path: Path) -> None:
    """--run-dir 可独立定位运行目录；--no-run 不产生文件。"""
    _, run_dir = _write_score_outputs(tmp_path)
    assert cli.main(["report", "--run-dir", str(run_dir), "--overwrite"]) == 0
    assert report_outputs_valid(run_dir)

    skipped_dir = tmp_path / "skipped" / "S1"
    skipped_dir.mkdir(parents=True)
    assert cli.main(["report", "--run-dir", str(skipped_dir), "--no-run"]) == 0
    assert not (skipped_dir / "report").exists()


def test_report_help_lists_artifacts(capsys: pytest.CaptureFixture[str]) -> None:
    """report --help 应列出三类产物路径。"""
    with pytest.raises(SystemExit) as exc:
        cli.build_parser().parse_args(["report", "--help"])
    assert exc.value.code == 0
    output = capsys.readouterr().out
    assert "result.json" in output
    assert "neighborhood.svg" in output
    assert "report.html" in output


def test_pipeline_alias_help_mentions_report_outputs(
    capsys: pytest.CaptureFixture[str],
) -> None:
    """pipeline 别名帮助应列出 report 产物路径。"""
    with pytest.raises(SystemExit) as exc:
        cli.build_parser().parse_args(["pipeline", "--help"])
    assert exc.value.code == 0
    output = capsys.readouterr().out
    assert "report/" in output
    assert "neighborhood.svg" in output


def test_run_workflow_can_skip_report(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """--no-run-report 对应 run_report=False，应跳过 report。"""
    params = {"workdir": str(tmp_path), "sample": "S1", "run_report": False}
    calls: list[str] = []
    for step in pipeline.STEP_ORDER:
        monkeypatch.setitem(
            pipeline._STEP_HANDLERS, step, lambda received, name=step: calls.append(name)
        )
    pipeline.run_workflow(params, resume=False)
    assert calls == ["probe", "mine", "assemble", "search", "evidence", "score"]
