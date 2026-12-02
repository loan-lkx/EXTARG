"""score 子命令、run 开关与 pipeline 别名帮助文本的冒烟测试。"""

from __future__ import annotations

import json
import random
import subprocess
from pathlib import Path
from xml.etree import ElementTree as ET

import pytest

from extarg import cli, pipeline
from extarg.common import blast, journal
from extarg.evidence import arg, domain, mge, mrg, synteny, taxonomy
from extarg.evidence.domain import DomainHit, DomainSource
from extarg.evidence.mge import MGEHit, MGEType
from extarg.evidence.mrg import MRGHit, MRGType
from extarg.evidence.synteny import SyntenyProfile, SyntenyScore, SyntenySignal
from extarg.evidence.taxonomy import TaxonCandidate
from extarg.score import ATTRIBUTION_FIELDS, load_attribution_results


def _random_sequence(seed: int, length: int = 180) -> str:
    """构造稳定的随机碱基序列，避免重复 k-mer 影响探针唯一性。"""
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))


def _write_inputs(tmp_path: Path) -> tuple[Path, Path, Path]:
    """构造 score 独立入口所需的 hits 与 evidence 画像。"""
    workdir = tmp_path / "out"
    run_dir = workdir / "S1"
    hits_dir = run_dir / "hits"
    hits_dir.mkdir(parents=True)
    arg.write_arg_hits(
        [arg.ARGHit("c1", "bla", "blaA1", 1, 60, 1, 60, 0.95, 0.9, 1e-20)],
        hits_dir / "arg_hits.tsv",
    )
    mge.write_mge_hits(
        [MGEHit("c1", MGEType.IS, "IS1", 70, 120, "+", 0.9, 0.8)],
        hits_dir / "mge_hits.tsv",
    )
    mrg.write_mrg_hits(
        [MRGHit("c1", MRGType.EFFLUX, "e1", 130, 170, "-", 0.85, 0.7)],
        hits_dir / "mrg_hits.tsv",
    )
    taxonomy.write_tax_hits(
        [TaxonCandidate("c1", "Acidithiobacillus sp.", "chromosome", 0.9)],
        hits_dir / "tax_hits.tsv",
    )
    domain.write_domain_hits(
        [
            DomainHit(
                "c1", "PF00001", "ABC_transporter", DomainSource.PFAM, 10, 60, 1e-20, 90.0
            )
        ],
        hits_dir / "domain_hits.tsv",
    )
    profile_path = run_dir / "evidence" / "synteny_profile.tsv"
    synteny.write_synteny_profiles(
        [
            SyntenyProfile(
                contig_id="c1",
                mge=None,
                mrg=None,
                tax=None,
                domain=None,
                score=SyntenyScore(
                    contig_id="c1",
                    mge_score=0.8,
                    mrg_score=0.7,
                    tax_score=0.9,
                    domain_score=0.8,
                    composite=0.82,
                    signal=SyntenySignal.STRONG,
                ),
            )
        ],
        profile_path,
    )
    return workdir, hits_dir, profile_path


def _score_args(workdir: Path, hits_dir: Path, profile_path: Path) -> list[str]:
    """构造独立 score 子命令参数。"""
    return [
        "score",
        "S1",
        "--workdir",
        str(workdir),
        "--hits-dir",
        str(hits_dir),
        "--synteny-profile",
        str(profile_path),
    ]


def test_score_cli_writes_three_artifacts(tmp_path: Path) -> None:
    """独立 score 命令应产出归属 TSV、特征 JSON 与置信 JSON。"""
    workdir, hits_dir, profile_path = _write_inputs(tmp_path)
    assert cli.main(_score_args(workdir, hits_dir, profile_path)) == 0
    score_dir = workdir / "S1" / "score"
    attribution_path = score_dir / "attribution_result.tsv"
    assert attribution_path.is_file()
    assert (score_dir / "features.json").is_file()
    assert (score_dir / "confidence.json").is_file()
    records = load_attribution_results(attribution_path)
    assert len(records) == 1
    assert records[0].contig_id == "c1"
    header = attribution_path.read_text(encoding="utf-8").splitlines()[0].split("\t")
    assert tuple(header) == ATTRIBUTION_FIELDS
    summary = json.loads((score_dir / "confidence.json").read_text(encoding="utf-8"))
    assert summary["locus"]["count"] == 1
    assert summary["calibration"]["mode"] == "heuristic"
    assert "calibrated_confidence" in summary["calibrated_loci"][0]
    assert summary["calibrated_loci"][0]["confidence_tier"] in {"high", "medium", "low"}
    assert journal.last_status(str(workdir / "S1" / "journal.tsv"), "score") == journal.COMPLETED


def test_score_cli_is_idempotent_and_overwritable(tmp_path: Path) -> None:
    """无 --overwrite-score 时跳过已完成 score；带开关时强制重跑。"""
    workdir, hits_dir, profile_path = _write_inputs(tmp_path)
    args = _score_args(workdir, hits_dir, profile_path)
    assert cli.main(args) == 0
    attribution_path = workdir / "S1" / "score" / "attribution_result.tsv"
    attribution_path.write_text("SENTINEL\n", encoding="utf-8")
    assert cli.main(args) == 0
    assert attribution_path.read_text(encoding="utf-8") == "SENTINEL\n"
    assert cli.main(args + ["--overwrite-score"]) == 0
    assert attribution_path.read_text(encoding="utf-8").splitlines()[0] == "\t".join(
        ATTRIBUTION_FIELDS
    )


def test_run_workflow_can_skip_score(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """--no-run-score 对应 run_score=False，一键流程应跳过 score。"""
    params = {"workdir": str(tmp_path), "sample": "S1", "run_score": False}
    calls: list[str] = []
    for step in pipeline.STEP_ORDER:
        monkeypatch.setitem(
            pipeline._STEP_HANDLERS, step, lambda received, name=step: calls.append(name)
        )
    pipeline.run_workflow(params, resume=False)
    assert calls == ["probe", "mine", "assemble", "search", "evidence", "report"]


def test_pipeline_alias_help_mentions_score_outputs(capsys: pytest.CaptureFixture[str]) -> None:
    """pipeline 别名帮助文本应列出 score 产物路径。"""
    with pytest.raises(SystemExit) as exc:
        cli.build_parser().parse_args(["pipeline", "--help"])
    assert exc.value.code == 0
    output = capsys.readouterr().out
    assert "score/" in output
    assert "attribution_result.tsv" in output


def test_score_cli_help_mentions_validation_set_and_fallback(
    capsys: pytest.CaptureFixture[str],
) -> None:
    """score --help 应说明验证集格式、sklearn 可选与降级行为。"""
    with pytest.raises(SystemExit) as exc:
        cli.build_parser().parse_args(["score", "--help"])
    assert exc.value.code == 0
    output = capsys.readouterr().out
    assert "locus_id" in output
    assert "true_label" in output
    assert "sklearn" in output
    assert "降级" in output


def test_end_to_end_build_probe_mine_search_evidence_score_report(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """build-db → probe → mine → search → evidence → score → report 全链路应产出全部报告文件。"""
    root = tmp_path / "e2e"
    db_dir = root / "db"
    workdir = root / "out"
    run_dir = workdir / "S1"
    run_dir.mkdir(parents=True)
    inputs = {
        "arg": root / "arg.fasta",
        "tax_markers": root / "tax_markers.fasta",
        "domain_markers": root / "domain_markers.fasta",
        "mge": root / "mge.fasta",
        "mrg": root / "mrg.fasta",
    }
    sequences = {
        name: _random_sequence(index) for index, name in enumerate(inputs, start=1)
    }
    for name, path in inputs.items():
        path.write_text(f">marker\n{sequences[name]}\n", encoding="utf-8")
    taxonomy_map = root / "taxonomy.tsv"
    taxonomy_map.write_text("taxA\tAcidithiobacillus sp.\n", encoding="utf-8")
    reads = run_dir / "reads.fastq"
    reads.write_text(
        f"@c1\n{sequences['arg']}\n+\n{'I' * len(sequences['arg'])}\n",
        encoding="utf-8",
    )

    def fake_makeblastdb(runner: object, fasta: Path, output: Path, **kwargs: object) -> Path:
        prefix = Path(output)
        Path(f"{prefix}.nin").write_text("index", encoding="utf-8")
        return prefix

    subjects = {
        "arg": "bla|blaA1|ARG0001|env",
        "mge": "IS|IS1",
        "mrg": "efflux|e1",
        "taxonomy": "taxA|Acidithiobacillus sp.|chromosome",
        "domain": "Pfam|PF00001|ABC_transporter",
    }

    def fake_blast_run(command: list[str], **kwargs: object) -> subprocess.CompletedProcess[str]:
        database = Path(command[command.index("-db") + 1]).name
        output = Path(command[command.index("-out") + 1])
        output.write_text(
                f"c1\t{subjects[database]}\t95\t120\t0\t0\t1\t120\t10\t130\t1e-20\t100\n",

            encoding="utf-8",
        )
        return subprocess.CompletedProcess(command, 0, "", "")

    monkeypatch.setattr(blast, "run_makeblastdb", fake_makeblastdb)
    monkeypatch.setattr(blast.subprocess, "run", fake_blast_run)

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
                str(taxonomy_map),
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
    assert (
        cli.main(
            [
                "probe",
                "S1",
                "--workdir",
                str(workdir),
                "--input-fasta",
                str(reads),
                "--ref-db",
                str(inputs["arg"]),
            ]
        )
        == 0
    )
    assert (
        cli.main(
            [
                "mine",
                "S1",
                "--workdir",
                str(workdir),
                "--input-fasta",
                str(reads),
                "--probe",
                str(run_dir / "probe.tsv"),
            ]
        )
        == 0
    )
    contigs = run_dir / "queries.fasta"
    assert (
        cli.main(
            [
                "search",
                "S1",
                "--db",
                str(db_dir),
                "--workdir",
                str(workdir),
                "--contigs",
                str(contigs),
                "--taxonomy-map",
                str(taxonomy_map),
                "--domain-mode",
                "blastn",
            ]
        )
        == 0
    )
    assert (
        cli.main(
            [
                "evidence",
                "S1",
                "--db",
                str(db_dir),
                "--workdir",
                str(workdir),
                "--contigs",
                str(contigs),
            ]
        )
        == 0
    )
    validation_path = root / "validation.tsv"
    validation_path.write_text(
        "locus_id\ttrue_label\traw_score\nc1\ttrue\t0.8\n", encoding="utf-8"
    )
    assert (
        cli.main(
            [
                "score",
                "S1",
                "--workdir",
                str(workdir),
                "--validation-set",
                str(validation_path),
            ]
        )
        == 0
    )
    assert cli.main(["report", "S1", "--workdir", str(workdir)]) == 0

    assert (run_dir / "probe.tsv").is_file()
    assert (run_dir / "recruit.tsv").is_file()
    assert contigs.is_file()
    hits_dir = run_dir / "hits"
    for name in ("arg", "mge", "mrg", "tax", "domain"):
        assert (hits_dir / f"{name}_hits.tsv").is_file()
    assert (run_dir / "evidence" / "synteny_profile.tsv").is_file()
    score_dir = run_dir / "score"
    assert (score_dir / "features.json").is_file()
    assert (score_dir / "confidence.json").is_file()
    records = load_attribution_results(score_dir / "attribution_result.tsv")
    assert len(records) == 1
    assert records[0].contig_id == "c1"
    assert records[0].arg_family == "bla"
    assert records[0].arg_allele == "blaA1"

    confidence_doc = json.loads((score_dir / "confidence.json").read_text(encoding="utf-8"))
    assert confidence_doc["calibration"]["mode"] == "validation"
    assert confidence_doc["calibration"]["validation_count"] == 1
    assert "calibrated_confidence" in confidence_doc["calibrated_loci"][0]
    assert confidence_doc["calibrated_loci"][0]["confidence_tier"] == "high"

    report_dir = run_dir / "report"
    assert all(
        (report_dir / name).is_file()
        for name in ("result.json", "neighborhood.svg", "report.html")
    )
    result_doc = json.loads((report_dir / "result.json").read_text(encoding="utf-8"))
    assert result_doc["loci"][0]["score_fields"]["arg_family"] == "bla"
    assert result_doc["loci"][0]["score_fields"]["arg_allele"] == "blaA1"
    assert ET.parse(report_dir / "neighborhood.svg").getroot().tag.endswith("svg")
    assert "<style>" in (report_dir / "report.html").read_text(encoding="utf-8")
