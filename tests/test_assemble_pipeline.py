import json

import pytest

from extarg import cli, pipeline
from extarg.common import journal

_PROBE_HEADER = (
    "probe_id\tseq\tk\tsource_ref\tposition\tstrand\tgc_content\tmelting_temp\t"
    "ref_id\thit_count\tunique\tcoverage_span\troute\n"
)


def _write_probe(path, seq="AAAB", k=4, source="r1", position=2):
    probe_id = f"{source}:{position}:+"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        _PROBE_HEADER
        + f"{probe_id}\t{seq}\t{k}\t{source}\t{position}\t+\t0\t0\t{source}\t1\ttrue\t1\tdirect\n",
        encoding="utf-8",
    )
    return probe_id


def _write_probes(path, entries):
    lines = [_PROBE_HEADER.rstrip("\n")]
    for source, position, seq in entries:
        probe_id = f"{source}:{position}:+"
        lines.append(
            f"{probe_id}\t{seq}\t{len(seq)}\t{source}\t{position}\t+\t0\t0\t"
            f"{source}\t1\ttrue\t1\tdirect"
        )
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _params(tmp_path, **overrides):
    run_dir = tmp_path / "S1"
    run_dir.mkdir(parents=True, exist_ok=True)
    params = {
        "run_dir": run_dir,
        "journal": run_dir / "journal.tsv",
    }
    params.update(overrides)
    return params


def test_assemble_entry_writes_contigs_and_report(tmp_path):
    reads = tmp_path / "reads.fa"
    reads.write_text(">r1\nTAAABCD\n", encoding="utf-8")
    run_dir = tmp_path / "S1"
    probe = run_dir / "probe.tsv"
    probe_id = _write_probe(probe)
    params = _params(
        tmp_path,
        input_fasta=reads,
        queries=reads,
        probe=probe,
        kmer_size=4,
        min_coverage=1,
        neighborhood_size=10,
    )

    assert pipeline.dispatch_step("assemble", params) == "executed"
    contigs = run_dir / "contigs.fasta"
    report = run_dir / "assembly_report.json"
    assert contigs.is_file()
    assert f">{probe_id} seed_start=1 seed_end=5 flank_len=10" in contigs.read_text(
        encoding="utf-8"
    )
    assert "TAAABCD" in contigs.read_text(encoding="utf-8")
    payload = json.loads(report.read_text(encoding="utf-8"))
    assert payload["contig_count"] == 1
    assert payload["seed_success"] == 1
    assert payload["seed_failed"] == 0
    assert payload["incomplete"] is True
    assert journal.last_status(str(params["journal"]), "assemble") == journal.COMPLETED


def _write_fasta(path, records):
    path.write_text(
        "".join(f">{name}\n{seq}\n" for name, seq in records),
        encoding="utf-8",
    )


def test_assemble_uses_neighborhood_expansion(tmp_path):
    run_dir = tmp_path / "S1"
    seed = tmp_path / "queries.fa"
    source = tmp_path / "reads.fa"
    _write_fasta(seed, [("seed", "TTACGTTGCA")])
    _write_fasta(source, [("seed", "TTACGTTGCA"), ("neighbor", "TGCAGGGGCC")])
    probe = run_dir / "probe.tsv"
    _write_probe(probe, seq="ACGTT", k=4, source="seed", position=2)
    params = _params(
        tmp_path,
        queries=seed,
        r1=source,
        probe=probe,
        kmer_size=4,
        min_coverage=1,
        neighborhood_size=20,
        neighbor_radius=1,
        neighbor_k=4,
        neighbor_flank=4,
        neighbor_min_support=1,
    )

    assert pipeline.dispatch_step("assemble", params) == "executed"
    neighborhood = run_dir / "neighborhood_reads.fasta"
    assert neighborhood.is_file()
    text = neighborhood.read_text(encoding="utf-8")
    assert ">seed" in text
    assert ">neighbor" in text
    assert params["neighbor_reads"] == str(neighborhood)


def test_assemble_entry_is_idempotent_and_reusable(tmp_path):
    reads = tmp_path / "reads.fa"
    reads.write_text(">r1\nTAAABCD\n", encoding="utf-8")
    run_dir = tmp_path / "S1"
    probe = run_dir / "probe.tsv"
    _write_probe(probe)
    params = _params(
        tmp_path,
        input_fasta=reads,
        queries=reads,
        probe=probe,
        kmer_size=4,
        min_coverage=1,
        neighborhood_size=10,
    )

    assert pipeline.dispatch_step("assemble", params) == "executed"
    original = (run_dir / "contigs.fasta").read_text(encoding="utf-8")
    assert pipeline.dispatch_step("assemble", params) == "skipped"
    params["overwrite_assemble"] = True
    assert pipeline.dispatch_step("assemble", params, force=True) == "executed"
    assert (run_dir / "contigs.fasta").read_text(encoding="utf-8") == original


def test_assemble_threads_match_serial_output(tmp_path):
    reads = tmp_path / "reads.fa"
    reads.write_text(">r1\nTAAACGTTGCAAGGCTA\n", encoding="utf-8")
    entries = [("r1", 1, "AAAC"), ("r1", 5, "GTTG"), ("r1", 9, "CAAG")]

    serial_dir = tmp_path / "serial" / "S1"
    serial_probe = serial_dir / "probe.tsv"
    _write_probes(serial_probe, entries)
    serial_params = _params(
        tmp_path / "serial",
        input_fasta=reads,
        queries=reads,
        probe=serial_probe,
        kmer_size=4,
        min_coverage=1,
        neighborhood_size=10,
        threads=1,
    )

    parallel_dir = tmp_path / "parallel" / "S1"
    parallel_probe = parallel_dir / "probe.tsv"
    _write_probes(parallel_probe, entries)
    parallel_params = _params(
        tmp_path / "parallel",
        input_fasta=reads,
        queries=reads,
        probe=parallel_probe,
        kmer_size=4,
        min_coverage=1,
        neighborhood_size=10,
        threads=2,
    )

    assert pipeline.dispatch_step("assemble", serial_params) == "executed"
    assert pipeline.dispatch_step("assemble", parallel_params) == "executed"
    assert (serial_dir / "contigs.fasta").read_text(
        encoding="utf-8"
    ) == (parallel_dir / "contigs.fasta").read_text(encoding="utf-8")
    assert (serial_dir / "assembly_report.json").read_text(
        encoding="utf-8"
    ) == (parallel_dir / "assembly_report.json").read_text(encoding="utf-8")


def test_run_workflow_combines_assembled_contigs_for_search(
    tmp_path, monkeypatch
):
    run_dir = tmp_path / "S1"
    run_dir.mkdir(parents=True, exist_ok=True)
    reads = tmp_path / "reads.fa"
    reads.write_text(">r1\nTAAABCD\n", encoding="utf-8")
    contigs = run_dir / "contigs.fasta"
    contigs.write_text(">c1 seed_start=1 seed_end=4 flank_len=2\nTAAAB\n", encoding="utf-8")
    params = _params(
        tmp_path,
        queries=reads,
        assembled_contigs=contigs,
        run_dir=run_dir,
    )
    calls = []
    for step in pipeline.STEP_ORDER:
        monkeypatch.setitem(
            pipeline._STEP_HANDLERS,
            step,
            lambda received, name=step: calls.append(name),
        )

    pipeline.run_workflow(params, resume=False)
    combined = run_dir / "search_queries.fasta"
    assert "assemble" in calls
    assert params["contigs"] == str(combined)
    assert ">r1" in combined.read_text(encoding="utf-8")
    assert ">c1" in combined.read_text(encoding="utf-8")


def test_run_workflow_no_assemble_keeps_original_query(tmp_path, monkeypatch):
    run_dir = tmp_path / "S1"
    run_dir.mkdir(parents=True, exist_ok=True)
    reads = tmp_path / "reads.fa"
    reads.write_text(">r1\nTAAABCD\n", encoding="utf-8")
    params = _params(tmp_path, queries=reads, run_dir=run_dir, no_assemble=True)
    calls = []
    for step in pipeline.STEP_ORDER:
        monkeypatch.setitem(
            pipeline._STEP_HANDLERS,
            step,
            lambda received, name=step: calls.append(name),
        )

    pipeline.run_workflow(params, resume=False)
    assert "assemble" not in calls
    assert params["contigs"] == str(run_dir / "queries.fasta")
    assert not (run_dir / "search_queries.fasta").exists()


def test_assemble_cli_help_mentions_artifacts(capsys):
    with pytest.raises(SystemExit) as exc:
        cli.build_parser().parse_args(["assemble", "--help"])
    assert exc.value.code == 0
    output = capsys.readouterr().out
    assert "--run-dir" in output
    assert "--kmer-size" in output
    assert "contigs.fasta" in output
