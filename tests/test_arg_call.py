"""ARG 家族/等位判定与 score 字段往返测试。"""

from __future__ import annotations

from pathlib import Path

import pytest

from extarg.common.blast import AlignmentRow
from extarg.evidence import arg
from extarg.seeds.panel import SeedEntry
from extarg.score import attribution


def _row(
    subject: str,
    *,
    identity: float = 95.0,
    align_length: int = 60,
    evalue: float = 1e-20,
) -> AlignmentRow:
    """构造一条 blast tabular 语义的比对行。"""
    return AlignmentRow(
        query_id="c1",
        subject_id=subject,
        identity=identity,
        alignment_length=align_length,
        query_start=1,
        query_end=align_length,
        subject_start=10,
        subject_end=10 + align_length,
        evalue=evalue,
        bitscore=100.0,
    )


def _write_blast(path: Path, rows: list[AlignmentRow]) -> Path:
    """写出 12 列 blast tabular 文件。"""
    lines = []
    for row in rows:
        lines.append(
            "\t".join(
                (
                    row.query_id,
                    row.subject_id,
                    str(row.identity),
                    str(row.alignment_length),
                    "0",
                    "0",
                    str(row.query_start),
                    str(row.query_end),
                    str(row.subject_start),
                    str(row.subject_end),
                    str(row.evalue),
                    str(row.bitscore),
                )
            )
        )
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines), encoding="utf-8")
    return path


def _write_panel_fasta(path: Path, entries: list[SeedEntry]) -> Path:
    """按 family|allele|accession|source 写出面板 FASTA。"""
    lines = [
        f">{entry.family}|{entry.allele}|{entry.accession}|{entry.source}"
        for entry in entries
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def _entry(subject: str) -> SeedEntry:
    """按 family|allele|accession|source 构造面板条目。"""
    family, allele, accession, source = (subject.split("|") + [""] * 4)[:4]
    return SeedEntry(family=family, allele=allele, accession=accession, source=source)


def test_family_hit_from_blast_path_and_panel_fasta(tmp_path: Path) -> None:
    """比对路径与面板 FASTA 应产出家族/等位与判定依据。"""
    blast_path = _write_blast(tmp_path / "arg.tsv", [_row("bla|blaA1|ARG0001|env")])
    panel_path = _write_panel_fasta(
        tmp_path / "panel.fasta", [_entry("bla|blaA1|ARG0001|env")]
    )
    call = arg.call_arg_family(str(blast_path), str(panel_path))
    assert call.family == "bla"
    assert call.allele == "blaA1"
    assert call.basis == "family_allele_hit"
    assert call.identity == pytest.approx(0.95)
    assert call.coverage == pytest.approx(60 / 61)


def test_allele_best_is_selected_within_family(tmp_path: Path) -> None:
    """同一家族内应按 identity×coverage 选择最佳等位。"""
    panel = [
        _entry("bla|blaA1|ARG0001|env"),
        _entry("bla|blaA2|ARG0002|env"),
    ]
    call = arg.call_arg_family(
        [
            _row("bla|blaA1|ARG0001|env", identity=85.0),
            _row("bla|blaA2|ARG0002|env", identity=95.0),
        ],
        panel,
    )
    assert call.family == "bla"
    assert call.allele == "blaA2"
    assert call.identity == pytest.approx(0.95)


def test_cross_family_ambiguous_hit_returns_na() -> None:
    """跨家族得分接近时返回 NA 并标记歧义。"""
    call = arg.call_arg_family(
        [
            _row("bla|blaA1|ARG0001|env"),
            _row("tet|tetA|ARG0002|env"),
        ],
        [_entry("bla|blaA1|ARG0001|env"), _entry("tet|tetA|ARG0002|env")],
    )
    assert call.family == "NA"
    assert call.allele == "NA"
    assert call.basis == "cross_family_ambiguous"


def test_no_hit_returns_na(tmp_path: Path) -> None:
    """空比对文件应稳定返回 NA，不抛异常。"""
    blast_path = _write_blast(tmp_path / "empty.tsv", [])
    call = arg.call_arg_family(str(blast_path), [])
    assert call.family == "NA"
    assert call.allele == "NA"
    assert call.basis == "no_hit"


def test_panel_missing_allele_metadata_reports_family_only(tmp_path: Path) -> None:
    """面板只有家族元数据时降级为家族结论，等位写 NA。"""
    panel_path = tmp_path / "panel.tsv"
    panel_path.write_text(
        "accession\tfamily\tallele\tsource\nARG0001\tbla\t\tenv\n",
        encoding="utf-8",
    )
    call = arg.call_arg_family([_row("ARG0001")], str(panel_path))
    assert call.family == "bla"
    assert call.allele == "NA"
    assert call.basis == "family_only_allele_low_confidence"


def test_low_identity_hit_downgrades_to_na() -> None:
    """低 identity 命中应降级为 NA 并标记原因。"""
    call = arg.call_arg_family([_row("bla|blaA1|ARG0001|env", identity=50.0)], [])
    assert call.family == "NA"
    assert call.allele == "NA"
    assert call.basis == "low_identity"


def test_panel_thresholds_override_named_constants(tmp_path: Path) -> None:
    """面板阈值应优先于具名常量。"""
    panel_path = tmp_path / "panel.tsv"
    panel_path.write_text(
        "family\tallele\taccession\tsource\tmin_identity\tmin_coverage\t"
        "allele_min_identity\tallele_min_coverage\n"
        "bla\tblaA1\tARG0001\tenv\t0.50\t0.50\t0.50\t0.50\n",
        encoding="utf-8",
    )
    call = arg.call_arg_family(
        [_row("bla|blaA1|ARG0001|env", identity=55.0)], str(panel_path)
    )
    assert call.family == "bla"
    assert call.allele == "blaA1"


def test_call_arg_family_round_trips_to_score_fields(tmp_path: Path) -> None:
    """比对行 → ArgCall → attribution_result.tsv 应保留家族与等位字段。"""
    call = arg.call_arg_family([_row("bla|blaA1|ARG0001|env")], [])
    record = attribution.AttributionRecord(
        contig_id="c1",
        arg_family=call.family,
        arg_allele=call.allele,
    )
    output = tmp_path / "attribution_result.tsv"
    attribution.write_attribution_results([record], output)
    loaded = attribution.load_attribution_results(output)
    assert loaded[0].arg_family == "bla"
    assert loaded[0].arg_allele == "blaA1"
