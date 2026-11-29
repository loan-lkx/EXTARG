"""fastx 模块的解析、配对、质控与统计测试（数据全部内嵌为字符串）。"""

from __future__ import annotations

import gzip
from pathlib import Path

import pytest

from extarg.common.fastx import FastxRecord, fastx_stats, read_fastx, read_paired

NO_QC = {"min_len": 0, "max_n_ratio": 1.0, "trim_q": 0}


def _write(path: Path, text: str) -> str:
    """把内嵌字符串写入临时文件并返回路径。"""
    path.write_text(text, encoding="utf-8")
    return str(path)


def test_read_fasta(tmp_path: Path) -> None:
    """FASTA 支持多行序列与描述行，qual 为 None。"""
    path = _write(
        tmp_path / "tiny.fasta",
        ">seq1 description here\nacgtnACGTN\n>seq2\nGGGG\n",
    )
    records = list(read_fastx(path, **NO_QC))
    assert len(records) == 2
    assert records[0].id == "seq1"
    assert records[0].raw_id == ">seq1 description here"
    assert records[0].seq == "ACGTNACGTN"
    assert records[0].qual is None
    assert records[1].id == "seq2"
    assert records[1].seq == "GGGG"


def test_read_fastq(tmp_path: Path) -> None:
    """FASTQ 解析出 Phred+33 质量值，ID 去掉空格后的描述。"""
    path = _write(
        tmp_path / "tiny.fastq",
        "@r1/1 extra\nACGTN\n+\nIIII!\n@r2/1\ngggg\n+\nIIII\n",
    )
    records = list(read_fastx(path, **NO_QC))
    assert len(records) == 2
    assert records[0].id == "r1/1"
    assert records[0].raw_id == "@r1/1 extra"
    assert records[0].seq == "ACGTN"
    assert records[0].qual == [40, 40, 40, 40, 0]
    assert records[1].id == "r2/1"
    assert records[1].qual == [40, 40, 40, 40]


def test_read_gz(tmp_path: Path) -> None:
    """扩展名为 .gz 时用 gzip 读取，内容与未压缩文件一致。"""
    payload = gzip.compress(b"@g1\nACGT\n+\nIIII\n")
    path = tmp_path / "tiny.fastq.gz"
    path.write_bytes(payload)
    records = list(read_fastx(str(path), **NO_QC))
    assert len(records) == 1
    assert records[0].id == "g1"
    assert records[0].seq == "ACGT"
    assert records[0].qual == [40, 40, 40, 40]


def test_paired_mismatch(tmp_path: Path) -> None:
    """双端 ID 不一致时抛出带行号与两个 ID 的 ValueError。"""
    r1 = _write(tmp_path / "S1_R1.fastq", "@a\nACGT\n+\nIIII\n")
    r2 = _write(tmp_path / "S1_R2.fastq", "@b\nACGT\n+\nIIII\n")
    with pytest.raises(ValueError, match="R1 line 1: 'a' != R2 line 1: 'b'"):
        list(read_paired(r1, r2, **NO_QC))


def test_paired_pair_dropped_when_one_end_fails_qc(tmp_path: Path) -> None:
    """任一端质控失败时整对丢弃，保留下来的配对仍保持 ID 对齐。"""
    good_r1 = "A" * 60
    low_tail_r2 = "A" * 52
    r1 = _write(
        tmp_path / "drop_R1.fastq",
        f"@p1\n{good_r1}\n+\n{'I' * 60}\n"
        f"@p2\n{low_tail_r2}\n+\n{'I' * 42}{'+' * 10}\n",
    )
    r2 = _write(
        tmp_path / "drop_R2.fastq",
        f"@p1\n{'C' * 60}\n+\n{'I' * 60}\n"
        f"@p2\n{'G' * 60}\n+\n{'I' * 60}\n",
    )
    pairs = list(read_paired(r1, r2))
    assert len(pairs) == 1
    assert pairs[0][0].id == "p1"
    assert pairs[0][1].id == "p1"


def test_qc_filter(tmp_path: Path) -> None:
    """短序列、高 N 比例与修剪后过短的尾部低质量记录均被过滤。"""
    good = "A" * 60
    high_n = "N" * 60
    low_tail = "A" * 52
    text = (
        f"@good\n{good}\n+\n{'I' * 60}\n"
        f"@short\nAAAAAAAAAA\n+\n{'I' * 10}\n"
        f"@highn\n{high_n}\n+\n{'I' * 60}\n"
        f"@lowtail\n{low_tail}\n+\n{'I' * 42}{'+' * 10}\n"
    )
    path = _write(tmp_path / "qc.fastq", text)
    records = list(read_fastx(path))
    assert [record.id for record in records] == ["good"]
    assert records[0].seq == good


def test_stats() -> None:
    """统计量按手工计算值核对，FASTA 的 q20_ratio 为 None。"""
    records = [
        FastxRecord("a", "ACGTACGTNN", [40, 40, 40, 40, 20, 20, 10, 10, 0, 0], "@a"),
        FastxRecord("b", "GGCC", [40, 40, 40, 40], "@b"),
    ]
    stats = fastx_stats(records)
    assert stats["count"] == 2
    assert stats["total_bases"] == 14
    assert stats["mean_len"] == pytest.approx(7.0)
    assert stats["gc_ratio"] == pytest.approx(8 / 14)
    assert stats["q20_ratio"] == pytest.approx(10 / 14)

    fasta_stats = fastx_stats([FastxRecord("c", "ACGT", None, ">c")])
    assert fasta_stats["q20_ratio"] is None
