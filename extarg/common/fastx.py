"""FASTA/FASTQ（含 .gz）惰性读取、双端严格配对与基础质控。

格式由文件扩展名判定，不依赖 magic number；读取过程全部使用生成器，
内存占用与文件大小无关。质控在读取器内部完成：先判长度与 N 比例，
再对 FASTQ 尾部低质量碱基做连续修剪，修剪后不足 min_len 的记录同样丢弃。
双端模式下任一端被丢弃即整对丢弃，避免两端错位配对。
"""

from __future__ import annotations

import gzip
from collections.abc import Iterable, Iterator
from dataclasses import dataclass
from pathlib import Path

FASTA_SUFFIXES = (".fasta", ".fa")
FASTQ_SUFFIXES = (".fastq", ".fq")

_MIN_PHRED_OFFSET = 33


@dataclass(frozen=True)
class FastxRecord:
    """一条解析后的 FASTA/FASTQ 记录。"""

    id: str
    seq: str
    qual: list[int] | None
    raw_id: str


@dataclass(frozen=True)
class ReadFiles:
    """一对测序文件的路径；保留给其他模块的类型签名使用。"""

    r1: Path
    r2: Path | None = None


@dataclass(frozen=True)
class SequenceRecord:
    """旧签名使用的简化记录类型；保留以免破坏其他模块的导入。"""

    identifier: str
    sequence: str
    quality: str | None = None


def _detect_format(path: str) -> str:
    """按扩展名判定 fasta / fastq，.gz 后缀先剥离。"""
    lowered = path.lower()
    base = lowered[:-3] if lowered.endswith(".gz") else lowered
    if base.endswith(FASTA_SUFFIXES):
        return "fasta"
    if base.endswith(FASTQ_SUFFIXES):
        return "fastq"
    raise ValueError(f"不支持的 FASTA/FASTQ 扩展名：{path}")


def _open_text(path: str):
    """按 .gz 后缀选择 gzip 或普通文本模式打开。"""
    if path.lower().endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8")
    return open(path, "r", encoding="utf-8")


def _parse_id(raw_id: str, marker: str) -> str:
    """从完整 ID 行取出标记后、空格前的读段标识。"""
    body = raw_id[1:] if raw_id.startswith(marker) else raw_id
    fields = body.split(maxsplit=1)
    return fields[0] if fields else ""


def _iter_fasta_with_line(path: str) -> Iterator[tuple[FastxRecord, int]]:
    """流式解析 FASTA，同时给出头部所在物理行号。"""
    current_id: str | None = None
    current_raw = ""
    current_line = 0
    pieces: list[str] = []
    with _open_text(path) as handle:
        for line_no, line in enumerate(handle, 1):
            stripped = line.strip()
            if not stripped:
                continue
            if stripped.startswith(">"):
                if current_id is not None:
                    yield (
                        FastxRecord(
                            id=current_id,
                            seq="".join(pieces).upper(),
                            qual=None,
                            raw_id=current_raw,
                        ),
                        current_line,
                    )
                current_raw = stripped
                current_id = _parse_id(stripped, ">")
                current_line = line_no
                pieces = []
            else:
                if current_id is None:
                    raise ValueError(f"FASTA 第 {line_no} 行位于首个头部之前")
                pieces.append("".join(stripped.split()))
    if current_id is not None:
        yield (
            FastxRecord(
                id=current_id,
                seq="".join(pieces).upper(),
                qual=None,
                raw_id=current_raw,
            ),
            current_line,
        )


def _iter_fastq_with_line(path: str) -> Iterator[tuple[FastxRecord, int]]:
    """按四行一组流式解析 FASTQ，Phred 采用 +33 偏移。"""
    with _open_text(path) as handle:
        lines = enumerate(handle, 1)
        while True:
            try:
                header_no, header = next(lines)
            except StopIteration:
                return
            if not header.strip():
                continue
            try:
                seq_no, seq_line = next(lines)
                plus_no, plus_line = next(lines)
                qual_no, qual_line = next(lines)
            except StopIteration:
                raise ValueError(f"FASTQ 记录不完整：起始于第 {header_no} 行") from None
            raw_id = header.rstrip("\r\n")
            if not raw_id.startswith("@"):
                raise ValueError(f"FASTQ 第 {header_no} 行不是 @ 开头的 ID 行")
            if not plus_line.startswith("+"):
                raise ValueError(f"FASTQ 第 {plus_no} 行不是 + 分隔行")
            seq = "".join(seq_line.split()).upper()
            qual_text = qual_line.rstrip("\r\n")
            if len(qual_text) != len(seq):
                raise ValueError(
                    f"FASTQ 第 {seq_no}/{qual_no} 行序列与质量长度不一致"
                )
            yield (
                FastxRecord(
                    id=_parse_id(raw_id, "@"),
                    seq=seq,
                    qual=[ord(char) - _MIN_PHRED_OFFSET for char in qual_text],
                    raw_id=raw_id,
                ),
                header_no,
            )


def _iter_with_line(path: str) -> Iterator[tuple[FastxRecord, int]]:
    """按扩展名分派到对应解析器。"""
    if _detect_format(path) == "fasta":
        return _iter_fasta_with_line(path)
    return _iter_fastq_with_line(path)


def _apply_qc(
    record: FastxRecord,
    min_len: int,
    max_n_ratio: float,
    trim_q: int,
) -> FastxRecord | None:
    """执行长度、N 比例与尾部低质量修剪；不合格返回 None。"""
    if len(record.seq) < min_len:
        return None
    if record.seq and record.seq.count("N") / len(record.seq) > max_n_ratio:
        return None
    qual = record.qual
    if qual is None or trim_q <= 0:
        return record
    end = len(qual)
    while end > 0 and qual[end - 1] < trim_q:
        end -= 1
    if end == len(qual):
        return record
    seq = record.seq[:end]
    if len(seq) < min_len:
        return None
    return FastxRecord(id=record.id, seq=seq, qual=qual[:end], raw_id=record.raw_id)


def read_fastx(
    path: str,
    *,
    min_len: int = 50,
    max_n_ratio: float = 0.05,
    trim_q: int = 20,
) -> Iterator[FastxRecord]:
    """惰性读取单端 FASTA/FASTQ，并在迭代中完成质控过滤。"""
    for record, _ in _iter_with_line(path):
        filtered = _apply_qc(record, min_len, max_n_ratio, trim_q)
        if filtered is not None:
            yield filtered


def read_paired(
    r1_path: str,
    r2_path: str,
    *,
    min_len: int = 50,
    max_n_ratio: float = 0.05,
    trim_q: int = 20,
) -> Iterator[tuple[FastxRecord, FastxRecord]]:
    """严格同步读取双端文件；ID 不匹配抛 ValueError，任一端被质控丢弃则整对跳过。"""
    r1_records = _iter_with_line(r1_path)
    r2_records = _iter_with_line(r2_path)
    while True:
        r1_item = next(r1_records, None)
        r2_item = next(r2_records, None)
        if r1_item is None and r2_item is None:
            return
        if r1_item is None:
            raise ValueError(f"R1/R2 记录数不一致：R2 第 {r2_item[1]} 行无对应 R1 记录")
        if r2_item is None:
            raise ValueError(f"R1/R2 记录数不一致：R1 第 {r1_item[1]} 行无对应 R2 记录")
        r1, r1_line = r1_item
        r2, r2_line = r2_item
        if r1.id != r2.id:
            raise ValueError(
                f"R1 line {r1_line}: '{r1.id}' != R2 line {r2_line}: '{r2.id}'"
            )
        filtered_r1 = _apply_qc(r1, min_len, max_n_ratio, trim_q)
        filtered_r2 = _apply_qc(r2, min_len, max_n_ratio, trim_q)
        if filtered_r1 is None or filtered_r2 is None:
            continue
        yield filtered_r1, filtered_r2


def fastx_stats(records: Iterable[FastxRecord]) -> dict[str, int | float | None]:
    """统计条数、碱基总数、平均长度、GC 比例与 FASTQ 的 Q20 比例。"""
    count = 0
    total_bases = 0
    gc_bases = 0
    q20_bases = 0
    qual_bases = 0
    for record in records:
        count += 1
        total_bases += len(record.seq)
        gc_bases += record.seq.count("G") + record.seq.count("C")
        if record.qual is not None:
            qual_bases += len(record.qual)
            q20_bases += sum(1 for value in record.qual if value >= 20)
    mean_len = total_bases / count if count else 0.0
    gc_ratio = gc_bases / total_bases if total_bases else 0.0
    q20_ratio = q20_bases / qual_bases if qual_bases else None
    return {
        "count": count,
        "total_bases": total_bases,
        "mean_len": mean_len,
        "gc_ratio": gc_ratio,
        "q20_ratio": q20_ratio,
    }
