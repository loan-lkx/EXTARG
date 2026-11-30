"""辅助耐药相关基因（MRG）证据识别与序列画像。"""

from __future__ import annotations

import enum
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List

from extarg.assemble.contigs import LocalContig
from extarg.common.blast import AlignmentRow, BlastRunner, run_blastn, run_blastx
from extarg.common.fastx import read_fastx
from extarg.evidence import io_utils
from extarg.evidence.abundance import RepliconAbundance

_MRGHIT_FIELDS = (
    "contig_id",
    "mrg_type",
    "mrg_name",
    "start",
    "end",
    "strand",
    "identity",
    "coverage",
)


class MRGType(enum.Enum):
    """MRG 类型枚举。"""

    EFFLUX = "efflux"
    PORIN = "porin"
    REGULATOR = "regulator"
    MODIFIER = "modifier"
    OTHER = "other"


@dataclass
class MRGHit:
    """单次 MRG 比对命中。"""

    contig_id: str
    mrg_type: MRGType
    mrg_name: str
    start: int
    end: int
    strand: str
    identity: float
    coverage: float

    @property
    def length(self) -> int:
        """返回命中长度。"""
        return self.end - self.start

    @property
    def is_reliable(self) -> bool:
        """可靠命中：identity >= 0.7 且 coverage >= 0.6。"""
        return self.identity >= 0.7 and self.coverage >= 0.6


@dataclass
class MRGProfile:
    """单个 contig 的 MRG 证据画像。"""

    contig_id: str
    hits: List[MRGHit]
    mrg_types_found: set[MRGType]
    total_mrg_length: int
    mrg_fraction: float

    @property
    def has_mrg(self) -> bool:
        """返回是否存在 MRG 命中。"""
        return len(self.hits) > 0

    @property
    def is_mrg_rich(self) -> bool:
        """MRG 富集：mrg_fraction >= 0.2。"""
        return self.mrg_fraction >= 0.2

    @property
    def type_diversity(self) -> int:
        """MRG 类型多样性。"""
        return len(self.mrg_types_found)


def filter_mrg_hits(
    hits: List[MRGHit],
    min_identity: float = 0.6,
    min_coverage: float = 0.5,
) -> List[MRGHit]:
    """按阈值过滤 MRG 命中，返回通过过滤的命中列表；只读输入。"""
    return [
        hit
        for hit in hits
        if hit.identity >= min_identity and hit.coverage >= min_coverage
    ]


def build_mrg_profiles(
    contigs: List[LocalContig],
    all_hits: Dict[str, List[MRGHit]],
) -> List[MRGProfile]:
    """对一组 contig 批量构建 MRG 画像。

    过滤命中后汇总类型与命中总长，按 contig 全长计算占比并钳位到
    ``[0, 1]``；缺失命中返回空画像；结果按 contig_id 字典序排列。
    """
    profiles: List[MRGProfile] = []
    for contig in sorted(contigs, key=lambda item: item.contig_id):
        hits = filter_mrg_hits(list(all_hits.get(contig.contig_id, [])))
        mrg_types_found = {hit.mrg_type for hit in hits}
        total_mrg_length = sum(hit.length for hit in hits)
        contig_length = len(contig.seq)
        fraction = (
            0.0
            if contig_length == 0
            else min(1.0, max(0.0, total_mrg_length / contig_length))
        )
        profiles.append(
            MRGProfile(
                contig_id=contig.contig_id,
                hits=hits,
                mrg_types_found=mrg_types_found,
                total_mrg_length=total_mrg_length,
                mrg_fraction=float(fraction),
            )
        )
    return profiles


def iter_mrg_hits(path: str | Path):
    """惰性读取 MRG 命中 TSV。"""
    for row in io_utils.iter_records(path, _MRGHIT_FIELDS):
        yield MRGHit(
            contig_id=io_utils.parse_str(row["contig_id"], "contig_id"),
            mrg_type=io_utils.parse_enum(row["mrg_type"], "mrg_type", MRGType),
            mrg_name=io_utils.parse_str(row["mrg_name"], "mrg_name"),
            start=io_utils.parse_int(row["start"], "start"),
            end=io_utils.parse_int(row["end"], "end"),
            strand=io_utils.parse_str(row["strand"], "strand"),
            identity=io_utils.parse_float(row["identity"], "identity"),
            coverage=io_utils.parse_float(row["coverage"], "coverage"),
        )


def load_mrg_hits(path: str | Path) -> List[MRGHit]:
    """读取 MRG 命中 TSV；文件不存在时返回空列表。"""
    return list(iter_mrg_hits(path))


def write_mrg_hits(hits: List[MRGHit], path: str | Path) -> None:
    """写出 MRG 命中 TSV；枚举字段以 value 序列化。"""
    io_utils.write_records(
        path,
        _MRGHIT_FIELDS,
        [
            {
                "contig_id": hit.contig_id,
                "mrg_type": hit.mrg_type,
                "mrg_name": hit.mrg_name,
                "start": hit.start,
                "end": hit.end,
                "strand": hit.strand,
                "identity": hit.identity,
                "coverage": hit.coverage,
            }
            for hit in hits
        ],
    )


def _load_query_contigs(path: str | Path) -> List[LocalContig]:
    """从 contigs.fasta 加载检索用 LocalContig。"""
    contigs: List[LocalContig] = []
    for record in read_fastx(str(path), min_len=1, max_n_ratio=1.0, trim_q=0):
        contigs.append(
            LocalContig(
                contig_id=record.id,
                seq=record.seq,
                seed_start=0,
                seed_end=len(record.seq),
                flank_left="",
                flank_right="",
                flank_len=0,
            )
        )
    return contigs


def _infer_mrg_type(subject_id: str) -> MRGType:
    """按 subject 标识推断 MRG 类型，无法识别时返回 OTHER。"""
    parts = subject_id.split("|")
    if parts:
        token = parts[0].strip().upper()
        for member in MRGType:
            if token in (member.value.upper(), member.name.upper()):
                return member
    normalized = subject_id.upper()
    for member in MRGType:
        if member is MRGType.OTHER:
            continue
        if member.value.upper() in normalized or member.name.upper() in normalized:
            return member
    return MRGType.OTHER


def _hits_from_rows(
    contigs: List[LocalContig],
    rows: List[AlignmentRow],
    *,
    translated: bool = False,
) -> List[MRGHit]:
    """把比对行转换为 MRGHit 列表。"""
    lengths = {contig.contig_id: max(1, len(contig.seq)) for contig in contigs}
    hits: List[MRGHit] = []
    for row in rows:
        start, end = sorted((row.query_start, row.query_end))
        identity = row.identity / 100.0 if row.identity > 1.0 else row.identity
        query_length = lengths.get(row.query_id, max(1, end - start + 1))
        reverse = (
            row.query_start > row.query_end if translated else row.subject_start > row.subject_end
        )
        hits.append(
            MRGHit(
                contig_id=row.query_id,
                mrg_type=_infer_mrg_type(row.subject_id),
                mrg_name=row.subject_id.split("|")[-1] or row.subject_id,
                start=start,
                end=end,
                strand="-" if reverse else "+",
                identity=float(identity),
                coverage=min(1.0, (end - start + 1) / query_length),
            )
        )
    return hits


__all__ = [
    "MRGType",
    "MRGHit",
    "MRGProfile",
    "RepliconAbundance",
    "filter_mrg_hits",
    "build_mrg_profiles",
    "iter_mrg_hits",
    "load_mrg_hits",
    "write_mrg_hits",
    "search_mrg_panel",
    "MrgSegment",
    "search_mrg_panel",
    "write_mrg_table",
]


# Legacy stubs retained for compatibility with existing modules.


@dataclass(frozen=True)
class MrgSegment:
    """旧接口中的金属抗性共选择片段；新 MRGType 指辅助耐药基因。"""

    segment_id: str
    mrg_family: str
    start: int
    end: int
    strand: str
    bitscore: float


def search_mrg_panel(
    query: str | Path | LocalContig,
    database: str | Path | list[AlignmentRow] | None = None,
    *,
    runner: BlastRunner | None = None,
    threads: int = 1,
    evalue: float = 1e-5,
    output: str | Path | None = None,
    journal_path: str | Path | None = None,
    step: str = "search",
    blastn: str | Path | None = None,
    blastx: str | Path | None = None,
    mrg_mode: str = "blastn",
) -> List[MRGHit]:
    """按 mrg_mode 调用 blastn 或 blastx 检索 MRG 面板。

    兼容旧调用 ``search_mrg_panel(contig, rows)``：传入 LocalContig 与
    AlignmentRow 列表时不执行命令，只做对象转换。
    """
    if mrg_mode not in ("blastn", "blastx"):
        raise ValueError(f"不支持的 mrg_mode：{mrg_mode!r}")
    translated = mrg_mode == "blastx"
    if isinstance(query, LocalContig):
        if not isinstance(database, list):
            raise TypeError("LocalContig 调用需同时提供 list[AlignmentRow]")
        return _hits_from_rows([query], database, translated=translated)
    if database is None or isinstance(database, list):
        raise TypeError("路径调用需提供数据库路径")
    effective_runner = runner or BlastRunner(
        blastn=Path(blastn) if blastn is not None else None,
        blastx=Path(blastx) if blastx is not None else None,
        threads=threads,
    )
    contigs = _load_query_contigs(query)
    destination = Path(output) if output is not None else None
    common = {
        "threads": threads,
        "evalue": evalue,
        "journal_path": str(journal_path) if journal_path is not None else None,
        "step": step,
    }
    if translated:
        rows = run_blastx(
            effective_runner,
            Path(query),
            Path(database),
            destination,
            **common,
        )
    else:
        rows = run_blastn(
            effective_runner,
            Path(query),
            Path(database),
            destination,
            **common,
        )
    return _hits_from_rows(contigs, rows, translated=translated)


def write_mrg_table(path: Path, segments: list[MrgSegment]) -> None:
    """输出 MRG 明细表；骨架阶段不实现。"""
    raise NotImplementedError("write_mrg_table 将在 P1 阶段实现")
