"""移动遗传元件（MGE）证据识别与区域画像。"""

from __future__ import annotations

import enum
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List

from extarg.assemble.contigs import LocalContig
from extarg.common.blast import AlignmentRow, BlastRunner, run_blastn
from extarg.common.fastx import read_fastx
from extarg.evidence import io_utils
from extarg.evidence.abundance import RepliconAbundance

_MGEHIT_FIELDS = (
    "contig_id",
    "mge_type",
    "mge_name",
    "start",
    "end",
    "strand",
    "identity",
    "coverage",
)


class MGEType(enum.Enum):
    """MGE 类型枚举。"""

    IS = "IS"
    INTEGRASE = "integrase"
    TRANSPOSASE = "transposase"
    CONJUGATION = "conjugation"


@dataclass
class MGEHit:
    """单次 MGE 比对命中。"""

    contig_id: str
    mge_type: MGEType
    mge_name: str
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
class MGERegion:
    """连续 MGE 证据区域（相邻命中合并）。"""

    contig_id: str
    start: int
    end: int
    mge_types: set[MGEType]
    hit_count: int

    @property
    def length(self) -> int:
        """返回区域长度。"""
        return self.end - self.start

    @property
    def is_complex(self) -> bool:
        """复杂 MGE 区域：包含 >= 2 种不同类型的 MGE。"""
        return len(self.mge_types) >= 2


@dataclass
class MGEProfile:
    """单个 contig 的 MGE 证据画像。"""

    contig_id: str
    hits: List[MGEHit]
    regions: List[MGERegion]
    total_mge_length: int
    mge_fraction: float

    @property
    def has_mge(self) -> bool:
        """返回是否存在 MGE 命中。"""
        return len(self.hits) > 0

    @property
    def is_mobile_rich(self) -> bool:
        """MGE 富集：mge_fraction >= 0.3。"""
        return self.mge_fraction >= 0.3


def filter_mge_hits(
    hits: List[MGEHit],
    min_identity: float = 0.6,
    min_coverage: float = 0.5,
) -> List[MGEHit]:
    """按阈值过滤 MGE 命中，返回通过过滤的命中列表；只读输入。"""
    return [
        hit
        for hit in hits
        if hit.identity >= min_identity and hit.coverage >= min_coverage
    ]


def merge_adjacent_hits(
    hits: List[MGEHit],
    gap_threshold: int = 50,
) -> List[MGERegion]:
    """将同一 contig 上相邻的 MGE 命中合并为连续区域。

    按 start 升序排序；仅同一条 contig 内合并；相邻命中间距不超过
    ``gap_threshold`` 时并入同一区域，区域类型为所有命中类型的并集。
    """
    by_contig: Dict[str, List[MGEHit]] = {}
    for hit in hits:
        by_contig.setdefault(hit.contig_id, []).append(hit)

    regions: List[MGERegion] = []
    for contig_id in sorted(by_contig):
        contig_hits = sorted(by_contig[contig_id], key=lambda hit: hit.start)
        region_start = contig_hits[0].start
        region_end = contig_hits[0].end
        mge_types = {contig_hits[0].mge_type}
        hit_count = 1

        for hit in contig_hits[1:]:
            if hit.start - region_end <= gap_threshold:
                region_end = max(region_end, hit.end)
                mge_types.add(hit.mge_type)
                hit_count += 1
            else:
                regions.append(
                    MGERegion(
                        contig_id=contig_id,
                        start=region_start,
                        end=region_end,
                        mge_types=mge_types,
                        hit_count=hit_count,
                    )
                )
                region_start = hit.start
                region_end = hit.end
                mge_types = {hit.mge_type}
                hit_count = 1

        regions.append(
            MGERegion(
                contig_id=contig_id,
                start=region_start,
                end=region_end,
                mge_types=mge_types,
                hit_count=hit_count,
            )
        )

    return regions


def build_mge_profiles(
    contigs: List[LocalContig],
    all_hits: Dict[str, List[MGEHit]],
) -> List[MGEProfile]:
    """对一组 contig 批量构建 MGE 画像。

    过滤命中后合并区域，再按区域总长与 contig 全长计算占比并钳位到
    ``[0, 1]``；缺失命中返回空画像；结果按 contig_id 字典序排列。
    """
    profiles: List[MGEProfile] = []
    for contig in sorted(contigs, key=lambda item: item.contig_id):
        hits = filter_mge_hits(list(all_hits.get(contig.contig_id, [])))
        regions = merge_adjacent_hits(hits)
        total_mge_length = sum(region.length for region in regions)
        contig_length = len(contig.seq)
        fraction = (
            0.0
            if contig_length == 0
            else min(1.0, max(0.0, total_mge_length / contig_length))
        )
        profiles.append(
            MGEProfile(
                contig_id=contig.contig_id,
                hits=hits,
                regions=regions,
                total_mge_length=total_mge_length,
                mge_fraction=float(fraction),
            )
        )
    return profiles


def iter_mge_hits(path: str | Path):
    """惰性读取 MGE 命中 TSV。"""
    for row in io_utils.iter_records(path, _MGEHIT_FIELDS):
        yield MGEHit(
            contig_id=io_utils.parse_str(row["contig_id"], "contig_id"),
            mge_type=io_utils.parse_enum(row["mge_type"], "mge_type", MGEType),
            mge_name=io_utils.parse_str(row["mge_name"], "mge_name"),
            start=io_utils.parse_int(row["start"], "start"),
            end=io_utils.parse_int(row["end"], "end"),
            strand=io_utils.parse_str(row["strand"], "strand"),
            identity=io_utils.parse_float(row["identity"], "identity"),
            coverage=io_utils.parse_float(row["coverage"], "coverage"),
        )


def load_mge_hits(path: str | Path) -> List[MGEHit]:
    """读取 MGE 命中 TSV；文件不存在时返回空列表。"""
    return list(iter_mge_hits(path))


def write_mge_hits(hits: List[MGEHit], path: str | Path) -> None:
    """写出 MGE 命中 TSV；枚举字段以 value 序列化。"""
    io_utils.write_records(
        path,
        _MGEHIT_FIELDS,
        [
            {
                "contig_id": hit.contig_id,
                "mge_type": hit.mge_type,
                "mge_name": hit.mge_name,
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


def _infer_mge_type(subject_id: str) -> MGEType:
    """按 subject 标识推断 MGE 类型，无法识别时回退为 IS。"""
    normalized = subject_id.upper()
    for member in MGEType:
        if member.value.upper() in normalized or member.name.upper() in normalized:
            return member
    return MGEType.IS


def _hits_from_rows(
    contigs: List[LocalContig],
    rows: List[AlignmentRow],
) -> List[MGEHit]:
    """把比对行转换为 MGEHit 列表。"""
    lengths = {contig.contig_id: max(1, len(contig.seq)) for contig in contigs}
    hits: List[MGEHit] = []
    for row in rows:
        start, end = sorted((row.query_start, row.query_end))
        identity = row.identity / 100.0 if row.identity > 1.0 else row.identity
        query_length = lengths.get(row.query_id, max(1, end - start + 1))
        hits.append(
            MGEHit(
                contig_id=row.query_id,
                mge_type=_infer_mge_type(row.subject_id),
                mge_name=row.subject_id.split("|")[-1] or row.subject_id,
                start=start,
                end=end,
                strand="-" if row.subject_start > row.subject_end else "+",
                identity=float(identity),
                coverage=min(1.0, (end - start + 1) / query_length),
            )
        )
    return hits


__all__ = [
    "MGEType",
    "MGEHit",
    "MGERegion",
    "MGEProfile",
    "RepliconAbundance",
    "filter_mge_hits",
    "merge_adjacent_hits",
    "build_mge_profiles",
    "iter_mge_hits",
    "load_mge_hits",
    "write_mge_hits",
    "search_mge_library",
    "MgeSegment",
    "search_mge_library",
    "detect_structural_mge",
    "merge_mge_segments",
    "write_mge_table",
]


# Legacy stubs retained for compatibility with existing modules.


@dataclass(frozen=True)
class MgeSegment:
    """邻域上的一段 MGE 证据。"""

    segment_id: str
    mge_type: str
    start: int
    end: int
    strand: str
    evidence_source: str
    confidence: float


def search_mge_library(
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
) -> List[MGEHit]:
    """调用 blastn 检索 MGE 面板并返回 MGEHit。

    兼容旧调用 ``search_mge_library(contig, rows)``：传入 LocalContig 与
    AlignmentRow 列表时不执行命令，只做对象转换。
    """
    if isinstance(query, LocalContig):
        if not isinstance(database, list):
            raise TypeError("LocalContig 调用需同时提供 list[AlignmentRow]")
        return _hits_from_rows([query], database)
    if database is None or isinstance(database, list):
        raise TypeError("路径调用需提供数据库路径")
    effective_runner = runner or BlastRunner(
        blastn=Path(blastn) if blastn is not None else None,
        threads=threads,
    )
    contigs = _load_query_contigs(query)
    rows = run_blastn(
        effective_runner,
        Path(query),
        Path(database),
        Path(output) if output is not None else None,
        threads=threads,
        evalue=evalue,
        journal_path=str(journal_path) if journal_path is not None else None,
        step=step,
    )
    return _hits_from_rows(contigs, rows)


def detect_structural_mge(contig: LocalContig) -> list[MgeSegment]:
    """用末端重复与功能基序做结构兜底识别；骨架阶段不实现。"""
    raise NotImplementedError("detect_structural_mge 将在 P1 阶段实现")


def merge_mge_segments(
    library_hits: list[MgeSegment], structural_hits: list[MgeSegment]
) -> list[MgeSegment]:
    """合并两路 MGE 证据并去重；骨架阶段不实现。"""
    raise NotImplementedError("merge_mge_segments 将在 P1 阶段实现")


def write_mge_table(path: Path, segments: list[MgeSegment]) -> None:
    """输出 MGE 明细表；骨架阶段不实现。"""
    raise NotImplementedError("write_mge_table 将在 P1 阶段实现")
