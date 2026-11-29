"""蛋白保守结构域注释证据的过滤、汇总与画像构建。"""

from __future__ import annotations

import enum
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List

from extarg.assemble.contigs import LocalContig
from extarg.common.blast import AlignmentRow, BlastRunner, run_blastn
from extarg.common.fastx import read_fastx
from extarg.evidence import io_utils

_DOMAINHIT_FIELDS = (
    "contig_id",
    "domain_id",
    "domain_name",
    "source",
    "start",
    "end",
    "evalue",
    "score",
)


class DomainSource(enum.Enum):
    """结构域注释来源枚举。"""

    PFAM = "Pfam"
    TIGRFAM = "TIGRFAM"
    CDD = "CDD"
    SUPERFAMILY = "SUPERFAMILY"


@dataclass
class DomainHit:
    """单次结构域比对命中。"""

    contig_id: str
    domain_id: str
    domain_name: str
    source: DomainSource
    start: int
    end: int
    evalue: float
    score: float

    @property
    def length(self) -> int:
        """返回命中长度。"""
        return self.end - self.start

    @property
    def is_reliable(self) -> bool:
        """可靠命中：evalue <= 1e-5 且 score >= 30。"""
        return self.evalue <= 1e-5 and self.score >= 30


@dataclass
class DomainProfile:
    """单个 contig 的结构域画像。"""

    contig_id: str
    hits: List[DomainHit]
    domain_ids_found: set[str]
    total_domain_length: int
    domain_fraction: float

    @property
    def has_domain(self) -> bool:
        """返回是否存在结构域命中。"""
        return len(self.hits) > 0

    @property
    def is_domain_rich(self) -> bool:
        """结构域富集：domain_fraction >= 0.3。"""
        return self.domain_fraction >= 0.3

    @property
    def source_diversity(self) -> int:
        """注释来源多样性。"""
        return len({hit.source for hit in self.hits})


def filter_domain_hits(
    hits: List[DomainHit],
    max_evalue: float = 1e-3,
    min_score: float = 20,
) -> List[DomainHit]:
    """按阈值过滤结构域命中，返回通过过滤的命中列表；只读输入。"""
    return [
        hit
        for hit in hits
        if hit.evalue <= max_evalue and hit.score >= min_score
    ]


def build_domain_profiles(
    contigs: List[LocalContig],
    all_hits: Dict[str, List[DomainHit]],
) -> List[DomainProfile]:
    """对一组 contig 批量构建结构域画像。

    过滤命中后汇总结构域 ID 与命中总长，按 contig 全长计算占比并钳位
    到 ``[0, 1]``；缺失命中返回空画像；结果按 contig_id 字典序排列。
    """
    profiles: List[DomainProfile] = []
    for contig in sorted(contigs, key=lambda item: item.contig_id):
        hits = filter_domain_hits(list(all_hits.get(contig.contig_id, [])))
        total_domain_length = sum(hit.length for hit in hits)
        contig_length = len(contig.seq)
        fraction = (
            0.0
            if contig_length == 0
            else min(1.0, max(0.0, total_domain_length / contig_length))
        )
        profiles.append(
            DomainProfile(
                contig_id=contig.contig_id,
                hits=hits,
                domain_ids_found={hit.domain_id for hit in hits},
                total_domain_length=total_domain_length,
                domain_fraction=float(fraction),
            )
        )
    return profiles


def iter_domain_hits(path: str | Path):
    """惰性读取结构域命中 TSV。"""
    for row in io_utils.iter_records(path, _DOMAINHIT_FIELDS):
        yield DomainHit(
            contig_id=io_utils.parse_str(row["contig_id"], "contig_id"),
            domain_id=io_utils.parse_str(row["domain_id"], "domain_id"),
            domain_name=io_utils.parse_str(row["domain_name"], "domain_name"),
            source=io_utils.parse_enum(row["source"], "source", DomainSource),
            start=io_utils.parse_int(row["start"], "start"),
            end=io_utils.parse_int(row["end"], "end"),
            evalue=io_utils.parse_float(row["evalue"], "evalue"),
            score=io_utils.parse_float(row["score"], "score"),
        )


def load_domain_hits(path: str | Path) -> List[DomainHit]:
    """读取结构域命中 TSV；文件不存在时返回空列表。"""
    return list(iter_domain_hits(path))


def write_domain_hits(hits: List[DomainHit], path: str | Path) -> None:
    """写出结构域命中 TSV；枚举字段以 value 序列化。"""
    io_utils.write_records(
        path,
        _DOMAINHIT_FIELDS,
        [
            {
                "contig_id": hit.contig_id,
                "domain_id": hit.domain_id,
                "domain_name": hit.domain_name,
                "source": hit.source,
                "start": hit.start,
                "end": hit.end,
                "evalue": hit.evalue,
                "score": hit.score,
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


def _clean_domain_token(token: str, fallback: str) -> str:
    """把空值标记或空白 token 归一化为可写回的确定性字符串。"""
    value = (token or "").strip()
    return fallback if not value or value == "." else value


def _infer_domain_source(text: str) -> DomainSource:
    """按大小写不敏感方式解析结构域来源，未知值回退为 Pfam。"""
    token = _clean_domain_token(text, "").casefold()
    for source in DomainSource:
        if token in (source.value.casefold(), source.name.casefold()):
            return source
    return DomainSource.PFAM


def _parse_domain_subject(subject_id: str) -> tuple[DomainSource, str, str]:
    """按 ``source|domain_id|domain_name`` 约定解析 marker subject 头部。"""
    parts = [_clean_domain_token(part, "") for part in subject_id.split("|")]
    if len(parts) >= 3:
        return (
            _infer_domain_source(parts[0]),
            _clean_domain_token(parts[1], "unknown_domain"),
            _clean_domain_token(parts[2], "unknown_domain"),
        )
    if len(parts) == 2:
        return (
            DomainSource.PFAM,
            _clean_domain_token(parts[0], "unknown_domain"),
            _clean_domain_token(parts[1], "unknown_domain"),
        )
    domain_id = _clean_domain_token(subject_id, "unknown_domain")
    return DomainSource.PFAM, domain_id, domain_id


def _domain_hits_from_rows(
    contigs: List[LocalContig],
    rows: List[AlignmentRow],
) -> List[DomainHit]:
    """把比对行转换为蛋白保守结构域命中，bitscore 作为 score。"""
    _ = contigs
    hits: List[DomainHit] = []
    for row in rows:
        start, end = sorted((row.query_start, row.query_end))
        source, domain_id, domain_name = _parse_domain_subject(row.subject_id)
        hits.append(
            DomainHit(
                contig_id=_clean_domain_token(row.query_id, "unknown_query"),
                domain_id=domain_id,
                domain_name=domain_name,
                source=source,
                start=start,
                end=end,
                evalue=float(row.evalue),
                score=float(row.bitscore),
            )
        )
    return hits


def search_domain_markers(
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
) -> List[DomainHit]:
    """调用 blastn 检索保守结构域 marker 库并产出 DomainHit。

    本轮统一走 blastn 通路，不接入 hmmer/hmmsearch。兼容旧调用
    ``search_domain_markers(contig, rows)``。
    """
    if isinstance(query, LocalContig):
        if not isinstance(database, list):
            raise TypeError("LocalContig 调用需同时提供 list[AlignmentRow]")
        return _domain_hits_from_rows([query], database)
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
    return _domain_hits_from_rows(contigs, rows)


__all__ = [
    "DomainSource",
    "DomainHit",
    "DomainProfile",
    "filter_domain_hits",
    "build_domain_profiles",
    "iter_domain_hits",
    "load_domain_hits",
    "write_domain_hits",
    "search_domain_markers",
    "DomainCall",
    "load_domain_markers",
    "call_domain",
]


# Legacy stubs retained for compatibility with existing modules.


@dataclass(frozen=True)
class DomainCall:
    """旧接口中的分类域判定结论；不等同于蛋白保守结构域命中。"""

    label: str
    marker_hits: int
    attenuation: float


def load_domain_markers(path: Path) -> dict[int, str]:
    """读取旧接口分类域特异性 k-mer 表；骨架阶段不实现。"""
    raise NotImplementedError("load_domain_markers 将在 P1 阶段实现")


def call_domain(
    contig: LocalContig, markers: dict[int, str]
) -> DomainCall:
    """判定旧接口分类域，标记缺失时返回衰减；骨架阶段不实现。"""
    raise NotImplementedError("call_domain 将在 P1 阶段实现")
