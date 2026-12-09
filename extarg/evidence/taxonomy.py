"""分类指派的封装、过滤、层级汇总与画像构建。"""

from __future__ import annotations

import enum
from collections.abc import Iterable
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional

from extarg.assemble.contigs import LocalContig
from extarg.common.blast import AlignmentRow, BlastRunner, run_blastn
from extarg.common.fastx import read_fastx
from extarg.evidence import io_utils

_TAXHIT_FIELDS = ("accession", "species", "replicon", "marker_support")
_SAMPLE_PROFILE_FIELDS = (
    "species",
    "replicons",
    "queries",
    "mean_support",
    "max_support",
    "total_support",
)


class TaxRank(enum.Enum):
    """分类层级枚举；DOMAIN 指分类高阶域，不是蛋白保守结构域。"""

    DOMAIN = "domain"
    PHYLUM = "phylum"
    CLASS = "class"
    ORDER = "order"
    FAMILY = "family"
    GENUS = "genus"
    SPECIES = "species"


_RANK_ORDER = {rank: index for index, rank in enumerate(TaxRank)}


@dataclass
class TaxAssignment:
    """单次分类指派。"""

    rank: TaxRank
    taxon_name: str
    taxon_id: str
    confidence: float
    method: str

    def __post_init__(self) -> None:
        """将置信度钳位到 [0, 1]。"""
        self.confidence = min(1.0, max(0.0, float(self.confidence)))

    @property
    def is_reliable(self) -> bool:
        """可靠分类：confidence >= 0.8。"""
        return self.confidence >= 0.8


@dataclass
class TaxProfile:
    """单个 contig 的分类画像。"""

    contig_id: str
    assignments: List[TaxAssignment]
    best_species: Optional[str]
    best_genus: Optional[str]

    @property
    def is_classified(self) -> bool:
        """是否至少有一个可靠分类指派。"""
        return any(a.is_reliable for a in self.assignments)

    @property
    def domain(self) -> Optional[str]:
        """分类高阶域名称（无则为 None），不等同于蛋白保守结构域。"""
        for a in self.assignments:
            if a.rank == TaxRank.DOMAIN:
                return a.taxon_name
        return None


def filter_reliable_assignments(
    assignments: List[TaxAssignment],
    min_confidence: float = 0.7,
) -> List[TaxAssignment]:
    """过滤出置信度 >= 阈值的分类指派；只读输入。"""
    return [a for a in assignments if a.confidence >= min_confidence]


def _pick_best_at_rank(
    assignments: List[TaxAssignment],
    rank: TaxRank,
    require_reliable: bool = True,
) -> Optional[str]:
    """选取指定层级中置信度最高的分类名。"""
    candidates = [
        a
        for a in assignments
        if a.rank == rank and (a.is_reliable if require_reliable else True)
    ]
    if not candidates:
        return None
    best = max(candidates, key=lambda a: a.confidence)
    return best.taxon_name


def pick_best_species(
    assignments: List[TaxAssignment],
) -> Optional[str]:
    """从分类指派中选取最佳物种名：仅接受可靠的 SPECIES 指派。"""
    return _pick_best_at_rank(assignments, TaxRank.SPECIES)


def build_tax_profiles(
    contigs: List[LocalContig],
    all_assignments: Dict[str, List[TaxAssignment]],
) -> List[TaxProfile]:
    """对一组 contig 批量构建分类画像。

    过滤低置信度指派后，按 domain 到 species 的层级排序，并选取最佳
    物种与属名；缺失指派返回空画像，结果按 contig_id 字典序排列。
    """
    profiles: List[TaxProfile] = []
    for contig in sorted(contigs, key=lambda item: item.contig_id):
        assignments = sorted(
            filter_reliable_assignments(
                list(all_assignments.get(contig.contig_id, []))
            ),
            key=lambda a: _RANK_ORDER[a.rank],
        )
        profiles.append(
            TaxProfile(
                contig_id=contig.contig_id,
                assignments=assignments,
                best_species=pick_best_species(assignments),
                best_genus=_pick_best_at_rank(
                    assignments, TaxRank.GENUS, require_reliable=False
                ),
            )
        )
    return profiles


def iter_tax_hits(path: str | Path):
    """惰性读取分类命中 TSV。"""
    for row in io_utils.iter_records(path, _TAXHIT_FIELDS):
        yield TaxonCandidate(
            accession=io_utils.parse_str(row["accession"], "accession"),
            species=io_utils.parse_str(row["species"], "species"),
            replicon=io_utils.parse_str(row["replicon"], "replicon"),
            marker_support=io_utils.parse_float(row["marker_support"], "marker_support"),
        )


def load_tax_hits(path: str | Path) -> List[TaxonCandidate]:
    """读取分类命中 TSV；文件不存在时返回空列表。"""
    return list(iter_tax_hits(path))


def write_tax_hits(hits: List[TaxonCandidate], path: str | Path) -> None:
    """写出分类命中 TSV；字段与 TaxonCandidate 属性一一对应。"""
    io_utils.write_records(
        path,
        _TAXHIT_FIELDS,
        [
            {
                "accession": hit.accession,
                "species": hit.species,
                "replicon": hit.replicon,
                "marker_support": hit.marker_support,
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


def _clean_tax_token(token: str, fallback: str) -> str:
    """把空值标记或空白 token 归一化为可写回的确定性字符串。"""
    value = (token or "").strip()
    return fallback if not value or value == "." else value


def _infer_replicon(text: str) -> str:
    """从 subject 标识粗分宿主复制子，无法判断时返回 unspecified。"""
    normalized = text.casefold()
    if "plasmid" in normalized:
        return "plasmid"
    if "chromosome" in normalized or "chromosomal" in normalized:
        return "chromosome"
    return "unspecified"


def _parse_subject_taxonomy(subject_id: str) -> tuple[str, str]:
    """按 ``accession|species|replicon`` 约定解析分类标记 subject 头部。"""
    parts = [_clean_tax_token(part, "") for part in subject_id.split("|")]
    species = _clean_tax_token(parts[1] if len(parts) > 1 else parts[0], "unspecified")
    replicon = _clean_tax_token(parts[2] if len(parts) > 2 else "", "")
    return species, replicon or _infer_replicon(subject_id)


def search_taxonomy_markers(
    query: str | Path | LocalContig,
    database: str | Path | list[AlignmentRow] | None = None,
    *,
    taxonomy: str | Path | None = None,
    runner: BlastRunner | None = None,
    threads: int = 1,
    evalue: float = 1e-5,
    output: str | Path | None = None,
    journal_path: str | Path | None = None,
    step: str = "search",
    blastn: str | Path | None = None,
    support_length_cap: int | None = None,
) -> List[TaxonCandidate]:
    """调用 blastn 检索分类标记库并产出宿主物种分类证据。

    ``taxonomy`` 为可选的 ``登录号<TAB>物种名`` 映射；未提供时使用 subject
    头部内置元数据。兼容旧调用 ``search_taxonomy_markers(contig, rows)``。
    """
    mapping = load_taxonomy(taxonomy) if taxonomy is not None else {}
    if isinstance(query, LocalContig):
        if not isinstance(database, list):
            raise TypeError("LocalContig 调用需同时提供 list[AlignmentRow]")
        return candidate_taxa(
            database,
            mapping,
            query_lengths={query.contig_id: max(1, len(query.seq))},
            support_length_cap=support_length_cap,
        )
    if database is None or isinstance(database, list):
        raise TypeError("路径调用需提供数据库路径")
    effective_runner = runner or BlastRunner(
        blastn=Path(blastn) if blastn is not None else None,
        threads=threads,
    )
    contigs = _load_query_contigs(query)
    lengths = {contig.contig_id: max(1, len(contig.seq)) for contig in contigs}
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
    return candidate_taxa(
        rows, mapping, query_lengths=lengths, support_length_cap=support_length_cap
    )


__all__ = [
    "TaxRank",
    "TaxAssignment",
    "TaxProfile",
    "filter_reliable_assignments",
    "pick_best_species",
    "build_tax_profiles",
    "iter_tax_hits",
    "load_tax_hits",
    "write_tax_hits",
    "TaxonCandidate",
    "SampleTaxProfile",
    "load_taxonomy",
    "candidate_taxa",
    "build_sample_tax_profile",
    "write_sample_tax_profile",
    "iter_sample_tax_profile",
    "load_sample_tax_profile",
    "unique_region_markers",
    "search_taxonomy_markers",
]


# Legacy stubs retained for compatibility with existing modules.


@dataclass(frozen=True)
class TaxonCandidate:
    """一个候选宿主复制子。"""

    accession: str
    species: str
    replicon: str
    marker_support: float


def load_taxonomy(path: str | Path) -> dict[str, str]:
    """读取登录号到物种名的 TSV 映射；注释行与空行跳过。"""
    mapping: dict[str, str] = {}
    source = Path(path)
    if not source.is_file():
        raise FileNotFoundError(f"分类映射不存在：{source}")
    for line_number, line in enumerate(
        source.read_text(encoding="utf-8").splitlines(), start=1
    ):
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            continue
        fields = [field.strip() for field in stripped.split("\t")]
        if len(fields) < 2:
            raise io_utils.EvidenceIOError(
                f"分类映射第 {line_number} 行缺少登录号或物种名：{source}"
            )
        accession = _clean_tax_token(fields[0], "")
        species = _clean_tax_token(fields[1], "")
        if not accession or not species:
            raise io_utils.EvidenceIOError(
                f"分类映射第 {line_number} 行存在空字段：{source}"
            )
        mapping[accession] = species
    return mapping


def _tax_marker_support(
    row: AlignmentRow,
    query_lengths: dict[str, int] | None,
    length_cap: int | None = None,
) -> float:
    """按一致性与查询覆盖度计算单条分类标记支持度。

    ``length_cap`` 用于样本级整基因组查询：16S 只占基因组极小片段，直接用整条
    查询长度会让支持度趋近 0，因此把分母截断到标记长度量级。
    """
    identity = row.identity / 100.0 if row.identity > 1.0 else row.identity
    aligned = max(1, abs(row.query_end - row.query_start) + 1)
    query_length = (
        max(1, query_lengths.get(row.query_id, aligned)) if query_lengths else aligned
    )
    if length_cap is not None:
        query_length = min(query_length, max(1, length_cap))
    coverage = min(1.0, aligned / query_length)
    return min(1.0, max(0.0, float(identity) * coverage))


def candidate_taxa(
    rows: list[AlignmentRow],
    taxonomy: dict[str, str],
    *,
    query_lengths: dict[str, int] | None = None,
    support_length_cap: int | None = None,
) -> list[TaxonCandidate]:
    """由比对行生成候选宿主；``accession`` 字段保存 query/contig 标识。"""
    grouped: dict[str, list[AlignmentRow]] = {}
    for row in rows:
        accession = _clean_tax_token(row.query_id, "unknown_query")
        grouped.setdefault(accession, []).append(row)

    candidates: list[TaxonCandidate] = []
    for accession in sorted(grouped):
        group = grouped[accession]
        best = max(
            group,
            key=lambda row: (
                _tax_marker_support(row, query_lengths, support_length_cap),
                row.bitscore,
                -row.evalue,
                row.subject_id,
            ),
        )
        subject_species, subject_replicon = _parse_subject_taxonomy(best.subject_id)
        species = _clean_tax_token(taxonomy.get(best.subject_id, ""), subject_species)
        candidates.append(
            TaxonCandidate(
                accession=accession,
                species=species,
                replicon=subject_replicon,
                marker_support=_tax_marker_support(
                    best, query_lengths, support_length_cap
                ),
            )
        )
    return candidates


@dataclass(frozen=True)
class SampleTaxProfile:
    """样本级 16S 分类画像：按物种汇总标记命中，不承诺逐 locus 归属。"""

    species: str
    replicons: tuple[str, ...]
    queries: int
    mean_support: float
    max_support: float
    total_support: float

    def as_row(self) -> dict[str, object]:
        """转为可直接写入 TSV/JSON 的扁平记录。"""
        return {
            "species": self.species,
            "replicons": ",".join(self.replicons),
            "queries": self.queries,
            "mean_support": round(self.mean_support, 6),
            "max_support": round(self.max_support, 6),
            "total_support": round(self.total_support, 6),
        }


def build_sample_tax_profile(
    hits: Iterable[TaxonCandidate],
) -> list[SampleTaxProfile]:
    """按物种汇总样本级 16S 标记命中，按总支持度降序排列。

    每个 query（read/contig）只贡献一次最佳标记命中；``queries`` 是命中该
    物种的 query 数，``total_support`` 是这些命中的支持度之和。该画像描述
    样本的标记组成，不等同于逐 locus 的宿主归属。
    """
    grouped: dict[str, list[TaxonCandidate]] = {}
    for hit in hits:
        species = _clean_tax_token(hit.species, "unspecified")
        grouped.setdefault(species, []).append(hit)
    profiles: list[SampleTaxProfile] = []
    for species, group in grouped.items():
        supports = [float(hit.marker_support) for hit in group]
        total = sum(supports)
        replicons = sorted(
            {_clean_tax_token(hit.replicon, "unspecified") for hit in group}
        )
        profiles.append(
            SampleTaxProfile(
                species=species,
                replicons=tuple(replicons),
                queries=len(group),
                mean_support=total / len(group),
                max_support=max(supports),
                total_support=total,
            )
        )
    profiles.sort(key=lambda item: (-item.total_support, -item.queries, item.species))
    return profiles


def write_sample_tax_profile(
    profiles: Iterable[SampleTaxProfile], path: str | Path
) -> None:
    """写出样本级 16S 分类画像 TSV。"""
    io_utils.write_records(path, _SAMPLE_PROFILE_FIELDS, [p.as_row() for p in profiles])


def iter_sample_tax_profile(path: str | Path):
    """惰性读取样本级 16S 分类画像 TSV。"""
    for row in io_utils.iter_records(path, _SAMPLE_PROFILE_FIELDS):
        replicons = tuple(
            part
            for part in io_utils.parse_str(row["replicons"], "replicons").split(",")
            if part
        )
        yield SampleTaxProfile(
            species=io_utils.parse_str(row["species"], "species"),
            replicons=replicons,
            queries=io_utils.parse_int(row["queries"], "queries"),
            mean_support=io_utils.parse_float(row["mean_support"], "mean_support"),
            max_support=io_utils.parse_float(row["max_support"], "max_support"),
            total_support=io_utils.parse_float(row["total_support"], "total_support"),
        )


def load_sample_tax_profile(path: str | Path) -> list[SampleTaxProfile]:
    """读取样本级 16S 分类画像 TSV；文件不存在时返回空列表。"""
    return list(iter_sample_tax_profile(path))


def unique_region_markers(rows: list[AlignmentRow]) -> dict[str, float]:
    """计算唯一区物种标记强度；骨架阶段不实现。"""
    raise NotImplementedError("unique_region_markers 将在 P0 阶段实现")
