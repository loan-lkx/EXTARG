"""ARG identity confirmation and family/allele assignment for probes."""

from __future__ import annotations

import csv
from dataclasses import dataclass

from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence

from extarg.assemble.contigs import LocalContig
from extarg.common.blast import (
    AlignmentRow,
    BlastHit,
    BlastRunner,
    parse_tabular,
    run_blastn,
)
from extarg.common.fastx import read_fastx
from extarg.evidence import io_utils

from extarg.seeds.panel import SeedEntry
from extarg.seeds.probe import Probe

_ARGHIT_FIELDS = (
    "probe_id",
    "arg_family",
    "allele",
    "query_start",
    "query_end",
    "subject_start",
    "subject_end",
    "identity",
    "coverage",
    "e_value",
)

_NA = "NA"

DEFAULT_ARG_FAMILY_MIN_IDENTITY = 0.60
DEFAULT_ARG_FAMILY_MIN_COVERAGE = 0.50
DEFAULT_ARG_ALLELE_MIN_IDENTITY = 0.80
DEFAULT_ARG_ALLELE_MIN_COVERAGE = 0.60
DEFAULT_ARG_AMBIGUITY_MARGIN = 0.05


@dataclass

class ARGHit:
    """A single ARG alignment hit for a probe.

    Attributes:
        probe_id: Identifier of the query probe.
        arg_family: ARG family name.
        allele: ARG allele identifier.
        query_start: Alignment start position on the query sequence.
        query_end: Alignment end position on the query sequence.
        subject_start: Alignment start position on the reference ARG.
        subject_end: Alignment end position on the reference ARG.
        identity: Sequence identity in [0, 1].
        coverage: Query coverage ratio in [0, 1].
        e_value: Alignment E-value.
    """

    probe_id: str
    arg_family: str
    allele: str
    query_start: int
    query_end: int
    subject_start: int
    subject_end: int
    identity: float
    coverage: float
    e_value: float

    @property
    def alignment_length(self) -> int:
        """Return alignment length on the query.

        Returns:
            Difference between query_end and query_start.
        """
        return self.query_end - self.query_start

    @property
    def is_high_confidence(self) -> bool:
        """Return whether this hit is high confidence.

        Returns:
            True if identity is at least 0.8 and coverage is at least 0.7.
        """
        return self.identity >= 0.8 and self.coverage >= 0.7


@dataclass
class ARGAssignment:
    """ARG assignment result for a probe.

    Attributes:
        probe_id: Identifier of the probe.
        best_hit: Best hit after filtering and ranking, if available.
        all_hits: All hits passing base thresholds.
        assigned_family: Assigned ARG family, or None if unassigned.
        assigned_allele: Assigned allele, or None if unassigned.
        confidence: Confidence label ("high", "medium", "low", "unassigned").
    """

    probe_id: str
    best_hit: Optional[ARGHit]
    all_hits: List[ARGHit]
    assigned_family: Optional[str]
    assigned_allele: Optional[str]
    confidence: str

    @property
    def is_assigned(self) -> bool:
        """Return whether a family was assigned.

        Returns:
            True if assigned_family is not None.
        """
        return self.assigned_family is not None


def compute_coverage(aln_length: int, probe_length: int) -> float:
    """Compute query coverage ratio.

    Args:
        aln_length: Alignment length on the query.
        probe_length: Full probe length.

    Returns:
        Coverage ratio clamped to [0.0, 1.0], or 0.0 if probe_length is 0.
    """
    if probe_length == 0:
        return 0.0
    cov = aln_length / probe_length
    if cov < 0.0:
        return 0.0
    if cov > 1.0:
        return 1.0
    return float(cov)


def assign_arg(
    probe: Probe,
    hits: List[ARGHit],
    min_identity: float = 0.6,
    min_coverage: float = 0.5,
) -> ARGAssignment:
    """Assign ARG family and allele for a probe from alignment hits.

    Args:
        probe: Probe being assigned.
        hits: Candidate ARG hits for the probe.
        min_identity: Minimum identity threshold for filtering.
        min_coverage: Minimum coverage threshold for filtering.

    Returns:
        An ARGAssignment describing the best supported ARG identity.
    """
    filtered = [
        h for h in hits if h.identity >= min_identity and h.coverage >= min_coverage
    ]
    if not filtered:
        return ARGAssignment(
            probe_id=probe.probe_id,
            best_hit=None,
            all_hits=[],
            assigned_family=None,
            assigned_allele=None,
            confidence="unassigned",
        )

    ranked = sorted(filtered, key=lambda h: h.identity * h.coverage, reverse=True)
    best = ranked[0]

    if best.is_high_confidence:
        confidence = "high"
    elif 0.6 <= best.identity < 0.8 and 0.5 <= best.coverage < 0.7:
        confidence = "medium"
    else:
        confidence = "low"

    return ARGAssignment(
        probe_id=probe.probe_id,
        best_hit=best,
        all_hits=filtered,
        assigned_family=best.arg_family,
        assigned_allele=best.allele,
        confidence=confidence,
    )


def batch_assign(
    probes: List[Probe],
    all_hits: Dict[str, List[ARGHit]],
) -> List[ARGAssignment]:
    """Assign ARG identities for a batch of probes.

    Args:
        probes: Probes to evaluate in input order.
        all_hits: Mapping from probe_id to candidate ARG hits.

    Returns:
        A list of ARGAssignment objects in the same order as probes.
    """
    results: List[ARGAssignment] = []
    for probe in probes:
        hits = all_hits.get(probe.probe_id, [])
        results.append(assign_arg(probe, list(hits)))
    return results


# Legacy stubs retained for compatibility with existing modules.


@dataclass(frozen=True)
class ArgCall:
    """A legacy ARG call on a contig."""

    family: str
    allele: str
    coverage: float
    identity: float
    basis: str = ""



def chained_coverage(rows: List[AlignmentRow]) -> float:
    """Compute chained query coverage from alignment rows.

    Args:
        rows: Alignment rows for a query.

    Returns:
        Chained coverage ratio.

    Raises:
        NotImplementedError: This stub is not implemented yet.
    """
    raise NotImplementedError("chained_coverage 将在 P0 阶段实现")


@dataclass(frozen=True)
class _CallRow:
    """家族/等位判定用的规范化比对行。"""

    query_id: str
    subject_id: str
    identity: float
    coverage: float
    evalue: float
    bitscore: float


def _clamp_unit(value: Any) -> float:
    """把数值钳位到 [0, 1]，非法输入返回 0。"""
    try:
        number = float(value)
    except (TypeError, ValueError):
        return 0.0
    if number != number or number in (float("inf"), float("-inf")):
        return 0.0
    return min(1.0, max(0.0, number))


def _normalized_identity(value: Any) -> float:
    """兼容百分比与小数两种 identity 表达。"""
    try:
        number = float(value)
    except (TypeError, ValueError):
        return 0.0
    return _clamp_unit(number / 100.0 if number > 1.0 else number)


def _row_coverage(row: Any) -> float:
    """优先使用显式 coverage，否则按 subject 跨度估算覆盖度。"""
    explicit = getattr(row, "coverage", None)
    if explicit is not None:
        return _clamp_unit(explicit)
    try:
        aligned = float(
            getattr(row, "alignment_length", getattr(row, "align_length", 0.0))
        )
        start = float(getattr(row, "subject_start", getattr(row, "s_start", 0.0)))
        end = float(getattr(row, "subject_end", getattr(row, "s_end", 0.0)))
    except (TypeError, ValueError):
        return 0.0
    return _clamp_unit(aligned / max(1.0, abs(end - start) + 1.0))


def _call_rows(rows: str | Path | Sequence[Any] | None) -> list[_CallRow]:
    """把路径或对象列表统一为判定用比对行；路径只走 parse_tabular。"""
    if rows is None:
        return []
    source: Sequence[Any]
    if isinstance(rows, (str, Path)):
        source = list(parse_tabular(str(rows)))
    else:
        source = list(rows)
    result: list[_CallRow] = []
    for row in source:
        if isinstance(row, ARGHit):
            subject_id = f"{row.arg_family}|{row.allele}"
        else:
            subject_id = str(getattr(row, "subject_id", "") or "")
        try:
            evalue = float(getattr(row, "e_value", getattr(row, "evalue", 0.0)))
            bitscore = float(getattr(row, "bitscore", 0.0))
        except (TypeError, ValueError):
            evalue, bitscore = 0.0, 0.0
        result.append(
            _CallRow(
                query_id=str(getattr(row, "query_id", "") or ""),
                subject_id=subject_id,
                identity=_normalized_identity(
                    getattr(row, "identity", getattr(row, "pident", 0.0))
                ),
                coverage=_row_coverage(row),
                evalue=evalue,
                bitscore=bitscore,
            )
        )
    return result


def _threshold(value: Any, panel: Mapping[str, Any], key: str, default: float) -> float:
    """按显式参数、面板字段、具名常量的优先级取得阈值。"""
    for candidate in (value, panel.get(key)):
        if candidate not in (None, ""):
            try:
                return _clamp_unit(float(candidate))
            except (TypeError, ValueError):
                continue
    return default


def _panel_entries(
    panel: str | Path | Sequence[SeedEntry] | None,
) -> tuple[list[SeedEntry], dict[str, Any]]:
    """从面板路径或条目序列读取 family/allele 元数据与可选阈值。"""
    if panel is None:
        return [], {}
    if not isinstance(panel, (str, Path)):
        entries = list(panel)
        thresholds: dict[str, Any] = {}
        if entries:
            first = entries[0]
            for key in ("min_identity", "min_coverage", "allele_min_identity", "allele_min_coverage"):
                if hasattr(first, key):
                    thresholds[key] = getattr(first, key)
        return entries, thresholds

    text = Path(panel).read_text(encoding="utf-8")
    lines = [line for line in text.splitlines() if line.strip()]
    if not lines:
        return [], {}
    header = lines[0].lstrip()
    if "\t" in header or Path(panel).suffix.lower() in (".tsv", ".csv"):
        delimiter = "\t" if "\t" in header else ","
        reader = csv.DictReader(lines, delimiter=delimiter)
        entries = []
        thresholds = {}
        for raw in reader:
            fields = {str(key): (value or "").strip() for key, value in raw.items()}
            entries.append(
                SeedEntry(
                    family=fields.get("family", ""),
                    allele=fields.get("allele", ""),
                    accession=fields.get("accession") or fields.get("subject_id") or "",
                    source=fields.get("source", ""),
                )
            )
            if not thresholds:
                for key in ("min_identity", "min_coverage", "allele_min_identity", "allele_min_coverage"):
                    if fields.get(key):
                        thresholds[key] = fields[key]
        return entries, thresholds

    entries = []
    for line in lines:
        if not line.lstrip().startswith(">"):
            continue
        parts = [part.strip() for part in line.lstrip()[1:].split("|")]
        header_id = parts[0].split()[0] if parts else ""
        entries.append(
            SeedEntry(
                family=parts[0] if len(parts) > 0 else "",
                allele=parts[1] if len(parts) > 1 else "",
                accession=parts[2] if len(parts) > 2 else header_id,
                source=parts[3] if len(parts) > 3 else "",
            )
        )
    return entries, {}


def _panel_lookup(
    entries: Sequence[SeedEntry],
) -> tuple[dict[str, tuple[str, str]], dict[str, tuple[str, str]]]:
    """建立 accession 与 family|allele 两种面板元数据索引。"""
    by_accession: dict[str, tuple[str, str]] = {}
    by_label: dict[str, tuple[str, str]] = {}
    for entry in entries:
        family = str(getattr(entry, "family", "") or "").strip()
        allele = str(getattr(entry, "allele", "") or "").strip()
        accession = str(getattr(entry, "accession", "") or "").strip()
        if accession:
            by_accession[accession] = (family, allele)
        if family and allele:
            by_label[f"{family}|{allele}"] = (family, allele)
    return by_accession, by_label


def _metadata_for_row(
    row: _CallRow,
    by_accession: Mapping[str, tuple[str, str]],
    by_label: Mapping[str, tuple[str, str]],
) -> tuple[str, str]:
    """优先取面板元数据，缺失时回退到 subject 头部解析。"""
    parts = [part.strip() for part in row.subject_id.split("|")]
    subject_family, subject_allele = _parse_arg_subject(row.subject_id)
    subject_has_allele = len(parts) > 1 and bool(parts[1])
    for part in parts:
        if part in by_accession:
            family, allele = by_accession[part]
            resolved_allele = allele or (subject_allele if subject_has_allele else "")
            return family or subject_family, resolved_allele
    label_key = f"{subject_family}|{subject_allele}"
    if label_key in by_label:
        family, allele = by_label[label_key]
        return family or subject_family, allele or subject_allele
    return subject_family, subject_allele


def call_arg_family(
    rows: str | Path | Sequence[Any] | None,
    panel: str | Path | Sequence[SeedEntry] | None = None,
    *,
    family_min_identity: float | None = None,
    family_min_coverage: float | None = None,
    allele_min_identity: float | None = None,
    allele_min_coverage: float | None = None,
    ambiguity_margin: float | None = None,
) -> ArgCall:
    """Call ARG family and allele from alignment rows and a panel.

    Args:
        rows: ARG 比对行、比对 TSV 路径或 ARGHit/AlignmentRow 序列。
        panel: ARG 参考面板路径或含 family/allele 元数据的条目序列。
        family_min_identity: 家族入选最低 identity，覆盖面板同名阈值。
        family_min_coverage: 家族入选最低 coverage，覆盖面板同名阈值。
        allele_min_identity: 等位置信最低 identity，覆盖面板同名阈值。
        allele_min_coverage: 等位置信最低 coverage，覆盖面板同名阈值。
        ambiguity_margin: 家族或等位得分差小于该值时视为歧义。

    Returns:
        ArgCall：family/allele 为 NA 或判定值，basis 记录依据与降级原因。
    """
    call_rows = _call_rows(rows)
    if not call_rows:
        return ArgCall(_NA, _NA, 0.0, 0.0, "no_hit")

    entries, panel_thresholds = _panel_entries(panel)
    by_accession, by_label = _panel_lookup(entries)
    min_family_identity = _threshold(
        family_min_identity,
        panel_thresholds,
        "min_identity",
        DEFAULT_ARG_FAMILY_MIN_IDENTITY,
    )
    min_family_coverage = _threshold(
        family_min_coverage,
        panel_thresholds,
        "min_coverage",
        DEFAULT_ARG_FAMILY_MIN_COVERAGE,
    )
    min_allele_identity = _threshold(
        allele_min_identity,
        panel_thresholds,
        "allele_min_identity",
        DEFAULT_ARG_ALLELE_MIN_IDENTITY,
    )
    min_allele_coverage = _threshold(
        allele_min_coverage,
        panel_thresholds,
        "allele_min_coverage",
        DEFAULT_ARG_ALLELE_MIN_COVERAGE,
    )
    margin = _threshold(
        ambiguity_margin,
        panel_thresholds,
        "ambiguity_margin",
        DEFAULT_ARG_AMBIGUITY_MARGIN,
    )

    accepted: list[tuple[_CallRow, str, str]] = []
    rejection = "panel_metadata_missing"
    for row in call_rows:
        if row.identity < min_family_identity:
            rejection = "low_identity"
            continue
        if row.coverage < min_family_coverage:
            rejection = "low_coverage"
            continue
        family, allele = _metadata_for_row(row, by_accession, by_label)
        if not family or family == "unknown_arg":
            continue
        accepted.append((row, family, allele))
    if not accepted:
        return ArgCall(_NA, _NA, 0.0, 0.0, rejection)

    family_scores: dict[str, float] = {}
    for _, family, _ in accepted:
        scores = [
            row.identity * row.coverage
            for row, row_family, _ in accepted
            if row_family == family
        ]
        family_scores[family] = max(scores)
    ranked_families = sorted(family_scores.items(), key=lambda item: (-item[1], item[0]))
    if len(ranked_families) > 1 and ranked_families[0][1] - ranked_families[1][1] <= margin:
        return ArgCall(_NA, _NA, 0.0, 0.0, "cross_family_ambiguous")
    family = ranked_families[0][0]
    family_rows = [item for item in accepted if item[1] == family]

    allele_scores: dict[str, float] = {}
    for row, _, allele in family_rows:
        if not allele or allele == _NA:
            continue
        if row.identity < min_allele_identity or row.coverage < min_allele_coverage:
            continue
        score = row.identity * row.coverage
        allele_scores[allele] = max(allele_scores.get(allele, 0.0), score)
    best_row = max(family_rows, key=lambda item: item[0].identity * item[0].coverage)[0]
    if not allele_scores:
        return ArgCall(family, _NA, best_row.coverage, best_row.identity, "family_only_allele_low_confidence")
    ranked_alleles = sorted(allele_scores.items(), key=lambda item: (-item[1], item[0]))
    if len(ranked_alleles) > 1 and ranked_alleles[0][1] - ranked_alleles[1][1] <= margin:
        return ArgCall(family, _NA, best_row.coverage, best_row.identity, "cross_allele_ambiguous")

    allele = ranked_alleles[0][0]
    allele_rows = [
        item for item in family_rows if item[2] == allele
    ]
    allele_best = max(
        allele_rows, key=lambda item: (item[0].identity * item[0].coverage, -item[0].evalue)
    )[0]
    return ArgCall(
        family,
        allele,
        allele_best.coverage,
        allele_best.identity,
        "family_allele_hit",
    )


def iter_arg_hits(path: str | Path):
    """惰性读取 ARG 命中 TSV。"""
    for row in io_utils.iter_records(path, _ARGHIT_FIELDS):
        yield ARGHit(
            probe_id=io_utils.parse_str(row["probe_id"], "probe_id"),
            arg_family=io_utils.parse_str(row["arg_family"], "arg_family"),
            allele=io_utils.parse_str(row["allele"], "allele"),
            query_start=io_utils.parse_int(row["query_start"], "query_start"),
            query_end=io_utils.parse_int(row["query_end"], "query_end"),
            subject_start=io_utils.parse_int(row["subject_start"], "subject_start"),
            subject_end=io_utils.parse_int(row["subject_end"], "subject_end"),
            identity=io_utils.parse_float(row["identity"], "identity"),
            coverage=io_utils.parse_float(row["coverage"], "coverage"),
            e_value=io_utils.parse_float(row["e_value"], "e_value"),
        )


def load_arg_hits(path: str | Path) -> List[ARGHit]:
    """读取 ARG 命中 TSV；文件不存在时返回空列表。"""
    return list(iter_arg_hits(path))


def write_arg_hits(hits: List[ARGHit], path: str | Path) -> None:
    """写出 ARG 命中 TSV；字段与 ARGHit 属性一一对应。"""
    io_utils.write_records(
        path,
        _ARGHIT_FIELDS,
        [
            {
                "probe_id": hit.probe_id,
                "arg_family": hit.arg_family,
                "allele": hit.allele,
                "query_start": hit.query_start,
                "query_end": hit.query_end,
                "subject_start": hit.subject_start,
                "subject_end": hit.subject_end,
                "identity": hit.identity,
                "coverage": hit.coverage,
                "e_value": hit.e_value,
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


def _clean_arg_token(token: str, fallback: str) -> str:
    """把空值标记或空白 token 归一化为可写回的确定性字符串。"""
    value = (token or "").strip()
    return fallback if not value or value == "." else value


def _parse_arg_subject(subject_id: str) -> tuple[str, str]:
    """从 ARG 库 subject 头部提取家族与等位元数据，不执行家族/等位判定。"""
    parts = [_clean_arg_token(part, "") for part in subject_id.split("|")]
    family = _clean_arg_token(parts[0] if parts else "", "unknown_arg")
    allele = _clean_arg_token(parts[1] if len(parts) > 1 else "", family)
    return family, allele


def _arg_hits_from_rows(
    contigs: List[LocalContig],
    rows: List[AlignmentRow],
) -> List[ARGHit]:
    """把比对行转换为 ARG 命中；query_id 对应 hit 的 probe_id。"""
    lengths = {contig.contig_id: max(1, len(contig.seq)) for contig in contigs}
    hits: List[ARGHit] = []
    for row in rows:
        start, end = sorted((row.query_start, row.query_end))
        identity = row.identity / 100.0 if row.identity > 1.0 else row.identity
        query_length = lengths.get(row.query_id, max(1, end - start + 1))
        family, allele = _parse_arg_subject(row.subject_id)
        hits.append(
            ARGHit(
                probe_id=_clean_arg_token(row.query_id, "unknown_query"),
                arg_family=family,
                allele=allele,
                query_start=start,
                query_end=end,
                subject_start=row.subject_start,
                subject_end=row.subject_end,
                identity=float(identity),
                coverage=min(1.0, (end - start + 1) / query_length),
                e_value=float(row.evalue),
            )
        )
    return hits


def search_arg_library(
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
) -> List[ARGHit]:
    """调用 blastn 检索 ARG 库并产出 ARGHit，不做家族/等位判定。

    兼容旧调用 ``search_arg_library(contig, rows)``：传入 LocalContig 与
    AlignmentRow 列表时不执行命令，只做对象转换。
    """
    if isinstance(query, LocalContig):
        if not isinstance(database, list):
            raise TypeError("LocalContig 调用需同时提供 list[AlignmentRow]")
        return _arg_hits_from_rows([query], database)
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
    return _arg_hits_from_rows(contigs, rows)


__all__ = [
    "ARGHit",
    "ARGAssignment",
    "ArgCall",
    "compute_coverage",
    "assign_arg",
    "batch_assign",
    "chained_coverage",
    "call_arg_family",
    "iter_arg_hits",
    "load_arg_hits",
    "write_arg_hits",
    "search_arg_library",
]

