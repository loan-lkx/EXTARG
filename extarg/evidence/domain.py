"""蛋白保守结构域注释证据的过滤、汇总与画像构建。"""

from __future__ import annotations

import enum
import tempfile
from collections.abc import Iterable, Iterator
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List

from extarg.assemble.contigs import LocalContig
from extarg.common.blast import AlignmentRow, BlastRunner, run_blastn
from extarg.common.fastx import read_fastx
from extarg.common.hmmer import HmmerDomainHit, HmmerRunner, parse_domtblout, run_hmmscan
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

_GENETIC_CODE = {
    "TTT": "F",
    "TTC": "F",
    "TTA": "L",
    "TTG": "L",
    "TCT": "S",
    "TCC": "S",
    "TCA": "S",
    "TCG": "S",
    "TAT": "Y",
    "TAC": "Y",
    "TAA": "*",
    "TAG": "*",
    "TGT": "C",
    "TGC": "C",
    "TGA": "*",
    "TGG": "W",
    "CTT": "L",
    "CTC": "L",
    "CTA": "L",
    "CTG": "L",
    "CCT": "P",
    "CCC": "P",
    "CCA": "P",
    "CCG": "P",
    "CAT": "H",
    "CAC": "H",
    "CAA": "Q",
    "CAG": "Q",
    "CGT": "R",
    "CGC": "R",
    "CGA": "R",
    "CGG": "R",
    "ATT": "I",
    "ATC": "I",
    "ATA": "I",
    "ATG": "M",
    "ACT": "T",
    "ACC": "T",
    "ACA": "T",
    "ACG": "T",
    "AAT": "N",
    "AAC": "N",
    "AAA": "K",
    "AAG": "K",
    "AGT": "S",
    "AGC": "S",
    "AGA": "R",
    "AGG": "R",
    "GTT": "V",
    "GTC": "V",
    "GTA": "V",
    "GTG": "V",
    "GCT": "A",
    "GCC": "A",
    "GCA": "A",
    "GCG": "A",
    "GAT": "D",
    "GAC": "D",
    "GAA": "E",
    "GAG": "E",
    "GGT": "G",
    "GGC": "G",
    "GGA": "G",
    "GGG": "G",
}

_COMPLEMENT = str.maketrans(
    "ACGTRYKMSWBDHVNacgtrykmswbdhvn",
    "TGCAYRMKSWVHDBNtgcayrmkswvhdbn",
)


class DomainSource(enum.Enum):
    """结构域注释来源枚举（当前 blastn marker 主用 PFAM/自定义来源；HMM 路线后可扩展）。"""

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


@dataclass(frozen=True)
class _Orf:
    """六框翻译得到的一条候选开放阅读框（核酸坐标为 0-based 半开区间）。"""

    orf_id: str
    contig_id: str
    amino_acids: str
    nt_start: int
    nt_end: int
    strand: str
    frame: int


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

    当前默认（且唯一实现）为 blastn 代表序列同源通路；不在此函数内执行 hmmer。
    兼容旧调用 ``search_domain_markers(contig, rows)``。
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


def _reverse_complement(sequence: str) -> str:
    """返回 IUPAC 兼容的反向互补序列。"""
    return sequence.translate(_COMPLEMENT)[::-1]


def _translate(sequence: str, frame: int) -> str:
    """按标准遗传密码翻译指定读框；未知密码子记为 X。"""
    amino_acids: list[str] = []
    for offset in range(frame, len(sequence) - 2, 3):
        codon = sequence[offset : offset + 3].upper()
        amino_acids.append(_GENETIC_CODE.get(codon, "X"))
    return "".join(amino_acids)


def _orf_interval(
    sequence_length: int,
    strand: str,
    frame: int,
    amino_start: int,
    amino_end: int,
) -> tuple[int, int]:
    """把读框内的氨基酸半开区间映射回 contig 核酸半开区间。"""
    if strand == "+":
        return frame + 3 * amino_start, frame + 3 * amino_end
    return (
        sequence_length - (frame + 3 * amino_end),
        sequence_length - (frame + 3 * amino_start),
    )


def _iter_orf_segments(
    contig_id: str,
    sequence: str,
    *,
    min_orf_aa: int,
    counter: Iterator[int],
) -> Iterator[_Orf]:
    """对单条 contig 做六框翻译，按终止符切分并产出足够长的 ORF。"""
    sequence_length = len(sequence)
    translated = (
        ("+", 0, _translate(sequence, 0)),
        ("+", 1, _translate(sequence, 1)),
        ("+", 2, _translate(sequence, 2)),
        ("-", 0, _translate(_reverse_complement(sequence), 0)),
        ("-", 1, _translate(_reverse_complement(sequence), 1)),
        ("-", 2, _translate(_reverse_complement(sequence), 2)),
    )
    safe_contig_id = "_".join(contig_id.split())
    for strand, frame, protein in translated:
        segment_start = 0
        for index, amino_acid in enumerate(protein):
            if amino_acid != "*":
                continue
            if index - segment_start >= min_orf_aa:
                nt_start, nt_end = _orf_interval(
                    sequence_length, strand, frame, segment_start, index
                )
                yield _Orf(
                    orf_id=f"orf{next(counter)}|{safe_contig_id}",
                    contig_id=contig_id,
                    amino_acids=protein[segment_start:index],
                    nt_start=nt_start,
                    nt_end=nt_end,
                    strand=strand,
                    frame=frame,
                )
            segment_start = index + 1
        if len(protein) - segment_start >= min_orf_aa:
            nt_start, nt_end = _orf_interval(
                sequence_length, strand, frame, segment_start, len(protein)
            )
            yield _Orf(
                orf_id=f"orf{next(counter)}|{safe_contig_id}",
                contig_id=contig_id,
                amino_acids=protein[segment_start:],
                nt_start=nt_start,
                nt_end=nt_end,
                strand=strand,
                frame=frame,
            )


def iter_orfs(contigs: Iterable[LocalContig], min_orf_aa: int = 20) -> Iterator[_Orf]:
    """对多条 contig 做六框翻译并惰性产出 ORF。"""
    if min_orf_aa < 1:
        raise ValueError(f"min_orf_aa 必须为正：{min_orf_aa}")
    counter = iter(range(10**12))
    for contig in contigs:
        yield from _iter_orf_segments(
            contig.contig_id,
            contig.seq,
            min_orf_aa=min_orf_aa,
            counter=counter,
        )


def _strip_pfam_version(accession: str) -> str:
    """去除 Pfam 登录号版本后缀（PF00069.28 -> PF00069）；缺省标记返回空串。"""
    token = _clean_domain_token(accession, "")
    if token == "-":
        return ""
    if token.startswith("PF") and "." in token:
        return token.split(".", 1)[0]
    return token


def _map_domain_interval(orf: _Orf, envelope_from: int, envelope_to: int) -> tuple[int, int]:
    """把 domtblout 在 ORF 蛋白上的包络坐标映射为 contig 1-based 闭区间。"""
    amino_start = max(0, envelope_from - 1)
    amino_end = min(len(orf.amino_acids), envelope_to)
    if amino_end <= amino_start:
        raise ValueError(
            f"无效的 domtblout 包络坐标：{envelope_from}-{envelope_to}"
        )
    if orf.strand == "+":
        dna_start = orf.nt_start + 3 * amino_start
        dna_end = orf.nt_start + 3 * amino_end
    else:
        dna_start = orf.nt_end - 3 * amino_end
        dna_end = orf.nt_end - 3 * amino_start
    return dna_start + 1, dna_end


def _domain_hits_from_hmmer(
    orfs: dict[str, _Orf] | dict[str, list[_Orf]],
    rows: Iterable[HmmerDomainHit],
) -> List[DomainHit]:
    """把 domtblout 记录映射为 contig 坐标系中的 DomainHit 并去重。"""
    best: dict[tuple[str, str, int, int], DomainHit] = {}
    for row in rows:
        targets = orfs.get(row.query_name)
        if targets is None:
            continue
        target_orfs = targets if isinstance(targets, list) else [targets]
        for orf in target_orfs:
            try:
                start, end = _map_domain_interval(orf, row.envelope_from, row.envelope_to)
            except ValueError:
                continue
            domain_id = _strip_pfam_version(row.target_accession) or row.target_name
            domain_name = _clean_domain_token(row.description or row.target_name, row.target_name)
            hit = DomainHit(
                contig_id=orf.contig_id,
                domain_id=domain_id,
                domain_name=domain_name,
                source=DomainSource.PFAM,
                start=start,
                end=end,
                evalue=float(row.independent_evalue),
                score=float(row.domain_score),
            )
            key = (hit.contig_id, hit.domain_id, hit.start, hit.end)
            current = best.get(key)
            if current is None or (hit.evalue, -hit.score) < (current.evalue, -current.score):
                best[key] = hit
    return sorted(
        best.values(),
        key=lambda hit: (hit.contig_id, hit.start, hit.end, hit.domain_id),
    )




def _deduplicate_orfs(orfs: list[_Orf]) -> tuple[list[_Orf], dict[str, list[_Orf]]]:
    reps: list[_Orf] = []
    mapping: dict[str, list[_Orf]] = {}
    index: dict[str, str] = {}
    for orf in orfs:
        rep_id = index.get(orf.amino_acids)
        if rep_id is None:
            index[orf.amino_acids] = orf.orf_id
            reps.append(orf)
            mapping[orf.orf_id] = [orf]
        else:
            mapping[rep_id].append(orf)
    return reps, mapping


def _chunked(items: list[_Orf], chunk_size: int) -> list[list[_Orf]]:
    size = max(1, int(chunk_size))
    return [items[i : i + size] for i in range(0, len(items), size)]


def _run_hmmscan_chunks(
    orfs: list[_Orf],
    *,
    hmm_db: Path,
    hmmscan: str | Path | None,
    threads: int,
    evalue: float,
    journal_path: str | Path | None,
    step: str,
    use_ga: bool,
    timeout: int | None,
    chunk_size: int,
    chunk_dir: Path | None,
    resume: bool,
) -> list[HmmerDomainHit]:
    runner = HmmerRunner(hmmscan=Path(hmmscan) if hmmscan is not None else None, threads=threads)
    chunks = _chunked(orfs, max(1, chunk_size))
    rows: list[HmmerDomainHit] = []
    work_dir = Path(chunk_dir) if chunk_dir is not None else None
    if work_dir is not None:
        work_dir.mkdir(parents=True, exist_ok=True)
    for idx, chunk in enumerate(chunks, start=1):
        if work_dir is not None:
            base = work_dir / f"chunk_{idx:05d}"
            faa = Path(f"{base}.faa")
            domtbl = Path(f"{base}.domtblout")
            done = Path(f"{base}.done")
            if resume and done.is_file() and domtbl.is_file():
                rows.extend(list(parse_domtblout(str(domtbl))))
                continue
            with faa.open("w", encoding="utf-8", newline="\n") as handle:
                for orf in chunk:
                    handle.write(f">{orf.orf_id}\n{orf.amino_acids}\n")
            rows.extend(
                run_hmmscan(
                    runner,
                    hmm_db,
                    faa,
                    domtbl,
                    threads=threads,
                    use_ga=use_ga,
                    evalue=evalue,
                    journal_path=str(journal_path) if journal_path is not None else None,
                    step=step,
                    timeout=timeout,
                )
            )
            done.write_text("ok\n", encoding="utf-8")
            continue

        temporary = tempfile.NamedTemporaryFile(
            mode="w",
            suffix=".fasta",
            prefix="extarg_orfs_",
            delete=False,
            encoding="utf-8",
            newline="\n",
        )
        orf_path = Path(temporary.name)
        try:
            for orf in chunk:
                temporary.write(f">{orf.orf_id}\n{orf.amino_acids}\n")
            temporary.close()
            rows.extend(
                run_hmmscan(
                    runner,
                    hmm_db,
                    orf_path,
                    None,
                    threads=threads,
                    use_ga=use_ga,
                    evalue=evalue,
                    journal_path=str(journal_path) if journal_path is not None else None,
                    step=step,
                    timeout=timeout,
                )
            )
        finally:
            if not temporary.closed:
                temporary.close()
            orf_path.unlink(missing_ok=True)
    return rows

def search_domain_hmm(
    query_fasta: str | Path,
    hmm_db: str | Path,
    *,
    hmmscan: str | Path | None = None,
    threads: int = 1,
    evalue: float = 1e-5,
    output: str | Path | None = None,
    journal_path: str | Path | None = None,
    step: str = "search",
    min_orf_aa: int = 20,
    use_ga: bool = True,
    timeout: int | None = None,
    chunk_size: int = 2000,
    chunk_dir: str | Path | None = None,
    resume: bool = True,
) -> List[DomainHit]:
    """用 Pfam-A HMM 扫描 contig 六框翻译产物并产出核酸坐标 DomainHit。

    ORF 使用标准遗传密码，按终止符切分；至少 ``min_orf_aa`` 个氨基酸才
    进入 hmmscan。domtblout 的蛋白包络坐标映射回 contig 1-based 闭区间，
    同时保留反向链上的正确顺序。``use_ga=True`` 时使用 Pfam 推荐的
    ``--cut_ga`` 阈值。``timeout`` 为 None 或 <=0 时不设硬超时。
    """
    contigs = _load_query_contigs(query_fasta)
    orfs = list(iter_orfs(contigs, min_orf_aa=min_orf_aa))
    if not orfs:
        return []
    reps, mapping = _deduplicate_orfs(orfs)
    rows = _run_hmmscan_chunks(
        reps,
        hmm_db=Path(hmm_db),
        hmmscan=hmmscan,
        threads=threads,
        evalue=evalue,
        journal_path=journal_path,
        step=step,
        use_ga=use_ga,
        timeout=timeout,
        chunk_size=chunk_size,
        chunk_dir=Path(chunk_dir) if chunk_dir is not None else None,
        resume=resume,
    )
    return _domain_hits_from_hmmer(mapping, rows)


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
    "search_domain_hmm",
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
