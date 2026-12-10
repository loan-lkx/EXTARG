"""EXTARG 流程编排：步骤分发、参数透传、日志与全链路产物契约。

db/（由 build-db 生成）
├── arg.*                      # ARG 库索引（探针提取与 ARG 比对校验双职能）
├── mge.*                      # MGE 库索引
├── mrg.*                      # MRG 库索引
├── taxonomy.*                 # 分类标记序列库索引
├── domain.*                   # 蛋白保守结构域 marker 库索引（blastn 通路）
└── journal.tsv                # 建库事件日志

run_dir/
├── journal.tsv                # 步骤日志
├── ref/                       # 旧版 ARG 参考序列索引，仅在独立 arg 库缺失时回退
├── probe.tsv                  # seed 探针结果
├── recruit.tsv                # 读段招募结果
├── queries.fasta              # 邻域延伸 query 序列
├── contigs.fasta              # 组装得到 contig
├── hits/
│   ├── arg_hits.tsv           # ARG 比对命中
│   ├── mge_hits.tsv           # MGE 命中
│   ├── mrg_hits.tsv           # 辅助耐药基因命中
│   ├── tax_hits.tsv           # 宿主物种分类证据
│   └── domain_hits.tsv        # 蛋白保守结构域命中
├── evidence/
│   └── synteny_profile.tsv    # 最终融合证据画像表
├── score/
│   ├── features.json
│   ├── attribution_result.tsv
│   └── confidence.json
└── report/
    ├── result.json
    ├── neighborhood.svg
    └── report.html

各 TSV/JSON 的具体字段由对应数据类定义；本模块只保证目录结构与读写接口稳定。
"""

# 全链路产物契约（与模块 docstring 保持一致，便于检索）：
# db/{arg,mge,mrg,taxonomy,domain}.*：五套上游检索库索引，由 build-db 构建。
# run_dir/journal.tsv：追加式步骤日志。
# run_dir/ref/：旧版 ARG 库前缀，仅为兼容历史调用保留。
# run_dir/probe.tsv：seed 探针结果。
# run_dir/recruit.tsv：读段招募结果。
# run_dir/queries.fasta：邻域延伸 query 序列。
# run_dir/contigs.fasta：局部组装得到的 contig。
# run_dir/assembly_report.json：局部组装质检报告。
# run_dir/search_queries.fasta：原始 reads 与局部 contig 的只读合并查询。
# run_dir/hits/arg_hits.tsv：ARG 比对命中。
# run_dir/hits/mge_hits.tsv：MGE 命中。
# run_dir/hits/mrg_hits.tsv：辅助耐药基因命中。
# run_dir/hits/tax_hits.tsv：宿主物种分类证据。
# run_dir/hits/domain_hits.tsv：蛋白保守结构域命中。
# run_dir/evidence/synteny_profile.tsv：最终融合证据画像表。
# run_dir/score/{features.json,attribution_result.tsv,confidence.json}：评分产物。
# run_dir/report/{result.json,neighborhood.svg,report.html}：报告产物。

from __future__ import annotations

import csv
import gzip
import shutil
import time
from pathlib import Path
from typing import Any, Callable, Optional

from extarg.common import hmmer, journal
from extarg.common.blast import BlastRunner

STEP_ORDER: tuple[str, ...] = (
    "probe",
    "mine",
    "assemble",
    "search",
    "evidence",
    "score",
    "report",
)
FULL_STEP_ORDER: tuple[str, ...] = ("build-db",) + STEP_ORDER + ("status",)

DEFAULT_ASSEMBLE_MIN_COVERAGE = 1
DEFAULT_ASSEMBLE_COVERAGE_RATIO = 0.1
DEFAULT_NEIGHBORHOOD_SIZE = 5000
DEFAULT_ASSEMBLE_MAX_TIP_LENGTH = 30
DEFAULT_ASSEMBLE_MAX_BUBBLE_LENGTH = 100

_DB_SPECS: tuple[tuple[str, str, str, str], ...] = (
    ("arg", "arg_fasta", "arg", "ARG 库"),
    ("taxonomy", "tax_marker_fasta", "taxonomy", "分类标记序列库"),
    ("domain", "domain_marker_fasta", "domain", "保守结构域库"),
    ("mge", "mge_panel", "mge", "MGE 库"),
    ("mrg", "mrg_panel", "mrg", "MRG 库"),
)


class PipelineError(RuntimeError):
    """流程调度层统一异常。"""


class PipelineStepError(PipelineError):
    """携带步骤名的可识别调度异常。"""

    def __init__(self, step: str, message: str) -> None:
        self.step = step
        super().__init__(f"步骤 {step} 失败：{message}")


def _as_path(value: Any) -> Path:
    """把字符串或 Path 参数统一转为 Path。"""
    return value if isinstance(value, Path) else Path(str(value))


def _run_dir(params: dict[str, Any]) -> Path:
    """解析样本运行目录，兼容显式 run_dir 与 workdir/sample 两种传参。"""
    if params.get("run_dir") is not None:
        return _as_path(params["run_dir"])
    if params.get("workdir") is not None and params.get("sample") is not None:
        return _as_path(params["workdir"]) / str(params["sample"])
    return Path.cwd()


def _journal_path(params: dict[str, Any]) -> Path:
    """返回运行目录下的 journal.tsv 路径。"""
    if params.get("journal") is not None:
        return _as_path(params["journal"])
    if params.get("db") is not None and params.get("sample") is None:
        return _as_path(params["db"]) / "journal.tsv"
    return _run_dir(params) / "journal.tsv"


def _is_valid_blast_db(prefix: Path, dbtype: str = "nucl") -> bool:
    """检查指定类型 blast 库是否已存在且非空。"""
    suffixes = {
        "nucl": (".nin", ".ndb", ".not", ".nto", ".njs"),
        "prot": (".phr", ".pin", ".psq", ".pjs", ".pog"),
    }
    if dbtype not in suffixes:
        raise ValueError(f"不支持的 dbtype：{dbtype!r}")
    return any(
        Path(f"{prefix}{suffix}").is_file() and Path(f"{prefix}{suffix}").stat().st_size > 0
        for suffix in suffixes[dbtype]
    )


def _load_local_contigs(path: Path) -> list[Any]:
    """把 contigs.fasta 转为证据画像所需的 LocalContig 列表。"""
    from extarg.assemble.contigs import LocalContig
    from extarg.common.fastx import read_fastx

    contigs: list[Any] = []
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


def _group_by_contig(items: list[Any]) -> dict[str, list[Any]]:
    """按 contig_id 字段分组；无该字段时按对象标识分组。"""
    grouped: dict[str, list[Any]] = {}
    for item in items:
        key = getattr(item, "contig_id", None)
        if key is None:
            key = f"object-{id(item)}"
        grouped.setdefault(str(key), []).append(item)
    return grouped


def _tax_candidate_to_assignment(candidate: Any) -> Any:
    """把 TaxonCandidate 降级为 TaxAssignment，供分类画像使用。"""
    from extarg.evidence.taxonomy import TaxAssignment, TaxRank

    name = candidate.species or candidate.replicon or candidate.accession
    rank = TaxRank.SPECIES if candidate.species else TaxRank.GENUS
    return TaxAssignment(
        rank=rank,
        taxon_name=name,
        taxon_id=candidate.accession,
        confidence=float(candidate.marker_support),
        method="candidate",
    )


def _configured_db_targets(
    params: dict[str, Any], db_dir: Path, domain_mode: str = "hmm"
) -> list[tuple[str, Path, Path, str]]:
    """解析已提供输入对应的检索库目标；未配置的库不参与本轮建库。"""
    arg_fasta = params.get("arg_fasta") or params.get("ref_fna")
    arg_prefix = "arg" if params.get("arg_fasta") else "ref"
    targets: list[tuple[str, Path, Path, str]] = []
    for name, key, prefix_name, label in _DB_SPECS:
        if name == "arg":
            prefix_name = arg_prefix
        if name == "domain" and domain_mode == "hmm":
            key = "domain_hmm"
            label = "Pfam-A HMM 库"
        value = arg_fasta if name == "arg" else params.get(key)
        if value is None or str(value) == "":
            continue
        targets.append((name, _as_path(value), db_dir / prefix_name, label))
    return targets


def _build_domain_hmm_db(
    params: dict[str, Any],
    source: Path,
    prefix: Path,
    log_path: str,
    *,
    force: bool,
) -> None:
    """解压/复制 HMM 到 db 目录并执行 hmmpress。"""
    prefix.parent.mkdir(parents=True, exist_ok=True)
    destination = Path(f"{prefix}.hmm")
    compressed = source.suffix.lower() == ".gz"
    if compressed:
        with gzip.open(source, "rb") as source_handle, destination.open("wb") as target_handle:
            shutil.copyfileobj(source_handle, target_handle, length=1024 * 1024)
    elif source.resolve() != destination.resolve():
        shutil.copyfile(source, destination)
    runner = hmmer.HmmerRunner(
        hmmpress=_as_path(params["hmmpress"]) if params.get("hmmpress") else None,
        threads=int(params.get("threads", 1)),
    )
    hmmer.run_hmmpress(
        runner,
        destination,
        journal_path=log_path,
        step="build-db",
        force=force,
        timeout=int(params.get("hmmpress_timeout", 7200)),
    )


def build_reference_db(params: dict[str, Any], *, force: bool | None = None) -> str:
    """构建五套检索库；已有有效库且未强制时逐库跳过。"""
    from extarg.common import blast

    effective_force = bool(params.get("force", False)) if force is None else force
    mrg_mode = str(params.get("mrg_mode", "blastx"))
    if mrg_mode not in ("blastn", "blastx"):
        raise PipelineStepError("build-db", f"不支持的 mrg_mode：{mrg_mode}")
    domain_mode = str(params.get("domain_mode", "hmm"))
    if domain_mode not in ("blastn", "hmm"):
        raise PipelineStepError("build-db", f"不支持的 domain_mode：{domain_mode}")

    def dbtype_for(name: str) -> str:
        return "prot" if name == "mrg" and mrg_mode == "blastx" else "nucl"

    def is_valid(name: str, prefix: Path) -> bool:
        if name == "domain" and domain_mode == "hmm":
            return hmmer.has_valid_index(Path(f"{prefix}.hmm"))
        return _is_valid_blast_db(prefix, dbtype_for(name))

    db_dir = _as_path(params["db"])
    log_path = str(_journal_path(params))
    targets = _configured_db_targets(params, db_dir, domain_mode)
    pending = [
        target for target in targets if effective_force or not is_valid(target[0], target[2])
    ]
    if not pending:
        return "skipped"

    runner = BlastRunner(
        blastn=_as_path(params["blastn"]) if params.get("blastn") else None,
        blastx=_as_path(params["blastx"]) if params.get("blastx") else None,
        makeblastdb=_as_path(params["makeblastdb"]) if params.get("makeblastdb") else None,
        threads=int(params.get("threads", 1)),
    )
    for name, fasta, prefix, label in pending:
        if not fasta.is_file():
            raise PipelineStepError("build-db", f"{label}输入不存在：{fasta}")
        detail = f"{name}:{prefix}"
        journal.log_start(log_path, "build-db", detail)
        try:
            if name == "domain" and domain_mode == "hmm":
                _build_domain_hmm_db(
                    params, fasta, prefix, log_path, force=effective_force
                )
            else:
                blast.run_makeblastdb(
                    runner,
                    fasta,
                    prefix,
                    dbtype=dbtype_for(name),
                    threads=runner.threads,
                    evalue=float(params.get("evalue", 1e-5)),
                    force=effective_force,
                    journal_path=log_path,
                    step="build-db",
                )
        except Exception as exc:
            error = (
                exc if isinstance(exc, PipelineError) else PipelineStepError("build-db", str(exc))
            )
            journal.log_fail(log_path, "build-db", detail)
            raise error from exc
        journal.log_complete(log_path, "build-db", detail)
    return "executed"


_PROBE_FIELDS: tuple[str, ...] = (
    "probe_id",
    "seq",
    "k",
    "source_ref",
    "position",
    "strand",
    "gc_content",
    "melting_temp",
    "ref_id",
    "hit_count",
    "unique",
    "coverage_span",
    "route",
)

_RECRUIT_FIELDS: tuple[str, ...] = (
    "read_id",
    "probe_id",
    "seed_hit_count",
    "cluster_count",
    "support",
    "query_id",
)


def _first_k(value: Any, default: int) -> int:
    """从 k-mer 列表参数中取第一个长度；非法值回退默认值。"""
    text = str(value if value not in (None, "") else default).split(",")[0].strip()
    try:
        number = int(text)
    except ValueError:
        return default
    return number if number > 0 else default


def _read_sequence_records(path: Path, step: str) -> list[Any]:
    """只读解析 FASTA/FASTQ；空输入或坏输入直接报步骤错误。"""
    from extarg.common.fastx import read_fastx

    if not path.is_file():
        raise PipelineStepError(step, f"输入序列文件不存在：{path}")
    try:
        records = list(read_fastx(str(path), min_len=1, max_n_ratio=1.0, trim_q=0))
    except Exception as exc:
        raise PipelineStepError(step, f"输入序列解析失败：{path}：{exc}") from exc
    if not records:
        raise PipelineStepError(step, f"输入序列为空：{path}")
    return records


def _resolve_input_fasta(params: dict[str, Any], run_dir: Path, step: str) -> Path:
    """解析 probe/mine 的 reads/contigs 输入路径，不写入原始文件。"""
    value = (
        params.get("input_fasta")
        or params.get("r1")
        or params.get("contigs")
        or run_dir / "contigs.fasta"
    )
    return _as_path(value)


def _resolve_ref_fasta(params: dict[str, Any], step: str) -> Path:
    """解析 ARG 参考 FASTA；只接受可直接读取的序列文件。"""
    value = (
        params.get("ref_db")
        or params.get("ref_fasta")
        or params.get("arg_fasta")
        or params.get("panel")
    )
    if value in (None, ""):
        raise PipelineStepError(step, "缺少 --ref-db / ARG 参考 FASTA 路径")
    path = _as_path(value)
    if not path.is_file():
        raise PipelineStepError(step, f"ARG 参考 FASTA 不存在：{path}")
    return path


def _write_tsv(path: Path, fields: tuple[str, ...], rows: list[dict[str, Any]]) -> None:
    """统一写出 EXTARG 自有字段的 TSV 表。"""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fields, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def _tsv_header_valid(path: Path, fields: tuple[str, ...]) -> bool:
    """检查 TSV 是否存在且表头与契约一致。"""
    try:
        with path.open("r", encoding="utf-8", newline="") as handle:
            header = next(csv.reader(handle, delimiter="\t"), None)
    except Exception:
        return False
    return header is not None and tuple(header) == fields


def _probe_outputs_valid(path: Path) -> bool:
    """probe.tsv 表头正确即视为有效产物。"""
    return path.is_file() and _tsv_header_valid(path, _PROBE_FIELDS)


def _recruit_outputs_valid(path: Path) -> bool:
    """recruit.tsv 表头正确即视为有效产物。"""
    return path.is_file() and _tsv_header_valid(path, _RECRUIT_FIELDS)


def _call_probe_design(ref_path: Path, params: dict[str, Any]) -> dict[str, Any]:
    """封装 seeds.build 的探针设计入口；不复制或修改其内部算法。"""
    from extarg.seeds import build as seed_build

    max_per_ref = int(params.get("max_probes_per_ref", 0) or 0) or None
    return seed_build.build_probes_from_fasta(
        str(ref_path),
        k=_first_k(params.get("k_long"), 31),
        w=int(params.get("minimizer_w", 1)),
        max_probes_per_ref=max_per_ref,
        max_homopolymer=int(params.get("max_homopolymer", 6)),
        min_gc=float(params.get("min_gc", 0.3)),
        max_gc=float(params.get("max_gc", 0.7)),
        require_unique=bool(params.get("require_unique_probe", True)),
        workers=max(1, int(params.get("threads", 1) or 1)),
    )


def _probe_rows(payload: dict[str, Any], params: dict[str, Any]) -> list[dict[str, Any]]:
    """把 seeds.build 返回的探针/覆盖对象格式化为 probe.tsv 行。"""
    coverages = {
        getattr(getattr(coverage, "probe", None), "probe_id", ""): coverage
        for coverage in payload.get("coverages") or []
    }
    rows: list[dict[str, Any]] = []
    for probe in payload.get("probes") or []:
        coverage = coverages.get(probe.probe_id)
        rows.append(
            {
                "probe_id": probe.probe_id,
                "seq": probe.seq,
                "k": probe.k,
                "source_ref": probe.source_ref,
                "position": probe.position,
                "strand": probe.strand,
                "gc_content": round(probe.gc_content, 6),
                "melting_temp": round(probe.melting_temp, 3),
                "ref_id": getattr(coverage, "ref_id", probe.source_ref),
                "hit_count": getattr(coverage, "hit_count", 0),
                "unique": getattr(coverage, "unique", False),
                "coverage_span": getattr(coverage, "coverage_span", 0),
                "route": str(params.get("probe_route", "long")),
            }
        )
    return rows


_MINE_INDEX: Any = None
_MINE_MIN_SUPPORT = 2


def _init_mine_worker(index: Any, min_support: int) -> None:
    import os

    global _MINE_INDEX, _MINE_MIN_SUPPORT
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    _MINE_INDEX = index
    _MINE_MIN_SUPPORT = min_support


def _mine_read_chunk(chunk: list[tuple[str, str]]) -> list[dict[str, Any]]:
    from extarg.seeds import index as seed_index

    rows: list[dict[str, Any]] = []
    for read_id, seq in chunk:
        grouped = seed_index.count_seed_hits_by_ref(_MINE_INDEX, seq)
        for probe_id, support in sorted(grouped.items()):
            if support < _MINE_MIN_SUPPORT:
                continue
            rows.append(
                {
                    "read_id": read_id,
                    "probe_id": probe_id,
                    "seed_hit_count": support,
                    "cluster_count": 1,
                    "support": support,
                    "query_id": f"{read_id}::{probe_id}",
                }
            )
    return rows


def _call_recruit_query(
    probe_path: Path, reads: list[Any], params: dict[str, Any]
) -> list[dict[str, Any]]:
    """封装 seeds.index 的闭环检索入口，不碰其未闭环的 recruit 分支桩。"""
    import multiprocessing as mp
    import os

    from extarg.common.fastx import FastxRecord
    from extarg.seeds import index as seed_index

    with probe_path.open("r", encoding="utf-8", newline="") as handle:
        probe_rows = [
            row
            for row in csv.DictReader(handle, delimiter="\t")
            if row.get("seq")
        ]
    probe_records = [
        FastxRecord(
            id=row["probe_id"], seq=row["seq"], qual=None, raw_id=row["probe_id"]
        )
        for row in probe_rows
    ]
    if not probe_records:
        raise PipelineStepError("mine", f"probe.tsv 无可用探针：{probe_path}")

    index = seed_index.build_minimizer_index(
        probe_records,
        k=_first_k(params.get("k_short"), 21),
        w=int(params.get("minimizer_w", 10)),
    )
    min_support = int(params.get("min_support", 2))
    threads = max(1, int(params.get("threads", 1) or 1))
    rows: list[dict[str, Any]] = []

    if threads <= 1 or len(reads) < 2000:
        for read in reads:
            grouped = seed_index.count_seed_hits_by_ref(index, read.seq)
            for probe_id, support in sorted(grouped.items()):
                if support < min_support:
                    continue
                rows.append(
                    {
                        "read_id": read.id,
                        "probe_id": probe_id,
                        "seed_hit_count": support,
                        "cluster_count": 1,
                        "support": support,
                        "query_id": f"{read.id}::{probe_id}",
                    }
                )
        return rows

    ctx_name = "fork" if "fork" in mp.get_all_start_methods() else None
    if ctx_name is None:
        # Non-fork platforms: keep sequential to avoid pickling the full index.
        for read in reads:
            grouped = seed_index.count_seed_hits_by_ref(index, read.seq)
            for probe_id, support in sorted(grouped.items()):
                if support < min_support:
                    continue
                rows.append(
                    {
                        "read_id": read.id,
                        "probe_id": probe_id,
                        "seed_hit_count": support,
                        "cluster_count": 1,
                        "support": support,
                        "query_id": f"{read.id}::{probe_id}",
                    }
                )
        return rows

    chunk_size = max(256, (len(reads) + threads * 8 - 1) // (threads * 8))
    chunks = [
        [(r.id, r.seq) for r in reads[i : i + chunk_size]]
        for i in range(0, len(reads), chunk_size)
    ]
    ctx = mp.get_context(ctx_name)
    # Avoid oversubscribing BLAS/OpenMP in worker processes.
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    with ctx.Pool(
        processes=threads, initializer=_init_mine_worker, initargs=(index, min_support)
    ) as pool:
        for part in pool.imap(_mine_read_chunk, chunks, chunksize=1):
            rows.extend(part)
    return rows


def _write_queries(path: Path, reads: list[Any], query_ids: set[str]) -> None:
    """把命中的 reads 写成送检 FASTA；每条 read 只保留一次。"""
    path.parent.mkdir(parents=True, exist_ok=True)
    seen: set[str] = set()
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        for read in reads:
            if read.id not in query_ids or read.id in seen:
                continue
            seen.add(read.id)
            handle.write(f">{read.id}\n{read.seq}\n")


def _run_probe(params: dict[str, Any]) -> None:
    """probe 步：调用 seeds 探针设计入口并写出 probe.tsv。"""
    run_dir = _run_dir(params)
    output = _as_path(
        params.get("probe_output") or params.get("probe") or run_dir / "probe.tsv"
    )
    overwrite = bool(params.get("overwrite_probe", False))
    if not overwrite and _probe_outputs_valid(output):
        return

    _read_sequence_records(_resolve_input_fasta(params, run_dir, "probe"), "probe")
    ref_path = _resolve_ref_fasta(params, "probe")
    try:
        payload = _call_probe_design(ref_path, params)
        rows = _probe_rows(payload, params)
    except PipelineStepError:
        raise
    except Exception as exc:
        raise PipelineStepError("probe", f"探针设计调用失败：{exc}") from exc
    if not rows:
        raise PipelineStepError("probe", f"未生成有效探针：{ref_path}")
    _write_tsv(output, _PROBE_FIELDS, rows)
    params["probe"] = str(output)


def _run_mine(params: dict[str, Any]) -> None:
    """mine 步：调用 seeds 索引检索入口并写出 recruit.tsv 与送检 FASTA。"""
    run_dir = _run_dir(params)
    output = _as_path(
        params.get("mine_output") or params.get("recruit") or run_dir / "recruit.tsv"
    )
    overwrite = bool(params.get("overwrite_mine", False))
    if not overwrite and _recruit_outputs_valid(output):
        return

    probe_path = _as_path(params.get("probe") or run_dir / "probe.tsv")
    if not _probe_outputs_valid(probe_path):
        raise PipelineStepError("mine", f"有效 probe.tsv 不存在：{probe_path}")
    reads_path = _resolve_input_fasta(params, run_dir, "mine")
    reads = _read_sequence_records(reads_path, "mine")
    try:
        rows = _call_recruit_query(probe_path, reads, params)
    except PipelineStepError:
        raise
    except Exception as exc:
        raise PipelineStepError("mine", f"读段招募调用失败：{exc}") from exc

    _write_tsv(output, _RECRUIT_FIELDS, rows)
    queries_path = run_dir / "queries.fasta"
    _write_queries(queries_path, reads, {row["read_id"] for row in rows})
    params["recruit"] = str(output)
    params["queries"] = str(queries_path)
    params["contigs"] = str(queries_path)


def _arg_db_prefix(db_dir: Path) -> Path:
    """优先使用独立 ARG 库，旧 ref 库仅在独立库缺失时回退。"""
    arg_prefix = db_dir / "arg"
    legacy_prefix = db_dir / "ref"
    if _is_valid_blast_db(arg_prefix) or not _is_valid_blast_db(legacy_prefix):
        return arg_prefix
    return legacy_prefix


def _load_probe_rows(path: Path) -> list[Any]:
    """从 probe.tsv 读取 seed 探针对象。"""
    from extarg.seeds.probe import Probe

    probes: list[Any] = []
    with path.open("r", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            try:
                probes.append(
                    Probe(
                        seq=row["seq"],
                        k=int(row["k"]),
                        source_ref=row["source_ref"],
                        position=int(row["position"]),
                        strand=row["strand"],
                    )
                )
            except (KeyError, TypeError, ValueError):
                continue
    return probes


def _recruited_probe_ids(path: Path) -> Optional[set[str]]:
    """读取 mine 招募到的 probe_id；文件缺失时返回 None。"""
    if not path.is_file():
        return None
    ids: set[str] = set()
    with path.open("r", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            probe_id = row.get("probe_id")
            if probe_id:
                ids.add(probe_id)
    return ids


_NEIGHBOR_SOURCE_KEYS = ("r1", "r2", "input_fasta")
_TAX_PROFILE_SUPPORT_LENGTH = 2000


def _neighbor_read_sources(params: dict[str, Any], exclude: Path) -> list[Path]:
    """收集可用于邻域扩展的原始 reads 路径，去重并排除种子文件。"""
    sources: list[Path] = []
    seen: set[str] = set()
    for key in _NEIGHBOR_SOURCE_KEYS:
        value = params.get(key)
        if value in (None, ""):
            continue
        path = _as_path(value)
        if not path.is_file() or path.resolve() == exclude.resolve():
            continue
        marker = str(path.resolve())
        if marker in seen:
            continue
        seen.add(marker)
        sources.append(path)
    return sources


def _apply_neighborhood(
    params: dict[str, Any], run_dir: Path, seed_path: Path
) -> Path:
    """按需从种子读段向外招募邻近 reads，返回供组装使用的 FASTA。"""
    from extarg.seeds.neighborhood import expand_neighborhood

    sources = _neighbor_read_sources(params, seed_path)
    if not sources:
        raise PipelineStepError(
            "assemble",
            "启用 --neighbor-radius 需提供 --r1/--r2/--input-fasta 作为邻域读段来源，"
            "且不能与种子 queries.fasta 相同",
        )
    max_reads = params.get("max_neighbor_reads")
    output = _as_path(
        params.get("neighbor_reads_output") or run_dir / "neighborhood_reads.fasta"
    )
    try:
        result = expand_neighborhood(
            seed_path,
            sources,
            output,
            k=int(params.get("neighbor_k") or _first_k(params.get("k_long"), 31)),
            flank=int(params["neighbor_flank"]) if params.get("neighbor_flank") else None,
            min_support=int(params.get("neighbor_min_support", 2) or 2),
            max_rounds=int(params.get("neighbor_radius", 0) or 0),
            max_reads=int(max_reads) if max_reads else None,
        )
    except ValueError as exc:
        raise PipelineStepError("assemble", f"邻域扩展失败：{exc}") from exc
    params["neighbor_reads"] = str(result.output)
    return result.output


def _assemble_start_detail(params: dict[str, Any]) -> str:
    """生成 assemble 步骤开始时的 journal 摘要。"""
    run_dir = _run_dir(params)
    reads = _as_path(
        params.get("queries") or _resolve_input_fasta(params, run_dir, "assemble")
    )
    output = _as_path(params.get("assemble_output") or run_dir / "contigs.fasta")
    return (
        f"input={reads}; output={output}; "
        f"kmer_size={params.get('kmer_size', 'auto')}; "
        f"min_coverage={params.get('min_coverage', DEFAULT_ASSEMBLE_MIN_COVERAGE)}; "
        f"neighborhood_size={params.get('neighborhood_size', DEFAULT_NEIGHBORHOOD_SIZE)}"
    )


def _format_journal_detail(detail: Any) -> str:
    """把步骤返回的字典格式化为 journal detail。"""
    if not isinstance(detail, dict):
        return ""
    return "; ".join(f"{key}={value}" for key, value in sorted(detail.items()))


_ASSEMBLE_GRAPH: Any = None
_ASSEMBLE_READS: Any = None
_ASSEMBLE_RADIUS = 5000
_ASSEMBLE_CONSTRAINT: Any = None


def _init_assemble_worker(
    graph: Any, reads: Any, radius: int, constraint: Any
) -> None:
    """在 fork 子进程或串行路径中注入只读组装上下文。"""
    import os

    global _ASSEMBLE_GRAPH, _ASSEMBLE_READS, _ASSEMBLE_RADIUS, _ASSEMBLE_CONSTRAINT
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    _ASSEMBLE_GRAPH = graph
    _ASSEMBLE_READS = reads
    _ASSEMBLE_RADIUS = int(radius)
    _ASSEMBLE_CONSTRAINT = constraint


def _assemble_single_probe(probe: Any) -> Any:
    """对单个 probe 执行局部延伸，失败返回 None。"""
    from extarg.assemble.contigs import extract_neighborhood
    from extarg.assemble.walk import SeedNotFoundError, extend_from_seed
    from extarg.common.fastx import SequenceRecord

    graph = _ASSEMBLE_GRAPH
    if graph.k <= 1 or len(probe.seq) < graph.k:
        return None
    seed = SequenceRecord(identifier=probe.probe_id, sequence=probe.seq)
    try:
        extension = extend_from_seed(
            seed,
            _ASSEMBLE_READS,
            _ASSEMBLE_RADIUS,
            _ASSEMBLE_CONSTRAINT,
            graph=graph,
        )
    except SeedNotFoundError:
        return None
    position = extension.contig.sequence.find(probe.seq)
    if position < 0:
        return None
    local = extract_neighborhood(
        extension.contig, position, _ASSEMBLE_RADIUS, len(probe.seq)
    )
    local.coverage = extension.coverage
    local.incomplete = extension.incomplete
    return local


def _assemble_probe_chunk(chunk: list[Any]) -> list[Any]:
    """按原顺序处理一个 probe 分块，返回局部 contig 或 None。"""
    return [_assemble_single_probe(probe) for probe in chunk]


def _run_assemble(params: dict[str, Any]) -> dict[str, Any]:
    """assemble 步：对召回 seed 做局部双向延伸并写出 contig 与质检报告。"""
    from extarg.assemble.contigs import write_contigs
    from extarg.assemble.graph import (
        DEFAULT_KMER_SIZE,
        build_de_bruijn,
        resolve_bubbles,
        trim_tips,
    )
    from extarg.assemble.pathex import PathConstraint

    started = time.perf_counter()
    run_dir = _run_dir(params)
    reads_path = _as_path(
        params.get("queries") or _resolve_input_fasta(params, run_dir, "assemble")
    )
    output = _as_path(params.get("assemble_output") or run_dir / "contigs.fasta")
    report = _as_path(params.get("assembly_report") or run_dir / "assembly_report.json")
    probe_path = _as_path(params.get("probe") or run_dir / "probe.tsv")
    recruit_path = _as_path(params.get("recruit") or run_dir / "recruit.tsv")
    overwrite = bool(params.get("overwrite_assemble", False))

    params["assembled_contigs"] = str(output)
    if not overwrite and output.is_file() and report.is_file():
        return {
            "input": str(reads_path),
            "output": str(output),
            "elapsed_s": 0.0,
            "seed_success": 0,
            "seed_failed": 0,
            "status": "skipped",
        }
    if not reads_path.is_file():
        raise PipelineStepError("assemble", f"输入序列不存在：{reads_path}")
    if not _probe_outputs_valid(probe_path):
        raise PipelineStepError("assemble", f"有效 probe.tsv 不存在：{probe_path}")

    if int(params.get("neighbor_radius", 0) or 0) > 0:
        reads_path = _apply_neighborhood(params, run_dir, reads_path)

    kmer_size = int(params.get("kmer_size") or _first_k(params.get("k_long", DEFAULT_KMER_SIZE), DEFAULT_KMER_SIZE))
    min_coverage = max(1, int(params.get("min_coverage", DEFAULT_ASSEMBLE_MIN_COVERAGE)))
    neighborhood_size = max(
        1, int(params.get("neighborhood_size", DEFAULT_NEIGHBORHOOD_SIZE))
    )
    graph = build_de_bruijn(reads_path, k=kmer_size)
    graph = trim_tips(
        graph,
        min_coverage=min_coverage,
        max_tip_length=DEFAULT_ASSEMBLE_MAX_TIP_LENGTH,
    )
    resolution = resolve_bubbles(
        graph, max_bubble_length=DEFAULT_ASSEMBLE_MAX_BUBBLE_LENGTH
    )
    graph = resolution.graph
    constraint = PathConstraint(
        mate_distance=neighborhood_size,
        coverage_ratio=DEFAULT_ASSEMBLE_COVERAGE_RATIO,
        flank_coverage=min_coverage,
    )
    recruited = _recruited_probe_ids(recruit_path)
    selected = [
        probe
        for probe in _load_probe_rows(probe_path)
        if recruited is None or probe.probe_id in recruited
    ]

    contigs = []
    failed = 0
    threads = max(1, int(params.get("threads", 1) or 1))
    if threads > 1 and len(selected) > threads:
        from extarg.common.parallel import chunked, ordered_map

        chunk_size = max(1, (len(selected) + threads * 8 - 1) // (threads * 8))
        results = ordered_map(
            _assemble_probe_chunk,
            chunked(selected, chunk_size),
            threads,
            initializer=_init_assemble_worker,
            initargs=(graph, reads_path, neighborhood_size, constraint),
        )
        for part in results:
            for local in part:
                if local is None:
                    failed += 1
                else:
                    contigs.append(local)
    else:
        _init_assemble_worker(graph, reads_path, neighborhood_size, constraint)
        for probe in selected:
            local = _assemble_single_probe(probe)
            if local is None:
                failed += 1
            else:
                contigs.append(local)

    write_contigs(
        output,
        contigs,
        report_path=report,
        seed_success=len(contigs),
        seed_failed=failed,
    )
    elapsed = round(time.perf_counter() - started, 3)
    return {
        "input": str(reads_path),
        "output": str(output),
        "report": str(report),
        "elapsed_s": elapsed,
        "seed_success": len(contigs),
        "seed_failed": failed,
        "ambiguous": str(resolution.ambiguous).lower(),
        "status": "executed",
    }


def _build_search_queries(run_dir: Path, original: Any, assembled: Any) -> Path:
    """把原始 reads 与组装 contig 合并为只读查询 FASTA，不修改来源文件。"""
    from extarg.common.fastx import read_fastx

    combined = run_dir / "search_queries.fasta"
    seen: set[str] = set()
    with combined.open("w", encoding="utf-8", newline="\n") as handle:
        for source in (original, assembled):
            path = _as_path(source)
            if not path.is_file() or path.resolve() == combined.resolve():
                continue
            for record in read_fastx(str(path), min_len=1, max_n_ratio=1.0, trim_q=0):
                identifier = record.id
                suffix = 1
                while identifier in seen:
                    identifier = f"{record.id}__dup{suffix}"
                    suffix += 1
                seen.add(identifier)
                handle.write(f">{identifier}\n{record.seq}\n")
    return combined


def _materialize_tax_query(
    query: Any, run_dir: Path, max_queries: int | None
) -> Path:
    """把 FASTQ/FASTA 查询统一为 blastn 可用的纯 FASTA，可按上限截断。"""
    from extarg.common.fastx import read_fastx

    source = _as_path(query)
    if not source.is_file():
        raise PipelineStepError("search", f"tax 样本级查询不存在：{source}")
    if source.suffix.lower() in (".fa", ".fasta", ".fna"):
        return source
    output = run_dir / "tax_profile_queries.fasta"
    output.parent.mkdir(parents=True, exist_ok=True)
    written = 0
    with output.open("w", encoding="utf-8", newline="\n") as handle:
        for record in read_fastx(str(source), min_len=1, max_n_ratio=1.0, trim_q=0):
            handle.write(f">{record.id}\n{record.seq}\n")
            written += 1
            if max_queries is not None and written >= max_queries:
                break
    return output


def _candidate_domain_contig_ids(params: dict[str, Any], hits_dir: Path) -> set[str] | None:
    from extarg.evidence import arg, mge, mrg, taxonomy

    tax_enabled = params.get("tax")
    if tax_enabled is None:
        tv = params.get("taxonomy", True)
        tax_enabled = tv if isinstance(tv, bool) else True
    loaders = []
    if params.get("arg", True):
        loaders.append((hits_dir / "arg_hits.tsv", arg.load_arg_hits, "probe_id"))
    if params.get("mge", True):
        loaders.append((hits_dir / "mge_hits.tsv", mge.load_mge_hits, "contig_id"))
    if params.get("mrg", True):
        loaders.append((hits_dir / "mrg_hits.tsv", mrg.load_mrg_hits, "contig_id"))
    if tax_enabled:
        loaders.append((hits_dir / "tax_hits.tsv", taxonomy.load_tax_hits, "accession"))

    seen_any = False
    ids: set[str] = set()
    for path, loader, field in loaders:
        if not path.is_file():
            continue
        seen_any = True
        for hit in loader(path):
            value = getattr(hit, field, None)
            if value:
                ids.add(str(value))
    return ids if seen_any else None


def _materialize_domain_query(
    contigs_path: Path, candidate_ids: set[str], run_dir: Path
) -> Path:
    from extarg.common.fastx import read_fastx

    output = run_dir / "domain_query.fasta"
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", encoding="utf-8", newline="\n") as handle:
        for record in read_fastx(str(contigs_path), min_len=1, max_n_ratio=1.0, trim_q=0):
            if record.id in candidate_ids:
                handle.write(f">{record.id}\n{record.seq}\n")
    return output


def _candidate_domain_contig_ids(params: dict[str, Any], hits_dir: Path) -> set[str] | None:
    from extarg.evidence import arg, mge, mrg, taxonomy

    tax_enabled = params.get("tax")
    if tax_enabled is None:
        tv = params.get("taxonomy", True)
        tax_enabled = tv if isinstance(tv, bool) else True
    loaders = []
    if params.get("arg", True):
        loaders.append((hits_dir / "arg_hits.tsv", arg.load_arg_hits, "probe_id"))
    if params.get("mge", True):
        loaders.append((hits_dir / "mge_hits.tsv", mge.load_mge_hits, "contig_id"))
    if params.get("mrg", True):
        loaders.append((hits_dir / "mrg_hits.tsv", mrg.load_mrg_hits, "contig_id"))
    if tax_enabled:
        loaders.append((hits_dir / "tax_hits.tsv", taxonomy.load_tax_hits, "accession"))

    seen_any = False
    ids: set[str] = set()
    for path, loader, field in loaders:
        if not path.is_file():
            continue
        seen_any = True
        for hit in loader(path):
            value = getattr(hit, field, None)
            if value:
                ids.add(str(value))
    return ids if seen_any else None


def _materialize_domain_query(
    contigs_path: Path, candidate_ids: set[str], run_dir: Path
) -> Path:
    from extarg.common.fastx import read_fastx

    output = run_dir / "domain_query.fasta"
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", encoding="utf-8", newline="\n") as handle:
        for record in read_fastx(str(contigs_path), min_len=1, max_n_ratio=1.0, trim_q=0):
            if record.id in candidate_ids:
                handle.write(f">{record.id}\n{record.seq}\n")
    return output


def _run_search(params: dict[str, Any]) -> None:
    """search ????????????? hits TSV?"""
    from extarg.evidence import arg, domain, mge, mrg, taxonomy

    run_dir = _run_dir(params)
    contigs_path = _as_path(params.get("contigs") or run_dir / "contigs.fasta")
    if not contigs_path.is_file():
        raise PipelineStepError("search", f"contigs.fasta ????{contigs_path}")
    db_dir = _as_path(params["db"])
    hits_dir = _as_path(params.get("hits_dir") or run_dir / "hits")
    hits_dir.mkdir(parents=True, exist_ok=True)
    runner = BlastRunner(
        blastn=_as_path(params["blastn"]) if params.get("blastn") else None,
        blastx=_as_path(params["blastx"]) if params.get("blastx") else None,
        makeblastdb=_as_path(params["makeblastdb"]) if params.get("makeblastdb") else None,
        threads=int(params.get("threads", 1)),
    )
    common = {
        "runner": runner,
        "threads": runner.threads,
        "evalue": float(params.get("evalue", 1e-5)),
        "journal_path": str(_journal_path(params)),
        "step": "search",
        "blastn": runner.blastn,
    }
    mrg_mode = str(params.get("mrg_mode", "blastx"))
    if mrg_mode not in ("blastn", "blastx"):
        raise PipelineStepError("search", f"???? mrg_mode?{mrg_mode}")
    mrg_common = dict(common)
    mrg_common.update({"mrg_mode": mrg_mode, "blastx": runner.blastx})

    if params.get("arg", True):
        arg_hits = arg.search_arg_library(contigs_path, _arg_db_prefix(db_dir), **common)
        arg.write_arg_hits(arg_hits, hits_dir / "arg_hits.tsv")
    if params.get("mge", True):
        mge_hits = mge.search_mge_library(contigs_path, db_dir / "mge", **common)
        mge.write_mge_hits(mge_hits, hits_dir / "mge_hits.tsv")
    if params.get("mrg", True):
        mrg_hits = mrg.search_mrg_panel(contigs_path, db_dir / "mrg", **mrg_common)
        mrg.write_mrg_hits(mrg_hits, hits_dir / "mrg_hits.tsv")
    tax_enabled = params.get("tax")
    if tax_enabled is None:
        tv = params.get("taxonomy", True)
        tax_enabled = tv if isinstance(tv, bool) else True
    if tax_enabled:
        taxonomy_map = (
            params.get("taxonomy_map")
            or params.get("taxonomy_tsv")
            or params.get("taxonomy")
        )
        if not isinstance(taxonomy_map, (str, Path)):
            taxonomy_map = None
        tax_hits = taxonomy.search_taxonomy_markers(
            contigs_path,
            db_dir / "taxonomy",
            taxonomy=str(taxonomy_map) if taxonomy_map else None,
            **common,
        )
        taxonomy.write_tax_hits(tax_hits, hits_dir / "tax_hits.tsv")

        if params.get("tax_profile", False):
            profile_query = (
                params.get("tax_profile_query")
                or params.get("input_fasta")
                or params.get("r1")
            )
            if profile_query is None:
                raise PipelineStepError(
                    "search",
                    "?? --tax-profile ??? --tax-profile-query ? --input-fasta/--r1",
                )
            max_queries = params.get("tax_profile_max_queries")
            materialized = _materialize_tax_query(
                profile_query,
                run_dir,
                int(max_queries) if max_queries else None,
            )
            profile_hits = taxonomy.search_taxonomy_markers(
                materialized,
                db_dir / "taxonomy",
                taxonomy=str(taxonomy_map) if taxonomy_map else None,
                support_length_cap=_TAX_PROFILE_SUPPORT_LENGTH,
                **common,
            )
            taxonomy.write_sample_tax_profile(
                taxonomy.build_sample_tax_profile(profile_hits),
                hits_dir / "tax_profile.tsv",
            )
    if params.get("domain", True):
        domain_scope = str(params.get("domain_scope", "candidate"))
        if domain_scope not in ("candidate", "all"):
            raise PipelineStepError("search", f"???? domain_scope?{domain_scope}")
        domain_query = contigs_path
        if domain_scope == "candidate":
            candidate_ids = _candidate_domain_contig_ids(params, hits_dir)
            if candidate_ids:
                domain_query = _materialize_domain_query(contigs_path, candidate_ids, run_dir)
            elif candidate_ids is not None:
                domain_query = _materialize_domain_query(contigs_path, set(), run_dir)
        domain_mode = str(params.get("domain_mode", "hmm"))
        if domain_mode == "hmm":
            domain_hits = domain.search_domain_hmm(
                domain_query,
                db_dir / "domain.hmm",
                hmmscan=_as_path(params["hmmscan"]) if params.get("hmmscan") else None,
                threads=runner.threads,
                evalue=float(params.get("evalue", 1e-5)),
                journal_path=str(_journal_path(params)),
                step="search",
                min_orf_aa=int(params.get("domain_min_orf_aa", 20)),
                use_ga=bool(params.get("domain_hmm_cut_ga", True)),
                timeout=int(params.get("hmmscan_timeout", 0)),
                chunk_size=int(params.get("domain_chunk_size", 2000)),
                chunk_dir=_as_path(params.get("domain_chunk_dir") or hits_dir / "domain_chunks"),
                resume=bool(params.get("domain_resume", True)),
            )
        elif domain_mode == "blastn":
            domain_hits = domain.search_domain_markers(
                domain_query, db_dir / "domain", **common
            )
        else:
            raise PipelineStepError("search", f"???? domain_mode?{domain_mode}")
        domain.write_domain_hits(domain_hits, hits_dir / "domain_hits.tsv")


def _run_evidence(params: dict[str, Any]) -> None:
    """evidence 步：读取 hits 与 contigs，写出融合画像 TSV。"""
    from extarg.evidence import arg, domain, mge, mrg, synteny, taxonomy

    run_dir = _run_dir(params)
    contigs_path = _as_path(params.get("contigs") or run_dir / "contigs.fasta")
    if not contigs_path.is_file():
        raise PipelineStepError("evidence", f"contigs.fasta 不存在：{contigs_path}")
    hits_dir = _as_path(params.get("hits_dir") or run_dir / "hits")
    output = _as_path(params.get("output") or run_dir / "evidence" / "synteny_profile.tsv")

    contigs = _load_local_contigs(contigs_path)
    arg_hits = arg.load_arg_hits(hits_dir / "arg_hits.tsv")
    mge_hits = mge.load_mge_hits(hits_dir / "mge_hits.tsv")
    mrg_hits = mrg.load_mrg_hits(hits_dir / "mrg_hits.tsv")
    tax_hits = taxonomy.load_tax_hits(hits_dir / "tax_hits.tsv")
    domain_hits = domain.load_domain_hits(hits_dir / "domain_hits.tsv")

    mge_profiles = {p.contig_id: p for p in mge.build_mge_profiles(contigs, _group_by_contig(mge_hits))}
    mrg_profiles = {p.contig_id: p for p in mrg.build_mrg_profiles(contigs, _group_by_contig(mrg_hits))}
    assignments: dict[str, list[Any]] = {}
    for candidate in tax_hits:
        assignments.setdefault(candidate.accession, []).append(
            _tax_candidate_to_assignment(candidate)
        )
    tax_profiles = {
        p.contig_id: p
        for p in taxonomy.build_tax_profiles(contigs, assignments)
    }
    domain_profiles = {
        p.contig_id: p
        for p in domain.build_domain_profiles(contigs, _group_by_contig(domain_hits))
    }
    profiles = synteny.build_synteny_profiles(
        contigs, mge_profiles, mrg_profiles, tax_profiles, domain_profiles
    )
    synteny.write_synteny_profiles(profiles, output)
    _ = arg_hits


def _score_outputs_valid(score_dir: Path) -> bool:
    """检查 score 三份产物是否存在且格式可读。"""
    import json

    from extarg.score import attribution

    try:
        attribution.load_attribution_results(score_dir / "attribution_result.tsv")
        json.loads((score_dir / "features.json").read_text(encoding="utf-8"))
        json.loads((score_dir / "confidence.json").read_text(encoding="utf-8"))
    except Exception:
        return False
    return True


def _run_score(params: dict[str, Any]) -> None:
    """score 步：融合五类 hits 与 evidence 画像，写出三份评分产物。"""
    from extarg.evidence import arg, domain, mge, mrg, synteny, taxonomy
    from extarg.score import attribution, feature_export
    from extarg.score.features import load_validation_set

    run_dir = _run_dir(params)
    hits_dir = _as_path(params.get("hits_dir") or run_dir / "hits")
    score_dir = _as_path(
        params.get("score_dir") or params.get("output_dir") or run_dir / "score"
    )
    synteny_path = _as_path(
        params.get("synteny_profile")
        or params.get("synteny")
        or run_dir / "evidence" / "synteny_profile.tsv"
    )
    if not bool(params.get("overwrite_score", False)) and _score_outputs_valid(score_dir):
        return

    arg_hits = arg.load_arg_hits(hits_dir / "arg_hits.tsv")
    mge_hits = mge.load_mge_hits(hits_dir / "mge_hits.tsv")
    mrg_hits = mrg.load_mrg_hits(hits_dir / "mrg_hits.tsv")
    tax_hits = taxonomy.load_tax_hits(hits_dir / "tax_hits.tsv")
    domain_hits = domain.load_domain_hits(hits_dir / "domain_hits.tsv")
    profiles = synteny.load_synteny_profiles(synteny_path)

    bundles = attribution.merge_all_evidence(
        arg_hits, mge_hits, mrg_hits, tax_hits, domain_hits, profiles
    )
    records = attribution.assign_argin_locus(
        bundles, arg_panel=params.get("arg_panel")
    )
    validation_records = load_validation_set(params.get("validation_set"))
    score_dir.mkdir(parents=True, exist_ok=True)

    attribution.write_attribution_results(
        records, score_dir / "attribution_result.tsv"
    )
    log_path = str(_journal_path(params))
    feature_export.dump_features_json(
        bundles,
        records,
        score_dir / "features.json",
        sample=str(params.get("sample", "")),
        arg_panel=params.get("arg_panel"),
        journal_path=log_path,
    )
    summary = feature_export.compute_confidence_summary(
        records,
        score_dir / "confidence.json",
        sample=str(params.get("sample", "")),
        bundles=bundles,
        validation_records=validation_records,
        arg_panel=params.get("arg_panel"),
        journal_path=log_path,
    )
    journal.log_complete(
        log_path,
        "score",
        f"candidates={len(records)};high={summary['locus']['high_confidence_count']}",
    )


def _run_report(params: dict[str, Any]) -> None:
    """report 步：读取 score 产物并写出 report 三份文件。"""
    from extarg import report as report_module

    run_dir = _run_dir(params)
    overwrite = bool(params.get("overwrite_report", False))
    if not overwrite and report_module.report_outputs_valid(run_dir):
        return
    report_module.render_report(run_dir, overwrite=overwrite)


_STEP_HANDLERS: dict[str, Callable[[dict[str, Any]], Any]] = {
    "probe": _run_probe,
    "mine": _run_mine,
    "assemble": _run_assemble,
    "search": _run_search,
    "evidence": _run_evidence,
    "score": _run_score,
    "report": _run_report,
}


def dispatch_step(step: str, params: dict[str, Any], *, force: bool = False) -> str:
    """按步骤名分发；已完成或失败步骤默认跳过，返回 executed/skipped/queried。"""
    if step not in FULL_STEP_ORDER:
        raise PipelineStepError(step, f"未知步骤，可用步骤：{', '.join(FULL_STEP_ORDER)}")
    if step == "build-db":
        return build_reference_db(params, force=force)
    if step == "status":
        show_status(params)
        return "queried"

    log_path = str(_journal_path(params))
    if not force:
        status = journal.last_status(log_path, step)
        if status == journal.COMPLETED:
            return "skipped"

    start_detail = _assemble_start_detail(params) if step == "assemble" else ""
    journal.log_start(log_path, step, start_detail)
    try:
        detail = _STEP_HANDLERS[step](params)
    except PipelineStepError as exc:
        journal.log_fail(log_path, step, str(exc))
        raise
    except Exception as exc:
        error = PipelineStepError(step, str(exc))
        journal.log_fail(log_path, step, str(error))
        raise error from exc
    journal.log_complete(log_path, step, _format_journal_detail(detail))
    return "executed"


_BUILD_INPUT_KEYS: tuple[str, ...] = (
    "arg_fasta",
    "ref_fna",
    "tax_marker_fasta",
    "taxonomy",
    "domain_marker_fasta",
    "domain_hmm",
    "mge_panel",
    "mrg_panel",
)

_OVERWRITE_KEYS: dict[str, str] = {
    "probe": "overwrite_probe",
    "mine": "overwrite_mine",
    "assemble": "overwrite_assemble",
    "search": "overwrite_search",
    "evidence": "overwrite_evidence",
    "score": "overwrite_score",
    "report": "overwrite_report",
}


def _has_build_db_inputs(params: dict[str, Any]) -> bool:
    """判断是否配置了可在 run 中先执行的建库输入。"""
    return any(params.get(key) not in (None, "") for key in _BUILD_INPUT_KEYS)


def run_workflow(params: dict[str, Any], resume: bool) -> None:
    """run 编排：build-db → probe/mine → search/evidence/score/report。"""
    _ = resume
    force = bool(params.get("force", False))
    run_dir = _run_dir(params)
    if _has_build_db_inputs(params) and bool(params.get("run_build_db", True)):
        dispatch_step("build-db", params, force=force)

    for step in STEP_ORDER:
        if not bool(params.get(f"run_{step}", True)):
            continue
        if bool(params.get(f"no_run_{step}", False)):
            continue
        if step == "assemble" and bool(params.get("no_assemble", False)):
            continue
        if step == "search":
            assembled = params.get("assembled_contigs")
            assembled_path = _as_path(assembled) if assembled else run_dir / "contigs.fasta"
            if not bool(params.get("no_assemble", False)) and assembled_path.is_file():
                base = params.get("queries") or run_dir / "queries.fasta"
                params["contigs"] = str(_build_search_queries(run_dir, base, assembled_path))
            elif params.get("contigs") in (None, ""):
                params["contigs"] = str(run_dir / "queries.fasta")
        step_force = force or bool(params.get(_OVERWRITE_KEYS.get(step, ""), False))
        dispatch_step(step, params, force=step_force)


def show_status(params: dict[str, Any]) -> dict[str, str]:
    """读取 journal.tsv 并按步骤顺序打印简洁状态，返回 step -> 中文状态。"""
    statuses = journal.read_last_statuses(str(_journal_path(params)))
    labels = {
        None: "未开始",
        journal.STARTED: "进行中",
        journal.COMPLETED: "完成",
        journal.FAILED: "失败",
    }
    result = {step: labels[statuses.get(step)] for step in FULL_STEP_ORDER}
    for step, label in result.items():
        print(f"{step:<10}\t{label}")
    return result
