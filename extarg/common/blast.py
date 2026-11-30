"""BLAST tabular（-outfmt 6）解析、过滤、最佳命中与统计汇总。

解析器惰性读取标准 12 列结果；注释行和格式错误行跳过并发出 UserWarning，
不中断整体解析。反向链由 subject 起止坐标逆序判定，坐标本身不交换。
"""

from __future__ import annotations

import csv
import statistics
import subprocess
import tempfile
import warnings
from collections.abc import Iterable, Iterator
from dataclasses import dataclass
from pathlib import Path

from extarg.common import journal

_DISTRIBUTION_BINS = (
    "<1e-50",
    "1e-50~1e-10",
    "1e-10~1e-5",
    "1e-5~1e-1",
    ">=1e-1",
)


@dataclass(frozen=True)
class BlastHit:
    """一条 outfmt 6 命中记录。"""

    query_id: str
    subject_id: str
    pident: float
    align_length: int
    mismatches: int
    gap_openings: int
    q_start: int
    q_end: int
    s_start: int
    s_end: int
    evalue: float
    bitscore: float

    @property
    def is_reverse_strand(self) -> bool:
        """s_start > s_end 代表匹配在 subject 反向链；坐标不交换。"""
        return self.s_start > self.s_end


@dataclass(frozen=True)
class AlignmentRow:
    """旧签名使用的比对行容器；保留以免破坏既有导入。"""

    query_id: str
    subject_id: str
    identity: float
    alignment_length: int
    query_start: int
    query_end: int
    subject_start: int
    subject_end: int
    evalue: float
    bitscore: float


@dataclass(frozen=True)
class BlastRunner:
    """比对工具配置。"""

    blastn: Path | None = None
    blastx: Path | None = None
    makeblastdb: Path | None = None
    threads: int = 1


class BlastError(RuntimeError):
    """外部 blast 命令执行失败的统一异常。"""


class BlastProgramNotFoundError(BlastError):
    """可执行程序不存在。"""


class BlastCommandFailedError(BlastError):
    """命令以非零退出码结束。"""


class BlastTimeoutError(BlastError):
    """命令执行超时。"""


def _log_blast_failure(journal_path: str | Path | None, step: str, detail: str) -> None:
    """在提供 journal 路径时记录失败事件。"""
    if journal_path is not None:
        journal.log_fail(str(journal_path), step, detail)


def _run_command(command: list[str], *, timeout: int) -> None:
    """以列表参数执行命令；调用方负责捕获具体异常。"""
    subprocess.run(
        command,
        check=True,
        capture_output=True,
        text=True,
        timeout=timeout,
        shell=False,
    )


def _warn_skip(line_number: int, reason: str) -> None:
    """对单条非法行发出统一格式的告警。"""
    warnings.warn(f"跳过第 {line_number} 行：{reason}", UserWarning, stacklevel=3)


def _parse_handle(handle: Iterable[str], skip_comments: bool) -> Iterator[BlastHit]:
    """从已打开的文本句柄逐行解析，不缓存整个文件。"""
    for line_number, row in enumerate(csv.reader(handle, delimiter="\t"), start=1):
        if not row or all(not field.strip() for field in row):
            continue
        if skip_comments and row[0].lstrip().startswith("#"):
            continue
        fields = [field.strip() for field in row]
        if len(fields) != 12:
            _warn_skip(line_number, f"期望 12 列，实际 {len(fields)} 列")
            continue
        try:
            hit = BlastHit(
                query_id=fields[0],
                subject_id=fields[1],
                pident=float(fields[2]),
                align_length=int(fields[3]),
                mismatches=int(fields[4]),
                gap_openings=int(fields[5]),
                q_start=int(fields[6]),
                q_end=int(fields[7]),
                s_start=int(fields[8]),
                s_end=int(fields[9]),
                evalue=float(fields[10]),
                bitscore=float(fields[11]),
            )
        except (ValueError, TypeError) as exc:
            _warn_skip(line_number, f"字段解析失败（{exc}）")
            continue
        yield hit


def parse_tabular(
    path_or_handle,
    skip_comments: bool = True,
) -> Iterator[BlastHit]:
    """惰性解析 BLAST -outfmt 6 输出；坏行告警后跳过。"""
    if isinstance(path_or_handle, str):
        with open(path_or_handle, encoding="utf-8") as handle:
            yield from _parse_handle(handle, skip_comments)
    else:
        yield from _parse_handle(path_or_handle, skip_comments)


def filter_hits(
    hits: Iterable[BlastHit],
    max_evalue: float = 1e-5,
    min_pident: float = 0.0,
    min_bitscore: float = 0.0,
    min_align_length: int = 0,
) -> list[BlastHit]:
    """按 E-value 上限及一致性/bitscore/比对长度下限过滤命中。"""
    return [
        hit
        for hit in hits
        if hit.evalue <= max_evalue
        and hit.pident >= min_pident
        and hit.bitscore >= min_bitscore
        and hit.align_length >= min_align_length
    ]


def _is_better(candidate: BlastHit, current: BlastHit, sort_by: str) -> bool:
    """按指定指标判断候选命中是否优于当前命中；持平时保留先出现者。"""
    if sort_by == "evalue":
        return candidate.evalue < current.evalue
    if sort_by == "bitscore":
        return candidate.bitscore > current.bitscore
    return candidate.pident > current.pident


def best_hit_per_query(
    hits: Iterable[BlastHit],
    sort_by: str = "evalue",
) -> dict[str, BlastHit]:
    """每个 query_id 只保留按指定指标排序的最佳命中。"""
    if sort_by not in ("evalue", "bitscore", "pident"):
        raise ValueError(f"不支持的 sort_by：{sort_by!r}")
    best: dict[str, BlastHit] = {}
    for hit in hits:
        current = best.get(hit.query_id)
        if current is None or _is_better(hit, current, sort_by):
            best[hit.query_id] = hit
    return best


def compute_coverage(
    hit: BlastHit,
    query_length: int,
    subject_length: int | None = None,
) -> dict[str, float | None]:
    """按比对长度计算查询/目标覆盖度，不裁剪到 1.0。"""
    if query_length <= 0:
        raise ValueError(f"query_length 必须为正：{query_length}")
    if subject_length is not None and subject_length <= 0:
        raise ValueError(f"subject_length 必须为正：{subject_length}")
    subject_cov = None
    if subject_length is not None:
        subject_cov = hit.align_length / subject_length
    return {
        "query_cov": hit.align_length / query_length,
        "subject_cov": subject_cov,
    }


def _new_distribution() -> dict[str, int]:
    """构造固定顺序、全零的 E-value 分箱。"""
    return {name: 0 for name in _DISTRIBUTION_BINS}


def _evalue_bin(evalue: float) -> str:
    """把 E-value 归入固定分箱。"""
    if evalue < 1e-50:
        return _DISTRIBUTION_BINS[0]
    if evalue < 1e-10:
        return _DISTRIBUTION_BINS[1]
    if evalue < 1e-5:
        return _DISTRIBUTION_BINS[2]
    if evalue < 1e-1:
        return _DISTRIBUTION_BINS[3]
    return _DISTRIBUTION_BINS[4]


def blast_summary(hits: list[BlastHit]) -> dict:
    """汇总命中数量、唯一序列数、分数均值与 E-value 分布。"""
    distribution = _new_distribution()
    if not hits:
        return {
            "total_hits": 0,
            "unique_queries": 0,
            "unique_subjects": 0,
            "mean_evalue": 0.0,
            "median_evalue": 0.0,
            "mean_pident": 0.0,
            "mean_bitscore": 0.0,
            "mean_align_length": 0.0,
            "evalue_distribution": distribution,
        }
    for hit in hits:
        distribution[_evalue_bin(hit.evalue)] += 1
    return {
        "total_hits": len(hits),
        "unique_queries": len({hit.query_id for hit in hits}),
        "unique_subjects": len({hit.subject_id for hit in hits}),
        "mean_evalue": statistics.mean(hit.evalue for hit in hits),
        "median_evalue": statistics.median(hit.evalue for hit in hits),
        "mean_pident": statistics.mean(hit.pident for hit in hits),
        "mean_bitscore": statistics.mean(hit.bitscore for hit in hits),
        "mean_align_length": statistics.mean(hit.align_length for hit in hits),
        "evalue_distribution": distribution,
    }


def _format_command_error(command: list[str], error: Exception) -> str:
    """把命令异常转为可诊断的一行文本。"""
    return f"{' '.join(command)}：{error}"


def _database_files(prefix: Path, dbtype: str = "nucl") -> tuple[Path, ...]:
    """返回指定类型数据库索引的可能路径。"""
    suffixes = {
        "nucl": (".nin", ".ndb", ".not", ".nto", ".njs"),
        "prot": (".phr", ".pin", ".psq", ".pjs", ".pog"),
    }
    if dbtype not in suffixes:
        raise ValueError(f"不支持的 dbtype：{dbtype!r}")
    return tuple(Path(f"{prefix}{suffix}") for suffix in suffixes[dbtype])


def _has_valid_database(prefix: Path, dbtype: str = "nucl") -> bool:
    """检查指定类型数据库索引是否已存在且非空。"""
    return any(
        path.is_file() and path.stat().st_size > 0
        for path in _database_files(prefix, dbtype)
    )


def run_makeblastdb(
    runner: BlastRunner,
    fasta: Path,
    output: Path,
    *,
    program: str | Path | None = None,
    dbtype: str = "nucl",
    threads: int | None = None,
    evalue: float | None = None,
    journal_path: str | Path | None = None,
    step: str = "build-db",
    force: bool = False,
    timeout: int = 3600,
) -> Path:
    """调用 makeblastdb 建立指定类型数据库；已存在有效库且未强制时跳过。

    ``evalue`` 对 makeblastdb 无意义，仅为统一外部命令接口而保留。
    """
    _ = threads, evalue
    if dbtype not in ("nucl", "prot"):
        raise ValueError(f"不支持的 dbtype：{dbtype!r}")
    prefix = Path(output)
    if prefix.is_dir():
        prefix = prefix / "ref"
    prefix.parent.mkdir(parents=True, exist_ok=True)
    if _has_valid_database(prefix, dbtype) and not force:
        return prefix

    executable = str(program or runner.makeblastdb or "makeblastdb")
    command = [
        executable,
        "-dbtype",
        dbtype,
        "-in",
        str(Path(fasta)),
        "-out",
        str(prefix),
    ]
    try:
        _run_command(command, timeout=timeout)
    except FileNotFoundError as exc:
        detail = _format_command_error(command, exc)
        _log_blast_failure(journal_path, step, detail)
        raise BlastProgramNotFoundError(f"未找到可执行文件：{executable}") from exc
    except subprocess.CalledProcessError as exc:
        stderr = (exc.stderr or "").strip()
        detail = _format_command_error(command, exc) + (f"；stderr={stderr}" if stderr else "")
        _log_blast_failure(journal_path, step, detail)
        raise BlastCommandFailedError(detail) from exc
    except subprocess.TimeoutExpired as exc:
        detail = _format_command_error(command, exc)
        _log_blast_failure(journal_path, step, detail)
        raise BlastTimeoutError(detail) from exc
    return prefix


def run_blastn(
    runner: BlastRunner,
    query: Path,
    database: Path,
    output: Path | None = None,
    *,
    program: str | Path | None = None,
    threads: int | None = None,
    evalue: float = 1e-5,
    journal_path: str | Path | None = None,
    step: str = "search",
    timeout: int = 3600,
) -> list[AlignmentRow]:
    """调用 blastn 输出 tabular（-outfmt 6）结果并解析为 AlignmentRow。

    未指定 ``output`` 时使用临时文件，解析完成后自动清理；不向原始序列
    文件写入任何内容。
    """
    executable = str(program or runner.blastn or "blastn")
    effective_threads = runner.threads if threads is None else threads
    temporary = None
    if output is None:
        temporary = tempfile.NamedTemporaryFile(
            mode="w+", suffix=".tsv", prefix="extarg_blast_", delete=False
        )
        destination = Path(temporary.name)
        temporary.close()
    else:
        destination = Path(output)
        destination.parent.mkdir(parents=True, exist_ok=True)

    command = [
        executable,
        "-query",
        str(Path(query)),
        "-db",
        str(Path(database)),
        "-outfmt",
        "6",
        "-out",
        str(destination),
        "-evalue",
        str(evalue),
        "-num_threads",
        str(effective_threads),
    ]
    try:
        _run_command(command, timeout=timeout)
    except FileNotFoundError as exc:
        detail = _format_command_error(command, exc)
        _log_blast_failure(journal_path, step, detail)
        if temporary is not None:
            destination.unlink(missing_ok=True)
        raise BlastProgramNotFoundError(f"未找到可执行文件：{executable}") from exc
    except subprocess.CalledProcessError as exc:
        stderr = (exc.stderr or "").strip()
        detail = _format_command_error(command, exc) + (f"；stderr={stderr}" if stderr else "")
        _log_blast_failure(journal_path, step, detail)
        if temporary is not None:
            destination.unlink(missing_ok=True)
        raise BlastCommandFailedError(detail) from exc
    except subprocess.TimeoutExpired as exc:
        detail = _format_command_error(command, exc)
        _log_blast_failure(journal_path, step, detail)
        if temporary is not None:
            destination.unlink(missing_ok=True)
        raise BlastTimeoutError(detail) from exc

    rows = [
        AlignmentRow(
            query_id=hit.query_id,
            subject_id=hit.subject_id,
            identity=hit.pident,
            alignment_length=hit.align_length,
            query_start=hit.q_start,
            query_end=hit.q_end,
            subject_start=hit.s_start,
            subject_end=hit.s_end,
            evalue=hit.evalue,
            bitscore=hit.bitscore,
        )
        for hit in parse_tabular(str(destination))
    ]
    if temporary is not None:
        destination.unlink(missing_ok=True)
    return rows


def run_blastx(
    runner: BlastRunner,
    query: Path,
    database: Path,
    output: Path | None = None,
    *,
    program: str | Path | None = None,
    threads: int | None = None,
    evalue: float = 1e-5,
    journal_path: str | Path | None = None,
    step: str = "search",
    timeout: int = 3600,
) -> list[AlignmentRow]:
    """调用 blastx 输出 tabular（-outfmt 6）结果并解析为 AlignmentRow。

    未指定 ``output`` 时使用临时文件，解析完成后自动清理；不向原始序列
    文件写入任何内容。
    """
    executable = str(program or runner.blastx or "blastx")
    effective_threads = runner.threads if threads is None else threads
    temporary = None
    if output is None:
        temporary = tempfile.NamedTemporaryFile(
            mode="w+", suffix=".tsv", prefix="extarg_blastx_", delete=False
        )
        destination = Path(temporary.name)
        temporary.close()
    else:
        destination = Path(output)
        destination.parent.mkdir(parents=True, exist_ok=True)

    command = [
        executable,
        "-query",
        str(Path(query)),
        "-db",
        str(Path(database)),
        "-outfmt",
        "6",
        "-out",
        str(destination),
        "-evalue",
        str(evalue),
        "-num_threads",
        str(effective_threads),
    ]
    try:
        _run_command(command, timeout=timeout)
    except FileNotFoundError as exc:
        detail = _format_command_error(command, exc)
        _log_blast_failure(journal_path, step, detail)
        if temporary is not None:
            destination.unlink(missing_ok=True)
        raise BlastProgramNotFoundError(f"未找到可执行文件：{executable}") from exc
    except subprocess.CalledProcessError as exc:
        stderr = (exc.stderr or "").strip()
        detail = _format_command_error(command, exc) + (f"；stderr={stderr}" if stderr else "")
        _log_blast_failure(journal_path, step, detail)
        if temporary is not None:
            destination.unlink(missing_ok=True)
        raise BlastCommandFailedError(detail) from exc
    except subprocess.TimeoutExpired as exc:
        detail = _format_command_error(command, exc)
        _log_blast_failure(journal_path, step, detail)
        if temporary is not None:
            destination.unlink(missing_ok=True)
        raise BlastTimeoutError(detail) from exc

    rows = [
        AlignmentRow(
            query_id=hit.query_id,
            subject_id=hit.subject_id,
            identity=hit.pident,
            alignment_length=hit.align_length,
            query_start=hit.q_start,
            query_end=hit.q_end,
            subject_start=hit.s_start,
            subject_end=hit.s_end,
            evalue=hit.evalue,
            bitscore=hit.bitscore,
        )
        for hit in parse_tabular(str(destination))
    ]
    if temporary is not None:
        destination.unlink(missing_ok=True)
    return rows


def parse_alignment_rows(text: str) -> list[AlignmentRow]:
    """旧签名占位：解析自定义 outfmt 文本为比对行。"""
    raise NotImplementedError("parse_alignment_rows 将在 P0 阶段实现")
