"""HMMER 外部命令封装与 --domtblout 解析。

``hmmpress`` 为 Pfam-A HMM 库建立二进制索引，``hmmscan`` 用蛋白序列扫描
该库。解析器惰性读取 domtblout；注释行和格式错误行跳过并发出
UserWarning，不中断整体解析。
"""

from __future__ import annotations

import subprocess
import tempfile
import warnings
from collections.abc import Iterable, Iterator
from dataclasses import dataclass
from pathlib import Path

from extarg.common import journal

_INDEX_SUFFIXES = (".h3m", ".h3i", ".h3f", ".h3p")


@dataclass(frozen=True)
class HmmerDomainHit:
    """一条 hmmscan --domtblout 结构域记录。"""

    target_name: str
    target_accession: str
    target_length: int
    query_name: str
    query_accession: str
    query_length: int
    full_evalue: float
    full_score: float
    full_bias: float
    domain_index: int
    domain_count: int
    conditional_evalue: float
    independent_evalue: float
    domain_score: float
    domain_bias: float
    hmm_from: int
    hmm_to: int
    alignment_from: int
    alignment_to: int
    envelope_from: int
    envelope_to: int
    accuracy: float
    description: str = ""


@dataclass(frozen=True)
class HmmerRunner:
    """HMMER 工具配置。"""

    hmmpress: Path | None = None
    hmmscan: Path | None = None
    threads: int = 1


class HmmerError(RuntimeError):
    """外部 HMMER 命令执行失败的统一异常。"""


class HmmerProgramNotFoundError(HmmerError):
    """可执行程序不存在。"""


class HmmerCommandFailedError(HmmerError):
    """命令以非零退出码结束。"""


class HmmerTimeoutError(HmmerError):
    """命令执行超时。"""


def _log_hmmer_failure(journal_path: str | Path | None, step: str, detail: str) -> None:
    """在提供 journal 路径时记录失败事件。"""
    if journal_path is not None:
        journal.log_fail(str(journal_path), step, detail)


def _run_command(command: list[str], *, timeout: int | None) -> None:
    """以列表参数执行命令；``timeout`` 为 None 或 <=0 时不设硬超时。"""
    effective = None if timeout is None or timeout <= 0 else int(timeout)
    subprocess.run(
        command,
        check=True,
        capture_output=True,
        text=True,
        timeout=effective,
        shell=False,
    )


def _warn_skip(line_number: int, reason: str) -> None:
    """对单条非法行发出统一格式的告警。"""
    warnings.warn(f"跳过第 {line_number} 行：{reason}", UserWarning, stacklevel=3)


def _format_command_error(command: list[str], error: Exception) -> str:
    """把命令异常转为可诊断的一行文本。"""
    return f"{' '.join(command)}：{error}"


def _index_files(hmm: Path) -> tuple[Path, ...]:
    """返回 hmmpress 生成的四个索引文件路径。"""
    return tuple(Path(f"{hmm}{suffix}") for suffix in _INDEX_SUFFIXES)


def has_valid_index(hmm: Path) -> bool:
    """检查四个 HMMER 索引文件是否都已存在且非空。"""
    return all(path.is_file() and path.stat().st_size > 0 for path in _index_files(Path(hmm)))


def run_hmmpress(
    runner: HmmerRunner,
    hmm: Path,
    *,
    program: str | Path | None = None,
    journal_path: str | Path | None = None,
    step: str = "build-db",
    force: bool = False,
    timeout: int | None = 7200,
) -> Path:
    """调用 hmmpress 建立 HMM 索引；索引完整且未强制时跳过。

    只要存在任意一个索引文件，就使用 ``-f`` 覆盖，避免 hmmpress 因
    “pressed file already exists” 失败。``timeout`` 为 None 或 <=0 时不设硬超时。
    """
    executable = str(program or runner.hmmpress or "hmmpress")
    target = Path(hmm)
    if has_valid_index(target) and not force:
        return target
    override = force or any(path.exists() for path in _index_files(target))
    command = [executable]
    if override:
        command.append("-f")
    command.append(str(target))
    try:
        _run_command(command, timeout=timeout)
    except FileNotFoundError as exc:
        detail = _format_command_error(command, exc)
        _log_hmmer_failure(journal_path, step, detail)
        raise HmmerProgramNotFoundError(f"未找到可执行文件：{executable}") from exc
    except subprocess.CalledProcessError as exc:
        stderr = (exc.stderr or "").strip()
        detail = _format_command_error(command, exc) + (f"；stderr={stderr}" if stderr else "")
        _log_hmmer_failure(journal_path, step, detail)
        raise HmmerCommandFailedError(detail) from exc
    except subprocess.TimeoutExpired as exc:
        detail = _format_command_error(command, exc)
        _log_hmmer_failure(journal_path, step, detail)
        raise HmmerTimeoutError(detail) from exc
    return target


def _parse_domtblout_handle(handle: Iterable[str]) -> Iterator[HmmerDomainHit]:
    """从已打开的文本句柄逐行解析 domtblout，不缓存整个文件。

    HMMER 的 ``--domtblout`` 使用空白分隔（空格对齐，而非制表符），且最后
    一列 description 可能含空格；因此按空白切分并最多保留前 22 个固定列，
    其余整体作为 description。
    """
    for line_number, line in enumerate(handle, start=1):
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            continue
        fields = stripped.split(None, 22)
        if len(fields) < 22:
            _warn_skip(line_number, f"期望至少 22 列，实际 {len(fields)} 列")
            continue
        try:
            hit = HmmerDomainHit(
                target_name=fields[0],
                target_accession=fields[1],
                target_length=int(fields[2]),
                query_name=fields[3],
                query_accession=fields[4],
                query_length=int(fields[5]),
                full_evalue=float(fields[6]),
                full_score=float(fields[7]),
                full_bias=float(fields[8]),
                domain_index=int(fields[9]),
                domain_count=int(fields[10]),
                conditional_evalue=float(fields[11]),
                independent_evalue=float(fields[12]),
                domain_score=float(fields[13]),
                domain_bias=float(fields[14]),
                hmm_from=int(fields[15]),
                hmm_to=int(fields[16]),
                alignment_from=int(fields[17]),
                alignment_to=int(fields[18]),
                envelope_from=int(fields[19]),
                envelope_to=int(fields[20]),
                accuracy=float(fields[21]),
                description=fields[22] if len(fields) > 22 else "",
            )
        except (ValueError, TypeError) as exc:
            _warn_skip(line_number, f"字段解析失败（{exc}）")
            continue
        yield hit


def parse_domtblout(path_or_handle) -> Iterator[HmmerDomainHit]:
    """惰性解析 hmmscan --domtblout 输出；坏行告警后跳过。"""
    if isinstance(path_or_handle, str):
        with open(path_or_handle, encoding="utf-8") as handle:
            yield from _parse_domtblout_handle(handle)
    else:
        yield from _parse_domtblout_handle(path_or_handle)


def run_hmmscan(
    runner: HmmerRunner,
    hmm: Path,
    sequences: Path,
    output: Path | None = None,
    *,
    program: str | Path | None = None,
    threads: int | None = None,
    use_ga: bool = True,
    evalue: float = 1e-5,
    journal_path: str | Path | None = None,
    step: str = "search",
    timeout: int | None = None,
) -> list[HmmerDomainHit]:
    """调用 hmmscan 输出 domtblout 并解析。

    ``use_ga=True`` 时使用 Pfam 推荐的 ``--cut_ga`` 阈值；否则用 ``-E``。
    未指定 ``output`` 时使用临时文件，解析完成后自动清理。
    ``timeout`` 为 None 或 <=0 时不设硬超时。
    """
    executable = str(program or runner.hmmscan or "hmmscan")
    effective_threads = runner.threads if threads is None else threads
    temporary = None
    if output is None:
        temporary = tempfile.NamedTemporaryFile(
            mode="w+", suffix=".domtblout", prefix="extarg_hmmscan_", delete=False
        )
        destination = Path(temporary.name)
        temporary.close()
    else:
        destination = Path(output)
        destination.parent.mkdir(parents=True, exist_ok=True)

    command = [
        executable,
        "--domtblout",
        str(destination),
        "--noali",
        "--cpu",
        str(effective_threads),
    ]
    if use_ga:
        command.append("--cut_ga")
    else:
        command.extend(["-E", str(evalue)])
    command.extend([str(Path(hmm)), str(Path(sequences))])
    try:
        _run_command(command, timeout=timeout)
    except FileNotFoundError as exc:
        detail = _format_command_error(command, exc)
        _log_hmmer_failure(journal_path, step, detail)
        if temporary is not None:
            destination.unlink(missing_ok=True)
        raise HmmerProgramNotFoundError(f"未找到可执行文件：{executable}") from exc
    except subprocess.CalledProcessError as exc:
        stderr = (exc.stderr or "").strip()
        detail = _format_command_error(command, exc) + (f"；stderr={stderr}" if stderr else "")
        _log_hmmer_failure(journal_path, step, detail)
        if temporary is not None:
            destination.unlink(missing_ok=True)
        raise HmmerCommandFailedError(detail) from exc
    except subprocess.TimeoutExpired as exc:
        detail = _format_command_error(command, exc)
        _log_hmmer_failure(journal_path, step, detail)
        if temporary is not None:
            destination.unlink(missing_ok=True)
        raise HmmerTimeoutError(detail) from exc

    hits = list(parse_domtblout(str(destination)))
    if temporary is not None:
        destination.unlink(missing_ok=True)
    return hits
