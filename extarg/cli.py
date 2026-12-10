"""EXTARG 命令行入口：只负责子命令注册、参数解析与参数校验。"""

from __future__ import annotations

import argparse
from pathlib import Path

from extarg import __version__, pipeline
from extarg.assemble.graph import DEFAULT_MIN_COVERAGE


def _positive_int(value: str) -> int:
    """把字符串参数校验为正整数。"""
    number = int(value)
    if number <= 0:
        raise argparse.ArgumentTypeError("必须为正整数")
    return number


def _non_negative_int(value: str) -> int:
    """把字符串参数校验为非负整数；0 表示不设硬超时。"""
    number = int(value)
    if number < 0:
        raise argparse.ArgumentTypeError("必须为非负整数")
    return number


def _k_list(value: str) -> str:
    """校验逗号分隔的 k-mer 长度列表，例如 31,55。"""
    parts = value.split(",")
    if not parts or any(not part.strip().isdigit() or int(part) <= 0 for part in parts):
        raise argparse.ArgumentTypeError("k-mer 长度须为正整数，多个用逗号分隔")
    return value


def _add_read_args(parser: argparse.ArgumentParser) -> None:
    """注册测序读段参数。"""
    parser.add_argument("--r1", type=Path, required=True, help="R1 FASTQ(.gz) 路径")
    parser.add_argument("--r2", type=Path, default=None, help="R2 FASTQ(.gz) 路径，单端可省略")


def _add_db_args(parser: argparse.ArgumentParser) -> None:
    """注册参考库参数。"""
    parser.add_argument("--db", type=Path, required=True, help="build-db 生成的参考库目录")


def _add_workdir_args(parser: argparse.ArgumentParser) -> None:
    """注册工作目录参数。"""
    parser.add_argument("--workdir", type=Path, required=True, help="输出工作目录")


def _add_runtime_args(parser: argparse.ArgumentParser) -> None:
    """注册线程数与随机种子参数。"""
    parser.add_argument("--threads", type=_positive_int, default=4, help="工作线程数")
    parser.add_argument("--seed", type=int, default=0, help="固定随机种子，保证可复现")


def _check_file(path: Path | None, label: str) -> None:
    """校验输入文件存在；仅做参数检查，不含业务逻辑。"""
    if path is not None and not path.is_file():
        raise FileNotFoundError(f"{label} 不存在：{path}")


def _check_dir(path: Path | None, label: str) -> None:
    """校验输入目录存在；仅做参数检查，不含业务逻辑。"""
    if path is not None and not path.is_dir():
        raise FileNotFoundError(f"{label} 不存在：{path}")


def _add_pipeline_args(parser: argparse.ArgumentParser) -> None:
    """注册一键流程参数，run 与 pipeline 两个入口共用。"""
    parser.add_argument("sample", help="样本名")
    _add_read_args(parser)
    _add_db_args(parser)
    _add_workdir_args(parser)
    parser.add_argument("--panel", type=Path, default=None, help="ARG 库种子面板 FASTA（探针提取）")
    parser.add_argument("--arg-panel", type=Path, default=None, help="ARG 家族/等位元数据面板 FASTA 或 TSV，供 score 判定使用")
    parser.add_argument("--validation-set", type=Path, default=None, help="score 校准验证集 TSV，必含 locus_id/true_label，可选 raw_score 或特征列")
    parser.add_argument("--input-fasta", type=Path, default=None, help="probe/mine 输入 reads/contigs，默认使用 --r1")
    parser.add_argument("--ref-db", type=Path, default=None, help="ARG 参考 FASTA；默认使用 --arg-fasta / --panel")
    parser.add_argument("--arg-fasta", type=Path, default=None, help="build-db 的 ARG 库 FASTA，同时作为 probe 参考")
    parser.add_argument("--ref-fna", type=Path, default=None, help="兼容旧参数的 ARG 参考 FASTA")
    parser.add_argument("--tax-marker-fasta", type=Path, default=None, help="build-db 的分类标记序列库 FASTA")
    parser.add_argument("--taxonomy", type=Path, default=None, help="build-db 的分类映射 TSV")
    parser.add_argument("--domain-marker-fasta", type=Path, default=None, help="build-db 的保守结构域 marker FASTA（blastn 通路）")
    parser.add_argument("--domain-hmm", type=Path, default=None, help="Pfam-A HMM 文件或 .hmm.gz（hmm 通路）")
    parser.add_argument("--domain-mode", choices=("blastn", "hmm"), default="hmm", help="保守结构域检索模式：hmm（默认，Pfam-A HMM）或 blastn（marker 回退）")
    parser.add_argument("--domain-min-orf-aa", type=_positive_int, default=20, help="六框翻译 ORF 最短氨基酸长度")
    parser.add_argument("--domain-scope", choices=("candidate", "all"), default="candidate", help="domain scan scope: candidate=only contigs with ARG/MGE/MRG/TAX hits (default); all=all contigs")
    parser.add_argument("--domain-chunk-size", type=_positive_int, default=2000, help="hmmscan representative-ORF chunk size (enables checkpoint/resume)")
    parser.add_argument("--domain-chunk-dir", type=Path, default=None, help="hmmscan chunk dir, default <run_dir>/hits/domain_chunks")
    parser.add_argument("--domain-resume", action=argparse.BooleanOptionalAction, default=True, help="reuse completed hmmscan chunks")
    parser.add_argument("--domain-hmm-cut-ga", action=argparse.BooleanOptionalAction, default=True, help="hmmscan 是否使用 Pfam GA 阈值（--cut_ga）")
    parser.add_argument("--hmmpress", type=Path, default=None, help="hmmpress 可执行文件路径，默认从 PATH 查找")
    parser.add_argument("--hmmscan", type=Path, default=None, help="hmmscan 可执行文件路径，默认从 PATH 查找")
    parser.add_argument("--hmmpress-timeout", type=_non_negative_int, default=7200, help="hmmpress 超时秒数；0 表示不设硬超时")
    parser.add_argument("--hmmscan-timeout", type=_non_negative_int, default=0, help="hmmscan 超时秒数；0 表示不设硬超时（默认）")
    parser.add_argument("--mge-panel", type=Path, default=None, help="build-db 的 MGE 面板 FASTA")
    parser.add_argument("--mrg-panel", type=Path, default=None, help="build-db 的 MRG 面板 FASTA")
    parser.add_argument("--mrg-mode", choices=("blastn", "blastx"), default="blastx", help="MRG 检索模式；默认 blastx 使用蛋白面板")
    parser.add_argument("--blastx", type=Path, default=None, help="blastx 可执行文件路径，默认从 PATH 查找")

    parser.add_argument("--arg", action=argparse.BooleanOptionalAction, default=True, help="是否执行 ARG 检索")
    parser.add_argument("--mge", action=argparse.BooleanOptionalAction, default=True, help="是否执行 MGE 检索")
    parser.add_argument("--mrg", action=argparse.BooleanOptionalAction, default=True, help="是否执行 MRG 检索")
    parser.add_argument("--tax", action=argparse.BooleanOptionalAction, default=True, help="是否执行分类证据检索")
    parser.add_argument("--tax-profile", action=argparse.BooleanOptionalAction, default=False, help="是否生成样本级 16S 分类画像（独立于逐 locus 共定位）")
    parser.add_argument("--tax-profile-query", type=Path, default=None, help="样本级 16S 查询 FASTA/FASTQ(.gz)；默认回退 --input-fasta/--r1")
    parser.add_argument("--tax-profile-max-queries", type=_positive_int, default=None, help="样本级 16S 查询截断上限，默认不限")
    parser.add_argument("--domain", action=argparse.BooleanOptionalAction, default=True, help="是否执行保守结构域检索")
    _add_runtime_args(parser)
    parser.add_argument("--resume", action="store_true", help="依据状态日志跳过已完成步骤")
    parser.add_argument("--k-long", type=_k_list, default="31,55", help="长 k-mer 探针长度")
    parser.add_argument("--k-short", type=_k_list, default="21", help="短 k-mer 读段直检长度")
    parser.add_argument("--min-support", type=_positive_int, default=2, help="最小读段支持数")
    parser.add_argument("--no-assemble", action="store_true", help="跳过局部种子邻域组装（默认开启，非全样本组装）")
    parser.add_argument("--kmer-size", type=_positive_int, default=None, help="局部组装 de Bruijn k-mer 大小，默认取首个 k-long")
    parser.add_argument("--min-coverage", type=_positive_int, default=DEFAULT_MIN_COVERAGE, help="局部组装边/分支最低覆盖度")
    parser.add_argument("--neighborhood-size", type=_positive_int, default=pipeline.DEFAULT_NEIGHBORHOOD_SIZE, help="ARG seed 上下游邻域总长度上限")
    parser.add_argument("--neighbor-radius", type=int, default=0, help="从 ARG 种子读段向外逐跳招募邻近 reads 的轮数，0 表示关闭")
    parser.add_argument("--neighbor-k", type=_positive_int, default=None, help="邻域招募边界 k-mer 长度，默认取首个 k-long")
    parser.add_argument("--neighbor-flank", type=_positive_int, default=None, help="邻域边界首尾碱基数，默认 2*k")
    parser.add_argument("--neighbor-min-support", type=_positive_int, default=2, help="邻域读段判定所需最少共享 k-mer 数")
    parser.add_argument("--max-neighbor-reads", type=_positive_int, default=None, help="邻域输出读段上限（含种子），默认不限")
    parser.add_argument("--neighbor-reads-output", type=Path, default=None, help="邻域合并 FASTA 路径，默认 <run_dir>/neighborhood_reads.fasta")
    parser.add_argument("--overwrite-assemble", action="store_true", help="覆盖已有 contigs.fasta 与 assembly_report.json")
    parser.add_argument("--model", type=Path, default=None, help="证据权重配置 JSON")
    parser.add_argument("--ablate", default="", help="逗号分隔的待关闭证据项")
    parser.add_argument("--run-build-db", action=argparse.BooleanOptionalAction, default=True, help="配置了建库输入时是否先执行 build-db")
    parser.add_argument("--run-probe", action=argparse.BooleanOptionalAction, default=True, help="是否执行 probe")
    parser.add_argument("--overwrite-probe", action="store_true", help="覆盖已有 probe.tsv 并强制重跑")
    parser.add_argument("--run-mine", action=argparse.BooleanOptionalAction, default=True, help="是否执行 mine")
    parser.add_argument("--overwrite-mine", action="store_true", help="覆盖已有 recruit.tsv 并强制重跑")
    parser.add_argument("--overwrite-search", action="store_true", help="忽略 search 已完成状态并强制重跑 search")
    parser.add_argument("--overwrite-evidence", action="store_true", help="忽略 evidence 已完成状态并强制重跑 evidence")
    parser.add_argument("--run-score", action=argparse.BooleanOptionalAction, default=True, help="是否在 search/evidence 后执行 score")
    parser.add_argument("--overwrite-score", action="store_true", help="覆盖已有 score 产物并强制重跑 score")
    parser.add_argument("--run-report", action=argparse.BooleanOptionalAction, default=True, help="是否在 score 后渲染 report")
    parser.add_argument("--overwrite-report", action="store_true", help="覆盖已有 report 产物并强制重跑 report")
    parser.add_argument("--report-level", choices=("locus", "allele"), default="locus")


def build_parser() -> argparse.ArgumentParser:
    """构造完整子命令解析器。"""
    parser = argparse.ArgumentParser(
        prog="extarg",
        description="EXTreme-environment ARG locus attribution toolkit",
    )
    parser.add_argument(
        "--version",
        action="version",
        version=f"%(prog)s {__version__}",
        help="显示版本号并退出",
    )
    subparsers = parser.add_subparsers(dest="command", required=True)

    build_db = subparsers.add_parser("build-db", help="构建五套上游检索库（ARG、MGE、MRG、分类标记序列、保守结构域 marker）")
    build_db.add_argument("--db", type=Path, required=True, help="检索库输出目录")
    build_db.add_argument("--arg-fasta", type=Path, default=None, help="ARG 库 FASTA（独立入口，兼具探针提取与 ARG 比对校验用途）")
    build_db.add_argument("--ref-fna", type=Path, default=None, help="兼容旧参数的 ARG 参考 FASTA；新调用优先 --arg-fasta")
    build_db.add_argument("--tax-marker-fasta", type=Path, required=True, help="分类标记序列库 FASTA（blastn 建库）")
    build_db.add_argument("--taxonomy", type=Path, required=True, help="登录号到物种名的映射 TSV")
    build_db.add_argument("--domain-marker-fasta", type=Path, default=None, help="保守结构域 marker 序列 FASTA（blastn 通路）")
    build_db.add_argument("--domain-hmm", type=Path, default=None, help="Pfam-A HMM 文件或 .hmm.gz（hmm 通路）")
    build_db.add_argument("--domain-mode", choices=("blastn", "hmm"), default="hmm", help="保守结构域检索模式：hmm（默认，Pfam-A HMM）或 blastn（marker 回退）")
    build_db.add_argument("--hmmpress", type=Path, default=None, help="hmmpress 可执行文件路径，默认从 PATH 查找")
    build_db.add_argument("--hmmpress-timeout", type=_non_negative_int, default=7200, help="hmmpress 超时秒数；0 表示不设硬超时")
    build_db.add_argument("--mge-panel", type=Path, required=True, help="MGE 面板 FASTA")
    build_db.add_argument("--mrg-panel", type=Path, required=True, help="MRG 面板 FASTA")
    build_db.add_argument("--mrg-mode", choices=("blastn", "blastx"), default="blastx", help="MRG 建库模式；默认 blastx 建立蛋白库")
    build_db.add_argument("--makeblastdb", type=Path, default=None, help="makeblastdb 可执行文件路径，默认从 PATH 查找")
    _add_runtime_args(build_db)
    build_db.add_argument("--force", action="store_true", help="覆盖已存在的库")
    build_db.set_defaults(handler=_handle_build_db)

    pipeline_description = (
        "一键执行完整归属流程；probe/mine 产物：<run_dir>/{probe.tsv,recruit.tsv}；"
        "assemble 产物：<run_dir>/{contigs.fasta,assembly_report.json}（仅局部种子邻域组装，非全样本组装）；"
        "score 产物：<run_dir>/score/{features.json,attribution_result.tsv,confidence.json}；"
        "attribution_result.tsv 含 mobility/replicon 判定；"
        "report 产物：<run_dir>/report/{result.json,neighborhood.svg,report.html}"
    )
    run = subparsers.add_parser(
        "run",
        help="一键执行完整归属流程",
        description=pipeline_description,
    )
    _add_pipeline_args(run)
    run.set_defaults(handler=_handle_run)

    pipeline_command = subparsers.add_parser(
        "pipeline",
        help="run 的别名；一键流程并输出 score 与 report 产物",
        description=pipeline_description,
    )
    _add_pipeline_args(pipeline_command)
    pipeline_command.set_defaults(handler=_handle_run)

    probe = subparsers.add_parser(
        "probe",
        help="调用 seeds 探针设计入口并输出探针表",
        description="输出 <run_dir>/probe.tsv",
    )
    probe.add_argument("sample", nargs="?", default=None, help="样本名；与 --workdir 搭配使用")
    probe.add_argument("--workdir", type=Path, default=None, help="输出工作目录；与样本名搭配使用")
    probe.add_argument("--run-dir", type=Path, default=None, help="样本运行目录；提供时优先于 sample/--workdir")
    probe.add_argument("--input-fasta", type=Path, default=None, help="输入 reads/contigs；默认使用 --r1")
    probe.add_argument("--ref-db", type=Path, default=None, help="ARG 参考 FASTA；兼容回退到 --panel")
    probe.add_argument("--r1", type=Path, default=None, help="兼容旧参数：输入序列")
    probe.add_argument("--r2", type=Path, default=None, help="兼容旧参数：第二端序列")
    probe.add_argument("--db", type=Path, default=None, help="兼容旧参数：参考库目录")
    probe.add_argument("--panel", type=Path, default=None, help="ARG 种子面板 FASTA")
    probe.add_argument("--k-long", type=_k_list, default="31,55")
    _add_runtime_args(probe)
    probe.add_argument("--overwrite", action="store_true", help="覆盖已有 probe.tsv 并强制重跑")
    probe.add_argument("--no-run", action="store_true", help="跳过 probe")
    probe.set_defaults(handler=_handle_probe)

    mine = subparsers.add_parser(
        "mine",
        help="调用 seeds 招募入口并输出招募表",
        description="输出 <run_dir>/recruit.tsv",
    )
    mine.add_argument("sample", nargs="?", default=None, help="样本名；与 --workdir 搭配使用")
    mine.add_argument("--workdir", type=Path, default=None, help="输出工作目录；与样本名搭配使用")
    mine.add_argument("--run-dir", type=Path, default=None, help="样本运行目录；提供时优先于 sample/--workdir")
    mine.add_argument("--input-fasta", type=Path, default=None, help="输入 reads/contigs；默认使用 --r1")
    mine.add_argument("--probe", type=Path, default=None, help="probe.tsv 路径，默认 <run_dir>/probe.tsv")
    mine.add_argument("--r1", type=Path, default=None, help="兼容旧参数：输入序列")
    mine.add_argument("--r2", type=Path, default=None, help="兼容旧参数：第二端序列")
    mine.add_argument("--db", type=Path, default=None, help="兼容旧参数：参考库目录")
    mine.add_argument("--k-short", type=_k_list, default="21")
    mine.add_argument("--min-support", type=_positive_int, default=2)
    _add_runtime_args(mine)
    mine.add_argument("--overwrite", action="store_true", help="覆盖已有 recruit.tsv 并强制重跑")
    mine.add_argument("--no-run", action="store_true", help="跳过 mine")
    mine.set_defaults(handler=_handle_mine)

    assemble = subparsers.add_parser(
        "assemble",
        help="局部种子邻域组装（非全样本组装）",
        description=(
            "对召回 seed 位点做局部双向延伸；输出 <run_dir>/contigs.fasta 与 "
            "<run_dir>/assembly_report.json，不改写上游 hit、画像或归属结果"
        ),
    )
    assemble.add_argument("sample", nargs="?", default=None, help="样本名；与 --workdir 搭配使用")
    assemble.add_argument("--workdir", type=Path, default=None, help="输出工作目录；与样本名搭配使用")
    assemble.add_argument("--run-dir", type=Path, default=None, help="样本运行目录；提供时优先于 sample/--workdir")
    assemble.add_argument("--input-fasta", type=Path, default=None, help="局部 reads/contigs；默认使用 mine 的 queries.fasta")
    assemble.add_argument("--probe", type=Path, default=None, help="probe.tsv，默认 <run_dir>/probe.tsv")
    assemble.add_argument("--recruit", type=Path, default=None, help="recruit.tsv，默认 <run_dir>/recruit.tsv")
    assemble.add_argument("--kmer-size", type=_positive_int, default=None, help="de Bruijn k-mer 大小，默认取首个 k-long")
    assemble.add_argument("--min-coverage", type=_positive_int, default=DEFAULT_MIN_COVERAGE, help="边/分支最低覆盖度")
    assemble.add_argument("--neighborhood-size", type=_positive_int, default=pipeline.DEFAULT_NEIGHBORHOOD_SIZE, help="seed 上下游邻域总长度上限")
    assemble.add_argument("--r1", type=Path, default=None, help="邻域扩展的邻近读段来源 R1（与 --input-fasta 种子分开）")
    assemble.add_argument("--r2", type=Path, default=None, help="邻域扩展的邻近读段来源 R2")
    assemble.add_argument("--neighbor-radius", type=int, default=0, help="从种子读段向外逐跳招募邻近 reads 的轮数，0 表示关闭")
    assemble.add_argument("--neighbor-k", type=_positive_int, default=None, help="邻域招募边界 k-mer 长度，默认取首个 k-long")
    assemble.add_argument("--neighbor-flank", type=_positive_int, default=None, help="邻域边界首尾碱基数，默认 2*k")
    assemble.add_argument("--neighbor-min-support", type=_positive_int, default=2, help="邻域读段判定所需最少共享 k-mer 数")
    assemble.add_argument("--max-neighbor-reads", type=_positive_int, default=None, help="邻域输出读段上限（含种子），默认不限")
    assemble.add_argument("--neighbor-reads-output", type=Path, default=None, help="邻域合并 FASTA 路径，默认 <run_dir>/neighborhood_reads.fasta")
    assemble.add_argument("--assemble-output", type=Path, default=None, help="contigs FASTA 路径，默认 <run_dir>/contigs.fasta")
    assemble.add_argument("--assembly-report", type=Path, default=None, help="质检报告路径，默认 <run_dir>/assembly_report.json")
    _add_runtime_args(assemble)
    assemble.add_argument("--overwrite", action="store_true", help="覆盖已有 assemble 产物")
    assemble.add_argument("--no-run", action="store_true", help="跳过 assemble")
    assemble.set_defaults(handler=_handle_assemble)

    search = subparsers.add_parser(
        "search",
        help="五类上游检索：ARG、MGE、MRG、宿主分类、蛋白保守结构域",
        description="ARG hit 保留 subject 家族/等位元数据，供 score 的 call_arg_family 判定使用；不改动原始比对行",
    )
    search.add_argument("sample", help="样本名")
    _add_db_args(search)
    _add_workdir_args(search)
    search.add_argument("--contigs", type=Path, default=None, help="局部 contig FASTA，默认 <workdir>/<sample>/contigs.fasta")
    search.add_argument("--hits-dir", type=Path, default=None, help="hits 输出目录，默认 <workdir>/<sample>/hits")
    search.add_argument("--taxonomy-map", type=Path, default=None, help="登录号到物种名映射 TSV，用于 tax 检索")
    search.add_argument("--blastn", type=Path, default=None, help="blastn 可执行文件路径，默认从 PATH 查找")
    search.add_argument("--blastx", type=Path, default=None, help="blastx 可执行文件路径，默认从 PATH 查找")
    search.add_argument("--hmmscan", type=Path, default=None, help="hmmscan 可执行文件路径，默认从 PATH 查找")
    search.add_argument("--domain-mode", choices=("blastn", "hmm"), default="hmm", help="保守结构域检索模式：hmm（默认，Pfam-A HMM）或 blastn（marker 回退）")
    search.add_argument("--domain-min-orf-aa", type=_positive_int, default=20, help="六框翻译 ORF 最短氨基酸长度")
    search.add_argument("--domain-scope", choices=("candidate", "all"), default="candidate", help="domain scan scope: candidate=only contigs with ARG/MGE/MRG/TAX hits (default); all=all contigs")
    search.add_argument("--domain-chunk-size", type=_positive_int, default=2000, help="hmmscan representative-ORF chunk size (enables checkpoint/resume)")
    search.add_argument("--domain-chunk-dir", type=Path, default=None, help="hmmscan chunk dir, default <run_dir>/hits/domain_chunks")
    search.add_argument("--domain-resume", action=argparse.BooleanOptionalAction, default=True, help="reuse completed hmmscan chunks")
    search.add_argument("--domain-hmm-cut-ga", action=argparse.BooleanOptionalAction, default=True, help="hmmscan 是否使用 Pfam GA 阈值（--cut_ga）")
    search.add_argument("--mrg-mode", choices=("blastn", "blastx"), default="blastx", help="MRG 检索模式；默认 blastx 使用蛋白面板")
    search.add_argument("--evalue", type=float, default=1e-5, help="blastn/blastx/hmmscan 输出 E-value 上限（--cut_ga 时由 Pfam GA 决定）")
    search.add_argument("--arg", action=argparse.BooleanOptionalAction, default=True, help="启用或跳过 ARG 检索")
    search.add_argument("--mge", action=argparse.BooleanOptionalAction, default=True, help="启用或跳过 MGE 检索")
    search.add_argument("--mrg", action=argparse.BooleanOptionalAction, default=True, help="启用或跳过 MRG 检索")
    search.add_argument("--taxonomy", action=argparse.BooleanOptionalAction, default=True, help="启用或跳过宿主分类标记检索")
    search.add_argument("--tax-profile", action=argparse.BooleanOptionalAction, default=False, help="是否生成样本级 16S 分类画像（独立于逐 locus 共定位）")
    search.add_argument("--tax-profile-query", type=Path, default=None, help="样本级 16S 查询 FASTA/FASTQ(.gz)；默认回退 --input-fasta/--r1")
    search.add_argument("--tax-profile-max-queries", type=_positive_int, default=None, help="样本级 16S 查询截断上限，默认不限")
    search.add_argument("--domain", action=argparse.BooleanOptionalAction, default=True, help="启用或跳过蛋白保守结构域检索")
    search.add_argument("--hmmscan-timeout", type=_non_negative_int, default=0, help="hmmscan 超时秒数；0 表示不设硬超时（默认）")
    _add_runtime_args(search)
    search.set_defaults(handler=_handle_search)

    evidence = subparsers.add_parser(
        "evidence",
        help="共定位评估、保守结构域画像与融合画像写出",
        description="画像只消费 hits；arg_family/arg_allele 由 score 的 call_arg_family 基于 ARG hits 与面板判定",
    )
    evidence.add_argument("sample", help="样本名")
    _add_db_args(evidence)
    _add_workdir_args(evidence)
    evidence.add_argument("--contigs", type=Path, default=None, help="局部 contig FASTA，默认 <workdir>/<sample>/contigs.fasta")
    evidence.add_argument("--hits-dir", type=Path, default=None, help="hits 目录，默认 <workdir>/<sample>/hits")
    evidence.add_argument("--output", type=Path, default=None, help="输出画像表，默认 <workdir>/<sample>/evidence/synteny_profile.tsv")
    _add_runtime_args(evidence)
    evidence.set_defaults(handler=_handle_evidence)

    score = subparsers.add_parser(
        "score",
        help="归属判定与置信标定",
        description=(
            "输出 <run_dir>/score/{features.json,attribution_result.tsv,confidence.json}；"
            "arg_family/arg_allele 由 call_arg_family 判定，低置信或无命中写 NA；"
            "mobility_level/mobility_evidence 由 MGE 与结构域邻域判定，冲突写 medium；"
            "replicon_type/replicon_confidence 由分类标记与 synteny 判定，冲突或无标记写 uncertain；"
            "--validation-set 接受 locus_id/true_label TSV，优先纯 Python isotonic，"
            "sklearn 为可选依赖，缺失时回退纯 Python，未给验证集时降级启发式，只修正置信数值"
        ),
    )
    score.add_argument("sample", help="样本名")
    _add_workdir_args(score)
    score.add_argument("--hits-dir", type=Path, default=None, help="hits 目录，默认 <workdir>/<sample>/hits")
    score.add_argument("--synteny-profile", type=Path, default=None, help="evidence 画像表，默认 <workdir>/<sample>/evidence/synteny_profile.tsv")
    score.add_argument("--arg-panel", type=Path, default=None, help="ARG 家族/等位元数据面板 FASTA 或 TSV；缺省时回退 hit subject 元数据")
    score.add_argument("--validation-set", type=Path, default=None, help="验证集 TSV，必含 locus_id/true_label，可选 raw_score/final_confidence 或特征列")
    score.add_argument("--output-dir", type=Path, default=None, help="score 输出目录，默认 <workdir>/<sample>/score")
    score.add_argument("--model", type=Path, default=None, help="证据权重配置 JSON（兼容旧参数）")
    score.add_argument("--ablate", default="", help="逗号分隔的待关闭证据项（兼容旧参数）")
    score.add_argument("--overwrite-score", action="store_true", help="覆盖已有 score 产物并强制重跑")
    score.set_defaults(handler=_handle_score)

    report = subparsers.add_parser(
        "report",
        help="生成邻域图与自包含报告",
        description="输出 <run_dir>/report/{result.json,neighborhood.svg,report.html}",
    )
    report.add_argument("sample", nargs="?", default=None, help="样本名；与 --workdir 搭配使用")
    report.add_argument("--workdir", type=Path, default=None, help="输出工作目录；与样本名搭配使用")
    report.add_argument("--run-dir", type=Path, default=None, help="样本运行目录；提供时优先于 sample/--workdir")
    report.add_argument("--report-level", choices=("locus", "allele"), default="locus")
    report.add_argument("--overwrite", action="store_true", help="覆盖已有 report 产物并强制重渲染")
    report.add_argument("--no-run", action="store_true", help="跳过 report 渲染")
    report.set_defaults(handler=_handle_report)

    status = subparsers.add_parser("status", help="查看样本各步骤完成状态")
    status.add_argument("sample", help="样本名")
    _add_workdir_args(status)
    status.set_defaults(handler=_handle_status)

    return parser


def _handle_build_db(args: argparse.Namespace) -> None:
    """校验五套库输入并交由 pipeline 调度。"""
    if args.arg_fasta is None and args.ref_fna is None:
        raise ValueError("build-db 需提供 --arg-fasta 或兼容旧参数 --ref-fna")
    _check_file(args.arg_fasta, "ARG 库 FASTA")
    _check_file(args.ref_fna, "旧 ARG 参考 FASTA")
    _check_file(args.tax_marker_fasta, "分类标记序列库 FASTA")
    _check_file(args.taxonomy, "分类学映射")
    if args.domain_mode == "blastn":
        if args.domain_marker_fasta is None:
            raise ValueError("domain_mode=blastn 需提供 --domain-marker-fasta")
        _check_file(args.domain_marker_fasta, "保守结构域 marker 库 FASTA")
    else:
        if args.domain_hmm is None:
            raise ValueError("domain_mode=hmm 需提供 --domain-hmm")
        _check_file(args.domain_hmm, "Pfam-A HMM 文件")
    _check_file(args.hmmpress, "hmmpress 可执行文件")
    _check_file(args.mge_panel, "MGE 面板")
    _check_file(args.mrg_panel, "MRG 面板")
    pipeline.build_reference_db(vars(args))


def _validate_run_dir_args(args: argparse.Namespace, command: str) -> None:
    """校验 sample/--workdir 或 --run-dir 二选一。"""
    if args.run_dir is None and (args.sample is None or args.workdir is None):
        raise ValueError(f"{command} 需提供 --run-dir，或同时提供样本名与 --workdir")


def _handle_run(args: argparse.Namespace) -> None:
    """校验一键运行输入并交由 pipeline 编排。"""
    optional_inputs = (
        (args.r1, "R1 读段"),
        (args.r2, "R2 读段"),
        (args.input_fasta, "probe/mine 输入序列"),
        (args.ref_db, "ARG 参考 FASTA"),
        (args.panel, "ARG 种子面板"),
        (args.arg_panel, "ARG 家族/等位面板"),
        (args.validation_set, "score 校准验证集"),
        (args.arg_fasta, "ARG 库 FASTA"),
        (args.ref_fna, "旧 ARG 参考 FASTA"),
        (args.tax_marker_fasta, "分类标记序列库 FASTA"),
        (args.taxonomy, "分类映射 TSV"),
        (args.tax_profile_query, "样本级 16S 查询"),
        (args.domain_marker_fasta, "保守结构域 marker FASTA"),
        (args.domain_hmm, "Pfam-A HMM 文件"),
        (args.mge_panel, "MGE 面板 FASTA"),
        (args.mrg_panel, "MRG 面板 FASTA"),
        (args.blastx, "blastx 可执行文件"),
        (args.hmmpress, "hmmpress 可执行文件"),
        (args.hmmscan, "hmmscan 可执行文件"),
        (args.model, "证据权重配置"),
    )
    for path, label in optional_inputs:
        _check_file(path, label)
    pipeline.run_workflow(vars(args), resume=args.resume)


def _handle_probe(args: argparse.Namespace) -> None:
    """校验 probe 参数并分发步骤。"""
    _validate_run_dir_args(args, "probe")
    if args.no_run:
        return
    _check_file(args.input_fasta, "probe 输入序列")
    _check_file(args.r1, "兼容输入序列 R1")
    _check_file(args.r2, "兼容输入序列 R2")
    _check_file(args.ref_db, "ARG 参考 FASTA")
    _check_file(args.panel, "ARG 种子面板")
    params = vars(args)
    params["overwrite_probe"] = bool(args.overwrite)
    params["run_probe"] = not bool(args.no_run)
    pipeline.dispatch_step("probe", params, force=args.overwrite)


def _handle_mine(args: argparse.Namespace) -> None:
    """校验 mine 参数并分发步骤。"""
    _validate_run_dir_args(args, "mine")
    if args.no_run:
        return
    _check_file(args.input_fasta, "mine 输入序列")
    _check_file(args.r1, "兼容输入序列 R1")
    _check_file(args.r2, "兼容输入序列 R2")
    _check_file(args.probe, "probe.tsv")
    params = vars(args)
    params["overwrite_mine"] = bool(args.overwrite)
    params["run_mine"] = not bool(args.no_run)
    pipeline.dispatch_step("mine", params, force=args.overwrite)


def _handle_assemble(args: argparse.Namespace) -> None:
    """校验 assemble 参数并分发局部组装步骤。"""
    _validate_run_dir_args(args, "assemble")
    if args.no_run:
        return
    _check_file(args.input_fasta, "assemble 输入序列")
    _check_file(args.probe, "probe.tsv")
    _check_file(args.recruit, "recruit.tsv")
    params = vars(args)
    params["overwrite_assemble"] = bool(args.overwrite)
    params["run_assemble"] = not bool(args.no_run)
    pipeline.dispatch_step("assemble", params, force=args.overwrite)


def _handle_search(args: argparse.Namespace) -> None:
    """校验 search 参数并分发步骤。"""
    _check_file(args.contigs, "contigs.fasta")
    _check_file(args.taxonomy_map, "分类学映射")
    _check_file(args.tax_profile_query, "样本级 16S 查询")
    _check_file(args.blastn, "blastn 可执行文件")
    _check_file(args.blastx, "blastx 可执行文件")
    _check_file(args.hmmscan, "hmmscan 可执行文件")
    pipeline.dispatch_step("search", vars(args))


def _handle_evidence(args: argparse.Namespace) -> None:
    """校验 evidence 参数并分发步骤。"""
    _check_file(args.contigs, "contigs.fasta")
    pipeline.dispatch_step("evidence", vars(args))


def _handle_score(args: argparse.Namespace) -> None:
    """校验 score 参数并分发步骤。"""
    _check_file(args.model, "证据权重配置")
    _check_dir(args.hits_dir, "hits 目录")
    _check_file(args.synteny_profile, "evidence 画像表")
    _check_file(args.arg_panel, "ARG 家族/等位面板")
    _check_file(args.validation_set, "score 校准验证集")
    pipeline.dispatch_step("score", vars(args), force=args.overwrite_score)


def _handle_report(args: argparse.Namespace) -> None:
    """校验 report 参数并分发步骤。"""
    if args.run_dir is None and (args.sample is None or args.workdir is None):
        raise ValueError("report 需提供 --run-dir，或同时提供样本名与 --workdir")
    if args.no_run:
        return
    params = vars(args)
    params["overwrite_report"] = bool(args.overwrite)
    params["run_report"] = not bool(args.no_run)
    pipeline.dispatch_step("report", params, force=args.overwrite)


def _handle_status(args: argparse.Namespace) -> None:
    """校验 status 参数并查询状态。"""
    pipeline.show_status(vars(args))


def main(argv: list[str] | None = None) -> int:
    """程序入口：解析参数并调用对应处理函数。"""
    parser = build_parser()
    args = parser.parse_args(argv)
    args.handler(args)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
