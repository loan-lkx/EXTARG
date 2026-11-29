"""骨架阶段占位测试：只验证目录结构与子命令帮助可用。"""

from __future__ import annotations

from importlib import import_module

import pytest

from extarg import cli

EXPECTED_MODULES = (
    "extarg.pipeline",
    "extarg.common.fastx",
    "extarg.common.kmer",
    "extarg.common.sampling",
    "extarg.common.blast",
    "extarg.common.journal",
    "extarg.seeds.panel",
    "extarg.seeds.probe",
    "extarg.seeds.readchannel",
    "extarg.seeds.recruit",
    "extarg.assemble.graph",
    "extarg.assemble.pathex",
    "extarg.assemble.walk",
    "extarg.assemble.contigs",
    "extarg.evidence.arg",
    "extarg.evidence.taxonomy",
    "extarg.evidence.abundance",
    "extarg.evidence.mge",
    "extarg.evidence.mrg",
    "extarg.evidence.synteny",
    "extarg.evidence.domain",
    "extarg.evidence.io_utils",
    "extarg.evidence.adapter",
    "extarg.score.features",
    "extarg.score.model",
    "extarg.score.attribution",
    "extarg.score.confidence",
    "extarg.report.schema",
    "extarg.report.svg",
    "extarg.report.html",
)


def test_all_modules_importable() -> None:
    """所有骨架模块都应可被导入。"""
    for name in EXPECTED_MODULES:
        assert import_module(name) is not None


def test_subcommand_help() -> None:
    """每个子命令的 --help 都应正常退出。"""
    parser = cli.build_parser()
    for command in (
        "build-db",
        "run",
        "probe",
        "mine",
        "search",
        "evidence",
        "score",
        "report",
        "status",
    ):
        with pytest.raises(SystemExit) as exc:
            parser.parse_args([command, "--help"])
        assert exc.value.code == 0
