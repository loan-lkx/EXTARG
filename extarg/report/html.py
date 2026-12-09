"""单文件离线 HTML 报告渲染，仅做文本组装与布局。"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import asdict, is_dataclass
from html import escape
from pathlib import Path
from typing import Any

from extarg.report.schema import ConfidenceRecord, ScoreRecord

_CSS = """
body { font-family: Arial, "Microsoft YaHei", sans-serif; margin: 24px; color: #222; }
h1 { font-size: 24px; margin-bottom: 8px; }
h2 { font-size: 18px; margin-top: 28px; }
table { border-collapse: collapse; width: 100%; margin: 12px 0 24px 0; }
th, td { border: 1px solid #ccd; padding: 6px 8px; text-align: left; font-size: 13px; }
th { background: #f2f4f8; }
.neighborhood { border: 1px solid #ccd; overflow-x: auto; padding: 8px; }
.meta { color: #555; font-size: 13px; }
"""


def _as_dict(record: Any) -> dict[str, Any]:
    """把数据类或映射转为字典。"""
    if isinstance(record, Mapping):
        return dict(record)
    if is_dataclass(record) and not isinstance(record, type):
        return asdict(record)
    return {}


def _cell(value: Any) -> str:
    """把单元格值转为 HTML 安全文本；None 显示 NA。"""
    if value is None:
        return "NA"
    return escape(str(value))


def _table(headers: Sequence[str], rows: Sequence[Mapping[str, Any]]) -> str:
    """生成统一风格的 HTML 表格。"""
    header_html = "".join(f"<th>{escape(header)}</th>" for header in headers)
    body_lines: list[str] = []
    for row in rows:
        cells = "".join(f"<td>{_cell(row.get(header))}</td>" for header in headers)
        body_lines.append(f"<tr>{cells}</tr>")
    return (
        "<table><thead><tr>"
        + header_html
        + "</tr></thead><tbody>"
        + "".join(body_lines)
        + "</tbody></table>"
    )


def render_summary_table(records: Sequence[ScoreRecord]) -> str:
    """生成归属总表 HTML 片段。"""
    headers = (
        "sample",
        "contig_id",
        "gene_family",
        "species",
        "replicon",
        "mobility_class",
        "raw_score",
    )
    return _table(headers, [_as_dict(record) for record in records])


def render_confidence_table(records: Sequence[ConfidenceRecord]) -> str:
    """生成置信度表 HTML 片段。"""
    headers = ("contig_id", "grade", "value", "basis")
    return _table(headers, [_as_dict(record) for record in records])


def render_evidence_summary(summary: Mapping[str, Any] | None) -> str:
    """生成证据画像摘要 HTML 片段，只格式化已有统计值。"""
    if not summary:
        return "<p>证据画像摘要：NA</p>"
    parts: list[str] = []
    hit_counts = summary.get("hit_counts")
    if hit_counts:
        parts.append("<h3>命中计数</h3>")
        parts.append(
            _table(
                ("evidence_kind", "count"),
                [
                    {"evidence_kind": kind, "count": count}
                    for kind, count in sorted(hit_counts.items())
                ],
            )
        )
    profiles = summary.get("profiles") or []
    if profiles:
        parts.append("<h3>共线性画像</h3>")
        parts.append(
            _table(
                ("contig_id", "evidence_count", "signal", "composite"),
                [_as_dict(profile) for profile in profiles],
            )
        )
    tax_profile = summary.get("sample_tax_profile") or []
    if tax_profile:
        parts.append("<h3>样本级 16S 分类画像（非逐 locus 归属）</h3>")
        parts.append(
            _table(
                (
                    "species",
                    "replicons",
                    "queries",
                    "mean_support",
                    "max_support",
                    "total_support",
                ),
                [_as_dict(profile) for profile in tax_profile],
            )
        )
    return "".join(parts) if parts else "<p>证据画像摘要：NA</p>"


def render_report_html(
    scores: Sequence[ScoreRecord],
    confidences: Sequence[ConfidenceRecord],
    svg_markup: Path | str,
    output: Path,
    *,
    sample: str = "",
    evidence_summary: Mapping[str, Any] | None = None,
) -> None:
    """输出单文件 HTML，CSS 与邻域 SVG 全部内联，离线可打开。"""
    if isinstance(svg_markup, Path):
        svg_text = svg_markup.read_text(encoding="utf-8")
    else:
        svg_text = str(svg_markup)
    document = (
        "<!DOCTYPE html>\n"
        '<html lang="zh-CN">\n'
        "<head>\n"
        '<meta charset="utf-8">\n'
        "<title>EXTARG report</title>\n"
        f"<style>{_CSS}</style>\n"
        "</head>\n"
        "<body>\n"
        "<h1>EXTARG ARG locus report</h1>\n"
        f'<p class="meta">Sample: {escape(sample or "NA")} | '
        "Source: score/ + evidence/ + hits/</p>\n"
        "<h2>归属结论表</h2>\n"
        f"{render_summary_table(scores)}\n"
        "<h2>置信度</h2>\n"
        f"{render_confidence_table(confidences)}\n"
        "<h2>证据画像摘要</h2>\n"
        f"{render_evidence_summary(evidence_summary)}\n"
        "<h2>邻域结构图</h2>\n"
        f'<div class="neighborhood">{svg_text}</div>\n'
        "</body>\n"
        "</html>\n"
    )
    destination = Path(output)
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text(document, encoding="utf-8")


__all__ = [
    "render_summary_table",
    "render_confidence_table",
    "render_evidence_summary",
    "render_report_html",
]
