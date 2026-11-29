"""结果数据结构、邻域图与自包含报告输出。"""

from extarg.report import html, schema, svg
from extarg.report.render import (
    ReportRenderError,
    build_display_records,
    build_evidence_summary,
    build_result_document,
    render_report,
    report_outputs_valid,
    report_paths,
    required_paths,
    validate_inputs,
)

__all__ = [
    "html",
    "schema",
    "svg",
    "ReportRenderError",
    "build_display_records",
    "build_evidence_summary",
    "build_result_document",
    "render_report",
    "report_outputs_valid",
    "report_paths",
    "required_paths",
    "validate_inputs",
]
