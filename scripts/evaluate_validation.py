"""在真值标注上评估 EXTARG 位点预测的指标与置信度校准。

真值表需包含 ``locus_id`` 与 ``true_label`` 两列，且覆盖全部待评估位点
（正例与反例都要有）。预测表默认从 ``attribution_result.tsv`` 读取
``contig_id`` 与 ``final_confidence``；真值中缺失预测的位点按 0.0 计入，
以如实统计漏检。
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any

from extarg.score import evaluation


def build_parser() -> argparse.ArgumentParser:
    """构造评估命令行参数。"""
    parser = argparse.ArgumentParser(prog="evaluate_validation.py")
    parser.add_argument("--truth", required=True, help="真值 TSV，必含 locus_id/true_label")
    parser.add_argument(
        "--predictions",
        required=True,
        help="预测 TSV，默认读取 contig_id/final_confidence",
    )
    parser.add_argument("--locus-column", default=None, help="预测表位点列名（默认自动识别）")
    parser.add_argument("--score-column", default=None, help="预测表分数列名（默认自动识别）")
    parser.add_argument(
        "--threshold",
        type=float,
        default=evaluation.DEFAULT_THRESHOLD,
        help="判定为阳性的分数阈值（默认 0.5）",
    )
    parser.add_argument(
        "--bins",
        type=int,
        default=evaluation.DEFAULT_BINS,
        help="置信度可靠性分箱数（默认 10）",
    )
    parser.add_argument("--out", default=None, help="可选：指标 JSON 输出路径")
    parser.add_argument("--reliability-tsv", default=None, help="可选：可靠性分箱 TSV 输出路径")
    return parser


def _write_json(path: str | Path, payload: dict[str, Any]) -> None:
    """写出缩进 JSON，便于人工与脚本读取。"""
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(
        json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )


def _iter_reports(payload: dict[str, Any]):
    """按样本顺序迭代报告，最后附带合并报告。"""
    for sample, report in payload["per_sample"].items():
        yield f"sample={sample}", report
    yield "pooled", payload["pooled"]


def _write_reliability_tsv(path: str | Path, payload: dict[str, Any]) -> None:
    """把每个样本与合并后的可靠性分箱写成 TSV。"""
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    lines = ["sample\tlower\tupper\tcount\tmean_score\tfraction_positive"]
    for label, report in _iter_reports(payload):
        sample = label.split("=", 1)[1] if label.startswith("sample=") else "__pooled__"
        for row in report["calibration"]["bins"]:
            mean_score = "" if row["mean_score"] is None else f"{row['mean_score']:.6f}"
            fraction = (
                "" if row["fraction_positive"] is None else f"{row['fraction_positive']:.6f}"
            )
            lines.append(
                f"{sample}\t{row['lower']:.4f}\t{row['upper']:.4f}\t{row['count']}\t"
                f"{mean_score}\t{fraction}"
            )
    target.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _print_report(label: str, report: dict[str, Any]) -> None:
    """打印单样本或合并报告的摘要行。"""
    metrics = report["metrics"]
    auc = report["roc_auc"]
    calibration = report["calibration"]
    print(
        f"[{label}] truth={report['support']} positives={report['positives']} "
        f"negatives={report['negatives']} missing={report['missing_predictions']}"
    )
    print(
        f"[{label}] threshold={metrics['threshold']:.2f} tp={metrics['true_positive']} "
        f"fp={metrics['false_positive']} tn={metrics['true_negative']} "
        f"fn={metrics['false_negative']}"
    )
    print(
        f"[{label}] precision={metrics['precision']:.4f} recall={metrics['recall']:.4f} "
        f"specificity={metrics['specificity']:.4f} f1={metrics['f1']:.4f} "
        f"accuracy={metrics['accuracy']:.4f} mcc={metrics['mcc']:.4f}"
    )
    auc_text = "NA" if auc is None else f"{auc:.4f}"
    print(f"[{label}] roc_auc={auc_text}")
    print(
        f"[{label}] ece={calibration['expected_calibration_error']:.4f} "
        f"mce={calibration['maximum_calibration_error']:.4f}"
    )


def main(argv: list[str] | None = None) -> int:
    """执行评估并打印每样本主结果与合并辅助结果。"""
    args = build_parser().parse_args(argv)
    try:
        truth_records = evaluation.load_truth_records(args.truth)
        prediction_records = evaluation.load_prediction_records(
            args.predictions,
            locus_column=args.locus_column,
            score_column=args.score_column,
        )
        report = evaluation.evaluate_by_sample(
            truth_records,
            prediction_records,
            threshold=args.threshold,
            n_bins=args.bins,
            evaluation_unit="contig",
        )
    except (OSError, ValueError) as error:
        print(f"error: {error}", file=sys.stderr)
        return 1

    print(f"evaluation_unit={report['evaluation_unit']} samples={len(report['per_sample'])}")
    for label, sample_report in _iter_reports(report):
        _print_report(label, sample_report)

    if args.out:
        _write_json(args.out, report)
    if args.reliability_tsv:
        _write_reliability_tsv(args.reliability_tsv, report)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
