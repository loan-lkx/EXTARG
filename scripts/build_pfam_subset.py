from __future__ import annotations

import argparse
import sys
from collections import Counter
from pathlib import Path

from extarg.common import hmmer, pfam


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="build_pfam_subset.py")
    parser.add_argument(
        "--metadata",
        default="assets/panels/domain_metadata.tsv",
        help="Pfam .dat 派生的 domain_metadata.tsv",
    )
    parser.add_argument(
        "--full-hmm",
        default="assets/raw/domain/current_release/Pfam-A.hmm.gz",
        help="全 Pfam HMM（支持 .hmm 或 .hmm.gz）",
    )
    parser.add_argument(
        "--output",
        default="assets/panels/pfam_arg_mge.hmm",
        help="输出子集 HMM",
    )
    parser.add_argument("--manifest", default=None, help="可选：输出选取清单 TSV")
    parser.add_argument("--hmmpress", default="hmmpress", help="hmmpress 可执行文件")
    parser.add_argument("--no-press", action="store_true", help="只生成子集，不建索引")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        entries = pfam.select_pfam_accessions(args.metadata)
    except FileNotFoundError as error:
        print(f"error: {error}", file=sys.stderr)
        return 1
    if not entries:
        print("error: 未选中任何 Pfam 模型", file=sys.stderr)
        return 1

    by_category = Counter(entry.category for entry in entries)
    print(f"selected {len(entries)} Pfam models")
    for category in pfam.CATEGORY_PATTERNS:
        print(f"  {category}: {by_category.get(category, 0)}")

    if args.manifest:
        pfam.write_accession_manifest(entries, args.manifest)
        print(f"manifest: {args.manifest}")

    written = pfam.extract_hmm_records(
        args.full_hmm,
        (entry.accession for entry in entries),
        args.output,
    )
    print(f"wrote {written} HMM records to {args.output}")
    if written != len(entries):
        missing = len(entries) - written
        print(f"error: {missing} selected accessions not found in full HMM", file=sys.stderr)
        return 1

    if not args.no_press:
        runner = hmmer.HmmerRunner(hmmpress=Path(args.hmmpress))
        hmmer.run_hmmpress(runner, Path(args.output), force=True)
        print(f"pressed {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
