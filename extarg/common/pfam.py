"""Pfam-A HMM 子集选取与提取工具。

仅供 **domain 证据通道** 的本地快速迭代使用；最终结果仍应使用全 Pfam。
ARG / MGE / MRG / tax 证据各有独立库，不使用本子集。

选取规则：对 Pfam ``.dat`` 元数据（accession / name / description）按四类
关键词正则做“高召回”筛选并取并集、按 accession 去重。关键词只会命中真实
Pfam 模型，因此相对全库的差异仅在于“可能漏检”，不会引入伪造模型。已知
少量跨类误召回（如 ubiquitin-conjugating、poxvirus 等）不影响正确性，只
带来可忽略的额外模型。
"""

from __future__ import annotations

import gzip
import re
from collections.abc import Iterable, Iterator
from dataclasses import dataclass
from pathlib import Path
from typing import TextIO

# 四类关键词正则；有意偏召回，漏检由“最终使用全 Pfam”兜底。
CATEGORY_PATTERNS: dict[str, str] = {
    "MGE_mobility": (
        r"transposase|integrase|recombinase|resolvase|relaxase|conjugat|"
        r"mobiliz|type IV secretion|virb|vird|\bTraD\b|\bTraG\b|\bMob[A-Z]?\b|"
        r"transposon|\bDDE\b|excisionase|invertase|group II intron|"
        r"retrotransposon|plasmid"
    ),
    "ARG_enzyme": (
        r"lactamase|aminoglycoside|acetyltransferase|nucleotidyltransferase|"
        r"tetracycline|macrolide|chloramphenicol|dihydrofolate reductase|"
        r"sulfonamide|vancomycin|glycopeptide|phosphoethanolamine|rifamp|"
        r"quinolone|rRNA methyltransferase|16S rRNA methyl|23S rRNA methyl"
    ),
    "MRG_transport": (
        r"efflux|ABC transporter|major facilitator|\bMFS\b|\bRND\b|"
        r"AcrB|AcrD|AcrF|\bSMR\b|\bMATE\b|porin|outer membrane|permease"
    ),
    "MRG_regulator": (
        r"\bTetR\b|\bLysR\b|\bAraC\b|\bGntR\b|\bMarR\b|"
        r"response regulator|two-component"
    ),
}


@dataclass(frozen=True)
class PfamEntry:
    """一条被选中的 Pfam 模型元数据。"""

    accession: str
    name: str
    description: str
    category: str


def strip_version(accession: str) -> str:
    """去除 Pfam accession 版本后缀（PF00001.28 -> PF00001）。"""
    token = accession.strip()
    if token.startswith("PF") and "." in token:
        return token.split(".", 1)[0]
    return token


def _iter_metadata(path: str | Path) -> Iterator[tuple[str, str, str]]:
    """惰性读取 Pfam ``.dat`` 派生元数据，产出 (accession, name, description)。"""
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            accession = parts[0].strip()
            name = parts[1].strip()
            description = "\t".join(parts[8:]).strip()
            if accession:
                yield accession, name, description


def select_pfam_accessions(
    metadata_path: str | Path,
    patterns: dict[str, str] | None = None,
) -> list[PfamEntry]:
    """按分类关键词从元数据选取 Pfam 模型，返回按 accession 去重排序的结果。

    同一 accession 命中多个分类时，保留 ``patterns`` 中先出现的分类。
    """
    active = patterns if patterns is not None else CATEGORY_PATTERNS
    compiled = {cat: re.compile(pat, re.IGNORECASE) for cat, pat in active.items()}
    selected: dict[str, PfamEntry] = {}
    for accession, name, description in _iter_metadata(metadata_path):
        key = strip_version(accession)
        if key in selected:
            continue
        for category, regex in compiled.items():
            if regex.search(description):
                selected[key] = PfamEntry(key, name, description, category)
                break
    return sorted(selected.values(), key=lambda entry: entry.accession)


def _record_accession(record: list[str]) -> str | None:
    """从一条 HMM 记录中读取 ACC 行并返回去版本 accession。"""
    for line in record:
        if line.startswith("ACC "):
            tokens = line.split()
            if len(tokens) >= 2:
                return strip_version(tokens[1])
    return None


def _open_hmm_text(hmm_path: str | Path) -> TextIO:
    """以文本方式打开 HMM，透明支持 ``.gz``。"""
    path = Path(hmm_path)
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open(encoding="utf-8")


def iter_selected_hmm_records(
    hmm_path: str | Path,
    accessions: Iterable[str],
) -> Iterator[list[str]]:
    """惰性产出全 Pfam HMM 文件中 accession 命中的完整记录。"""
    wanted = {strip_version(acc) for acc in accessions}
    record: list[str] = []
    with _open_hmm_text(hmm_path) as handle:
        for line in handle:
            if line.startswith("HMMER3/"):
                record = [line]
                continue
            if not record:
                continue
            record.append(line)
            if line.rstrip("\n") == "//":
                accession = _record_accession(record)
                if accession in wanted:
                    yield record
                record = []


def extract_hmm_records(
    hmm_path: str | Path,
    accessions: Iterable[str],
    output_path: str | Path,
) -> int:
    """把命中 accession 的 HMM 记录写入 ``output_path``，返回写入条数。"""
    destination = Path(output_path)
    destination.parent.mkdir(parents=True, exist_ok=True)
    count = 0
    with destination.open("w", encoding="utf-8", newline="\n") as out:
        for record in iter_selected_hmm_records(hmm_path, accessions):
            out.writelines(record)
            count += 1
    return count


def write_accession_manifest(entries: Iterable[PfamEntry], output_path: str | Path) -> None:
    """把选取结果写成 TSV 清单（accession / name / category / description）。"""
    destination = Path(output_path)
    destination.parent.mkdir(parents=True, exist_ok=True)
    with destination.open("w", encoding="utf-8", newline="\n") as out:
        out.write("accession\tname\tcategory\tdescription\n")
        for entry in entries:
            out.write(
                f"{entry.accession}\t{entry.name}\t{entry.category}\t{entry.description}\n"
            )


__all__ = [
    "CATEGORY_PATTERNS",
    "PfamEntry",
    "extract_hmm_records",
    "iter_selected_hmm_records",
    "select_pfam_accessions",
    "strip_version",
    "write_accession_manifest",
]
