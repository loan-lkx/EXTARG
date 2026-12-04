"""生成用于冒烟测试的最小合成数据集。

数据全部为确定性合成的随机序列，仅用于验证命令行链路、文件格式与参数接线，
不包含任何真实物种或抗性基因，不应作为生物学结论依据。
"""

from __future__ import annotations

import argparse
import random
from pathlib import Path

BASES = "ACGT"
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")
CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}


def random_dna(rng: random.Random, length: int) -> str:
    return "".join(rng.choice(BASES) for _ in range(length))


def reverse_complement(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]


def translate(seq: str) -> str:
    return "".join(CODON_TABLE.get(seq[i:i + 3].upper(), "X") for i in range(0, len(seq) - 2, 3))


def write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8", newline="\n")


def make_reads(rng: random.Random, template: str, count: int, read_len: int) -> list[str]:
    reads: list[str] = []
    for _ in range(count):
        if len(template) <= read_len:
            start = 0
        else:
            start = rng.randint(0, len(template) - read_len)
        fragment = template[start:start + read_len]
        if rng.random() < 0.5:
            fragment = reverse_complement(fragment)
        reads.append(fragment)
    return reads


def build(out_dir: Path, seed: int = 0) -> dict[str, Path]:
    rng = random.Random(seed)
    out_dir.mkdir(parents=True, exist_ok=True)

    arg_genes = {
        "SMOKEARG1": ("BETA-LACTAMASE", "blaSMOKE-1", random_dna(rng, 720)),
        "SMOKEARG2": ("TETRACYCLINE", "tetSMOKE-1", random_dna(rng, 810)),
    }
    tax_marker = random_dna(rng, 800)
    mge_region = random_dna(rng, 760)
    domain_marker = random_dna(rng, 300)
    mrg_protein = translate(random_dna(rng, 660))

    arg_panel = out_dir / "arg_panel_env.fasta"
    write_text(
        arg_panel,
        "".join(f">{family}|{allele}|{acc}|synthetic\n{seq}\n" for acc, (family, allele, seq) in arg_genes.items()),
    )

    tax_panel = out_dir / "tax_marker_panel.fasta"
    write_text(tax_panel, f">SMOKETAX1|Smoke bacterium|chromosome\n{tax_marker}\n")

    taxonomy = out_dir / "taxonomy.tsv"
    write_text(taxonomy, "SMOKETAX1\tSmoke bacterium\n")

    mge_panel = out_dir / "mge_panel.fasta"
    write_text(mge_panel, f">IS|synthetic|tn_smoke\n{mge_region}\n")

    mrg_panel = out_dir / "mrg_panel.fasta"
    write_text(mrg_panel, f">efflux|synthetic|mrg_smoke\n{mrg_protein}\n")

    domain_panel = out_dir / "domain_marker_panel.fasta"
    write_text(domain_panel, f">Pfam|PF99999|Smoke_domain\n{domain_marker}\n")

    templates = [seq for _, _, seq in arg_genes.values()]
    reads: list[str] = []
    for template in templates:
        reads.extend(make_reads(rng, template, 20, 140))

    reads_fasta = out_dir / "reads.fasta"
    write_text(reads_fasta, "".join(f">read{i + 1}\n{seq}\n" for i, seq in enumerate(reads)))

    reads_fastq = out_dir / "reads.fastq"
    write_text(
        reads_fastq,
        "".join(f"@read{i + 1}\n{seq}\n+\n{'I' * len(seq)}\n" for i, seq in enumerate(reads)),
    )

    return {
        "arg_panel": arg_panel,
        "tax_marker_panel": tax_panel,
        "taxonomy": taxonomy,
        "mge_panel": mge_panel,
        "mrg_panel": mrg_panel,
        "domain_marker_panel": domain_panel,
        "reads_fasta": reads_fasta,
        "reads_fastq": reads_fastq,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="生成 EXTARG 冒烟测试合成数据集")
    parser.add_argument("--out", default="smoke_data", help="输出目录")
    parser.add_argument("--seed", type=int, default=0, help="随机种子，保证可复现")
    args = parser.parse_args(argv)
    out_dir = Path(args.out)
    paths = build(out_dir, seed=args.seed)
    print(f"smoke data written to {out_dir}:")
    for name, path in paths.items():
        print(f"  {name}: {path}")
    print("\n建议（需 PATH 中有 makeblastdb/blastn/blastx）：")
    print(f"  extarg build-db --db smoke_db \\")
    print(f"    --arg-fasta {paths['arg_panel']} \\")
    print(f"    --tax-marker-fasta {paths['tax_marker_panel']} \\")
    print(f"    --taxonomy {paths['taxonomy']} \\")
    print(f"    --mge-panel {paths['mge_panel']} \\")
    print(f"    --mrg-panel {paths['mrg_panel']} --mrg-mode blastx \\")
    print(f"    --domain-mode blastn --domain-marker-fasta {paths['domain_marker_panel']}")
    print(f"  extarg probe S1 --input-fasta {paths['reads_fasta']} \\")
    print(f"    --ref-db {paths['arg_panel']} --workdir smoke_out")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
