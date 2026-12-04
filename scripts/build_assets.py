from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import json
import os
import re
import sys
from collections import defaultdict
from pathlib import Path
from urllib.request import urlretrieve


def load_config(path: str | Path) -> dict:
    config = json.loads(Path(path).read_text(encoding="utf-8"))
    if config.get("schema_version") != 1:
        raise ValueError("unsupported assets config schema_version")
    return config


def root_for(config_path: str | Path) -> Path:
    return Path(config_path).resolve().parent.parent


def resolve_path(root: Path, value: str | Path) -> Path:
    path = Path(value)
    return path if path.is_absolute() else root / path


def relative_path(path: Path, root: Path) -> str:
    try:
        return path.resolve().relative_to(root.resolve()).as_posix()
    except ValueError:
        return path.resolve().as_posix()


def sha256_file(path: str | Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(65536), b""):
            digest.update(block)
    return digest.hexdigest()


def iter_fasta(path: str | Path):
    record_id = None
    chunks: list[str] = []
    with Path(path).open("r", encoding="utf-8", errors="replace") as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if record_id is not None:
                    yield record_id, "".join(chunks)
                record_id = line[1:].strip()
                chunks = []
            elif record_id is not None:
                chunks.append(line)
    if record_id is not None:
        yield record_id, "".join(chunks)


def iter_tsv(path: str | Path, delimiter: str = "\t"):
    with Path(path).open("r", encoding="utf-8-sig", newline="") as handle:
        for raw in handle:
            line = raw.rstrip("\r\n")
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            yield [field.strip() for field in line.split(delimiter)]


def read_named_tsv(path: Path, required: list[str]) -> list[dict[str, str]]:
    with Path(path).open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            raise ValueError(f"missing TSV header: {path}")
        missing = [name for name in required if name not in reader.fieldnames]
        if missing:
            raise ValueError(f"TSV {path} missing columns: {', '.join(missing)}")
        return [
            {key: (value or "").strip() for key, value in row.items() if key is not None}
            for row in reader
        ]


def load_card_family_map(path: Path) -> dict[str, tuple[str, str]]:
    result: dict[str, tuple[str, str]] = {}
    for row in read_named_tsv(path, ["ARO Accession", "AMR Gene Family", "CARD Short Name"]):
        accession = row["ARO Accession"]
        family = row["AMR Gene Family"]
        allele = row["CARD Short Name"]
        if not accession or not family:
            raise ValueError(f"incomplete CARD family mapping row: {row}")
        value = (family, allele)
        if accession in result and result[accession] != value:
            raise ValueError(f"conflicting CARD family mapping for {accession}")
        result[accession] = value
    return result


def load_card_categories(path: Path) -> dict[str, set[str]]:
    result: dict[str, set[str]] = defaultdict(set)
    for row in read_named_tsv(path, ["DNA Accession", "AMR Gene Family"]):
        dna_accession = row["DNA Accession"]
        family = row["AMR Gene Family"]
        if dna_accession and family:
            result[dna_accession].add(family)
    return dict(result)


def iter_pfam_dat(path: str | Path):
    """惰性解析 Pfam-A.hmm.dat（Stockholm 元数据）；支持 .gz。"""
    open_func = gzip.open if str(path).lower().endswith(".gz") else open
    with open_func(path, "rt", encoding="utf-8", errors="replace") as handle:
        fields: dict[str, str] = {}
        for raw in handle:
            line = raw.rstrip("\r\n")
            if line.startswith("#=GF "):
                tag, _, value = line[5:].partition(" ")
                fields[tag.strip()] = value.strip()
            elif line.strip() == "//":
                if fields:
                    yield fields
                fields = {}
        if fields:
            yield fields


def _pfam_ga_thresholds(value: str) -> tuple[str, str]:
    """解析 GA 行的序列/结构域阈值，兼容 ``27; 27;`` 与 ``27.0 27.0;``。"""
    values = re.findall(r"[-+]?\d+(?:\.\d+)?", value or "")
    if not values:
        return "none", "none"
    if len(values) == 1:
        return values[0], values[0]
    return values[0], values[1]


def pfam_dat_to_rows(path: str | Path) -> list[list[str]]:
    """把 Pfam-A.hmm.dat 转为 domain_metadata TSV 行。"""
    rows: list[list[str]] = []
    for fields in iter_pfam_dat(path):
        accession = fields.get("AC", "")
        name = fields.get("ID", "")
        if not accession or not name:
            raise ValueError(f"Pfam .dat entry missing ID/AC: {fields!r}")
        ga_sequence, ga_domain = _pfam_ga_thresholds(fields.get("GA", ""))
        rows.append(
            [
                accession.split(".", 1)[0],
                safe_header_field(name, keep_spaces=False),
                safe_header_field(fields.get("TP", ""), keep_spaces=False) or "none",
                safe_header_field(fields.get("CL", ""), keep_spaces=False) or "none",
                ga_sequence,
                ga_domain,
                safe_header_field(fields.get("ML", ""), keep_spaces=False) or "none",
                safe_header_field(accession, keep_spaces=False),
                safe_header_field(fields.get("DE", ""), keep_spaces=True) or "none",
            ]
        )
    return rows


def safe_header_field(value: str, *, keep_spaces: bool) -> str:
    text = re.sub(r"[\t\r\n|]+", "_", value.strip())
    text = re.sub(r"\s+", " " if keep_spaces else "_", text)
    return re.sub(r"_+", "_", text).strip("_")


def card_fields_from_header(
    header: str,
    family_map: dict[str, tuple[str, str]],
    categories: dict[str, set[str]] | None,
) -> tuple[str, str, str, str]:
    parts = [part.strip() for part in header.split("|")]
    if len(parts) < 6:
        raise ValueError(f"unexpected CARD homolog header: {header}")
    dna_accession, aro_accession = parts[1], parts[4]
    header_allele = parts[5].split()[0] if parts[5] else ""
    if aro_accession not in family_map:
        raise ValueError(f"CARD ARO accession {aro_accession} missing from family map")
    family, map_allele = family_map[aro_accession]
    allele = header_allele or map_allele
    if not allele:
        raise ValueError(f"CARD ARO accession {aro_accession} has no allele name")
    if categories is not None:
        expected = categories.get(dna_accession)
        if expected and family not in expected:
            raise ValueError(f"CARD family mismatch for {dna_accession}: {family}")
    return family, allele, aro_accession, "CARD"


def card_records_to_fasta(
    records: list[tuple[str, str]],
    family_map: dict[str, tuple[str, str]],
    categories: dict[str, set[str]] | None,
) -> list[tuple[str, str]]:
    result = []
    for header, sequence in records:
        family, allele, accession, source = card_fields_from_header(header, family_map, categories)
        fields = [safe_header_field(value, keep_spaces=False) for value in (family, allele)]
        result.append((f"{fields[0]}|{fields[1]}|{accession}|{source}", sequence))
    return result


def card_records_to_rows(
    records: list[tuple[str, str]],
    family_map: dict[str, tuple[str, str]],
    categories: dict[str, set[str]] | None,
) -> list[list[str]]:
    rows = []
    for header, _sequence in records:
        family, allele, accession, source = card_fields_from_header(header, family_map, categories)
        rows.append(
            [
                safe_header_field(family, keep_spaces=True),
                safe_header_field(allele, keep_spaces=True),
                accession,
                source,
            ]
        )
    return rows


def parse_bacmet_header(header: str) -> tuple[str, str, str, str]:
    parts = [part.strip() for part in header.split("|")]
    if len(parts) < 3:
        raise ValueError(f"unexpected BacMet header: {header}")
    bacmet_id = parts[0]
    if len(parts) >= 5 and parts[2] in ("tr", "sp"):
        gene = parts[1]
        accession = parts[3]
        description = " ".join(parts[4:])
    elif len(parts) >= 4 and parts[1] in ("tr", "sp"):
        gene = ""
        accession = parts[2]
        description = " ".join(parts[3:])
    else:
        gene = parts[1]
        accession = parts[2]
        description = " ".join(parts[3:])
    if not bacmet_id or not accession:
        raise ValueError(f"incomplete BacMet header: {header}")
    return bacmet_id, gene, accession, description


def load_rankedlineage(path: Path, taxids: set[str] | None = None) -> dict[str, dict[str, str]]:
    """读取 rankedlineage.dmp，返回 taxid -> {name,species,genus,...}。"""
    wanted = None if taxids is None else {str(t) for t in taxids}
    result: dict[str, dict[str, str]] = {}
    with Path(path).open("r", encoding="utf-8", errors="replace") as handle:
        for raw in handle:
            parts = [part.strip() for part in raw.rstrip("\n\r").split("|")]
            if len(parts) < 10:
                continue
            taxid = parts[0]
            if wanted is not None and taxid not in wanted:
                continue
            result[taxid] = {
                "tax_id": taxid,
                "tax_name": parts[1],
                "species": parts[2],
                "genus": parts[3],
                "family": parts[4],
                "order": parts[5],
                "class": parts[6],
                "phylum": parts[7],
                "kingdom": parts[8],
                "superkingdom": parts[9],
            }
            if wanted is not None and len(result) == len(wanted):
                break
    return result


def iter_refseq16s_gbff(path: Path):
    """从 RefSeq 16S GenBank flat file 提取 accession、organism、taxid。"""
    accession = ""
    version = ""
    organism_parts: list[str] = []
    in_organism = False
    in_source = False
    taxid = ""
    with Path(path).open("r", encoding="utf-8", errors="replace") as handle:
        for raw in handle:
            line = raw.rstrip("\n\r")
            if line.startswith("LOCUS "):
                accession = ""
                version = ""
                organism_parts = []
                in_organism = False
                in_source = False
                taxid = ""
                continue
            if line.startswith("ACCESSION "):
                accession = line.split()[1].strip() if len(line.split()) > 1 else ""
                continue
            if line.startswith("VERSION "):
                parts = line.split()
                if len(parts) >= 2:
                    version = parts[1].strip()
                continue
            if line.startswith("  ORGANISM  "):
                in_organism = True
                organism_parts = [line[12:].strip()]
                continue
            if in_organism:
                if line.startswith("            "):
                    stripped = line.strip()
                    if stripped and not stripped.endswith("."):
                        organism_parts.append(stripped)
                    elif stripped:
                        organism_parts.append(stripped.rstrip("."))
                        in_organism = False
                    else:
                        in_organism = False
                else:
                    in_organism = False
            if line.startswith("SOURCE "):
                in_source = True
                continue
            if in_source and line.startswith("                     /db_xref=\"taxon:"):
                taxid = line.split('"taxon:', 1)[1].split('"', 1)[0].strip()
                continue
            if line.startswith("//"):
                acc = version or accession
                organism = " ".join(part for part in organism_parts if part).strip()
                organism = re.sub(r"\s+", " ", organism)
                if acc and organism and taxid:
                    yield {"accession": acc, "organism": organism, "taxid": taxid}
                accession = ""
                version = ""
                organism_parts = []
                in_organism = False
                in_source = False
                taxid = ""


def refseq16s_records(
    gbff_paths: list[Path],
    rankedlineage_path: Path,
) -> list[dict[str, str]]:
    """从 RefSeq 16S gbff + rankedlineage 生成标准化记录。"""
    entries: list[dict[str, str]] = []
    taxids: set[str] = set()
    for path in gbff_paths:
        for row in iter_refseq16s_gbff(path):
            entries.append(row)
            taxids.add(row["taxid"])
    lineage = load_rankedlineage(rankedlineage_path, taxids=taxids)
    missing = taxids - set(lineage)
    if missing:
        sample = ", ".join(sorted(missing)[:5])
        raise ValueError(f"rankedlineage missing {len(missing)} taxids: {sample}")
    records: list[dict[str, str]] = []
    for row in entries:
        info = lineage[row["taxid"]]
        species = info.get("species") or info.get("tax_name") or row["organism"]
        records.append(
            {
                "accession": row["accession"],
                "species": species,
                "replicon": "chromosome",
                "taxid": row["taxid"],
                "organism": row["organism"],
            }
        )
    return records


def refseq16s_marker_panel(
    fna_paths: list[Path],
    gbff_paths: list[Path],
    rankedlineage_path: Path,
) -> tuple[list[tuple[str, str]], list[list[str]]]:
    """生成 tax marker FASTA 与 taxonomy map TSV。

    FASTA 记录来自 RefSeq 16S fna，物种来自 gbff/taxon -> rankedlineage。
    taxonomy.tsv 行格式：accession<TAB>species。
    """
    meta = refseq16s_records(gbff_paths, rankedlineage_path)
    by_acc = {row["accession"]: row for row in meta}
    seen: set[str] = set()
    fasta: list[tuple[str, str]] = []
    for path in fna_paths:
        for header, sequence in iter_fasta(path):
            accession = header.split()[0].strip()
            row = by_acc.get(accession)
            if row is None:
                continue
            if accession in seen:
                raise ValueError(f"duplicate RefSeq16S accession: {accession}")
            seen.add(accession)
            safe_species = safe_header_field(row["species"], keep_spaces=False)
            fasta.append((f"{accession}|{safe_species}|chromosome", sequence))
    missing = sorted(set(by_acc) - seen)
    if missing:
        sample = ", ".join(missing[:5])
        raise ValueError(f"RefSeq16S gbff accessions missing in fna: {sample}")
    tsv = [[row["accession"], safe_header_field(row["species"], keep_spaces=True)] for row in meta]
    return fasta, tsv


def load_bacmet_mapping(path: Path) -> dict[tuple[str, str], dict[str, str]]:
    result: dict[tuple[str, str], dict[str, str]] = {}
    for row in read_named_tsv(path, ["BacMet_ID", "Gene_name", "Accession"]):
        key = (row["BacMet_ID"], row["Accession"])
        if not key[0] or not key[1] or not row["Gene_name"]:
            raise ValueError(f"incomplete BacMet mapping row: {row}")
        if key in result and result[key] != row:
            raise ValueError(f"conflicting BacMet mapping for {key}")
        result[key] = row
    return result


MGE_TYPE_ORDER = ("IS", "integrase", "transposase", "conjugation")


def infer_mge_type(name: str) -> str:
    token = name.strip().split()[0]
    low = token.lower()
    if low.startswith("in_tn") or low.startswith("in"):
        return "integrase"
    if low.startswith("isfinder_is") or re.match(r"^is[a-z0-9]", low):
        if low.startswith("iscr"):
            return "transposase"
        return "IS"
    if low.startswith("tn") or "transpos" in low:
        return "transposase"
    if low.startswith("kappa") or "ice" in low or "ime" in low or "conj" in low or re.search(r"(^|[_\-.])tra([_\-.]|$)", low):
        return "conjugation"
    raise ValueError(f"cannot infer MGE type for '{name}'")


def infer_mge_source(name: str) -> str:
    return "ISfinder" if name.strip().lower().startswith("isfinder_") else "TnCentral"


def mge_records_to_fasta(records: list[tuple[str, str]]) -> list[tuple[str, str]]:
    result: list[tuple[str, str]] = []
    seen: dict[str, str] = {}
    for header, sequence in records:
        raw_name = header.strip().split()[0]
        mge_type = infer_mge_type(raw_name)
        source = infer_mge_source(raw_name)
        name = safe_header_field(raw_name, keep_spaces=False)
        seq = "".join(sequence.split()).upper()
        if not seq:
            raise ValueError(f"MGE record '{raw_name}' has empty sequence")
        if any(ch not in "ACGTN" for ch in seq):
            print(f"warning: skipping MGE record '{raw_name}' with non-ACGTN characters", file=sys.stderr)
            continue
        if name in seen and seen[name] != seq:
            raise ValueError(f"duplicate MGE record name with conflicting sequence: {name}")
        if name in seen:
            continue
        seen[name] = seq
        result.append((f"{mge_type}|{source}|{name}", seq))
    return result


def infer_bacmet_mrg_type(gene: str, description: str) -> str:
    text = f"{description} {gene}".upper()
    gene_upper = gene.upper()
    regulator = (
        "REGULATOR",
        "REPRESSOR",
        "ACTIVATOR",
        "RESPONSE REGULATOR",
        "TWO-COMPONENT",
        "SENSOR KINASE",
        "TRANSCRIPTION",
        "DNA-BINDING",
    )
    efflux = (
        "EFFLUX",
        "PUMP",
        "TRANSPORTER",
        "TRANSPORT PROTEIN",
        "PERMEASE",
        "PORTER",
        "MEMBRANE FUSION",
        "MULTIDRUG RESISTANCE",
        "RND FAMILY",
    )
    porin = ("PORIN", "OUTER MEMBRANE PROTEIN", "OUTER MEMBRANE CHANNEL", "OMP")
    modifier = (
        "REDUCTASE",
        "OXIDASE",
        "DEHYDROGENASE",
        "METHYLTRANSFERASE",
        "ACETYLTRANSFERASE",
        "TRANSFERASE",
        "HYDROLASE",
        "PHOSPHATASE",
        "KINASE",
        "GLUTAREDOXIN",
        "METALLOTHIONEIN",
        "SUPEROXIDE DISMUTASE",
        "CATALASE",
        "PEROXIDASE",
        "SYNTHASE",
        "ISOMERASE",
        "DECARBOXYLASE",
        "AMIDASE",
        "NITROREDUCTASE",
        "OXIDOREDUCTASE",
    )
    if any(term in text for term in regulator):
        return "regulator"
    if any(term in text for term in efflux):
        return "efflux"
    if any(term in text for term in porin) or gene_upper.startswith(("OMP", "OPR", "POR")):
        return "porin"
    if any(term in text for term in modifier):
        return "modifier"
    if gene_upper.startswith(("ACR", "ADE", "MEX", "EMR", "MDF", "QAC", "EBR", "MRS", "MDT", "SUG", "NOR", "SME", "BCR", "ABE", "TOL")):
        return "efflux"
    if gene_upper.startswith(("ARS", "SOD", "KAT", "AHP", "TRX", "GST", "MER", "NAR", "NIR", "URE")):
        return "modifier"
    if gene_upper.endswith(("R", "S")):
        return "regulator"
    return "other"

def bacmet_records_to_fasta(
    records: list[tuple[str, str]],
    mapping: dict[tuple[str, str], dict[str, str]],
) -> list[tuple[str, str]]:
    result: list[tuple[str, str]] = []
    seen_names: set[str] = set()
    for header, sequence in records:
        bacmet_id, gene, accession, description = parse_bacmet_header(header)
        row = mapping.get((bacmet_id, accession))
        if row is None:
            raise ValueError(f"BacMet header missing from mapping: {header}")
        mapped_gene = row["Gene_name"]
        header_gene = safe_header_field(gene, keep_spaces=False).upper()
        mapped_key = safe_header_field(mapped_gene, keep_spaces=False).upper()
        aliases = {("OPMD/NMPC", "OMPD/NMPC"), ("COPA", "PCOA")}
        if header_gene and header_gene != mapped_key and (header_gene, mapped_key) not in aliases:
            raise ValueError(f"BacMet gene mismatch for {bacmet_id}/{accession}: {gene} vs {mapped_gene}")
        mrg_type = infer_bacmet_mrg_type(mapped_gene, description)
        name = safe_header_field(f"{bacmet_id}_{mapped_gene}_{accession}", keep_spaces=False)
        if name in seen_names:
            raise ValueError(f"duplicate BacMet panel name: {name}")
        seen_names.add(name)
        result.append((f"{mrg_type}|BacMet2|{name}", sequence))
    return result


def render_fasta(records: list[tuple[str, str]]) -> str:
    buffer = io.StringIO(newline="\n")
    for header, sequence in records:
        buffer.write(f">{header}\n")
        for offset in range(0, len(sequence), 80):
            buffer.write(sequence[offset : offset + 80] + "\n")
    return buffer.getvalue()


def render_tsv(rows: list[list[str]]) -> str:
    buffer = io.StringIO(newline="\n")
    writer = csv.writer(buffer, delimiter="\t", lineterminator="\n")
    writer.writerows(rows)
    return buffer.getvalue()


def write_text(path: Path, text: str) -> None:
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        handle.write(text)


def canonical_fasta(
    records: list[tuple[str, str]],
    fields: list[str],
    allowed: dict,
) -> list[tuple[str, str]]:
    seen_records: dict[str, str] = {}
    seen_accessions: dict[str, str] = {}
    accession_index = fields.index("accession") if "accession" in fields else None
    result: list[tuple[str, str]] = []
    for header, raw_sequence in records:
        parts = [part.strip() for part in header.split("|")]
        if len(parts) != len(fields):
            raise ValueError(f"FASTA header '{header}' expects {len(fields)} fields")
        if any(not part or part == "." for part in parts):
            raise ValueError(f"FASTA header '{header}' contains an empty field")
        for field, value in zip(fields, parts):
            values = allowed.get(field)
            if values and value not in values:
                raise ValueError(f"FASTA header '{header}' has invalid {field}: {value}")
        sequence = "".join(raw_sequence.split()).upper()
        if not sequence:
            raise ValueError(f"FASTA record '{header}' has an empty sequence")
        if header in seen_records:
            if seen_records[header] != sequence:
                raise ValueError(f"FASTA header '{header}' has conflicting sequences")
            continue
        seen_records[header] = sequence
        if accession_index is not None:
            accession = parts[accession_index]
            if accession in seen_accessions and seen_accessions[accession] != header:
                raise ValueError(f"duplicate accession '{accession}' in FASTA panel")
            seen_accessions[accession] = header
        result.append((header, sequence))
    result.sort(key=lambda item: item[0])
    return result


def canonical_tsv(
    rows: list[list[str]],
    fields: list[str],
    has_header: bool,
    key_fields: list[str] | None = None,
) -> list[list[str]]:
    data = rows[1:] if has_header and rows else rows
    key_indices = [fields.index(name) for name in (key_fields or fields[:1])]
    seen: dict[str, str] = {}
    result: list[list[str]] = []
    for row in data:
        if len(row) != len(fields):
            raise ValueError(f"TSV row {row!r} expects {len(fields)} fields")
        if any(not field or field == "." for field in row):
            raise ValueError(f"TSV row {row!r} contains an empty field")
        key = "\t".join(row[index] for index in key_indices)
        value = "\t".join(row)
        if key in seen:
            if seen[key] != value:
                raise ValueError(f"duplicate TSV key '{key}' has conflicting values")
            continue
        seen[key] = value
        result.append(row)
    result.sort(key=lambda row: "\t".join(row[index] for index in key_indices))
    return result


def normalize_panel(panel: dict, root: Path, out_dir: Path) -> dict:
    kind = panel["kind"]
    fields = list(panel["header_fields"])
    allowed = dict(panel.get("allowed", {}))
    source_paths = []
    for source in panel.get("inputs", []):
        path = resolve_path(root, source["path"])
        if not path.is_file():
            if source.get("optional"):
                continue
            raise FileNotFoundError(f"missing raw asset: {path}")
        source_paths.append(path)
    target = out_dir / panel["target"]
    target.parent.mkdir(parents=True, exist_ok=True)
    if panel.get("transform") == "mge_tncentral_isfinder":
        if kind != "fasta":
            raise ValueError("mge_tncentral_isfinder supports only fasta targets")
        records: list[tuple[str, str]] = []
        for path in source_paths:
            records.extend(iter_fasta(path))
        canonical = canonical_fasta(mge_records_to_fasta(records), fields, allowed)
        write_text(target, render_fasta(canonical))
        return {
            "id": panel["id"],
            "kind": kind,
            "path": relative_path(target, root),
            "record_count": len(canonical),
            "sources": [relative_path(path, root) for path in source_paths],
        }
    if panel.get("transform") == "bacmet_exp":
        by_role: dict[str, list[Path]] = defaultdict(list)
        for source in panel.get("inputs", []):
            by_role[source.get("role", "primary")].append(resolve_path(root, source["path"]))

        def single_role(role: str) -> Path:
            paths = by_role.get(role, [])
            if len(paths) != 1:
                raise ValueError(f"BacMet panel expects exactly one '{role}' input")
            return paths[0]

        if kind != "fasta":
            raise ValueError("BacMet panel transform supports only fasta targets")
        records = list(iter_fasta(single_role("sequences")))
        mapping = load_bacmet_mapping(single_role("mapping"))
        canonical = canonical_fasta(bacmet_records_to_fasta(records, mapping), fields, allowed)
        write_text(target, render_fasta(canonical))
        return {
            "id": panel["id"],
            "kind": kind,
            "path": relative_path(target, root),
            "record_count": len(canonical),
            "sources": [relative_path(path, root) for path in source_paths],
        }
    if panel.get("transform") == "refseq16s_markers":
        by_role: dict[str, list[Path]] = defaultdict(list)
        for source in panel.get("inputs", []):
            by_role[source.get("role", "primary")].append(resolve_path(root, source["path"]))
        fna_paths = by_role.get("fna", [])
        gbff_paths = by_role.get("gbff", [])
        lineage_paths = by_role.get("rankedlineage", [])
        if not fna_paths or not gbff_paths or len(lineage_paths) != 1:
            raise ValueError("refseq16s_markers requires fna, gbff and one rankedlineage input")
        fasta, tsv_rows = refseq16s_marker_panel(fna_paths, gbff_paths, lineage_paths[0])
        if kind == "fasta":
            canonical = canonical_fasta(fasta, fields, allowed)
            write_text(target, render_fasta(canonical))
            return {
                "id": panel["id"],
                "kind": kind,
                "path": relative_path(target, root),
                "record_count": len(canonical),
                "sources": [relative_path(path, root) for path in source_paths],
            }
        if kind == "tsv":
            canonical_rows = canonical_tsv(tsv_rows, fields, bool(panel.get("has_header", False)), panel.get("key_fields"))
            write_text(target, render_tsv(canonical_rows))
            return {
                "id": panel["id"],
                "kind": kind,
                "path": relative_path(target, root),
                "record_count": len(canonical_rows),
                "sources": [relative_path(path, root) for path in source_paths],
            }
        raise ValueError("refseq16s_markers supports only fasta or tsv targets")
    if panel.get("transform") == "card_protein_homolog":
        by_role: dict[str, list[Path]] = defaultdict(list)
        for source in panel.get("inputs", []):
            by_role[source.get("role", "primary")].append(resolve_path(root, source["path"]))

        def single_role(role: str) -> Path:
            paths = by_role.get(role, [])
            if len(paths) != 1:
                raise ValueError(f"CARD panel expects exactly one '{role}' input")
            return paths[0]

        records = list(iter_fasta(single_role("sequences")))
        family_map = load_card_family_map(single_role("family_map"))
        category_paths = by_role.get("category_map", [])
        if len(category_paths) > 1:
            raise ValueError("CARD panel expects at most one 'category_map' input")
        categories = load_card_categories(category_paths[0]) if category_paths else None
        report = {
            "id": panel["id"],
            "kind": kind,
            "path": relative_path(target, root),
            "sources": [relative_path(path, root) for path in source_paths],
        }
        if kind == "fasta":
            canonical = canonical_fasta(card_records_to_fasta(records, family_map, categories), fields, allowed)
            write_text(target, render_fasta(canonical))
            report["record_count"] = len(canonical)
            return report
        if kind == "tsv":
            rows = card_records_to_rows(records, family_map, categories)
            canonical_rows = canonical_tsv(rows, fields, bool(panel.get("has_header", False)), panel.get("key_fields"))
            write_text(target, render_tsv(canonical_rows))
            report["record_count"] = len(canonical_rows)
            return report
        raise ValueError(f"unsupported panel kind: {kind}")
    if panel.get("transform") == "pfam_hmm_dat":
        if kind != "tsv":
            raise ValueError("pfam_hmm_dat supports only tsv targets")
        if len(source_paths) != 1:
            raise ValueError("pfam_hmm_dat expects exactly one metadata input")
        rows = pfam_dat_to_rows(source_paths[0])
        canonical_rows = canonical_tsv(
            rows, fields, bool(panel.get("has_header", False)), panel.get("key_fields")
        )
        write_text(target, render_tsv(canonical_rows))
        return {
            "id": panel["id"],
            "kind": kind,
            "path": relative_path(target, root),
            "record_count": len(canonical_rows),
            "sources": [relative_path(path, root) for path in source_paths],
        }
    if kind == "fasta":
        records: list[tuple[str, str]] = []
        for path in source_paths:
            records.extend(iter_fasta(path))
        canonical = canonical_fasta(records, fields, allowed)
        write_text(target, render_fasta(canonical))
        return {
            "id": panel["id"],
            "kind": kind,
            "path": relative_path(target, root),
            "record_count": len(canonical),
            "sources": [relative_path(path, root) for path in source_paths],
        }
    if kind == "tsv":
        rows: list[list[str]] = []
        for path in source_paths:
            rows.extend(iter_tsv(path, panel.get("delimiter", "\t")))
        canonical_rows = canonical_tsv(rows, fields, bool(panel.get("has_header", False)), panel.get("key_fields"))
        write_text(target, render_tsv(canonical_rows))
        return {
            "id": panel["id"],
            "kind": kind,
            "path": relative_path(target, root),
            "record_count": len(canonical_rows),
            "sources": [relative_path(path, root) for path in source_paths],
        }
    raise ValueError(f"unsupported panel kind: {kind}")


def validate_panel(panel: dict, root: Path, out_dir: Path) -> dict:
    kind = panel["kind"]
    fields = list(panel["header_fields"])
    allowed = dict(panel.get("allowed", {}))
    target = out_dir / panel["target"]
    if not target.is_file():
        raise FileNotFoundError(f"missing normalized asset: {target}")
    if kind == "fasta":
        records = list(iter_fasta(target))
        canonical = canonical_fasta(records, fields, allowed)
        if target.read_text(encoding="utf-8") != render_fasta(canonical):
            raise ValueError(f"asset '{target}' is not in canonical order or wrapping")
    elif kind == "tsv":
        rows = list(iter_tsv(target))
        canonical_rows = canonical_tsv(rows, fields, False, panel.get("key_fields"))
        if target.read_text(encoding="utf-8") != render_tsv(canonical_rows):
            raise ValueError(f"asset '{target}' is not in canonical order")
    else:
        raise ValueError(f"unsupported panel kind: {kind}")
    return {
        "id": panel["id"],
        "kind": kind,
        "path": relative_path(target, root),
        "record_count": len(canonical) if kind == "fasta" else len(canonical_rows),
        "sha256": sha256_file(target),
    }


def build_sources_report(config: dict, root: Path) -> list[dict]:
    entries: list[dict] = []
    seen: dict[tuple[str, str], dict] = {}

    def add_source(panel_id: str | None, source: dict) -> None:
        path = resolve_path(root, source["path"])
        used_by = list(source.get("used_by", []))
        if not used_by and panel_id is not None and "used_by" not in source:
            if source.get("optional"):
                used_by = [panel_id] if path.is_file() else []
            else:
                used_by = [panel_id]
        entry = {
            "panel_id": panel_id,
            "role": source.get("role", "primary"),
            "path": relative_path(path, root),
            "url": source.get("url"),
            "download_page": source.get("download_page"),
            "version": source.get("version"),
            "access_date": source.get("access_date"),
            "license": source.get("license"),
            "citation": source.get("citation"),
            "provenance_status": source.get("provenance_status", "unspecified"),
            "sha256": None,
            "byte_size": None,
            "used_by": used_by,
        }
        key = (entry["path"], entry["role"])
        if "redistribution" in source:
            entry["redistribution"] = source.get("redistribution")
        if "notes" in source:
            entry["notes"] = source.get("notes")
        if path.is_file():
            actual = sha256_file(path)
            expected = source.get("sha256")
            if expected and expected.lower() != actual:
                raise ValueError(f"sha256 mismatch for {entry['path']}: expected {expected.lower()}, got {actual}")
            entry["sha256"] = actual
            entry["byte_size"] = path.stat().st_size
        elif source.get("sha256") and not source.get("optional"):
            raise FileNotFoundError(f"source with configured sha256 is missing: {entry['path']}")
        if key in seen:
            for panel in entry["used_by"]:
                if panel not in seen[key]["used_by"]:
                    seen[key]["used_by"].append(panel)
            return
        seen[key] = entry
        entries.append(entry)

    for source in config.get("sources", []):
        add_source(source.get("panel_id"), source)
    for panel in config["panels"]:
        for source in panel.get("inputs", []):
            add_source(panel["id"], source)
    return entries


def write_manifest(config: dict, root: Path, out_dir: Path, manifest_path: Path, panels: list[dict]) -> None:
    sources = build_sources_report(config, root)
    src_by_panel: dict[str, list[dict]] = {}
    for src in sources:
        for pid in src.get("used_by", []):
            src_by_panel.setdefault(pid, []).append(src)
    for panel in panels:
        used = src_by_panel.get(panel.get("id"), [])
        if any(s.get("redistribution") == "prohibited" for s in used):
            panel["redistribution"] = "prohibited"
            panel["notes"] = panel.get("notes") or "Contains restricted sources; do not redistribute derived panel."
        elif any(s.get("redistribution") == "allowed" for s in used):
            panel.setdefault("redistribution", "allowed")
    manifest = {
        "schema_version": 1,
        "release": config.get("release", "extarg-assets-v1.0"),
        "panels": panels,
        "sources": sources,
        "deprecated": config.get("deprecated", []),
    }
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    manifest_path.write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    checksum_lines = []
    for entry in panels:
        checksum_lines.append(f"{entry['sha256']}  {entry['path']}\n")
    checksum_path = manifest_path.parent / "checksums.sha256"
    write_text(checksum_path, "".join(checksum_lines))


def iter_fetch_sources(config: dict):
    """按配置顺序遍历需获取的原始来源，路径去重，包含顶层 sources 与各面板 inputs。"""
    seen: set[str] = set()
    for source in config.get("sources", []):
        path = source.get("path")
        if path and path not in seen:
            seen.add(path)
            yield source
    for panel in config.get("panels", []):
        for source in panel.get("inputs", []):
            path = source.get("path")
            if path and path not in seen:
                seen.add(path)
                yield source


def cmd_fetch(config_path: Path, args: argparse.Namespace) -> int:
    config = load_config(config_path)
    root = root_for(config_path)
    downloaded: list[str] = []
    skipped: list[str] = []
    manual: list[str] = []
    failed: list[str] = []
    for source in iter_fetch_sources(config):
        path = resolve_path(root, source["path"])
        url = source.get("url")
        expected = (source.get("sha256") or "").strip().lower() or None
        if not url:
            page = source.get("download_page") or "official release page"
            label = source.get("panel_id") or source.get("role") or "source"
            manual.append(f"{label}:{source.get('role', 'primary')} -> {path} ({page})")
            continue
        if path.is_file() and not args.force:
            actual = sha256_file(path)
            if expected is None or actual == expected:
                skipped.append(str(path))
                continue
        path.parent.mkdir(parents=True, exist_ok=True)
        temp = path.with_name(path.name + ".part")
        try:
            urlretrieve(url, str(temp))
            actual = sha256_file(temp)
            if expected is not None and actual != expected:
                temp.unlink(missing_ok=True)
                failed.append(f"{path}: sha256 mismatch (expected {expected}, got {actual})")
                continue
            os.replace(temp, path)
            downloaded.append(str(path))
        except OSError as error:
            if temp.exists():
                temp.unlink(missing_ok=True)
            failed.append(f"{path}: {error}")
    for path in downloaded:
        print(f"downloaded: {path}")
    for path in skipped:
        print(f"up-to-date: {path}")
    if failed:
        print("download failed:")
        for line in failed:
            print(f"  {line}")
    if manual:
        print("manual download required:")
        for line in manual:
            print(f"  {line}")
    if args.normalize and not manual and not failed:
        return cmd_normalize(config_path, args)
    return 2 if (manual or failed) else 0


def cmd_normalize(config_path: Path, args: argparse.Namespace) -> int:
    config = load_config(config_path)
    root = root_for(config_path)
    out_dir = resolve_path(root, args.out)
    for panel in config["panels"]:
        report = normalize_panel(panel, root, out_dir)
        print(f"normalized {report['id']}: {report['path']} ({report['record_count']} records)")
    return 0


def cmd_validate(config_path: Path, args: argparse.Namespace) -> int:
    config = load_config(config_path)
    root = root_for(config_path)
    out_dir = resolve_path(root, args.out)
    manifest_path = resolve_path(root, args.manifest)
    panels = []
    for panel in config["panels"]:
        report = validate_panel(panel, root, out_dir)
        panels.append(report)
        print(f"validated {report['id']}: {report['record_count']} records")
    write_manifest(config, root, out_dir, manifest_path, panels)
    print(f"manifest: {relative_path(manifest_path, root)}")
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="build_assets.py")
    parser.add_argument("--config", default="assets/sources.json")
    subparsers = parser.add_subparsers(dest="command", required=True)
    fetch_parser = subparsers.add_parser("fetch")
    fetch_parser.add_argument("--force", action="store_true", help="忽略已存在文件并强制重新下载")
    fetch_parser.add_argument("--normalize", action="store_true", help="下载与校验完成后立即执行 normalize")
    fetch_parser.add_argument("--out", default="assets/panels", help="normalize 输出目录（配合 --normalize）")
    normalize_parser = subparsers.add_parser("normalize")
    normalize_parser.add_argument("--out", default="assets/panels")
    validate_parser = subparsers.add_parser("validate")
    validate_parser.add_argument("--out", default="assets/panels")
    validate_parser.add_argument("--manifest", default="assets/manifest.json")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    config_path = Path(args.config)
    try:
        if args.command == "fetch":
            return cmd_fetch(config_path, args)
        if args.command == "normalize":
            return cmd_normalize(config_path, args)
        if args.command == "validate":
            return cmd_validate(config_path, args)
    except (FileNotFoundError, ValueError) as error:
        print(f"error: {error}", file=sys.stderr)
        return 1
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
