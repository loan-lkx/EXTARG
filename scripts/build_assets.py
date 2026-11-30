from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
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
            raise FileNotFoundError(f"missing raw asset: {path}")
        source_paths.append(path)
    target = out_dir / panel["target"]
    target.parent.mkdir(parents=True, exist_ok=True)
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
    for panel in config["panels"]:
        for source in panel.get("inputs", []):
            path = resolve_path(root, source["path"])
            entry = {
                "panel_id": panel["id"],
                "role": source.get("role", "primary"),
                "path": relative_path(path, root),
                "url": source.get("url"),
                "download_page": source.get("download_page"),
                "version": source.get("version"),
                "license": source.get("license"),
                "citation": source.get("citation"),
                "provenance_status": source.get("provenance_status", "unspecified"),
                "used_by": [panel["id"]],
            }
            key = (entry["path"], entry["role"])
            if key in seen:
                seen[key]["used_by"].append(panel["id"])
                continue
            if path.is_file():
                entry["sha256"] = sha256_file(path)
                entry["byte_size"] = path.stat().st_size
            seen[key] = entry
            entries.append(entry)
    return entries


def write_manifest(config: dict, root: Path, out_dir: Path, manifest_path: Path, panels: list[dict]) -> None:
    manifest = {
        "schema_version": 1,
        "release": config.get("release", "extarg-assets-v1.0"),
        "panels": panels,
        "sources": build_sources_report(config, root),
        "deprecated": config.get("deprecated", []),
    }
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    manifest_path.write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    checksum_lines = []
    for entry in panels:
        checksum_lines.append(f"{entry['sha256']}  {entry['path']}\n")
    checksum_path = manifest_path.parent / "checksums.sha256"
    write_text(checksum_path, "".join(checksum_lines))


def cmd_fetch(config_path: Path, args: argparse.Namespace) -> int:
    config = load_config(config_path)
    root = root_for(config_path)
    downloaded: list[str] = []
    manual: list[str] = []
    for panel in config["panels"]:
        for source in panel.get("inputs", []):
            path = resolve_path(root, source["path"])
            url = source.get("url")
            if not url:
                page = source.get("download_page") or "official release page"
                manual.append(f"{panel['id']}:{source.get('role', 'primary')} -> {path} ({page})")
                continue
            path.parent.mkdir(parents=True, exist_ok=True)
            urlretrieve(url, str(path))
            downloaded.append(str(path))
    for path in downloaded:
        print(f"downloaded: {path}")
    if manual:
        print("manual download required:")
        for line in manual:
            print(f"  {line}")
        return 2
    return 0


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
    subparsers.add_parser("fetch")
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
