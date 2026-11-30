import importlib.util
import json
from pathlib import Path


MODULE_PATH = Path(__file__).resolve().parents[1] / "scripts" / "build_assets.py"
SPEC = importlib.util.spec_from_file_location("extarg_asset_build", MODULE_PATH)
build_assets = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(build_assets)


def write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        handle.write(text)


def make_config(root: Path, panels: list[dict]) -> Path:
    config_path = root / "assets" / "sources.json"
    write_text(config_path, json.dumps({"schema_version": 1, "release": "test", "panels": panels}))
    return config_path


def panel(
    panel_id: str,
    kind: str,
    target: str,
    fields: list[str],
    raw: str,
    allowed=None,
    has_header=False,
    transform=None,
    key_fields=None,
    inputs=None,
) -> dict:
    entry = {
        "id": panel_id,
        "kind": kind,
        "target": target,
        "header_fields": fields,
        "allowed": allowed or {},
        "inputs": inputs or [{"role": "primary", "path": raw, "url": None, "download_page": None}],
    }
    if kind == "tsv":
        entry["has_header"] = has_header
    if transform:
        entry["transform"] = transform
    if key_fields:
        entry["key_fields"] = key_fields
    return entry


def test_fetch_reports_manual_when_url_missing(tmp_path, capsys):
    config_path = make_config(
        tmp_path,
        [
            panel(
                "arg",
                "fasta",
                "arg_panel_env.fasta",
                ["family", "allele", "accession", "source"],
                "assets/raw/arg.fasta",
            )
        ],
    )
    code = build_assets.main(["--config", str(config_path), "fetch"])
    output = capsys.readouterr().out
    assert code == 2
    assert "manual download required" in output
    assert "arg.fasta" in output


def test_normalize_and_validate_all_panel_kinds(tmp_path):
    write_text(
        tmp_path / "assets/raw/arg.fasta",
        ">beta-lactamase|blaTEM-1|A1|CARD\nacgtn\n>aminoglycoside|aacA|A2|CARD\nTTTT\n",
    )
    write_text(
        tmp_path / "assets/raw/mge.fasta",
        ">integrase|Integrall|intI1\nACGT\n>IS|ISfinder|IS5\nTTTT\n",
    )
    write_text(
        tmp_path / "assets/raw/mrg.fasta",
        ">porin|custom|ompF\nACGT\n>efflux|custom|acrB\nTTTT\n",
    )
    write_text(
        tmp_path / "assets/raw/tax.fasta",
        ">TX2|Escherichia coli|plasmid\nACGT\n>TX1|Escherichia coli|chromosome\nTTTT\n",
    )
    write_text(
        tmp_path / "assets/raw/domain.fasta",
        ">TIGRFAM|TIGR00001|ribosomal\nACGT\n>Pfam|PF00001|7tm_1\nTTTT\n",
    )
    write_text(tmp_path / "assets/raw/taxonomy.tsv", "TX2\tEscherichia coli\nTX1\tEscherichia coli\n")
    config_path = make_config(
        tmp_path,
        [
            panel("arg", "fasta", "arg_panel_env.fasta", ["family", "allele", "accession", "source"], "assets/raw/arg.fasta"),
            panel(
                "mge",
                "fasta",
                "mge_panel.fasta",
                ["mge_type", "source", "name"],
                "assets/raw/mge.fasta",
                {"mge_type": ["IS", "integrase", "transposase", "conjugation"]},
            ),
            panel(
                "mrg",
                "fasta",
                "mrg_panel.fasta",
                ["mrg_type", "source", "name"],
                "assets/raw/mrg.fasta",
                {"mrg_type": ["efflux", "porin", "regulator", "modifier"]},
            ),
            panel(
                "tax",
                "fasta",
                "tax_marker_panel.fasta",
                ["accession", "species", "replicon"],
                "assets/raw/tax.fasta",
                {"replicon": ["plasmid", "chromosome", "unspecified"]},
            ),
            panel(
                "domain",
                "fasta",
                "domain_marker_panel.fasta",
                ["source", "domain_id", "domain_name"],
                "assets/raw/domain.fasta",
                {"source": ["Pfam", "TIGRFAM", "CDD", "SUPERFAMILY"]},
            ),
            panel("taxonomy_map", "tsv", "taxonomy.tsv", ["accession", "species"], "assets/raw/taxonomy.tsv"),
        ],
    )
    assert build_assets.main(["--config", str(config_path), "normalize", "--out", "assets/panels"]) == 0
    assert build_assets.main(["--config", str(config_path), "validate", "--out", "assets/panels", "--manifest", "assets/manifest.json"]) == 0
    arg_panel = (tmp_path / "assets/panels/arg_panel_env.fasta").read_text(encoding="utf-8")
    assert arg_panel.startswith(">aminoglycoside|aacA|A2|CARD\nTTTT\n")
    assert ">beta-lactamase|blaTEM-1|A1|CARD\nACGTN\n" in arg_panel
    taxonomy = (tmp_path / "assets/panels/taxonomy.tsv").read_text(encoding="utf-8")
    assert taxonomy == "TX1\tEscherichia coli\nTX2\tEscherichia coli\n"
    manifest = json.loads((tmp_path / "assets/manifest.json").read_text(encoding="utf-8"))
    assert [entry["id"] for entry in manifest["panels"]] == ["arg", "mge", "mrg", "tax", "domain", "taxonomy_map"]
    assert all(len(entry["sha256"]) == 64 for entry in manifest["panels"])
    checksums = (tmp_path / "assets/checksums.sha256").read_text(encoding="utf-8")
    assert len(checksums.splitlines()) == 6


def test_normalize_rejects_invalid_enum(tmp_path, capsys):
    write_text(tmp_path / "assets/raw/mge.fasta", ">unknown|source|name\nACGT\n")
    config_path = make_config(
        tmp_path,
        [
            panel(
                "mge",
                "fasta",
                "mge_panel.fasta",
                ["mge_type", "source", "name"],
                "assets/raw/mge.fasta",
                {"mge_type": ["IS", "integrase", "transposase", "conjugation"]},
            )
        ],
    )
    code = build_assets.main(["--config", str(config_path), "normalize"])
    assert code == 1
    assert "invalid mge_type" in capsys.readouterr().err


def test_canonical_fasta_rejects_duplicate_accession():
    records = [
        ("familyA|alleleA|ACC1|source", "ACGT"),
        ("familyB|alleleB|ACC1|source", "TTTT"),
    ]
    try:
        build_assets.canonical_fasta(records, ["family", "allele", "accession", "source"], {})
    except ValueError as error:
        assert "duplicate accession" in str(error)
    else:
        raise AssertionError("duplicate accession should fail")


def make_card_inputs(tmp_path: Path, *, omit_aro: bool = False) -> list[dict]:
    write_text(
        tmp_path / "assets/raw/card/homolog.fasta",
        ">gb|D1|+|1-100|ARO:3000001|TEM-1 [Escherichia coli]\nacgtacgt\n"
        ">gb|D2|+|1-100|ARO:3000002|SHV-1 [Klebsiella pneumoniae]\nTTTT\n",
    )
    index_rows = (
        "ARO Accession\tCVTERM ID\tModel Sequence ID\tModel ID\tModel Name\tARO Name\t"
        "Protein Accession\tDNA Accession\tAMR Gene Family\tDrug Class\tResistance Mechanism\tCARD Short Name\n"
        "ARO:3000001\t1\t1\t1\tTEM-1\tTEM-1\tP1\tD1\tBeta-lactamase group\tbeta-lactam\tinactivation\tTEM-1\n"
    )
    if not omit_aro:
        index_rows += (
            "ARO:3000002\t2\t2\t2\tSHV-1\tSHV-1\tP2\tD2\tBeta-lactamase group\tbeta-lactam\tinactivation\tSHV-1\n"
        )
    write_text(tmp_path / "assets/raw/card/aro_index.tsv", index_rows)
    write_text(
        tmp_path / "assets/raw/card/aro_categories_index.tsv",
        "Protein Accession\tDNA Accession\tAMR Gene Family\tDrug Class\tResistance Mechanism\n"
        "P1\tD1\tBeta-lactamase group\tbeta-lactam\tinactivation\n"
        "P2\tD2\tBeta-lactamase group\tbeta-lactam\tinactivation\n",
    )
    return [
        {
            "role": role,
            "path": path,
            "url": None,
            "download_page": "https://card.mcmaster.ca/download/",
            "version": "4.0.2",
            "license": "non-commercial research use",
            "citation": "Alcock et al. 2023",
            "provenance_status": "verified",
        }
        for role, path in (
            ("sequences", "assets/raw/card/homolog.fasta"),
            ("family_map", "assets/raw/card/aro_index.tsv"),
            ("category_map", "assets/raw/card/aro_categories_index.tsv"),
        )
    ]


def test_card_homolog_normalizes_fasta_and_tsv_panels(tmp_path):
    inputs = make_card_inputs(tmp_path)
    fields = ["family", "allele", "accession", "source"]
    config_path = make_config(
        tmp_path,
        [
            panel("arg", "fasta", "arg_panel_env.fasta", fields, "", transform="card_protein_homolog", inputs=inputs),
            panel(
                "arg_panel_tsv",
                "tsv",
                "arg_panel.tsv",
                fields,
                "",
                has_header=False,
                transform="card_protein_homolog",
                key_fields=["accession"],
                inputs=inputs,
            ),
        ],
    )
    assert build_assets.main(["--config", str(config_path), "normalize"]) == 0
    assert build_assets.main(["--config", str(config_path), "validate"]) == 0
    assert (tmp_path / "assets/panels/arg_panel_env.fasta").read_text(encoding="utf-8") == (
        ">Beta-lactamase_group|SHV-1|ARO:3000002|CARD\nTTTT\n"
        ">Beta-lactamase_group|TEM-1|ARO:3000001|CARD\nACGTACGT\n"
    )
    assert (tmp_path / "assets/panels/arg_panel.tsv").read_text(encoding="utf-8") == (
        "Beta-lactamase group\tTEM-1\tARO:3000001\tCARD\n"
        "Beta-lactamase group\tSHV-1\tARO:3000002\tCARD\n"
    )
    manifest = json.loads((tmp_path / "assets/manifest.json").read_text(encoding="utf-8"))
    assert len(manifest["sources"]) == 3
    assert all(entry["provenance_status"] == "verified" for entry in manifest["sources"])
    assert all(len(entry["used_by"]) == 2 for entry in manifest["sources"])


def test_card_homolog_rejects_missing_aro_mapping(tmp_path, capsys):
    inputs = make_card_inputs(tmp_path, omit_aro=True)
    fields = ["family", "allele", "accession", "source"]
    config_path = make_config(
        tmp_path,
        [panel("arg", "fasta", "arg_panel_env.fasta", fields, "", transform="card_protein_homolog", inputs=inputs)],
    )
    assert build_assets.main(["--config", str(config_path), "normalize"]) == 1
    assert "missing from family map" in capsys.readouterr().err


def test_normalize_tsv_honors_configured_delimiter(tmp_path):
    write_text(tmp_path / "assets/raw/taxonomy.tsv", "TX2,Escherichia coli\nTX1,Escherichia coli\n")
    entry = panel(
        "taxonomy_map",
        "tsv",
        "taxonomy.tsv",
        ["accession", "species"],
        "assets/raw/taxonomy.tsv",
        has_header=False,
    )
    entry["delimiter"] = ","
    config_path = make_config(tmp_path, [entry])
    assert build_assets.main(["--config", str(config_path), "normalize"]) == 0
    assert (tmp_path / "assets/panels/taxonomy.tsv").read_text(encoding="utf-8") == (
        "TX1\tEscherichia coli\nTX2\tEscherichia coli\n"
    )
