import hashlib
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


def test_pfam_dat_metadata_panel_normalize_and_validate(tmp_path):
    write_text(
        tmp_path / "assets/raw/pfam.dat",
        "# STOCKHOLM 1.0\n"
        "#=GF ID   7tm_2\n"
        "#=GF AC   PF00002.25\n"
        "#=GF DE   Hormone receptor domain\n"
        "#=GF GA   20.0; 21.5;\n"
        "#=GF TP   Family\n"
        "#=GF ML   120\n"
        "//\n"
        "# STOCKHOLM 1.0\n"
        "#=GF ID   7tm_1\n"
        "#=GF AC   PF00001.24\n"
        "#=GF DE   7 transmembrane receptor (rhodopsin family)\n"
        "#=GF GA   21; 21;\n"
        "#=GF TP   Domain\n"
        "#=GF ML   350\n"
        "#=GF CL   GPCR_A\n"
        "//\n",
    )
    config_path = make_config(
        tmp_path,
        [
            panel(
                "domain_metadata",
                "tsv",
                "domain_metadata.tsv",
                [
                    "domain_id",
                    "domain_name",
                    "domain_type",
                    "clan_id",
                    "ga_sequence",
                    "ga_domain",
                    "model_length",
                    "pfam_accession",
                    "description",
                ],
                "assets/raw/pfam.dat",
                transform="pfam_hmm_dat",
                key_fields=["domain_id"],
            )
        ],
    )
    assert build_assets.main(["--config", str(config_path), "normalize", "--out", "assets/panels"]) == 0
    assert build_assets.main(["--config", str(config_path), "validate", "--out", "assets/panels", "--manifest", "assets/manifest.json"]) == 0
    rows = (tmp_path / "assets/panels/domain_metadata.tsv").read_text(encoding="utf-8").splitlines()
    assert rows == [
        "PF00001\t7tm_1\tDomain\tGPCR_A\t21\t21\t350\tPF00001.24\t7 transmembrane receptor (rhodopsin family)",
        "PF00002\t7tm_2\tFamily\tnone\t20.0\t21.5\t120\tPF00002.25\tHormone receptor domain",
    ]
    manifest = json.loads((tmp_path / "assets/manifest.json").read_text(encoding="utf-8"))
    assert manifest["panels"][0]["record_count"] == 2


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


def test_manifest_includes_top_level_sources_with_verified_sha256(tmp_path):
    source_path = tmp_path / "assets/raw/mrg/bacmet2.fasta"
    write_text(source_path, ">BAC0001\nACGT\n")
    digest = hashlib.sha256(source_path.read_bytes()).hexdigest()
    config_path = make_config(tmp_path, [])
    config = json.loads(config_path.read_text(encoding="utf-8"))
    config["sources"] = [
        {
            "panel_id": "mrg",
            "role": "sequences",
            "path": "assets/raw/mrg/bacmet2.fasta",
            "url": None,
            "download_page": "http://example.test/source",
            "sha256": digest,
            "version": "2.0",
            "access_date": "2026-11-30",
            "license": "test license",
            "citation": "Example et al. 2018",
            "provenance_status": "downloaded",
            "used_by": [],
        }
    ]
    write_text(config_path, json.dumps(config))
    assert build_assets.main(["--config", str(config_path), "validate"]) == 0
    manifest = json.loads((tmp_path / "assets/manifest.json").read_text(encoding="utf-8"))
    assert len(manifest["sources"]) == 1
    assert manifest["sources"][0]["sha256"] == digest
    assert manifest["sources"][0]["access_date"] == "2026-11-30"
    assert manifest["sources"][0]["byte_size"] == source_path.stat().st_size
    assert manifest["sources"][0]["used_by"] == []


def test_manifest_rejects_source_sha256_mismatch(tmp_path, capsys):
    write_text(tmp_path / "assets/raw/mrg/bacmet2.fasta", ">BAC0001\nACGT\n")
    config_path = make_config(tmp_path, [])
    config = json.loads(config_path.read_text(encoding="utf-8"))
    config["sources"] = [
        {
            "panel_id": "mrg",
            "role": "sequences",
            "path": "assets/raw/mrg/bacmet2.fasta",
            "sha256": "0" * 64,
            "provenance_status": "downloaded",
        }
    ]
    write_text(config_path, json.dumps(config))
    assert build_assets.main(["--config", str(config_path), "validate"]) == 1
    assert "sha256 mismatch" in capsys.readouterr().err


def test_mge_tncentral_isfinder_transform_and_optional_source(tmp_path, capsys):
    write_text(
        tmp_path / "assets/raw/mge/tncentral.fa",
        ">Tn1-ACC1\nACGT\n>IS100-ACC2\nTTTT\n>In2-ACC3\nAAAA\n>kappa_gamma-X1\nCCCC\n",
    )
    write_text(
        tmp_path / "assets/raw/mge/tncentral_isfinder.fa",
        ">Tn1-ACC1\nACGT\n>IS100-ACC2\nTTTT\n>In2-ACC3\nAAAA\n>kappa_gamma-X1\nCCCC\n>ISFinder_IS200\nGCGC\n",
    )
    base_inputs = [
        {
            "role": "primary",
            "path": "assets/raw/mge/tncentral.fa",
            "provenance_status": "downloaded",
            "license": "CC BY 4.0",
            "redistribution": "allowed",
        },
        {
            "role": "optional_isfinder_composite",
            "path": "assets/raw/mge/tncentral_isfinder.fa",
            "provenance_status": "downloaded",
            "license": "ISfinder restricted",
            "redistribution": "prohibited",
            "optional": True,
        },
    ]
    config_path = make_config(
        tmp_path,
        [
            panel(
                "mge",
                "fasta",
                "mge_panel.fasta",
                ["mge_type", "source", "name"],
                "",
                allowed={"mge_type": ["IS", "integrase", "transposase", "conjugation"]},
                transform="mge_tncentral_isfinder",
                inputs=base_inputs,
            )
        ],
    )
    assert build_assets.main(["--config", str(config_path), "normalize"]) == 0
    assert build_assets.main(["--config", str(config_path), "validate"]) == 0
    fasta = (tmp_path / "assets/panels/mge_panel.fasta").read_text(encoding="utf-8")
    assert ">IS|ISfinder|ISFinder_IS200\nGCGC\n" in fasta
    assert ">IS|TnCentral|IS100-ACC2\nTTTT\n" in fasta
    assert ">conjugation|TnCentral|kappa_gamma-X1\nCCCC\n" in fasta
    assert ">integrase|TnCentral|In2-ACC3\nAAAA\n" in fasta
    assert ">transposase|TnCentral|Tn1-ACC1\nACGT\n" in fasta
    manifest = json.loads((tmp_path / "assets/manifest.json").read_text(encoding="utf-8"))
    mge = manifest["panels"][0]
    assert mge["record_count"] == 5
    assert mge["redistribution"] == "prohibited"

    (tmp_path / "assets/raw/mge/tncentral_isfinder.fa").unlink()
    assert build_assets.main(["--config", str(config_path), "normalize"]) == 0
    assert build_assets.main(["--config", str(config_path), "validate"]) == 0
    fasta2 = (tmp_path / "assets/panels/mge_panel.fasta").read_text(encoding="utf-8")
    assert "ISFinder" not in fasta2
    manifest2 = json.loads((tmp_path / "assets/manifest.json").read_text(encoding="utf-8"))
    assert manifest2["panels"][0]["record_count"] == 4
    assert manifest2["panels"][0].get("redistribution") == "allowed"


def test_mge_transform_skips_non_acgtn_and_rejects_unknown(tmp_path, capsys):
    write_text(
        tmp_path / "assets/raw/mge/tncentral.fa",
        ">TnGood\nACGT\n>TnBad\nACGT>BAD\n>mystery_element\nACGT\n",
    )
    config_path = make_config(
        tmp_path,
        [
            panel(
                "mge",
                "fasta",
                "mge_panel.fasta",
                ["mge_type", "source", "name"],
                "assets/raw/mge/tncentral.fa",
                allowed={"mge_type": ["IS", "integrase", "transposase", "conjugation"]},
                transform="mge_tncentral_isfinder",
            )
        ],
    )
    assert build_assets.main(["--config", str(config_path), "normalize"]) == 1
    err = capsys.readouterr().err
    assert "skipping MGE record 'TnBad'" in err
    assert "cannot infer MGE type" in err


def test_bacmet_exp_transform_creates_protein_panel(tmp_path):
    write_text(
        tmp_path / "assets/raw/bacmet/sequences.fasta",
        ">BAC0001|abeM|tr|Q5FAM9|Q5FAM9_ACIBA Multidrug efflux pump OS=Acinetobacter baumannii\n"
        "MKKL\n"
        ">BAC0290|opmD/nmpC|sp|P37592|OMPD_SALTY Outer membrane porin protein OmpD OS=Salmonella\n"
        "MKKM\n"
        ">BAC0744|tr|F4ZBX1|F4ZBX1_XANCI Hypothetical transcriptional repressor OS=Xanthomonas\n"
        "MKTR\n"
        ">BAC0999|xyzA|tr|XYZ999|XYZ999_TESTA Uncharacterized protein OS=Test\n"
        "MKXY\n",
    )
    write_text(
        tmp_path / "assets/raw/bacmet/mapping.tsv",
        "BacMet_ID\tGene_name\tAccession\tOrganism\tLocation\tCompound\n"
        "BAC0001\tabeM\tQ5FAM9\tAcinetobacter baumannii\tChromosome\tEthidium Bromide\n"
        "BAC0290\tompD/nmpC\tP37592\tSalmonella\tChromosome\tMethyl Viologen\n"
        "BAC0744\tcop-unnamed\tF4ZBX1\tXanthomonas\tChromosome\tCopper\n"
        "BAC0999\txyzA\tXYZ999\tTest\tChromosome\tUnknown\n",
    )
    inputs = [
        {"role": "sequences", "path": "assets/raw/bacmet/sequences.fasta"},
        {"role": "mapping", "path": "assets/raw/bacmet/mapping.tsv"},
    ]
    config_path = make_config(
        tmp_path,
        [
            panel(
                "mrg",
                "fasta",
                "mrg_panel.fasta",
                ["mrg_type", "source", "name"],
                "",
                allowed={
                    "mrg_type": ["efflux", "porin", "regulator", "modifier", "other"]
                },
                transform="bacmet_exp",
                inputs=inputs,
            )
        ],
    )
    assert build_assets.main(["--config", str(config_path), "normalize"]) == 0
    result = (tmp_path / "assets/panels/mrg_panel.fasta").read_text(encoding="utf-8")
    assert (
        ">efflux|BacMet2|BAC0001_abeM_Q5FAM9\nMKKL\n"
        ">other|BacMet2|BAC0999_xyzA_XYZ999\nMKXY\n"
        ">porin|BacMet2|BAC0290_ompD/nmpC_P37592\nMKKM\n"
        ">regulator|BacMet2|BAC0744_cop-unnamed_F4ZBX1\nMKTR\n"
    ) == result


def test_refseq16s_markers_transform_builds_tax_panels(tmp_path):
    write_text(
        tmp_path / "assets/raw/tax/refseq16s/archaea.16SrRNA.fna",
        ">NR_000001.1 Test archaeon 16S\nACGTACGT\n",
    )
    write_text(
        tmp_path / "assets/raw/tax/refseq16s/bacteria.16SrRNA.fna",
        ">NR_000002.1 Test bacterium 16S\nTTTTAAAA\n",
    )
    gbff = (
        "LOCUS       NR_000001               8 bp    rRNA    linear   ARC 01-JAN-2026\n"
        "DEFINITION  Test archaeon 16S.\n"
        "ACCESSION   NR_000001\n"
        "VERSION     NR_000001.1\n"
        "SOURCE      Test archaeon\n"
        "  ORGANISM  Test archaeon\n"
        "            Archaea; Euryarchaeota.\n"
        "FEATURES             Location/Qualifiers\n"
        "     source          1..8\n"
        "                     /db_xref=\"taxon:1001\"\n"
        "//\n"
    )
    gbff2 = (
        "LOCUS       NR_000002               8 bp    rRNA    linear   BCT 01-JAN-2026\n"
        "DEFINITION  Test bacterium 16S.\n"
        "ACCESSION   NR_000002\n"
        "VERSION     NR_000002.1\n"
        "SOURCE      Test bacterium\n"
        "  ORGANISM  Test bacterium\n"
        "            Bacteria; Proteobacteria.\n"
        "FEATURES             Location/Qualifiers\n"
        "     source          1..8\n"
        "                     /db_xref=\"taxon:2002\"\n"
        "//\n"
    )
    write_text(tmp_path / "assets/raw/tax/refseq16s/archaea.16SrRNA.gbff", gbff)
    write_text(tmp_path / "assets/raw/tax/refseq16s/bacteria.16SrRNA.gbff", gbff2)
    write_text(
        tmp_path / "assets/raw/tax/ncbi_taxdump/rankedlineage.dmp",
        "1001\t|\tTest archaeon\t|\tTest archaeon\t|\tTest genus A\t|\t\t|\t\t|\t\t|\tEuryarchaeota\t|\t\t|\tArchaea\t|\n"
        "2002\t|\tTest bacterium\t|\tTest bacterium\t|\tTest genus B\t|\t\t|\t\t|\t\t|\tProteobacteria\t|\t\t|\tBacteria\t|\n",
    )
    inputs = [
        {"role": "fna", "path": "assets/raw/tax/refseq16s/archaea.16SrRNA.fna"},
        {"role": "fna", "path": "assets/raw/tax/refseq16s/bacteria.16SrRNA.fna"},
        {"role": "gbff", "path": "assets/raw/tax/refseq16s/archaea.16SrRNA.gbff"},
        {"role": "gbff", "path": "assets/raw/tax/refseq16s/bacteria.16SrRNA.gbff"},
        {"role": "rankedlineage", "path": "assets/raw/tax/ncbi_taxdump/rankedlineage.dmp"},
    ]
    config_path = make_config(
        tmp_path,
        [
            panel(
                "tax",
                "fasta",
                "tax_marker_panel.fasta",
                ["accession", "species", "replicon"],
                "",
                allowed={"replicon": ["plasmid", "chromosome", "unspecified"]},
                transform="refseq16s_markers",
                inputs=inputs,
            ),
            panel(
                "taxonomy_map",
                "tsv",
                "taxonomy.tsv",
                ["accession", "species"],
                "",
                has_header=False,
                transform="refseq16s_markers",
                inputs=inputs,
            ),
        ],
    )
    assert build_assets.main(["--config", str(config_path), "normalize"]) == 0
    assert build_assets.main(["--config", str(config_path), "validate"]) == 0
    fasta = (tmp_path / "assets/panels/tax_marker_panel.fasta").read_text(encoding="utf-8")
    assert ">NR_000001.1|Test_archaeon|chromosome\nACGTACGT\n" in fasta
    assert ">NR_000002.1|Test_bacterium|chromosome\nTTTTAAAA\n" in fasta
    tsv = (tmp_path / "assets/panels/taxonomy.tsv").read_text(encoding="utf-8")
    assert "NR_000001.1\tTest archaeon\n" in tsv
    assert "NR_000002.1\tTest bacterium\n" in tsv


def test_fetch_downloads_top_level_and_panel_sources_with_sha(tmp_path, capsys):
    payload = tmp_path / "payload.fasta"
    write_text(payload, ">x\nACGT\n")
    digest = hashlib.sha256(payload.read_bytes()).hexdigest()
    config = {
        "schema_version": 1,
        "release": "test",
        "panels": [
            {
                "id": "arg",
                "kind": "fasta",
                "target": "arg_panel_env.fasta",
                "header_fields": ["family", "allele", "accession", "source"],
                "allowed": {},
                "inputs": [
                    {
                        "role": "primary",
                        "path": "assets/raw/arg.fasta",
                        "url": payload.as_uri(),
                        "sha256": digest,
                        "download_page": None,
                    }
                ],
            }
        ],
        "sources": [
            {
                "panel_id": "tax",
                "role": "archive",
                "path": "assets/raw/tax.bin",
                "url": payload.as_uri(),
                "sha256": digest,
            }
        ],
    }
    config_path = tmp_path / "assets" / "sources.json"
    write_text(config_path, json.dumps(config))

    assert build_assets.main(["--config", str(config_path), "fetch"]) == 0
    output = capsys.readouterr().out
    assert "downloaded:" in output
    assert (tmp_path / "assets/raw/arg.fasta").read_bytes() == payload.read_bytes()
    assert (tmp_path / "assets/raw/tax.bin").read_bytes() == payload.read_bytes()

    assert build_assets.main(["--config", str(config_path), "fetch"]) == 0
    output = capsys.readouterr().out
    assert "up-to-date:" in output


def test_fetch_rejects_sha_mismatch_and_removes_partial(tmp_path, capsys):
    payload = tmp_path / "payload.fasta"
    write_text(payload, ">x\nACGT\n")
    config = {
        "schema_version": 1,
        "release": "test",
        "panels": [
            {
                "id": "arg",
                "kind": "fasta",
                "target": "arg_panel_env.fasta",
                "header_fields": ["family", "allele", "accession", "source"],
                "allowed": {},
                "inputs": [
                    {
                        "role": "primary",
                        "path": "assets/raw/arg.fasta",
                        "url": payload.as_uri(),
                        "sha256": "0" * 64,
                        "download_page": None,
                    }
                ],
            }
        ],
    }
    config_path = tmp_path / "assets" / "sources.json"
    write_text(config_path, json.dumps(config))

    assert build_assets.main(["--config", str(config_path), "fetch"]) == 2
    output = capsys.readouterr().out
    assert "sha256 mismatch" in output
    assert not (tmp_path / "assets/raw/arg.fasta").exists()
    assert not (tmp_path / "assets/raw/arg.fasta.part").exists()
