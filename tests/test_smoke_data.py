import importlib.util
from pathlib import Path


MODULE_PATH = Path(__file__).resolve().parents[1] / "scripts" / "make_smoke_data.py"
SPEC = importlib.util.spec_from_file_location("extarg_make_smoke_data", MODULE_PATH)
smoke = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(smoke)


def test_build_writes_expected_files_and_headers(tmp_path):
    paths = smoke.build(tmp_path / "smoke", seed=0)
    for path in paths.values():
        assert path.is_file()

    arg_text = paths["arg_panel"].read_text(encoding="utf-8")
    assert arg_text.startswith(">BETA-LACTAMASE|blaSMOKE-1|SMOKEARG1|synthetic")
    assert ">TETRACYCLINE|tetSMOKE-1|SMOKEARG2|synthetic" in arg_text

    assert paths["tax_marker_panel"].read_text(encoding="utf-8").startswith(">SMOKETAX1|Smoke bacterium|chromosome")
    assert paths["taxonomy"].read_text(encoding="utf-8") == "SMOKETAX1\tSmoke bacterium\n"
    assert paths["mge_panel"].read_text(encoding="utf-8").startswith(">IS|synthetic|tn_smoke")
    assert paths["mrg_panel"].read_text(encoding="utf-8").startswith(">efflux|synthetic|mrg_smoke")
    assert paths["domain_marker_panel"].read_text(encoding="utf-8").startswith(">Pfam|PF99999|Smoke_domain")

    fastq = paths["reads_fastq"].read_text(encoding="utf-8")
    assert fastq.startswith("@read1\n")
    assert len(fastq.splitlines()) == 40 * 4


def test_build_is_deterministic(tmp_path):
    first = smoke.build(tmp_path / "a", seed=7)
    second = smoke.build(tmp_path / "b", seed=7)
    for name in first:
        assert first[name].read_bytes() == second[name].read_bytes()
