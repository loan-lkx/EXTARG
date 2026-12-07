import tempfile
from pathlib import Path

from extarg.seeds.build import build_and_export, build_probes_from_fasta


def write_fasta(content: str, suffix=".fa") -> str:
    f = tempfile.NamedTemporaryFile("w", suffix=suffix, delete=False, encoding="utf-8")
    try:
        f.write(content)
        f.flush()
        return f.name
    finally:
        f.close()


# A sequence with mixed bases and reasonable GC for small k,w
SEQ = "ACGTACGTACGTACGTACGTACGTACGTACGT"  # 32bp
SEQ2 = "TGCATGCATGCATGCATGCATGCATGCATGCA"  # 32bp


def test_build_probes_from_fasta_basic():
    path = write_fasta(f">r1\n{SEQ}\n")
    try:
        res = build_probes_from_fasta(path, k=5, w=3, min_gc=0.0, max_gc=1.0, require_unique=False)
        assert isinstance(res, dict)
        assert set(res.keys()) == {"probes", "coverages", "index", "exported_files"}
        assert isinstance(res["probes"], list)
        assert len(res["probes"]) > 0
        assert len(res["coverages"]) == len(res["probes"])
        assert res["exported_files"] is None
    finally:
        Path(path).unlink(missing_ok=True)


def test_build_probes_from_fasta_with_export():
    path = write_fasta(f">r1\n{SEQ}\n")
    with tempfile.TemporaryDirectory() as td:
        out_dir = str(Path(td) / "out")
        try:
            res = build_probes_from_fasta(
                path, k=5, w=3, min_gc=0.0, max_gc=1.0, require_unique=False, output_dir=out_dir
            )
            exported = res["exported_files"]
            assert exported is not None
            assert set(exported.keys()) == {"fasta", "csv", "bed"}
            for p in exported.values():
                assert Path(p).exists()
        finally:
            Path(path).unlink(missing_ok=True)


def test_build_probes_from_fasta_no_export():
    path = write_fasta(f">r1\n{SEQ}\n")
    try:
        res = build_probes_from_fasta(path, k=5, w=3, min_gc=0.0, max_gc=1.0, require_unique=False, output_dir=None)
        assert res["exported_files"] is None
    finally:
        Path(path).unlink(missing_ok=True)


def test_build_workers_match_serial_output():
    overlap = SEQ[:20]
    fasta = f">r1\n{SEQ}\n>r2\n{SEQ2}\n>r3\n{overlap}{SEQ}\n"
    path = write_fasta(fasta)
    try:
        serial = build_probes_from_fasta(
            path, k=5, w=3, min_gc=0.0, max_gc=1.0, require_unique=False, workers=1
        )
        parallel = build_probes_from_fasta(
            path, k=5, w=3, min_gc=0.0, max_gc=1.0, require_unique=False, workers=4
        )

        def probe_key(probe):
            return (
                probe.probe_id,
                probe.seq,
                probe.k,
                probe.source_ref,
                probe.position,
                probe.strand,
            )

        def coverage_key(coverage):
            return (
                coverage.probe.probe_id,
                coverage.ref_id,
                coverage.hit_count,
                coverage.unique,
                tuple(sorted(coverage.covered_positions)),
            )

        assert [probe_key(p) for p in serial["probes"]] == [
            probe_key(p) for p in parallel["probes"]
        ]
        assert [coverage_key(c) for c in serial["coverages"]] == [
            coverage_key(c) for c in parallel["coverages"]
        ]
    finally:
        Path(path).unlink(missing_ok=True)


def test_build_and_export_convenience():
    path = write_fasta(f">r1\n{SEQ}\n")
    with tempfile.TemporaryDirectory() as td:
        out_dir = str(Path(td) / "conv")
        try:
            paths = build_and_export(path, out_dir, k=5, w=3, min_gc=0.0, max_gc=1.0, require_unique=False)
            assert isinstance(paths, dict)
            assert set(paths.keys()) == {"fasta", "csv", "bed"}
            for p in paths.values():
                assert Path(p).exists()
        finally:
            Path(path).unlink(missing_ok=True)


def test_build_with_max_probes_per_ref():
    # two refs, limit 1 per ref -> at most 2 probes total (before/after filters)
    fasta = f">r1\n{SEQ}\n>r2\n{SEQ2}\n"
    path = write_fasta(fasta)
    try:
        res = build_probes_from_fasta(
            path, k=5, w=3, min_gc=0.0, max_gc=1.0, require_unique=False, max_probes_per_ref=1
        )
        assert len(res["probes"]) <= 2
    finally:
        Path(path).unlink(missing_ok=True)


def test_build_with_gc_filter():
    # AT-rich and GC-rich sequences
    at_seq = "AATTAATTAATTAATTAATTAATTAATTAA"  # 30, very low GC
    path = write_fasta(f">r1\n{at_seq}\n")
    try:
        strict = build_probes_from_fasta(path, k=5, w=3, min_gc=0.4, max_gc=0.6, require_unique=False)
        loose = build_probes_from_fasta(path, k=5, w=3, min_gc=0.0, max_gc=1.0, require_unique=False)
        assert len(strict["probes"]) <= len(loose["probes"])
        # AT-rich should have none passing strict 0.4-0.6 for k=5 windows mostly AT
        assert len(strict["probes"]) == 0
    finally:
        Path(path).unlink(missing_ok=True)


def test_build_with_unique_filter():
    motif = "ACGTACGTACGTACGTACGT"  # 20
    ref_seq = motif + ("T" * 40) + motif
    path = write_fasta(f">r1\n{ref_seq}\n")
    try:
        unique_only = build_probes_from_fasta(path, k=5, w=3, min_gc=0.0, max_gc=1.0, require_unique=True)
        allow_multi = build_probes_from_fasta(path, k=5, w=3, min_gc=0.0, max_gc=1.0, require_unique=False)
        assert len(unique_only["probes"]) <= len(allow_multi["probes"])
    finally:
        Path(path).unlink(missing_ok=True)


def test_build_empty_fasta():
    path = write_fasta("")
    with tempfile.TemporaryDirectory() as td:
        try:
            res = build_probes_from_fasta(path, k=5, w=3, output_dir=td)
            assert res["probes"] == []
            assert res["coverages"] == []
            assert res["exported_files"] is not None
        finally:
            Path(path).unlink(missing_ok=True)


def test_build_short_sequence():
    path = write_fasta(">r1\nACGT\n")
    try:
        res = build_probes_from_fasta(path, k=10, w=3, require_unique=False)
        assert res["probes"] == []
        assert res["coverages"] == []
    finally:
        Path(path).unlink(missing_ok=True)


def test_build_creates_output_dir():
    path = write_fasta(f">r1\n{SEQ}\n")
    with tempfile.TemporaryDirectory() as td:
        nested = Path(td) / "a" / "b" / "c"
        try:
            assert not nested.exists()
            paths = build_and_export(path, str(nested), k=5, w=3, min_gc=0.0, max_gc=1.0, require_unique=False)
            assert nested.exists()
            for p in paths.values():
                assert Path(p).exists()
        finally:
            Path(path).unlink(missing_ok=True)
