import pytest

from extarg.seeds.neighborhood import expand_neighborhood


def _write_fasta(path, records):
    path.write_text(
        "".join(f">{name}\n{seq}\n" for name, seq in records),
        encoding="utf-8",
    )


def _ids(path):
    return [
        line[1:].strip()
        for line in path.read_text(encoding="utf-8").splitlines()
        if line.startswith(">")
    ]


def _case(tmp_path, *, rounds=2, min_support=1, max_reads=None):
    seed = tmp_path / "seed.fa"
    reads = tmp_path / "reads.fa"
    output = tmp_path / "neighborhood.fa"
    _write_fasta(seed, [("s", "AACTGGAGGT")])
    _write_fasta(
        reads,
        [
            ("r2", "AGGTCCAA"),
            ("r3", "CCAAGCTT"),
            ("r4", "ATATATAT"),
            ("r5", "TGGACC"),
        ],
    )
    result = expand_neighborhood(
        seed,
        [reads],
        output,
        k=4,
        flank=4,
        min_support=min_support,
        max_rounds=rounds,
        max_reads=max_reads,
    )
    return result, output


def test_expand_neighborhood_radius_one(tmp_path):
    result, output = _case(tmp_path, rounds=1)
    assert _ids(output) == ["s", "r2"]
    assert result.stats.seed_reads == 1
    assert result.stats.recruited_reads == 1
    assert result.stats.rounds == 1
    assert result.stats.stopped_reason == "radius"


def test_expand_neighborhood_two_hops(tmp_path):
    result, output = _case(tmp_path, rounds=2)
    assert _ids(output) == ["s", "r2", "r3"]
    assert result.stats.recruited_reads == 2
    assert result.stats.rounds == 2


def test_expand_neighborhood_ignores_interior_only_overlap(tmp_path):
    result, output = _case(tmp_path, rounds=2)
    assert "r5" not in _ids(output)


def test_expand_neighborhood_respects_max_reads(tmp_path):
    result, output = _case(tmp_path, rounds=2, max_reads=2)
    assert _ids(output) == ["s", "r2"]
    assert result.stats.recruited_reads == 1
    assert result.stats.rounds == 1
    assert result.stats.stopped_reason == "cap"


def test_expand_neighborhood_cap_before_scanning(tmp_path):
    result, output = _case(tmp_path, rounds=2, max_reads=1)
    assert _ids(output) == ["s"]
    assert result.stats.recruited_reads == 0
    assert result.stats.rounds == 0
    assert result.stats.stopped_reason == "cap"


def test_expand_neighborhood_exhausted(tmp_path):
    seed = tmp_path / "seed.fa"
    reads = tmp_path / "reads.fa"
    output = tmp_path / "neighborhood.fa"
    _write_fasta(seed, [("s", "AACTGGAGGT")])
    _write_fasta(reads, [("r4", "ATATATAT")])
    result = expand_neighborhood(
        seed, [reads], output, k=4, flank=4, min_support=1, max_rounds=3
    )
    assert _ids(output) == ["s"]
    assert result.stats.stopped_reason == "exhausted"


def test_expand_neighborhood_dedupes_by_id(tmp_path):
    seed = tmp_path / "seed.fa"
    reads = tmp_path / "reads.fa"
    output = tmp_path / "neighborhood.fa"
    _write_fasta(seed, [("s", "AACTGGAGGT"), ("s", "AACTGGAGGT")])
    _write_fasta(reads, [("s", "AACTGGAGGT"), ("r2", "AGGTCCAA")])
    result = expand_neighborhood(
        seed, [reads], output, k=4, flank=4, min_support=1, max_rounds=2
    )
    assert _ids(output) == ["s", "r2"]
    assert result.stats.seed_reads == 1


def test_expand_neighborhood_orients_reverse_complement_read(tmp_path):
    seed = tmp_path / "seed.fa"
    reads = tmp_path / "reads.fa"
    output = tmp_path / "neighborhood.fa"
    _write_fasta(seed, [("s", "AACTGGAGGT")])
    _write_fasta(reads, [("rc", "TTGGACCT")])
    result = expand_neighborhood(
        seed, [reads], output, k=4, flank=4, min_support=1, max_rounds=1
    )
    assert result.stats.recruited_reads == 1
    assert ">rc\nAGGTCCAA\n" in output.read_text(encoding="utf-8")


def test_expand_neighborhood_is_deterministic(tmp_path):
    _, first = _case(tmp_path, rounds=2)
    first_bytes = first.read_bytes()
    _, second = _case(tmp_path, rounds=2)
    assert second.read_bytes() == first_bytes


def test_expand_neighborhood_rejects_bad_parameters(tmp_path):
    seed = tmp_path / "seed.fa"
    reads = tmp_path / "reads.fa"
    output = tmp_path / "neighborhood.fa"
    _write_fasta(seed, [("s", "AACTGGAGGT")])
    _write_fasta(reads, [("r2", "AGGTCCAA")])

    with pytest.raises(ValueError):
        expand_neighborhood(seed, [reads], output, k=0)
    with pytest.raises(ValueError):
        expand_neighborhood(seed, [reads], output, k=4, min_support=0)
    with pytest.raises(ValueError):
        expand_neighborhood(seed, [reads], output, k=4, max_rounds=0)
    with pytest.raises(ValueError):
        expand_neighborhood(seed, [reads], output, k=4, max_reads=0)
    with pytest.raises(ValueError):
        expand_neighborhood(output, [reads], output, k=4)


def test_expand_neighborhood_rejects_empty_seed(tmp_path):
    seed = tmp_path / "seed.fa"
    reads = tmp_path / "reads.fa"
    output = tmp_path / "neighborhood.fa"
    seed.write_text("", encoding="utf-8")
    _write_fasta(reads, [("r2", "AGGTCCAA")])
    with pytest.raises(ValueError):
        expand_neighborhood(seed, [reads], output, k=4)
