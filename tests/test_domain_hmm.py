"""蛋白保守结构域 HMM 路线：六框翻译、坐标映射与检索封装。"""

from __future__ import annotations

from pathlib import Path

import pytest

from extarg.common.hmmer import HmmerDomainHit
from extarg.evidence import domain


def _hit(query_name: str, *, envelope_from: int = 1, envelope_to: int = 3) -> HmmerDomainHit:
    return HmmerDomainHit(
        target_name="7tm_1",
        target_accession="PF00001.24",
        target_length=350,
        query_name=query_name,
        query_accession="-",
        query_length=3,
        full_evalue=1e-12,
        full_score=60.0,
        full_bias=0.0,
        domain_index=1,
        domain_count=1,
        conditional_evalue=1e-13,
        independent_evalue=1e-10,
        domain_score=50.0,
        domain_bias=0.0,
        hmm_from=1,
        hmm_to=100,
        alignment_from=1,
        alignment_to=3,
        envelope_from=envelope_from,
        envelope_to=envelope_to,
        accuracy=0.95,
        description="ABC transporter",
    )


def _write_contig(path: Path, sequence: str) -> None:
    path.write_text(f">c1\n{sequence}\n", encoding="utf-8")


def _find_orf(orfs, amino_acids: str, strand: str):
    return next(
        orf
        for orf in orfs
        if orf.amino_acids == amino_acids and orf.strand == strand
    )


def test_strip_pfam_version_handles_missing_accession() -> None:
    """domtblout 缺省登录号 '-' 应回退为空串，而非写成 domain_id。"""
    assert domain._strip_pfam_version("PF00001.24") == "PF00001"
    assert domain._strip_pfam_version("-") == ""


def test_search_domain_hmm_maps_forward_orf_to_contig(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """正向 ORF 的蛋白包络坐标映射回 contig 1-based 闭区间。"""
    contigs_path = tmp_path / "contigs.fasta"
    _write_contig(contigs_path, "TAAATGAAATTTTAA")
    from extarg.assemble.contigs import LocalContig

    contigs = [
        LocalContig(
            contig_id="c1",
            seq="TAAATGAAATTTTAA",
            seed_start=0,
            seed_end=15,
            flank_left="",
            flank_right="",
            flank_len=0,
        )
    ]
    orfs = list(domain.iter_orfs(contigs, min_orf_aa=3))
    target = _find_orf(orfs, "MKF", "+")
    assert (target.nt_start, target.nt_end) == (3, 12)

    captured: dict[str, object] = {}

    def fake_hmmscan(runner, hmm, sequences, output, **kwargs):
        captured["hmm"] = hmm
        captured["sequences"] = Path(sequences)
        captured["sequences_text"] = Path(sequences).read_text(encoding="utf-8")
        captured["kwargs"] = kwargs
        return [_hit(target.orf_id)]

    monkeypatch.setattr(domain, "run_hmmscan", fake_hmmscan)
    hits = domain.search_domain_hmm(
        contigs_path,
        tmp_path / "db" / "domain",
        threads=2,
        min_orf_aa=3,
    )
    assert len(hits) == 1
    hit = hits[0]
    assert hit.contig_id == "c1"
    assert hit.domain_id == "PF00001"
    assert hit.domain_name == "ABC transporter"
    assert (hit.start, hit.end) == (4, 12)
    assert hit.evalue == pytest.approx(1e-10)
    assert hit.score == pytest.approx(50.0)
    assert captured["hmm"] == tmp_path / "db" / "domain"
    assert target.orf_id in captured["sequences_text"]
    assert captured["kwargs"]["threads"] == 2
    assert captured["kwargs"]["use_ga"] is True
    assert not captured["sequences"].exists()


def test_search_domain_hmm_maps_reverse_orf_to_contig(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """反向链 ORF 的包络坐标映射后仍保持 start < end。"""
    contigs_path = tmp_path / "contigs.fasta"
    sequence = domain._reverse_complement("TAAATGAAATTTTAA")
    _write_contig(contigs_path, sequence)
    from extarg.assemble.contigs import LocalContig

    contigs = [
        LocalContig(
            contig_id="c1",
            seq=sequence,
            seed_start=0,
            seed_end=len(sequence),
            flank_left="",
            flank_right="",
            flank_len=0,
        )
    ]
    orfs = list(domain.iter_orfs(contigs, min_orf_aa=3))
    target = _find_orf(orfs, "MKF", "-")
    assert target.nt_start == 3
    assert target.nt_end == 12

    monkeypatch.setattr(
        domain,
        "run_hmmscan",
        lambda runner, hmm, sequences, output, **kwargs: [_hit(target.orf_id)],
    )
    hits = domain.search_domain_hmm(contigs_path, tmp_path / "domain", min_orf_aa=3)
    assert len(hits) == 1
    assert (hits[0].start, hits[0].end) == (4, 12)


def test_search_domain_hmm_skips_when_no_orf(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """没有达到长度阈值的 ORF 时不调用 hmmscan。"""
    contigs_path = tmp_path / "contigs.fasta"
    _write_contig(contigs_path, "TAAATGAAATTTTAA")
    monkeypatch.setattr(
        domain,
        "run_hmmscan",
        lambda *args, **kwargs: pytest.fail("不应调用 hmmscan"),
    )
    assert domain.search_domain_hmm(contigs_path, tmp_path / "domain", min_orf_aa=100) == []


def test_search_domain_hmm_deduplicates_same_interval(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """同一 contig/domain/区间重复命中只保留更优的一条。"""
    contigs_path = tmp_path / "contigs.fasta"
    _write_contig(contigs_path, "TAAATGAAATTTTAA")
    from extarg.assemble.contigs import LocalContig

    contigs = [
        LocalContig(
            contig_id="c1",
            seq="TAAATGAAATTTTAA",
            seed_start=0,
            seed_end=15,
            flank_left="",
            flank_right="",
            flank_len=0,
        )
    ]
    target = _find_orf(list(domain.iter_orfs(contigs, min_orf_aa=3)), "MKF", "+")
    better = _hit(target.orf_id)
    worse = HmmerDomainHit(**{**better.__dict__, "independent_evalue": 1e-5, "domain_score": 31.0})
    monkeypatch.setattr(
        domain,
        "run_hmmscan",
        lambda runner, hmm, sequences, output, **kwargs: [worse, better],
    )
    hits = domain.search_domain_hmm(contigs_path, tmp_path / "domain", min_orf_aa=3)
    assert len(hits) == 1
    assert hits[0].evalue == pytest.approx(1e-10)
