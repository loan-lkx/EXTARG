"""evidence 命中与融合画像的 TSV 读写与往返测试。"""

from __future__ import annotations

import inspect
from pathlib import Path

import pytest

from extarg.assemble.contigs import LocalContig
from extarg.evidence import arg, domain, io_utils, mge, mrg, synteny, taxonomy
from extarg.evidence.domain import DomainHit, DomainSource
from extarg.evidence.mge import MGEHit, MGEType
from extarg.evidence.mrg import MRGHit, MRGType
from extarg.evidence.synteny import SyntenyProfile, SyntenyScore, SyntenySignal
from extarg.evidence.taxonomy import TaxAssignment, TaxonCandidate, TaxRank


def _contig(contig_id: str = "c1", length: int = 200) -> LocalContig:
    """构造证据画像用的本地 contig。"""
    seq = "ACGT" * (length // 4)
    return LocalContig(
        contig_id=contig_id,
        seq=seq,
        seed_start=0,
        seed_end=len(seq),
        flank_left="",
        flank_right="",
        flank_len=0,
    )


def _full_synteny_profile() -> SyntenyProfile:
    """构造四类证据齐全的融合画像。"""
    contig = _contig()
    mge_profile = mge.build_mge_profiles(
        [contig],
        {"c1": [MGEHit("c1", MGEType.INTEGRASE, "integrase_A", 10, 90, "+", 0.95, 0.8)]},
    )[0]
    mrg_profile = mrg.build_mrg_profiles(
        [contig],
        {"c1": [MRGHit("c1", MRGType.EFFLUX, "efflux_B", 100, 150, "-", 0.9, 0.7)]},
    )[0]
    tax_profile = taxonomy.build_tax_profiles(
        [contig],
        {
            "c1": [
                TaxAssignment(
                    rank=TaxRank.SPECIES,
                    taxon_name="Acidithiobacillus ferrooxidans",
                    taxon_id="acc1",
                    confidence=0.92,
                    method="marker",
                )
            ]
        },
    )[0]
    domain_profile = domain.build_domain_profiles(
        [contig],
        {
            "c1": [
                DomainHit(
                    contig_id="c1",
                    domain_id="PF00001",
                    domain_name="test_domain",
                    source=DomainSource.PFAM,
                    start=20,
                    end=80,
                    evalue=1e-20,
                    score=80.0,
                )
            ]
        },
    )[0]
    return synteny.build_synteny_profiles(
        [contig],
        {"c1": mge_profile},
        {"c1": mrg_profile},
        {"c1": tax_profile},
        {"c1": domain_profile},
    )[0]


def _empty_synteny_profile() -> SyntenyProfile:
    """构造四类证据均缺失的降级画像。"""
    return SyntenyProfile(
        contig_id="empty",
        mge=None,
        mrg=None,
        tax=None,
        domain=None,
        score=SyntenyScore(
            contig_id="empty",
            mge_score=0.0,
            mrg_score=0.0,
            tax_score=0.0,
            domain_score=0.0,
            composite=0.0,
            signal=SyntenySignal.NONE,
        ),
    )


def test_arg_hits_roundtrip(tmp_path: Path) -> None:
    """ARG 命中写出后读回对象一致。"""
    hit = arg.ARGHit("p1", "bla", "blaA1", 10, 90, 1, 81, 0.95, 0.8, 1e-30)
    path = tmp_path / "hits" / "arg_hits.tsv"
    arg.write_arg_hits([hit], path)
    assert arg.load_arg_hits(path) == [hit]


def test_mge_hits_roundtrip(tmp_path: Path) -> None:
    """MGE 命中枚举往返一致。"""
    hit = MGEHit("c1", MGEType.INTEGRASE, "integrase_A", 10, 90, "-", 0.95, 0.8)
    path = tmp_path / "hits" / "mge_hits.tsv"
    mge.write_mge_hits([hit], path)
    assert mge.load_mge_hits(path) == [hit]


def test_mrg_hits_roundtrip(tmp_path: Path) -> None:
    """MRG 命中枚举往返一致。"""
    hit = MRGHit("c1", MRGType.PORIN, "porin_B", 20, 80, "+", 0.88, 0.65)
    path = tmp_path / "hits" / "mrg_hits.tsv"
    mrg.write_mrg_hits([hit], path)
    assert mrg.load_mrg_hits(path) == [hit]


def test_tax_hits_roundtrip(tmp_path: Path) -> None:
    """分类候选往返一致。"""
    hit = TaxonCandidate("acc1", "Acidithiobacillus sp.", "chromosome", 0.91)
    path = tmp_path / "hits" / "tax_hits.tsv"
    taxonomy.write_tax_hits([hit], path)
    assert taxonomy.load_tax_hits(path) == [hit]


def test_domain_hits_roundtrip(tmp_path: Path) -> None:
    """结构域命中枚举与浮点往返一致。"""
    hit = DomainHit(
        "c1", "PF00001", "domain_A", DomainSource.TIGRFAM, 5, 45, 1e-12, 55.5
    )
    path = tmp_path / "hits" / "domain_hits.tsv"
    domain.write_domain_hits([hit], path)
    assert domain.load_domain_hits(path) == [hit]


def test_synteny_profiles_roundtrip_preserves_none(tmp_path: Path) -> None:
    """融合画像往返一致，四类证据为 None 时保持降级。"""
    profiles = [_full_synteny_profile(), _empty_synteny_profile()]
    path = tmp_path / "evidence" / "synteny_profile.tsv"
    synteny.write_synteny_profiles(profiles, path)
    loaded = synteny.load_synteny_profiles(path)
    assert loaded == profiles
    assert loaded[1].mge is None
    assert loaded[1].mrg is None
    assert loaded[1].tax is None
    assert loaded[1].domain is None


def test_missing_file_and_header_only_return_empty(tmp_path: Path) -> None:
    """文件不存在或仅含表头时返回空列表。"""
    missing = tmp_path / "missing" / "mge_hits.tsv"
    assert mge.load_mge_hits(missing) == []
    assert synteny.load_synteny_profiles(missing) == []

    path = tmp_path / "empty.tsv"
    mge.write_mge_hits([], path)
    assert mge.load_mge_hits(path) == []
    assert path.read_text(encoding="utf-8").count("\n") == 1


def test_iterators_are_generators(tmp_path: Path) -> None:
    """大文件读取入口应为惰性生成器。"""
    path = tmp_path / "mge_hits.tsv"
    mge.write_mge_hits([], path)
    assert inspect.isgenerator(mge.iter_mge_hits(path))
    assert inspect.isgenerator(synteny.iter_synteny_profiles(path))


def test_bad_tsv_fields_raise(tmp_path: Path) -> None:
    """表头缺失、未知枚举、坏浮点与坏 JSON 枚举均显式报错。"""
    wrong_header = tmp_path / "wrong_header.tsv"
    wrong_header.write_text("wrong\tfields\n", encoding="utf-8")
    with pytest.raises(io_utils.EvidenceIOError):
        arg.load_arg_hits(wrong_header)

    bad_enum = tmp_path / "bad_enum.tsv"
    mge.write_mge_hits(
        [MGEHit("c1", MGEType.INTEGRASE, "i", 1, 10, "+", 0.9, 0.8)], bad_enum
    )
    bad_enum.write_text(
        bad_enum.read_text(encoding="utf-8").replace("integrase", "bogus"),
        encoding="utf-8",
    )
    with pytest.raises(io_utils.EvidenceIOError):
        mge.load_mge_hits(bad_enum)

    bad_float = tmp_path / "bad_float.tsv"
    arg.write_arg_hits(
        [arg.ARGHit("p1", "bla", "blaA", 1, 9, 1, 9, 0.95, 0.8, 1e-5)], bad_float
    )
    bad_float.write_text(
        bad_float.read_text(encoding="utf-8").replace("0.95", "not-a-float", 1),
        encoding="utf-8",
    )
    with pytest.raises(io_utils.EvidenceIOError):
        arg.load_arg_hits(bad_float)

    bad_signal = tmp_path / "bad_signal.tsv"
    synteny.write_synteny_profiles([_full_synteny_profile()], bad_signal)
    signal_text = bad_signal.read_text(encoding="utf-8")
    signal_text = signal_text.replace('""signal"": ""strong""', '""signal"": ""bogus""')
    signal_text = signal_text.replace('"signal": "strong"', '"signal": "bogus"')
    bad_signal.write_text(signal_text, encoding="utf-8")
    with pytest.raises(io_utils.EvidenceIOError):
        synteny.load_synteny_profiles(bad_signal)
