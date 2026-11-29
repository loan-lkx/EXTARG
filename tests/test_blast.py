"""BLAST tabular 解析与统计模块的测试（数据全部内嵌构造）。"""

from __future__ import annotations

import io

import pytest

from extarg.common.blast import (
    BlastHit,
    best_hit_per_query,
    blast_summary,
    compute_coverage,
    filter_hits,
    parse_tabular,
)


def _hit(
    query_id: str,
    subject_id: str,
    evalue: float,
    *,
    pident: float = 90.0,
    bitscore: float = 100.0,
    align_length: int = 50,
) -> BlastHit:
    """构造一条字段完整、默认正向链的 BlastHit。"""
    return BlastHit(
        query_id=query_id,
        subject_id=subject_id,
        pident=pident,
        align_length=align_length,
        mismatches=0,
        gap_openings=0,
        q_start=1,
        q_end=align_length,
        s_start=1,
        s_end=align_length,
        evalue=evalue,
        bitscore=bitscore,
    )


def test_parse_tabular_basic() -> None:
    """3 行标准 tabular 数据字段解析正确，反向链由坐标逆序判定。"""
    text = (
        "q1\ts1\t98.5\t100\t1\t0\t1\t100\t10\t109\t1e-20\t200\n"
        "q1\ts2\t95.0\t90\t4\t1\t5\t94\t141\t50\t1e-10\t150\n"
        "q2\ts3\t99.0\t50\t0\t0\t1\t50\t200\t251\t0.0\t100\n"
    )
    hits = list(parse_tabular(io.StringIO(text)))
    assert len(hits) == 3
    first = hits[0]
    assert first.query_id == "q1"
    assert first.subject_id == "s1"
    assert first.pident == 98.5
    assert first.align_length == 100
    assert first.mismatches == 1
    assert first.gap_openings == 0
    assert (first.q_start, first.q_end) == (1, 100)
    assert (first.s_start, first.s_end) == (10, 109)
    assert first.evalue == 1e-20
    assert first.bitscore == 200.0
    assert first.is_reverse_strand is False
    assert hits[1].s_start == 141
    assert hits[1].s_end == 50
    assert hits[1].is_reverse_strand is True


def test_parse_tabular_skip_comments() -> None:
    """默认跳过 '#' 开头的注释行。"""
    text = (
        "# BLAST 2.13.0\n"
        "# Fields: qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore\n"
        "q1\ts1\t98.0\t40\t0\t0\t1\t40\t1\t40\t1e-15\t80\n"
    )
    hits = list(parse_tabular(io.StringIO(text)))
    assert len(hits) == 1
    assert hits[0].query_id == "q1"


def test_parse_tabular_malformed() -> None:
    """列数错误与字段类型错误均跳过并告警，不中断后续行。"""
    text = (
        "q1\ts1\t98.0\t100\t1\t0\t1\t100\t1\t100\t1e-20\t200\n"
        "bad\trow\tmissing\tcolumns\n"
        "q2\ts2\tNOT_A_FLOAT\t50\t0\t0\t1\t50\t1\t50\t1e-5\t100\n"
        "q3\ts3\t99.0\t40\t0\t0\t1\t40\t1\t40\t1e-3\t80\n"
    )
    with pytest.warns(UserWarning) as caught:
        hits = list(parse_tabular(io.StringIO(text)))
    assert [hit.query_id for hit in hits] == ["q1", "q3"]
    assert len(caught) == 2


def test_filter_hits_evalue() -> None:
    """E-value 上限为闭区间。"""
    hits = [
        _hit("q1", "s1", 1e-20),
        _hit("q2", "s2", 1e-5),
        _hit("q3", "s3", 1e-4),
    ]
    filtered = filter_hits(hits, max_evalue=1e-5)
    assert [hit.query_id for hit in filtered] == ["q1", "q2"]


def test_filter_hits_multi() -> None:
    """多条件组合过滤需同时满足全部阈值。"""
    hits = [
        _hit("q1", "s1", 1e-20, pident=80, bitscore=200, align_length=100),
        _hit("q2", "s2", 1e-10, pident=95, bitscore=150, align_length=80),
        _hit("q3", "s3", 1e-8, pident=99, bitscore=90, align_length=90),
        _hit("q4", "s4", 1e-3, pident=99, bitscore=300, align_length=100),
        _hit("q5", "s5", 1e-6, pident=99, bitscore=300, align_length=30),
    ]
    filtered = filter_hits(
        hits,
        max_evalue=1e-5,
        min_pident=90,
        min_bitscore=100,
        min_align_length=50,
    )
    assert [hit.query_id for hit in filtered] == ["q2"]


def test_best_hit_per_query_evalue() -> None:
    """默认取每个 query 中 E-value 最小的命中。"""
    hits = [
        _hit("q1", "s1", 1e-10, bitscore=500),
        _hit("q1", "s2", 1e-20, bitscore=100),
        _hit("q2", "s3", 1e-5, bitscore=300),
        _hit("q2", "s4", 1e-8, bitscore=200),
    ]
    best = best_hit_per_query(hits)
    assert best["q1"].subject_id == "s2"
    assert best["q2"].subject_id == "s4"


def test_best_hit_per_query_bitscore() -> None:
    """bitscore/pident 分别取最大值，非法 sort_by 抛 ValueError。"""
    hits = [
        _hit("q1", "s1", 1e-10, pident=80, bitscore=500),
        _hit("q1", "s2", 1e-20, pident=95, bitscore=100),
        _hit("q2", "s3", 1e-5, pident=85, bitscore=300),
        _hit("q2", "s4", 1e-8, pident=90, bitscore=200),
    ]
    best_bitscore = best_hit_per_query(hits, sort_by="bitscore")
    assert best_bitscore["q1"].subject_id == "s1"
    assert best_bitscore["q2"].subject_id == "s3"

    best_pident = best_hit_per_query(hits, sort_by="pident")
    assert best_pident["q1"].subject_id == "s2"
    assert best_pident["q2"].subject_id == "s4"

    with pytest.raises(ValueError):
        best_hit_per_query(hits, sort_by="coverage")


def test_compute_coverage() -> None:
    """查询/目标覆盖度按比对长度比例计算，目标长度可选。"""
    hit = _hit("q1", "s1", 1e-20, align_length=50)
    coverage = compute_coverage(hit, 100, 200)
    assert coverage == {"query_cov": 0.5, "subject_cov": 0.25}
    assert compute_coverage(hit, 100) == {"query_cov": 0.5, "subject_cov": None}


def test_blast_summary_empty() -> None:
    """空输入的数值字段为 0，分布分箱全零且顺序固定。"""
    summary = blast_summary([])
    assert summary["total_hits"] == 0
    assert summary["unique_queries"] == 0
    assert summary["unique_subjects"] == 0
    assert summary["mean_evalue"] == 0.0
    assert summary["median_evalue"] == 0.0
    assert summary["mean_pident"] == 0.0
    assert summary["mean_bitscore"] == 0.0
    assert summary["mean_align_length"] == 0.0
    assert summary["evalue_distribution"] == {
        "<1e-50": 0,
        "1e-50~1e-10": 0,
        "1e-10~1e-5": 0,
        "1e-5~1e-1": 0,
        ">=1e-1": 0,
    }


def test_blast_summary_nonempty() -> None:
    """小样本统计值与 E-value 分箱手工核对。"""
    hits = [
        _hit("q1", "s1", 1e-60, pident=99, bitscore=200, align_length=100),
        _hit("q1", "s2", 1e-20, pident=95, bitscore=150, align_length=80),
        _hit("q2", "s2", 1e-7, pident=90, bitscore=100, align_length=60),
        _hit("q3", "s3", 1e-3, pident=85, bitscore=80, align_length=50),
        _hit("q4", "s4", 0.5, pident=80, bitscore=50, align_length=40),
    ]
    summary = blast_summary(hits)
    assert summary["total_hits"] == 5
    assert summary["unique_queries"] == 4
    assert summary["unique_subjects"] == 4
    assert summary["mean_evalue"] == pytest.approx(0.10020002)
    assert summary["median_evalue"] == pytest.approx(1e-7)
    assert summary["mean_pident"] == pytest.approx(89.8)
    assert summary["mean_bitscore"] == pytest.approx(116.0)
    assert summary["mean_align_length"] == pytest.approx(66.0)
    assert summary["evalue_distribution"] == {
        "<1e-50": 1,
        "1e-50~1e-10": 1,
        "1e-10~1e-5": 1,
        "1e-5~1e-1": 1,
        ">=1e-1": 1,
    }
