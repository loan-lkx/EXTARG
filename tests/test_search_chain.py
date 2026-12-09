"""五类检索产出、hit 表往返与异常输入测试。"""

from __future__ import annotations

from pathlib import Path

import pytest

from extarg import pipeline
from extarg.assemble.contigs import LocalContig
from extarg.common.blast import AlignmentRow
from extarg.evidence import arg, domain, io_utils, mge, mrg, taxonomy
from extarg.evidence.domain import DomainHit, DomainSource
from extarg.evidence.mge import MGEHit, MGEType
from extarg.evidence.mrg import MRGHit, MRGType
from extarg.evidence.taxonomy import TaxonCandidate

_HIT_NAMES = ("arg", "mge", "mrg", "tax", "domain")
_SEARCH_NAMES = ("arg", "mge", "mrg", "taxonomy", "domain")
_LOADERS = (
    arg.load_arg_hits,
    mge.load_mge_hits,
    mrg.load_mrg_hits,
    taxonomy.load_tax_hits,
    domain.load_domain_hits,
)


def _write_contigs(path: Path) -> None:
    """写入长度为 200 的单条 contig，便于断言覆盖度。"""
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(">c1\n" + "ACGT" * 50 + "\n", encoding="utf-8")


def _row(subject: str, *, query: str = "c1") -> AlignmentRow:
    """构造一条标准 blastn 比对行。"""
    return AlignmentRow(
        query_id=query,
        subject_id=subject,
        identity=95.0,
        alignment_length=60,
        query_start=1,
        query_end=60,
        subject_start=10,
        subject_end=70,
        evalue=1e-20,
        bitscore=100.0,
    )


def _rows_by_name() -> dict[str, list[AlignmentRow]]:
    """按检索库返回一组可写回的 mock 比对行。"""
    return {
        "arg": [_row("bla|blaA1|ARG0001|env")],
        "mge": [_row("IS|IS1")],
        "mrg": [_row("efflux|e1")],
        "taxonomy": [_row("taxA|Acidithiobacillus sp.|chromosome")],
        "domain": [_row("Pfam|PF00001|ABC_transporter")],
    }


def _patch_searches(
    monkeypatch: pytest.MonkeyPatch,
    rows_by_name: dict[str, list[AlignmentRow]],
    called: list[str] | None = None,
) -> None:
    """把各证据模块的 blast 调用替换为按库名返回数据。"""
    modules = {
        "arg": arg,
        "mge": mge,
        "mrg": mrg,
        "taxonomy": taxonomy,
        "domain": domain,
    }
    for name, module in modules.items():

        def fake_run(
            runner: object,
            query: object,
            database: object,
            output: object,
            *,
            name: str = name,
            **kwargs: object,
        ) -> list[AlignmentRow]:
            if called is not None:
                called.append(name)
            return list(rows_by_name[name])

        monkeypatch.setattr(module, "run_blastn", fake_run)
        if name == "mrg":
            monkeypatch.setattr(module, "run_blastx", fake_run)


def _params(tmp_path: Path, **overrides: object) -> dict[str, object]:
    """构造 search 调度参数，使用独立运行目录与 journal。"""
    run_dir = tmp_path / "run"
    mapping = tmp_path / "taxonomy.tsv"
    mapping.write_text("taxA\tAcidithiobacillus sp.\n", encoding="utf-8")
    params: dict[str, object] = {
        "run_dir": run_dir,
        "journal": run_dir / "journal.tsv",
        "db": tmp_path / "db",
        "threads": 1,
        "taxonomy_map": mapping,
        "domain_mode": "blastn",
    }
    params.update(overrides)
    return params


def _local_contig() -> LocalContig:
    """构造检索函数兼容调用所需的 LocalContig。"""
    return LocalContig("c1", "ACGT" * 50, 0, 200, "", "", 0)


def test_search_step_writes_five_hit_tables_and_roundtrip(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """五类检索均产出 hit 表，写出后可由各自 load_*_hits 读回。"""
    params = _params(tmp_path)
    _write_contigs(params["run_dir"] / "contigs.fasta")
    _patch_searches(monkeypatch, _rows_by_name())

    assert pipeline.dispatch_step("search", params) == "executed"
    hits_dir = params["run_dir"] / "hits"
    for name in _HIT_NAMES:
        assert (hits_dir / f"{name}_hits.tsv").is_file()

    assert arg.load_arg_hits(hits_dir / "arg_hits.tsv") == [
        arg.ARGHit("c1", "bla", "blaA1", 1, 60, 10, 70, 0.95, pytest.approx(0.3), 1e-20)
    ]
    assert mge.load_mge_hits(hits_dir / "mge_hits.tsv") == [
        MGEHit("c1", MGEType.IS, "IS1", 1, 60, "+", 0.95, pytest.approx(0.3))
    ]
    assert mrg.load_mrg_hits(hits_dir / "mrg_hits.tsv") == [
        MRGHit("c1", MRGType.EFFLUX, "e1", 1, 60, "+", 0.95, pytest.approx(0.3))
    ]
    assert taxonomy.load_tax_hits(hits_dir / "tax_hits.tsv") == [
        TaxonCandidate("c1", "Acidithiobacillus sp.", "chromosome", pytest.approx(0.285))
    ]
    assert domain.load_domain_hits(hits_dir / "domain_hits.tsv") == [
        DomainHit(
            "c1", "PF00001", "ABC_transporter", DomainSource.PFAM, 1, 60, 1e-20, 100.0
        )
    ]


def test_search_step_empty_blast_output_writes_empty_tables(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """空命中仍写出五张仅含表头的 hit 表。"""
    params = _params(tmp_path)
    _write_contigs(params["run_dir"] / "contigs.fasta")
    _patch_searches(monkeypatch, {name: [] for name in _SEARCH_NAMES})

    assert pipeline.dispatch_step("search", params) == "executed"
    hits_dir = params["run_dir"] / "hits"
    for loader, name in zip(_LOADERS, _HIT_NAMES):
        assert loader(hits_dir / f"{name}_hits.tsv") == []


def test_search_step_routes_domain_hmm(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """domain_mode=hmm 时调用 search_domain_hmm 并写出 DomainHit。"""
    params = _params(tmp_path, domain_mode="hmm", domain_min_orf_aa=12)
    _write_contigs(params["run_dir"] / "contigs.fasta")
    _patch_searches(monkeypatch, _rows_by_name())
    captured: dict[str, object] = {}

    def fake_hmm(query, database, **kwargs):
        captured["query"] = Path(query)
        captured["database"] = Path(database)
        captured["kwargs"] = kwargs
        return [
            DomainHit(
                "c1", "PF00001", "ABC transporter", DomainSource.PFAM, 5, 50, 1e-12, 60.0
            )
        ]

    monkeypatch.setattr(domain, "search_domain_hmm", fake_hmm)
    assert pipeline.dispatch_step("search", params) == "executed"
    assert captured["database"] == params["db"] / "domain.hmm"
    assert captured["kwargs"]["min_orf_aa"] == 12
    hits = domain.load_domain_hits(params["run_dir"] / "hits" / "domain_hits.tsv")
    assert hits == [
        DomainHit(
            "c1", "PF00001", "ABC transporter", DomainSource.PFAM, 5, 50, 1e-12, 60.0
        )
    ]


def test_search_step_respects_disabled_libraries(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """关闭指定开关时只调用剩余检索，不产出被跳过的表。"""
    params = _params(tmp_path, arg=False, taxonomy=False, domain=False)
    _write_contigs(params["run_dir"] / "contigs.fasta")
    called: list[str] = []
    _patch_searches(monkeypatch, _rows_by_name(), called)

    assert pipeline.dispatch_step("search", params) == "executed"
    assert called == ["mge", "mrg"]
    hits_dir = params["run_dir"] / "hits"
    assert not (hits_dir / "arg_hits.tsv").exists()
    assert (hits_dir / "mge_hits.tsv").is_file()
    assert (hits_dir / "mrg_hits.tsv").is_file()
    assert not (hits_dir / "tax_hits.tsv").exists()
    assert not (hits_dir / "domain_hits.tsv").exists()


def test_search_step_writes_sample_tax_profile(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """启用 --tax-profile 时写出独立于逐 locus 的样本级 16S 画像。"""
    params = _params(tmp_path, tax_profile=True)
    _write_contigs(params["run_dir"] / "contigs.fasta")
    profile_query = tmp_path / "reads.fasta"
    profile_query.write_text(">r1\nACGT\n>r2\nACGT\n", encoding="utf-8")
    params["tax_profile_query"] = profile_query
    _patch_searches(monkeypatch, _rows_by_name())

    def fake_search(query: object, database: object = None, **kwargs: object):
        if Path(query) == profile_query:
            return [
                TaxonCandidate("r1", "Escherichia coli", "chromosome", 0.9),
                TaxonCandidate("r2", "Escherichia coli", "plasmid", 0.5),
            ]
        return [TaxonCandidate("c1", "Acidithiobacillus sp.", "chromosome", 0.8)]

    monkeypatch.setattr(taxonomy, "search_taxonomy_markers", fake_search)
    assert pipeline.dispatch_step("search", params) == "executed"

    hits_dir = params["run_dir"] / "hits"
    assert taxonomy.load_tax_hits(hits_dir / "tax_hits.tsv")[0].species == (
        "Acidithiobacillus sp."
    )
    profile = taxonomy.load_sample_tax_profile(hits_dir / "tax_profile.tsv")
    assert [item.species for item in profile] == ["Escherichia coli"]
    assert profile[0].queries == 2
    assert profile[0].replicons == ("chromosome", "plasmid")
    assert profile[0].total_support == pytest.approx(1.4)


def test_search_step_materializes_fastq_tax_profile_query(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """FASTQ 查询会先转成纯 FASTA，并按上限截断。"""
    params = _params(
        tmp_path,
        tax_profile=True,
        tax_profile_max_queries=1,
        arg=False,
        mge=False,
        mrg=False,
        domain=False,
    )
    _write_contigs(params["run_dir"] / "contigs.fasta")
    fastq = tmp_path / "reads.fastq"
    fastq.write_text("@r1\nACGT\n+\nIIII\n@r2\nTTTT\n+\nIIII\n", encoding="utf-8")
    params["tax_profile_query"] = fastq
    captured: dict[str, object] = {}

    def fake_search(query: object, database: object = None, **kwargs: object):
        captured["query"] = Path(query)
        captured["text"] = Path(query).read_text(encoding="utf-8")
        return []

    monkeypatch.setattr(taxonomy, "search_taxonomy_markers", fake_search)
    assert pipeline.dispatch_step("search", params) == "executed"
    assert captured["query"] == params["run_dir"] / "tax_profile_queries.fasta"
    assert captured["text"] == ">r1\nACGT\n"


def test_search_step_tax_profile_requires_query(tmp_path: Path) -> None:
    """启用 --tax-profile 却没有任何查询来源时应报错。"""
    params = _params(
        tmp_path,
        tax_profile=True,
        arg=False,
        mge=False,
        mrg=False,
        domain=False,
    )
    _write_contigs(params["run_dir"] / "contigs.fasta")
    with pytest.raises(pipeline.PipelineStepError) as exc_info:
        pipeline.dispatch_step("search", params)
    assert exc_info.value.step == "search"


def test_search_step_missing_contigs_raises(tmp_path: Path) -> None:
    """缺少 contigs.fasta 时应抛出可识别的调度异常。"""
    with pytest.raises(pipeline.PipelineStepError) as exc_info:
        pipeline.dispatch_step("search", _params(tmp_path))
    assert exc_info.value.step == "search"


def test_arg_search_extracts_metadata_without_family_assignment() -> None:
    """ARG 检索只解析头部元数据，家族/等位由 call_arg_family 另行判定。"""
    hits = arg.search_arg_library(_local_contig(), [_row("bla|blaA1|ARG0001|env")])
    assert hits == [
        arg.ARGHit("c1", "bla", "blaA1", 1, 60, 10, 70, 0.95, pytest.approx(0.3), 1e-20)
    ]
    call = arg.call_arg_family([_row("bla|blaA1|ARG0001|env")], [])
    assert call.family == "bla"
    assert call.allele == "blaA1"


def test_domain_search_unknown_source_falls_back_to_pfam() -> None:
    """未知结构域来源回退为 Pfam，确保写出后仍可枚举解析。"""
    hits = domain.search_domain_markers(
        _local_contig(), [_row("Bogus|PF00001|ABC_transporter")]
    )
    assert hits[0].source == DomainSource.PFAM
    assert hits[0].domain_id == "PF00001"


@pytest.mark.parametrize("loader", _LOADERS)
def test_hit_loaders_reject_missing_fields(tmp_path: Path, loader: object) -> None:
    """表头字段缺失时应抛出 EvidenceIOError。"""
    path = tmp_path / "bad_header.tsv"
    path.write_text("wrong\tfields\nvalue1\tvalue2\n", encoding="utf-8")
    with pytest.raises(io_utils.EvidenceIOError):
        loader(path)


@pytest.mark.parametrize("loader", _LOADERS)
def test_hit_loaders_missing_files_return_empty(tmp_path: Path, loader: object) -> None:
    """文件不存在时各 loader 返回空列表。"""
    assert loader(tmp_path / "missing" / "hits.tsv") == []


def test_domain_loader_rejects_unknown_source(tmp_path: Path) -> None:
    """蛋白保守结构域来源枚举未知时显式报错。"""
    path = tmp_path / "domain_hits.tsv"
    domain.write_domain_hits(
        [DomainHit("c1", "d1", "n1", DomainSource.PFAM, 1, 10, 1e-5, 50.0)], path
    )
    path.write_text(
        path.read_text(encoding="utf-8").replace("Pfam", "bogus"), encoding="utf-8"
    )
    with pytest.raises(io_utils.EvidenceIOError):
        domain.load_domain_hits(path)


@pytest.mark.parametrize(
    ("writer", "loader", "hit", "bad_value"),
    [
        (
            arg.write_arg_hits,
            arg.load_arg_hits,
            arg.ARGHit("p", "bla", "a", 1, 60, 1, 60, 0.812345, 0.7, 1e-5),
            "0.812345",
        ),
        (
            mge.write_mge_hits,
            mge.load_mge_hits,
            MGEHit("c", MGEType.IS, "i", 1, 60, "+", 0.812345, 0.7),
            "0.812345",
        ),
        (
            mrg.write_mrg_hits,
            mrg.load_mrg_hits,
            MRGHit("c", MRGType.EFFLUX, "e", 1, 60, "+", 0.812345, 0.7),
            "0.812345",
        ),
        (
            taxonomy.write_tax_hits,
            taxonomy.load_tax_hits,
            TaxonCandidate("c", "sp", "chromosome", 0.612345),
            "0.612345",
        ),
        (
            domain.write_domain_hits,
            domain.load_domain_hits,
            DomainHit("c", "d", "n", DomainSource.PFAM, 1, 60, 1e-5, 77.712345),
            "77.712345",
        ),
    ],
)
def test_hit_loaders_reject_bad_float(
    tmp_path: Path, writer: object, loader: object, hit: object, bad_value: str
) -> None:
    """浮点字段损坏时各 loader 显式报错。"""
    path = tmp_path / "bad_float.tsv"
    writer([hit], path)
    path.write_text(
        path.read_text(encoding="utf-8").replace(bad_value, "not-a-float", 1),
        encoding="utf-8",
    )
    with pytest.raises(io_utils.EvidenceIOError):
        loader(path)
