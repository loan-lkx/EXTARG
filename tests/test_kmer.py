"""k-mer 编码、滚动、canonical 与字符串计数层的测试。"""

from __future__ import annotations

import numpy as np

from extarg.common.fastx import FastxRecord
from extarg.common.kmer import (
    KmerCode,
    canonical,
    canonical_code,
    count_kmers,
    decode,
    encode,
    kmer_spectrum,
    kmers_of,
    rolling_iter,
)

_BASES = ("A", "C", "G", "T")
_COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A"}


def _code_to_string(code: KmerCode) -> str:
    """把测试中的 KmerCode 还原为碱基串，便于断言窗口内容。"""
    if isinstance(code.packed, bytes):
        return decode(code.packed, code.k)
    value = int(code.packed)
    return "".join(
        _BASES[(value >> (2 * (code.k - 1 - index))) & 3] for index in range(code.k)
    )


def test_encode_decode_roundtrip() -> None:
    """2-bit 打包后按长度解包应还原原序列，末尾补零不影响结果。"""
    for seq in ("A", "AC", "ACG", "ACGT", "ACGTACGT", "TTTTTT"):
        assert decode(encode(seq), len(seq)) == seq
    assert encode("ACGT") == bytes([0b00011011])


def test_rolling_iter_count() -> None:
    """150bp 序列在 k=31 时应产出 120 个 uint64 编码。"""
    seq = "".join("ACGT"[index % 4] for index in range(150))
    codes = list(rolling_iter(seq, 31))
    assert len(codes) == 120
    assert all(code.k == 31 and isinstance(code.packed, np.uint64) for code in codes)


def test_rolling_iter_skips_N() -> None:
    """含 N 的窗口被跳过且滚动状态重置，不跨 N 拼接 k-mer。"""
    codes = list(rolling_iter("ACGTNACGT", 3))
    assert [_code_to_string(code) for code in codes] == ["ACG", "CGT", "ACG", "CGT"]


def test_canonical_code_uint64() -> None:
    """uint64 路径下 GGTT 的 canonical 与其反向互补 AACC 一致。"""
    result = canonical_code(next(rolling_iter("GGTT", 4)))
    expected = next(rolling_iter("AACC", 4))
    assert result == expected
    assert isinstance(result.packed, np.uint64)


def test_canonical_code_palindrome() -> None:
    """自互补回文 ACGT 的 canonical 等于自身。"""
    code = next(rolling_iter("ACGT", 4))
    assert canonical_code(code) == code


def test_canonical_code_bytes() -> None:
    """k=55 走 bytes 路径，canonical 取正反向互补中字典序较小者。"""
    seq = ("ACGT" * 14)[:55]
    code = next(rolling_iter(seq, 55))
    assert isinstance(code.packed, bytes)
    complemented = "".join(_COMPLEMENT[base] for base in reversed(seq))
    assert decode(canonical_code(code).packed, 55) == min(seq, complemented)


def test_kmers_of_basic() -> None:
    """字符串接口按窗口顺序输出。"""
    assert list(kmers_of("ACGTT", 3)) == ["ACG", "CGT", "GTT"]


def test_count_kmers_canonical() -> None:
    """canonical 模式把正反向互补 k-mer 合并计数。"""
    records = [
        FastxRecord("1", "ACGT", None, "@1"),
        FastxRecord("2", "ACGT", None, "@2"),
        FastxRecord("3", "AACC", None, "@3"),
        FastxRecord("4", "GGTT", None, "@4"),
    ]
    merged = count_kmers(records, 4)
    assert merged["ACGT"] == 2
    assert merged["AACC"] == 2
    assert "GGTT" not in merged

    raw = count_kmers(records, 4, canonical_mode=False)
    assert raw["GGTT"] == 1
    assert raw["AACC"] == 1


def test_kmer_spectrum() -> None:
    """频率谱按出现次数分桶，超出上限归入末项，0 号位恒为 0。"""
    counts = {"a": 1, "b": 2, "c": 2, "d": 5, "e": 101}
    assert kmer_spectrum(counts, 3) == [0, 1, 2, 2]


def test_kmer_code_hashable() -> None:
    """KmerCode 可作 dict 键与 set 元素，等价编码只占一个位置。"""
    first = next(rolling_iter("ACGT", 4))
    second = next(rolling_iter("ACGT", 4))
    assert first == second
    assert first <= second
    assert {first: "value"}[second] == "value"
    assert len({first, second}) == 1

    longer = next(rolling_iter(("ACGT" * 14)[:55], 55))
    assert len({first, longer}) == 2
    assert canonical("GGTT") == "AACC"
