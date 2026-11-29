"""k-mer 双层接口：底层 2-bit 编码滚动，上层字符串计数兼容层。

编码规则 A=00 / C=01 / G=10 / T=11。k<=31 时用 numpy.uint64 做 O(1) 位滚动，
k>31 时用大端 bytes（每字节 4 个碱基、末尾补 0）做恒定内存的队列滚动。
非 ACGT 字符会丢弃当前窗口并重置滚动状态，避免跨 N 拼出非法 k-mer。
"""

from __future__ import annotations

from collections import Counter, deque
from collections.abc import Iterable, Iterator
from dataclasses import dataclass

import numpy as np

from extarg.common.fastx import FastxRecord

_BASES = ("A", "C", "G", "T")
_BASE_TO_BITS = {"A": 0, "C": 1, "G": 2, "T": 3}
_COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A"}


@dataclass(frozen=True, order=True)
class KmerCode:
    """一个 k-mer 的紧凑编码；可哈希、可比较，可直作为 dict/set 的键。"""

    k: int
    packed: np.uint64 | bytes


def _base_to_bits(base: str) -> int:
    """把单个 ACGT 碱基转为 0~3 的 2-bit 值。"""
    try:
        return _BASE_TO_BITS[base]
    except KeyError:
        raise ValueError(f"非法碱基：{base!r}") from None


def _bits_to_base(bits: int) -> str:
    """把 0~3 的 2-bit 值还原为碱基。"""
    if bits < 0 or bits > 3:
        raise ValueError(f"非法 2-bit 值：{bits}")
    return _BASES[bits]


def encode(seq: str) -> bytes:
    """把仅含 ACGT 的序列打包为大端 bytes，末尾补 0 到 4 的倍数。"""
    packed = bytearray()
    for start in range(0, len(seq), 4):
        chunk = seq[start : start + 4]
        byte = 0
        for offset, base in enumerate(chunk):
            byte |= _base_to_bits(base) << (6 - 2 * offset)
        packed.append(byte)
    return bytes(packed)


def decode(packed: bytes, k: int) -> str:
    """从 packed bytes 还原长度为 k 的碱基串，丢弃末尾填充位。"""
    if k < 0:
        raise ValueError(f"k 不能为负：{k}")
    if len(packed) * 4 < k:
        raise ValueError(f"packed 长度不足以容纳 {k} 个碱基")
    bases: list[str] = []
    for index in range(k):
        byte = packed[index // 4]
        bits = (byte >> (6 - 2 * (index % 4))) & 3
        bases.append(_bits_to_base(bits))
    return "".join(bases)


def _reverse_complement_uint64(value: int, k: int) -> int:
    """对 uint64 路径的编码先取 2-bit 反码，再反转碱基块顺序。"""
    mask = (1 << (2 * k)) - 1
    complemented = (~value) & mask
    reversed_code = 0
    for _ in range(k):
        reversed_code = (reversed_code << 2) | (complemented & 3)
        complemented >>= 2
    return reversed_code


def _reverse_complement_bytes(packed: bytes, k: int) -> bytes:
    """对 bytes 路径先解出碱基串，再取反向互补并重新编码。"""
    bases = decode(packed, k)
    complemented = "".join(_COMPLEMENT[base] for base in reversed(bases))
    return encode(complemented)


def rolling_iter(seq: str, k: int, with_offset: bool = False) -> Iterator:
    """沿序列滚动产出 KmerCode；遇到非 ACGT 立即丢弃窗口并重置。"""
    if k <= 0:
        raise ValueError(f"k 必须为正整数：{k}")
    if len(seq) < k:
        return

    if k <= 31:
        mask = (1 << (2 * k)) - 1
        code = 0
        valid = 0
        for i, base in enumerate(seq):
            try:
                bits = _base_to_bits(base)
            except ValueError:
                code = 0
                valid = 0
                continue
            code = ((code << 2) | bits) & mask
            valid += 1
            if valid >= k:
                item = KmerCode(k=k, packed=np.uint64(code))
                yield (i - k + 1, item) if with_offset else item
        return

    window: deque[str] = deque(maxlen=k)
    for i, base in enumerate(seq):
        try:
            _base_to_bits(base)
        except ValueError:
            window.clear()
            continue
        window.append(base)
        if len(window) == k:
            item = KmerCode(k=k, packed=encode("".join(window)))
            yield (i - k + 1, item) if with_offset else item


def canonical_code(code: KmerCode) -> KmerCode:
    """返回该 k-mer 与其反向互补中编码较小者作为 canonical 代表。"""
    if code.k <= 0:
        raise ValueError(f"k 必须为正整数：{code.k}")
    if isinstance(code.packed, bytes):
        complemented = _reverse_complement_bytes(code.packed, code.k)
        return KmerCode(k=code.k, packed=min(code.packed, complemented))
    value = int(code.packed)
    complemented = _reverse_complement_uint64(value, code.k)
    return KmerCode(k=code.k, packed=np.uint64(min(value, complemented)))


def kmers_of(seq: str, k: int) -> Iterator[str]:
    """字符串兼容层：滑动窗口输出 k-mer，跳过含非 ACGT 的窗口。"""
    if k <= 0:
        raise ValueError(f"k 必须为正整数：{k}")
    window: deque[str] = deque(maxlen=k)
    for base in seq:
        if base not in _BASE_TO_BITS:
            window.clear()
            continue
        window.append(base)
        if len(window) == k:
            yield "".join(window)


def canonical(kmer: str) -> str:
    """返回 k-mer 字符串与其反向互补中字典序较小者。"""
    for base in kmer:
        if base not in _COMPLEMENT:
            raise ValueError(f"非法碱基：{base!r}")
    complemented = "".join(_COMPLEMENT[base] for base in reversed(kmer))
    return min(kmer, complemented)


def count_kmers(
    records: Iterable[FastxRecord], k: int, canonical_mode: bool = True
) -> dict[str, int]:
    """流式统计记录中的 k-mer；canonical_mode 开启时合并正反链。"""
    counts: Counter[str] = Counter()
    for record in records:
        for kmer in kmers_of(record.seq, k):
            counts[canonical(kmer) if canonical_mode else kmer] += 1
    return dict(counts)


def kmer_spectrum(counts: dict[str, int], max_freq: int = 100) -> list[int]:
    """频率谱：谱[f] 为恰好出现 f 次的不同 k-mer 数，超出 max_freq 归入末项。"""
    if max_freq < 0:
        raise ValueError(f"max_freq 不能为负：{max_freq}")
    spectrum = [0] * (max_freq + 1)
    for frequency in counts.values():
        if frequency <= 0:
            continue
        spectrum[min(frequency, max_freq)] += 1
    return spectrum
