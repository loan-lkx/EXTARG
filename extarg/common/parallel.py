"""Ordered fork-based helpers for CPU-bound pure-Python loops.

The project targets Linux runs where ``fork`` is available.  Workers inherit
large read-only inputs (graphs, indexes, probe tables) from the parent without
pickling them, while results stay in the original input order so output files
remain byte-for-byte deterministic.  On platforms without ``fork`` every helper
falls back to a plain serial loop.
"""

from __future__ import annotations

import os
from typing import Any, Callable, Iterable, Optional, Sequence


def fork_context() -> Optional[Any]:
    """Return a ``fork`` multiprocessing context, or None when unavailable."""
    try:
        import multiprocessing as mp
    except Exception:
        return None
    if "fork" not in mp.get_all_start_methods():
        return None
    return mp.get_context("fork")


def chunked(items: Sequence[Any], size: int) -> list[list[Any]]:
    """Split a sequence into consecutive chunks of at most ``size`` items."""
    step = max(1, int(size))
    return [list(items[index : index + step]) for index in range(0, len(items), step)]


def ordered_map(
    func: Callable[[Any], Any],
    chunks: Iterable[Any],
    workers: int,
    *,
    initializer: Optional[Callable[..., None]] = None,
    initargs: tuple[Any, ...] = (),
) -> list[Any]:
    """Apply ``func`` to chunks, returning results in the original order.

    On fork platforms ``initializer`` runs once per worker and receives
    ``initargs`` without extra pickling cost.  When running serially the
    initializer is invoked once in-process so the same globals are available.
    """
    work = list(chunks)
    if not work:
        return []
    workers = max(1, int(workers))
    ctx = fork_context() if workers > 1 and len(work) > 1 else None
    if ctx is None:
        if initializer is not None:
            initializer(*initargs)
        return [func(item) for item in work]
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    with ctx.Pool(
        processes=min(workers, len(work)),
        initializer=initializer,
        initargs=initargs,
    ) as pool:
        return list(pool.map(func, work, chunksize=1))
