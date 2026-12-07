from extarg.common.parallel import chunked, fork_context, ordered_map


def test_chunked_preserves_order_and_size():
    assert chunked([1, 2, 3, 4, 5], 2) == [[1, 2], [3, 4], [5]]
    assert chunked([], 3) == []
    assert chunked([1, 2], 0) == [[1], [2]]


def test_ordered_map_serial_matches_direct_loop():
    seen = {}

    def initializer(value):
        seen["value"] = value

    def double(chunk):
        return [item * 2 for item in chunk]

    result = ordered_map(
        double,
        [[1, 2], [3], [4, 5]],
        1,
        initializer=initializer,
        initargs=(7,),
    )
    assert result == [[2, 4], [6], [8, 10]]
    assert seen["value"] == 7


def test_ordered_map_empty_returns_empty():
    assert ordered_map(lambda chunk: chunk, [], 4) == []


def test_fork_context_is_none_or_usable():
    ctx = fork_context()
    if ctx is not None:
        assert hasattr(ctx, "Pool")
