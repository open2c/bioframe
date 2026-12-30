import numpy as np

from bioframe.core.arrops import merge_intervals


def test_merge_coordinate_width():
    for dtype in (np.uint16, np.int16):
        limit = np.iinfo(dtype).max
        starts = np.array([0, limit - 10, limit - 3], dtype=dtype)
        ends = np.array([5, limit - 4, limit], dtype=dtype)
        groups, left, right = merge_intervals(starts, ends, min_dist=5)
        np.testing.assert_array_equal(groups, [0, 1, 1])
        np.testing.assert_array_equal(left, starts[:2])
        np.testing.assert_array_equal(right, ends[[0, 2]])
        assert right.dtype == ends.dtype
