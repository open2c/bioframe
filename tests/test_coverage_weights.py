import numpy as np

from bioframe.core.arrops import coverage_intervals_rle


def test_coverage_weights():
    starts = np.array([0, 1])
    ends = np.array([2, 3])
    for weights in ([2, 3], np.array([2, 3], dtype=np.uint8)):
        _, coverage = coverage_intervals_rle(starts, ends, weights)
        np.testing.assert_array_equal(coverage, [2, 5, 3, 0])
