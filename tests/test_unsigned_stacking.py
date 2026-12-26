import numpy as np

from bioframe.core.arrops import stack_intervals


def test_unsigned_stacking():
    starts = np.array([0, 2, 4], dtype=np.uint32)
    ends = np.array([4, 3, 6], dtype=np.uint32)
    np.testing.assert_array_equal(stack_intervals(starts, ends), [0, 1, 0])
