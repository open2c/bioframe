import numpy as np

from bioframe.core.arrops import sum_slices


def test_slices_ending_at_array_boundary():
    arr = np.arange(1, 11, dtype=np.int16)
    starts = np.array([0, 4, 2, 7, 9, 10])
    ends = np.array([10, 6, 2, 10, 10, 10])
    expected = [arr[a:b].sum() for a, b in zip(starts, ends)]
    np.testing.assert_array_equal(sum_slices(arr, starts, ends), expected)
    zero = np.array([0])
    np.testing.assert_array_equal(sum_slices(arr[:0], zero, zero), [0])
