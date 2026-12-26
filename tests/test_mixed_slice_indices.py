import numpy as np

from bioframe.core.arrops import interweave, sum_slices


def test_mixed_slice_indices():
    starts = np.array([0, 100], dtype=np.uint8)
    ends = np.array([100, 300], dtype=np.int64)
    np.testing.assert_array_equal(interweave(starts, ends), [0, 100, 100, 300])
    values = np.ones(301, dtype=int)
    np.testing.assert_array_equal(sum_slices(values, starts, ends), [100, 200])
