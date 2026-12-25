import numpy as np

from bioframe.core.arrops import arange_multi


def test_shared_start_with_lengths():
    lengths = np.array([2, 0, 3])
    expected = [4, 5, 4, 5, 6]
    np.testing.assert_array_equal(arange_multi(4, lengths=lengths), expected)
    np.testing.assert_array_equal(arange_multi(4, stops=4 + lengths), expected)
