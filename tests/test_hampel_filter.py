import numpy as np

from heartpy.filtering import hampel_filter


def test_hampel_single_complete_window():
    data = [1, 1, 1, 20, 1, 1, 1]
    np.testing.assert_array_equal(hampel_filter(data), np.ones(7))
    assert data[3] == 20


def test_hampel_includes_right_neighbor():
    data = [1, 20, 1, 1, 1]
    for size in (2, 3):
        np.testing.assert_array_equal(hampel_filter(data, size), np.ones(5))
