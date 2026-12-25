import numpy as np

from heartpy.analysis import calc_poincare


def test_poincare_uses_supplied_intervals():
    data = {}
    rr = [800, 850, 900, 790, 810]
    calc_poincare(rr, measures={}, working_data=data)
    np.testing.assert_array_equal(data['poincare']['x_plus'], rr[:-1])
    calc_poincare(rr, [0, 0, 1, 0, 0], measures={}, working_data=data)
    np.testing.assert_array_equal(data['poincare']['x_plus'], [800, 790])
    np.testing.assert_array_equal(data['poincare']['x_minus'], [850, 810])
