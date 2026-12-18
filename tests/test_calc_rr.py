import numpy as np

from heartpy.analysis import calc_rr


def test_calc_rr_without_amplitudes():
    result = calc_rr([5, 100, 180], sample_rate=100)
    np.testing.assert_array_equal(result['peaklist'], [100, 180])
    np.testing.assert_allclose(result['RR_list'], [800])
    assert result is not calc_rr([100, 200], sample_rate=100)


def test_calc_rr_keeps_amplitudes_aligned():
    data = {'ybeat': [1, 2, 3]}
    result = calc_rr([5, 100, 180], sample_rate=100, working_data=data)
    assert result is data
    np.testing.assert_array_equal(result['ybeat'], [2, 3])
