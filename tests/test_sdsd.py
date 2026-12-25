import numpy as np

from heartpy.analysis import calc_rr_segment, calc_ts_measures
from heartpy.heartpy import process_rr


def test_alternating_intervals():
    rr = [800., 900.] * 30
    _, m = process_rr(rr, working_data={}, measures={})
    np.testing.assert_allclose(m['sdsd'], np.std(np.diff(rr)))
    np.testing.assert_allclose(m['rmssd'], 100)
    assert m['pnn20'] == m['pnn50'] == 1


def test_rejected_intervals_break_adjacency():
    rr = [800., 900., 500., 500., 1100., 1000.]
    peaks = [1, 1, 1, 0, 1, 1, 1]
    valid, diffs, squares = calc_rr_segment(rr, peaks, signed=True)
    np.testing.assert_array_equal(diffs, [100, -100])
    _, m = calc_ts_measures(valid, diffs, squares, measures={}, working_data={})
    assert m['sdsd'] == 100
    assert m['pnn50'] == 1
    data = {'RR_list': rr, 'RR_masklist': [0, 0, 1, 1, 0, 0]}
    _, m = calc_ts_measures(valid, abs(diffs), squares, measures={}, working_data=data)
    assert m['sdsd'] == 100
