import unittest
from unittest.mock import patch

import numpy as np

from heartpy import heartpy as hp


class TestBadWindows(unittest.TestCase):
    def test_bad_windows(self):
        windows = [(0, 2), (2, 4), (4, 6), (6, 8)]
        for keep in (True, False):
            results = [hp.exceptions.BadSignalWarning('bad'), ({'peaks': 1}, {'bpm': 70}),
                       hp.exceptions.BadSignalWarning('bad'), ({'peaks': 2}, {'bpm': 80})]
            with patch.object(hp, 'make_windows', return_value=windows), \
                    patch.object(hp, 'process', side_effect=results):
                wd, measures = hp.process_segmentwise(
                    np.zeros(8), 1, ignore_badsignalwarning=keep)
            for output in (wd, measures):
                self.assertEqual(output['segment_indices'], windows if keep else windows[1::2])
            np.testing.assert_equal(wd['peaks'], [np.nan, 1, np.nan, 2] if keep else [1, 2])
            np.testing.assert_equal(measures['bpm'], [np.nan, 70, np.nan, 80] if keep else [70, 80])
