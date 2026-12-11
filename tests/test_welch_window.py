import unittest

import numpy as np

import heartpy as hp


class TestWelchWindow(unittest.TestCase):
    def test_process_window(self):
        data, _ = hp.load_exampledata(0)
        wd, _ = hp.process(np.tile(data, 20), 100, calc_freq=True, welch_wsize=60)
        self.assertAlmostEqual(wd['frq'][1], 1 / 60.0, delta=0.0002)

    def test_process_rr_window(self):
        rr = 800 + 20 * np.sin(np.arange(500) / 5)
        wd, _ = hp.process_rr(rr, calc_freq=True, welch_wsize=60)
        self.assertAlmostEqual(wd['frq'][1], 1 / 60.0, delta=0.0002)
