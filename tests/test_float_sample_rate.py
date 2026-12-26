import numpy as np

from heartpy.filtering import smooth_signal


def test_smoothing_float_sample_rate():
    signal = np.sin(np.arange(100) * 0.1)
    expected = smooth_signal(signal, 100, window_length=11)
    np.testing.assert_allclose(smooth_signal(signal, 100.0), expected)
    np.testing.assert_allclose(smooth_signal(signal, 102.5), expected)
