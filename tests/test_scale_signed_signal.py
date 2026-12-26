import numpy as np

from heartpy.preprocessing import scale_data


def test_scale_signed_signal():
    signal = np.array([-30000, 0, 30000], dtype=np.int16)
    np.testing.assert_allclose(scale_data(signal), [0, 512, 1024])
