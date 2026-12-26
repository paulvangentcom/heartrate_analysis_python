import numpy as np

from heartpy.analysis import calc_fd_measures


def test_band_integration():
    from contextlib import nullcontext
    from unittest.mock import patch
    
    rr = 900 + 30 * np.sin(np.arange(400) * 0.6)
    guard = patch.object(np, "trapz", None, create=True) if hasattr(np, "trapezoid") else nullcontext()
    with guard:
        _, measures = calc_fd_measures(
            method="periodogram", working_data={"RR_list_cor": rr}, measures={}
        )
    assert np.isfinite(measures["p_total"])
    assert measures["lf"] > 0
