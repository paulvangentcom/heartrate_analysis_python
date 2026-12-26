import numpy as np

from heartpy.datautils import outliers_modified_z


def test_zero_mad():
    with np.errstate(all="raise"):
        assert outliers_modified_z([75, 75, 75]) == ([75, 75, 75], [])
        assert outliers_modified_z([75, 75, 110]) == ([75, 75, 75], [2])
