"""Unit tests of lp_filter_zero_phase: DC is passed and the shape is kept, matrix rows
are filtered independently, and invalid cut-off frequencies are rejected.
"""

import numpy as np
import pytest

from oset.generic.filters import lp_filter_zero_phase

pytestmark = pytest.mark.unit


def test_dc_passes_and_shape():
    x = np.ones((2, 300))
    np.testing.assert_allclose(lp_filter_zero_phase(x, 0.05), x, atol=1e-12)


def test_matrix_rows_filtered_independently():
    x = np.random.default_rng(0).standard_normal((3, 400))
    y = lp_filter_zero_phase(x, 0.1)
    np.testing.assert_allclose(y[1], lp_filter_zero_phase(x[1], 0.1))


def test_invalid_cutoff():
    with pytest.raises(ValueError):
        lp_filter_zero_phase(np.zeros(100), 1.0)
