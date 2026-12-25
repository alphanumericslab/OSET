"""Unit tests of polyphase_decimate_causal: the output equals filtering followed by
downsampling, block-wise processing with the returned state is seamless, and invalid
inputs are rejected.
"""

import numpy as np
import pytest
from scipy.signal import lfilter

from oset.generic.resampling import polyphase_decimate_causal

pytestmark = pytest.mark.unit


def test_equals_filter_then_downsample():
    rng = np.random.default_rng(0)
    x, h, M = rng.standard_normal(400), rng.standard_normal(13), 4
    y, _ = polyphase_decimate_causal(x, h, M)
    ref = lfilter(h, 1, np.concatenate([np.zeros(12), x]))[12::M]
    np.testing.assert_allclose(y, ref[:len(y)], atol=1e-12)


def test_block_processing_is_seamless():
    rng = np.random.default_rng(1)
    x, h, M = rng.standard_normal(480), rng.standard_normal(9), 3
    y_full, _ = polyphase_decimate_causal(x, h, M)
    y1, zf = polyphase_decimate_causal(x[:240], h, M)
    y2, _ = polyphase_decimate_causal(x[240:], h, M, zf)
    np.testing.assert_allclose(np.concatenate([y1, y2]), y_full, atol=1e-12)


def test_invalid_inputs():
    with pytest.raises(ValueError):
        polyphase_decimate_causal(np.ones(10), [1, 2], 0)
    with pytest.raises(ValueError):
        polyphase_decimate_causal(np.ones(10), [1, 2, 3], 2, [0.0])
