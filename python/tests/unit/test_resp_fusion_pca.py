"""Unit tests of resp_fusion_pca: channels with a common respiration and different gains, noisy channels (the
fusion is better than a channel), the sign reference, rejected and missing channels, and input validation.
Mirrored by matlab/tests/unit/test_resp_fusion_pca.m.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
import pytest

from oset._compat import rand
from oset.generic.random import rng
from oset.resp import resp_fusion_pca

pytestmark = pytest.mark.unit
T = np.arange(600) / 10  # s, 10 Hz
R = np.sin(2 * np.pi * 0.25 * T)


def _noisy():
    """Four channels with gains 1, 2, -1, 1 and uniform noise of standard deviation 1; the last is missing."""
    rng(5)
    y = np.array([1, 2, -1, 1])[:, None] * R + np.sqrt(12) * (rand(4, 600) - 0.5)
    y[3] = np.nan
    return y


def test_common_component_exact():
    pc1, explained, channels = resp_fusion_pca(np.vstack([R, -2 * R + 3, 0.5 * R]), 0)
    assert pc1.shape == (600,) and np.allclose(pc1, R / R.std(ddof=1), atol=1e-12)
    assert explained == pytest.approx(1) and channels.tolist() == [0, 1, 2]
    # the reference sets the sign
    assert np.allclose(resp_fusion_pca(np.vstack([R, -2 * R + 3, 0.5 * R]), 1)[0], -pc1, atol=1e-12)


def test_noisy_channels():
    y = _noisy()
    pc1, explained, channels = resp_fusion_pca(y, 0)
    assert channels.tolist() == [0, 1, 2] and 1 / 3 < explained < 1
    assert np.std(pc1, ddof=1) == pytest.approx(1)
    corr = np.corrcoef(pc1, R)[0, 1]
    assert corr > 0.8 and corr > np.corrcoef(y[0], R)[0, 1]
    # without a reference, or with a rejected one, the channel of largest loading sets the sign
    for reference in (None, 3):
        other, _, _ = resp_fusion_pca(y, reference)
        assert np.allclose(np.abs(other), np.abs(pc1)) and np.corrcoef(other, y[1])[0, 1] > 0


def test_missing_samples_and_rejected_channels():
    y = _noisy()
    y[1, 100:130] = np.nan
    y = np.vstack([y, np.full(600, 2.0)])  # a constant channel
    pc1, _, channels = resp_fusion_pca(y, 0)
    assert channels.tolist() == [0, 1, 2]
    assert np.array_equal(np.isnan(pc1), np.isnan(y[1])) and np.nanstd(pc1, ddof=1) == pytest.approx(1)
    # a stricter fraction of valid samples rejects the channel with the gap
    pc2, _, channels = resp_fusion_pca(y, 0, 0.99)
    assert channels.tolist() == [0, 2] and np.isfinite(pc2).all()


def test_gaps_of_rejected_channels_do_not_count():
    # the last two channels are constant where all are valid: rejected, their gaps are not in the output
    y = np.array([[1, 2, 4, 3, 5], [2, 1, 3, 5, 4], [1, 1, 1, 2, np.nan], [1, 1, 1, np.nan, 2]], dtype=float)
    expected = resp_fusion_pca(y[:2])
    out = resp_fusion_pca(y)
    assert out[2].tolist() == [0, 1] and np.isfinite(out[0]).all()
    assert np.array_equal(out[0], expected[0]) and out[1] == expected[1]
    # a channel without any sample is rejected for every min_valid
    out = resp_fusion_pca(np.vstack([y[:2], np.full(5, np.nan)]), None, 0)
    assert out[2].tolist() == [0, 1] and np.array_equal(out[0], expected[0])


def test_bad_inputs():
    with pytest.raises(ValueError, match="resp must be a matrix"):
        resp_fusion_pca(R)
    with pytest.raises(ValueError, match="at least two valid channels"):
        resp_fusion_pca(np.vstack([R, np.ones(600)]))
    with pytest.raises(ValueError, match="min_valid must be"):
        resp_fusion_pca(np.vstack([R, 2 * R]), None, 1.5)
    y = np.vstack([R, 2 * R])
    y[0, 2:] = np.nan
    with pytest.raises(ValueError, match="not enough jointly valid samples"):
        resp_fusion_pca(y, None, 0)
