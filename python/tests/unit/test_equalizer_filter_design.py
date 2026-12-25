"""equalizer_filter_design: the fixes of the 2026-12-22 review (B1-B5, each test fails on the former
code), the input checks and the theory (mirror of matlab/tests/unit/test_equalizer_filter_design.m;
the cross-language outputs are in tests/reference/cases/equalizer_filter_design.json)."""

import numpy as np
import pytest

from oset.generic.filters import equalizer_filter_design

pytestmark = pytest.mark.unit


def _mag(h, f, fs):
    """|H(f)| of the FIR filter h at the frequencies f (Hz)."""
    n = np.arange(len(h))
    return np.abs(np.exp(-2j * np.pi * np.outer(f, n) / fs) @ h)


def _bins(n):
    """Frequency of each DFT bin folded to [0, 1/2] (fraction of fs)."""
    k = np.arange(n) / n
    return np.minimum(k, 1 - k)


def test_b1_impulse_response_truncated_not_spectrum():
    # fs = 1 kHz, N = 3000, flat Sx, eighth-order lowpass Sy at 40 Hz, 101 taps: the central taps of
    # the N-point inverse DFT follow the target (the 101-point inverse DFT gave 0.95, 0.96, 0.975, 0.997)
    fs, n = 1000.0, 3000
    Sy = 1 / (1 + (_bins(n) * fs / 40) ** 8)
    h, H2 = equalizer_filter_design(np.ones(n), Sy, {"filter_len": 101, "smooth_spectrum": False})
    assert h.shape == (101,)
    np.testing.assert_allclose(H2, Sy, rtol=1e-12)
    np.testing.assert_allclose(_mag(h, [10, 40, 100, 300], fs), [1.0016, 0.7071, 0.0259, 0.0003], atol=1e-3)
    np.testing.assert_allclose(h, h[::-1], atol=1e-15)  # linear phase, delay 50 samples


def test_b2_even_length_no_null_at_nyquist():
    # flat H2, N = filter_len = 512: |H| = 1 at 0, fs/4 and fs/2 (was 1, 0.7071, 0)
    h, _ = equalizer_filter_design(np.ones(512), np.ones(512), {"filter_len": 512, "smooth_spectrum": False})
    assert h.shape == (512,) and h[0] == 0  # the unpaired tap
    np.testing.assert_allclose(h[1:], h[1:][::-1], atol=1e-15)  # symmetric about tap 256 (0-based)
    np.testing.assert_allclose(_mag(h, [0, 0.25, 0.5], 1.0), [1, 1, 1], atol=1e-12)
    # MIN_PHASE makes an even length odd, with a warning
    Sy = 1 / (1 + (_bins(256) / 0.1) ** 4)
    with pytest.warns(UserWarning, match="odd"):
        h_min, _ = equalizer_filter_design(np.ones(256), Sy, {"filter_len": 64, "smooth_spectrum": False,
                                                              "innovation_filter_type": "MIN_PHASE"})
    assert h_min.shape == (65,)


def test_b3_circular_mirror():
    # a symmetric (DFT-order) bump of H2 = 2 at bin 50 stays 2 (the plain flip gave 1.947 at bins 49
    # and 50); DC is not averaged with bin N - 1
    n = 256
    k = np.arange(n)
    Sy = 1 + np.exp(-0.5 * ((k - 50) / 5) ** 2) + np.exp(-0.5 * ((k - (n - 50)) / 5) ** 2)
    _, H2 = equalizer_filter_design(np.ones(n), Sy, {"filter_len": 101})
    np.testing.assert_allclose(H2, Sy, rtol=1e-12)
    np.testing.assert_allclose(H2[[49, 50, 51]], Sy[[49, 50, 51]], rtol=1e-12)
    Sy[0] = 4.0  # DC kept (a threshold that keeps every bin)
    _, H2 = equalizer_filter_design(np.ones(n), Sy, {"filter_len": 101, "smooth_threshold": 10.0})
    assert H2[0] == 4.0
    # an asymmetric spectrum is made conjugate-symmetric: S[k] averaged with S[N-k]
    S = np.arange(1.0, 9.0)
    _, H2 = equalizer_filter_design(np.ones(8), S, {"filter_len": 9, "smooth_spectrum": False})
    np.testing.assert_allclose(H2, (S + S[np.mod(-np.arange(8), 8)]) / 2)


def test_b4_smoothing_threshold_relative():
    # a gain-3 line on a flat spectrum is removed at every scale (the absolute threshold 0.05 kept it
    # at the scale 1e-3 and removed it at 1 and 1e3); the result does not depend on the scale
    n, k0 = 256, 40
    Sy = np.ones(n)
    Sy[[k0, n - k0]] = 3.0
    outs = [equalizer_filter_design(c * np.ones(n), c * Sy, {"filter_len": 65}) for c in (1e-3, 1.0, 1e3)]
    for h, H2 in outs:
        np.testing.assert_allclose(H2, np.ones(n), rtol=1e-12)
        np.testing.assert_allclose(h, outs[0][0], rtol=1e-12, atol=1e-15)
    # the window and the threshold are inputs: a threshold above the line keeps it
    _, H2 = equalizer_filter_design(np.ones(n), Sy, {"filter_len": 65, "smooth_threshold": 2.5})
    assert H2[k0] == 3.0
    # the window wraps around DC: a line at DC is removed too
    Sd = np.ones(n)
    Sd[0] = 3.0
    _, H2 = equalizer_filter_design(np.ones(n), Sd, {"filter_len": 65})
    assert H2[0] == 1.0
    with pytest.warns(UserWarning, match="odd"):
        equalizer_filter_design(np.ones(n), Sy, {"filter_len": 65, "smooth_wlen": 6})


def test_b5_zero_source_bins_floored():
    # zero source bins without smoothing: finite filter (was Inf/NaN); Sx floored at epsilon*max(Sx)
    n = 64
    Sx = np.ones(n)
    Sx[[10, n - 10]] = 0.0
    for eps_rel in (None, 1e-6):
        h, H2 = equalizer_filter_design(Sx, np.ones(n), {"filter_len": 33, "smooth_spectrum": False,
                                                          "epsilon": eps_rel})
        assert np.all(np.isfinite(h)) and np.all(np.isfinite(H2))
        floor = np.finfo(float).eps if eps_rel is None else eps_rel
        np.testing.assert_allclose(H2[10], 1 / floor, rtol=1e-12)
        np.testing.assert_allclose(np.delete(H2, [10, n - 10]), 1.0)


def test_theory_and_orientation():
    # odd filter_len = N, no smoothing: |H| equals sqrt(H2) at the DFT bins
    rng = np.random.default_rng(1)
    n = 129
    Sx = np.abs(np.fft.fft(rng.standard_normal(n))) ** 2 + 0.1
    Sy = np.abs(np.fft.fft(np.convolve(rng.standard_normal(n + 1), [1, 0.5])[:n])) ** 2 + 0.1
    h, H2 = equalizer_filter_design(Sx, Sy, {"filter_len": n, "smooth_spectrum": False})
    np.testing.assert_allclose(np.abs(np.fft.fft(h)), np.sqrt(H2), rtol=1e-10)
    # minimum phase: same magnitude response as the linear-phase filter
    h_min, _ = equalizer_filter_design(Sx, Sy, {"filter_len": n, "smooth_spectrum": False,
                                                "innovation_filter_type": "min_phase"})
    np.testing.assert_allclose(np.abs(np.fft.fft(h_min, 4 * n)), np.abs(np.fft.fft(h, 4 * n)), rtol=1e-6, atol=1e-8)
    # a column vector gives the same result as a row
    h_col, H2_col = equalizer_filter_design(Sx[:, None], Sy[:, None], {"filter_len": 31})
    h_row, H2_row = equalizer_filter_design(Sx[None, :], Sy[None, :], {"filter_len": 31})
    np.testing.assert_array_equal(h_col, h_row)
    np.testing.assert_array_equal(H2_col, H2_row)
    assert h_col.ndim == 1 and H2_col.ndim == 1


def test_errors_and_lambda():
    ones = np.ones(16)
    bad = [(ones, np.ones(15), {}), (-ones, ones, {}), (ones, ones * np.nan, {}), (np.zeros(16), ones, {}),
           (ones, ones, {"filter_len": 0}), (ones, ones, {"filter_len": 10.5}),
           (ones, ones, {"innovation_filter_type": "X"})]
    for Sx, Sy, p in bad:
        with pytest.raises(ValueError):
            equalizer_filter_design(Sx, Sy, p)
    # fs has no default: required with plot_results (the plots are its only use)
    with pytest.raises(ValueError, match="fs"):
        equalizer_filter_design(ones, ones, {"filter_len": 9, "plot_results": True})
    # lambda had no effect: removed, a warning when given
    with pytest.warns(UserWarning, match="lambda"):
        h, _ = equalizer_filter_design(ones, ones, {"lambda": 10.0, "filter_len": 9})
    np.testing.assert_array_equal(h, equalizer_filter_design(ones, ones, {"filter_len": 9})[0])
