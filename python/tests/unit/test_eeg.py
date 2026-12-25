"""EEG: EOG cancellation and ERP extraction on synthetic data with known components."""

import numpy as np
import pytest

from oset.eeg.artifacts import eog_canceller_nsca
from oset.eeg.erp import erp_extractor_rwa

pytestmark = pytest.mark.unit
FS = 250


@pytest.fixture(scope="module")
def eeg_blinks():
    rng = np.random.default_rng(5)
    n = 5000
    t = np.arange(n)
    blinks = sum(40 * np.exp(-0.5 * ((t - c) / 25) ** 2) for c in range(400, n, 900))
    clean = rng.standard_normal((6, n))
    mix = np.array([1.0, 0.8, 0.6, 0.4, 0.2, 0.1])[:, None]
    return clean, clean + mix * blinks, blinks + 0.5 * rng.standard_normal(n)


def test_eog_removal_reduces_artifact(eeg_blinks):
    clean, noisy, eog = eeg_blinks
    wd = {"num_noise_gevds": 1, "TPTR": "rigrsure", "SORH": "s", "SCAL": "mln", "NUM": 5, "WNAME": "db4"}
    for shrink, itr, sp in (("remove", 1, {"num_noise_gevds": 1}), ("wden", 3, wd)):
        den, Delta, delta = eog_canceller_nsca(noisy, eog, FS, 0.25, itr, "envelope-mean-fraction", 2,
                                               "fixed", shrink, sp, "no")
        err_before = np.mean((noisy - clean) ** 2)
        assert np.mean((den - clean) ** 2) < 0.2 * err_before
        assert delta.shape == (len(Delta), 6) and np.all(Delta < 1)
    with pytest.raises(ValueError):
        eog_canceller_nsca(noisy, eog, FS, 0.25, 2, "absolute", 1, "fixed", "remove", {}, "no")
    with pytest.raises(ValueError, match="num_comp_est_method"):  # it said "shrinkage method"
        eog_canceller_nsca(noisy, eog, FS, 0.25, 1, "envelope-mean-fraction", 2, "bad", "wden", wd, "no")


def test_eog_absolute_threshold_needs_fixed_reference(eeg_blinks):
    # th_method 'absolute' (units of eog) with an adapted, dimensionless reference and more than one
    # iteration is an error; with adapt_reference 'no', or a single iteration, it runs
    _, noisy, eog = eeg_blinks
    wd = {"num_noise_gevds": 1, "TPTR": "rigrsure", "SORH": "s", "SCAL": "mln", "NUM": 5, "WNAME": "db4"}
    for ar in ("top-gevd", "top-few-gevd"):
        with pytest.raises(ValueError, match="needs adapt_reference 'no'"):
            eog_canceller_nsca(noisy, eog, FS, 0.25, 2, "absolute", 8, "fixed", "wden", wd, ar)
    _, Delta, _ = eog_canceller_nsca(noisy, eog, FS, 0.25, 2, "absolute", 8, "fixed", "wden", wd, "no")
    assert len(Delta) == 2
    d1, D1, _ = eog_canceller_nsca(noisy, eog, FS, 0.25, 1, "absolute", 8, "fixed", "wden", wd, "top-gevd")
    d0, D0, _ = eog_canceller_nsca(noisy, eog, FS, 0.25, 1, "absolute", 8, "fixed", "wden", wd, "no")
    np.testing.assert_array_equal(d1, d0)  # one iteration: the adapted reference is never used
    np.testing.assert_array_equal(D1, D0)


def test_eog_envelope_and_zero_components(eeg_blinks):
    # matlab_issues item 126
    _, noisy, eog = eeg_blinks
    t = np.arange(noisy.shape[1])
    blinks = sum(40 * np.exp(-0.5 * ((t - c) / 25) ** 2) for c in range(400, len(t), 900))
    # a reference that starts at 0 below an early burst: the smoothed power (filtfilt, 25 samples)
    # is -1e-17 at the first sample; its square root was NaN, and so was the percentile threshold
    ref = blinks.copy()
    ref[:3] = 0
    ref[3:40] = 5
    _, Delta, _ = eog_canceller_nsca(noisy, ref, FS, 0.1, 1, "envelope-prctile", 90, "fixed", "remove",
                                     {"num_noise_gevds": 1}, "no")
    assert len(Delta) == 1
    # 'top-few-gevd' with zero estimated components: the reference is kept, with a warning (it
    # became NaN, and the next iteration found no EOG segment)
    wd = {"num_noise_gevds": 0, "TPTR": "rigrsure", "SORH": "s", "SCAL": "mln", "NUM": 5, "WNAME": "db4"}
    with pytest.warns(UserWarning, match="No EOG component estimated in iteration 1"):
        den, Delta, _ = eog_canceller_nsca(noisy, eog, FS, 0.25, 2, "envelope-mean-fraction", 2, "fixed",
                                           "wden", wd, "top-few-gevd")
    assert len(Delta) == 2
    np.testing.assert_allclose(den, noisy, atol=1e-9)  # no component: nothing removed


def test_erp_extraction_recovers_template():
    rng = np.random.default_rng(6)
    n = 6000
    targets = np.arange(100, n - 200, 250)
    erp = 5 * np.exp(-0.5 * ((np.arange(150) - 75) / 12) ** 2)
    x = rng.standard_normal((2, n))
    for k in targets:
        x[:, k:k + 150] += np.array([[1.0], [0.5]]) * erp
    outs = erp_extractor_rwa(x, FS, targets, 150, {"verbose": False})
    rwa, mean, rwmd, median, var, stacked = outs
    assert stacked.shape == (2, len(targets), 150)
    for est in (rwa, mean, rwmd, median):
        assert np.corrcoef(est[0], erp)[0, 1] > 0.95
    assert np.all(var > 0)
    with pytest.raises(ValueError):
        erp_extractor_rwa(x, FS, targets, 150, {"verbose": False, "enhancer_filter": True})


def test_erp_extraction_defaults_single_trigger_and_baseline_error(capsys):
    rng = np.random.default_rng(8)
    x = rng.standard_normal((3, 1000))
    assert erp_extractor_rwa(x, FS, [99, 299], 50)[0].shape == (3, 50)  # default (verbose) call
    txt = capsys.readouterr().out
    assert "params.plot_results = False" in txt and "params.enhancer_nsca = False" in txt
    rwa, mean, rwmd, median, var, stacked = erp_extractor_rwa(x, FS, 99, 50, {"verbose": False})
    seg = x[:, 99:149] - x.mean(axis=1, keepdims=True)  # a single trigger: that trial
    assert stacked.shape == (3, 1, 50)
    for est in (rwa, mean, rwmd, median):
        np.testing.assert_allclose(est, seg, atol=1e-12)
    np.testing.assert_array_equal(var, 0)
    with pytest.raises(ValueError, match="Undefined baseline filter XX"):
        erp_extractor_rwa(x, FS, [99, 299], 50, {"verbose": False, "baseline_filter": "XX"})
