"""ecg_strip_viewer_waterfall: the figure of the default and of every non-default path, the panels
and lines, the fixed bugs of the original (mirror of
matlab/tests/unit/test_ecg_strip_viewer_waterfall.m; the cross-language outputs are in
tests/reference/cases)."""

import json

import matplotlib
import numpy as np
import pytest
from _signals import ecg_like

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from oset.generic.filters import (
    baseline_filter,
    notch_filter_iir,
    notch_filter_kalman,
    notch_filter_kalman_adaptive,
)
from oset.plot import ecg_strip_viewer_waterfall

pytestmark = pytest.mark.unit
FS = 250


@pytest.fixture(scope="module")
def sig():
    x, _ = ecg_like(FS, 8, hr=1.2)
    t = np.arange(x.size) / FS
    # two leads (mV): mains on lead I, baseline wander on lead II
    return x, np.vstack([x + 0.1 * np.sin(2 * np.pi * 50 * t), 0.6 * x + 0.05 * np.sin(2 * np.pi * 0.3 * t)])


@pytest.fixture(autouse=True)
def _close():
    yield
    plt.close("all")


def test_default_figure(sig):
    _, X = sig
    xd, bl, xm, r = ecg_strip_viewer_waterfall(X, FS, 50, "demo")
    assert xd.shape == bl.shape == xm.shape == X.shape
    ax = plt.gcf().axes
    assert len(ax) == 5
    assert len(ax[0].lines) == 2 * 2  # raw lead and baseline per lead
    assert sorted(t.get_text() for t in ax[0].texts) == ["Lead 1", "Lead 2"]  # lead labels
    assert ax[0].get_ylabel() == "Amplitude (mV)"
    assert f"highest SNR lead: #{r['max_snr_index'] + 1}" in ax[0].get_title()
    assert len(ax[1].lines) == 2  # best lead and R-peaks
    assert len(ax[2].lines) == 2  # HR and its markers
    assert ax[2].get_xlabel() == "time (s)"
    nb = len(r["peak_indexes"])
    assert len(ax[3].lines) == 2 + nb  # two averages and the beats
    assert ax[3].get_xlabel() == "time (ms)"
    assert (ax[4].elev, ax[4].azim) == (30, 25 - 90)  # MATLAB view(25, 30)
    assert ax[4].get_zlabel() == "Amplitude (mV)"
    assert len(ax[4].collections) == 1
    assert r["stacked_beats"].shape == (nb, len(r["beat_time"]))
    assert r["beat_time"][(len(r["beat_time"]) - 1) // 2] == 0  # the R-peak at 0 ms
    np.testing.assert_array_equal(xd, r["x_denoised"])
    np.testing.assert_allclose(r["x_common_mode_den"], xm - bl, atol=1e-12)


@pytest.mark.parametrize("opts", [
    {"mains_notch_method": "KFNOTCH"}, {"mains_notch_method": "KFNOTCH2"}, {"mains_notch_method": "BYPASS"},
    {"remove_2nd_mains_harmonic": 1}, {"baseline_removal_method": "TIKHONOV"},
    {"baseline_removal_method": "LP", "bl_fc": 0.5}, {"baseline_removal_method": "MDMN"},
    {"denoising_method": "TIKHONOV"}, {"denoising_method": "SEGMENTWISETIKHONOV", "seg_lcurve_length": 10},
    {"denoising_method": "WAVELET"}, {"denoising_method": "GP_FILTER"}, {"apply_source_separation": 1},
    {"beat_avg_method": "PHASE"}], ids=str)
def test_non_default_paths(sig, opts):
    _, X = sig
    xd, _, _, r = ecg_strip_viewer_waterfall(X, FS, 50, "demo", opts)
    assert xd.shape == X.shape
    assert len(plt.gcf().axes) == 5
    assert np.all(np.isfinite(r["x_denoised"]))
    if opts.get("beat_avg_method") == "PHASE":  # the average beats against the phase
        ax = plt.gcf().axes[3]
        assert ax.get_xlabel() == "phase (rad.)"
        np.testing.assert_allclose(ax.get_xlim(), (-np.pi, np.pi))
        assert r["mean_phase"].shape == np.shape(r["ECG_robust_mean"])
        assert r["ECG_mean"].size > 0


def test_figures(sig):
    _, X = sig
    ecg_strip_viewer_waterfall(X, FS, 50, "", {"apply_source_separation": 1, "plot_bss": 1})
    assert len(plt.get_fignums()) == 6  # plot_bss: five more figures
    plt.close("all")
    ecg_strip_viewer_waterfall(X, FS, 50, "", {"plot_results": 0})
    assert not plt.get_fignums()


def test_fixed_bugs(sig, tmp_path, monkeypatch):
    _, X = sig
    # w2, w3 and w4 are used (they were read from w1)
    _, bl, _, _ = ecg_strip_viewer_waterfall(X, FS, 50, "", {"w1": 0.2, "w2": 0.3, "w3": 0.4, "w4": 0.5,
                                                            "plot_results": 0})
    ref = baseline_filter(X, "MDMDMDMN", {"wlen1": 50, "wlen2": 75, "wlen3": 100, "wlen4": 125})[0]
    np.testing.assert_array_equal(bl, ref)
    # the default Tikhonov baseline factor follows its difference order (4.8e3**bl_diff_order)
    bl = ecg_strip_viewer_waterfall(X, FS, 50, "", {"baseline_removal_method": "TIKHONOV", "bl_diff_order": 3,
                                                    "plot_results": 0})[1]
    ref = baseline_filter(X, "TIKHONOV", {"DiffOrder": 3, "lambda": 4.8e3 ** 3})[0]
    np.testing.assert_allclose(bl, ref, rtol=1e-12, atol=1e-12)
    # Kalman notches: per-lead variances (two leads give the single-lead results; 4 s)
    Xs = X[:, :1000]
    for m in ("KFNOTCH", "KFNOTCH2"):
        o = {"mains_notch_method": m, "plot_results": 0}
        xm2 = ecg_strip_viewer_waterfall(Xs, FS, 50, "", o)[2]
        xm1 = ecg_strip_viewer_waterfall(Xs[1], FS, 50, "", o)[2]
        np.testing.assert_allclose(xm2[1:], xm1, atol=1e-12, err_msg=m)
    # source separation: one output row per lead (it gave three rows for two leads)
    xd, _, _, r = ecg_strip_viewer_waterfall(X, FS, 50, "", {"apply_source_separation": 1, "plot_results": 0})
    assert xd.shape == r["x_common_mode_den"].shape == X.shape
    # legacy spelling of the option
    xd2 = ecg_strip_viewer_waterfall(X, FS, 50, "", {"aply_source_separation": 1, "plot_results": 0})[0]
    np.testing.assert_array_equal(xd2, xd)
    # the default output names: <ttl>_processed (typo '_porcessed')
    monkeypatch.chdir(tmp_path)
    ecg_strip_viewer_waterfall(X, FS, 50, "rec", {"save_output_files": 1, "save_output_images": 1})
    assert (tmp_path / "rec_processed.png").is_file()
    s = json.loads((tmp_path / "rec_processed.json").read_text())
    assert s["max_snr_index"] == r["max_snr_index"]


def test_kalman_variances(sig):
    # given variances of the Kalman notches replace the kf_tuning rule (4 s)
    X = sig[1][:, :1000]
    o = {"mains_notch_method": "KFNOTCH", "kf_q": 1e-6, "kf_r": 0.05, "plot_results": 0}
    xm = ecg_strip_viewer_waterfall(X, FS, 50, "", o)[2]
    np.testing.assert_allclose(xm[0], notch_filter_kalman(X[0], 50, FS, 0.1, 1e-6, 0.05)[1], atol=1e-12)
    o = {"mains_notch_method": "KFNOTCH2", "kf2_qbar": 1e-6, "kf2_r": 0.05, "kf2_q_adapt_wlen": 0.04, "plot_results": 0}
    xm = ecg_strip_viewer_waterfall(X, FS, 50, "", o)[2]
    ref = notch_filter_kalman_adaptive(X[1], 50, FS, 0.04, 1e-6, None, None, 0.05)[1]
    np.testing.assert_allclose(xm[1], ref, atol=1e-12)


def test_kalman_tuning(sig):
    # kf_tuning: the notch functions' own defaults (default), or the original 2006 rule (4 s)
    X = sig[1][:, :1000]
    q_wlen = 0.01  # s (10 samples at the 1 kHz design rate)
    q_wlen_legacy = 9.5 / FS  # 10 samples
    for ch in range(2):
        xm = ecg_strip_viewer_waterfall(X, FS, 50, "", {"mains_notch_method": "KFNOTCH", "plot_results": 0})[2]
        np.testing.assert_allclose(xm[ch], notch_filter_kalman(X[ch], 50, FS, 0.1)[1], atol=1e-12)
        xm = ecg_strip_viewer_waterfall(X, FS, 50, "", {"mains_notch_method": "KFNOTCH2", "plot_results": 0})[2]
        np.testing.assert_allclose(xm[ch], notch_filter_kalman_adaptive(X[ch], 50, FS, q_wlen)[1], atol=1e-12)
        # legacy: Q = 0.01*var(lead), R = variance removed by the IIR notch, gamma 0.99, Qbar = 1000*Q/R,
        # and for KFNOTCH2 a 10-sample window
        Q = 0.01 * np.var(X[ch], ddof=1)
        R = np.var(X[ch] - notch_filter_iir(X[ch], FS, 50, q=40), ddof=1)
        o = {"mains_notch_method": "KFNOTCH", "kf_tuning": "legacy-2006", "plot_results": 0}
        xm = ecg_strip_viewer_waterfall(X, FS, 50, "", o)[2]
        np.testing.assert_allclose(xm[ch], notch_filter_kalman(X[ch], 50, FS, 0.1, Q, R, 0.99)[1], atol=1e-12)
        o["mains_notch_method"] = "KFNOTCH2"
        xm = ecg_strip_viewer_waterfall(X, FS, 50, "", o)[2]
        # and the legacy R = 1 of notch_filter_kalman_adaptive (its defaults='legacy')
        ref = notch_filter_kalman_adaptive(X[ch], 50, FS, q_wlen_legacy, 1000 * Q / R, defaults="legacy")[1]
        np.testing.assert_allclose(xm[ch], ref, atol=1e-12)
        ref = notch_filter_kalman_adaptive(X[ch], 50, FS, q_wlen_legacy, 1000 * Q / R, None, None, 1.0)[1]
        np.testing.assert_allclose(xm[ch], ref, atol=1e-12)
    # the default notch is much narrower than the legacy one (RMS change against the input)
    for m in ("KFNOTCH", "KFNOTCH2"):
        new = ecg_strip_viewer_waterfall(X, FS, 50, "", {"mains_notch_method": m, "plot_results": 0})[2]
        old = ecg_strip_viewer_waterfall(X, FS, 50, "", {"mains_notch_method": m, "kf_tuning": "legacy-2006",
                                                          "plot_results": 0})[2]
        assert np.linalg.norm(new - X) < np.linalg.norm(old - X), m


@pytest.mark.parametrize("fs, n_wlen", [(500.0, 5), (1000.0, 10), (2000.0, 20)])
def test_kfnotch2_window_is_a_duration(fs, n_wlen):
    # the default innovation window of 'KFNOTCH2' is 0.01 s, so its length in samples scales with fs
    # (5, 10, 20 samples) and equals the original 10 samples at the 1 kHz design rate; 9.5/fs gives
    # the original 10 samples at any fs
    x, _ = ecg_like(fs, 3, hr=1.2)
    t = np.arange(x.size) / fs
    x = x + 0.1 * np.sin(2 * np.pi * 50 * t)
    o = {"mains_notch_method": "KFNOTCH2", "plot_results": 0}
    xm = ecg_strip_viewer_waterfall(x, fs, 50, "", o)[2]
    ref = notch_filter_kalman_adaptive(x, 50, fs, (n_wlen - 0.5) / fs)[1]  # exactly n_wlen samples
    np.testing.assert_allclose(xm[0], ref, atol=1e-12)
    legacy = ecg_strip_viewer_waterfall(x, fs, 50, "", {**o, "kf2_q_adapt_wlen": 9.5 / fs})[2]
    if n_wlen == 10:
        np.testing.assert_array_equal(legacy, xm)
    else:
        assert np.max(np.abs(legacy - xm)) > 1e-9


def test_leads(sig):
    x, X = sig
    # lead III = II - I
    r = ecg_strip_viewer_waterfall(X, FS, 50, "", {"build_lead_III": 1, "plot_results": 0})[3]
    np.testing.assert_array_equal(r["x_raw"], np.vstack([X, X[1] - X[0]]))
    assert r["lead_I_polarity"] == 1
    # lead I recorded inverted: alpha = -1 gives lead III = II - I of the true lead I
    Xi = np.vstack([-X[0], X[1]])
    xd, _, _, r = ecg_strip_viewer_waterfall(Xi, FS, 50, "inv", {"build_lead_III": 1, "correct_lead_I_polarity": 1})
    assert r["lead_I_polarity"] == -1
    np.testing.assert_allclose(r["x_raw"][2], X[1] - X[0], atol=1e-12)
    assert xd.shape == (3, X.shape[1])
    ax = plt.gcf().axes[0]
    assert "Lead 1 inverted" in ax.get_title()
    assert len(ax.lines) == 2 * 3
    # three leads: lead III is not built
    r = ecg_strip_viewer_waterfall(np.vstack([X, X[0]]), FS, 50, "", {"build_lead_III": 1, "plot_results": 0})[3]
    assert r["x_raw"].shape == (3, X.shape[1])
    # a single lead of either orientation gives a row (1 x N)
    for v in (x, x[:, None]):
        assert ecg_strip_viewer_waterfall(v, FS, 50, "", {"plot_results": 0})[0].shape == (1, x.size)


@pytest.mark.parametrize("args", [
    (50, {"baseline_removal_method": "LP"}), (125, {}), (70, {"remove_2nd_mains_harmonic": 1}), (None, {}),
    (50, {"mains_notch_method": "X"}), (50, {"denoising_method": "X"}), (50, {"beat_avg_method": "X"}),
    (50, {"mains_notch_method": "KFNOTCH", "kf_tuning": "X"})], ids=str)
def test_errors(sig, args):
    _, X = sig
    f_mains, o = args
    with pytest.raises(ValueError):
        ecg_strip_viewer_waterfall(X, FS, f_mains, "", {**o, "plot_results": 0})


def test_errors_single_lead_bss_and_bypass(sig):
    x, X = sig
    with pytest.raises(ValueError):
        ecg_strip_viewer_waterfall(x, FS, 50, "", {"apply_source_separation": 1, "plot_results": 0})
    # BYPASS needs no mains frequency
    assert ecg_strip_viewer_waterfall(X, FS, None, "", {"mains_notch_method": "BYPASS",
                                                        "plot_results": 0})[0].shape == X.shape
