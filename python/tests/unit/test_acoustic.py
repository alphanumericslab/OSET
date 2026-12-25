"""Acoustic peak detector: beats of synthetic SCG-like (5 Hz bursts) and PCG-like signals with a
known rhythm."""

import numpy as np
import pytest

from oset._compat import findpeaks, imodwt, modwt, mround
from oset.acoustic import peak_det_acoustic

pytestmark = pytest.mark.unit
FS = 500


def _scg(beat_times, n, rng):
    t = np.arange(n) / FS
    x = 0.2 * rng.standard_normal(n)
    for b in beat_times:
        x += np.exp(-0.5 * ((t - b) / 0.08) ** 2) * np.sin(2 * np.pi * 5 * (t - b))
    return x


def test_detects_every_beat():
    rng = np.random.default_rng(7)
    beats = np.arange(0.5, 29.5, 0.9)
    x = _scg(beats, 30 * FS, rng)
    q = {"verbose": False, "plot_results": False, "plot_inst_freq": False}
    peak_indexes, _, hr_s, *_ = peak_det_acoustic(x, FS, q)
    assert len(peak_indexes) == len(beats)
    assert np.max(np.abs(peak_indexes / FS - beats)) < 0.05
    assert np.median(hr_s) == pytest.approx(60 / 0.9, rel=0.01)
    np.testing.assert_allclose(hr_s, 60 / 0.9, rtol=0.08)
    with pytest.raises(ValueError, match="MATCHED"):
        peak_det_acoustic(x, FS, {**q, "filter_type": "MATCHED"})


def test_pcg_recommended_setting():
    # item 202: synthetic PCG (S1 at 50 Hz and S2 at 80 Hz, 15 ms Gaussian bursts, fs = 2000 Hz).
    # The default 'WAVELET' band (about 2-8 Hz, the SCG/Doppler setting) misses beats; the
    # recommended 'CUSTOM' 25-150 Hz Butterworth band-pass of the help finds every beat
    from scipy.signal import butter

    rng = np.random.default_rng(1)
    fs = 2000.0
    n = int(30 * fs)
    t = np.arange(n) / fs
    beats = np.arange(0.5, 29.5, 0.85)
    x = 0.3 * rng.standard_normal(n)
    for b in beats:
        x += np.exp(-0.5 * ((t - b) / 0.015) ** 2) * np.sin(2 * np.pi * 50 * (t - b))
        x += 0.7 * np.exp(-0.5 * ((t - b - 0.32) / 0.015) ** 2) * np.sin(2 * np.pi * 80 * (t - b - 0.32))
    q = {"verbose": False, "plot_results": False, "plot_inst_freq": False}
    assert len(peak_det_acoustic(x, fs, q)[0]) < len(beats)
    b, a = butter(4, [25, 150], btype="bandpass", fs=fs)
    pk = peak_det_acoustic(x, fs, {**q, "filter_type": "CUSTOM", "h_bp_b": b, "h_bp_a": a})[0]
    assert len(pk) == len(beats)
    assert np.max(np.abs(pk / fs - beats)) < 0.02


def test_inputs_and_outputs_of_the_options():
    # column input with the plots, spectrogram overlap in seconds, wavelet name used for analysis
    # and synthesis
    rng = np.random.default_rng(7)
    beats = np.arange(0.5, 29.5, 0.9)
    x = _scg(beats, 30 * FS, rng)
    q = {"verbose": False, "plot_results": False, "plot_inst_freq": False}
    out = peak_det_acoustic(x, FS, q)
    assert all(v is None for v in out[6:])
    qp = {**q, "plot_results": True, "plot_spectrogram": True, "spectrogram_win_overlap": 0.1}  # seconds
    np.testing.assert_array_equal(peak_det_acoustic(x[:, None], FS, qp)[0], out[0])
    pk, _, _, sat, bp, *_ = peak_det_acoustic(x, FS, {**q, "wden_type": "db2"})
    assert len(pk) == len(beats)
    lo, up = int(mround(np.log2(FS / 3))), int(mround(np.log2(FS / 7)))
    wt = modwt(sat, "db2", lo)
    wt[:up - 1] = 0
    wt[lo:] = 0
    np.testing.assert_allclose(bp, np.ravel(imodwt(wt, "db2")), atol=1e-12)  # one wavelet for both


def test_matched_filter_aligned_with_the_events():
    # item 44: 'MATCHED' filters with the time-reversed template and compensates the filter delay:
    # an asymmetric (chirp) template at known positions, non-integer fs, odd and even lengths
    fs = 512.3
    n = int(mround(20 * fs))
    rr = 0.8 + 0.2 * np.abs(np.sin(np.arange(25)))
    ev = np.round((0.7 + np.concatenate([[0], np.cumsum(rr)])) * fs).astype(int)  # sample L // 2
    ev = ev[ev < n - 60]
    q = {"verbose": False, "plot_results": False, "plot_inst_freq": False, "filter_type": "MATCHED"}
    for L in (51, 50):
        c = L // 2
        tt = (np.arange(L) - c) / fs
        tmpl = np.exp(-0.5 * (tt / 0.015) ** 2) * np.sin(2 * np.pi * (25 * tt + 600 * tt ** 2))
        x = 0.3 * np.random.default_rng(3).standard_normal(n)
        for e in ev:
            x[e - c:e - c + L] += tmpl
        pk = peak_det_acoustic(x, fs, {**q, "matched_filter_template": tmpl[:, None]})[0]  # any orientation
        assert len(pk) == len(ev)
        assert np.max(np.abs(pk - ev)) <= 2  # within 2 samples of the events
        pk_wrong = peak_det_acoustic(x, fs, {**q, "matched_filter_template": tmpl[::-1]})[0]
        assert np.max(np.abs(pk_wrong - ev)) > 3  # the wrong (time-reversed) template is off


def test_inst_params_without_plots_and_single_peak():
    # item 44: compute_inst_params gives the six instantaneous outputs without figures (the values
    # of plot_inst_freq); the envelope is non-negative (no NaN); a single peak gives hr = NaN
    import matplotlib.pyplot as plt
    rng = np.random.default_rng(7)
    x = _scg(np.arange(0.5, 9.5, 0.9), 10 * FS, rng)
    q = {"verbose": False, "plot_results": False, "plot_inst_freq": False, "compute_inst_params": True}
    figs = plt.get_fignums()
    out = peak_det_acoustic(x, FS, q)
    assert plt.get_fignums() == figs
    ref = peak_det_acoustic(x, FS, {**q, "compute_inst_params": False, "plot_inst_freq": True})
    for f in set(plt.get_fignums()) - set(figs):
        plt.close(f)
    for a, b in zip(out, ref):
        np.testing.assert_array_equal(a, b)
    assert all(v is not None for v in out[6:])
    assert np.all(out[5] >= 0)
    t1 = np.arange(4 * FS) / FS
    x1 = np.exp(-0.5 * ((t1 - 2) / 0.03) ** 2) * np.sin(2 * np.pi * 30 * (t1 - 2))
    pk, hr, hr_s, *_ = peak_det_acoustic(x1, FS, {"verbose": False, "plot_results": False,
                                                 "plot_inst_freq": False, "filter_type": "BYPASS"})
    np.testing.assert_array_equal(pk, [999])
    assert np.isnan(hr).all() and np.isnan(hr_s).all() and len(hr) == 1


def test_findpeaks_matlab_rules():
    _, locs = findpeaks([0, 1, 1, 0, 2, 3, 3, 3, 1, 5])  # plateaus: first sample; edges excluded
    np.testing.assert_array_equal(locs, [1, 5])
    _, locs = findpeaks([5, 1, 2, 1, 4, 4, 0, 3, 0], "MinPeakDistance", 2)
    np.testing.assert_array_equal(locs, [4, 7])
    _, locs = findpeaks([0, 3, 2.5, 2.6, 0], MinPeakProminence=0.5)
    np.testing.assert_array_equal(locs, [1])
