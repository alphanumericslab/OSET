"""Regression tests of the trivial fixes after the review round (batch ecg-b); mirrored in
matlab/tests/unit/test_review_fixes_ecg_b.m."""

import matplotlib
import numpy as np
import pytest
from _signals import ecg_like

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from oset.ecg.beats import avg_beat_calculator
from oset.ecg.peak_detection import (
    peak_det_likelihood,
    peak_det_matched_filter,
    peak_det_matched_filter_pwr_env,
    peak_det_matched_filter_segment,
)
from oset.ecg.rhythm import atrial_activity_spectrum, atrial_event_select, qrst_cancel_template
from oset.emg import emg_quantification
from oset.io import eeg_read_bdf
from oset.plot import ecg_strip_viewer_multichannel, html_generator

pytestmark = pytest.mark.unit


def _gaussian_train(fs, n, peaks, sigma):
    """Gaussian pulses at the given (0-based) peaks plus a small deterministic disturbance."""
    t = np.arange(n)
    x = sum(np.exp(-0.5 * ((t - p) / sigma) ** 2) for p in peaks)
    return x + 0.01 * np.sin(2 * np.pi * 37.0 * t / fs) + 0.005 * np.cos(2 * np.pi * 53.0 * t / fs)


def test_likelihood_wavelet_analysis_uses_wden_type():
    # bug 12: modwt used the default sym4 while imodwt used wden_type (peaks shifted by up to 60 samples)
    fs, n = 500.0, 5000
    true = np.arange(250, n - 100, 400)
    x = _gaussian_train(fs, n, true, 4.0)
    for wname in ("db8", "haar"):
        peaks = peak_det_likelihood(x, fs, {"filter_type": "WAVELET", "wden_type": wname, "verbose": False})[0]
        idx = np.flatnonzero(peaks)
        assert idx.size == true.size
        assert np.max(np.abs(idx - true)) <= 1


def test_matched_filter_pwr_env_column_input():
    # bug 13: a column x errored in MATLAB 'CAUSAL' mode; same outputs as a row
    fs = 250.0
    x, _ = ecg_like(250, 12, 1.2)
    tmpl = x[60:86][::-1]
    for mode in ("CAUSAL", "NON-CAUSAL"):
        row = peak_det_matched_filter_pwr_env(x, tmpl, "median", 25, 5, 50, 1.25, fs, mode)
        col = peak_det_matched_filter_pwr_env(x[:, None], tmpl, "median", 25, 5, 50, 1.25, fs, mode)
        for a, b in zip(row, col):
            np.testing.assert_array_equal(np.ravel(a), np.ravel(b))
        assert col[3].shape == (x.size,)


def test_matched_filter_segment_column_input():
    # bug 14: a column x errored in MATLAB (template taken from its first row)
    x, _ = ecg_like(250, 12, 1.2)
    row = peak_det_matched_filter_segment(x, 60, 85, "median", 25, 5, 50, 1.25, 250.0, 0)
    col = peak_det_matched_filter_segment(x[:, None], 60, 85, "median", 25, 5, 50, 1.25, 250.0, 0)
    assert row[2].size > 5
    for a, b in zip(row, col):
        np.testing.assert_array_equal(a, b)


def test_matched_filter_mn_aligned_for_even_template():
    # bug 15: for an even template length mn was one sample late (argmax(mn) = argmax(h) - 1)
    for L in (20, 21):
        h = np.exp(-0.5 * ((np.arange(L) - 9) / 2.0) ** 2)
        x = np.zeros(1000)
        for p in (110, 410, 710):
            x[p - 9:p - 9 + L] += h
        peaks, mn, _ = peak_det_matched_filter(x, 500.0, h, 0.3, 3.0)
        assert np.flatnonzero(peaks).size == 3
        np.testing.assert_allclose(mn, h, atol=1e-12)


def test_matched_filter_column_input():
    # item 211: a column x gives the same result as a row x (mirrors the MATLAB test)
    h = np.exp(-0.5 * ((np.arange(21) - 10) / 2.0) ** 2)
    x = np.zeros(1000)
    for p in (109, 409, 709):
        x[p - 10:p + 11] += h
    row = peak_det_matched_filter(x, 500.0, h, 0.3, 3.0)
    col = peak_det_matched_filter(x.reshape(-1, 1), 500.0, h, 0.3, 3.0)
    for a, b in zip(row, col):
        np.testing.assert_array_equal(np.asarray(b), np.asarray(a))


def test_atrial_activity_spectrum_column_channel():
    # bug 16: an n x 1 column was read as n channels of one sample (LinAlgError)
    fs = 500.0
    t = np.arange(5000) / fs
    x = np.sin(2 * np.pi * 5.0 * t) + 0.2 * np.sin(2 * np.pi * 10.0 * t)
    org = x + 0.5 * np.sin(2 * np.pi * 1.0 * t)
    row = atrial_activity_spectrum(x, fs, original=org)
    col = atrial_activity_spectrum(x[:, None], fs, original=org[:, None])
    for a, b in zip(row, col):
        assert b.shape == (1,)
        np.testing.assert_array_equal(a, b)


def test_qrst_cancel_template_column_lead():
    # bug 17: an n x 1 column was read as n channels of one sample (nothing cancelled)
    fs = 500.0
    x = _gaussian_train(fs, 5000, [1000, 2000, 3000, 4000], 6.0)
    pos = [1000, 2000, 3000, 4000]
    row = qrst_cancel_template(x, fs, pos)
    col = qrst_cancel_template(x[:, None], fs, pos)
    assert col[0].shape == (1, 5000)
    np.testing.assert_array_equal(row[0], col[0])
    np.testing.assert_array_equal(row[1], col[1])
    assert row[2] == col[2] and all(b > a for a, b in col[2])


def test_atrial_event_select_median_pr_ignores_missing_qrs_onset():
    # bug 18: a matched beat without QRS onset made the median PR NaN and turned step 3 off
    def reasons(q0):
        q = [q0, 580.0, 980.0]
        qo = [np.nan, 660.0, 1060.0]
        return atrial_event_select([100, 500, 900, 1950], [0.9] * 4, [0, 1, -1, -1], q, qo, [np.nan] * 3,
                                   500.0, 2000, on_rhythm=[True] * 4)[1]
    assert reasons(180.0)[3] == "incomplete"
    assert reasons(np.nan)[3] == "incomplete"


def test_emg_quantification_column_trials():
    # bug 22: MATLAB did not smooth the ECG estimate of a column trial; same result as row trials
    fs = 2048.0
    rng = np.random.default_rng(3)
    trials = [rng.standard_normal(3 * 2048) for _ in range(3)]
    onsets = [2000, 2100, 2200]
    row = emg_quantification(trials, fs, onsets, 1.0)
    col = emg_quantification([t[:, None] for t in trials], fs, onsets, 1.0)
    for a, b in zip(row, col):
        if isinstance(a, list):
            for u, v in zip(a, b):
                np.testing.assert_array_equal(np.ravel(u), np.ravel(v))
        else:
            np.testing.assert_array_equal(a, b)


def _write_bdf(path, x, rec_dur, num_sam):
    """Minimal BioSemi BDF file (256-byte header, 256 bytes per signal, 24-bit little-endian)."""
    num_chan, n = x.shape
    num_rec = n // num_sam

    def field(v, w):
        return str(v).ljust(w)[:w].encode("latin-1")

    hdr = (b"\xff" + field("BIOSEMI", 7) + field("test patient", 80) + field("test recording", 80)
           + field("01.01.26", 8) + field("00.00.00", 8) + field(256 * (num_chan + 1), 8)
           + field("24BIT", 44) + field(num_rec, 8) + field(f"{rec_dur:g}", 8) + field(num_chan, 4))
    sig = [(lambda k: f"A{k + 1}", 16), (lambda k: "electrode", 80), (lambda k: "uV", 8),
           (lambda k: "-262144", 8), (lambda k: "262143", 8), (lambda k: "-8388608", 8),
           (lambda k: "8388607", 8), (lambda k: "HP:DC", 80), (lambda k: num_sam, 8),
           (lambda k: "", 32)]
    for value, width in sig:
        hdr += b"".join(field(value(k), width) for k in range(num_chan))
    body = b""
    for r in range(num_rec):
        v = x[:, r * num_sam:(r + 1) * num_sam].astype(np.int64).ravel() % (1 << 24)
        body += np.stack([v & 0xFF, (v >> 8) & 0xFF, (v >> 16) & 0xFF], axis=1).astype(np.uint8).tobytes()
    with open(path, "wb") as fh:
        fh.write(hdr + body)


def test_eeg_read_bdf_full_header_widths(tmp_path):
    # bug 30: header fields were cut (samples per record 4 of 8 characters, record duration 3 of 8)
    num_sam, rec_dur, num_rec = 10000, 0.25, 2
    k = np.arange(num_rec * num_sam)
    x = np.vstack([k - 5000.0, -(k + 1) * 3.0 + 8000000])
    f = str(tmp_path / "wide.bdf")
    _write_bdf(f, x, rec_dur, num_sam)
    data, nchan, labels, _, fs, *_ = eeg_read_bdf(f, "all", "n")
    assert nchan == 2 and labels == ["A1", "A2"]
    assert fs == num_sam / rec_dur
    np.testing.assert_array_equal(data, x)


def test_strip_viewer_average_beat_axis_centred():
    # bug 31: the centre sample (R-peak) of the average-beat axis was at -0.5 sample
    fs = 250.0
    x, _ = ecg_like(250, 12, 1.2)
    fig = ecg_strip_viewer_multichannel(np.vstack([x, 0.6 * x]), fs, None, 0, 0, 3, 0, 10, "")
    ax = next(a for a in fig.axes if a.get_xlabel() == "time (ms)")
    tm = ax.lines[0].get_xdata()
    w = tm.size
    assert w % 2 == 1
    assert tm[(w - 1) // 2] == 0.0
    np.testing.assert_allclose(tm, -tm[::-1], atol=1e-12)
    plt.close("all")


def test_html_generator_cell_style_rule(tmp_path):
    # bug 32: the CSS '}, td {' was invalid, so the td rule was dropped
    with html_generator(tmp_path, "r.html", "t", "h") as rep:
        rep.add_table("c")
        rep.add_table_row(["a", "b"], ["D", "D"], True)
    text = (tmp_path / "r.html").read_text()
    assert "th, td {padding: 8px;" in text
    assert "}, td" not in text


def test_avg_beat_calculator_column_input():
    # bug 38: column x or peaks errored in MATLAB; same output as rows
    x, r = ecg_like(250, 12, 1.2)
    peaks = np.zeros(x.size)
    peaks[r] = 1
    row = avg_beat_calculator(x, peaks, 50, "mean")
    col = avg_beat_calculator(x[:, None], peaks[:, None], 50, "mean")
    for a, b in zip(row, col):
        assert b.shape == (100,)
        np.testing.assert_array_equal(a, b)
