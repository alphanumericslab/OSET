"""RR interval cleaning, QT/RR prior, PPG fiducials and interval features, trimmed filter and matched-filter detector."""

import numpy as np
import pytest
import scipy.io as sio
from _signals import ecg_like
from reference import REF

from oset._compat import movmean, movmedian, movstd, mround, pwelch
from oset.ecg.delineation import compute_qt_rr_prior
from oset.ecg.peak_detection import peak_det_matched_filter_pwr_env
from oset.ecg.rhythm import hr_smoother_conditional_z_score
from oset.generic.filters import lp_filter_zero_phase, trimmed_filter
from oset.ppg import fiducial_det_ppg, ppg_interval_features

pytestmark = pytest.mark.unit


def test_hr_smoother_conditional_z_score_replaces_outliers():
    r = np.cumsum(np.full(60, 200.0))
    r[30] += 120  # one misplaced beat: a long and a short interval
    rr = hr_smoother_conditional_z_score(r)
    assert rr.shape == (59,) and np.allclose(rr, 200, atol=1e-9)
    # open issue 16: three arguments (default max_lag), None arguments, row vectors, pairs
    np.testing.assert_array_equal(hr_smoother_conditional_z_score(r, 0.5, 0.4),
                                  hr_smoother_conditional_z_score(r, 0.5, 0.4, 20))
    np.testing.assert_array_equal(hr_smoother_conditional_z_score(r[None, :]), rr)
    np.testing.assert_array_equal(
        hr_smoother_conditional_z_score(np.column_stack([np.zeros(59), np.diff(r)])), rr)
    with pytest.raises(ValueError):
        hr_smoother_conditional_z_score(np.ones((3, 3)))


def test_trimmed_filter_modes():
    x = np.array([5.7, 7.5, 8, 8, 9, 17, -1, 22, 32, 1.5, 2, 9, -18, 7])
    np.testing.assert_array_equal(trimmed_filter(x, "trmean", 5, 2), trimmed_filter(x, "median", 5))
    assert trimmed_filter(x, "max", 3)[5] == 17 and trimmed_filter(x, "min", 3)[6] == -1
    np.testing.assert_allclose(trimmed_filter(np.ones(9), "mean", 4), 1)
    with pytest.raises(ValueError):
        trimmed_filter(x, "mode", 3)
    # weighted median: a unit weight on the middle sorted sample is the median (row or column weights)
    for wts in ([0, 1, 0], np.array([[0], [1], [0]])):
        np.testing.assert_array_equal(trimmed_filter(x, "wmedian", 3, 0, wts), trimmed_filter(x, "median", 3))
    with pytest.raises(ValueError, match="weights"):
        trimmed_filter(x, "wmedian", 3)
    with pytest.raises(ValueError, match="alpha"):
        trimmed_filter(x, "trmean", 4, 2)


def test_matched_filter_detector_finds_beats():
    fs = 250
    x, r = ecg_like(fs, 20, hr=1.25)
    corrected, _, idx, _ = peak_det_matched_filter_pwr_env(x, np.hanning(9), "median", 10, 5, 20,
                                                               1.25, fs, "NON-CAUSAL")
    assert len(idx) == len(r) and np.max(np.abs(idx - r)) <= 2
    np.testing.assert_allclose(corrected, fs / 1.25, atol=2)


def _ppg(fs, beats):
    t = np.arange(int(beats[-1] + fs))
    x = np.zeros(len(t))
    for b in beats:
        x += np.exp(-0.5 * ((t - b - 0.22 * fs) / (0.05 * fs)) ** 2)
        x += 0.45 * np.exp(-0.5 * ((t - b - 0.47 * fs) / (0.06 * fs)) ** 2)
    return x


def test_ppg_fiducials_follow_the_pulse():
    fs = 250
    beats = np.cumsum(np.full(60, 0.8 * fs)).astype(int)
    pos, flag = fiducial_det_ppg(_ppg(fs, beats), beats, fs)
    assert flag["status"] == "succeeded"
    lag = (pos["sys_peak"] - pos["R"]) / fs
    assert np.nanmedian(lag) == pytest.approx(0.22, abs=0.04)
    assert np.all(np.isnan(pos["onset"][-1:]))  # the last beat has no successor
    few, _ = fiducial_det_ppg(_ppg(fs, beats), beats[:2], fs)
    assert np.all(np.isnan(few["sys_peak"]))


def _pulse(fs, beats, sys_delay, sys_width, dias_amp, dias_delay, dias_width):
    t = np.arange(int(beats[-1] + 1.5 * fs))
    x = np.zeros(len(t))
    for b in beats:
        x += np.exp(-0.5 * ((t - b - sys_delay * fs) / (sys_width * fs)) ** 2)
        x += dias_amp * np.exp(-0.5 * ((t - b - dias_delay * fs) / (dias_width * fs)) ** 2)
    return x


@pytest.mark.parametrize("shape", [(0.35, 0.06, 0.4, 0.6, 0.08), (0.22, 0.05, 0.45, 0.47, 0.06),
                                   (0.30, 0.06, 0.3, 0.55, 0.07)])
def test_ppg_notch_and_diastolic_peak_on_the_pulse_wave(shape):
    # the notch and the diastolic peak were the extrema of high-passed copies of the PPG: on the synthetic
    # pulse of example_ppg_fiducials the notch was 6 samples (24 ms) early and the diastolic peak 7 samples
    # (28 ms) late; they are now refined on the PPG without high-pass (within two samples, 8 ms, of the true extrema)
    fs = 250
    beats = (fs + np.cumsum(np.full(20, 0.9 * fs) + 10 * np.sin(np.arange(20)))).astype(int)
    x = _pulse(fs, beats, *shape)
    pos, _ = fiducial_det_ppg(x, beats, fs)
    n_ok = 0
    for b, sp, dn, dp in zip(beats, pos["sys_peak"], pos["d_notch"], pos["dias_peak"]):
        if not np.isfinite(dn) or not np.isfinite(dp):
            continue
        i_sys = b + int(np.argmax(x[b:b + int(0.5 * fs)]))
        i_n = i_sys + int(np.argmin(x[i_sys:b + int(shape[3] * fs)]))
        i_d = i_n + int(np.argmax(x[i_n:b + int(0.8 * fs)]))
        assert abs(dn - i_n) <= 2 and abs(dp - i_d) <= 2  # 8 ms: the shift of the 8 Hz low-pass
        n_ok += 1
    assert n_ok >= 15


def test_ppg_post_processing_offset():
    # matlab_issues item 119: the median u-peak-to-systolic-peak distance omits the NaN of the last
    # beat; it was NaN, so the offset max(0, 0.1*fs - median) of the post-processing was always 0
    fs = 250
    x = sio.loadmat(REF / "inputs" / "ppg_250.mat")["data"].ravel()
    r = sio.loadmat(REF / "inputs" / "ppg_rpeaks.mat")["data"].ravel().astype(int) - 1
    raw, _ = fiducial_det_ppg(x, r, fs)
    post, _ = fiducial_det_ppg(x, r, fs, 1)
    dur = raw["sys_peak"] - raw["u_peak"]
    assert np.isnan(dur[-1])
    shift = max(0.0, 0.1 * fs - np.nanmedian(dur))
    assert shift > 0  # this record: the median distance is below 0.1 s
    d = hr_smoother_conditional_z_score(np.column_stack([np.zeros(len(dur)), dur + shift]), 0.20, 0.15, 180)
    bad = np.abs(d - movmedian(d, [120, 120])) / np.median(d) > 0.1
    d[bad] = np.median(d)
    np.testing.assert_array_equal(post["u_peak"], raw["sys_peak"] - mround(d - shift))


def _f_hp_power_ratio(x, fs, f_hp):
    """Welch power below 2 Hz over power below 5 Hz after the documented pre-processing
    (8 Hz low-pass, high-pass by subtracting a low-pass at f_hp Hz; cut-offs in Hz / fs)."""
    ppg = x - movmean(movmedian(x, [int(np.floor(2 * fs))] * 2), [int(np.floor(fs))] * 2)
    den = lp_filter_zero_phase(ppg, 8 / fs)
    den = den - lp_filter_zero_phase(den, f_hp / fs)
    den = den / movstd(den, [int(np.floor(5 * fs))] * 2)
    a, b = pwelch(den, int(mround(4 * fs)), int(mround(2 * fs)), int(mround(4 * fs)), fs)
    return np.sum(a[b <= 2]) / np.sum(a[b <= 5])


def test_ppg_filter_cut_offs_in_hz():
    # matlab_issues item 201: the cut-offs were passed as 2*f/fs to lp_filter_zero_phase (which takes
    # f/fs), doubling them; f_hp is now the first value of 0.5:0.1:1.5 Hz meeting the documented test
    # with the stated cut-offs, and the systolic peak of the synthetic pulse (R + 0.22 s) is found
    fs = 250.0
    x = sio.loadmat(REF / "inputs" / "ppg_250.mat")["data"].ravel()
    r = sio.loadmat(REF / "inputs" / "ppg_rpeaks.mat")["data"].ravel().astype(int) - 1
    pos, _ = fiducial_det_ppg(x, r, fs)
    f_hp = pos["f_hp"]
    assert 0.5 < f_hp < 1.5
    assert _f_hp_power_ratio(x, fs, f_hp) < 0.25
    assert _f_hp_power_ratio(x, fs, f_hp - 0.1) >= 0.25
    assert np.nanmedian(pos["sys_peak"] - pos["R"]) / fs == pytest.approx(0.22, abs=1 / fs)


def test_ppg_interval_features():
    # ppg_interval_features (from Sajjad Karimi's ppg_feature_extraction, staging branch)
    fs = 250
    beats = np.cumsum(np.full(60, 0.8 * fs)).astype(int)
    x = _ppg(fs, beats)
    f, info, pos = ppg_interval_features(x, beats, fs)
    assert f.shape == (12,) and len(info["names"]) == 12 and info["units"][0] == "ms"
    ref, _ = fiducial_det_ppg(x, beats, fs)
    for k in ref:
        np.testing.assert_array_equal(pos[k], ref[k])
    # Regular pulses: pulse interval = RR (800 ms) and no variability, to one sample (4 ms at 250 Hz): with the
    # cut-offs of item 201 the onset of some pulses falls one sample earlier; systole + diastole = pulse interval
    assert f[3] == pytest.approx(800, abs=1000 / fs)
    assert np.all(f[[7, 11]] <= 1000 / fs)
    assert f[1] + f[2] == pytest.approx(f[3], abs=0.1)  # beat sets differ by one interval
    assert 0 < f[0] < f[1]
    # Real record with an excluded beat (NaN fiducials): statistics over the available intervals,
    # RMSSD without differences across the missing beat
    x = sio.loadmat(REF / "inputs" / "ppg_250.mat")["data"].ravel()
    r = sio.loadmat(REF / "inputs" / "ppg_rpeaks.mat")["data"].ravel().astype(int) - 1
    f, _, pos = ppg_interval_features(x, r, fs, 1)
    pi_ms = np.diff(pos["onset"]) * 1000 / fs
    assert np.any(np.isnan(pi_ms))
    assert f[3] == pytest.approx(np.nanmean(pi_ms), rel=1e-12)
    assert f[11] == pytest.approx(np.nanstd(pi_ms, ddof=1), rel=1e-12)
    assert f[7] == pytest.approx(np.sqrt(np.nanmean(np.diff(pi_ms) ** 2)), rel=1e-12)
    # Fewer than 3 R-peaks: no fiducial point, every feature NaN
    assert np.all(np.isnan(ppg_interval_features(x, r[:2], fs)[0]))


def test_qt_rr_prior_two_clusters():
    fs, nb = 500, 60
    R = 250 + np.cumsum(np.full(nb, 400))
    n = R[-1] + 250
    t = np.arange(n)
    ecg = np.zeros(n)
    for k in R:
        tau = (t - k) / fs
        ecg += np.exp(-tau ** 2 / (2 * 0.01 ** 2)) + 0.3 * np.exp(-(tau - 0.22) ** 2 / (2 * 0.04 ** 2))
    q = np.full(nb, 0.9)
    rr = np.full(nb, 400.0)
    clus = np.column_stack([np.arange(nb - 2), 1 + (np.arange(nb - 2) % 2)])
    prior = compute_qt_rr_prior(ecg, R, R - 20, R + 20, q, rr, rr, clus, [1, 2], fs, 10)
    assert [p["cluster_id"] for p in prior] == [1, 2]
    for p in prior:
        assert p["num_beats"] >= 3 and 250 < p["median_QT"] < 450 and p["median_RR"] == 800


def test_matched_filter_non_causal_envelope_is_real_at_the_borders():
    # matlab_issues item 64: the filtfilt border extension made the smoothed power negative
    x = np.zeros(1000)
    x[5] = 1
    x[100::200] = 1
    *_, env = peak_det_matched_filter_pwr_env(x, np.hanning(9), "median", 10, 5, 20, 1.0, 200.0,
                                              "NON-CAUSAL")
    assert not np.any(np.isnan(env)) and np.min(env) >= 0
