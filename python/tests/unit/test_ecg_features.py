"""ECG feature extractors (0-based fiducial indexes)."""

import numpy as np
import pytest
from _signals import ecg_like

from oset.ecg.features import (
    ecg_amp_to_int_ratio_features,
    ecg_angles,
    ecg_area_amp_features,
    ecg_features_phase_domain,
    ecg_features_time_domain,
    ecg_fiducials_avg_amp,
    ecg_hjorth_features,
    ecg_hrv_features,
    ecg_mean_phase_beat,
    ecg_snr_features,
    ecg_svd_features,
    ecg_time_intervals_features,
    hrf,
    preprocess_ecg_leads_for_leadwise_features,
    preprocess_for_ecg_angle_features,
)

pytestmark = pytest.mark.unit
FS = 250
OFFS = {"Pon": -40, "P": -30, "Poff": -20, "QRSon": -10, "R": 0, "QRSoff": 10, "Ton": 40,
        "T": 60, "Toff": 80}


@pytest.fixture(scope="module")
def ecg():
    x, r = ecg_like(FS, 12, 1.2)
    peaks = np.zeros(len(x))
    peaks[r] = 1
    pos = {k: (r + v).astype(float) for k, v in OFFS.items()}
    return 1000 * x, r, peaks, pos


def _check(vec, info):
    assert len(vec) == len(info["names"]) == len(info["units"]) == len(info["description"])


def test_angle_and_hjorth():
    assert ecg_angles(1.0, 1.0) == pytest.approx(45)
    assert np.isnan(ecg_angles(np.nan, 1.0))
    t = np.arange(5000) / 500
    vec, info = ecg_hjorth_features(np.sin(2 * np.pi * 5 * t), 500)
    _check(vec, info)
    assert vec[1] == pytest.approx(5, rel=1e-3)  # mobility: RMS frequency in Hz
    assert info["units"][0] == "uV^2"
    assert vec[2] == pytest.approx(1, rel=1e-3)  # complexity of a sinusoid
    assert np.all(np.isnan(ecg_hjorth_features(np.ones(10), 100)[0][1:]))


def test_hrv_and_fragmentation(ecg):
    x, r, _, _ = ecg
    vec, info = ecg_hrv_features(x, r, FS)
    _check(vec, info)
    assert vec[0] == pytest.approx(12) and vec[4] == pytest.approx(60 * FS / 208, abs=0.01)
    assert np.isnan(ecg_hrv_features(x, r[:2], FS)[0][2])


def test_fiducial_features(ecg):
    x, _r, _, pos = ecg
    mn, _md = ecg_fiducials_avg_amp(x, pos, len(x))
    assert set(mn) == {"P", "R", "T"} and mn["R"] > 500
    vec, info = ecg_time_intervals_features(pos, FS)
    _check(vec, info)
    names = info["names"]
    assert vec[names.index("mean_qrs_complex_interval")] == pytest.approx(80)
    assert vec[names.index("mean_rt_peaks_interval")] == pytest.approx(240)
    for f in (ecg_amp_to_int_ratio_features, ecg_area_amp_features):
        vec, info = f(x, pos, FS)
        _check(vec, info)
    bad = dict(pos, R=pos["R"].copy())
    bad["R"][0] = len(x) + 5
    vec_bad, _ = ecg_amp_to_int_ratio_features(x, bad, FS)  # the out-of-range beat is skipped
    good = {k: v[1:] for k, v in pos.items()}  # without that beat
    np.testing.assert_allclose(vec_bad, ecg_amp_to_int_ratio_features(x, good, FS)[0], equal_nan=True)


def test_beat_features(ecg):
    x, r, peaks, _ = ecg
    vec, info, _mean_beat = ecg_snr_features(x, r, 1.0, 0.4, 0.6)
    _check(vec, info)
    assert vec[0] > 20
    for few in (r[:1], r[:0]):  # unknown beat length: NaN features, empty mean beat (open issue 10)
        vec1, _, beat1 = ecg_snr_features(x, few, 1.0, 0.4, 0.6)
        assert np.all(np.isnan(vec1)) and beat1.size == 0
    # failure with a known beat length (L = 101; two-row data): NaN beat of the success length,
    # 31 + 71 + 1 = 103 samples (open issue 152)
    vec1, _, beat1 = ecg_snr_features(np.zeros((2, 1000)), np.array([100, 200]), 1.0, 0.3, 0.7)
    assert np.all(np.isnan(vec1)) and beat1.shape == (103,) and np.all(np.isnan(beat1))
    vec, info = ecg_svd_features(x, r, 4)
    _check(vec, info)
    assert vec[0] > 70 and np.all(np.diff(vec) <= 0)
    with pytest.warns(UserWarning):
        assert len(ecg_svd_features(x, r, 0)[0]) == 1
    out = ecg_features_time_domain(np.vstack([x, -x]), peaks, {"BEAT_AVG_METHOD": "MEAN"})
    width = out[0].shape[0]
    assert out[0].shape == (width, 2) and out[2].shape == (width, width, 2)
    assert np.all(out[6] > 0.9)
    out = ecg_features_phase_domain(x, peaks, {"bins": 100, "BEAT_AVG_METHOD": "MEDIAN"})
    assert out[0].shape == (100, 1) and out[5].shape == (len(r) - 1, 100, 1)
    # beats_sqi: absolute correlation coefficient, as in the time domain (item 84)
    out = ecg_features_phase_domain(-x, peaks, {"bins": 100, "BEAT_AVG_METHOD": "MEAN"})
    st = out[5][:, :, 0]
    assert out[6][0, 0] == pytest.approx(abs(np.corrcoef(st[0], st.mean(axis=0))[0, 1]), abs=1e-14)
    assert np.all(out[6] > 0.9)
    with pytest.raises(ValueError):
        ecg_features_phase_domain(x, peaks, {"bins": 100, "BEAT_AVG_METHOD": "MODE"})
    alt = np.zeros(4000)  # RR intervals 800, 801, 800, 801: median 800.5 (open issue 11)
    alt[np.cumsum([100, 800, 801, 800, 801])] = 1
    out = ecg_features_phase_domain(np.sin(np.arange(4000) / 50.0), alt, {"BEAT_AVG_METHOD": "MEAN"})
    assert out[0].shape == (801, 1)  # round(800.5)
    vec, info = ecg_mean_phase_beat(x, peaks, 50)
    _check(vec, info)


def test_preprocessing_shapes(ecg):
    x = np.vstack([ecg[0], ecg[0]])
    x[0, 100] = np.nan
    y = preprocess_for_ecg_angle_features(x, FS, 0.5, 40, 0.2, 0.3)
    z = preprocess_ecg_leads_for_leadwise_features(x, FS, 50, 30, 0.5, 40, 0.2, 0.3)
    assert y.shape == z.shape == x.shape and np.all(np.isfinite(y)) and np.all(np.isfinite(z))


def test_hrv_outlier_not_spliced():
    # item 83: alternating RR series (ms: 780, 820, 800, 840, ...) with one 300 ms interval in
    # the middle, rejected by the RR bounds; the kept intervals are not spliced around it
    fs = 250.0
    rr = np.array([195, 205, 200, 210] * 10, dtype=float)  # samples
    rr[20] = 75
    r = np.concatenate([[100], 100 + np.cumsum(rr)])
    v = ecg_hrv_features(np.zeros(int(r[-1]) + 100), r, fs)[0]
    assert v[1] == 40  # 39 kept intervals: only the outlier is removed
    # RMSSD over adjacent kept pairs only (no 840 -> 820 ms difference across the outlier)
    d = np.delete(np.diff(rr / fs * 1000), [19, 20])
    assert v[2] == pytest.approx(round(np.sqrt(np.mean(d ** 2)), 3), abs=1e-9)
    # HRF on the contiguous series, the beat after the outlier marked non-sinus: the
    # alternation stays intact (the spliced series gave PIP 0.973 and PAS 0.944)
    sinus = np.ones(41, dtype=bool)
    sinus[21] = False
    pip, ials, pss, pas, _ = hrf(r / fs, sinus, None, None, 1 / fs)
    np.testing.assert_allclose(v[8:], np.round([pip / 100, ials, pss / 100, pas / 100], 3))
    np.testing.assert_array_equal(v[8:], [1, 1, 1, 1])



def test_hrv_duplicate_r_peak():
    # A duplicate R-peak (zero interval, rejected by the RR bounds) used to stop the
    # fragmentation (hrf needs increasing times) and so gave NaN for every feature. It is
    # left out of the fragmentation indexes and the beat after it is marked non-sinus.
    fs = 250.0
    rr = np.array([195, 205, 200, 210] * 10, dtype=float)
    r = np.concatenate([[100], 100 + np.cumsum(rr)])
    r2 = np.insert(r, 21, r[20])
    v = ecg_hrv_features(np.zeros(int(r[-1]) + 100), r2, fs)[0]
    assert np.all(np.isfinite(v))
    sinus = np.ones(41, dtype=bool)
    sinus[21] = False
    pip, ials, pss, pas, _ = hrf(r / fs, sinus, None, None, 1 / fs)
    np.testing.assert_allclose(v[8:], np.round([pip / 100, ials, pss / 100, pas / 100], 3))

def test_degenerate_inputs_and_window_options(ecg):
    import warnings
    x, r, peaks, _ = ecg
    # every RR interval (3 s) is out of bounds: NaN features, one beat, no warning (as MATLAB)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        v = ecg_hrv_features(np.zeros(10000), np.arange(1, 6) * 750 - 1, 250)[0]
    assert v[0] == 40 and v[1] == 1 and np.all(np.isnan(v[2:]))
    # an absent, empty, False or 0 window is the rectangular window in both functions
    for fun, p in ((ecg_features_time_domain, {"BEAT_AVG_METHOD": "MEAN"}),
                   (ecg_features_phase_domain, {"BEAT_AVG_METHOD": "MEAN", "bins": 100})):
        c0 = fun(x, peaks, p)[2]
        assert np.max(np.abs(c0 - fun(x, peaks, {**p, "window": True})[2])) > 0
        for w in (None, [], False, 0, np.False_):
            np.testing.assert_array_equal(fun(x, peaks, {**p, "window": w})[2], c0)
    bad = r.astype(float)
    bad[2] = np.nan
    assert np.all(np.isnan(ecg_svd_features(x, bad, 3)[0]))
    assert np.all(np.isnan(ecg_mean_phase_beat(x, None, 10)[0]))  # any failure gives NaNs


def test_any_failure_gives_nan_features():
    # item 153: any exception (here a TypeError from a non-numeric input, as MATLAB's error on a
    # struct) gives NaN features, as MATLAB's bare catch; it used to propagate in Python
    r = np.arange(100, 5000, 400)
    with pytest.warns(UserWarning):
        v = ecg_hrv_features(np.zeros(5000), r, 500.0, None, {"a": 1})[0]
    assert v[0] == 10 and v[1] == 13 and np.all(np.isnan(v[2:]))
    v = ecg_svd_features({"a": 1}, r, 3)[0]
    assert v.shape == (3,) and np.all(np.isnan(v))
    v = ecg_svd_features(np.zeros(5000), {"a": 1}, 3)[0]  # non-numeric R-peaks (MATLAB: a struct)
    assert v.shape == (3,) and np.all(np.isnan(v))


def test_angle_features_lead_names(ecg):
    from oset._compat import rng
    from oset.ecg.features import ecg_angle_features
    x = np.vstack([ecg[0], 0.8 * ecg[0], 0.5 * ecg[0]])
    rng(42)
    ref = ecg_angle_features(x, FS, 0.5, 40, 0.3, 0.15, ["I", "II", "aVF"], 1)[0]
    assert np.all(np.isfinite(ref))
    rng(42)
    np.testing.assert_array_equal(ecg_angle_features(x, FS, 0.5, 40, 0.3, 0.15, [" I", "II ", "aVF"], 1)[0], ref)
    rng(42)
    np.testing.assert_array_equal(
        ecg_angle_features(np.vstack([x, -x[0]]), FS, 0.5, 40, 0.3, 0.15, ["I", "II", "aVF", "I"], 1)[0], ref)


def test_feature_runners_report_failures(ecg, tmp_path, capsys):
    from oset._compat import rng
    from oset.ecg.features import extract_ecg_features_leadwise, extract_ecg_features_multileads
    assert extract_ecg_features_leadwise("rec", np.full((2, 3000), np.nan), FS, 1.2, 1, 0.3, 0.7, 50, 0, 3,
                                         ["I", "II"], str(tmp_path)) is None
    out = capsys.readouterr().out
    assert "Error  :" in out or "All features are NaN" in out
    # only the CSV write fails (missing folder): the table already built is returned, as in MATLAB
    table = extract_ecg_features_leadwise("rec", ecg[:1], FS, 1.2, 1, 0.3, 0.7, 50, 0, 3, ["I"],
                                          str(tmp_path / "missing"))
    assert "Error  :" in capsys.readouterr().out
    assert table is not None and np.shape(table["values"])[0] == 1
    x = np.vstack([ecg[0], 0.8 * ecg[0], 0.5 * ecg[0]])
    rng(42)
    extract_ecg_features_multileads("rec", x, FS, 0.5, 40, 0.3, 0.15, ["I", "II", "aVF"], 1,
                                    str(tmp_path / "no_such_folder" / "x"))
    assert "Error  :" in capsys.readouterr().out
