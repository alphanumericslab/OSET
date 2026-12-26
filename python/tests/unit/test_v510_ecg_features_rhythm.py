"""Regression tests of the v5.1.0 fixes in oset.ecg.features and oset.ecg.rhythm: the beat covariance of a single
beat (ecg_features_phase_domain, ecg_features_time_domain); a single lead or channel given as a column
(ecg_polarity, t_wave_alternans_index, atrial_peak_detect) and one vector in any orientation (vcg_magnitude);
unusable shifts of vcg_loop_alignment; the orientation, the NaN points and the points outside the beat of
st_level_model; the naming of a notched QS (ecg_qrs_wave_labels); the unit of ecg_svd_features; the Nyquist check of
the feature preprocessing; the mask of an uncanceled beat (qrst_cancel_template); the march that did not end
(atrial_rhythm_march); the candidates and the reasons of atrial_activity_12lead. The absent T wave and the P terminal
force convention of ecg_features_12lead are tested in test_ecg_features_12lead.py. Mirrored by
matlab/tests/unit/test_v510_ecg_features_rhythm.m (the atrial_activity_12lead cases:
test_ecg_detections_12lead_atrial.m).

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import copy
import signal
import warnings

import numpy as np
import pytest
from _ecg_12lead_inputs import LEADS, inputs

from oset._compat import mround
from oset.ecg.delineation import ecg_delineate_12lead
from oset.ecg.features import (
    ecg_features_phase_domain,
    ecg_features_time_domain,
    ecg_polarity,
    ecg_qrs_wave_labels,
    ecg_svd_features,
    preprocess_ecg_leads_for_leadwise_features,
    preprocess_for_ecg_angle_features,
    st_level_model,
    t_wave_alternans_index,
    vcg_loop_alignment,
    vcg_magnitude,
)
from oset.ecg.rhythm import (
    atrial_activity_12lead,
    atrial_peak_detect,
    atrial_rhythm_march,
    qrst_cancel_template,
)

pytestmark = pytest.mark.unit

FS = 500.0  # Hz


def _signal(n, phase=0.0):
    # Deterministic broadband test signal (the same in the MATLAB twin)
    k = np.arange(n)
    return np.sin(k / 7 + phase) + 0.3 * np.cos(1.3 * k + 2 * phase) + 0.2 * np.sin(2.9 * k + 1 + phase)


def _beats(n, positions, amp=1000.0):
    # Hann-shaped QRS complexes of 20 samples (uV) centered on the 0-based positions
    x = np.zeros(n)
    for p in positions:
        x[p - 10:p + 10] += amp * np.hanning(20)
    return x


# ---- ecg_features_phase_domain, ecg_features_time_domain (02-01)

def test_single_beat_covariance_is_nan():
    x = 100 * _signal(400)
    peaks = np.zeros(400)
    peaks[[100, 300]] = 1  # two R-peaks: one full beat
    with warnings.catch_warnings():
        warnings.simplefilter("error")  # no "Degrees of freedom <= 0" from NumPy
        out = ecg_features_phase_domain(x, peaks, {"BEAT_AVG_METHOD": "MEAN"})
    assert out[2].shape == (200, 200, 1) and np.all(np.isnan(out[2]))
    assert np.all(np.isfinite(out[0])) and out[5].shape == (1, 200, 1)
    peaks = np.zeros(400)
    peaks[200] = 1  # one R-peak with a given width: one beat
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        out = ecg_features_time_domain(x, peaks, {"BEAT_AVG_METHOD": "MEAN", "width": 101})
    assert out[2].shape == (101, 101, 1) and np.all(np.isnan(out[2]))
    assert np.all(np.isfinite(out[0]))
    # two beats and more: the covariance over the beats, as before
    peaks[[100, 300]] = 1
    c = ecg_features_time_domain(x, peaks, {"BEAT_AVG_METHOD": "MEAN", "width": 101})[2]
    assert np.all(np.isfinite(c)) and c[50, 50, 0] > 0


# ---- ecg_polarity (02-03)

def test_polarity_of_a_column_lead():
    x = _beats(5000, np.arange(400, 4700, 400)) + 5 * _signal(5000)
    assert bool(ecg_polarity(x, FS)) is True
    assert bool(ecg_polarity(-x, FS)) is False
    row, col = ecg_polarity(x[None, :], FS), ecg_polarity(x[:, None], FS)
    assert row.shape == col.shape == (1,) and bool(row[0]) and bool(col[0])
    assert not bool(ecg_polarity(-x[:, None], FS)[0])


# ---- vcg_loop_alignment (02-51)

def _vcg(n):
    return np.vstack([_signal(n), _signal(n, 1.0), _signal(n, 2.0)])


def test_loop_alignment_skips_unusable_shifts():
    v = _vcg(600)
    ref = np.array(v[:, 70:130])            # 3 x (seg_len 40 + 2 x max_shift 10), the window of center 100
    out_full = vcg_loop_alignment(v, [100, 300], 40, 10, reference=ref)
    assert out_full[1][0] == 0 and abs(out_full[2][0] - 1) < 1e-12 and out_full[4][0] < 1e-9
    # the reference samples of the shift -10 only are all zero: that shift is skipped, the others are searched
    ref0 = ref.copy()
    ref0[:, :40] = 0
    aligned, tau, alpha, Q, residual, theta, euler = vcg_loop_alignment(v, [100, 300], 40, 10, reference=ref0)
    assert np.all(np.isfinite(alpha)) and np.all(np.isfinite(residual)) and np.all(np.isfinite(aligned))
    assert np.all(tau > -10)
    # no usable shift at all (an all-zero reference): NaN in every output, no error
    out = vcg_loop_alignment(v, [100, 300], 40, 10, reference=np.zeros((3, 60)))
    assert all(np.all(np.isnan(o)) for o in out)
    # the default reference of an all-zero record is the same case
    out = vcg_loop_alignment(np.zeros((3, 600)), [100, 300], 40, 10)
    assert all(np.all(np.isnan(o)) for o in out)
    assert out[0].shape == (3, 40, 2) and out[3].shape == (3, 3, 2) and out[6].shape == (3, 2)


# ---- st_level_model (02-52, 02-53, 02-54)

def test_st_level_orientation_nan_and_outside_points():
    x = np.sin(np.linspace(0, 6, 300))
    ref = st_level_model(x, FS, 100, 150)
    assert ref == pytest.approx(x[190] - x[95:101].mean(), abs=1e-12)
    # 02-52: a lead given as 1 x n or n x 1
    assert st_level_model(x.reshape(1, -1), FS, 100, 150) == ref
    assert st_level_model(x.reshape(-1, 1), FS, 100, 150) == ref
    # 02-53: NaN is a missing point, as None (MATLAB: [] or NaN)
    assert st_level_model(x, FS, np.nan, 150) is None
    assert st_level_model(x, FS, 100, np.nan) is None
    line = st_level_model(x, FS, 100, 150, model="line")
    assert st_level_model(x, FS, 100, 150, t_onset=np.nan, model="line") == line
    assert st_level_model(x, FS, 100, 150, p_offset=np.nan, reference="pr_line") == ref
    # 02-54: a QRS onset outside the beat has no reference level (a negative index read the end of the beat)
    assert st_level_model(x, FS, -5, 150) is None
    assert st_level_model(x, FS, 300, 150) is None
    # a P end before the beat: the mean reference stands; a J point before the beat: the sample stands
    assert st_level_model(x, FS, 100, 150, p_offset=-3, reference="pr_line") == ref
    assert st_level_model(x, FS, 100, -10, t_onset=60, model="line") == pytest.approx(x[30] - x[95:101].mean(), abs=1e-12)


# ---- t_wave_alternans_index (02-55)

def test_twa_of_a_column_channel():
    sig = _signal(5000)
    qo = np.arange(200, 4500, 400)
    to, tf = qo + 100, qo + 200
    a, s, n = t_wave_alternans_index(sig, FS, qo, to, tf)
    a2, s2, n2 = t_wave_alternans_index(sig.reshape(-1, 1), FS, qo, to, tf)
    a3, s3, n3 = t_wave_alternans_index(sig.reshape(1, -1), FS, qo, to, tf)
    assert a.shape == a2.shape == a3.shape == (1,) and np.isfinite(a[0])
    assert a2[0] == a[0] == a3[0] and s2[0] == s[0] == s3[0] and n == n2 == n3 == 11


# ---- vcg_magnitude (02-56)

def test_magnitude_of_one_vector_in_any_orientation():
    # (3,) and a 1 x 3 row: the magnitude of the vector, a scalar
    for v in (np.array([3.0, 4, 0]), np.array([[3.0, 4, 0]])):
        m = vcg_magnitude(v)
        assert np.ndim(m) == 0 and m == 5.0
        assert np.ndim(vcg_magnitude(v, plane="frontal")) == 0
        assert vcg_magnitude(v, plane="frontal") == 5.0 and vcg_magnitude(v, plane="sagittal") == 4.0
    # a 3 x 1 column is a loop of one sample: one value (MATLAB's scalar), as before
    col = np.array([[3.0], [4], [0]])
    assert np.array_equal(vcg_magnitude(col), [5.0]) and np.array_equal(vcg_magnitude(col, plane="frontal"), [5.0])
    # a loop is unchanged
    assert np.array_equal(vcg_magnitude(np.array([[3.0, 0], [4, 0], [0, 2]])), [5.0, 2.0])


# ---- ecg_qrs_wave_labels (02-04)

@pytest.mark.parametrize("notch", [-50.0, 0.0, 10.0])
@pytest.mark.parametrize("join", [True, False])
def test_notched_qs_is_one_wave(notch, join):
    # two negative lobes around a notch that is no positive wave (below min_amp): one wave, named qs_as
    x = np.interp(np.arange(60), [0, 10, 20, 30, 40, 50, 59], [0, 0, -500, notch, -400, 0, 0])
    w = ecg_qrs_wave_labels(x, FS, 10, 50, min_amp=20.0, min_dur_ms=6.0, qs_as="QS", join=join)
    assert list(w["names"]) == ["QS"]


# ---- ecg_svd_features (02-05)

def test_svd_features_unit_is_percent():
    x = _beats(5000, np.arange(400, 4700, 400)) + 5 * _signal(5000)
    vec, info = ecg_svd_features(x, np.arange(400, 4700, 400), 3)
    assert info["units"] == ["%"] * 3
    assert info["description"] == [f"Normalized SVD value {k} (%)" for k in (1, 2, 3)]
    assert vec[0] > 50 and np.all(vec <= 100)   # percent


# ---- preprocess_ecg_leads_for_leadwise_features, preprocess_for_ecg_angle_features (02-57)

def test_preprocessing_checks_the_nyquist_frequency():
    x = np.vstack([_signal(1000), _signal(1000, 1.0)])
    # the defaults of extract_ecg_features on a 100 Hz and a 150 Hz record
    with pytest.raises(ValueError, match="f_notch = 60 Hz must be below the Nyquist frequency fs/2 = 50 Hz"):
        preprocess_ecg_leads_for_leadwise_features(x, 100, 60, 40, 0.1, 100, 0.3, 0.15)
    with pytest.raises(ValueError, match="high_pass_fre = 100 Hz must be below the Nyquist frequency fs/2 = 75 Hz"):
        preprocess_ecg_leads_for_leadwise_features(x, 150, 60, 40, 0.1, 100, 0.3, 0.15)
    with pytest.raises(ValueError, match="high_pass_fre = 60 Hz must be below"):
        preprocess_for_ecg_angle_features(x, 100, 0.5, 60, 0.3, 0.15)
    # settings below fs/2 run, without a warning
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        y = preprocess_ecg_leads_for_leadwise_features(x, 150, 60, 40, 0.1, 40, 0.3, 0.15)
        z = preprocess_for_ecg_angle_features(x, 100, 0.5, 40, 0.3, 0.15)
    assert y.shape == z.shape == x.shape and np.all(np.isfinite(y)) and np.all(np.isfinite(z))


# ---- qrst_cancel_template (03-01)

def test_uncancelled_beat_is_masked():
    n = 5000
    pos = np.arange(400, 5000, 500)             # the last R peak at 4900, 100 samples before the record end
    x = np.vstack([_beats(n, pos), _beats(n, pos)])
    lab = np.zeros(10, int)
    lab[-1] = 1                                  # alone in its cluster: no member window inside the record
    res, mask, win = qrst_cancel_template(x, FS, pos, lab)
    assert win[-1] == (4900, 4900)               # not canceled
    assert np.abs(res[:, 4880:4920]).max() > 900  # its QRS is still in the residual
    # default QRS interval 50 ms before - 10 ms guard to 60 ms after + 20 ms: samples 4870 .. 4939
    assert mask[4870:4940].all() and not mask[4869] and not mask[4940]
    assert mask[4390:4410].all()                 # a canceled beat, as before
    # a beat at the record start, alone in its cluster: masked from sample 0
    pos2 = np.r_[5, np.arange(400, 4600, 500)]
    x2 = np.vstack([_beats(n, pos2[1:]), _beats(n, pos2[1:])])
    x2[:, :15] += 1000 * np.hanning(20)[5:]
    lab2 = np.zeros(pos2.size, int)
    lab2[0] = 1
    res2, mask2, win2 = qrst_cancel_template(x2, FS, pos2, lab2)
    assert win2[0] == (5, 5) and mask2[:45].all() and not mask2[45]
    # a beat whose own window is shorter than 4 samples (the next beat's P onset 2 samples after its start)
    pos3 = np.arange(400, 4000, 500)
    x3 = np.vstack([_beats(n, pos3), _beats(n, pos3)])
    nxp = [None] * pos3.size
    nxp[2] = int(pos3[2] - 30 + 3)               # window start = R - 25 - 5 samples
    res3, mask3, win3 = qrst_cancel_template(x3, FS, pos3, next_p_onsets=nxp)
    assert win3[2] == (1400, 1400) and mask3[1370:1440].all()
    assert np.abs(res3[:, 1380:1420]).max() > 900


# ---- atrial_rhythm_march (03-02)

def _within_seconds(seconds, fn, *args, **kw):
    # fn(*args, **kw), failing instead of hanging when it does not return within `seconds`
    if not hasattr(signal, "SIGALRM"):
        return fn(*args, **kw)

    def _stop(*_):
        raise TimeoutError(f"no return within {seconds} s")

    old = signal.signal(signal.SIGALRM, _stop)
    signal.setitimer(signal.ITIMER_REAL, seconds)
    try:
        return fn(*args, **kw)
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0)
        signal.signal(signal.SIGALRM, old)


def test_march_ends_with_a_tolerance_at_or_above_the_cycle():
    calls = [
        (np.arange(100, 4000, 400), dict(tol_pct=100.0)),
        ([100, 250, 400, 550, 700, 850, 1000], dict(tol_min_ms=320.0)),
        (np.arange(100, 400, 15), dict(pp_range_ms=(30.0, 2000.0))),
    ]
    for times, kw in calls:
        out = _within_seconds(20, atrial_rhythm_march, times, FS, 5000, **kw)
        assert isinstance(out["accepted"], bool) and out["grid"].size >= 2
        assert np.all(np.diff(out["grid"]) > 0)      # every step advanced
    # a tolerance below the cycle: the result of v5.0.0 (the docstring example)
    p = np.arange(200, 4800, 400)
    hidden = np.zeros(5000, bool)
    hidden[p[5] - 50:p[5] + 50] = True
    out = atrial_rhythm_march(np.delete(p, 5), FS, 5000, hidden=hidden)
    assert out["accepted"] and out["cycle_ms"] == 800.0 and out["excused"] == 1 and out["hits"] == 11


# ---- atrial_peak_detect (03-03)

def test_atrial_peaks_of_a_column_residual():
    # P-like waves (60 uV, 80 ms) every 0.8 s on a small broadband background (uV)
    k = np.arange(5000)
    r1 = _signal(5000) + sum(60 * np.exp(-0.5 * ((k - c) / 10.0) ** 2) for c in range(300, 4800, 400))
    peaks, info = atrial_peak_detect(r1, FS)
    peaks_c, info_c = atrial_peak_detect(r1[:, None], FS)
    assert peaks.size == 12 and np.array_equal(peaks_c, peaks)
    assert np.array_equal(info_c["onset"], info["onset"]) and info_c["filtered"].shape == (1, 5000)
    # a one-channel P template given as a column
    tpl = r1[270:331]
    _, it = atrial_peak_detect(r1, FS, p_template=tpl, template_points=(5, 30, 55))
    _, ic = atrial_peak_detect(r1[:, None], FS, p_template=tpl[:, None], template_points=(5, 30, 55))
    assert np.array_equal(ic["corr"], it["corr"]) and np.all(it["corr"] > 0.9)


# ---- atrial_activity_12lead (03-04, 03-05) and the DEFAULTS path of its help (ecg-diagnosis review F7)

@pytest.fixture(scope="module")
def ecg_0006():
    x, fs = inputs("ecg_0006")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return x, fs, ecg_delineate_12lead(x, fs, LEADS)


def test_selection_reasons_belong_to_the_candidates(ecg_0006):
    _, fs, d = ecg_0006
    a = atrial_activity_12lead(d, fs)
    assert a["atrial_activity"] == "discrete_p" and len(a["selection"]) == a["candidates"]["onset"].size
    # Beat 4 made non-dominant, its own P onset 150 ms early, where no candidate lies: the selection adds it
    # (select_corr_min = -1 accepts any correlation there)
    d2 = copy.deepcopy(d)
    d2["dominant"] = np.array(d2["dominant"], dtype=bool)
    d2["dominant"][4] = False
    own = d2["named_points"]["beats"][4]["p_onset"] - 0.150 * fs
    d2["named_points"]["beats"][4]["p_onset"] = own
    b = atrial_activity_12lead(d2, fs, select_corr_min=-1.0)
    cand = b["candidates"]
    assert len(b["selection"]) == cand["onset"].size == cand["corr"].size == cand["from_beat"].size
    i = int(np.flatnonzero(cand["onset"] == mround(own))[0])
    assert b["selection"][i] == "beat" and cand["from_beat"][i]
    assert np.all(np.diff(cand["onset"]) > 0)
    # without a selection the candidates are the merged events and there are no reasons
    c = atrial_activity_12lead(d2, fs, select_p=False)
    assert c["selection"] is None and mround(own) not in c["candidates"]["onset"]


def test_one_beat_record_has_no_p_wave_class(ecg_0006):
    x, fs, d = ecg_0006
    r = d["r_peaks"][1]
    seg = x[:, mround(r - 0.35 * fs):mround(r + 0.5 * fs)]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        d1 = ecg_delineate_12lead(seg, fs, LEADS)
    assert d1["r_peaks"].size == 1
    a = atrial_activity_12lead(d1, fs)
    assert not a["examined"] and a["P_waves"] is None and a["edge_beat_p_unobserved"] is None
    assert a["selection"] is None and a["candidates"]["onset"].size == 0


def test_p_wave_notches_defaults_are_imported_from_the_module():
    # the form written in the help of atrial_activity_12lead (p_notch_params): the package attribute is the function
    import oset.ecg.morphology as morphology
    from oset.ecg.morphology.p_wave_notches import DEFAULTS

    assert isinstance(DEFAULTS, dict) and DEFAULTS
    assert callable(morphology.p_wave_notches) and not hasattr(morphology.p_wave_notches, "DEFAULTS")
