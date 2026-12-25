"""Unit tests of oset.ecg.delineation.ecg_delineate_wavedet and of the wavedet port of ecg-kit that it calls
(package oset_wavedet, third_party/wavedet/, optional extra wavedet) on synthetic records, ported from
the ecg-diagnosis project (tests/delineate/test_wavedet.py; the LUDB comparison with MATLAB stays there). Skipped
when oset_wavedet is not installed (the error raised then is tested in test_optional_deps.py).

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

import numpy as np
import pytest

from oset.ecg.delineation.ecg_delineate_wavedet import ecg_delineate_wavedet

pytest.importorskip("oset_wavedet", reason='the wavedet port is optional: pip install ./third_party/wavedet/python')

from oset_wavedet._filters import (
    _prototype_250,
    qs_mat_filters,
    qs_wt,
    wavelet_filters,
    wavt5,
)
from oset_wavedet._lead import wt_excerpt
from oset_wavedet._mat import searchoff, searchon, zerocros
from oset_wavedet._slr import slr
from oset_wavedet.ecg_delineate_wavedet import DEFAULTS

FS = 500


FS_LIST = [250, 360, 500]


OTHER_RATES = [(128, "mat"), (300, "general"), (1000, "qspfilt5")]


FIRST_R_S = 0.5


END_MARGIN_S = 0.6


QRS_WIDTH_S = 0.06


QRS_AMP_UV = 1000.0


P_AT_S = -0.17


P_WIDTH_S = 0.10


P_AMP_UV = 120.0


T_AT_S = 0.30


T_WIDTH_S = 0.20


T_AMP_UV = 250.0


PROTO_250_SIZES = [2, 6, 14, 30, 62]


QSPFILT5_500_SIZES = [5, 13, 29, 61, 125]


QSPFILT5_360_SIZES = [5, 11, 21, 45, 91]


QSPFILT5_1000_SIZES = [11, 27, 59, 123, 251]


QSPFILT5_200_SIZES = [2, 5, 11, 25, 50]


Q1_250 = [2, -2]


Q2_250 = [0.25, 0.75, 0.5, -0.5, -0.75, -0.25]


N_MARKS = 10


ROW_QRSON, ROW_R, ROW_QRSOFF, ROW_TON, ROW_T = 3, 4, 5, 6, 7


ROW_QRSON, ROW_R, ROW_QRSOFF, ROW_TON, ROW_T = 3, 4, 5, 6, 7


ROW_QRSON, ROW_R, ROW_QRSOFF, ROW_TON, ROW_T = 3, 4, 5, 6, 7


ROW_QRSON, ROW_R, ROW_QRSOFF, ROW_TON, ROW_T = 3, 4, 5, 6, 7


ROW_QRSON, ROW_R, ROW_QRSOFF, ROW_TON, ROW_T = 3, 4, 5, 6, 7


def _hann(n, c, w, a):
    t = (n - c) / w
    return np.where(np.abs(t) < 0.5, a * 0.5 * (1 + np.cos(2 * np.pi * t)), 0.0)


def _synthetic(fs, dur=10.0, rr=0.8, p_wave=True, t_wave=True):
    """Beats with compact-support (Hann) waves: QRS [-30, 30] ms, P [-220, -120] ms, T [200, 400] ms around R.
    `dur`: record length (s); `rr`: RR interval (s)."""
    n = np.arange(int(dur * fs))
    x = np.zeros(n.size)
    r = np.arange(int(FIRST_R_S * fs), n.size - int(END_MARGIN_S * fs), int(rr * fs))
    for k in r:
        x += _hann(n, k, QRS_WIDTH_S * fs, QRS_AMP_UV)
        if p_wave:
            x += _hann(n, k + P_AT_S * fs, P_WIDTH_S * fs, P_AMP_UV)
        if t_wave:
            x += _hann(n, k + T_AT_S * fs, T_WIDTH_S * fs, T_AMP_UV)
    truth = {"Pon": -0.22, "P": -0.17, "Poff": -0.12, "QRSon": -0.03, "QRSoff": 0.03, "Ton": 0.20, "T": 0.30, "Toff": 0.40}
    return x, r, truth


def test_prototype_filters_250hz():
    # qspfilt5.m: Q1 = G(w) = 2[1 -1], Q2 = H(w)G(2w) with h = [1 3 3 1]/8
    q = _prototype_250()
    assert np.allclose(q[0], Q1_250)
    assert np.allclose(q[1], Q2_250)
    assert [v.size for v in q] == PROTO_250_SIZES
    for v in q:  # differentiators: zero DC gain, antisymmetric
        assert abs(v.sum()) < 1e-12
        assert np.allclose(v, -v[::-1])


def test_filters_equal_matlab_qspfilt5():
    # values printed by MATLAB R2024b: [q1,q2,q3,q4,q5] = qspfilt5(fs) (interp, Signal Processing Toolbox)
    fs360, fs1000, fs200 = 360, 1000, 200   # Hz, the other rates checked
    q500 = wavelet_filters(FS)
    assert [v.size for v in q500] == QSPFILT5_500_SIZES
    q360 = wavelet_filters(fs360)
    assert [v.size for v in q360] == QSPFILT5_360_SIZES
    assert [v.size for v in wavelet_filters(fs1000)] == QSPFILT5_1000_SIZES
    assert [v.size for v in wavelet_filters(fs200)] == QSPFILT5_200_SIZES
    # interp keeps the original samples: the even taps of q2 at 500 Hz are those of q2 at 250 Hz
    assert np.allclose(q500[1][1::2], _prototype_250()[1], atol=1e-12)


def test_wt_of_ramp_and_alignment():
    n_ramp = 400                    # samples, ramp length
    fs250 = 250                     # Hz, the prototype's rate
    transient = 100                 # samples, the filter transient skipped
    n_q2 = 6                        # taps of the 250 Hz q2
    dur_s, peak_s, sd_s = 4, 2, 0.02   # s, the Gaussian test record: length, peak, SD
    n_scales = 5                    # count, wavelet scales (rows 1..4 checked)
    lobe_s = 0.1                    # s, search past the peak for the positive lobe
    neg_lobe_s = 0.2                # s, search for the negative lobe
    # the WT is a smoothed derivative: for a ramp of slope 1/sample, scale 1 (q1 = 2[1 -1]) gives 2 after the transient
    x = np.arange(n_ramp, dtype=float)
    wt = wavt5(x, wavelet_filters(fs250))
    assert np.allclose(wt[transient:, 0], 2.0)
    assert np.allclose(wt[transient:, 1], np.sum(-np.arange(n_q2) * _prototype_250()[1]))
    # delay compensation (wavedet_3D.m:1230-1235): the WT of a Gaussian changes sign at its peak at every scale
    for fs in FS_LIST:
        n = np.arange(int(dur_s * fs))
        c = int(peak_s * fs)
        g = np.exp(-0.5 * ((n - c) / (sd_s * fs)) ** 2)  # G12: the Gaussian exponent -x²/2
        w, l5, _d5 = wt_excerpt(g, fs, "qspfilt5")
        for s in range(1, n_scales):
            col = w[:, s]
            j = int(np.argmax(col[: c - l5 + 1 + int(lobe_s * fs)]))  # positive lobe before the peak
            k = j + int(np.argmin(col[j:j + int(neg_lobe_s * fs)]))   # negative lobe after it
            zc = j + zerocros(col[j:k + 1]) - 1                     # 0-based row of the crossing
            assert abs((zc + l5 - 1) - c) <= 1


def test_qs_wt_cached_bank_delay():
    n = 2000                        # samples, record length
    at = 1000                       # sample, the unit impulse
    fs_mat = 128                    # Hz, the rate of the cached bank
    scale = 3                       # column of the scale checked (scale 4)
    search = (980, 1020)            # samples, where the centre is looked for
    tail = 60                       # samples, the symmetry window
    # the cached ecg-kit banks (qs_wt.m) come out one sample early; fix_qs_wt_delay re-centres them
    x = np.zeros(n)
    x[at] = 1.0
    filt = qs_mat_filters(fs_mat)

    def centre(w):
        h = w[:, scale]
        return min(range(*search), key=lambda c: np.sum((h[c + 1:c + tail] + h[c - 1:c - tail:-1]) ** 2) + h[c] ** 2)

    assert centre(qs_wt(x, filt)) == at - 1
    assert centre(qs_wt(x, filt, fix_delay=True)) == at


def test_helpers():
    crossing_at = 2                 # 1-based index zerocros returns for both crossings below
    peak_at = 100                   # sample, the peak
    k = 4.0                         # unitless, the threshold is max / K
    onset, offset = 98, 102         # samples, the first sample below max/K before and after the peak
    crossing = np.array([3.0, 1.0, -2.0])   # a.u., a signal that crosses zero
    crossing2 = np.array([3.0, -1.0])       # a.u., another
    no_crossing = np.array([1.0, 2.0])      # a.u., no crossing
    assert zerocros(crossing) == crossing_at
    assert zerocros(crossing2) == crossing_at
    assert zerocros(no_crossing) is None
    # searchon: first sample below max/K before the peak (sig ends at the peak)
    sig = np.array([0.0, 0.5, 2.0, 6.0, 10.0])
    assert searchon(peak_at, sig, k) == onset
    assert searchoff(peak_at, sig[::-1].copy(), k) == offset


@pytest.mark.parametrize('fs', FS_LIST)
def test_synthetic_beat_bounds(fs):
    t_upright, p_upright = 2, 1     # G12: wavedet's Ttipo and Ptipo codes of an upright wave
    x, r, truth = _synthetic(fs)
    out = ecg_delineate_wavedet(x, fs, r)
    assert out["filter_bank"] == "qspfilt5"
    tol_ms = {"Pon": 10, "P": 5, "Poff": 15, "QRSon": 10, "QRSoff": 10, "Ton": 5, "T": 5, "Toff": 12}
    for k, t in truth.items():
        e_ms = 1000 * ((out[k] - r) / fs - t)
        assert np.all(np.isfinite(e_ms)), k
        assert np.max(np.abs(e_ms)) <= tol_ms[k], (k, e_ms)
    pl = out["per_lead"][0]
    assert np.all(pl["Ttipo"] == t_upright) or np.all(pl["Ttipo"] == 0)  # upright T
    assert np.all(pl["Ptipo"] == p_upright)                      # upright P
    assert np.all(pl["R"] == r)


@pytest.mark.parametrize('fs,bank', OTHER_RATES)
def test_other_sampling_rates(fs, bank):
    tol_ms = 20                     # ms, accepted error of QRS onset, QRS offset and T peak
    x, r, truth = _synthetic(fs)
    out = ecg_delineate_wavedet(x, fs, r)
    assert out["filter_bank"] == bank
    for k in ("QRSon", "QRSoff", "T"):
        e_ms = 1000 * ((out[k] - r) / fs - truth[k])
        assert np.nanmax(np.abs(e_ms)) <= tol_ms, (k, e_ms)


def test_absent_waves_are_nan():
    x, r, _ = _synthetic(FS, p_wave=False, t_wave=False)
    out = ecg_delineate_wavedet(x, FS, r)
    for k in ("Pon", "P", "Poff", "Ton", "T", "Toff"):
        assert np.all(np.isnan(out[k])), k
    assert np.all(np.isfinite(out["QRSon"])) and np.all(np.isfinite(out["QRSoff"]))


def test_bradycardia_t_window():
    t_tol_s = 0.005                 # s, accepted T-peak error with the fix
    t_miss_s = 0.1                  # s, the T peak missed without it
    # twavef.m:126 replaces an initial RR of 1.6 s by 0.5 s: the T window ends 0.3 s after R and T is missed
    x, r, truth = _synthetic(FS, dur=20, rr=1.6)
    fixed = ecg_delineate_wavedet(x, FS, r)
    orig = ecg_delineate_wavedet(x, FS, r, params={"fix_rrant_clamp": False})
    assert np.all(np.abs((fixed["T"] - r) / FS - truth["T"]) <= t_tol_s)
    assert np.all(np.abs((orig["T"] - r) / FS - truth["T"]) > t_miss_s)


def test_faithful_switches_every_fix_off():
    x, r, _ = _synthetic(FS)
    p = ecg_delineate_wavedet(x, FS, r, params={"faithful": True})["params"]
    flags = [k for k in DEFAULTS if k.startswith("fix_")] + ["pad_edges", "multilead_order_rules"]
    assert all(DEFAULTS[k] is True for k in flags)
    assert all(p[k] is False for k in flags)


def test_flat_lead_gives_nan():
    x, r, _ = _synthetic(FS)
    data = np.vstack([x, np.zeros_like(x)])
    out = ecg_delineate_wavedet(data, FS, r)
    assert np.all(np.isnan(out["per_lead"][1]["QRSon"]))
    old = ecg_delineate_wavedet(data, FS, r, params={"fix_flat_beat": False})
    assert np.all(old["per_lead"][1]["QRSon"] == r - 2)


def test_edge_beats():
    first_r = 40                    # samples, the first R from the start (80 ms)
    x, r, _ = _synthetic(FS)
    x = x[r[0] - first_r:]
    r = r - (r[0] - first_r)        # first R at 40 samples (80 ms) from the start
    fixed = ecg_delineate_wavedet(x, FS, r)
    faithful = ecg_delineate_wavedet(x, FS, r, params={"faithful": True})
    assert np.isfinite(fixed["QRSon"][0]) and np.isfinite(fixed["T"][0])
    assert np.isnan(faithful["QRSon"][0]) and np.isnan(faithful["T"][0])  # wavedet_3D.m:1455 skips it
    assert np.isnan(fixed["P"][0])  # its P wave is not in the record
    assert fixed["QRSon"][1] == faithful["QRSon"][1]


def test_output_format_and_order():
    gain_low, gain_high = 0.8, 1.2  # unitless, gains of the second and third leads
    unused_lead = 3                 # index, the lead left out of the multilead rules
    x, r, _ = _synthetic(FS)
    data = np.vstack([x, gain_low * x, gain_high * x, -x])
    out = ecg_delineate_wavedet(data, FS, r, leads=[0, 1, 2])
    assert out["multilead_mode"] == "SLR"
    assert out["per_lead"][unused_lead] is None
    for k in ("Pon", "P", "Poff", "QRSon", "R", "QRSoff", "Ton", "T", "Toff"):
        assert out[k].shape == r.shape
    seq = np.vstack([out[k] for k in ("Pon", "P", "Poff", "QRSon", "R", "QRSoff", "Ton", "T", "Toff")])
    assert np.all(np.diff(seq, axis=0) > 0)
    assert np.all(out["R"] == r)
    one = ecg_delineate_wavedet(x, FS, r)
    assert one["multilead_mode"] == "lead 0" and len(one["per_lead"]) == 1


MARK_RR = 400


MARK_FIRST_R = 1000


MARK_T_AFTER_TON = 60


FS_SLR = 500.0


def _marks(nb, nl, qrson, qrsoff, ton=None):
    """Mark matrices of `nb` beats (count) and `nl` leads (count); `qrson`, `qrsoff`, `ton`: per-lead offsets from R
    (samples)."""
    m = np.full((nb, N_MARKS, nl), np.nan)
    m[:, ROW_R, :] = (np.arange(nb) * MARK_RR + MARK_FIRST_R)[:, None]
    m[:, ROW_QRSON, :] = m[:, ROW_R, :] + np.asarray(qrson)[None, :]
    m[:, ROW_QRSOFF, :] = m[:, ROW_R, :] + np.asarray(qrsoff)[None, :]
    if ton is not None:
        m[:, ROW_TON, :] = m[:, ROW_R, :] + np.asarray(ton)[None, :]
        m[:, ROW_T, :] = m[:, ROW_TON, :] + MARK_T_AFTER_TON
    return m


def test_slr_rejects_outlier_lead():
    n_beats, n_leads = 3, 6         # count, beats and leads
    qrson = [-50, -20, -19, -18, -17, -16]   # samples from R, one lead 30 samples early
    qrsoff = [20, 21, 22, 23, 24, 60]        # samples from R, one lead late
    want_on, want_off = -20, 24     # samples from R, the confirmed onset and end
    qrs_off = 20                    # samples from R, the QRS end of the two-lead mark
    # QRS onsets (relative to R) in 6 leads; one lead is 30 samples early: at 500 Hz delta(QRSon) = 12 ms = 6 samples
    m = _marks(n_beats, n_leads, qrson=qrson, qrsoff=qrsoff)
    p = dict(DEFAULTS)
    out, kept = slr(m, FS_SLR, p)
    assert np.all(kept)
    assert np.all(out[:, ROW_QRSON] - out[:, ROW_R] == want_on)    # earliest onset with k = 2 other leads within
    assert np.all(out[:, ROW_QRSOFF] - out[:, ROW_R] == want_off)  # 6 samples; latest end confirmed by 2 leads
    #                                                                 within 10 ms = 5 samples
    # a mark found in k leads or fewer is not confirmed
    m2 = _marks(1, n_leads, qrson=[-20, -19, np.nan, np.nan, np.nan, np.nan], qrsoff=[qrs_off] * n_leads)
    assert np.isnan(slr(m2, FS_SLR, p)[0][0, ROW_QRSON])


def test_slr_ton_fix():
    n_beats, n_leads = 2, 4         # count, beats and leads
    qrs_on, qrs_off = -20, 20       # samples from R
    ton = [100, 101, 102, 103]      # samples from R, the per-lead T onsets
    want_ton = 100                  # samples from R, the multilead T onset
    m = _marks(n_beats, n_leads, qrson=[qrs_on] * n_leads, qrsoff=[qrs_off] * n_leads, ton=ton)
    fixed, _ = slr(m, FS_SLR, dict(DEFAULTS))
    orig, _ = slr(m, FS_SLR, dict(DEFAULTS, fix_slr_ton=False))
    assert np.all(fixed[:, ROW_TON] - fixed[:, ROW_R] == want_ton)
    assert np.all(np.isnan(orig[:, ROW_TON]))


def test_slr_refractory_beats_dropped():
    n_beats, n_leads = 3, 4         # count, beats and leads
    qrs_on, qrs_off = -20, 20       # samples from R
    too_close = 50                  # samples, 100 ms after the previous beat (< 275 ms)
    m = _marks(n_beats, n_leads, qrson=[qrs_on] * n_leads, qrsoff=[qrs_off] * n_leads)
    m[2, :, :] = m[1, :, :] + too_close  # 100 ms after the previous beat (< 275 ms)
    out, kept = slr(m, FS_SLR, dict(DEFAULTS))
    assert kept.tolist() == [True, True, False] and np.all(np.isnan(out[2]))


def test_input_validation():
    x, r, _ = _synthetic(FS)
    with pytest.raises(ValueError):
        ecg_delineate_wavedet(x, FS, None)
    with pytest.raises(ValueError):
        ecg_delineate_wavedet(x, FS, r[::-1])
    with pytest.raises(ValueError):
        ecg_delineate_wavedet(x, FS, np.r_[r, x.size])
    with pytest.raises(ValueError):
        ecg_delineate_wavedet(x, FS, r + 0.5)
    with pytest.raises(ValueError):
        ecg_delineate_wavedet(x, 0, r)
    with pytest.raises(ValueError):
        ecg_delineate_wavedet(np.r_[x[:-1], np.nan], FS, r)
    with pytest.raises(ValueError):
        ecg_delineate_wavedet(x, FS, r, params={"no_such_param": 1})
    with pytest.raises(ValueError):
        ecg_delineate_wavedet(x, FS, r, leads=[1])
    out = ecg_delineate_wavedet(x, FS, [])
    assert out["QRSon"].size == 0
