"""Unit tests of oset.ecg.rhythm, oset.generic.statistics.masked_lag_correlation and
oset.ecg.features.t_wave_alternans_index on synthetic records, ported from the ecg-diagnosis project
(tests/delineate/test_rhythm.py).

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.ecg.features.t_wave_alternans_index import t_wave_alternans_index
from oset.ecg.rhythm.atrial_activity_spectrum import atrial_activity_spectrum
from oset.ecg.rhythm.atrial_event_select import atrial_event_select
from oset.ecg.rhythm.atrial_peak_detect import atrial_peak_detect
from oset.ecg.rhythm.atrial_rhythm_march import atrial_rhythm_march
from oset.ecg.rhythm.av_conduction_pattern import av_conduction_pattern
from oset.ecg.rhythm.qrst_cancel_template import qrst_cancel_template
from oset.generic.statistics.masked_lag_correlation import masked_lag_correlation

FS = 500.0


LEADS = ("I", "II", "III", "aVR", "aVL", "aVF", "V1", "V2", "V3", "V4", "V5", "V6")


DUR_S = 10


P_PEAK_DELAY_MS = 50


P_SD_MS = 18


QRS_PEAK_DELAY_MS = 40


QRS_SD_MS = 10


QRS_AMP_UV = 1200


T_PEAK_DELAY_MS = 300


T_SD_MS = 45


T_AMP_UV = 250


WIDE_QRS_PEAK_DELAY_MS = 80


WIDE_QRS_SD_MS = 30


WIDE_QRS_AMP_UV = 1300


WIDE_T_PEAK_DELAY_MS = 340


WIDE_T_SD_MS = 60


WIDE_T_AMP_UV = 300


F_WAVE_FILTER_ORDER = 4


F_WAVE_BAND_HZ = [4.0, 9.0]


PR_MS = 160.0


def _g(t, mu, sd, a):
    return a * np.exp(-0.5 * ((t - mu) / sd) ** 2)


def synth(qrs_ms, p_ms, n_s=10.0, wide=(), seed=0, noise_uV=4.0, f_waves_uV=0.0, p_amp=120.0):
    """12-lead record (µV): QRS complexes at `qrs_ms` (onsets, ms), P waves (onsets) at `p_ms`, indices in `wide` are
    wide (160 ms, ventricular-like) complexes; `f_waves_uV`: fibrillatory activity (band-limited noise, 4-9 Hz).
    `n_s`: length (s); `seed`: of the noise generator; `noise_uV`: SD of the white noise (µV); `p_amp`: P-wave
    amplitude (µV, lead gain 1)."""
    rng = np.random.default_rng(seed)
    n = int(n_s * FS)
    t = np.arange(n) / FS * 1000.0
    gains = {"I": 0.9, "II": 1.0, "V1": -0.6, "V2": -0.3, "V3": 0.4, "V4": 0.9, "V5": 1.0, "V6": 0.8}
    pg = {"I": 0.5, "II": 1.0, "V1": 0.6, "V2": 0.5, "V3": 0.4, "V4": 0.4, "V5": 0.3, "V6": 0.3}
    fw = np.zeros(n)
    if f_waves_uV:
        from scipy.signal import butter, sosfiltfilt
        fw = sosfiltfilt(butter(F_WAVE_FILTER_ORDER, F_WAVE_BAND_HZ, btype="bandpass", fs=FS, output="sos"),
                         rng.normal(0, 1, n))
        fw *= f_waves_uV / np.std(fw)
    x = {}
    for lead, g in gains.items():
        s = np.zeros(n)
        for p in p_ms:
            s += _g(t, p + P_PEAK_DELAY_MS, P_SD_MS, p_amp * pg[lead])
        for k, q in enumerate(qrs_ms):
            if k in wide:
                s += -np.sign(g) * _g(t, q + WIDE_QRS_PEAK_DELAY_MS, WIDE_QRS_SD_MS, WIDE_QRS_AMP_UV) \
                    + np.sign(g) * _g(t, q + WIDE_T_PEAK_DELAY_MS, WIDE_T_SD_MS, WIDE_T_AMP_UV)
            else:
                s += g * _g(t, q + QRS_PEAK_DELAY_MS, QRS_SD_MS, QRS_AMP_UV) \
                    + np.sign(g) * _g(t, q + T_PEAK_DELAY_MS, T_SD_MS, T_AMP_UV)
        x[lead] = s + fw * pg[lead] + rng.normal(0, noise_uV, n)
    x["III"] = x["II"] - x["I"]
    x["aVR"] = -(x["I"] + x["II"]) / 2
    x["aVL"] = x["I"] - x["II"] / 2
    x["aVF"] = x["II"] - x["I"] / 2
    return np.vstack([x[l] for l in LEADS])


def test_qrst_cancel_template_leaves_p_waves():
    first_ms, last_ms, rr_ms = 300.0, 9400.0, 800.0   # ms, QRS onsets every 800 ms
    qrs_samples = 50                # samples, QRS onset to offset (100 ms)
    qt_samples = 200                # samples, QRS onset to T offset (400 ms)
    st_t_from, st_t_to = 40, 180    # samples, the ST-T window after QRS onset
    residual_max_uv = 80.0          # µV, largest QRS-T residual left outside the mask
    p_min_uv = 80.0                 # µV, median P amplitude left by the cancellation
    p_peak_lead_ms = 110            # ms, the P peak before QRS onset (PR 160 - 50)
    q = np.arange(first_ms, last_ms, rr_ms)
    sig = synth(q, q - PR_MS)
    r = np.round((q + QRS_PEAK_DELAY_MS) * FS / 1000).astype(int)
    on = np.round(q * FS / 1000).astype(int)
    off = on + qrs_samples
    toff = on + qt_samples
    res, mask, _win = qrst_cancel_template(sig[[1]], FS, r, None, on, off, toff)
    assert mask.sum() > 0
    # the QRS-T is gone outside the mask (residual small against the 1200 µV QRS), the P waves stay
    t_seg = np.concatenate([np.arange(o + st_t_from, o + st_t_to) for o in on])
    assert np.max(np.abs(res[0, t_seg])) < residual_max_uv
    p_pk = np.round((q - p_peak_lead_ms) * FS / 1000).astype(int)
    assert np.median(res[0, p_pk]) > p_min_uv


def test_atrial_peak_detect_finds_independent_p_waves():
    first_ms, last_ms, pp_ms = 200.0, 9600.0, 700.0   # ms, P onsets every 700 ms
    n_leads = 3                     # count, leads of the atrial signal
    p_amp_uv = 100.0                # µV, P-wave amplitude
    noise_uv = 3.0                  # µV, SD of the white noise
    seed = 1                        # noise generator seed
    edge = 60                       # samples, peaks closer to the edges are not expected
    tol_samples = 10                # samples, accepted peak error (20 ms)
    n = int(DUR_S * FS)
    t = np.arange(n) / FS * 1000.0
    p_on = np.arange(first_ms, last_ms, pp_ms)
    x = np.zeros((n_leads, n))
    for p in p_on:
        x += _g(t, p + P_PEAK_DELAY_MS, P_SD_MS, p_amp_uv)[None, :]
    x += np.random.default_rng(seed).normal(0, noise_uv, x.shape)
    peaks, info = atrial_peak_detect(x, FS)
    want = np.round((p_on + P_PEAK_DELAY_MS) * FS / 1000).astype(int)
    want = want[(want > edge) & (want < n - edge)]
    assert peaks.size == want.size
    assert np.max(np.abs(peaks - want)) <= tol_samples
    assert np.all(info["onset"] < peaks)


def test_atrial_activity_spectrum_regular_vs_irregular():
    flutter_hz = 5.0                # Hz, a flutter wave rate (300 per minute)
    df_tol_hz = 0.1                 # Hz, accepted error of the dominant frequency
    oi_regular_min = 0.9            # unitless, organisation index of a regular atrial activity
    n = int(DUR_S * FS)
    t = np.arange(n) / FS
    flutter = np.vstack([np.sin(2 * np.pi * flutter_hz * t), 0.5 * np.sin(2 * np.pi * flutter_hz * t + 1)])
    df, oi, _ = atrial_activity_spectrum(flutter, FS)
    assert abs(df[0] - flutter_hz) < df_tol_hz and oi[0] > oi_regular_min
    noise = np.random.default_rng(0).normal(0, 1, (1, n))
    _, oi2, _ = atrial_activity_spectrum(noise, FS)
    assert oi2[0] < 0.5


def _ms(v):
    return np.asarray(v, float) * FS / 1000.0


def test_av_conduction_one_to_one_and_ratio_2_1():
    first_ms, last_ms = 400.0, 9600.0  # ms, the span of the QRS onsets
    rr_ms = 800.0                   # ms, RR of the 1:1 rhythm
    rr2_ms = 1200.0                 # ms, RR of the 2:1 rhythm
    blocked_p_lead_ms = 760         # ms, the blocked P before each QRS onset (2:1, PP 600 ms)
    pr_ms = 160                     # ms, P onset to QRS onset
    q = np.arange(first_ms, last_ms, rr_ms)
    out = av_conduction_pattern(_ms(q - pr_ms), _ms(q), FS)
    assert out["pattern"] == "one_to_one" and out["ratio"] == "1:1" and out["dissociation"] is False
    q2 = np.arange(first_ms, last_ms, rr2_ms)
    p2 = np.sort(np.concatenate([q2 - pr_ms, q2 - blocked_p_lead_ms]))
    out2 = av_conduction_pattern(_ms(p2), _ms(q2), FS)
    assert out2["ratio"] == "2:1" and out2["pattern"] == "other"


def test_av_conduction_mobitz_I_and_II():
    start_ms = 200.0                # ms, the first P onset
    pp_ms = 800.0                   # ms, the atrial cycle
    n_cycles = 3                    # count, Wenckebach cycles
    wenckebach_pr_ms = (160.0, 240.0, 320.0, None)  # ms, the PR of each P of a 4:3 cycle (None: blocked)
    n_p = 12                        # count, P waves of the Mobitz II record
    block_every = 4                 # count, every 4th P is blocked
    blocked_at = 3                  # index within the group of 4 that is blocked
    mobitz2_pr_ms = 180.0           # ms, the constant PR
    # Wenckebach 4:3, PP 800 ms, PR 160, 240, 320 then a blocked P
    p, q = [], []
    t = start_ms
    for cyc in range(n_cycles):
        for k, pr in enumerate(wenckebach_pr_ms):
            p.append(t)
            if pr is not None:
                q.append(t + pr)
            t += pp_ms
    out = av_conduction_pattern(_ms(p), _ms(q), FS)
    assert out["pattern"] == "mobitz_I" and out["pr_before_drop"] == "increasing"
    # Mobitz II: constant PR 180, every 4th P blocked
    p, q = [], []
    t = start_ms
    for k in range(n_p):
        p.append(t)
        if k % block_every != blocked_at:
            q.append(t + mobitz2_pr_ms)
        t += pp_ms
    out = av_conduction_pattern(_ms(p), _ms(q), FS)
    assert out["pattern"] == "mobitz_II" and out["pr_before_drop"] == "constant"


def test_av_conduction_complete_block():
    p_first_ms, end_ms, pp_ms = 100.0, 9900.0, 760.0   # ms, atrial 79 bpm
    q_first_ms, rr_ms = 500.0, 1400.0                  # ms, ventricular 43 bpm
    p = np.arange(p_first_ms, end_ms, pp_ms)          # atrial 79 bpm
    q = np.arange(q_first_ms, end_ms, rr_ms)          # ventricular 43 bpm, independent
    out = av_conduction_pattern(_ms(p), _ms(q), FS)
    assert out["dissociation"] is True and out["pattern"] == "complete_block"


def test_av_conduction_premature_blocked_p_is_not_a_drop():
    first_ms, last_ms, pp_ms = 200.0, 9400.0, 800.0   # ms, sinus P onsets
    pac_index = 6                   # index, where the premature P is inserted
    pac_coupling_ms = 500.0         # ms, the premature P after the previous one
    # sinus 800 ms, PR 160; a premature P wave (500 ms after the previous one) is not conducted: a blocked PAC
    # (emory1:90), not a Mobitz block
    p = list(np.arange(first_ms, last_ms, pp_ms))
    q = [v + PR_MS for v in p]
    p.insert(pac_index, p[pac_index - 1] + pac_coupling_ms)
    out = av_conduction_pattern(_ms(p), _ms(q), FS)
    assert out["drops"] == [] and out["pattern"] not in ("mobitz_I", "mobitz_II")


def test_masked_lag_correlation_half_cycle():
    rr = 0.4                        # s, the ventricular cycle (150 bpm)
    first_s, last_s = 0.2, 9.8      # s, the span of the R peaks
    mask_before_s, mask_after_s = 0.03, 0.05  # s, the masked QRS around each R
    flutter_hz = 5.0                # Hz, flutter waves at 300 per minute
    phase_rad = 0.5                 # rad, phase of the second lead
    corr_high = 0.9                 # unitless, a high correlation
    corr_low = 0.3                  # unitless, a low correlation
    lag_tol = 0.08                  # fraction of the lag, accepted lag error
    p_lead_s, p_sd_s, p_amp = 0.1, 0.015, 1.0   # s, s, a.u.: the P-like wave before R
    t_delay_s, t_sd_s, t_amp = 0.18, 0.04, 2.0  # s, s, a.u.: the T-like wave after R
    n = int(DUR_S * FS)
    t = np.arange(n) / FS
    mask = np.zeros(n, bool)
    for r in np.arange(first_s, last_s, rr):
        mask[int((r - mask_before_s) * FS):int((r + mask_after_s) * FS)] = True
    # flutter waves at 300 per minute (twice the ventricular rate) everywhere: high correlation at RR / 2
    fl = np.vstack([np.sin(2 * np.pi * flutter_hz * t), np.sin(2 * np.pi * flutter_hz * t + phase_rad)])
    c, lag = masked_lag_correlation(fl, FS, [rr * FS / 2, rr * FS], mask)
    assert c[0] > corr_high and abs(lag[0] - rr * FS / 2) <= lag_tol * rr * FS / 2
    # one P-like and one T-like wave per cycle (sinus tachycardia): low correlation at RR / 2, high at RR
    sig = np.zeros((1, n))
    for r in np.arange(first_s, last_s, rr):
        sig[0] += _g(t, r - p_lead_s, p_sd_s, p_amp) + _g(t, r + t_delay_s, t_sd_s, t_amp)
    c2, _ = masked_lag_correlation(sig, FS, [rr * FS / 2, rr * FS], mask)
    assert c2[0] < corr_low and c2[1] > corr_high


def test_atrial_rhythm_march_finds_hidden_p_waves_and_ignores_extras():
    first_ms, last_ms, pp_ms = 150.0, 9800.0, 760.0   # ms, atrial cycle 760 ms
    hidden_beats = (3, 7, 10)       # indices of the P waves hidden in a QRS-T
    n_hidden = 3                    # count, len(hidden_beats)
    hide_ms = 60                    # ms, half-width of the hidden window
    spurious_ms = [1300.0, 5100.0]  # ms, spurious events (T residue)
    cycle_tol_ms = 15.0             # ms, accepted error of the atrial cycle
    seed = 5                        # generator seed of the random events
    n_random = 12                   # count, random events
    n = int(DUR_S * FS)
    p = np.arange(first_ms, last_ms, pp_ms)          # atrial cycle 760 ms
    hidden = np.zeros(n, bool)
    det = []
    for k, v in enumerate(p):
        if k in hidden_beats:                        # hidden in a QRS-T: not detected
            hidden[int((v - hide_ms) * FS / 1000):int((v + hide_ms) * FS / 1000)] = True
        else:
            det.append(v)
    det += spurious_ms                               # spurious events (T residue)
    out = atrial_rhythm_march(_ms(det), FS, n, hidden)
    assert out["accepted"] and abs(out["cycle_ms"] - pp_ms) < cycle_tol_ms
    assert out["hits"] == len(p) - n_hidden and out["excused"] >= n_hidden and out["misses"] == 0
    on = out["on_grid"]
    t = out["times"]
    assert not on[np.argmin(np.abs(t - _ms(spurious_ms[0])))] and not on[np.argmin(np.abs(t - _ms(spurious_ms[1])))]
    rnd = np.sort(np.random.default_rng(seed).uniform(0, n, n_random))
    assert not atrial_rhythm_march(rnd, FS, n)["accepted"]


def test_t_wave_alternans_index():
    first_on, end_margin, cycle = 200, 400, 400   # samples, QRS onsets every 800 ms
    t_from, t_to = 100, 200         # samples, the T window after QRS onset
    t_last = 199                    # samples, the last sample of the T window
    t_odd_uv, t_even_uv = 200.0, 100.0   # µV, alternating T levels
    alternans_uv = 50.0             # µV, half the beat-to-beat difference
    amp_tol_uv = 1.0                # µV, accepted error
    n = int(DUR_S * FS)
    x = np.zeros((1, n))
    qo = np.arange(first_on, n - end_margin, cycle)
    for k, o in enumerate(qo):
        x[0, o + t_from:o + t_to] = t_odd_uv if k % 2 else t_even_uv
    amp, share, nb = t_wave_alternans_index(x, FS, qo, qo + t_from, qo + t_last)
    assert nb == qo.size and abs(amp[0] - alternans_uv) < amp_tol_uv and share[0] == 1.0


def test_atrial_event_select_one_p_per_beat_and_non_conducted():
    fs = 500.0                      # Hz, sampling rate
    n = 5000                        # samples, record length (10 s)
    first_on, last_on, cycle = 250.0, 4700.0, 400.0   # samples, QRS onsets, RR 800 ms
    qrs_samples = 45                # samples, QRS onset to offset (90 ms)
    qt_samples = 180                # samples, QRS onset to T offset (360 ms)
    hide_before = 10                # samples, the hidden window starts before QRS onset
    pr_samples = 80                 # samples, P onset before QRS onset (PR 160 ms)
    residue_after = 100             # samples, a candidate in the ST segment of beat 2
    blocked_after = 300             # samples, a blocked P after the T wave of beat 5
    residue_beat, blocked_beat = 2, 5    # index, the beats of these candidates
    incomplete_at = 4930            # sample, a candidate of an incomplete last beat
    p_corr = 0.95                   # unitless, template match of the conducted P waves
    extra_corr = [0.3, 0.9, 0.95]   # unitless, template match of the three extra candidates
    corr_min, hidden_corr_min = 0.8, 0.85   # unitless, the match thresholds
    rhythm_after = 120              # samples, the candidates on the atrial rhythm after QRS onset
    rhythm_corr = [0.7, 0.2]        # unitless, their template match
    rhythm_corr_min = 0.6           # unitless, the match threshold on the atrial rhythm
    qon = np.arange(first_on, last_on, cycle)        # QRS onsets (samples), RR 800 ms
    qoff, toff = qon + qrs_samples, qon + qt_samples
    hidden = np.zeros(n, bool)
    for a in qon:
        hidden[int(a) - hide_before:int(a) + qt_samples] = True
    p = list(qon - pr_samples)                    # conducted P waves (PR 160 ms), matched to their beats
    extra = [qon[residue_beat] + residue_after, qon[blocked_beat] + blocked_after, incomplete_at]
    on = p + extra                                # ST residue, a blocked P after the T wave, an incomplete last beat
    corr = [p_corr] * len(p) + extra_corr
    beat_of = list(range(len(p))) + [-1, -1, -1]
    order = np.argsort(on)
    on, corr, beat_of = np.asarray(on)[order], np.asarray(corr)[order], np.asarray(beat_of)[order]
    keep, why, bp = atrial_event_select(on, corr, beat_of, qon, qoff, toff, fs, n, hidden=hidden, corr_min=corr_min,
                                        hidden_corr_min=hidden_corr_min)
    w = dict(zip(on.astype(int), why))
    assert w[int(qon[residue_beat] + residue_after)] == "residue"
    assert w[int(qon[blocked_beat] + blocked_after)] == "morphology"
    assert w[incomplete_at] == "incomplete"
    assert np.all(bp >= 0) and keep.sum() == len(p) + 1
    # without the template match, a candidate at the PR of a beat still is that beat's P wave when clear of the T wave
    keep2, why2, bp2 = atrial_event_select([qon[0] - pr_samples], [np.nan], [-1], qon[:1], qoff[:1], toff[:1], fs, n,
                                           hidden=hidden)
    assert keep2[0] and why2[0] == "beat" and bp2[0] == 0
    # on the atrial rhythm (e.g. 2:1 block, the blocked P waves in the T waves): kept with a fair match only
    _keep3, why3, _ = atrial_event_select([qon[0] + rhythm_after, qon[1] + rhythm_after], rhythm_corr, [-1, -1], qon,
                                         qoff, toff, fs, n, on_rhythm=[True, True], hidden=hidden,
                                         rhythm_corr_min=rhythm_corr_min)
    assert why3 == ["rhythm", "residue"]
