"""Unit tests of oset.ecg.pacing on synthetic records, ported from the ecg-diagnosis project
(tests/delineate/test_pacing.py).

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.ecg.pacing.pace_spike_classify import pace_spike_classify
from oset.ecg.pacing.pace_spike_detect import pace_spike_detect
from oset.ecg.pacing.pace_spike_remove import pace_spike_remove

FS = 500.0


LEADS = ("I", "II", "III", "aVR", "aVL", "aVF", "V1", "V2", "V3", "V4", "V5", "V6")


INDEPENDENT = [0, 1, 6, 7, 8, 9, 10, 11]


N_INDEPENDENT = 8


FIRST_QRS_MS = 300.0


END_MARGIN_MS = 600


SPIKE_LEAD = 10


def _g(t, mu, sd, a):
    """A Gaussian wave: peak at `mu` and SD `sd` (ms) on the time axis `t` (ms), amplitude `a` (µV)."""
    return a * np.exp(-0.5 * ((t - mu) / sd) ** 2)


def synth(n_s=10.0, rr_ms=800.0, wide=False, seed=0, noise_uV=5.0):
    """12-lead record (µV, leads x samples): I, II and V1-V6 independent, the other limb leads derived.
    Returns (x, qrs_onsets, r_peaks). `wide`: a 160 ms LBBB-like QRS (V1 negative, I positive). `n_s`: length (s);
    `rr_ms`: RR (ms); `seed`: of the noise; `noise_uV`: SD of the white noise (µV)."""
    rng = np.random.default_rng(seed)
    n = int(n_s * FS)
    t = np.arange(n) / FS * 1000.0
    onsets = np.arange(FIRST_QRS_MS, n_s * 1000 - END_MARGIN_MS, rr_ms)
    gains_i = {"I": 1.0, "II": 0.8, "V1": -0.7, "V2": -0.4, "V3": 0.3, "V4": 0.8, "V5": 1.0, "V6": 0.9}
    p_lead_ms, p_sd_ms, p_uv = 120, 25, 100     # ms, ms, µV: the P wave before the QRS onset
    wide_r_ms, wide_sd_ms = 80, 35              # ms: the broad R (or broad S where the gain < 0)
    r_ms, r_sd_ms = 40, 10                      # ms: the narrow R
    r_uv = 1200                                 # µV, R amplitude (lead gain 1)
    t_ms, t_sd_ms, t_uv = 300, 50, 250          # ms, ms, µV: the T wave
    x = {}
    for lead, g in gains_i.items():
        s = np.zeros(n)
        for q in onsets:
            s += _g(t, q - p_lead_ms, p_sd_ms, p_uv)            # P
            if wide:
                s += g * _g(t, q + wide_r_ms, wide_sd_ms, r_uv)  # broad R (or broad S where g < 0)
            else:
                s += g * _g(t, q + r_ms, r_sd_ms, r_uv)
            s += np.sign(g) * _g(t, q + t_ms, t_sd_ms, t_uv)     # T
        x[lead] = s + rng.normal(0, noise_uV, n)
    x["III"] = x["II"] - x["I"]
    x["aVR"] = -(x["I"] + x["II"]) / 2
    x["aVL"] = x["I"] - x["II"] / 2
    x["aVF"] = x["II"] - x["I"] / 2
    sig = np.vstack([x[l] for l in LEADS])
    q_idx = np.round(onsets * FS / 1000).astype(int)
    r_idx = q_idx + int((wide_r_ms if wide else r_ms) * FS / 1000)
    return sig, q_idx, r_idx


def add_spike(sig, s, amp=2000.0, seed=1):
    """A stimulus: one sample of `amp` (µV) and a recharge of -30 % in the next, with a direction that differs by lead
    (drawn with `seed`)."""
    recharge = 0.3                  # fraction of the stimulus, the recharge in the next sample
    gain_min, gain_span = 0.8, 0.4  # unitless, the random lead gains lie in [0.8, 1.2)
    rng = np.random.default_rng(seed + s)
    w = {"I": 0.9, "II": 1.0, "V1": -0.6, "V2": 0.7, "V3": 0.8, "V4": 0.6, "V5": 0.5, "V6": 0.4}
    w = {k: v * (gain_min + gain_span * rng.random()) for k, v in w.items()}
    w["III"] = w["II"] - w["I"]
    w["aVR"] = -(w["I"] + w["II"]) / 2
    w["aVL"] = w["I"] - w["II"] / 2
    w["aVF"] = w["II"] - w["I"] / 2
    for i, l in enumerate(LEADS):
        sig[i, s] += amp * w[l]
        sig[i, s + 1] -= recharge * amp * w[l]


def test_detect_none_in_clean_and_noisy_signals():
    noise_uv = 40.0                 # µV, SD of a strong white noise
    seed = 3                        # noise generator seed
    sig, _, _ = synth(noise_uV=noise_uv, seed=seed)
    ind = [LEADS.index(l) for l in ("I", "II", "V1", "V2", "V3", "V4", "V5", "V6")]
    spikes, amp, extent, res = pace_spike_detect(sig[ind], FS)
    assert spikes.size == 0 and amp.shape == (N_INDEPENDENT, 0) and extent.shape == (2, 0) \
        and res.shape == sig[ind].shape


def test_detect_spikes_and_reject_single_channel_glitch():
    glitch_at = 777                 # sample, a glitch in one lead only
    glitch_uv = 3000.0              # µV, its amplitude
    spike_min_uv = 1000             # µV, the stimulus amplitude in lead II at least
    sig, q, _ = synth()
    for s in q - SPIKE_LEAD:
        add_spike(sig, int(s))
    sig[LEADS.index("V3"), glitch_at] += glitch_uv  # a glitch in one lead only
    ind = [LEADS.index(l) for l in ("I", "II", "V1", "V2", "V3", "V4", "V5", "V6")]
    spikes, amp, extent, _ = pace_spike_detect(sig[ind], FS)
    assert np.array_equal(spikes, q - SPIKE_LEAD)
    assert np.all(extent[0] <= spikes) and np.all(extent[1] >= spikes)
    assert np.all(np.abs(amp[1]) > spike_min_uv)


def test_remove_spikes():
    residual_uv = 50.0              # µV, largest residual after the removal
    sig, q, _ = synth(noise_uV=0.0)
    clean = sig.copy()
    for s in q - SPIKE_LEAD:
        add_spike(sig, int(s))
    spikes, _, extent, _ = pace_spike_detect(sig[INDEPENDENT], FS)
    y = pace_spike_remove(sig, spikes, FS, extent=extent)
    assert np.max(np.abs(y - clean)) < residual_uv


def test_classify_chambers():
    r_to_q = 20                     # samples, QRS onset before the R peak (40 ms)
    v_lead, a_lead = 10, 90         # samples, a ventricular and an atrial stimulus before the QRS onset
    biv1, biv2 = 14, 6              # samples, two ventricular stimuli within 50 ms: biventricular
    a_only = 100                    # samples, an atrial stimulus alone
    r = np.array([500, 1000, 1500, 2000])
    q = r - r_to_q
    spikes = np.array([q[0] - v_lead,                   # ventricular
                       q[1] - a_lead, q[1] - v_lead,    # atrial + ventricular
                       q[2] - biv1, q[2] - biv2,        # two ventricular within 50 ms: biventricular
                       q[3] - a_only])                  # atrial (G12: the index of the fourth beat)
    ch, beat_of, paced = pace_spike_classify(spikes, r, FS, qrs_onsets=q)
    assert ch == ["ventricular", "atrial", "ventricular", "biventricular", "biventricular", "atrial"]
    beat_of_want = [0, 1, 1, 2, 2, 3]   # index of the beat of each stimulus
    assert list(beat_of) == beat_of_want
    assert paced == ["ventricular", "av", "biventricular", "atrial"]


def test_classify_without_onsets():
    v_lead = 30                     # samples, a ventricular stimulus before the R peak
    a_lead = 90                     # samples, an atrial stimulus before the R peak
    v2_lead = 20                    # samples, the ventricular stimulus after it
    unknown_lead = 100              # samples, a stimulus too early to name
    r = np.array([500, 1000, 1500])
    spikes = np.array([r[0] - v_lead, r[1] - a_lead, r[1] - v2_lead, r[2] - unknown_lead])   # samples (2 ms)
    ch, _, paced = pace_spike_classify(spikes, r, FS)
    assert ch == ["ventricular", "atrial", "ventricular", "unknown"]
    assert paced == ["ventricular", "av", "unknown"]
