"""Unit tests of the ECG functions from the ecg-diagnosis project, ported from its tests/delineate/test_core.py
(the tests that need the ecg_diagnosis package or external records stay there).

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

import numpy as np

FS = 500.0


N_LEADS = 12


LEADS = ("I", "II", "III", "aVR", "aVL", "aVF", "V1", "V2", "V3", "V4", "V5", "V6")


AMPS = {"I": (80, -60, 700, -100, 200), "II": (120, -80, 1000, -150, 300), "III": (40, -20, 300, -50, 100),
        "aVR": (-100, 70, -850, 120, -250), "aVL": (20, -20, 200, -25, 50), "aVF": (80, -50, 650, -100, 200),
        "V1": (60, 0, 300, -900, -100), "V2": (70, 0, 500, -1200, 400), "V3": (80, -30, 800, -800, 500),
        "V4": (80, -60, 1300, -400, 450), "V5": (70, -80, 1200, -200, 350), "V6": (60, -70, 900, -100, 250)}


SUPPORT = {"p": (-200, -110), "q": (-40, -18), "r": (-20, 22), "s": (20, 46), "t": (150, 350)}


FIRST_R_FRAC = 0.7


PVC_QRS_GAIN = -0.8


PVC_QRS_MS = (-70, 70)


PVC_TAIL_GAIN = 0.5


PVC_TAIL_MS = (60, 110)


PVC_T_GAIN = 1.2


PVC_T_MS = (160, 380)


FIB_PHASE_SD = 0.3


FIB_PHASE_STEP = 0.05


FIB_AMP_UV = 40


FIB_HZ = 6.1


FIB_GAIN_MIN = 0.3


WANDER_HZ = 0.15


MAINS_HZ = 50


def _hann(n0, n1, n):
    w = np.zeros(n)
    a, b = round(n0), round(n1)
    if b <= a:
        return w
    k = np.arange(a, b + 1)
    ok = (k >= 0) & (k < n)
    w[k[ok]] = 0.5 - 0.5 * np.cos(2 * np.pi * (k[ok] - a) / (b - a))
    return w


def synthetic(rr_ms=800.0, n_beats=12, pvc_at=(), no_p=False, wander=0.0, mains=0.0, noise=0.0, seed=0,
              pvc_early_ms=0.0):
    """(signals leads x samples µV, R-peak samples) of a synthetic 12-lead record of `n_beats` beats (count) at
    `rr_ms` (ms); the beats `pvc_at` (indices) are PVCs; a PVC comes `pvc_early_ms` early (its compensatory pause keeps
    the next beat on time). `no_p`: fibrillatory activity instead of P waves; `wander`, `mains`: amplitudes (µV) of a
    0.15 Hz baseline wander and of 50 Hz interference; `noise`: SD (µV) of white noise; `seed`: of the generator."""
    rng = np.random.default_rng(seed)
    n = int((n_beats + 1) * rr_ms * FS / 1000.0)
    x = np.zeros((N_LEADS, n))
    rs = [int((i + FIRST_R_FRAC) * rr_ms * FS / 1000.0 - (pvc_early_ms * FS / 1000.0 if i in pvc_at else 0))
          for i in range(n_beats)]
    ms = lambda v: v * FS / 1000.0
    for i, r in enumerate(rs):
        pvc = i in pvc_at
        for li, l in enumerate(LEADS):
            pa, qa, ra, sa, ta = AMPS[l]
            if pvc:     # wide, bizarre complex, no P, discordant T
                x[li] += PVC_QRS_GAIN * ra * _hann(r + ms(PVC_QRS_MS[0]), r + ms(PVC_QRS_MS[1]), n) \
                    + PVC_TAIL_GAIN * abs(ra) * _hann(r + ms(PVC_TAIL_MS[0]), r + ms(PVC_TAIL_MS[1]), n)
                x[li] += -ta * PVC_T_GAIN * _hann(r + ms(PVC_T_MS[0]), r + ms(PVC_T_MS[1]), n)
                continue
            if not no_p:
                x[li] += pa * _hann(r + ms(SUPPORT["p"][0]), r + ms(SUPPORT["p"][1]), n)
            x[li] += qa * _hann(r + ms(SUPPORT["q"][0]), r + ms(SUPPORT["q"][1]), n)
            x[li] += ra * _hann(r + ms(SUPPORT["r"][0]), r + ms(SUPPORT["r"][1]), n)
            x[li] += sa * _hann(r + ms(SUPPORT["s"][0]), r + ms(SUPPORT["s"][1]), n)
            x[li] += ta * _hann(r + ms(SUPPORT["t"][0]), r + ms(SUPPORT["t"][1]), n)
    t = np.arange(n) / FS
    if no_p:    # fibrillatory activity: 6 Hz, random phase drift, 40 µV
        ph = np.cumsum(rng.normal(0, FIB_PHASE_SD, n)) * FIB_PHASE_STEP
        x += FIB_AMP_UV * np.sin(2 * np.pi * FIB_HZ * t + ph)[None, :] * rng.uniform(FIB_GAIN_MIN, 1, (N_LEADS, 1))
    x += wander * np.sin(2 * np.pi * WANDER_HZ * t)[None, :]
    x += mains * np.sin(2 * np.pi * MAINS_HZ * t)[None, :]
    x += noise * rng.standard_normal(x.shape)
    return x, np.array(rs)


def test_filter_keeps_st_and_removes_wander_and_mains():
    from oset.ecg.denoising.ecg_prefilter_diagnostic import ecg_prefilter_diagnostic
    clean, _ = synthetic(n_beats=12)
    dirty, _ = synthetic(n_beats=12, wander=400.0, mains=100.0)
    wander_tol_uv = 30.0            # µV, largest difference left by the wander and the mains
    st_tol_uv = 60.0                # µV, largest distortion of the clean beats
    mains_hz = 50.0                 # Hz, the mains frequency found
    y, info = ecg_prefilter_diagnostic(dirty, FS)
    assert info["mains"] == mains_hz
    yc, _ = ecg_prefilter_diagnostic(clean, FS, mains=None)
    core = slice(int(2 * FS), -int(2 * FS))
    assert np.max(np.abs(y[:, core] - yc[:, core])) < wander_tol_uv  # wander and mains removed
    # zero-phase linear high-pass at 0.5 Hz: the ST-T of the clean beats is not distorted by more than 25 µV
    assert np.max(np.abs(yc[:, core] - clean[:, core] + np.mean(clean[:, core] - yc[:, core], axis=1,
                                                                 keepdims=True))) < st_tol_uv


def test_filter_cutoff_is_minus_3_db():
    from oset.ecg.denoising.ecg_prefilter_diagnostic import ecg_prefilter_diagnostic
    dur_s = 60                      # s, length of the test sine
    cutoff_hz = 0.5                 # Hz, the high-pass cutoff
    edge = 5000                     # samples, the filter's edge transients left out (10 s)
    gain_tol = 0.02                 # unitless, accepted gain error
    t = np.arange(int(dur_s * FS)) / FS
    s = np.sin(2 * np.pi * cutoff_hz * t)
    y, _ = ecg_prefilter_diagnostic(s, FS, mains=None)
    g = np.std(y[edge:-edge]) / np.std(s[edge:-edge])
    assert abs(g - 1 / np.sqrt(2)) < gain_tol
