"""Unit tests of the ECG functions from the ecg-diagnosis project, ported from its tests/delineate/test_round_r98.py
(the tests that need the ecg_diagnosis package or external records stay there).

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

import importlib

import numpy as np

from oset.ecg.beats.avg_beat_multilead import avg_beat_multilead
from oset.ecg.delineation.half_gaussian_bounds import segment_line, tangent_baseline_bound

FS = 500.0


BEAT_LEN = 400


BEAT_PERIOD = 600


BEAT_START = 50


R_AT = 100


R_SD = 6


R_AMP_UV = 500


T_AT = 250


T_SD = 30


T_AMP_UV = 150


OUTLIER_GAIN = 5.0


BEAT_NOISE_UV = 5


PRE = 100


POST = 299


WAVE_LEN = 600


WAVE_AT = 300


WAVE_SD = 30


WAVE_AMP_UV = 200


TWO_SD_END = 360


SEARCH_END = 550


def _gauss(t, at, sd, amp):
    """A Gaussian wave: peak `at` and SD `sd` (samples), amplitude `amp` (µV)."""
    return amp * np.exp(-0.5 * ((t - at) / sd) ** 2)


def _beats(n=12, outlier=None, seed=0):
    """`n` beats (count) of two leads, the beat `outlier` (index) scaled by OUTLIER_GAIN; `seed` of the noise."""
    rng = np.random.default_rng(seed)
    t = np.arange(BEAT_LEN, dtype=float)
    wave = _gauss(t, R_AT, R_SD, R_AMP_UV) + _gauss(t, T_AT, T_SD, T_AMP_UV)
    x = np.zeros((2, BEAT_PERIOD * n))
    peaks = []
    for i in range(n):
        a = BEAT_PERIOD * i + BEAT_START
        w = wave * (OUTLIER_GAIN if i == outlier else 1.0)
        x[0, a:a + BEAT_LEN] += w
        x[1, a:a + BEAT_LEN] += 0.5 * w
        peaks.append(a + R_AT)
    return x + rng.normal(0, BEAT_NOISE_UV, x.shape), np.array(peaks)


def test_robust_average_down_weights_an_outlying_beat():
    outlier = 3                     # index, the outlying beat
    tol_uv = 30                     # µV, accepted error of the robust average at the R peak
    x, pk = _beats(outlier=outlier)
    mean = avg_beat_multilead(x, pk, PRE, POST, "mean")[0]
    rob = avg_beat_multilead(x, pk, PRE, POST, "robust_mean")[0]
    assert abs(rob[0, PRE] - R_AMP_UV) < abs(mean[0, PRE] - R_AMP_UV)
    assert abs(rob[0, PRE] - R_AMP_UV) < tol_uv


def test_best_beat_is_one_recorded_beat_in_every_lead():
    after = 300                     # samples, the beat's end after the R peak (POST + 1)
    x, pk = _beats()
    best = avg_beat_multilead(x, pk, PRE, POST, "best_beat")[0]
    hits = [i for i, p in enumerate(pk) if np.allclose(x[:, p - PRE:p + after], best)]
    assert len(hits) == 1


def test_tangent_meets_a_sloping_baseline_line():
    base0_uv = 20.0                 # µV, the baseline at sample 0
    base_slope = 0.05               # µV per sample, the baseline's downward slope
    seg_from, seg_to = 420, 580     # samples, the baseline segment after the wave
    slope_tol = 0.01                # µV per sample, accepted slope error
    level_tol_uv = 3.0              # µV, accepted error of the line at sample 0
    win_from = 150                  # samples, start of the search window
    end_tol = 3.0                   # samples, accepted end error
    t = np.arange(WAVE_LEN, dtype=float)
    base = base0_uv - base_slope * t
    x = _gauss(t, WAVE_AT, WAVE_SD, WAVE_AMP_UV) + base
    ln = segment_line(x, seg_from, seg_to)
    assert abs(ln[0] + base_slope) < slope_tol and abs(ln[1] - base0_uv) < level_tol_uv
    flat = tangent_baseline_bound(x, FS, WAVE_AT, win_from, SEARCH_END, +1, "right",
                                  float(np.mean(base[seg_from:seg_to])))
    line = tangent_baseline_bound(x, FS, WAVE_AT, win_from, SEARCH_END, +1, "right", None, ln)
    assert abs(line - TWO_SD_END) < end_tol                  # two widths out, against the line under the wave
    assert abs(flat - TWO_SD_END) > abs(line - TWO_SD_END)


def test_model_tangent_is_robust_to_sample_noise():
    """The lead's point (R98): the tangent of a fitted model (half-Gaussian inflection, or a cubic on the limb) is not
    thrown early by noise in the samples' derivative, as the steepest recorded sample is."""
    from oset.ecg.delineation.half_gaussian_bounds import half_gaussian_bounds, model_curve
    n_seeds = 10                    # count, noise realisations
    noise_uv = 4                    # µV, SD of the white noise
    poly_to = 390                   # samples, end of the limb the cubic is fitted on
    poly_degree = 3                 # degree of the polynomial on the limb (a cubic)
    hg_tol = 2.0                    # samples, accepted mean error of the half-Gaussian tangent
    t = np.arange(WAVE_LEN, dtype=float)
    clean = _gauss(t, WAVE_AT, WAVE_SD, WAVE_AMP_UV)
    errs = {"raw": [], "hg": [], "poly": []}
    for seed in range(n_seeds):
        x = clean + np.random.default_rng(seed).normal(0, noise_uv, WAVE_LEN)
        hg = half_gaussian_bounds(x, FS, WAVE_AT, WAVE_AT, SEARCH_END)
        errs["raw"].append(tangent_baseline_bound(x, FS, WAVE_AT, WAVE_AT, SEARCH_END, +1, "right", hg["level_right"])
                           - TWO_SD_END)
        errs["hg"].append(tangent_baseline_bound(x, FS, WAVE_AT, WAVE_AT, SEARCH_END, +1, "right", hg["level_right"],
                                                 curve=model_curve(x, WAVE_LEN, hg=hg)) - TWO_SD_END)
        errs["poly"].append(tangent_baseline_bound(x, FS, WAVE_AT, WAVE_AT, SEARCH_END, +1, "right", hg["level_right"],
                                                   curve=model_curve(x, WAVE_LEN, poly=(WAVE_AT, poly_to,
                                                                                        poly_degree))) - TWO_SD_END)
    assert np.mean(np.abs(errs["hg"])) < hg_tol
    assert np.mean(np.abs(errs["hg"])) < np.mean(np.abs(errs["raw"]))
    assert np.mean(np.abs(errs["poly"])) < np.mean(np.abs(errs["raw"]))


def test_half_raised_cosine_gives_the_support_end_without_k():
    """R98: a finite-support model (half raised cosine, 'hann') fitted on each side; the boundary is its support."""
    from oset.ecg.delineation.half_gaussian_bounds import half_gaussian_bounds
    half_support = 80               # samples, half the support of the raised cosine
    half_amp_uv = 50                # µV, half the cosine's height
    level_uv = 10                   # µV, the baseline level
    noise_uv = 2                    # µV, SD of the white noise
    win_from = 100                  # samples, start of the search window
    onset, offset = 220, 380        # samples, the true support ends
    end_tol = 3                     # samples, accepted end error
    level_tol_uv = 2                # µV, accepted level error
    t = np.arange(WAVE_LEN, dtype=float)
    x = np.where(np.abs(t - WAVE_AT) < half_support,
                 half_amp_uv * (1 + np.cos(np.pi * (t - WAVE_AT) / half_support)), 0.0) + level_uv
    x = x + np.random.default_rng(0).normal(0, noise_uv, WAVE_LEN)
    r = half_gaussian_bounds(x, FS, WAVE_AT, win_from, SEARCH_END, params={"shape": "hann"})
    assert abs(r["onset"] - onset) < end_tol and abs(r["offset"] - offset) < end_tol \
        and abs(r["level_right"] - level_uv) < level_tol_uv


def test_partial_sigmoid_end_is_the_inflection_tangent_on_the_level():
    """R98 (the lead): a partial sigmoid on each limb; the boundary where the tangent at its inflection meets its
    fitted level, t0 + 2 tau."""
    from oset.ecg.delineation.half_gaussian_bounds import half_gaussian_bounds
    level_uv = 10                   # µV, the baseline level
    plateau_uv = 100.0              # µV, the plateau before the sigmoid
    height_uv = 100                 # µV, the sigmoid's height
    t0 = 350                        # samples, the inflection of the sigmoid
    tau = 8                         # samples, its time constant
    noise_uv = 2                    # µV, SD of the white noise
    seed = 1                        # noise generator seed
    end = 366                       # samples, t0 + 2 tau
    c_tol = 2                       # samples, accepted inflection error
    end_tol = 3                     # samples, accepted end error
    t = np.arange(WAVE_LEN, dtype=float)
    x = level_uv + np.where(t < WAVE_AT, plateau_uv, height_uv / (1 + np.exp((t - t0) / tau))) \
        + np.random.default_rng(seed).normal(0, noise_uv, WAVE_LEN)
    r = half_gaussian_bounds(x, FS, WAVE_AT, WAVE_AT, SEARCH_END, params={"shape": "sigmoid"})
    assert abs(r["c_right"] - t0) <= c_tol and abs(r["offset"] - end) < end_tol


def test_st_level_from_a_line_fit_is_less_noisy_than_one_sample():
    """R98: the ST level read from a line fitted on the ST segment (J to T onset), against the PR-segment line."""
    from oset.ecg.features.st_level_model import st_level_model
    fs = 500.0                      # Hz, sampling rate
    n = 400                         # samples, signal length
    j, t_on = 150, 230              # samples, J and T onset
    st_j_uv = 100.0                 # µV, ST level at J
    st_slope = 0.2                  # µV per sample, the ST slope
    at_samples = 40                 # samples, J + 80 ms at 500 Hz
    n_seeds = 20                    # count, noise realisations
    noise_uv = 10                   # µV, SD of the white noise
    qrs_on = 100                    # samples, QRS onset
    p_off = 60                      # samples, P offset
    at_ms = 80.0                    # ms, the ST reading after J
    std_ratio = 0.6                 # unitless, the line's SD against the one sample's
    bias_tol_uv = 5                 # µV, accepted mean error of the line
    t = np.arange(n, dtype=float)
    clean = np.where((t >= j) & (t <= t_on), st_j_uv + st_slope * (t - j), 0.0)      # ST from J = 150 to T onset = 230
    e = {"sample": [], "line": []}
    for seed in range(n_seeds):
        x = clean + np.random.default_rng(seed).normal(0, noise_uv, n)
        for m, vals in e.items():
            vals.append(st_level_model(x, fs, qrs_on, j, t_on, p_off, at_ms, m, "pr_line")
                        - (st_j_uv + st_slope * at_samples))
    assert np.std(e["line"]) < std_ratio * np.std(e["sample"])
    assert abs(np.mean(e["line"])) < bias_tol_uv


def test_t_end_fusion_is_the_median_of_the_estimators():
    """R98 (RQ-829, delin2:4): the fused T end is the median of the estimators that give a value."""
    m = importlib.import_module("oset.ecg.delineation.ecg_delineate_avg_beat")
    noise_uv = 2                    # µV, SD of the white noise
    seed = 2                        # noise generator seed
    end = 560                       # samples, end of the search window
    t = np.arange(WAVE_LEN, dtype=float)
    x = _gauss(t, WAVE_AT, WAVE_SD, WAVE_AMP_UV) + np.random.default_rng(seed).normal(0, noise_uv, WAVE_LEN)
    p = dict(m.DEFAULTS)
    zt = 380                        # samples, the zero-crossing guess of the T end
    est = [m._t_end_estimate(r, x, FS, WAVE_AT, end, zt, +1, p) for r in p["t_end_fusion"]]
    assert m._t_end_fused(x, FS, WAVE_AT, end, zt, +1, p) == round(np.median([e for e in est if e is not None]))
    assert m.DEFAULTS["t_end_fusion"] == ("zhang", "hann", "tan_poly")


def test_fusion_does_not_delineate_a_t_wave_the_area_indicator_cannot_end():
    """Review round (R98): a T wave running past the search end is not delineated by the fusion (it was pinned at the
    window end by the half raised cosine alone)."""
    m = importlib.import_module("oset.ecg.delineation.ecg_delineate_avg_beat")
    t_at = 200                      # samples, the T peak
    t_sd = 40                       # samples, the T-wave SD
    end = 260                       # samples, the search end (1.5 SD past the peak)
    t = np.arange(WAVE_LEN, dtype=float)
    x = _gauss(t, t_at, t_sd, WAVE_AMP_UV)
    p = dict(m.DEFAULTS)
    assert m._t_end_fused(x, FS, t_at, end, None, +1, p) is None
