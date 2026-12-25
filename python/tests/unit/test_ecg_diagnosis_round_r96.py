"""Unit tests of the ECG functions from the ecg-diagnosis project, ported from its tests/delineate/test_round_r96.py
(the tests that need the ecg_diagnosis package or external records stay there).

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.ecg.delineation.ecg_delineate_avg_beat import DEFAULTS, ecg_delineate_avg_beat

FS = 500.0


N = 900


MS_PER_SAMPLE = 2.0


R_AT = 212


GAINS = (1.0, 0.8, 0.6, 0.9)


RR_1000_MS = 1000.0


T_WINDOW_MS = 160.0


P_SEARCH_MS = 300.0


BAZETT_EXP = 0.5


def g(t, amp, mu, sd):
    """A Gaussian wave: amplitude `amp` (µV), peak `mu` and SD `sd` (ms) on the time axis `t` (ms)."""
    return amp * np.exp(-0.5 * ((t - mu) / sd) ** 2)


def _pqrs(t):
    """The P wave and the QRS complex of the beats (ms axis `t`): P at 250 ms, R at 425 ms, S at 447 ms."""
    return g(t, amp=100.0, mu=250.0, sd=15.0) + g(t, amp=1200.0, mu=425.0, sd=9.0) + g(t, amp=-200.0, mu=447.0,
                                                                                     sd=7.0)


def _beat(t_sd):
    """Four leads of one beat whose T wave (250 µV at 700 ms) has the SD `t_sd` (ms)."""
    t = np.arange(N) * MS_PER_SAMPLE                           # ms; QRS near 400 ms
    b = (_pqrs(t) + g(t, amp=250.0, mu=700.0, sd=t_sd))
    return np.vstack([b * k for k in GAINS])


def test_r96_options_are_off_by_default():
    assert DEFAULTS["t_window_ms"] == T_WINDOW_MS and DEFAULTS["t_window_rr_exp"] is None
    assert DEFAULTS["t_lead_window_ms"] is None and DEFAULTS["t_off_lead_k"] == 0
    assert DEFAULTS["p_onset_max_before_peak_ms"] is None and DEFAULTS["p_search_ms"] == P_SEARCH_MS


def test_scaled_geometry_keeps_the_t_end_inside_the_search_range():
    """A window wider than the search range after the T peak pins the T end on the range's end (the R96 finding);
    with the range scaled alike it does not. The area indicator alone (`t_end_rule` "zhang", the default before R98)."""
    t_sd_ms = 35.0                  # ms, the T-wave SD
    rr_ms = 1500.0                  # ms, a slow rhythm
    rr_s = 1.5                      # s, the same RR
    t_tail_ms = 120.0               # ms, the search range after the T peak (t_tail_ms)
    avg = _beat(t_sd_ms)
    wide = ecg_delineate_avg_beat(avg, FS, R_AT, rr_ms=rr_ms, params={"t_window_ms": 200.0, "t_window_rr_exp": 0.5,
                                                                      "t_tail_rr_scaled": False,
                                                                      "t_end_rule": "zhang"})["global"]
    assert (wide["t_offset"] - wide["t_peak"]) * MS_PER_SAMPLE == t_tail_ms   # pinned at t_tail_ms
    sc = ecg_delineate_avg_beat(avg, FS, R_AT, rr_ms=rr_ms,
                                params={"t_window_rr_exp": 0.5, "t_end_rule": "zhang"})["global"]
    assert (sc["t_offset"] - sc["t_peak"]) * MS_PER_SAMPLE < t_tail_ms * rr_s ** BAZETT_EXP


def test_scaling_is_off_with_a_null_exponent():
    t_sd_ms = 45.0                  # ms, the T-wave SD
    avg = _beat(t_sd_ms)
    a = ecg_delineate_avg_beat(avg, FS, R_AT, rr_ms=RR_1000_MS)["global"]
    b = ecg_delineate_avg_beat(avg, FS, R_AT, rr_ms=RR_1000_MS, params={"t_window_rr_exp": 0.5})["global"]
    assert a["t_offset"] == b["t_offset"]


def test_p_onset_bound_keeps_the_onset_near_the_p_peak():
    t_sd_ms = 45.0                  # ms, the T-wave SD
    p_bound_ms = 120.0              # ms, the largest P onset before the P peak
    avg = _beat(t_sd_ms)
    r = ecg_delineate_avg_beat(avg, FS, R_AT, rr_ms=RR_1000_MS,
                               params={"p_onset_max_before_peak_ms": p_bound_ms})["global"]
    assert r["p_onset"] is not None and (r["p_peak"] - r["p_onset"]) * MS_PER_SAMPLE <= p_bound_ms


def test_global_t_end_follows_the_latest_lead_unless_it_is_an_outlier():
    """R97, aha4:5: the global T end is the latest lead T end; a lead more than 40 ms after the next is passed over."""
    t_peaks_ms = (700.0, 705.0, 712.0, 718.0)  # ms, the T peaks of the four leads
    t_uv = 250.0                    # µV, T amplitude of the first lead
    t_step = 0.1                    # fraction, the T amplitude falls by this per lead
    t_sd_ms = 40.0                  # ms, the T-wave SD
    t = np.arange(N) * MS_PER_SAMPLE
    leads = []
    for k, t_mu in enumerate(t_peaks_ms):
        leads.append(_pqrs(t) + g(t, amp=t_uv * (1 - t_step * k), mu=t_mu, sd=t_sd_ms))
    avg = np.vstack(leads)
    r = ecg_delineate_avg_beat(avg, FS, R_AT, rr_ms=RR_1000_MS)
    ends = sorted(p["t_offset"] for p in r["leads"] if p.get("t_offset") is not None)
    assert r["global"]["t_offset"] == ends[-1]
    old = ecg_delineate_avg_beat(avg, FS, R_AT, rr_ms=RR_1000_MS, params={"t_off_lead_rule": None})["global"]
    assert r["global"]["t_offset"] >= old["t_offset"]
