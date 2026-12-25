"""Unit tests of the ECG functions from the ecg-diagnosis project, ported from its tests/review_r107/test_round2_delineate.py
(the tests that need the ecg_diagnosis package or external records stay there).

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

import importlib
import inspect

import numpy as np

AB = importlib.import_module("oset.ecg.delineation.ecg_delineate_avg_beat")
from oset.ecg.delineation.ecg_delineate_avg_beat import ecg_delineate_avg_beat

FS = 500.0


N_SAMPLES = 600


R_INDEX = 250


RR_MS = 800.0


SMOOTH_TAPS = 9


T_MS = (np.arange(N_SAMPLES) - R_INDEX) / FS * 1000.0


def _gauss(centre_ms, sd_ms, amp_uv):
    """A Gaussian wave (µV) centred at `centre_ms` (ms from R) with SD `sd_ms` (ms) and peak `amp_uv` (µV)."""
    return amp_uv * np.exp(-0.5 * ((T_MS - centre_ms) / sd_ms) ** 2)


def _trapezoid(start_ms, flat_from_ms, flat_to_ms, end_ms, amp_uv):
    """A wave with a flat bottom (µV): it falls from `start_ms` to `flat_from_ms`, stays at `amp_uv` (µV) to
    `flat_to_ms` and returns to 0 at `end_ms` (ms from R), its corners rounded by a Hann kernel."""
    y = np.interp(T_MS, [start_ms, flat_from_ms, flat_to_ms, end_ms], [0.0, amp_uv, amp_uv, 0.0])
    k = np.hanning(SMOOTH_TAPS)
    return np.convolve(y, k / k.sum(), mode="same")


R_UV, R_SD_MS = 1000.0, 7.0


R_UV, R_SD_MS = 1000.0, 7.0


S_UV, S_MS = -330.0, (12.0, 36.0, 60.0, 96.0)


S_UV, S_MS = -330.0, (12.0, 36.0, 60.0, 96.0)


T_UV, T_AT_MS, T_SD_MS = 200.0, 230.0, 45.0


T_UV, T_AT_MS, T_SD_MS = 200.0, 230.0, 45.0


T_UV, T_AT_MS, T_SD_MS = 200.0, 230.0, 45.0


V1_WAVES = ((0.0, 7.0, 400.0), (25.0, 8.0, -500.0), (75.0, 12.0, 900.0), (230.0, 45.0, -150.0))


BACK_UV = 20.0


def _rbbb_beat():
    lead_i = _gauss(0.0, R_SD_MS, R_UV) + _trapezoid(*S_MS, S_UV) + _gauss(T_AT_MS, T_SD_MS, T_UV)
    v1 = sum(_gauss(*w) for w in V1_WAVES)
    return np.vstack([lead_i, v1]), lead_i


def test_lead_qrs_offset_passes_the_nadir_of_a_wide_s():
    x, lead_i = _rbbb_beat()
    s_nadir_ms = S_MS[1]                        # ms: the flat nadir starts here
    back = np.flatnonzero((T_MS > s_nadir_ms) & (np.abs(lead_i) < BACK_UV))
    back_ms = float(T_MS[back[0]])              # ms: where the S has returned to the baseline
    new = ecg_delineate_avg_beat(x, FS, R_INDEX, RR_MS)
    old = ecg_delineate_avg_beat(x, FS, R_INDEX, RR_MS, {"lead_off_return_uv": None})
    off_new = (new["leads"][0]["qrs_offset"] - R_INDEX) * 1000.0 / FS
    off_old = (old["leads"][0]["qrs_offset"] - R_INDEX) * 1000.0 / FS
    # the former rule stopped inside the flat nadir (the S then had no duration); the fix ends the S at its return
    assert S_MS[1] <= off_old + AB.DEFAULTS["iso_ms"] and off_old <= S_MS[2]
    assert off_new >= back_ms
    # the level at the new offset is the baseline, not the S depth
    assert abs(lead_i[new["leads"][0]["qrs_offset"]]) < BACK_UV
    # the global points are unchanged by default (`lead_off_return_global` False): the calibration of the fusion holds
    assert new["global"]["qrs_offset"] == old["global"]["qrs_offset"]


def test_lead_qrs_offset_kept_at_an_elevated_plateau():
    """A J point on an elevated, flat ST (no return toward the baseline before the QRS ends) stays where it is."""
    plateau_uv, plateau_from_ms = 150.0, 40.0   # µV, ms: an ST plateau from here on
    rise_ms = 10.0                              # ms: the R falls to the plateau over this time
    lead = _gauss(0.0, R_SD_MS, R_UV)
    lead = lead + plateau_uv * np.clip((T_MS - (plateau_from_ms - rise_ms)) / rise_ms, 0.0, 1.0)
    x = np.vstack([lead, _gauss(0.0, R_SD_MS, R_UV)])
    new = ecg_delineate_avg_beat(x, FS, R_INDEX, RR_MS)
    old = ecg_delineate_avg_beat(x, FS, R_INDEX, RR_MS, {"lead_off_return_uv": None})
    assert new["leads"][0]["qrs_offset"] == old["leads"][0]["qrs_offset"]


def test_defaults_comments_describe_their_own_entries():
    """Round-2 comment hygiene: the comments beside these DEFAULTS name the entry they sit on."""
    src = inspect.getsource(AB)
    lines = {ln.split(":")[0].strip().strip('"'): ln for ln in src.splitlines() if ln.strip().startswith('"')}
    assert "P onset at most" in lines["p_onset_max_before_peak_ms"]
    assert "P onset" not in lines["p_reference"].split("#", 1)[1]
    assert "T end" not in lines["hg_p_half_ms"] and "P wave's segment" in lines["hg_p_half_ms"]
    assert "k-th latest lead T end" in lines["t_off_lead_k"]
    assert "local maximum" in lines["p_hump_frac"]
    assert "local maximum" not in lines["t_next_p_zone_ms"]


ST_LEVEL_UV = 0.0


J_AT_MS = 40.0


T_PEAK_MS = 250.0


def _shape(curve_uv, params=None):
    """The Brugada morphology of a lead whose samples from J to past the T peak follow `curve_uv(ms after J)`."""
    from oset.ecg.morphology.st_segment_shape import st_segment_shape
    x = curve_uv(np.clip(T_MS - J_AT_MS, 0.0, None))     # held at the J level before J (no step for the smoothing)
    j = int(R_INDEX + J_AT_MS * FS / 1000.0)
    tp = int(R_INDEX + T_PEAK_MS * FS / 1000.0)
    return st_segment_shape(x, FS, j, params, t_peak=tp, level=ST_LEVEL_UV)["brugada"]


def test_isoelectric_st_after_a_notch_is_no_saddleback():
    """PTB-XL 1002 V2 (normal): J 67 µV on a small terminal notch, ST at 14 µV, T 131 µV. The ST is not elevated."""
    j_uv, st_uv, t_uv = 67.0, 14.0, 131.0       # µV: J, the trough, the T peak
    dip_ms, rise_ms = 20.0, T_PEAK_MS - J_AT_MS     # ms: J to the trough, J to the T peak
    curve = lambda m: np.interp(m, [0.0, dip_ms, rise_ms], [j_uv, st_uv, t_uv])
    assert _shape(curve) == "other"
    assert _shape(curve, {"saddle_trough_min_uV": None}) == "saddleback"     # the former test
    elevated_st_uv = 120.0                      # µV: an elevated trough after a high take-off
    high_j_uv, tall_t_uv = 250.0, 400.0         # µV
    curve2 = lambda m: np.interp(m, [0.0, dip_ms, rise_ms], [high_j_uv, elevated_st_uv, tall_t_uv])
    assert _shape(curve2) == "saddleback"


def test_coved_needs_a_convex_st():
    j_uv, t_uv = 250.0, -300.0                  # µV: J, the negative T peak
    span_ms = T_PEAK_MS - J_AT_MS               # ms
    dome_power = 3.0                            # unitless: 1 - (m / span) ** 3 stays high, then falls (convex)
    dome = lambda m: t_uv + (j_uv - t_uv) * (1.0 - np.clip(m / span_ms, 0.0, 1.0) ** dome_power)
    assert _shape(dome) == "coved"
    sag_power = 1.0 / dome_power                # unitless: falls at once, then flattens (concave upward)
    sag = lambda m: t_uv + (j_uv - t_uv) * (1.0 - np.clip(m / span_ms, 0.0, 1.0) ** sag_power)
    assert _shape(sag) == "other"
    # the sag falls at once: its smoothed J level is below the 200 uV type 1 floor (coved_min_elev_uV, item 160 of
    # the 2026-12-22 review round), so the former 50 uV floor is passed to test the convexity alone
    assert _shape(sag, {"coved_convex_uV": None, "coved_min_elev_uV": 50.0}) == "coved"
