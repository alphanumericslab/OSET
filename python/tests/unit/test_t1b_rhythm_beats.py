"""Regression tests of tracker items 176, 178 and 179 (2026-12-22 review round), mirrored in
matlab/tests/unit/test_t1b_rhythm_beats.m:

- 176: rr_interval_series kind "rr_ratio", reference "previous": the previous RR interval is a reference only when
  both of its beats are kept (else the beat is left out).
- 178: beat_classify_12lead p_premature_ratio, the PP-ratio limit of a premature P wave (default premature_ratio).
- 179: atrial_rhythm_march drops candidate cycles below 2 samples (the march hung at a very low fs).

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

import threading
import warnings

import numpy as np
import pytest

from oset.ecg.beats import beat_classify_12lead
from oset.ecg.delineation import ecg_delineate_12lead
from oset.ecg.rhythm import atrial_activity_12lead, atrial_rhythm_march, rr_interval_series

LEADS = ["I", "II", "III", "aVR", "aVL", "aVF", "V1", "V2", "V3", "V4", "V5", "V6"]
# Per lead: P, QRS (R), S, T gains (the 12-lead synthetic records of test_ecg_detections_12lead_rhythm_beats.m)
GAINS = np.array([[1.0, 1.0, 0.2, 1.0], [1.2, 1.3, 0.3, 1.1], [0.3, 0.4, 0.2, 0.2], [-1.0, -1.1, -0.1, -0.9],
                  [0.5, 0.4, 0.1, 0.4], [0.8, 0.9, 0.3, 0.7], [0.6, -0.5, 1.5, -0.3], [0.7, 0.3, 2.0, 0.8],
                  [0.8, 0.8, 1.5, 1.0], [0.9, 1.4, 0.8, 1.2], [0.9, 1.5, 0.4, 1.1], [0.8, 1.3, 0.2, 0.9]])
FS = 500.0          # Hz
DUR_S = 10.0        # record length (s)
SINUS_RR_S = 0.8    # sinus cycle (s)
PAC_RATIO = 0.8     # RR (and PP) of the premature atrial beats over the sinus cycle
PAUSE_RATIO = 1.15  # RR after a premature atrial beat over the sinus cycle


def _synth_pac():
    """12 x samples (uV) at FS of sinus beats with a conducted premature atrial beat every fourth beat."""
    n = int(np.floor(DUR_S * FS + 1e-9))
    t = np.arange(n) / FS

    def g(c, w):
        return np.exp(-0.5 * ((t - c) / w) ** 2)

    x = np.zeros((12, n))
    rr = [1.0, 1.0, PAC_RATIO, PAUSE_RATIO]
    tb, i = 0.5, 0
    while tb < DUR_S - 0.5:
        x += GAINS[:, [0]] * 150 * g(tb - 0.16, 0.02)  # P wave
        q = -100 * g(tb - 0.02, 0.007) + 1200 * g(tb, 0.010)
        x += GAINS[:, [1]] * q + GAINS[:, [2]] * (-300 * g(tb + 0.022, 0.009)) + GAINS[:, [3]] * 300 * g(tb + 0.26,
                                                                                                         0.05)
        tb += rr[i % 4] * SINUS_RR_S
        i += 1
    return x


# ----------------------------------------------------------------------------------------------------------- 176
def test_rr_ratio_previous_follows_keep():
    fs = 100.0  # Hz
    r = [0, 100, 200, 260, 400, 500]  # samples; beat 3 (0-based) is a premature beat, not kept
    keep = [True, True, True, False, True, True]
    ratio, beat = rr_interval_series(r, fs, kind="rr_ratio", which="preceding", reference="previous", keep=keep)
    # beats 4 and 5: the previous interval has the unkept beat 3 at one end, so they have no reference
    assert beat.tolist() == [2, 3]
    assert np.allclose(ratio, [1.0, 0.6])
    ratio, beat = rr_interval_series(r, fs, kind="rr_ratio", which="following", reference="previous", keep=keep)
    assert beat.tolist() == [1, 2]
    assert np.allclose(ratio, [1.0, 0.6])
    # all beats kept: every beat with a previous interval has a reference
    ratio, beat = rr_interval_series(r, fs, kind="rr_ratio", which="preceding", reference="previous")
    assert beat.tolist() == [2, 3, 4, 5]
    assert np.allclose(ratio, [1.0, 0.6, 1400.0 / 600.0, 1000.0 / 1400.0])


# ----------------------------------------------------------------------------------------------------------- 178
@pytest.fixture(scope="module")
def pac():
    x = _synth_pac()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        d = ecg_delineate_12lead(x, FS, LEADS)
        a = atrial_activity_12lead(d, FS)
    return x, d, a


def test_p_premature_ratio(pac):
    x, d, a = pac
    clear = [3, 7, 11]  # the premature atrial beats (0-based)
    base = beat_classify_12lead(x, FS, d, LEADS, atrial=a)
    assert np.flatnonzero(base["p_clear"]).tolist() == clear
    # default: the value of premature_ratio
    same = beat_classify_12lead(x, FS, d, LEADS, atrial=a, p_premature_ratio=0.9)
    assert same["beat_class"] == base["beat_class"] and np.array_equal(same["p_clear"], base["p_clear"])
    # a P-wave limit below the PP ratio of the premature P waves: no distinct premature P wave; the RR ratios of the
    # ventricular test are unchanged
    low = beat_classify_12lead(x, FS, d, LEADS, atrial=a, p_premature_ratio=0.5)
    assert not low["p_clear"].any()
    assert np.array_equal(low["info"]["rr_ratio"], base["info"]["rr_ratio"], equal_nan=True)
    # premature_ratio alone sets both limits; p_premature_ratio decouples the atrial one
    assert not beat_classify_12lead(x, FS, d, LEADS, atrial=a, premature_ratio=0.5)["p_clear"].any()
    both = beat_classify_12lead(x, FS, d, LEADS, atrial=a, premature_ratio=0.5, p_premature_ratio=0.9)
    assert np.flatnonzero(both["p_clear"]).tolist() == clear


# ----------------------------------------------------------------------------------------------------------- 179
def test_march_low_fs_returns():
    # fs = 2 Hz: the 1-sample event difference gives a cycle of 0.5 samples, rounded to 0 (the march hung)
    out = {}
    th = threading.Thread(target=lambda: out.update(atrial_rhythm_march([1, 2], 2.0, 20)), daemon=True)
    th.start()
    th.join(5.0)
    assert not th.is_alive(), "atrial_rhythm_march did not return"
    assert not out["accepted"] and np.isnan(out["cycle_ms"]) and out["grid"].size == 0
    # no candidate cycle at all (the events 9996 ms apart, above 3 x 2000 ms): no rhythm
    out = atrial_rhythm_march([1, 4999], 500.0, 6000)
    assert not out["accepted"] and np.isnan(out["cycle_ms"]) and out["grid"].size == 0 and out["score"] == -np.inf
