"""Unit tests of oset.ecg.morphology and oset.ecg.features.ecg_frontal_axis on synthetic beats, ported from the
ecg-diagnosis project (tests/delineate/test_morphology.py).

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

import numpy as np
import pytest

from oset.ecg.features.ecg_frontal_axis import ecg_frontal_axis
from oset.ecg.morphology.precordial_transition import precordial_transition
from oset.ecg.morphology.qrs_delta_wave import qrs_delta_wave
from oset.ecg.morphology.terminal_qrs_notch_slur import terminal_qrs_notch_slur
from oset.ecg.morphology.wave_notches import wave_notches

FS = 500.0


N = 600


T = np.arange(N) * 1000.0 / FS


QRS_ON = 228


QRS_OFF = 270


SQRT3 = np.sqrt(3)


def g(amp, mu, sd):
    """A Gaussian wave of amplitude `amp` (µV), peak at `mu` (ms) and SD `sd` (ms) on the beat's time axis T."""
    return amp * np.exp(-0.5 * ((T - mu) / sd) ** 2)


def normal_beat(r=1000.0, t=300.0):
    """P at 300 ms, QRS 456-540 ms (q, R at 500 ms, s), T at 760 ms; `r`: R amplitude (µV), `t`: T amplitude (µV)."""
    return g(amp=120, mu=300, sd=18) + g(amp=-80, mu=480, sd=6) + g(amp=r, mu=500, sd=9) \
        + g(amp=-150, mu=520, sd=6) + g(amp=t, mu=760, sd=45)


def test_frontal_axis_and_transition():
    down_deg = 90.0                 # deg, aVF only
    left_up_deg = -45.0             # deg, I = 1, aVF = -√3/2
    r_uv = [100, 300, 800, 1200]    # µV, R in V1..V4
    s_uv = [-900, -900, -400, -200]  # µV, S in V1..V4: the transition between V2 and V3
    r2_uv = [100, 500, 800, 1200]   # µV, R in V1..V4
    s2_uv = [-900, -520, -400, -200]  # µV, S in V1..V4: the transition at V2
    r3_uv = [900, 1000, 1000, 1000]  # µV, R in V1..V4
    s3_uv = [-100, -100, -100, -100]  # µV, S in V1..V4: the transition before V1
    r4_uv = [100, 100, 100, 100]    # µV, R in V1..V4
    s4_uv = [-900, -900, -900, -900]  # µV, S in V1..V4: the transition after V4
    assert ecg_frontal_axis(1.0, 0.0) == pytest.approx(0.0)
    assert ecg_frontal_axis(0.0, 1.0) == pytest.approx(down_deg)
    assert ecg_frontal_axis(1.0, -SQRT3 / 2) == pytest.approx(left_up_deg)
    assert np.isnan(ecg_frontal_axis(0.0, 0.0))
    assert precordial_transition(r_uv, s_uv) == "V2-V3"
    assert precordial_transition(r2_uv, s2_uv) == "at V2"
    assert precordial_transition(r3_uv, s3_uv) == "before V1"
    assert precordial_transition(r4_uv, s4_uv) == "after V4"


def test_delta_wave_test_slurred_vs_steep():
    ramp_from_ms = 440              # ms, start of the slurred upstroke
    ramp_ms = 50.0                  # ms, its duration
    ramp_uv = 200.0                 # µV, its height
    ramp_end_ms = 540               # ms, the ramp is cut at the QRS end
    slur_qrs_on = 220               # samples, QRS onset of the slurred beat (440 ms)
    steep = normal_beat()
    r = qrs_delta_wave(steep, FS, QRS_ON, QRS_OFF)
    assert r["present"] is False
    # slurred upstroke: a 50 ms ramp to 200 µV under a 1 mV R wave
    ramp = np.clip((T - ramp_from_ms) / ramp_ms, 0, 1) * ramp_uv * (T < ramp_end_ms) + g(amp=1000, mu=510, sd=8)
    r = qrs_delta_wave(ramp, FS, slur_qrs_on, QRS_OFF)
    assert r["present"] is True and r["polarity"] == 1 and r["amp_uV"] > 0


def test_wave_notches_notch_and_slur():
    win_from, win_to = 230, 285     # samples, the search window (460-570 ms)
    interval_ms = 30                # ms, the distance between the two peaks
    interval_tol_ms = 4             # ms, accepted error
    x = g(amp=800, mu=500, sd=8) + g(amp=700, mu=530, sd=8)       # two peaks: a notched positive wave
    r = wave_notches(x, FS, win_from, win_to, +1, 0.0)
    assert len(r["notches"]) == 1 and r["notches"][0]["interval_ms"] == pytest.approx(interval_ms,
                                                                                     abs=interval_tol_ms)
    assert wave_notches(g(amp=800, mu=500, sd=8), FS, win_from, QRS_OFF, +1, 0.0)["notches"] == []


def test_terminal_notch():
    win_from, win_to = 230, 268     # samples, the QRS window (460-536 ms)
    jp_min_uv = 100                 # µV, the J-wave height expected above
    x = g(amp=1000, mu=500, sd=8) + g(amp=150, mu=528, sd=4)      # J wave on the end of the R downslope
    r = terminal_qrs_notch_slur(x, FS, win_from, win_to)
    assert r["kind"] == "notch" and r["jp_uV"] > jp_min_uv
    assert terminal_qrs_notch_slur(g(amp=1000, mu=500, sd=8), FS, win_from, win_to)["kind"] == "none"
