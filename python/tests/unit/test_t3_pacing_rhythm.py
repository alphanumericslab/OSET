"""Regression tests of the 2026-12-22 review items 164 (pace_spike_classify: a spike inside the QRS of a beat is
attached to no beat) and 177 (beat_class_rhythm: a dominant-shape beat after a premature beat is not tested for
lateness, so ventricular bigeminy without P-wave data keeps its sinus beats 'dominant'). Mirrored in MATLAB by
matlab/tests/unit/test_t3_pacing_rhythm.m.

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.ecg.pacing.pace_spike_classify import pace_spike_classify
from oset.ecg.rhythm.beat_class_rhythm import beat_class_rhythm

FS_PACE = 500.0  # Hz
R_PACE = [1000, 1175]  # 0-based R peaks (RR 350 ms, below max_lead_ms = 400 ms)
Q_PACE = [980, 1155]  # 0-based QRS onsets, 40 ms before the R peaks


def test_spike_inside_qrs_is_unattached():
    # Item 164 reproducer: 30 ms after the first QRS onset, 10 ms before its R peak; it was 'atrial' of beat 2.
    chamber, beat_of, beat_paced = pace_spike_classify([995], R_PACE, FS_PACE, qrs_onsets=Q_PACE)
    assert chamber == ["unknown"]
    assert beat_of.tolist() == [-1]
    assert beat_paced == [None, None]
    # Up to after_ms after the R peak the spike is still inside the QRS.
    assert pace_spike_classify([1005], R_PACE, FS_PACE, qrs_onsets=Q_PACE)[1].tolist() == [-1]


def test_spikes_outside_qrs_unchanged():
    # Within after_ms after the QRS onset (pseudo-fusion): ventricular stimulus of that beat.
    chamber, beat_of, _ = pace_spike_classify([983], R_PACE, FS_PACE, qrs_onsets=Q_PACE)
    assert chamber == ["ventricular"] and beat_of.tolist() == [0]
    # 10 ms before the second QRS onset: ventricular stimulus of beat 2; 200 ms before it: atrial.
    chamber, beat_of, beat_paced = pace_spike_classify([1050, 1150], R_PACE, FS_PACE, qrs_onsets=Q_PACE)
    assert chamber == ["atrial", "ventricular"] and beat_of.tolist() == [1, 1] and beat_paced == [None, "av"]
    # Without QRS onsets the rule does not apply: the spike 10 ms before the first R peak belongs to beat 1.
    chamber, beat_of, _ = pace_spike_classify([995], R_PACE, FS_PACE)
    assert chamber == ["ventricular"] and beat_of.tolist() == [0]
    # A beat with an unknown onset (NaN) next to one with a known onset.
    _, beat_of, _ = pace_spike_classify([995], R_PACE, FS_PACE, qrs_onsets=[np.nan, 1155])
    assert beat_of.tolist() == [0]


FS_RHY = 1000.0  # Hz
QRS_N_MS, QRS_V_MS = 90.0, 150.0


def _bigeminy(n_pairs=8, coupling_ms=500.0, pause_ms=1100.0):
    rr = np.tile([coupling_ms, pause_ms], n_pairs)   # N V N V ... N V N
    r = np.concatenate(([500.0], 500.0 + np.cumsum(rr))) * FS_RHY / 1000.0
    nb = r.size
    dom = np.arange(nb) % 2 == 0
    qrs = np.where(dom, QRS_N_MS, QRS_V_MS)
    return r, dom, qrs


def test_bigeminy_without_p_waves_keeps_sinus_beats_dominant():
    # Item 177 reproducer: every post-pause sinus beat was 'junctional_escape' (ratio 1100 / 800 = 1.375 > 1.2).
    r, dom, qrs = _bigeminy()
    cls, info = beat_class_rhythm(r, FS_RHY, dom, qrs)
    assert all(c == "dominant" for c, d in zip(cls, dom) if d)
    assert all(c == "ventricular_premature" for c, d in zip(cls, dom) if not d)
    assert np.all(info["rr_ratio"][2::2] > 1.2)   # still late against the fallback reference; the pause explains it


def test_escape_after_non_premature_beat_still_detected():
    # Regular dominant rhythm (800 ms), then a 1100 ms pause after an on-time dominant beat, no P-wave data.
    rr = [800.0] * 6 + [1100.0] + [800.0] * 4
    r = np.concatenate(([500.0], 500.0 + np.cumsum(rr))) * FS_RHY / 1000.0
    nb = r.size
    cls, _ = beat_class_rhythm(r, FS_RHY, np.ones(nb, bool), np.full(nb, QRS_N_MS))
    assert cls[7] == "junctional_escape"
    assert all(c == "dominant" for i, c in enumerate(cls) if i != 7)
