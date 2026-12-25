"""Unit tests of the ECG functions from the ecg-diagnosis project, ported from its tests/delineate/test_beats.py
(the tests that need the ecg_diagnosis package or external records stay there).

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.ecg.rhythm.beat_class_rhythm import beat_class_rhythm

FS = 500.0


FIRST_R_MS = 200.0


DOM_QRS_MS = 90.0


PR_MS = 160.0


P_CORR = 0.95


WIDE_QRS_MS = 150.0


def _beats(rr_ms):
    return np.round(np.concatenate([[FIRST_R_MS], FIRST_R_MS + np.cumsum(rr_ms)]) * FS / 1000.0).astype(int)


def test_classes_by_timing_shape_and_p_wave():
    #: ms, sinus 800 ms with a PVC (500 + 1100), a PAC (520 + 1080) and a late beat (1300)
    rr = [800.0, 800.0, 800.0, 800.0, 500.0, 1100.0, 800.0, 800.0, 520.0, 1080.0, 800.0, 800.0, 1300.0, 800.0]
    pvc, pac, escape = 5, 9, 13     # indices of the PVC, the PAC and the escape beat
    other_p_corr = 0.3              # unitless, P-template match of a P wave of another morphology
    r = _beats(rr)
    nb = r.size
    dom = np.ones(nb, bool)
    qrs = np.full(nb, DOM_QRS_MS)
    pr = np.full(nb, PR_MS)
    pc = np.full(nb, P_CORR)
    # beat 5: early, wide, other shape, no P wave -> ventricular premature
    dom[pvc], qrs[pvc], pr[pvc], pc[pvc] = False, WIDE_QRS_MS, np.nan, np.nan
    # beat 9: early, dominant shape, P wave of another morphology -> atrial premature
    pc[pac] = other_p_corr
    # beat 13: late, no P wave -> junctional escape
    pr[escape], pc[escape] = np.nan, np.nan
    cls, info = beat_class_rhythm(r, FS, dom, qrs, pr, pc)
    assert cls[pvc] == "ventricular_premature"
    assert cls[pac] == "atrial_premature"
    assert cls[escape] == "junctional_escape"
    assert all(cls[i] == "dominant" for i in range(nb) if i not in (pvc, pac, escape))
    assert info["dominant_qrs_ms"] == DOM_QRS_MS


def test_interpolated_paced_and_fibrillation():
    rr = [800.0, 800.0, 800.0, 800.0, 400.0, 450.0, 800.0, 800.0, 800.0, 800.0]   # ms, an interpolated PVC
    pvc = 5                         # index of the interpolated PVC
    paced_beat = 8                  # index of a paced beat
    pvc_qrs_ms = 160.0              # ms, its QRS duration
    r = _beats(rr)
    nb = r.size
    dom = np.ones(nb, bool)
    qrs = np.full(nb, DOM_QRS_MS)
    dom[pvc], qrs[pvc] = False, pvc_qrs_ms
    pr = np.where(np.arange(nb) == pvc, np.nan, PR_MS)
    paced = [None] * nb
    paced[paced_beat] = "ventricular"
    cls, _ = beat_class_rhythm(r, FS, dom, qrs, pr, None, paced)
    assert cls[pvc] == "ventricular_interpolated"
    assert cls[paced_beat] == "ventricular_paced"
    # in fibrillation the P-wave rules do not apply: an early dominant beat stays dominant
    cls2, _ = beat_class_rhythm(r, FS, np.ones(nb, bool), np.full(nb, DOM_QRS_MS), None, None, None, "fibrillation")
    assert set(cls2) == {"dominant"}


def test_first_beat_wide_with_pause_is_ventricular_premature():
    rr = [1150.0, 800.0, 800.0, 800.0, 800.0, 800.0, 800.0, 800.0, 800.0]   # ms, a pause after the first beat
    r = _beats(rr)
    nb = r.size
    dom = np.ones(nb, bool)
    qrs = np.full(nb, DOM_QRS_MS)
    pr = np.full(nb, PR_MS)
    dom[0], qrs[0], pr[0] = False, WIDE_QRS_MS, np.nan
    cls, _ = beat_class_rhythm(r, FS, dom, qrs, pr, np.full(nb, P_CORR))
    assert cls[0] == "ventricular_premature"
    cls2, _ = beat_class_rhythm(r, FS, dom, qrs, pr, np.full(nb, P_CORR), first_beat_pause=False)
    assert cls2[0] == "unclassified"


def test_aberrant_needs_a_distinct_premature_p_wave():
    rr = [800.0, 800.0, 800.0, 800.0, 520.0, 1080.0, 800.0, 800.0, 800.0]   # ms, an early beat 5
    early = 5                       # index of the early beat
    aberrant_qrs_ms = 140.0         # ms, its QRS duration
    premature_p_corr = 0.2          # unitless, the P-template match of its (distinct) P wave
    r = _beats(rr)
    nb = r.size
    dom = np.ones(nb, bool)
    dom[early] = False
    qrs = np.where(dom, DOM_QRS_MS, aberrant_qrs_ms)
    pr = np.full(nb, PR_MS)
    pc = np.where(dom, P_CORR, premature_p_corr)
    cls, _ = beat_class_rhythm(r, FS, dom, qrs, pr, pc)
    assert cls[early] == "aberrant"
    clear = np.ones(nb, bool)
    clear[early] = False              # the "P wave" lies on the preceding T wave
    cls2, _ = beat_class_rhythm(r, FS, dom, qrs, pr, pc, p_clear=clear)
    assert cls2[early] == "ventricular_premature"
