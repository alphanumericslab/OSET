"""Unit tests of the ECG functions from the ecg-diagnosis project, ported from its tests/delineate/test_atrial_round_r93.py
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


EARLY = 5


PAC_PR_DELTA_MS = 60.0


def _beats(rr_ms):
    return np.round(np.concatenate([[FIRST_R_MS], FIRST_R_MS + np.cumsum(rr_ms)]) * FS / 1000.0).astype(int)


def test_premature_beat_with_sinus_like_p_and_longer_pr_is_atrial_premature():
    rr = [800.0, 800.0, 800.0, 800.0, 560.0, 1040.0, 800.0, 800.0, 800.0]   # ms, an early beat 5
    long_pr_ms = 240.0              # ms, premature, P like the sinus P, PR 80 ms longer
    near_pr_ms = 180.0              # ms, within 60 ms of the sinus PR
    r = _beats(rr)
    nb = r.size
    dom, qrs, pr, pc = np.ones(nb, bool), np.full(nb, DOM_QRS_MS), np.full(nb, PR_MS), np.full(nb, P_CORR)
    pr[EARLY] = long_pr_ms                          # premature, P like the sinus P, PR 80 ms longer
    assert beat_class_rhythm(r, FS, dom, qrs, pr, pc)[0][EARLY] == "dominant"                 # former reading
    assert beat_class_rhythm(r, FS, dom, qrs, pr, pc, pac_pr_delta_ms=PAC_PR_DELTA_MS)[0][EARLY] == "atrial_premature"
    pr[EARLY] = near_pr_ms                          # within 60 ms: stays dominant
    assert beat_class_rhythm(r, FS, dom, qrs, pr, pc, pac_pr_delta_ms=PAC_PR_DELTA_MS)[0][EARLY] == "dominant"


def test_markedly_premature_beat_option():
    rr = [800.0, 800.0, 800.0, 800.0, 480.0, 1120.0, 800.0, 800.0, 800.0]   # ms, a markedly early beat 5
    marked_ratio = 0.8              # ratio, the prematurity of a markedly premature beat
    r = _beats(rr)
    nb = r.size
    dom, qrs, pr, pc = np.ones(nb, bool), np.full(nb, DOM_QRS_MS), np.full(nb, PR_MS), np.full(nb, P_CORR)
    assert beat_class_rhythm(r, FS, dom, qrs, pr, pc)[0][EARLY] == "dominant"                 # default: off
    assert beat_class_rhythm(r, FS, dom, qrs, pr, pc, pac_marked_ratio=marked_ratio)[0][EARLY] == "atrial_premature"
