"""
lsim_fit_detect - Detects the on/off transition of every beat segment with a two-channel latent
structure influence model (LSIM).

Revision History:
    2024: First release (MATLAB)
    2026: Python implementation
    2026: Both transition estimates are returned (each column held the same one, as in
        MATLAB); a failed decoding is retried with a model trained on that beat alone (the
        MATLAB retry always failed, so such beats stayed NaN)

Authors:
    Sajjad Karimi, Reza Sameni, 2024

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.generic.machine_learning.em_lsim import em_lsim
from oset.generic.machine_learning.im_para_eqhmm import im_para_eqhmm
from oset.generic.machine_learning.viterbi_chmm import viterbi_chmm

_EXTRA = {"sigma_diag": 1, "plot": 0, "check_convergence": 1, "time_series": 0, "left2right": 1}


def _beats(x):
    """Beat segments as a list of 2 x n arrays (a 2 x B nested list, MATLAB's 2 x B cell, is
    accepted too)."""
    if len(x) == 2 and isinstance(x[0], (list, tuple)):
        return [np.vstack([np.ravel(a), np.ravel(b)]) for a, b in zip(x[0], x[1])]
    return [np.atleast_2d(np.asarray(b, dtype=float)) for b in x]


def _var(v):
    return np.var(v, ddof=1) if v.size > 1 else 0.0


def _init_lsim(init_1, init_2):
    """Initial two-state, two-channel LSIM (local function init_lsim of the MATLAB version).

    Each state's Gaussian is set to the sample mean and variance of the feature samples given for that state
    (pooled over the beats); the left-to-right transition matrices stay in state 1 with probability N/(N+1), N
    being the mean number of state-1 samples per beat rounded up; the chains start in state 1 and the coupling weights are
    uniform.
    """
    T = len(init_1)
    s1 = np.hstack([np.atleast_2d(np.asarray(a, dtype=float)) for a in init_1])
    s2 = np.hstack([np.atleast_2d(np.asarray(a, dtype=float)) for a in init_2])
    n_avg = np.ceil(s1.shape[1] / T)
    tr = np.array([[n_avg, 1.0], [0.0, 1.0]])
    tr = tr / tr.sum(axis=1, keepdims=True)
    gmm = [[{"P": np.array([1.0]), "sigma": [np.array([_var(s[ch])])], "mu": [np.array([np.mean(s[ch])])]}
            for s in (s1, s2)] for ch in range(2)]
    return {"transition_matrices_IM_cell": [[tr, tr], [tr, tr]],
            "pi_0_lsim": [np.array([1.0, 0.0]), np.array([1.0, 0.0])],
            "coupling_tetha_IM": np.array([[0.5, 0.5], [0.5, 0.5]]),
            "gmm_para_lsim": gmm}


def _clamp(gmm, type_det):
    """Constrain the low-activity state of QRS on/off detection (as the MATLAB version).

    The state before the onset (after the end) is forced to a mean below 1/5 and a variance below 1/2 of the QRS
    state, so that EM cannot swap or merge the two regimes. Modifies ``gmm`` in place.
    """
    if "on" in type_det and "qrs" in type_det:
        a, b = 0, 1
    elif "off" in type_det and "qrs" in type_det:
        a, b = 1, 0
    else:
        return
    for ch in range(2):
        g = gmm[ch]
        g[a]["mu"][0] = np.minimum(g[b]["mu"][0] / 5, g[a]["mu"][0])
        g[a]["sigma"][0] = np.minimum(g[b]["sigma"][0] / 2, g[a]["sigma"][0])


def _transition(X, type_det):
    """Both transition samples (1-based) of a decoded state sequence; None if a state is missing.

    Joint state 1 is (1, 1) and 4 is (2, 2); the two estimates bracket the boundary from both sides.
    """
    four = np.flatnonzero(X == 4)
    ones = np.flatnonzero(X == 1)
    if four.size == 0 or ones.size == 0:
        return None
    if "on" in type_det:  # first sample of (2, 2); the sample after the last one of (1, 1)
        return four[0] + 1, ones[-1] + 2
    if "off" in type_det:  # the sample before the first one of (2, 2); last sample of (1, 1)
        return four[0], ones[-1] + 1
    return None


def lsim_fit_detect(obs_seqment_beats, type_det, init_state_1, init_state_2):
    """On/off transition of every beat segment, by an LSIM fitted to each beat.

    Before the boundary both feature channels are in one regime and after it in the other, so
    each channel is a two-state, left-to-right Markov chain with one Gaussian per state, the two
    chains being coupled through the LSIM influence matrix. For every beat, this two-channel
    (difference and standard deviation features), two-state LSIM is initialized from the feature
    samples given for each state (init_state_1, init_state_2),
    trained by EM (em_lsim, 5 iterations; on failure, with the 5 neighboring beats on each
    side), converted to its equivalent HMM (im_para_eqhmm) and decoded (viterbi_chmm). The
    two transition estimates of each beat are, for 'on' detections, the first sample of the
    joint state (2, 2) and the sample after the last one of (1, 1); for 'off' detections, the
    sample before the first one of (2, 2) and the last sample of (1, 1).

    Parameters
    ----------
    obs_seqment_beats : list of array_like
        2 x n_b feature segment of every beat (difference and standard deviation features).
    type_det : str
        'qrson', 'qrsoff', 'on' or 'off'. For 'qrson'/'qrsoff', the low-activity state is
        constrained to a mean below 1/5 and a variance below 1/2 of the other state.
    init_state_1, init_state_2 : list of array_like
        2 x m samples of every beat used to initialize the first and second states.

    Returns
    -------
    viterbi_trans_detection : ndarray
        B x 2 transition samples (1-based positions in the beat segments, as in MATLAB; NaN when
        the decoding fails): for 'on' detections, the first sample of the joint state (2, 2)
        and the sample after the last one of (1, 1); for 'off' detections, the sample before
        the first one of (2, 2) and the last sample of (1, 1).
    """
    # Two states per channel, one Gaussian per state; every chain starts in state 1.
    beats = _beats(obs_seqment_beats)
    B = len(beats)
    S, K = np.array([2, 2]), np.array([1, 1])
    init_1 = list(init_state_1)
    init_2 = list(init_state_2)
    pi0 = [np.array([1.0, 0.0]), np.array([1.0, 0.0])]
    # One LSIM per beat (5 EM iterations), converted to its equivalent HMM over the 4 joint states.
    models = []
    for b in range(B):
        try:
            obs = [[beats[b][0:1]], [beats[b][1:2]]]
            res = em_lsim(obs, S, K, 5, _EXTRA, _init_lsim(init_1[b:b + 1], init_2[b:b + 1]))
        except Exception:  # noqa: BLE001 (MATLAB catch: retry with the neighboring beats)
            idx = [i for i in range(b - 5, b + 6) if 0 <= i < B]
            obs = [[beats[i][0:1] for i in idx], [beats[i][1:2] for i in idx]]
            res = em_lsim(obs, S, K, 5, _EXTRA, _init_lsim([init_1[i] for i in idx],
                                                            [init_2[i] for i in idx]))
        _, coupling, trans, gmm = res[:4]
        _clamp(gmm, type_det)
        models.append(im_para_eqhmm(pi0, gmm, coupling, trans)[:4])

    # Viterbi decoding of every beat; on failure, retrain on that beat alone (10 EM iterations) and decode again.
    out = np.full((B, 2), np.nan)
    for p in range(B):
        Y = [beats[p]]
        try:
            _, X = viterbi_chmm(*models[p], Y)
            tr = _transition(X, type_det)
            if tr is None:
                raise ValueError("no transition")
            out[p] = tr
        except Exception:  # noqa: BLE001 (MATLAB catch: retry with a model of this beat alone)
            try:
                obs = [[beats[p][0:1]], [beats[p][1:2]]]
                _, coupling, trans, gmm = em_lsim(obs, S, K, 10, _EXTRA,
                                                  _init_lsim(init_1[p:p + 1], init_2[p:p + 1]))[:4]
                _, X = viterbi_chmm(*im_para_eqhmm(pi0, gmm, coupling, trans)[:4], Y)
                tr = _transition(X, type_det)
                if tr is not None:
                    out[p] = tr
            except Exception:  # noqa: BLE001, S110 (the beat stays NaN)
                pass
    return out
