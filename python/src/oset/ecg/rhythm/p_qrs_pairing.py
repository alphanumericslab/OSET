"""
p_qrs_pairing - Relation of the P waves to the QRS complexes of an ECG record: the P waves per RR interval, and
every QRS paired with the latest unused P wave that precedes it by a PR from min_pr_ms to max_pr_ms.

    out = p_qrs_pairing(p_times, qrs_times, fs, min_pr_ms, max_pr_ms)

The QRS complexes are taken in time order; each takes the latest P wave not yet used whose PR lies in the range.
A P wave goes with at most one QRS. Both PR limits are required: what PR can be conduction is the caller's choice
(e.g. a diagnostic criterion's), not this function's. The P waves per RR interval count every P wave in
(previous QRS time, this QRS time].

Times are sample indexes (0-based) at the sampling frequency fs (Hz); PR intervals are in ms; a beat without a P
wave has NaN in "p_of_beat".

Counts are NumPy one-liners on the output, e.g. the unpaired P waves ``len(out["unpaired_p"])``, the paired beats
``np.count_nonzero(~np.isnan(out["p_of_beat"]))``.

Revision History:
    2026: First release (ecg-diagnosis project, ecg_diagnosis/measure/rhythm.py)
    2026: Comments and help text

Authors:
    Reza Sameni, 2026

References:
    ecg-diagnosis project (2026), the neutral measurement layer, ecg_diagnosis/measure/rhythm.py.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from ._rhythm_common import MS_PER_S, NAN, check_fs, p_per_rr, series, vec


def p_qrs_pairing(p_times, qrs_times, fs, min_pr_ms, max_pr_ms):
    """P waves per RR interval and the P-to-QRS pairing.

    Each QRS, in time order, takes the latest P wave not yet used whose PR lies in [min_pr_ms, max_pr_ms]; see the
    module help.

    Parameters
    ----------
    p_times : array_like
        Sample indexes of all P waves (conducted or not), increasing.
    qrs_times : array_like
        Sample indexes of the QRS complexes (onsets or R peaks, as the caller chooses; the PR limits are in the
        same sense), increasing.
    fs : float
        Sampling frequency (Hz).
    min_pr_ms, max_pr_ms : float
        The PR range (ms) of a P wave that goes with a QRS.

    Returns
    -------
    out : dict
        Fixed keys: "p_per_rr" and "p_per_rr_beat" (for every beat after the first, the P waves after the
        previous QRS time and up to this one, and the beat index), "p_of_beat" (per QRS the index of its P wave,
        NaN when it has none), "pr" and "pr_beat" (PR in ms of the paired beats, and their indexes),
        "unpaired_p" (P waves that go with no QRS) and "beats_without_p".

    See Also
    --------
    oset.ecg.rhythm.av_conduction_pattern : the AV conduction pattern of a record, with its thresholds.

    References
    ----------
    ecg-diagnosis project (2026), ecg_diagnosis/measure/rhythm.py (p_per_rr, pair_p_to_qrs).
    """
    fs = check_fs(fs)
    p, q = vec(p_times), vec(qrs_times)
    # P waves in every RR interval, the RR interval belonging to the beat that ends it.
    per, per_beat = series(p_per_rr(p, q))
    # Greedy pairing in QRS order: the latest unused P wave with a PR in [min_pr_ms, max_pr_ms]; it is then used. The
    # P wave that conducts a QRS is the last one before it that can reach the ventricles; greedy in time order gives
    # each P wave to at most one QRS.
    used, p_of_beat, pairs = set(), [], []
    for i, qt in enumerate(q):
        best = None
        for j, pt in enumerate(p):
            pr = (qt - pt) * MS_PER_S / fs
            if j not in used and min_pr_ms <= pr <= max_pr_ms:
                best = (j, pr)  # P times ascend, so the last match is the latest P
        p_of_beat.append(best[0] if best is not None else None)
        if best is not None:
            used.add(best[0])
            pairs.append((i, best[1]))
    # Indexes are 0-based: "p_of_beat" holds P-wave indexes (float so that NaN can mark a beat without one).
    pr, pr_beat = series(pairs)
    return {"p_per_rr": per, "p_per_rr_beat": per_beat,
            "p_of_beat": np.array([NAN if b is None else b for b in p_of_beat], dtype=float),
            "pr": pr, "pr_beat": pr_beat,
            "unpaired_p": np.array([j for j in range(len(p)) if j not in used], dtype=int),
            "beats_without_p": np.array([i for i, b in enumerate(p_of_beat) if b is None], dtype=int)}
