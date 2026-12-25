"""One-to-one matching of reference events and detected events within a stated tolerance.

``match`` pairs reference events with detections one to one so that the number of pairs within the tolerance is the
largest possible and, among such pairings, the sum of |detection - reference| is the smallest (an optimal
assignment, ``scipy.optimize.linear_sum_assignment``). A greedy closest-first rule can pair fewer events than exist:
with references [0, 10], detections [6, 17] and a tolerance of 7, closest-first pairs 10 with 6 and leaves 0 and 17
unmatched, while two pairs exist (0-6, 10-17). Every reference event ends as matched or missed and every detection
as matched or false, so no event is dropped silently (``check_counts``).

The events are cut into independent groups first (consecutive events, references and detections together, further
apart than the tolerance cannot share a pair), so each assignment problem is small.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
from scipy.optimize import linear_sum_assignment


def match(ref, det, tol):
    """Optimal one-to-one pairs (i, j) of reference ref[i] and detection det[j] with |det[j] - ref[i]| <= tol.

    Parameters
    ----------
    ref, det : array_like
        Reference and detected event times (any unit, the same as tol).
    tol : float
        Matching tolerance.

    Returns
    -------
    pairs : list of (int, int)
        Sorted by reference index.
    missed : list of int
        Reference indexes not matched.
    false : list of int
        Detection indexes not matched.
    """
    ref = np.asarray(ref, float).ravel()
    det = np.asarray(det, float).ravel()
    pairs = []
    if ref.size and det.size:
        # Merge both event lists in time; a gap larger than tol separates groups that cannot interact.
        t = np.concatenate([ref, det])
        is_det = np.r_[np.zeros(ref.size, bool), np.ones(det.size, bool)]
        idx = np.r_[np.arange(ref.size), np.arange(det.size)]
        o = np.argsort(t, kind="stable")
        cuts = np.flatnonzero(np.diff(t[o]) > tol) + 1
        for g in np.split(o, cuts):
            gr, gd = idx[g][~is_det[g]], idx[g][is_det[g]]
            if not gr.size or not gd.size:
                continue
            d = np.abs(det[gd][None, :] - ref[gr][:, None])
            ok = d <= tol
            # A pair within tol costs |d| - big, any other pair 0: the assignment first maximizes the number of
            # pairs within tol, then minimizes their total distance.
            big = 1.0 + float(d[ok].sum()) if ok.any() else 1.0
            r, c = linear_sum_assignment(np.where(ok, d - big, 0.0))
            pairs += [(int(gr[a]), int(gd[b])) for a, b in zip(r, c) if ok[a, b]]
    pairs.sort()
    mr = {i for i, _ in pairs}
    md = {j for _, j in pairs}
    return pairs, [i for i in range(ref.size) if i not in mr], [j for j in range(det.size) if j not in md]


def check_counts(n_ref, n_det, pairs, missed, false):
    """Raise when a reference event or a detection is neither matched nor counted (a silent drop)."""
    if len(pairs) + len(missed) != n_ref or len(pairs) + len(false) != n_det:
        raise AssertionError(f"matching counts: {len(pairs)} matched + {len(missed)} missed != {n_ref} references, "
                             f"or + {len(false)} false != {n_det} detections")
