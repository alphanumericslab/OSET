"""Helpers of the R-peak detection examples: beat matching against reference annotations and peak plots.

The MATLAB examples have the same helpers as local functions (score_beats, se_ppv, plot_scored_peaks,
disagreements, plot_detector_rows)."""
import itertools

import numpy as np


def score_beats(det, ref, tol):
    """(matched, false, missed, err) of the detections det against the reference beats ref.

    det and ref are sample indexes with the same origin; tol is the matching tolerance in samples.
    Each reference beat is paired with the closest detection not yet paired, if it is within tol
    (one to one). Only the detections between ref[0] - tol and ref[-1] + tol are scored, since the
    beats outside the annotated span have no reference. matched: the paired detections; false: the
    detections of the span left unpaired; missed: the reference beats left unpaired; err: matched
    detection minus reference beat (samples), one per matched beat."""
    det = np.asarray(det, dtype=int).ravel()
    ref = np.asarray(ref, dtype=int).ravel()
    det = det[(det >= ref[0] - tol) & (det <= ref[-1] + tol)]
    used = np.zeros(len(det), dtype=bool)
    missed, err = [], []
    for r in ref:
        d = np.abs(det - r).astype(float)
        d[used] = np.inf
        if len(d) and np.min(d) <= tol:
            j = int(np.argmin(d))
            used[j] = True
            err.append(det[j] - r)
        else:
            missed.append(r)
    return det[used], det[~used], np.array(missed, dtype=int), np.array(err, dtype=float)


def se_ppv(det, ref, tol):
    """Sensitivity and positive predictive value (%) of det against ref (score_beats)."""
    matched, false, missed, _ = score_beats(det, ref, tol)
    tp = len(matched)
    return 100.0 * tp / (tp + len(missed)), 100.0 * tp / max(tp + len(false), 1)


def plot_scored_peaks(ax, t, x, det, ref, tol):
    """Plot x against t with the detections det scored against ref: matched (o), false (x), missed (v)."""
    matched, false, missed, _ = score_beats(det, ref, tol)
    ax.plot(t, x, color="0.25", lw=0.8, label="ECG")
    ax.plot(t[matched], x[matched], "o", mfc="none", mec="tab:green", ms=9, mew=1.8, label="detected, matched")
    ax.plot(t[false], x[false], "x", color="tab:red", ms=10, mew=2.2, label="detected, false")
    ax.plot(t[missed], x[missed], "v", color="tab:orange", ms=10, label="reference beat missed")


def disagreements(dets, tol):
    """Groups of detections where the detectors of the list dets disagree.

    dets is a list of K arrays of sample indexes (one per detector). All the detections are sorted
    and chained into groups, two successive detections closer than tol samples being in the same
    group (one beat). Returns (n_groups, events): the number of groups and, for each group not
    found exactly once by every detector, a pair (first sample of the group, sorted list of the
    0-based numbers of the detectors that found it)."""
    idx = np.concatenate([np.asarray(d, dtype=int).ravel() for d in dets])
    lab = np.concatenate([np.full(np.size(d), k) for k, d in enumerate(dets)])
    order = np.argsort(idx, kind="stable")
    idx, lab = idx[order], lab[order]
    starts = np.concatenate([[0], np.flatnonzero(np.diff(idx) > tol) + 1, [len(idx)]])
    events = []
    for a, b in itertools.pairwise(starts):
        found = lab[a:b]
        if b - a != len(dets) or len(np.unique(found)) != len(dets):
            events.append((int(idx[a]), sorted(int(k) for k in np.unique(found))))
    return len(starts) - 1, events


def plot_detector_rows(ax, t, x, dets, names, colors, markers):
    """Plot x against t with the detections of each detector of dets as a row of markers below it.

    Row k (one per detector, top to bottom) has the marker markers[k] in colour colors[k] at the
    times t[dets[k]], with the legend entry names[k]; the rows are spaced by 15 % of the range of
    x, so that the detections of all the detectors can be compared beat by beat."""
    lo, hi = np.min(x), np.max(x)
    gap = 0.15 * (hi - lo)
    ax.plot(t, x, color="0.25", lw=0.9, label="ECG")
    for k, (d, name, color, marker) in enumerate(zip(dets, names, colors, markers)):
        d = np.asarray(d, dtype=int)
        ax.plot(t[d], np.full(len(d), lo - (k + 1) * gap), marker, color=color, ms=9, mew=2, ls="none", label=name)
    ax.set_ylim(lo - (len(dets) + 1) * gap, hi + 0.45 * (hi - lo))  # room for the rows and the legend
