"""
ecg_beat_points_template - Fiducial points of every beat of a record by template
matching to a delineated template beat (multilead).

The beats of one shape cluster share the template (their median beat) whose points
were delineated on the template itself. For each beat and each wave (P, QRS, T), the
multilead segment of the template around the wave is matched to the beat by the
normalized cross-correlation over a lag range; the wave's points in the beat are
the template's points shifted by the best lag. The QRS lag range is small (the
beats are aligned on their R peaks); the P lag range is narrow too (the PR interval
of conducted beats changes little from beat to beat; a wide range lets the match
follow a P wave that is not locked to the QRS, as in AV dissociation, and fakes a
constant PR); the T lag range follows the QT change with the RR. The best
correlation of every wave is returned, so a caller can judge the match (e.g. a P
wave that is matched poorly is no evidence of a conducted P wave).
A wave whose best correlation is below `min_corr` is not delineated in that beat
(its keys are left out), and so is a wave for which no lag fits in the record,
whatever `min_corr` (even -inf); a wave absent from the template (None) is absent
(None) in every beat of the cluster. The varying key set is deliberate: a left-out
name is "not delineated", None is "absent". All sample indices are 0-based.

Revision History:
    2026: First release (ecg-diagnosis project); the lag ranges and the minimum correlation are parameters
    2026: A wave for which no lag fits in the record is not matched whatever min_corr (with min_corr = -inf
        its points were written at lag 0)
    2026 (v5.1.0): a single channel given as a column (n x 1) array is one channel, for x and template (it matched
        no wave, silently)

Authors:
    Reza Sameni, 2026

References:
    Template matching of a delineated representative beat; the lag ranges and the
    minimum correlation are parameters. See also Laguna P, Jane R, Caminal P.
    Automatic detection of wave boundaries in multilead ECG signals: validation with
    the CSE database. Comput Biomed Res 1994;27(1):45-60. doi:10.1006/cbmr.1994.1006

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

#: the points of each wave; a wave is matched as one multilead segment spanning its points
WAVES = {"p": ("p_onset", "p_peak", "p_offset"),
         "qrs": ("qrs_onset", "qrs_offset"),
         "t": ("t_onset", "t_peak", "t_offset")}


def _ncc(a, b):
    """Normalized cross-correlation of two multilead segments (channels x samples, same shape).

    Each channel's mean is removed, then the correlation is taken over all channels and samples together, so the
    leads with the larger deflections weigh more. Returns a float in [-1, 1]; -1.0 (the worst match) when either
    segment is flat.
    """
    a = a - a.mean(axis=1, keepdims=True)
    b = b - b.mean(axis=1, keepdims=True)
    da, db = np.sqrt(np.sum(a * a)), np.sqrt(np.sum(b * b))
    if da == 0 or db == 0:
        return -1.0
    return float(np.sum(a * b) / (da * db))


def ecg_beat_points_template(x, fs, positions, template, center, template_points, lag_ms=None, margin_ms=20.0,
                             min_corr=0.6):
    """Points of every beat by matching a delineated template.

    For each beat and wave, the template's segment from the wave's first point - `margin_ms` to its last point +
    `margin_ms` is compared with the beat at every lag within +/- `lag_ms[wave]`; the wave's points move by the lag of
    the largest normalized cross-correlation.

    Parameters
    ----------
    x : array_like
        ECG (channels x samples; any amplitude unit: the match is a normalized correlation), the
        signal the template was built from. A vector (1-D, 1 x n or n x 1) is one channel.
    fs : float
        Sampling frequency (Hz).
    positions : array_like of int
        0-based alignment sample of every beat (the sample that corresponds to ``center``).
    template : array_like
        Channels x samples template beat (units of x). A vector is one channel, either orientation.
    center : int
        Alignment sample of the template.
    template_points : dict
        {name: index on the template, or None} (p_onset, p_peak, p_offset, qrs_onset,
        qrs_offset, t_onset, t_peak, t_offset; any subset).
    lag_ms : dict, optional
        Lag range per wave (ms): default {"p": 20, "qrs": 10, "t": 50}.
    margin_ms : float, optional
        The matched segment extends this far beyond the wave's onset and offset (ms). Default 20.
    min_corr : float, optional
        Minimum normalized cross-correlation (unitless) to accept a match. Default 0.6.

    Returns
    -------
    points : list of dict
        Per beat, {name: sample index in the record, or None}; names of waves not matched
        are left out.
    corr : list of dict
        Per beat, {wave: best correlation} (-inf when no lag fits in the record); waves
        absent from the template are left out.
    """
    # A vector (1-D, 1 x n or n x 1) is one channel, as in the MATLAB version.
    x = np.asarray(x, dtype=float)
    x = x.reshape(1, -1) if x.ndim == 1 or x.shape[1] == 1 else x
    tpl = np.asarray(template, dtype=float)
    tpl = tpl.reshape(1, -1) if tpl.ndim == 1 or tpl.shape[1] == 1 else tpl
    n = x.shape[1]
    # Lag ranges (ms): narrow for the R-aligned QRS and the PR-locked P wave, wider for the T wave, whose timing
    # follows the QT change with the RR.
    lags = {"p": 20.0, "qrs": 10.0, "t": 50.0}
    lags.update(lag_ms or {})
    ms = lambda v: int(np.round(v * fs / 1000.0))     # ms -> samples
    m = ms(margin_ms)
    out, cors = [], []
    for pos in np.asarray(positions, dtype=int).ravel():
        pts, cc = {}, {}
        # Template sample t corresponds to record sample t + off at lag 0.
        off = int(pos) - int(center)
        for w, names in WAVES.items():
            given = [k for k in names if k in template_points]
            # A wave not delineated on the template is not delineated in the beats either.
            if not given:
                continue
            # A wave absent from the template is absent in every beat of the cluster.
            if any(template_points[k] is None for k in given):
                for k in given:
                    pts[k] = None
                continue
            # The template's segment: the wave's points plus the margin, inside the template.
            a = max(0, min(template_points[k] for k in given) - m)
            b = min(tpl.shape[1] - 1, max(template_points[k] for k in given) + m)
            seg = tpl[:, a:b + 1]
            # Best lag by normalized cross-correlation; lags that put the segment outside the record are skipped.
            L = ms(lags[w])
            best, bl, evaluated = -np.inf, 0, False
            for lag in range(-L, L + 1):
                lo, hi = a + off + lag, b + off + lag
                if lo < 0 or hi >= n:
                    continue
                evaluated = True
                c = _ncc(seg, x[:, lo:hi + 1])
                if c > best:
                    best, bl = c, lag
            cc[w] = best
            if not evaluated or best < min_corr:    # no lag fits in the record: not matched, whatever min_corr
                continue
            # The template's points shifted by the best lag; kept only when all of them lie in the record.
            vals = {k: int(template_points[k] + off + bl) for k in given}
            if all(0 <= v < n for v in vals.values()):
                pts.update(vals)
        out.append(pts)
        cors.append(cc)
    return out, cors
