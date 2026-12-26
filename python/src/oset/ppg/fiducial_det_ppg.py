"""
fiducial_det_ppg - Photoplethysmogram (PPG) fiducial points per heart beat, given the ECG
R-peaks: pulse onset, systolic peak, dicrotic notch, diastolic peak and the u and w peaks of
the first derivative.

Revision History:
    2024: First release (MATLAB)
    2026: Python port (0-based indexes). Post-processing: the offset max(0, 0.1*fs - md_temp)
        is subtracted once (it was subtracted twice for w_peak, d_notch and dias_peak), and the
        median distance md_temp omits the NaN of the last beat (it was always NaN, which made
        the offset always 0).
    2026: Filter cut-offs passed to lp_filter_zero_phase as f/fs (they were 2*f/fs, which
        doubled every cut-off: 16 Hz low-pass, 1 to 3 Hz high-pass); fiducial points change.
    2026: Location refinement of the dicrotic notch and the diastolic peak (step 4): they were the
        extrema of high-passed copies of the PPG, which are shifted from those of the pulse wave (on a
        synthetic pulse the notch was 24 ms early and the diastolic peak 28 ms late); fiducial points change.

Authors:
    Sajjad Karimi, Reza Sameni, 2024
    Reza Sameni, 2026: Python port

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import (
    colon,
    islocalmax_prom,
    islocalmin_prom,
    linspace,
    movmean,
    movmedian,
    movstd,
    mround,
    prctile,
    pwelch,
)
from oset.ecg.rhythm.hr_smoother_conditional_z_score import hr_smoother_conditional_z_score
from oset.generic.filters.lp_filter_zero_phase import lp_filter_zero_phase

_FIELDS = ("R", "onset", "sys_peak", "d_notch", "dias_peak", "u_peak", "w_peak")


def _first(tf):
    """1-based index of the first true element, or None."""
    idx = np.flatnonzero(tf)
    return int(idx[0]) + 1 if idx.size else None


def _rng(a, b):
    """MATLAB a:b of sample numbers (empty if b < a)."""
    return colon(a, 1, b).astype(int)


def _baseline_lowpass(data, fs):
    """PPG with its baseline removed (moving median over +-2 s, then moving mean over +-1 s), low-pass
    filtered at 8 Hz (no high-pass, no normalization)."""
    ppg = data - movmean(movmedian(data, [int(np.floor(2 * fs))] * 2), [int(np.floor(fs))] * 2)
    return lp_filter_zero_phase(ppg, 8 / fs)


def _nearest_extremum(v, i, lo, hi, kind):
    """1-based sample number of the local minimum (kind 'min') or maximum ('max') of v nearest to the sample i
    within [lo, hi] (1-based); i itself when there is none (the earlier one on a tie of distances)."""
    lo, hi = int(max(lo, 2)), int(min(hi, len(v) - 1))
    if hi < lo:
        return i
    idx = np.arange(lo, hi + 1)
    a, prev, nxt = v[idx - 1], v[idx - 2], v[idx]
    ok = (a < prev) & (a <= nxt) if kind == "min" else (a > prev) & (a >= nxt)
    if not ok.any():
        return i
    c = idx[ok]
    return float(c[np.argmin(np.abs(c - i))])


def _preprocess(data, fs, f_hp):
    """Pre-processed PPG for the high-pass parameter f_hp (Hz).

    Removes the baseline (moving median over +-2 s, then moving mean over +-1 s),
    low-pass filters at 8 Hz, high-pass filters by subtracting a zero-phase
    low-pass at f_hp Hz (lp_filter_zero_phase takes the cut-off normalized by
    fs, i.e. f/fs), and normalizes by the moving standard deviation over +-5 s.
    """
    ppg = data - movmean(movmedian(data, [int(np.floor(2 * fs))] * 2), [int(np.floor(fs))] * 2)
    den = lp_filter_zero_phase(ppg, 8 / fs)
    den = den - lp_filter_zero_phase(den, f_hp / fs)
    return den / movstd(den, [int(np.floor(5 * fs))] * 2)


def _refine(positions, sys_peak, key, fs, before):
    """Post-processing of one fiducial point (in place).

    The distance of the point to the systolic peak (positive: before the peak
    when ``before`` is True, after it otherwise) is offset so that its median is
    at least 0.1 s, smoothed across beats by hr_smoother_conditional_z_score
    (thresholds 0.20 and 0.15, half window 180 beats); distances more than 10%
    from their moving median (+-120 beats) take the overall median; the offset
    is removed and the point is placed at the rounded distance from the
    systolic peak.
    """
    f = positions[key]
    dur = sys_peak - f if before else f - sys_peak
    md = np.nanmedian(dur)  # the last beat has no fiducial (NaN)
    shift = max(0.0, 0.1 * fs - md)
    dur = hr_smoother_conditional_z_score(np.column_stack([np.zeros(len(dur)), dur + shift]), 0.20, 0.15, 180)
    bad = np.abs(dur - movmedian(dur, [120, 120])) / np.median(dur) > 0.1
    dur[bad] = np.median(dur)
    dur = mround(dur - shift)
    positions[key] = sys_peak - dur if before else sys_peak + dur


def fiducial_det_ppg(data, ecg_rpeaks_index, fs, flag_post_processing=0):
    """Photoplethysmogram (PPG) fiducial points per heart beat, given the ECG R-peaks.

    Detects, in every cardiac cycle of a PPG synchronously recorded with an
    ECG, the pulse onset, the u peak (maximal upslope), the systolic peak, the
    dicrotic notch, the w peak (slope maximum after the notch) and the
    diastolic peak. The ECG R-peaks define the beats: each pulse is searched
    between its R-peak and the next one, at physiological delays (pulse arrival
    time) from the R-peak. The detector is rule-based (local extrema of the PPG
    and of its first derivative in beat-relative windows); it was developed
    with the LSIM-based ECG delineator (ecg_delineate_lsim) and shares its
    R-peak screening and beat-wise smoothing.

    Parameters
    ----------
    data : array_like
        PPG signal, a vector (any orientation), any amplitude unit (it is normalized by its
        moving standard deviation, so the fiducial points do not depend on the unit).
    ecg_rpeaks_index : array_like of int
        ECG R-peak sample indexes (0-based), one per heart beat, in the time
        base of ``data``.
    fs : float
        Sampling frequency in Hz (any positive real value).
    flag_post_processing : int, optional
        0 (default) or 1; 1 regularizes the distance of each fiducial point to
        the systolic peak across beats (step 5 below). None takes the default.

    Returns
    -------
    positions : dict
        One float array per input R-peak (sample indexes, 0-based; NaN where
        not detected) for the keys 'R' (the input R-peaks), 'onset',
        'u_peak' (maximum of the first derivative before the systolic peak),
        'sys_peak', 'd_notch', 'w_peak' (maximum of the first derivative after
        the dicrotic notch) and 'dias_peak'; and 'f_hp', the selected
        high-pass parameter in Hz (float, step 1).
    exitflag : dict
        'status' ('succeeded', always in this version) and 'message' (empty).

    Notes
    -----
    Method:

    1. Pre-processing. The baseline (moving median over +-2 s followed by a
       moving mean over +-1 s) is removed; the PPG is low-pass filtered at
       8 Hz and high-pass filtered by subtracting a zero-phase low-pass at
       f_hp Hz (lp_filter_zero_phase, -3 dB cut-offs), and normalized by its
       moving standard deviation over +-5 s. The high-pass parameter f_hp is
       increased from 0.5 to 1.5 Hz in steps of 0.1 Hz until the Welch power
       below 2 Hz is less than 25% of the power below 5 Hz (stays 1.5 Hz if
       never met). The first difference of the normalized PPG (dppg) and of a
       more strongly high-passed copy (subtracted low-pass at f_hp + 0.25 Hz,
       used for the dicrotic wave) are normalized in the same way.
    2. R-peak screening. R-peaks whose preceding RR interval is more than 40%
       shorter than the local mean RR interval (unless longer than 0.8 s), or
       shorter than 0.25 s, are treated as false detections and excluded
       (their outputs are NaN).
    3. Per beat, from the R-peak R(p) to the next R-peak R(p+1):

       - systolic peak: the most prominent local maximum of the PPG in
         [R(p) + 70 ms, min(R(p+1) - 70 ms, R(p) + 1.75 s)];
       - u peak: the most prominent local maximum of dppg between
         R(p) + 10 ms and the systolic peak (steepest upstroke);
       - onset: the last sample before the u peak where dppg, weighted by a
         ramp rising from 0.05 to 1, is below 10% of dppg at the u peak (the
         foot of the upstroke);
       - systolic peak correction: when the upstroke flattens (dppg below 1%
         of its u-peak value) before the global maximum and the
         onset-to-maximum time exceeds 160 ms, the systolic peak is moved to
         that first flat point (early systolic peak of a late-peaking pulse);
         otherwise a prominent local minimum of dppg (inflection) between the
         u peak and the maximum, if any, is taken;
       - dicrotic notch: the most prominent local minimum of the PPG between
         max(onset + 210 ms, systolic peak + 70 ms) and
         min(onset + 550 ms, R(p+1) - 30 ms), with a prominence of at least
         1/50 of the systolic peak's (the window starts earlier when a
         stronger maximum precedes the minimum); then the w peak is the dppg
         maximum just after the notch and the diastolic peak the maximum of
         the high-passed copy after the w peak;
       - when no notch is found (or it is below the 5th percentile of the
         PPG, i.e. not a notch), the w peak is taken from the derivative of
         the high-passed copy and the notch and diastolic peak as the minimum
         and the following maximum of that copy, linearly detrended, within
         +-140 ms of the w peak.

    4. Location refinement. The notch and the diastolic peak of step 3 are
       extrema of high-passed copies of the PPG, which are shifted from those
       of the pulse wave (the notch earlier, the diastolic peak later, by up
       to tens of ms). Each is moved to the nearest local minimum (notch) or
       maximum (diastolic peak) of the PPG after the baseline removal and the
       8 Hz low-pass only (no high-pass), within +-70 ms of it, after the
       systolic peak and before the next R-peak - 10 ms (the notch before the
       diastolic peak); it is kept where there is no such extremum.
    5. Optional post-processing (``flag_post_processing = 1``). For each
       point, its distance to the systolic peak is smoothed across beats
       (hr_smoother_conditional_z_score with thresholds 0.20 and 0.15 and a
       half window of 180 beats, after an offset that brings the median to at
       least 0.1 s); distances that deviate by more than 10% from their moving
       median (+-120 beats) are replaced by the overall median, and the point
       is placed at that distance from the systolic peak.

    All the cut-offs above are the -3 dB frequencies in Hz of
    lp_filter_zero_phase, called with the cut-off normalized by fs (f/fs).
    Until 2026 the calls passed 2*f/fs (Nyquist normalization), so every
    cut-off was twice the stated one (16 Hz low-pass, f_hp search over 1 to
    3 Hz); the fiducial points differ from those releases.

    The last kept beat, and beats whose R-peak was excluded in step 2, are
    NaN. With fewer than 3 R-peaks all keys (R included) are NaN and there is
    no 'f_hp'. With post-processing, a point missed in a beat where the
    systolic peak was found receives the smoothed distance (it is no longer
    NaN).

    The computation uses 1-based (MATLAB) sample numbers internally and
    returns 0-based indexes; results equal the MATLAB implementation.

    References
    ----------
    Elgendi M. On the analysis of fingertip photoplethysmogram signals.
    Current Cardiology Reviews, 2012; 8(1): 14-25,
    doi:10.2174/157340312801215782 (PPG waveform and its fiducial points).

    Examples
    --------
    Synchronous ECG and PPG sampled at fs; R-peaks from an ECG peak detector:

    >>> _, _, rpeaks, _ = peak_det_likelihood(ecg, fs)  # doctest: +SKIP
    >>> pos, _ = fiducial_det_ppg(ppg, rpeaks, fs)  # doctest: +SKIP
    >>> pat = (pos["sys_peak"] - pos["R"]) / fs  # pulse arrival time (s)  # doctest: +SKIP
    """
    exitflag = {"status": "succeeded", "message": []}
    rpk = np.asarray(ecg_rpeaks_index, dtype=float).ravel() + 1  # MATLAB sample numbers
    # Too few beats for the RR screening: all points NaN
    if len(rpk) < 3:
        return {k: np.full(len(rpk), np.nan) for k in _FIELDS}, exitflag
    # Window lengths in samples
    s10, s70, s350, s550 = (int(mround(fs * v)) for v in (0.01, 0.07, 0.35, 0.55))
    flag_post_processing = flag_post_processing or 0
    raw = np.asarray(data, dtype=float).ravel()

    # Select the high-pass parameter: raise f_hp until the residual power below
    # 2 Hz is less than 25% of the power below 5 Hz (pulse band dominates)
    for f_hp in colon(0.5, 0.1, 1.5):
        den = _preprocess(raw, fs, f_hp)
        # Welch spectrum (4 s windows, 50% overlap): power below 2 Hz versus below 5 Hz
        a, b = pwelch(den, int(mround(4 * fs)), int(mround(2 * fs)), int(mround(4 * fs)), fs)
        i15 = np.flatnonzero(b <= 2)[-1]
        i10 = np.flatnonzero(b <= 5)[-1]
        if np.sum(a[:i15 + 1]) / np.sum(a[:i10 + 1]) < 0.25:
            break
    out = {"f_hp": float(f_hp)}
    # Final pre-processing with the selected f_hp
    x = _preprocess(raw, fs, f_hp)
    w5 = [int(np.floor(5 * fs))] * 2
    # First derivative (first difference), normalized by twice its moving standard deviation
    dppg = np.concatenate([[0.0], np.diff(x)])
    dppg = 0.5 * dppg / movstd(dppg, w5)
    # More strongly high-passed copy and its derivative: the dicrotic wave stands
    # out from the slow diastolic decay
    x_cwd = x - lp_filter_zero_phase(x, (f_hp + 0.25) / fs)
    dcwd = np.concatenate([[0.0], np.diff(x_cwd)])
    dcwd = 0.5 * dcwd / movstd(dcwd, w5)

    rpk_org = rpk.copy()
    # R-peak screening: local mean of the robust RR intervals (capped at 1.75 s)
    # over a half window of 5 to 60 beats
    rr = hr_smoother_conditional_z_score(rpk)
    N = max(5, min(60, int(np.ceil(len(rpk) / 20))))
    rr[rr > 1.75 * fs] = 1.75 * fs
    avg = movmean(rr, [N, N])
    d = np.diff(rpk)
    # Exclude an R-peak whose preceding interval is > 40% shorter than the local
    # mean (unless > 0.8 s) or shorter than 0.25 s: likely a false detection
    remove = 1 + np.flatnonzero(((d / avg - 1) < -0.4) & ~(d > 0.8 * fs) | (d < 0.25 * fs))
    rpk = np.delete(rpk, remove)
    n_beats = len(rpk)

    def V(v, i):  # 1-based element access
        return v[int(i) - 1]

    def seg(v, idx):  # elements at 1-based sample numbers idx
        return v[idx - 1]

    # sys_max: global PPG maximum of the beat, before the systolic peak correction
    sys_pk, sys_max, u_pk, w_pk, onset, dn_pk, dias_pk = (np.full(n_beats, np.nan) for _ in range(7))
    # A "notch" below the 5th percentile of the PPG is a pulse foot, not a notch
    thr5 = float(prctile(x, 5))
    # Each beat is searched up to the next R-peak, so the last beat is not processed
    for p in range(n_beats - 1):
        Rp, Rn = rpk[p], rpk[p + 1]
        # Systolic peak: most prominent PPG maximum between R + 70 ms and
        # min(next R - 70 ms, R + 1.75 s); P_sys is its prominence
        ti = _rng(Rp + s70, min(Rn - s70, Rp + 5 * s350))
        tf, P = islocalmax_prom(seg(x, ti), "MaxNumExtrema", 1)
        k = _first(tf)
        if k is None:
            continue
        P_sys = P[k - 1]
        sys_pk[p] = sys_max[p] = ti[k - 1]

        # u peak: steepest upstroke, the most prominent dppg maximum before the systolic peak
        ti = _rng(Rp + s10, sys_max[p])
        k = _first(islocalmax_prom(seg(dppg, ti), "MaxNumExtrema", 1)[0])
        if k is None:
            continue
        u_pk[p] = ti[k - 1]

        # Onset: last sample before the u peak where the slope is below 10% of
        # the u-peak slope; the 0.05-to-1 ramp de-emphasizes the early samples,
        # so the foot closest to the upstroke is kept
        ti = _rng(Rp + s10, u_pk[p])
        hit = np.flatnonzero(seg(dppg, ti) * linspace(0.05, 1, len(ti)) < 0.1 * V(dppg, u_pk[p]))
        if hit.size == 0:
            continue
        onset[p] = ti[hit[-1]]

        # Systolic peak correction: if the upstroke flattens (slope < 1% of the
        # u-peak slope) at least 20 ms before the global maximum of a long
        # upstroke (> 160 ms), the first flat point is the systolic peak
        ti = _rng(u_pk[p], sys_max[p] - 2 * s10)
        k = _first(seg(dppg, ti) < 0.01 * V(dppg, u_pk[p]))
        if k is not None and (sys_max[p] - onset[p] > 2 * (s70 + s10)):
            sys_pk[p] = ti[k - 1]
        else:
            # Otherwise, a slope minimum (inflection, systolic shoulder) whose
            # prominence exceeds 5% of the slope drop from the u peak
            ti = _rng(u_pk[p], sys_max[p] + s10)
            tf, Pn = islocalmin_prom(seg(dppg, ti), "MaxNumExtrema", 1)
            k = _first(tf)
            if k is not None and Pn[k - 1] > 0.05 * (V(dppg, u_pk[p]) - V(dppg, ti[k - 1])):
                sys_pk[p] = ti[k - 1]

        # Dicrotic notch: most prominent PPG minimum (prominence >= P_sys/50) in
        # [max(onset + 210 ms, systolic peak + 70 ms), min(onset + 550 ms, next R - 30 ms)]
        ti = _rng(max(onset[p] + 3 * s70, sys_max[p] + s70), min(onset[p] + s550, Rn - 3 * s10))
        tf_dn, P_dn = islocalmin_prom(seg(x, ti), "MaxNumExtrema", 1, "MinProminence", P_sys / 50)
        k_dn = _first(tf_dn)
        tf_da, P_da = islocalmax_prom(seg(x, ti), "MaxNumExtrema", 1, "MinProminence", P_sys / 50)
        k_da = _first(tf_da)
        # A stronger maximum before the minimum means the window started after
        # the notch: search again from max(onset + 160 ms, systolic peak + 50 ms)
        if k_dn is not None and k_da is not None and k_da < k_dn and P_dn[k_dn - 1] < 0.75 * P_da[k_da - 1]:
            ti = _rng(max(onset[p] + 2 * (s70 + s10), sys_max[p] + s70 - 2 * s10),
                      min(onset[p] + s550, Rn - 3 * s10))
            k_dn = _first(islocalmin_prom(seg(x, ti), "MaxNumExtrema", 1, "MinProminence", P_sys / 50)[0])

        if k_dn is None or V(x, ti[k_dn - 1]) < thr5:
            # No visible notch: locate the w peak on the derivative of the
            # high-passed copy, from its two most prominent maxima
            tf_w, P_w = islocalmax_prom(seg(dcwd, ti), "MaxNumExtrema", 2)
            kw = list(np.flatnonzero(tf_w) + 1)
            temp = seg(dcwd, ti)
            if kw:
                Pc = P_w.copy()
                if len(kw) == 1:
                    Pc[kw[0] - 1] = 0
                    kw.append(int(np.argmax(Pc)) + 1)
                else:
                    # Keep the earlier maximum unless the later one is higher
                    # (prominence + value) and of comparable prominence (< 2x)
                    p_min = Pc[kw[0] - 1] + temp[kw[0] - 1]
                    p_min_u = Pc[kw[1] - 1] + temp[kw[1] - 1]
                    with np.errstate(divide="ignore", invalid="ignore"):
                        ratio = Pc[kw[0] - 1] / Pc[kw[1] - 1]
                    if p_min < p_min_u and ratio < 2:
                        kw = kw[::-1]
                w_pk[p] = ti[kw[0] - 1]
                # Notch and diastolic peak: minimum and following maximum of the
                # linearly detrended high-passed copy within +-140 ms of the w peak
                ti = _rng(max(sys_max[p], w_pk[p] - 2 * s70), min(Rn - s10, w_pk[p] + 2 * s70))
                sig = seg(x_cwd, ti)
                det = sig - linspace(sig[0], sig[-1], len(ti))
                k_n = _first(islocalmin_prom(det, "MaxNumExtrema", 1)[0])
                k_d = _first(islocalmax_prom(det, "MaxNumExtrema", 1)[0])
                if k_n is not None and k_d is not None and k_d > k_n:
                    dn_pk[p] = ti[k_n - 1]
                    dias_pk[p] = ti[k_d - 1]
        else:
            # Notch found: the w peak is the dppg maximum in [notch - 20 ms, notch + 170 ms]
            dn_pk[p] = ti[k_dn - 1]
            ti = ti[max(1, k_dn - 2 * s10) - 1:min(len(ti), k_dn + 2 * s70 + 3 * s10)]
            k = _first(islocalmax_prom(seg(dppg, ti), "MaxNumExtrema", 1)[0])
            if k is not None:
                w_pk[p] = ti[k - 1]
                # Diastolic peak: maximum of the high-passed copy after the w
                # peak, within three notch-to-w distances
                ti = _rng(w_pk[p], min(Rn - s10, w_pk[p] + 3 * (w_pk[p] - dn_pk[p])))
                k = _first(islocalmax_prom(seg(x_cwd, ti), "MaxNumExtrema", 1)[0])
                if k is not None:
                    dias_pk[p] = ti[k - 1]
            else:
                # No w peak: the notch is not confirmed
                dn_pk[p] = np.nan

    # Location refinement: the notch and the diastolic peak were located on high-passed copies of the PPG,
    # whose extrema are shifted from those of the pulse wave (notch earlier, diastolic peak later); each is
    # moved to the nearest local minimum (notch) or maximum (diastolic peak) of the PPG low-passed at 8 Hz
    # without high-pass, within +-70 ms, after the systolic peak and before the next R-peak - 10 ms
    xl = _baseline_lowpass(raw, fs)
    for p in range(n_beats - 1):
        Rn = rpk[p + 1]
        if np.isfinite(dn_pk[p]):
            hi = dias_pk[p] - 1 if np.isfinite(dias_pk[p]) else Rn - s10
            dn_pk[p] = _nearest_extremum(xl, dn_pk[p], max(dn_pk[p] - s70, sys_max[p] + 1),
                                         min(dn_pk[p] + s70, hi), "min")
        if np.isfinite(dias_pk[p]):
            lo = dn_pk[p] + 1 if np.isfinite(dn_pk[p]) else sys_max[p] + 1
            dias_pk[p] = _nearest_extremum(xl, dias_pk[p], max(dias_pk[p] - s70, lo),
                                           min(dias_pk[p] + s70, Rn - s10), "max")

    pos = {"onset": onset, "sys_peak": sys_pk, "d_notch": dn_pk, "dias_peak": dias_pk,
           "u_peak": u_pk, "w_peak": w_pk}
    # Post-processing: each distance to the systolic peak is smoothed across beats (_refine)
    if flag_post_processing > 0:
        for key, before in (("onset", True), ("u_peak", True), ("w_peak", False), ("d_notch", False),
                            ("dias_peak", False)):
            _refine(pos, sys_pk, key, fs, before)
    # Map the kept beats back to the input R-peaks (excluded R-peaks get NaN) and return 0-based indexes
    L = len(rpk_org)
    keep = np.delete(np.arange(L), remove)
    out["R"] = rpk_org - 1
    for key in ("onset", "u_peak", "sys_peak", "d_notch", "w_peak", "dias_peak"):
        v = np.full(L, np.nan)
        v[keep] = pos[key] - 1
        out[key] = v
    return out, exitflag
