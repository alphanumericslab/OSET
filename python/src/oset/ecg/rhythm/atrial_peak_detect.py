"""
atrial_peak_detect - Atrial peaks (P waves, flutter or fibrillatory waves) of a
multilead ECG whose QRS-T complexes have been canceled (see
oset.ecg.rhythm.qrst_cancel_template), by local peak detection on
the multilead envelope of the band-passed residual.

1. The residual is linearly interpolated across the masked (QRS) intervals and
   band-passed (`band_hz`, zero-phase Butterworth).
2. Multilead envelope: the root mean square over the channels (each channel divided
   by its robust standard deviation outside the mask, 1.4826 x the median
   absolute deviation, when `normalize`, so that a lead with clear atrial waves
   is not drowned by a noisy one), smoothed by a moving average of `smooth_ms`.
3. Candidates: local maxima of the envelope at least `refractory_ms` apart, at least
   `mask_guard_ms` from the mask and `record_edge_ms` from the ends of the record.
4. Threshold: a candidate is kept when its envelope exceeds `rel_th` times the
   reference amplitude (the median envelope at `ref_peaks`, the known conducted P
   waves, when given; else the 90th percentile of the envelope outside the mask) and
   `noise_k` times the noise level (the `noise_pct` percentile of the envelope outside
   the mask), and the unnormalized envelope exceeds `abs_th` (in the unit of `residual`).
5. Onset and offset: going back (forward) from the peak to the first sample where the
   envelope falls below `edge_frac` of the peak, at most `max_half_ms` away.
6. Morphology: when a multilead P template is given, the normalized multilead
   correlation of each peak's residual segment with it (best lag within
   `corr_lag_ms`); the onset is then the template's onset at that lag when the
   correlation reaches `onset_from_template_corr`.

Sample indices are 0-based; durations are in ms and are converted to samples at `fs`
(Hz). A record with too few unmasked samples returns no peaks. The default `abs_th`
(15 uV) assumes a residual in microvolts (uV); for a residual in another unit
(e.g. mV), give `abs_th` in that unit (0.015 mV), otherwise no peak passes.

Revision History:
    2026: First release (ecg-diagnosis project, neutral measurement layer)
    2026: Comments and help text
    2026 (v5.1.0): A single lead given as an n x 1 column is one channel, as in MATLAB and in
        qrst_cancel_template (it was read as n channels of one sample and the band-pass filter raised
        an error); the same for a one-channel `p_template`

Authors:
    Reza Sameni, 2026

References:
    ecg-diagnosis project, neutral-layer specification (requirements/neutral_layer.md):
    the atrial peaks of a central atrial/ventricular peak detector, QRS-T canceled,
    local peak detection.
    Bollmann A, Husser D, Mainardi L, et al. Analysis of surface electrocardiograms in atrial
    fibrillation: techniques, research, and clinical applications. Europace 2006;8(11):911-926.
    doi:10.1093/europace/eul113 (atrial signal after QRST cancellation).
    Martinez JP, Almeida R, Olmos S, Rocha AP, Laguna P. A wavelet-based ECG
    delineator: evaluation on standard databases. IEEE Trans Biomed Eng
    2004;51(4):570-581. doi:10.1109/TBME.2003.821031 (P waves in 1-15 Hz; threshold
    onsets and offsets relative to the wave's peak).
    The band, the thresholds, the refractory period and the edge fraction are chosen
    here, not taken from a published source (parameters).

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
from scipy.signal import butter, find_peaks, sosfiltfilt

#: unitless: the consistency factor of the median absolute deviation for a Gaussian SD (1 / Phi^-1(3/4))
MAD_TO_SD = 1.4826


def _fill_masked(r, mask):
    """Linear interpolation of every channel across the masked samples, so that the band-pass filter does not ring
    on the QRS residue."""
    if not mask.any():
        return r.copy()
    out = r.copy()
    idx = np.arange(r.shape[1])
    good = ~mask
    # Fewer than two unmasked samples: nothing to interpolate from, the residual is taken as empty.
    if good.sum() < 2:
        return np.zeros_like(r)
    for c in range(r.shape[0]):
        out[c, mask] = np.interp(idx[mask], idx[good], r[c, good])
    return out


def _ncc(a, b):
    """Normalized multilead correlation of two channels x samples segments, each channel's mean removed; -1 when either
    segment is flat."""
    a = a - a.mean(axis=1, keepdims=True)
    b = b - b.mean(axis=1, keepdims=True)
    da, db = np.sqrt(np.sum(a * a)), np.sqrt(np.sum(b * b))
    if da == 0 or db == 0:
        return -1.0  # a flat segment: the lowest correlation
    return float(np.sum(a * b) / (da * db))


def atrial_peak_detect(residual, fs, mask=None, ref_peaks=None, p_template=None, template_points=None,
                       band_hz=(1.0, 15.0), smooth_ms=40.0, refractory_ms=150.0, rel_th=0.35, noise_k=2.5,
                       abs_th=15.0, edge_frac=0.3, max_half_ms=80.0, corr_lag_ms=30.0, onset_from_template_corr=0.7,
                       normalize=True, noise_pct=50.0, mask_guard_ms=20.0, record_edge_ms=100.0, nyquist_frac=0.45,
                       min_normalize_samples=10, min_unmasked_ms=200.0, template_min_samples=4,
                       ref_half_ms=20.0, ref_pct=90):
    """Atrial peaks of a QRS-T-cancelled multilead ECG.

    Local maxima of the multilead RMS envelope of the band-passed residual, kept above a threshold relative to the
    known P waves (or to the envelope itself) and to the noise level, away from the masked QRS intervals; see the
    module help for the six steps.

    Parameters
    ----------
    residual : array_like
        Channels x samples, the ECG with the QRS-T complexes canceled, in microvolts (uV) for the default
        `abs_th`; any other amplitude unit needs `abs_th` given in that unit. A 1-D array or an n x 1 column is
        one channel.
    fs : float
        Sampling frequency (Hz).
    mask : array_like of bool, optional
        Samples where the residual is not reliable (QRS intervals); no peak there.
    ref_peaks : array_like of int, optional
        Samples of known atrial peaks (e.g. the P peaks of the conducted beats), the
        amplitude reference of the threshold.
    p_template : array_like, optional
        Channels x samples multilead P template (e.g. the P wave of the average beat,
        same channels as `residual`).
    template_points : tuple of int, optional
        (onset, peak, offset) of the P wave within `p_template` (0-based).
    band_hz : tuple of float, optional
        Band-pass of the residual (Hz). Default (1, 15).
    smooth_ms : float, optional
        Length of the moving average of the multilead envelope (ms). Default 40.
    refractory_ms : float, optional
        Minimum distance between two atrial peaks (ms). Default 150 (400 per minute).
    rel_th : float, optional
        Threshold relative to the reference amplitude (unitless). Default 0.35.
    noise_k : float, optional
        Threshold relative to the noise level (unitless). Default 2.5.
    abs_th : float, optional
        Absolute threshold of the unnormalized envelope, in the unit of `residual`. Default 15 (uV, for a
        residual in uV).
    edge_frac : float, optional
        Onset / offset where the envelope falls below this fraction of the peak (unitless). Default 0.3.
    max_half_ms : float, optional
        Largest distance of the onset / offset from the peak (ms). Default 80.
    corr_lag_ms : float, optional
        Lag range of the template correlation (ms, either way). Default 30.
    onset_from_template_corr : float, optional
        Correlation from which the onset is taken from the matched template. Default 0.7.
    normalize : bool, optional
        Divide every channel by its robust standard deviation before the envelope. Default True.
    noise_pct : float, optional
        Percentile of the envelope outside the mask taken as the noise level. Default 50.
    mask_guard_ms : float, optional
        No peak within this distance of a masked sample (ms). Default 20.
    record_edge_ms : float, optional
        No peak within this distance of the ends of the record (ms). Default 100.
    nyquist_frac : float, optional
        The band's upper edge is at most this fraction of fs (unitless). Default 0.45.
    min_normalize_samples : int, optional
        The per-channel normalization needs more unmasked samples than this (count). Default 10.
    min_unmasked_ms : float, optional
        Fewer unmasked samples than this duration (ms): no peaks. Default 200.
    template_min_samples : int, optional
        A P template shorter than this (samples) gives no correlation. Default 4.
    ref_half_ms : float, optional
        Half-width (ms) of the window around each of `ref_peaks` whose envelope maximum is that peak's amplitude.
        Default 20.
    ref_pct : float, optional
        Without `ref_peaks`: the percentile (percent) of the envelope outside the mask taken as the reference
        amplitude. Default 90.

    Returns
    -------
    peaks : ndarray of int
        0-based samples of the atrial peaks (envelope maxima), increasing.
    info : dict
        "onset", "offset" (ndarray of int, per peak), "amplitude" (unnormalized envelope at the peak),
        "corr" (template correlation per peak, NaN without template), "envelope"
        (ndarray), "amplitude_envelope" (the unnormalized envelope), "filtered"
        (band-passed residual, channels x samples), "threshold", "noise", "reference".
    """
    r = np.atleast_2d(np.asarray(residual, dtype=float))
    # A single lead in either orientation (n x 1 column as well): one row, as MATLAB's isvector.
    if r.shape[1] == 1:
        r = r.T
    nch, n = r.shape
    mask = np.zeros(n, dtype=bool) if mask is None else np.asarray(mask, dtype=bool).ravel()
    # Durations in ms to samples (at least one sample).
    ms = lambda v: max(1, int(np.round(v * fs / 1000.0)))
    # Step 1: fill the masked intervals, then band-pass (zero-phase); the upper edge stays below the Nyquist frequency.
    y = _fill_masked(r, mask)
    hi = min(band_hz[1], nyquist_frac * fs)
    sos = butter(2, [band_hz[0], hi], btype="bandpass", fs=fs, output="sos")
    y = sosfiltfilt(sos, y, axis=1)
    good = ~mask
    # Step 2: multilead RMS envelope, smoothed. The unnormalized one (in the unit of x) serves the absolute threshold
    # and the amplitudes.
    k = ms(smooth_ms)
    env_abs = np.convolve(np.sqrt(np.mean(y * y, axis=0)), np.ones(k) / k, mode="same")
    if normalize and good.sum() > min_normalize_samples:
        # Robust SD per channel (MAD outside the mask); a flat channel gets an infinite SD and drops out.
        sd = np.array([np.median(np.abs(y[c, good] - np.median(y[c, good]))) * MAD_TO_SD for c in range(nch)])
        sd = np.where(sd > 0, sd, np.inf)
        yn = y / sd[:, None]
        env = np.convolve(np.sqrt(np.mean(yn * yn, axis=0)), np.ones(k) / k, mode="same")
    else:
        env = env_abs
    empty = {"onset": np.zeros(0, int), "offset": np.zeros(0, int), "amplitude": np.zeros(0), "corr": np.zeros(0),
             "envelope": env, "amplitude_envelope": env_abs, "filtered": y, "threshold": np.nan, "noise": np.nan,
             "reference": np.nan}
    # Too little unmasked signal for a noise level: no peaks.
    if good.sum() < ms(min_unmasked_ms):
        return np.zeros(0, dtype=int), empty
    # Threshold (step 4): noise level, and the reference amplitude: the median envelope maximum within ref_half_ms of the known
    # atrial peaks, else a high percentile of the envelope outside the mask.
    noise = float(np.percentile(env[good], noise_pct))
    ref = None
    if ref_peaks is not None and len(ref_peaks):
        rp = np.asarray(ref_peaks, dtype=int)
        rp = rp[(rp >= 0) & (rp < n)]
        if rp.size:
            w = ms(ref_half_ms)
            ref = float(np.median([env[max(p - w, 0):p + w + 1].max() for p in rp]))
    if ref is None:
        ref = float(np.percentile(env[good], ref_pct))
    # The threshold is the stricter of the relative and the noise thresholds. Candidates (step 3): local maxima at
    # least refractory_ms apart, unmasked, above both thresholds and the absolute one.
    th = max(rel_th * ref, noise_k * noise)
    cand, _ = find_peaks(env, distance=ms(refractory_ms))
    cand = cand[good[cand] & (env[cand] >= th) & (env_abs[cand] >= abs_th)]
    # A peak at the edge of a masked interval is the leakage of the QRS residual, not a wave; a peak near the ends of
    # the record is the transient of the band-pass filter.
    edge = ms(mask_guard_ms)
    rec_edge = ms(record_edge_ms)
    keep = []
    for c in cand:
        if c < rec_edge or c >= n - rec_edge:
            continue
        lo, hi2 = max(c - edge, 0), min(c + edge + 1, n)
        if mask[lo:hi2].any():
            continue
        keep.append(c)
    peaks = np.asarray(keep, dtype=int)
    # Step 5: onset and offset, walking out from the peak until the envelope falls to edge_frac of the peak, at most
    # max_half_ms, and never into the mask.
    h = ms(max_half_ms)
    onset = np.empty(peaks.size, dtype=int)
    offset = np.empty(peaks.size, dtype=int)
    corr = np.full(peaks.size, np.nan)
    for i, c in enumerate(peaks):
        lv = edge_frac * env[c]
        a = c
        while a > max(c - h, 0) and env[a] > lv and not mask[a - 1]:
            a -= 1
        b = c
        while b < min(c + h, n - 1) and env[b] > lv and not mask[b + 1]:
            b += 1
        onset[i], offset[i] = a, b
    # Step 6: template correlation on the unfiltered residual, the template's P peak placed on the envelope peak and
    # shifted by up to corr_lag_ms; a window that leaves the record is skipped.
    if p_template is not None and template_points is not None:
        tpl = np.atleast_2d(np.asarray(p_template, dtype=float))
        if nch == 1 and tpl.shape[1] == 1:
            tpl = tpl.T  # a one-channel template given as a column
        t_on, t_pk, t_off = (int(v) for v in template_points)
        seg = tpl[:, t_on:t_off + 1]
        L = ms(corr_lag_ms)
        if seg.shape[1] >= template_min_samples and seg.shape[0] == nch:
            for i, c in enumerate(peaks):
                best, bl = -np.inf, 0
                for lag in range(-L, L + 1):
                    s0 = c - (t_pk - t_on) + lag
                    s1 = s0 + seg.shape[1]
                    if s0 < 0 or s1 > n:
                        continue
                    v = _ncc(seg, r[:, s0:s1])
                    if v > best:
                        best, bl = v, lag
                if np.isfinite(best):  # -inf: no lag kept the window in the record
                    corr[i] = best
                    # A good match takes the onset from the template and the offset at the template's P duration.
                    if best >= onset_from_template_corr:
                        onset[i] = c - (t_pk - t_on) + bl
                        offset[i] = onset[i] + (t_off - t_on)
    info = {"onset": onset, "offset": offset, "amplitude": env_abs[peaks],
            "corr": corr, "envelope": env, "amplitude_envelope": env_abs, "filtered": y, "threshold": th,
            "noise": noise, "reference": ref}
    return peaks, info
