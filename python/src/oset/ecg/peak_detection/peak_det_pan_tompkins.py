"""
peak_det_pan_tompkins - R-peak detector of Pan and Tompkins (1985).

Revision History:
    2023: First release (a rewrite of the Pan-Tompkins detector, resampled to 200 Hz)
    2026: Reimplemented as the 1985 algorithm (filters, peak classification with two threshold sets, RR averages,
          searchback, T-wave discrimination; any float fs without resampling; the paper's constants as options)
          and migrated to OSET, in MATLAB and Python with identical results
    2026: Python version rewritten from the MATLAB code.

Authors:
    Reza Sameni, Sajjad Karimi, 2023
    Reza Sameni, 2026: implementation of the 1985 algorithm and migration to OSET

References:
    Pan J, Tompkins WJ. A real-time QRS detection algorithm. IEEE Trans Biomed Eng. 1985;32(3):230-236.
    doi:10.1109/TBME.1985.325532
    Hamilton PS, Tompkins WJ. Quantitative investigation of QRS detection rules using the MIT/BIH arrhythmia
    database. IEEE Trans Biomed Eng. 1986;33(12):1157-1165. doi:10.1109/TBME.1986.325695

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
from scipy.signal import lfilter

from oset._compat import mround
from oset.generic.statistics.skew import skew

#: Sampling rate (Hz) for which Pan and Tompkins designed their integer-coefficient filters.
FS_DESIGN = 200.0


def peak_det_pan_tompkins(ecg_data, fs, ecg_polarity=None, qrs_width=None, refracT=None, *,
                          mwi_width=0.150, t_wave_window=0.360, refractory=0.200, learning_period=2.0,
                          rr_low=0.92, rr_high=1.16, rr_missed=1.66, rr_count=8, peak_weight=0.125,
                          searchback_weight=0.25, threshold_fraction=0.25, threshold2_ratio=0.5,
                          irregular_factor=0.5, t_wave_slope_ratio=0.5, return_info=False):
    """R-peak detector of Pan and Tompkins (1985).

    The ECG is band-passed by the integer-coefficient low-pass and high-pass filters of the paper (about 5-11 Hz),
    differentiated, squared and integrated over a moving window of 150 ms. Peaks (local maxima) of the integrated
    signal I and of the band-passed signal F are classified as signal or noise peaks against adaptive thresholds:
    running estimates of the signal and noise peak levels (SPK, NPK) set a first threshold
    NPK + 0.25 (SPK - NPK) and a second one half as large. A QRS complex is a peak above the first threshold of
    both I and F. The detector learns its thresholds from the first 2 s (learning phase 1) and its RR averages
    from the first two beats (learning phase 2). It then keeps two RR averages: of the 8 most recent RR intervals,
    and of the 8 most recent ones within 92-116 % of that second average. When no QRS is found within 166 % of
    the second average, it searches back for the largest peak above the second thresholds (searchback). When the
    rhythm is irregular, it halves the first thresholds. No QRS is accepted within 200 ms of the previous one
    (refractory period), and a candidate within 360 ms of it whose maximal slope is under half that QRS's slope
    is a T wave.

    The filters of the paper are designed at 200 Hz, and at fs = 200 Hz this function uses exactly their
    coefficients. At other rates (fs is any positive float) the same filter structures are used with lengths
    scaled from the paper's time constants: low-pass (1 - z^-m)^2 / (1 - z^-1)^2 with m = round(6 fs / 200),
    high-pass z^-d - (1 - z^-2d) / (2d (1 - z^-1)) with d = round(16 fs / 200), 5-point derivative with a
    spacing of round(fs / 200) samples (+-10 ms), moving window of round(0.150 fs) samples. This reproduces the
    time constants of the 1985 design; its exact frequency response holds at 200 Hz. The gains are normalized
    (low-pass 1, high-pass 1, derivative in signal units per second, integrator a mean), so the outputs do not
    depend on fs; the paper's gains (36, 32, 1/8T) only scale the signals and the thresholds alike.

    Differences from the real-time detector of the paper (offline use): the thresholds learned over the first
    2 s are applied from the first sample, so the beats of the learning period are detected too; the filter
    delays are compensated, so the outputs line up with the input; and each detection is moved to the R peak,
    the extremum of the band-passed signal (with the QRS polarity) within the integration window of the
    detection.

    Parameters
    ----------
    ecg_data : array_like
        Single-channel ECG, a vector of any orientation (at least ``learning_period`` long; any
        amplitude unit: the thresholds adapt to the signal).
    fs : float
        Sampling rate in Hz (a positive float; need not be an integer).
    ecg_polarity : {1, 0, -1, True, False}, optional
        Polarity of the QRS complexes: 1 (or True) positive, 0, -1 (or False) negative. By default the sign of
        the skewness of the band-passed ECG (the sign of its dominant deflections).
    qrs_width : float, optional
        Legacy positional name of ``mwi_width`` (s); takes precedence when given.
    refracT : float, optional
        Legacy positional name of ``t_wave_window`` (s); takes precedence when given.
    mwi_width : float, optional
        Width of the moving-window integrator (s), about the widest QRS complex. Default 0.150 (30 samples at
        200 Hz, Pan and Tompkins 1985).
    t_wave_window : float, optional
        A candidate within this time of the previous QRS (s) is tested for a T wave. Default 0.360 (Pan and
        Tompkins 1985).
    refractory : float, optional
        Refractory period (s): no QRS within this time of the previous one. Default 0.200 (Pan and Tompkins 1985).
    learning_period : float, optional
        Learning phase 1 (s): SPK is initialized to the maximum and NPK to the mean of I and F over this period.
        Default 2.0 (Pan and Tompkins 1985). Records shorter than this raise a ValueError.
    rr_low, rr_high, rr_missed : float, optional
        RR LOW LIMIT, RR HIGH LIMIT and RR MISSED LIMIT as fractions of RR AVERAGE2. Defaults 0.92, 1.16 and
        1.66 (Pan and Tompkins 1985).
    rr_count : int, optional
        Number of RR intervals in each RR average. Default 8 (Pan and Tompkins 1985).
    peak_weight : float, optional
        Weight of a new peak in the running estimates SPK and NPK. Default 0.125 (Pan and Tompkins 1985).
    searchback_weight : float, optional
        Weight of a peak found by searchback in SPK. Default 0.25 (Pan and Tompkins 1985).
    threshold_fraction : float, optional
        First threshold NPK + threshold_fraction (SPK - NPK). Default 0.25 (Pan and Tompkins 1985).
    threshold2_ratio : float, optional
        Second threshold as a fraction of the first. Default 0.5 (Pan and Tompkins 1985).
    irregular_factor : float, optional
        Factor of the first thresholds when the rhythm is irregular. Default 0.5 (Pan and Tompkins 1985).
    t_wave_slope_ratio : float, optional
        A candidate within ``t_wave_window`` whose maximal slope is under this fraction of the previous QRS's is
        a T wave. Default 0.5 (Pan and Tompkins 1985).
    return_info : bool, optional
        Also return ``info`` (the stage signals and the decision details). Default False.

    Returns
    -------
    peaks : ndarray
        R-peak impulse train (1-D, the length of ``ecg_data``).
    peak_indexes : ndarray of int
        0-based R-peak indexes (sorted).
    info : dict
        Only with ``return_info``: ``bandpass``, ``derivative``, ``squared``, ``integrated`` (the stage signals,
        delay-compensated, the length of the input; ``bandpass`` and ``derivative`` in units of
        ``ecg_data``, ``squared`` and ``integrated`` in (units of ``ecg_data``)^2), ``b_lowpass``, ``b_highpass``, ``b_derivative``,
        ``mwi_length`` (the filters: FIR coefficients with normalized gains, and the window length in samples),
        ``delays`` (samples: lowpass, highpass, derivative, integrator), ``polarity`` (+1 or -1),
        ``learning`` (the initial SPKI, NPKI, SPKF, NPKF of learning phase 1), ``detections`` (0-based indexes
        of the detected integrator peaks), ``searchback`` (True for the beats found by searchback),
        ``thresholds`` (the thresholds of I and F that each detection passed, 2 columns: the first thresholds,
        or the second ones for a beat found by searchback).

    Raises
    ------
    ValueError
        fs not a positive finite number, input not a vector or not finite, record shorter than
        ``learning_period``, or an invalid option.

    Examples
    --------
    R-peaks of an MIT-BIH-like ECG lead sampled at 360 Hz, with the stage signals for inspection:

    >>> peaks, r_peaks, info = peak_det_pan_tompkins(ecg, 360.0, return_info=True)  # doctest: +SKIP
    """
    # Inputs and options; the legacy positional names take precedence
    if qrs_width is not None:
        mwi_width = qrs_width
    if refracT is not None:
        t_wave_window = refracT

    x = np.asarray(ecg_data, dtype=float)
    if x.ndim > 1 and np.count_nonzero(np.array(x.shape) > 1) > 1:
        raise ValueError("ecg_data must be a vector")
    fs = _positive(fs, "fs")
    mwi_width = _positive(mwi_width, "qrs_width (mwi_width)")
    t_wave_window = _positive(t_wave_window, "refracT (t_wave_window)")
    refractory = _positive(refractory, "refractory")
    learning_period = _positive(learning_period, "learning_period")
    for name, v in (("rr_low", rr_low), ("rr_high", rr_high), ("rr_missed", rr_missed),
                    ("peak_weight", peak_weight), ("searchback_weight", searchback_weight),
                    ("threshold_fraction", threshold_fraction), ("threshold2_ratio", threshold2_ratio),
                    ("irregular_factor", irregular_factor), ("t_wave_slope_ratio", t_wave_slope_ratio)):
        _positive(v, name)
    if not (np.asarray(rr_count).dtype.kind in "iuf" and np.size(rr_count) == 1
            and rr_count == np.round(rr_count) and rr_count >= 1):
        raise ValueError("rr_count must be a positive integer")
    rr_count = int(rr_count)
    x = x.ravel()
    if not np.all(np.isfinite(x)):
        raise ValueError("ecg_data must be finite (no NaN or Inf)")
    T = x.size
    n_learn = mround(learning_period * fs)  # samples of learning phase 1
    if T < n_learn or T < 2:
        raise ValueError(f"the record ({T} samples) is shorter than the learning period "
                         f"({learning_period} s = {n_learn} samples)")

    # Filters of the paper, designed at 200 Hz; at other rates their lengths follow the same time constants.
    # Low-pass (1 - z^-m)^2 / (1 - z^-1)^2 (m = 6 at 200 Hz: cut-off about 11 Hz, gain m^2 = 36): realized by its
    # impulse response, the triangle (1 + ... + z^-(m-1))^2, which is the same filter without the pole-zero
    # cancellation at z = 1 of the recursion (in floating point, its round-off would accumulate).
    m = max(1, mround(6 * fs / FS_DESIGN))
    b_lp = np.convolve(np.ones(m), np.ones(m)) / m ** 2
    d_lp = m - 1  # the triangle is symmetric about sample m - 1 (5 at 200 Hz; the paper states 6)
    # High-pass: an all-pass delay minus a moving average, z^-d - (1 - z^-2d) / (2d (1 - z^-1)) (d = 16 at 200 Hz:
    # cut-off about 5 Hz, delay 16 samples; the paper's gain 32 = 2d is normalized). The recursion printed by Pan
    # and Tompkins (1985, eq. for y(nT) and its H(z)) uses y(nT - T) where the moving average's own past output is
    # meant; this is the corrected form of Hamilton and Tompkins (1986).
    d_hp = max(1, mround(16 * fs / FS_DESIGN))
    b_hp = -np.ones(2 * d_hp) / (2 * d_hp)
    b_hp[d_hp] = b_hp[d_hp] + 1
    # Five-point derivative (1/8T)[-x(n-2) - 2x(n-1) + 2x(n+1) + x(n+2)], spacing s samples (s = 1 at 200 Hz,
    # +-10 ms), made causal by a delay of 2s samples; the output is in signal units per second.
    s = max(1, mround(fs / FS_DESIGN))
    b_d = np.zeros(4 * s + 1)
    b_d[[0, s, 3 * s, 4 * s]] = np.array([1.0, 2.0, -2.0, -1.0]) * fs / (8 * s)
    d_d = 2 * s
    # Moving-window integrator over N samples (150 ms: 30 samples at 200 Hz).
    N = max(1, mround(mwi_width * fs))
    h_mwi = (N - 1) - (N - 1) // 2  # samples of the window after its center (the compensated delay)

    # Filter with zero initial conditions. The band-pass has a zero DC gain, so removing the first sample only
    # removes the start-up transient of a non-zero baseline. The record is extended by its last value so that
    # every stage has an output for every input sample once its delay is compensated.
    d_bp = d_lp + d_hp
    d_q = d_bp + d_d
    pad = d_q + N
    xp = np.concatenate([x - x[0], np.zeros(pad) + (x[-1] - x[0])])
    f_raw = lfilter(b_hp, 1.0, lfilter(b_lp, 1.0, xp))
    d_raw = lfilter(b_d, 1.0, f_raw)
    q_raw = d_raw ** 2
    i_raw = lfilter(np.ones(N) / N, 1.0, q_raw)
    # Delay compensation: sample n of each stage lines up with input sample n.
    F = f_raw[d_bp:d_bp + T]
    D = d_raw[d_q:d_q + T]
    Q = q_raw[d_q:d_q + T]
    I = i_raw[d_q + h_mwi:d_q + h_mwi + T]
    # The window summed by I[n]: input samples n - (N - 1 - h_mwi) ... n + h_mwi (the QRS window of a peak).
    w_before = N - 1 - h_mwi
    w_after = h_mwi

    # QRS polarity: given, or the sign of the dominant deflections (skewness of the band-passed ECG).
    if ecg_polarity is None:
        if np.max(F) > np.min(F) and skew(F)[0] < 0:  # a flat signal has no skewness
            pol = -1.0
        else:
            pol = 1.0
    else:
        p = np.asarray(ecg_polarity).ravel()
        if p.size != 1 or float(p[0]) not in (1.0, 0.0, -1.0):
            raise ValueError("ecg_polarity must be 1 (positive), 0 or -1 (negative)")
        if float(p[0]) == 1.0:
            pol = 1.0
        else:
            pol = -1.0
    Fp = pol * F

    # Peaks of I: a local maximum (first sample of a plateau) that is the largest value within one integration
    # window on either side; closer maxima belong to the same integrated bump.
    dI = np.diff(I)
    cand = np.flatnonzero(np.concatenate([[False], dI > 0]) & np.concatenate([dI <= 0, [False]]))
    peaks_i = []
    for n in cand:
        n = int(n)
        if (I[n] > np.max(I[max(0, n - N):n])
                and I[n] >= np.max(I[n + 1:min(T, n + N + 1)], initial=-np.inf)):
            peaks_i.append(n)

    # Learning phase 1: SPK is the maximum and NPK the mean of I and of F over the first learning_period.
    st = {"spki": float(np.max(I[:n_learn])), "npki": float(np.mean(I[:n_learn])),
          "spkf": float(np.max(Fp[:n_learn])), "npkf": float(np.mean(Fp[:n_learn]))}
    learning = dict(st)

    st.update(qrs=[], sb=[], thr=[], rr_recent=[], rr_selected=[], rr2=None, irregular=False, last_slope=0.0,
              pending=[])  # pending: peaks since the last QRS eligible for searchback, (n, PEAKI, PEAKF, slope)

    prm = {"fs": fs, "T": T, "w_before": w_before, "w_after": w_after, "refractory": refractory,
           "t_wave_window": t_wave_window, "rr_count": rr_count, "rr_low": rr_low, "rr_high": rr_high,
           "rr_missed": rr_missed, "peak_weight": peak_weight, "searchback_weight": searchback_weight,
           "threshold_fraction": threshold_fraction, "threshold2_ratio": threshold2_ratio,
           "irregular_factor": irregular_factor, "t_wave_slope_ratio": t_wave_slope_ratio}

    for n in peaks_i:
        _searchback(st, n, prm)
        # Refractory period: no QRS within refractory of the previous one; such peaks are ignored.
        if st["qrs"] and n - st["qrs"][-1] < refractory * fs:
            continue
        # PEAKF is the largest band-passed sample in the QRS window of the I peak; the slope, the largest
        # absolute derivative there.
        a, b = _qrs_window(n, prm)
        pk_i = float(I[n])
        pk_f = float(np.max(Fp[a:b + 1]))
        slope = float(np.max(np.abs(D[a:b + 1])))
        t_i1, _, t_f1, _ = _thresholds(st, prm)
        if pk_i > t_i1 and pk_f > t_f1 and not _is_t_wave(st, n, slope, prm):
            st["spki"] = peak_weight * pk_i + (1 - peak_weight) * st["spki"]
            st["spkf"] = peak_weight * pk_f + (1 - peak_weight) * st["spkf"]
            _accept(st, n, slope, False, (t_i1, t_f1), prm)
        else:
            # A noise peak (including a T wave) in both I and F.
            st["npki"] = peak_weight * pk_i + (1 - peak_weight) * st["npki"]
            st["npkf"] = peak_weight * pk_f + (1 - peak_weight) * st["npkf"]
            if not _is_t_wave(st, n, slope, prm):
                st["pending"].append((n, pk_i, pk_f, slope))
    _searchback(st, T - 1, prm)  # the end of the record

    # R peak: the extremum of the band-passed ECG (with the QRS polarity) within the QRS window of each detection.
    peak_indexes = np.zeros(len(st["qrs"]), dtype=int)
    for k, n in enumerate(st["qrs"]):
        a, b = _qrs_window(n, prm)
        peak_indexes[k] = a + int(np.argmax(Fp[a:b + 1]))
    peaks = np.zeros(T)
    peaks[peak_indexes] = 1
    if not return_info:
        return peaks, peak_indexes
    info = {"bandpass": F, "derivative": D, "squared": Q, "integrated": I, "b_lowpass": b_lp, "b_highpass": b_hp,
            "b_derivative": b_d, "mwi_length": N,
            "delays": {"lowpass": d_lp, "highpass": d_hp, "derivative": d_d, "integrator": h_mwi},
            "polarity": pol, "learning": learning, "detections": np.array(st["qrs"], int),
            "searchback": np.array(st["sb"], bool), "thresholds": np.array(st["thr"], float).reshape(-1, 2)}
    return peaks, peak_indexes, info


def _qrs_window(n, prm):
    """The integration window of the I sample n, within the record (0-based, inclusive bounds)."""
    a = max(0, n - prm["w_before"])
    b = min(prm["T"] - 1, n + prm["w_after"])
    return a, b


def _thresholds(st, prm):
    """THRESHOLD I1, I2, F1, F2 from the running peak estimates."""
    t_i1 = st["npki"] + prm["threshold_fraction"] * (st["spki"] - st["npki"])
    t_f1 = st["npkf"] + prm["threshold_fraction"] * (st["spkf"] - st["npkf"])
    if st["irregular"]:
        # Irregular rhythm: the first threshold of each set is halved; the second, defined as half the first,
        # follows it.
        t_i1 = prm["irregular_factor"] * t_i1
        t_f1 = prm["irregular_factor"] * t_f1
    t_i2 = prm["threshold2_ratio"] * t_i1
    t_f2 = prm["threshold2_ratio"] * t_f1
    return t_i1, t_i2, t_f1, t_f2


def _is_t_wave(st, n, slope, prm):
    """A candidate within t_wave_window of the previous QRS with less than t_wave_slope_ratio of its maximal
    slope is a T wave."""
    return (bool(st["qrs"]) and n - st["qrs"][-1] < prm["t_wave_window"] * prm["fs"]
            and slope < prm["t_wave_slope_ratio"] * st["last_slope"])


def _accept(st, n, slope, from_searchback, thr, prm):
    """Record a QRS at the I sample n and update the RR averages."""
    st["thr"].append(thr)
    if st["qrs"]:
        # RR AVERAGE1: the rr_count most recent RR intervals; RR AVERAGE2: the most recent ones within
        # rr_low-rr_high of RR AVERAGE2. Learning phase 2: the first RR interval initializes both.
        rr = n - st["qrs"][-1]
        st["rr_recent"] = _last(st["rr_recent"], prm["rr_count"] - 1) + [rr]
        if st["rr2"] is None or prm["rr_low"] * st["rr2"] <= rr <= prm["rr_high"] * st["rr2"]:
            st["rr_selected"] = _last(st["rr_selected"], prm["rr_count"] - 1) + [rr]
        rr1 = sum(st["rr_recent"]) / len(st["rr_recent"])
        st["rr2"] = sum(st["rr_selected"]) / len(st["rr_selected"])
        # Regular rhythm: every recent RR interval within the limits; then RR AVERAGE2 = RR AVERAGE1.
        st["irregular"] = not all(prm["rr_low"] * st["rr2"] <= r <= prm["rr_high"] * st["rr2"]
                                  for r in st["rr_recent"])
        if not st["irregular"]:
            st["rr_selected"] = list(st["rr_recent"])
            st["rr2"] = rr1
    st["qrs"].append(n)
    st["sb"].append(from_searchback)
    st["last_slope"] = slope
    st["pending"] = []


def _last(v, k):
    """The last k elements of the list v (none for k = 0)."""
    return v[max(0, len(v) - k):]


def _searchback(st, now, prm):
    """No QRS within RR MISSED LIMIT: the largest peak since the last QRS above the second thresholds of I and F
    is a QRS, and SPK moves faster toward it."""
    w = prm["searchback_weight"]
    while st["qrs"] and st["rr2"] is not None and now - st["qrs"][-1] > prm["rr_missed"] * st["rr2"]:
        _, t_i2, _, t_f2 = _thresholds(st, prm)
        ok = [c for c in st["pending"] if c[1] > t_i2 and c[2] > t_f2]
        if not ok:
            return
        c = max(ok, key=lambda c: c[1])  # the first of the largest PEAKI
        st["spki"] = w * c[1] + (1 - w) * st["spki"]
        st["spkf"] = w * c[2] + (1 - w) * st["spkf"]
        later = [e for e in st["pending"] if e[0] > c[0]]
        _accept(st, c[0], c[3], True, (t_i2, t_f2), prm)
        # The later peaks stay eligible unless the new QRS rules them out (refractory period, T wave).
        for e in later:
            if e[0] - c[0] >= prm["refractory"] * prm["fs"] and not _is_t_wave(st, e[0], e[3], prm):
                st["pending"].append(e)


def _positive(v, name):
    """v as a float, or a ValueError unless it is a positive finite scalar."""
    a = np.asarray(v)
    if a.size != 1 or a.dtype.kind not in "iuf" or not (np.isfinite(a.item()) and a.item() > 0):
        raise ValueError(f"{name} must be a positive finite scalar")
    return float(a.item())
