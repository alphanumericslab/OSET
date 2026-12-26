"""
equalizer_filter_design - Designs an FIR equalizer that gives a signal of power spectrum Sx the
target power spectrum Sy.

Revision History:
    2025: First release (MATLAB)
    2026: Python implementation; flipud -> fliplr symmetrization (as in the MATLAB version);
        moved to under-development; MIN_PHASE (oset._compat.firminphase, a port of MATLAB's
        firminphase); plot_results defaults to False
    2026: Fixes: the impulse response is
        the N-point inverse DFT of sqrt(H2), of which the central filter_len taps are kept (the
        filter_len-point inverse DFT truncated or zero-padded the spectrum); for an even
        filter_len the unpaired tap is zero (the flip-average paired lag l with -l - 1, a
        cos(w/2) factor and a null at fs/2), and 'MIN_PHASE' makes it odd; the spectra are
        mirrored circularly, S[k] with S[N-k] (S[::-1] paired k with N-1-k); the smoothing
        parameters are inputs (smooth_wlen, smooth_threshold) with a threshold relative to the
        local median and a circular window (the absolute threshold 0.05 made the result depend
        on the units of the spectra); Sx is floored at epsilon*max(Sx) with or without smoothing
        (a zero bin gave Inf/NaN taps without smoothing); the unused lambda input is removed;
        input checks. Moved to the toolbox (oset.generic.filters)
    2026: params['fs'] has no default (was 1): it is required with plot_results, the only use of
        fs (the design is unchanged)
    2026 (v5.1.0): Help and comments only (code unchanged): references to internal review records
        removed; the text states each change.

Authors:
    Reza Sameni, 2025-2026

Reference:
    A. Papoulis and S. U. Pillai (2002). Probability, Random Variables and Stochastic Processes,
    4th ed., McGraw-Hill (linear systems with stochastic inputs; spectral factorization).

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import warnings

import numpy as np

from oset._compat import firminphase

_DEFAULTS = {
    "filter_len": 512,
    "smooth_spectrum": True,
    "smooth_wlen": 7,  # bins
    "smooth_threshold": 1.0,  # relative to the local median
    "epsilon": np.finfo(float).eps,  # relative to max(Sx)
    "innovation_filter_type": "LINEAR_PHASE",  # 'LINEAR_PHASE', 'MIN_PHASE'
    "fs": None,  # Hz, plots only; no default: required with plot_results
    "plot_results": False,
}


def _empty(v):
    """MATLAB isempty for a parameter value (None, or an empty array; a string is never empty)."""
    return v is None or (not isinstance(v, str) and np.size(v) == 0)


def _conditional_median_circular(S, wlen, threshold):
    """Replaces the bins that differ from the median of their circular window of wlen bins (odd)
    by more than threshold times that median by the median."""
    n = S.size
    hw = (wlen - 1) // 2
    ext = S[np.mod(np.arange(-hw, n + hw), n)]  # circular extension (DFT bins are periodic)
    m = np.median(np.lib.stride_tricks.sliding_window_view(ext, wlen), axis=1)
    out = S.copy()
    outliers = np.abs(S - m) > threshold * m
    out[outliers] = m[outliers]
    return out


def equalizer_filter_design(Sx, Sy, params=None):
    """Equalizer FIR filter from a source and a target power spectrum.

    A signal x of power spectral density (PSD) Sx filtered by h has the PSD |H|^2*Sx, so the
    equalizer that maps Sx onto a target PSD Sy has the squared magnitude response H2 = Sy/Sx
    (e.g. to give the recordings of one device or database the spectrum of another, before
    training or comparing algorithms across them). The design steps are:

    1. Optional smoothing of Sx and Sy (``smooth_spectrum``): a conditional median filter over a
       circular window of ``smooth_wlen`` bins (the DFT bins are periodic, so the window wraps
       around DC and fs/2): a bin whose value differs from the window median by more than
       ``smooth_threshold`` times that median is replaced by the median; the other bins are
       kept. The threshold is relative to the local level, so the result does not depend on
       the units or the scale of the spectra (narrow lines such as the mains are removed, the
       estimation noise of an averaged Welch spectrum is kept).
    2. Both spectra are made conjugate-symmetric (S[k] averaged with S[N-k], k = 0..N-1, DC
       unchanged), so that the filter is real.
    3. Sx is floored at epsilon*max(Sx) (a zero source bin would give an infinite gain) and
       H2 = Sy/Sx.
    4. Linear-phase filter: the zero-phase impulse response is the N-point inverse DFT of
       sqrt(H2); its central taps, lags -K..K with K = floor((filter_len - 1)/2), are kept (the
       impulse response, not the spectrum, is truncated). Minimum-phase filter: the spectral
       factor (firminphase) of the autocorrelation of that response, which has the same
       magnitude response.

    Parameters
    ----------
    Sx : array_like
        Source PSD (vector of N bins, any orientation), two-sided in DFT order (bin k at
        frequency k*fs/N, k = 0..N-1, as given by a two-sided Welch estimate or
        abs(fft(x))**2), in any power unit (e.g. mV^2/Hz); finite and non-negative, not all
        zero.
    Sy : array_like
        Target PSD (same length and order as Sx). Sx and Sy should be in the same unit, so that
        H2 and h are dimensionless; otherwise h carries the square root of the unit ratio.
    params : dict, optional
        Missing fields (or None / empty values) take the defaults:

        - ``filter_len``: number of filter taps (default 512). The filter keeps the lags -K..K,
          K = floor((filter_len - 1)/2), of the zero-phase response: truncated when
          filter_len < N (the response is then the target smoothed over about fs/filter_len
          Hz), zero beyond lag N/2 when filter_len > N (for an even N the lag N/2 is split in
          halves between +/-). For an even filter_len the first tap (lag -filter_len/2, with no
          symmetric counterpart) is zero, so the response is symmetric about tap filter_len/2
          (0-based). In 'MIN_PHASE' mode filter_len must be odd (an even value is incremented
          with a warning).
        - ``smooth_spectrum``: smooth Sx and Sy (step 1; default True).
        - ``smooth_wlen``: window of the smoothing (bins, odd; an even value is incremented
          with a warning). Default 7 (the original window).
        - ``smooth_threshold``: relative deviation from the window median above which a bin is
          replaced (dimensionless; 1 replaces the bins above twice the local median).
          Default 1.
        - ``epsilon``: floor of Sx relative to its maximum (dimensionless, >= 0; the gain
          sqrt(H2) is then at most sqrt(max(Sy)/(epsilon*max(Sx)))). Default: machine epsilon
          (numerical zeros only).
        - ``innovation_filter_type``: 'LINEAR_PHASE' (default) or 'MIN_PHASE' (through
          oset._compat.firminphase, a port of MATLAB's; slow for long filters).
        - ``fs``: sampling frequency (Hz), used in the plots only; required with
          ``plot_results`` (no default: a ValueError). The design itself works on the DFT bins
          and needs no fs.
        - ``plot_results``: plot the spectra, H2 and the filter (default False).

    Returns
    -------
    h : ndarray
        Equalizer impulse response, filter_len taps (filter_len + 1 for an even filter_len in
        'MIN_PHASE' mode). The linear-phase filter delays the signal by (filter_len - 1)/2
        samples for an odd filter_len, filter_len/2 for an even one.
    H2 : ndarray
        Equalizer squared magnitude response Sy/Sx after the smoothing, symmetrization and
        floor (N bins, DFT order, dimensionless when Sx and Sy share a unit).

    Raises
    ------
    ValueError
        For spectra of different lengths, with negative, NaN or Inf values, or an all-zero Sx;
        a filter_len that is not a positive integer; an unknown filter type.

    Notes
    -----
    - The former input ``lambda`` (Tikhonov smoothing factor) had no effect (its smoothing was
      disabled) and was removed; a given lambda gives a warning.
    - With filter_len = N (odd) and no smoothing, |H| equals sqrt(H2) at the DFT bins.

    Examples
    --------
    Equalize a single-lead ECG to the median spectrum of a 15-lead record (fs = 1 kHz, Welch
    spectra of 3 s windows, 101-tap linear-phase filter):

    >>> from scipy.signal import lfilter
    >>> from oset._compat import pwelch
    >>> fs, nfft = 1000.0, 3000
    >>> win = np.hamming(nfft)
    >>> Sx = pwelch(x, win, 2750, nfft, fs, "twosided")[0]  # doctest: +SKIP
    >>> Sy = np.median([pwelch(y, win, 2750, nfft, fs, "twosided")[0] for y in Y], axis=0)  # doctest: +SKIP
    >>> h, H2 = equalizer_filter_design(Sx, Sy, {"filter_len": 101, "fs": fs})  # doctest: +SKIP
    >>> x_eq = lfilter(h, 1, x)  # delayed by 50 samples  # doctest: +SKIP

    See examples/generic/example_equalizer_filter_design.py.
    """
    p = dict(_DEFAULTS)
    params = params or {}
    if "lambda" in params:
        warnings.warn("equalizer_filter_design: params['lambda'] has no effect (removed in 2026; the "
                      "smoothing is set by smooth_wlen and smooth_threshold)", stacklevel=2)
    p.update({k: v for k, v in params.items() if k in _DEFAULTS and not _empty(v)})

    # Input checks
    Sx = np.asarray(Sx, dtype=float).ravel()
    Sy = np.asarray(Sy, dtype=float).ravel()
    if Sx.size != Sy.size:
        raise ValueError("Sx and Sy must have the same length.")
    both = np.concatenate([Sx, Sy])
    if not np.all(np.isfinite(both)) or np.any(both < 0):
        raise ValueError("Sx and Sy must be finite and non-negative (power spectra).")
    if Sx.max() <= 0:
        raise ValueError("Sx is all zero.")
    filter_len = p["filter_len"]
    if np.size(filter_len) != 1 or filter_len < 1 or filter_len != round(filter_len):
        raise ValueError("filter_len must be a positive integer.")
    filter_len = int(filter_len)
    filter_type = str(p["innovation_filter_type"]).upper()
    if filter_type not in ("LINEAR_PHASE", "MIN_PHASE"):
        raise ValueError(f"Undefined innovation filter type: {p['innovation_filter_type']}")
    if filter_len % 2 == 0 and filter_type == "MIN_PHASE":
        filter_len += 1
        warnings.warn("Filter length needs to be odd in minimum-phase mode. New filter length: "
                      f"{filter_len}", stacklevel=2)
    n = Sx.size

    # 1. Optional smoothing: conditional median filter, circular window, relative threshold
    if p["smooth_spectrum"]:
        wlen = int(p["smooth_wlen"])
        if wlen % 2 == 0:
            wlen += 1
            warnings.warn("smooth_wlen needs to be odd, increasing it by 1", stacklevel=2)
        Sx_s = _conditional_median_circular(Sx, wlen, p["smooth_threshold"])
        Sy_s = _conditional_median_circular(Sy, wlen, p["smooth_threshold"])
    else:
        Sx_s, Sy_s = Sx.copy(), Sy.copy()

    # 2. Conjugate symmetry: bin k averaged with bin N-k (DC unchanged)
    mirror = np.mod(-np.arange(n), n)
    Sx_s = (Sx_s + Sx_s[mirror]) / 2
    Sy_s = (Sy_s + Sy_s[mirror]) / 2

    # 3. Floor of the source spectrum, relative to its maximum, and the squared magnitude response
    floor_level = p["epsilon"] * Sx_s.max()
    Sx_s[Sx_s < floor_level] = floor_level
    H2 = Sy_s / Sx_s

    # 4. Zero-phase impulse response at N points (lag 0 first), then its central taps, lags -K..K
    h0 = np.real(np.fft.ifft(np.sqrt(H2)))
    K = (filter_len - 1) // 2
    lags = np.arange(-K, K + 1)
    h0_zero = np.zeros(lags.size)
    inside = np.abs(lags) < n / 2
    h0_zero[inside] = h0[np.mod(lags[inside], n)]
    nyquist_lag = np.abs(lags) == n / 2  # even N: lag N/2 split in halves between +/-
    if np.any(nyquist_lag):
        h0_zero[nyquist_lag] = h0[n // 2] / 2
    h0_zero = (h0_zero + h0_zero[::-1]) / 2  # exactly symmetric
    if filter_len % 2 == 0:
        h0_zero = np.concatenate([[0.0], h0_zero])  # the unpaired lag -filter_len/2

    if filter_type == "LINEAR_PHASE":
        h = h0_zero
    else:
        # Autocorrelation of the zero-phase response, then its minimum-phase spectral factor
        h = np.asarray(firminphase(np.convolve(h0_zero, h0_zero[::-1])), dtype=float).ravel()

    if p["plot_results"]:
        if _empty(p["fs"]) or np.size(p["fs"]) != 1 or not np.isfinite(p["fs"]) or p["fs"] <= 0:
            raise ValueError("params['fs'] (the sampling frequency, in Hz) is required with plot_results")
        import matplotlib.pyplot as plt
        from scipy.signal import freqz

        ff = p["fs"] * np.arange(n) / n - p["fs"] / 2
        _, ax = plt.subplots(1, 2, figsize=(14, 5))
        with np.errstate(divide="ignore"):
            for v, lbl, lw in ((Sx, "Sx", 3), (Sx_s, "Sx_smoothed", 2), (Sy, "Sy", 3),
                               (Sy_s, "Sy_smoothed", 2), (H2, "H^2", 3)):
                ax[0].plot(ff, np.fft.fftshift(10 * np.log10(v)), label=lbl, linewidth=lw)
        ax[0].set_xlabel("Frequency (Hz)")
        ax[0].set_ylabel("Magnitude (dB)")
        ax[0].legend()
        ax[0].grid(True)
        ax[0].set_title("Source (Sx) and target (Sy) spectra and equalizer squared magnitude (H^2)")
        ax[1].stem(h)
        ax[1].grid(True)
        ax[1].set_xlabel("n")
        ax[1].set_ylabel("Impulse response")
        w, H = freqz(h, 1, 1000, whole=True, fs=p["fs"])
        _, ax2 = plt.subplots(2, 1, figsize=(9, 6))
        with np.errstate(divide="ignore"):
            ax2[0].plot(w, 20 * np.log10(np.abs(H)))
        ax2[0].set_ylabel("Magnitude (dB)")
        ax2[1].plot(w, np.unwrap(np.angle(H)) * 180 / np.pi)
        ax2[1].set_ylabel("Phase (degrees)")
        ax2[1].set_xlabel("Frequency (Hz)")
        for a in ax2:
            a.grid(True)
    return h, H2
