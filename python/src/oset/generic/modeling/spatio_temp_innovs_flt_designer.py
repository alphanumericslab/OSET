"""
spatio_temp_innovs_flt_designer - Designs an innovations filter from ensembles of multichannel
random processes.

Revision History:
    2023: First release (MATLAB)
    2026: Python port; ICA mode uses jade_r; MIN_PHASE through oset._compat.firminphase (a port
        of MATLAB's firminphase)
    2026: The impulse response is the spectral_len-point inverse DFT, centered, of which the
        central filter_len taps are kept (the filter_len-point inverse DFT truncated or zero-padded
        the spectrum, not the impulse response); for an even filter_len the unpaired tap is zero
        (the flip-average paired lag l with -l - 1, multiplying the response by cos(w/2));
        plot_results defaults to False (was True), as in equalizer_filter_design
    2026: A column vector (N, 1) given as template_records is a single channel, as in MATLAB (it
        was read as N one-sample channels and failed)
    2026: params['fs'] has no default (was 1): it is required with plot_results, the only use of
        fs (the design is unchanged)
    2026 (v5.1.0): The filters are designed from 2*pi times the spectra (densities per
        rad/sample), so that unit-variance white noise filtered by h[ch] has the variance and the
        spectrum of source ch, as documented (the taps were sqrt(2*pi) too small: the synthetic
        signal had 1/(2*pi) of the power, -8 dB); the returned spectra are unchanged. The filter
        plot shows |H|^2/(2*pi) against the spectrum. Plot of the spectra: one color and one
        legend entry per statistic for multichannel records (every channel line had its own
        color and legend entry), as in MATLAB.
    2026 (v5.1.0): Help and comments only (code unchanged): references to internal review records
        removed; the text states each change.

Authors:
    Reza Sameni, 2023-2026

Reference:
    A. Papoulis and S. U. Pillai (2002). Probability, Random Variables and Stochastic Processes,
    4th ed., McGraw-Hill (innovations filter and spectral factorization).

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import warnings

import numpy as np

from oset._compat import firminphase, pwelch
from oset.bss.ica.jade_r import jade_r
from oset.generic.filters.smoothness_prior_filter_tikhonov import smoothness_prior_filter_tikhonov

_DEFAULTS = {
    "spatial_filter_type": "BY_PASS",
    "normalize_records": True,
    "keep_mean": True,
    "spectral_len": 512,
    "filter_len": 512,
    "lambda": 10000.0,
    "spectral_averaging_method": "MEDIAN",
    "smooth_spectrum": True,
    "innovation_filter_type": "LINEAR_PHASE",
    "plot_results": False,
}


def spatio_temp_innovs_flt_designer(template_records, params=None):
    """Innovations filters of the channels of a multichannel random process.

    A wide-sense stationary random process can be modeled as white noise filtered by an
    innovations filter, whose squared magnitude response is the power spectral density (PSD) of
    the process. This function designs one innovations filter per channel from an ensemble of
    multichannel recordings, so that new realizations with the same spectra can be synthesized
    by filtering white noise (e.g., realistic EEG or noise backgrounds for ECG/EEG simulations).
    The steps are:

    1. Optional spatial decorrelation of every record (none, PCA or ICA with JADE), so that the
       channels can be modeled independently; the mixing matrix A maps the filtered sources
       back to the channels.
    2. Optional normalization of every channel (zero mean unless keep_mean, unit variance).
    3. Two-sided Welch PSD of every channel of every record (Hamming windows, default
       segmentation of MATLAB's pwelch), and its mean, median, maximum, minimum and max-min
       average over the ensemble; when the mean is not kept, the DC bin of every spectrum is set
       to the global minimum.
    4. Optional smoothing of the selected spectrum with a second-order smoothness-prior
       (Tikhonov) filter, clipped at zero and symmetrized.
    5. Linear-phase filter: the zero-phase impulse response is the inverse DFT of the square
       root of 2*pi times the spectrum (see Notes), of which the central filter_len taps are
       kept; minimum-phase filter: the spectral factor of the autocorrelation of that response
       (firminphase).

    Parameters
    ----------
    template_records : array_like or list of array_like
        One channels x samples matrix, or a list of them (ensembles of the process; all with
        the same number of channels). A vector (1-D, row or column) is a single channel.
        Any amplitude unit.
    params : dict, optional
        Missing fields take the defaults (all defaults if params is None); the parameters used
        are printed when any field other than ``filter_len`` and ``plot_results`` is missing.

        - ``spatial_filter_type``: 'BY_PASS' (default), 'PCA' or 'ICA'.
        - ``normalize_records``: normalize the channels (default True).
        - ``fs``: sampling frequency in Hz, used in the plots only; required with
          ``plot_results`` (no default: a ValueError). The design works on the DFT bins and
          needs no fs.
        - ``keep_mean``: keep the channel-wise means (default True).
        - ``spectral_len``: number of spectral estimation bins (default 512).
        - ``filter_len``: innovations filter length (default 512; best practice
          filter_len = spectral_len, at the cost of long impulse responses). The filter is the
          central part of the zero-phase impulse response (the spectral_len-point inverse DFT
          of the square root of 2*pi times the spectrum), lags -K to K with K = floor((filter_len - 1) /
          2): truncated when filter_len < spectral_len, zero beyond the spectral_len-point
          response when longer (for an even spectral_len the lag spectral_len/2 is split in
          halves between +/-). For an even filter_len the first tap (lag -filter_len/2, with no
          symmetric counterpart) is zero, so the response is symmetric about tap filter_len/2
          (0-based).
        - ``smooth_spectrum``: smooth the spectrum before the design (default True).
        - ``lambda``: Tikhonov regularization parameter of the smoothing (dimensionless;
          default 10000).
        - ``spectral_averaging_method``: 'MEAN', 'MEDIAN' (default), 'MAX', 'MIN' or
          'MAX_MIN_AVG'.
        - ``innovation_filter_type``: 'LINEAR_PHASE' (default) or 'MIN_PHASE' (minimum-phase
          spectral factor by oset._compat.firminphase, a port of MATLAB's; filter_len must be
          odd, an even value is incremented with a warning; slow for long filters).
        - ``plot_results``: plot the spectra and filters (default False).

    Returns
    -------
    h : list of ndarray
        Innovations filter of each channel (filter_len taps).
        Taps in the units of the spatially filtered records (dimensionless when
        normalize_records is true), for unit-variance white innovations: |H(w)|^2 = 2*pi*S(w)
        and, for filter_len = spectral_len, sum(h[ch]**2) is the variance of source ch (the
        mean of 2*pi*S over the bins).
    A : ndarray
        Channels x channels mixing matrix of the spatial filter (identity, PCA eigenvectors or
        pinv of the JADE separating matrix, of the last record).
    S_mean, S_median, S_max, S_min, S_max_min_avg : ndarray
        Channels x spectral_len two-sided spectra (mean, median, maximum, minimum and average
        of the maximum and minimum over the ensemble).
        Power spectral densities per rad/sample, in the squared units of the spatially
        filtered records (dimensionless when normalize_records is true).

    Raises
    ------
    ValueError
        For records with different numbers of channels, or an unknown spatial or innovations
        filter type.

    Notes
    -----
    Synthesis: unit-variance white noise filtered by h[ch] has the selected spectrum and the
    variance of source ch (of the normalized records, i.e. unit variance, when
    normalize_records is True); A mixes the synthetic sources back into channels.

    Scale: the spectra are densities per rad/sample, so that their mean over the bins is the
    variance of the source divided by 2*pi, and unit-variance white noise has the density
    1/(2*pi). The filter is therefore designed from 2*pi*S: |H(w)|^2/(2*pi) = S(w) is the
    density of the filtered unit-variance noise.

    See examples/generic/example_spatio_temp_innovs_flt_designer.py (EEG ensemble, median
    spectra, linear-phase filters).
    """
    p = dict(_DEFAULTS) if params is None else dict(params)
    incomplete = False
    for key in ("spatial_filter_type", "normalize_records", "keep_mean", "spectral_len"):
        if key not in p:
            p[key], incomplete = _DEFAULTS[key], True
    p.setdefault("filter_len", _DEFAULTS["filter_len"])
    if "smooth_spectrum" not in p:
        p["smooth_spectrum"], incomplete = _DEFAULTS["smooth_spectrum"], True
    if "lambda" not in p and p["smooth_spectrum"]:
        p["lambda"], incomplete = _DEFAULTS["lambda"], True
    for key in ("spectral_averaging_method", "innovation_filter_type"):
        if key not in p:
            p[key], incomplete = _DEFAULTS[key], True
    p.setdefault("plot_results", _DEFAULTS["plot_results"])
    # fs (Hz) is used in the plots only, and has no default
    fs = p.get("fs")
    if p["plot_results"] and (fs is None or np.size(fs) != 1 or not np.isfinite(fs) or fs <= 0):
        raise ValueError("params['fs'] (the sampling frequency, in Hz) is required with plot_results")
    if incomplete:
        print("Parameter list is incomplete. Using default parameters:")
        print(p)

    # Records as a list of channels x samples matrices.
    if isinstance(template_records, (list, tuple)):
        records = [np.atleast_2d(np.asarray(r, dtype=float)) for r in template_records]
    else:
        r = np.asarray(template_records, dtype=float)
        # a vector in any orientation is a single channel (as MATLAB)
        records = [r.reshape(1, -1) if r.ndim < 2 or min(r.shape) == 1 else r]
    n_ch = records[0].shape[0]
    if any(r.shape[0] != n_ch for r in records[1:]):
        raise ValueError("All records should have the same number of channels.")
    mean_factor = 0 if p["keep_mean"] else 1  # mean removal factor of the normalization
    if p["filter_len"] % 2 == 0 and p["innovation_filter_type"] == "MIN_PHASE":
        p["filter_len"] += 1
        warnings.warn("Filter length needs to be odd in minimum-phase mode. New filter size: "
                      f"{p['filter_len']}", stacklevel=2)
    nfft = int(p["spectral_len"])

    P = np.zeros((len(records), n_ch, nfft))
    A = np.eye(n_ch)
    for k, x in enumerate(records):
        # Spatial filter (bypass, PCA or ICA) of the record.
        kind = p["spatial_filter_type"]
        if kind == "BY_PASS":
            xd, A = x, np.eye(n_ch)
        elif kind == "PCA":
            _, U = np.linalg.eigh(np.atleast_2d(np.cov(x)))
            xd, A = U.T @ x, U
        elif kind == "ICA":
            B = jade_r(x)
            xd, A = B @ x, np.linalg.pinv(B)
        else:
            raise ValueError(f"Undefined spatial filter type {kind}")
        # Optional normalization, then the two-sided Welch PSD of every channel.
        if p["normalize_records"]:
            xd = (xd - mean_factor * xd.mean(axis=1, keepdims=True)) / xd.std(axis=1, ddof=1,
                                                                              keepdims=True)
        for ch in range(n_ch):
            P[k, ch] = pwelch(xd[ch], None, None, nfft, None, "twosided")[0]

    # Ensemble statistics of the spectra (channels x spectral_len).
    S_mean, S_median = P.mean(axis=0), np.median(P, axis=0)
    S_max, S_min = P.max(axis=0), P.min(axis=0)
    S_max_min_avg = (S_max + S_min) / 2
    # Without the mean, the DC bin is set to the global minimum so that the filters do not
    # reintroduce a DC component.
    if not p["keep_mean"]:
        g = S_min.min()
        for S in (S_mean, S_median, S_max, S_min, S_max_min_avg):
            S[:, 0] = g
    S = {"MEAN": S_mean, "MEDIAN": S_median, "MAX": S_max, "MIN": S_min,
         "MAX_MIN_AVG": S_max_min_avg}[p["spectral_averaging_method"]]

    # Optional smoothing of the spectrum: second-order smoothness prior, negative values clipped
    # (a PSD is non-negative), symmetrized (real impulse response).
    if p["smooth_spectrum"]:
        S_s = np.zeros_like(S)
        for m in range(n_ch):
            v = np.ravel(smoothness_prior_filter_tikhonov(S[m], 2, p["lambda"]))
            v[v < 0] = 0
            S_s[m] = (v + v[::-1]) / 2
    else:
        S_s = S

    # Zero-phase impulse response at the spectral length (lag 0 first): inverse DFT of the square
    # root of 2*pi times the PSD (per rad/sample), so that |H|^2/(2*pi), the PSD of the filtered
    # unit-variance white noise, equals the PSD.
    h0 = np.real(np.fft.ifft(np.sqrt(2 * np.pi * np.abs(S_s)), axis=1))
    spec_len = h0.shape[1]
    # Central taps, lags -K..K (for an even spec_len, lag spec_len/2 is split in halves between +/-)
    filter_len = int(p["filter_len"])
    K = (filter_len - 1) // 2
    lags = np.arange(-K, K + 1)
    h0z = np.zeros((n_ch, lags.size))
    inside = np.abs(lags) < spec_len / 2
    h0z[:, inside] = h0[:, np.mod(lags[inside], spec_len)]
    nyquist_lag = np.abs(lags) == spec_len / 2
    if np.any(nyquist_lag):
        h0z[:, nyquist_lag] = h0[:, [spec_len // 2]] / 2
    h0z = (h0z + h0z[:, ::-1]) / 2  # exactly symmetric
    if filter_len % 2 == 0:
        h0z = np.hstack([np.zeros((n_ch, 1)), h0z])  # the unpaired lag -filter_len/2
    if p["innovation_filter_type"] == "LINEAR_PHASE":
        h = [h0z[ch].copy() for ch in range(n_ch)]
    elif p["innovation_filter_type"] == "MIN_PHASE":
        # Minimum-phase spectral factor of the autocorrelation of the zero-phase response.
        h = [firminphase(np.convolve(h0z[ch], h0z[ch][::-1])) for ch in range(n_ch)]
    else:
        raise ValueError("Undefined innovations filter type")

    if p["plot_results"]:
        _plot(p, S_max, S_min, S_mean, S_median, S_max_min_avg, S_s, h)
    return h, A, S_mean, S_median, S_max, S_min, S_max_min_avg


def _plot(p, S_max, S_min, S_mean, S_median, S_max_min_avg, S_s, h):
    """Plot the ensemble spectra and, per channel, the impulse and magnitude responses of the
    innovations filter against the data spectrum (as the MATLAB plots)."""
    import matplotlib.pyplot as plt
    from scipy.signal import freqz

    fs, n = p["fs"], int(p["spectral_len"])
    ff = fs * np.arange(n) / n
    plt.figure()
    # One color and one legend entry per statistic (the lines of the channels share them)
    for m, (S, label) in enumerate(((S_max, "Max"), (S_min, "Min"), (S_mean, "Mean"),
                                    (S_median, "Median"), (S_max_min_avg, "Min-Max Avg."),
                                    (S_s, f"Smoothed {p['spectral_averaging_method']}"))):
        lines = plt.plot(ff - fs / 2, np.fft.fftshift(10 * np.log10(S), axes=1).T, linewidth=3,
                         color=f"C{m}")
        lines[0].set_label(label)
    plt.xlabel("Frequency (Hz)")
    plt.ylabel("Magnitude response (dB)")
    plt.legend()
    plt.grid(True)
    plt.title("Estimated spectra using different methods")
    for ch, hc in enumerate(h):
        F, H = freqz(hc, 1, worN=512, whole=True)
        fig, ax = plt.subplots(2, 1)
        ax[0].stem(hc)
        ax[0].set_xlabel("n")
        ax[0].set_ylabel("Impulse response")
        ax[0].grid(True)
        ax[1].plot(ff, 10 * np.log10(S_s[ch]), label="Data spectrum")
        # PSD of the filtered unit-variance white noise
        ax[1].plot(fs * F / 2 / np.pi, 10 * np.log10(np.abs(H) ** 2 / (2 * np.pi)),
                   label=r"Innovations filter's squared magnitude response / (2$\pi$)")
        ax[1].set_xlabel("Frequency (Hz)")
        ax[1].set_ylabel("Magnitude response (dB)")
        ax[1].legend()
        ax[1].grid(True)
        fig.suptitle(f"Innovations filter's impulse response in Channel {ch + 1}")
