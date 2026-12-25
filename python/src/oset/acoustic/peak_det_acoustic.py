"""
peak_det_acoustic - Detects heart beats in acoustic cardiac signals (SCG, PCG, 1-D Doppler) for
heart rate analysis.

Revision History:
    2024: First release (MATLAB)
    2026: Python implementation (0-based peak indexes); the legacy HRSmoother2 call is replaced
        by an identical local function
    2026: A given spectrogram_win_overlap is converted from seconds to samples, as the default
        is; the wavelet decomposition uses wden_type, as the reconstruction does (identical for
        the default 'sym4')
    2026: 'MATCHED' implemented as a matched filter (time-reversed template) with delay
        compensation; the envelopes clip the smoothed power at zero before the square root (NaN
        at the borders otherwise); new params compute_inst_params computes the instantaneous
        outputs without plots; hr of a single peak is NaN
    2026: Help: the default 'WAVELET' band (about 2-8 Hz) is stated as the SCG/Doppler setting,
        with a recommended 'CUSTOM' band-pass of about 25-150 Hz for PCG; the default example
        signal is an SCG (it was called a PCG). No change of behaviour.

Authors:
    Reza Sameni, 2024-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import lfilter, windows

from oset._compat import filtfilt, findpeaks, imodwt, modwt, mround
from oset.ecg.denoising.ecg_den_seg_wise_smoother import ecg_den_seg_wise_smoother
from oset.generic.filters.saturation_tanh import saturation_tanh
from oset.generic.time_frequency.instantaneous_signal_params import instantaneous_signal_params

# (name, default, conversion) in the MATLAB order of the defaults; durations are given in seconds
# and converted to samples: "round" rounds, "inst" also keeps at least one sample
_DEFAULTS = [
    ("plot_results", True, None), ("plot_inst_freq", True, None), ("compute_inst_params", False, None),
    ("inst_params_wlen", 0.03, "inst"), ("inst_params_smoothing_wlen", 3.0, "round"),
    ("inst_params_smoothing_lambda", 10.0, None), ("tanh_saturation_ksigma", 5.0, None),
    ("plot_spectrogram", False, None), ("spectrogram_wlen", 0.15, "round"),
    ("spectrogram_win_overlap", 0.14, "round"), ("spectrogram_nfft", 64, None),
    ("filter_type", "WAVELET", None), ("matched_filter_template", None, None),
    ("h_bp_b", None, None), ("h_bp_a", None, None),
    ("env_avg_wlen1", 0.13, "round"), ("env_avg_wlen2", 0.23, "round"),
    ("env_avg_wlen3", 0.37, "round"), ("peaks_min_dist", 0.6, "round"),
    ("peaks_prom_fraction", 0.05, None), ("hr_max_jumps", 20.0, None),
    ("hr_smoothing_window", 25, None), ("wden_type", "sym4", None),
]


def _missing(params, key):
    """True if params[key] is absent, None or empty (MATLAB isfield/isempty test)."""
    v = params.get(key)
    return v is None or (not isinstance(v, str) and np.size(v) == 0)


def _hr_conditional_median(x, max_jump, wlen):
    """Conditional median smoothing of a heart rate series (the legacy HRSmoother2, 'normal' mode).

    The median of each sample's neighbourhood [n - wlen, n + wlen] (truncated at the ends) is
    computed; samples deviating from it by max_jump or more are replaced by it, the others are
    kept, so isolated detection errors are corrected without smoothing genuine heart rate
    changes. NaN samples propagate to the medians of their neighbourhood.
    """
    T = len(x)
    med = np.array([np.median(x[max(j - wlen, 0):min(j + wlen, T - 1) + 1]) for j in range(T)])
    y = x.copy()
    J = np.abs(x - med) >= max_jump
    y[J] = med[J]
    return y


def peak_det_acoustic(samples, fs, params=None):
    """Detect heart beats in an acoustic cardiac signal (SCG, PCG, 1-D Doppler) for heart rate analysis.

    Beat detector for acoustic and vibrational cardiac signals, such as seismocardiograms (SCG),
    phonocardiograms (PCG) and one-dimensional Doppler signals, where each beat appears as a burst
    of energy rather than a sharp wave. The method has five stages:

    1. Saturation: the zero-mean signal is passed through a soft tanh saturation at
       ``tanh_saturation_ksigma`` times its standard deviation (``saturation_tanh``, 'ksigma'
       mode), which limits impulsive artifacts without creating discontinuities.
    2. Band-pass filtering (``filter_type``) to keep the frequency band where the beat bursts
       dominate: 'WAVELET' (default) keeps the maximal overlap discrete wavelet transform
       (MODWT) details of levels ``wden_upper_level`` to ``wden_lower_level`` and reconstructs
       with the inverse MODWT (detail level j spans about fs/2^(j+1) to fs/2^j Hz, so the default
       levels, from 7 Hz and 3 Hz, keep about 2 to 8 Hz at fs = 1000 Hz; this default band is the
       setting for SCG and 1-D Doppler type signals, whose beat bursts are low-frequency
       vibrations, and is not suited to a raw PCG, whose heart sounds have their energy above
       about 25 Hz: use 'CUSTOM' for a PCG, see below); 'MATCHED' is a matched
       filter: the cross-correlation of the saturated signal with a beat template (FIR filter
       with the time-reversed template), scaled to the standard deviation of the saturated
       signal, with its delay compensated; 'CUSTOM' applies the zero-phase filter
       (``h_bp_b``, ``h_bp_a``) by filtfilt; 'BYPASS' skips the filtering. Recommended setting
       for a PCG: 'CUSTOM' with a band-pass of about 25 to 150 Hz (e.g. a 4th-order Butterworth
       design, see the examples), the band of the heart sound envelope features of the PCG
       segmentation of Schmidt et al. (2010), as reviewed by Liu et al. (2016); fs must then
       exceed 300 Hz.
    3. Power envelope: the filtered signal is squared, smoothed by zero-phase moving averages of
       three lengths (``env_avg_wlen1/2/3``) and square-rooted (local RMS); the geometric mean
       of the three envelopes reinforces the peaks they share and attenuates those that depend
       on a single window length.
    4. Peak detection: the local maxima of the envelope at least ``peaks_min_dist`` apart are
       found first without a prominence constraint; the minimum prominence is then set to
       ``peaks_prom_fraction`` times the median height of these peaks, and the detection is
       repeated with it. This makes the threshold relative to the typical beat amplitude of the
       record.
    5. Heart rate: the beat-to-beat rate 60*fs/diff(peak_indexes) (bpm), smoothed by a
       conditional median filter that replaces the beats deviating by ``hr_max_jumps`` bpm or
       more from the median of the 2*hr_smoothing_window + 1 neighbouring beats by that median.

    Optionally, the sliding-window instantaneous amplitude, frequency and bandwidth of the input
    (``instantaneous_signal_params``) and its spectrogram are computed and plotted; they help
    design the filter for a new type of signal. The default parameters are generic; they should
    be adapted to the signal type and sampling rate.

    Parameters
    ----------
    samples : array_like
        Acoustic or vibrational cardiac signal (vector, any orientation; any amplitude unit;
        processed as a zero-mean 1-D array).
    fs : float
        Sampling frequency (Hz).
    params : dict, optional
        Parameters; missing or None/empty entries take their defaults (durations are given in
        seconds and converted to samples internally):

        - verbose (bool): print the default values applied. Default True.
        - plot_results (bool): plot the processing stages, the detected peaks and the heart
          rate. Default True.
        - plot_inst_freq (bool): plot the instantaneous amplitude and frequency analysis.
          Default True.
        - compute_inst_params (bool): compute the six instantaneous outputs without plotting
          them (they are also computed when plot_inst_freq is set). Default False.
        - inst_params_wlen: sliding window length of the instantaneous analysis (s).
          Default 0.03.
        - inst_params_smoothing_wlen: segment length of the smoothness-prior filter applied to
          the instantaneous frequency (s). Default 3.0.
        - inst_params_smoothing_lambda: regularization factor of that filter (second-order
          difference prior, ``ecg_den_seg_wise_smoother``). Default 10.0.
        - tanh_saturation_ksigma: saturation level, in multiples of the standard deviation of
          the zero-mean input. Default 5.0.
        - plot_spectrogram (bool): plot the spectrogram of the input (computationally
          demanding; for short segments and filter design). Default False.
        - spectrogram_wlen: spectrogram (Hamming) window length (s). Default 0.15.
        - spectrogram_win_overlap: overlap of consecutive spectrogram windows (s). Default 0.14.
        - spectrogram_nfft: number of DFT points of the spectrogram. Default 64.
        - filter_type: 'WAVELET', 'MATCHED', 'CUSTOM' or 'BYPASS' (see above). Default
          'WAVELET' (about 2 to 8 Hz: the SCG and Doppler setting; for a PCG use 'CUSTOM' at
          about 25 to 150 Hz). A custom filter designed for the signal type usually performs
          better.
        - matched_filter_template: beat template of the 'MATCHED' filter (vector, any
          orientation, not longer than the signal; required for 'MATCHED', ValueError
          otherwise). The filter delay is compensated: an event whose template sample L // 2
          (the centre for an odd template length L) is at sample n gives the matched filter
          peak at sample n (the last samples are zero-padded). Default None.
        - h_bp_b, h_bp_a: numerator and denominator coefficients of the 'CUSTOM' filter.
          Default None.
        - wden_type: mother wavelet of the 'WAVELET' filter. Default 'sym4'.
        - wden_upper_level, wden_lower_level: first and last MODWT detail levels kept by the
          'WAVELET' filter (wden_upper_level <= wden_lower_level, else ValueError). Defaults
          round(log2(fs/min(7, fs/2))) and round(log2(fs/3)).
        - env_avg_wlen1, env_avg_wlen2, env_avg_wlen3: moving average lengths of the power
          envelopes (s). Defaults 0.13, 0.23, 0.37.
        - peaks_min_dist: minimum distance between peaks (s). Default 0.6, i.e. at most 100
          beats per minute (adjust to the application).
        - peaks_prom_fraction: minimum peak prominence, as a fraction of the median height of
          the envelope peaks. Default 0.05.
        - hr_max_jumps: deviation from the local median (bpm) beyond which a heart rate sample
          is replaced in hr_smoothed. Default 20.0.
        - hr_smoothing_window: half-width of the median window of hr_smoothed (beats).
          Default 25.
        - plot_time_unit: time axis of the plots, 'seconds' or 'minutes'. Default 'seconds'.

    Returns
    -------
    peak_indexes : ndarray of int
        Indexes of the detected beats (0-based samples).
    hr : ndarray
        Beat-to-beat heart rate (bpm) at each detected beat, from the interval to the previous
        beat; the first value repeats the second. NaN for a single detected peak, empty for none.
    hr_smoothed : ndarray
        hr after conditional median smoothing (bpm).
    samples_sat : ndarray
        Zero-mean input after tanh saturation (units of the input samples).
    samples_sat_bp : ndarray
        samples_sat after the selected filter (units of the input samples).
    samples_sat_bp_env : ndarray
        Power envelope of samples_sat_bp: geometric mean of the three local RMS envelopes (units
        of the input samples).
    amp_inst, f_inst, f_inst_smoothed, f_hilbert, amp_hilbert, bw_inst : ndarray or None
        Instantaneous analysis of the input (see ``instantaneous_signal_params``), computed only
        when plot_inst_freq or compute_inst_params is set (None otherwise; [] in MATLAB):
        amplitude (RMS over the sliding window; units of the input samples), mean frequency (spectral centroid over the
        sliding window, Hz), that frequency smoothed by the piece-wise smoothness-prior
        (Tikhonov) filter ``ecg_den_seg_wise_smoother`` (Hz), frequency (Hz) and amplitude (units
        of the input samples) of the analytic signal (Hilbert transform), and bandwidth (spectral standard deviation over the
        sliding window, Hz).

    Notes
    -----
    The 'WAVELET' filter requires PyWavelets (through ``oset._compat.modwt``). The spectrogram
    plot uses ``matplotlib.pyplot.specgram`` with ``pad_to = max(spectrogram_nfft,
    spectrogram_wlen)``.

    References
    ----------
    Percival DB, Walden AT. Wavelet Methods for Time Series Analysis. Cambridge University
    Press, 2000. (MODWT used by the 'WAVELET' filter)

    Schmidt SE, Holst-Hansen C, Graff C, Toft E, Struijk JJ. Segmentation of heart sound
    recordings by a duration-dependent hidden Markov model. Physiological Measurement,
    31(4):513-529, 2010. https://doi.org/10.1088/0967-3334/31/4/004

    Liu C, Springer D, Li Q, et al. An open access database for the evaluation of heart sound
    algorithms. Physiological Measurement, 37(12):2181-2213, 2016.
    https://doi.org/10.1088/0967-3334/37/12/2181 (section 3.4: the features of Schmidt et al. in
    the 25-50, 50-100 and 100-150 Hz bands)

    Examples
    --------
    Default parameters ('WAVELET', about 2-8 Hz) for an SCG or 1-D Doppler signal sampled at
    fs = 1000 Hz, without plots:

    >>> opts = {"verbose": False, "plot_results": False, "plot_inst_freq": False}
    >>> out = peak_det_acoustic(scg_signal, 1000.0, opts)  # doctest: +SKIP
    >>> peak_indexes, hr, hr_smoothed = out[:3]  # doctest: +SKIP

    Recommended setting for a PCG sampled at 2000 Hz: 4th-order Butterworth band-pass of
    25-150 Hz (heart sound band, see above):

    >>> from scipy.signal import butter
    >>> b, a = butter(4, [25, 150], btype="bandpass", fs=2000.0)  # doctest: +SKIP
    >>> params_pcg = {**opts, "filter_type": "CUSTOM", "h_bp_b": b, "h_bp_a": a}  # doctest: +SKIP
    >>> out = peak_det_acoustic(pcg_signal, 2000.0, params_pcg)  # doctest: +SKIP

    Custom 5-7 Hz equiripple FIR band-pass for an SCG sampled at 100 Hz:

    >>> from scipy.signal import remez
    >>> b = remez(101, [0, 4, 5, 7, 8, 50], [0, 1, 0], fs=100)  # doctest: +SKIP
    >>> params = {"filter_type": "CUSTOM", "h_bp_b": b, "h_bp_a": 1.0, "verbose": False}  # doctest: +SKIP
    >>> out = peak_det_acoustic(scg_signal, 100.0, params)  # doctest: +SKIP
    """
    # Parameters: missing or empty entries take their defaults; durations in seconds -> samples
    params = dict(params or {})
    if _missing(params, "verbose"):
        params["verbose"] = True
    verbose = params["verbose"]
    if verbose:
        print("displaying all default parameters in verbose mode; set params.verbose=false for silent mode")
    for key, default, conv in _DEFAULTS:
        given = not _missing(params, key)
        if not given:
            params[key] = default
            if verbose:
                print(f"params.{key} = {default}")
        if conv == "inst":
            params[key] = max(1, int(mround(params[key] * fs)))
        elif conv == "round":
            params[key] = int(mround(params[key] * fs))
    # MODWT band of the 'WAVELET' filter: detail level j spans about fs/2^(j+1) to fs/2^j Hz, so the
    # levels whose upper edge is nearest to f_high = min(7, fs/2) and f_low = 3 Hz bound the kept band
    if _missing(params, "wden_upper_level"):
        params["wden_upper_level"] = int(mround(np.log2(fs / min(7.0, fs / 2))))
    if _missing(params, "wden_lower_level"):
        params["wden_lower_level"] = int(mround(np.log2(fs / 3.0)))
    if params["wden_upper_level"] > params["wden_lower_level"]:
        raise ValueError("requested wavelet band too narrow, or sampling frequency is too low.")
    if _missing(params, "plot_time_unit"):
        params["plot_time_unit"] = "seconds"

    # work on a zero-mean 1-D signal
    samples = np.asarray(samples, dtype=float).ravel()
    n = len(samples)
    if params["plot_time_unit"] == "seconds":
        time, time_label = np.arange(n) / fs, "time(s)"
    elif params["plot_time_unit"] == "minutes":
        time, time_label = np.arange(n) / fs / 60, "time(min)"
    else:
        raise ValueError("undefined plot time unit")
    samples = samples - np.mean(samples)

    # instantaneous amplitude, frequency and bandwidth of the input over centred (non-causal)
    # rectangular windows (useful for designing custom filters); the instantaneous frequency is
    # smoothed by a second-order difference smoothness prior
    amp_inst = f_inst = f_inst_smoothed = f_hilbert = amp_hilbert = bw_inst = None
    if params["plot_inst_freq"] or params["compute_inst_params"]:
        w = params["inst_params_wlen"]
        out = instantaneous_signal_params(samples, fs, w, np.ones(w), 0, 1)
        amp_inst, f_inst, bw_inst, f_hilbert, amp_hilbert = out[0], out[1], out[2], out[6], out[7]
        f_inst_smoothed, _ = ecg_den_seg_wise_smoother(f_inst, 2, params["inst_params_smoothing_wlen"],
                                                    params["inst_params_smoothing_lambda"])
    if params["plot_inst_freq"]:
        fig, ax = plt.subplots(2, 1)
        ax[0].plot(time, samples)
        ax[0].plot(time, amp_hilbert)
        ax[0].plot(time, amp_inst)
        ax[0].legend(["Signal", "Hilbert envelope", "Power envelope"])
        ax[0].set_ylabel("Amplitude")
        for v in (f_hilbert, f_inst, f_inst_smoothed, bw_inst):
            ax[1].plot(time, v)
        ax[1].legend(["Inst freq Hilbert", "Inst freq", "Inst freq smoothed", "Inst bandwidth"])
        ax[1].set_ylabel("Frequency(Hz)")
        for a in ax:
            a.set_xlabel(time_label)
            a.grid(True)
        fig.suptitle("Signal vs Hilbert amplitude and instantaneous frequencies using "
                     "density-based and Hilbert method")
    if params["plot_spectrogram"]:
        plt.figure()
        L = params["spectrogram_wlen"]
        plt.specgram(samples, NFFT=L, Fs=fs, window=windows.hamming(L),
                     noverlap=params["spectrogram_win_overlap"], pad_to=max(params["spectrogram_nfft"], L))
        plt.title("Spectrogram")

    # soft-saturate the amplitude outliers at k times the standard deviation
    samples_sat = saturation_tanh(samples, params["tanh_saturation_ksigma"], "ksigma")
    # band-pass filtering to keep the band of the beat bursts
    ft = params["filter_type"]
    if ft == "BYPASS":
        samples_sat_bp = samples_sat
    elif ft == "WAVELET":
        lo, up = int(params["wden_lower_level"]), int(params["wden_upper_level"])
        # keep the MODWT details of levels wden_upper_level to wden_lower_level (0-based rows
        # up - 1 to lo - 1; the scaling
        # coefficients and the other details are zeroed) and reconstruct
        wt = modwt(samples_sat, params["wden_type"], lo)
        wtrec = np.zeros_like(wt)
        wtrec[up - 1:lo] = wt[up - 1:lo]
        samples_sat_bp = np.ravel(imodwt(wtrec, params["wden_type"]))
    elif ft == "MATCHED":
        template = np.ravel(params["matched_filter_template"]) if not _missing(params, "matched_filter_template") \
            else np.zeros(0)
        L = len(template)
        if L == 0 or L > n:
            raise ValueError("filter_type 'MATCHED' requires a matched_filter_template no longer than the signal.")
        # FIR filter with the time-reversed template: cross-correlation with the template,
        # scaled to the standard deviation of the saturated signal
        y = lfilter(template[::-1], [1.0], samples_sat)
        y = np.std(samples_sat, ddof=1) * y / np.std(y, ddof=1)
        # delay compensation: the output peaks L - 1 - L // 2 samples after the template sample
        # L // 2 of the matching event
        lag = L - 1 - L // 2
        samples_sat_bp = np.concatenate([y[lag:], np.zeros(lag)])
    elif ft == "CUSTOM":
        samples_sat_bp = filtfilt(np.ravel(params["h_bp_b"]), np.ravel(params["h_bp_a"]), samples_sat)
    else:
        raise ValueError("Unknown preprocessing filter")

    # local RMS envelopes: zero-phase moving average of the power over three window lengths (the
    # reflected border extension of filtfilt can make the smoothed power slightly negative: clipped
    # at zero before the square root); their geometric mean reinforces the peaks common to all
    envs = [np.sqrt(np.maximum(filtfilt(np.ones(w), [w], samples_sat_bp ** 2), 0.0))
            for w in (params["env_avg_wlen1"], params["env_avg_wlen2"], params["env_avg_wlen3"])]
    samples_sat_bp_env = (envs[0] * envs[1] * envs[2]) ** (1 / 3)

    # first pass: all envelope peaks at least peaks_min_dist apart, without prominence constraint;
    # the minimum prominence of the second pass is relative to their median height (typical beat)
    _, all_peaks = findpeaks(samples_sat_bp_env, "MinPeakDistance", params["peaks_min_dist"])
    prominence = params["peaks_prom_fraction"] * np.median(samples_sat_bp_env[all_peaks])
    _, peak_indexes = findpeaks(samples_sat_bp_env, "MinPeakDistance", params["peaks_min_dist"],
                                "MinPeakProminence", prominence)
    # beat-to-beat heart rate (bpm); the first beat has no previous interval and repeats the second
    if len(peak_indexes) > 1:
        hr = 60 * fs / np.diff(peak_indexes)
        hr = np.concatenate([hr[:1], hr])
    else:  # no heart rate from fewer than two peaks
        hr = np.full(len(peak_indexes), np.nan)
    # replace the heart rate jumps by the local median
    hr_smoothed = _hr_conditional_median(hr, params["hr_max_jumps"], int(params["hr_smoothing_window"]))

    if params["plot_results"]:
        plt.figure()
        for v in (samples, samples_sat, samples_sat_bp, samples_sat_bp_env):
            plt.plot(time, v)
        plt.plot(time[peak_indexes], samples_sat_bp_env[peak_indexes], "o", markersize=18)
        plt.legend(["samples", "samples_sat", "samples_sat_bp", "samples_sat_bp_env", "peak_indexes"])
        plt.grid(True)
        plt.xlabel(time_label)
        plt.ylabel("Amplitude")
        plt.title("Input vs processed signals")
        plt.figure()
        plt.plot(time[peak_indexes], hr)
        plt.plot(time[peak_indexes], hr_smoothed)
        plt.grid(True)
        plt.xlabel(time_label)
        plt.ylabel("Heart rate (bpm)")
        plt.legend(["Raw HR", "Smoothed HR"])
        plt.title("Raw and smoothed heart rate time-series")
    return (peak_indexes, hr, hr_smoothed, samples_sat, samples_sat_bp, samples_sat_bp_env, amp_inst,
            f_inst, f_inst_smoothed, f_hilbert, amp_hilbert, bw_inst)
