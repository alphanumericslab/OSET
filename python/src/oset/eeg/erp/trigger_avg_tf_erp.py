"""
trigger_avg_tf_erp - Trigger-averaged time-frequency power map of the EEG around the movement
onset (STFT, CWT or narrow-band channels).

Source:
    Adapted from the ERP_Connectivity_EMG_Analysis toolbox (Esmaeil Seraj and Karthiga
    Mahalingam, 2018; https://github.com/EsiSeraj/ERP_Connectivity_EMG_Analysis; user guide: E.
    Seraj and K. Mahalingam, arXiv:1907.02862), where it was named trigger_avg_TF_erp. Migrated
    into OSET in 2026 with these changes: snake_case name (trigger_avg_TF_erp remains as a
    deprecated MATLAB wrapper); calls baseline_sliding_window_twice and bp_filter_complex_ma (it
    had local copies of BaseLine2 and BPFilter5); the method check that made every call fail
    fixed; onset_time may be a vector; window lengths are inputs in seconds; 'STFT' averages the
    power |S|.^2 (it averaged S); 'CWT' on an analytic Morlet filterbank (the legacy cwt syntax
    was removed from MATLAB); time_vec common to all trials; Python port. Details under Revision
    History.

Revision History:
    2018: First release (MATLAB, ERP_Connectivity_EMG_Analysis toolbox, trigger_avg_TF_erp)
    2026: Python implementation
    2026: Window lengths are inputs in seconds (stft_window, stft_overlap, stft_freq_step,
        baseline_windows), with the former samples at 2048 Hz as defaults (identical windows at
        2048 Hz); trials shorter than the STFT window are an error. 'STFT' averages the power
        |S|^2 over the trials (was the complex S, which keeps only the phase-locked activity).
        'CWT' implemented (analytic Morlet filterbank, frequency grid cwt_freq_limits and
        cwt_voices_per_octave, averaging |W|^2; was NotImplementedError). time_vec from
        trigger_synch is (1, ..., N) / fs, common to all trials (was the sample numbers of the
        last trial / fs)

Authors:
    Esmaeil Seraj, Karthiga Mahalingam, 2018
    Reza Sameni, 2026: Python port

References:
    [1] E. Seraj and K. Mahalingam, "Essential Motor Cortex Signal Processing: an ERP and
        functional connectivity MATLAB toolbox - User Guide, Version 1.0," arXiv:1907.02862, 2019.
    [2] G. Pfurtscheller and F. H. Lopes da Silva, "Event-related EEG/MEG synchronization and
        desynchronization: basic principles," Clinical Neurophysiology, vol. 110, no. 11,
        pp. 1842-1857, 1999. https://doi.org/10.1016/s1388-2457(99)00141-8

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import mround, spectrogram
from oset.eeg.erp.trigger_synch import trigger_synch
from oset.generic.filters.baseline_sliding_window_twice import baseline_sliding_window_twice
from oset.generic.filters.bp_filter_complex_ma import bp_filter_complex_ma


def trigger_avg_tf_erp(eeg, fs, onset_time, duration=None, method=None, emg=None, stft_window=None,
                       stft_overlap=None, stft_freq_step=None, baseline_windows=None,
                       cwt_freq_limits=None, cwt_voices_per_octave=None):
    """Trigger-averaged time-frequency power map of the EEG around the movement onset.

    Time-frequency counterpart of trigger_avg_erp: the event-related power changes (ERD/ERS) of
    all the EEG rhythms at once [1, 2]. The trials are aligned on their movement onsets
    (trigger_synch); a time-frequency power map of every trial is computed by one of three
    methods and averaged over the trials. Averaging the power (rather than the complex
    transform) keeps the activity that is not phase-locked to the onset (induced activity)
    together with the evoked activity.

    - 'STFT': short-time Fourier transform (spectrogram, Hamming window of stft_window seconds,
      hop stft_window - stft_overlap, DFT step about stft_freq_step Hz); the map is the average
      of |S|^2. Fixed time-frequency resolution, set by the window.
    - 'CWT': continuous wavelet transform with the analytic Morlet wavelet (omega0 = 6, as
      MATLAB's 'amor'), center frequencies cwt_freq_limits[0] * 2^(j / cwt_voices_per_octave),
      j = 0, 1, ..., up to cwt_freq_limits[1]; the map is the average of |W|^2. Constant relative
      bandwidth: fine time resolution at high frequencies, fine frequency resolution at low
      frequencies (see Notes).
    - 'NBCH': narrow-band channels: band-pass filters of 4 Hz bandwidth centered at 1, 2, ...,
      40 Hz (bp_filter_complex_ma, order 10); the map is the average of the squared outputs,
      smoothed in time by two cascaded moving averages (baseline_windows), as trigger_avg_erp
      for one band.

    Parameters
    ----------
    eeg : list of array_like
        The trials, each a vector of the EEG channel of interest (any amplitude unit).
    fs : float
        Sampling frequency (Hz); need not be an integer.
    onset_time : array_like
        Onset times (s from the start of each trial), one per trial (see trigger_synch; a NaN
        onset skips its trial).
    duration : float, optional
        Duration kept after the onset (s). Default 2.
    method : {'STFT', 'CWT', 'NBCH'}, optional
        Time-frequency method. Default 'STFT'.
    emg : list of array_like, optional
        Trials of the EMG channel of interest, synchronized like eeg (any amplitude unit). Default
        none.
    stft_window : float, optional
        'STFT' Hamming window length (s); round(stft_window * fs) samples (MATLAB rounding).
        Default 1024 / 2048 = 0.5 s (the 1024 samples tuned for 2048 Hz).
    stft_overlap : float, optional
        'STFT' overlap of consecutive windows (s, 0 <= stft_overlap < stft_window). Default
        1020 / 2048 s, a hop of 4 samples at 2048 Hz. The hop is converted to samples,
        max(1, round((stft_window - stft_overlap) * fs)), and the overlap is the window minus
        the hop (a rounded overlap could equal the window at low rates).
    stft_freq_step : float, optional
        'STFT' DFT frequency step (Hz). Default 1 (the 2048-point DFT at 2048 Hz). The DFT length
        is max(round(fs / stft_freq_step), window samples): never shorter than the window, so the
        step is finer for windows longer than 1 / stft_freq_step.
    baseline_windows : float or array_like of 2 floats, optional
        'NBCH' lengths (s) of the two moving averages that smooth the band power (a scalar is
        used for both). Default [500, 500] / 2048 s, i.e. 244 ms each.
    cwt_freq_limits : array_like of 2 floats, optional
        'CWT' [lowest, highest] wavelet center frequency (Hz), 0 < lowest < highest < fs/2.
        Default [1, 40], the range of 'NBCH'.
    cwt_voices_per_octave : int, optional
        'CWT' number of center frequencies per octave, a positive integer. Default 10.

    Returns
    -------
    erp_tf : ndarray
        Time-frequency power map averaged over the trials, frequencies x times (real; squared
        units of eeg).
    synch_eeg : list of ndarray
        Synchronized EEG trials (trigger_synch; units of eeg).
    trigger_time_sec : float
        Onset time on the synchronized axis (s).
    time_vec : ndarray
        Time vector (s): the STFT segment centers from the start of the synchronized trials
        ('STFT'), or (1, ..., N) / fs from trigger_synch ('CWT', 'NBCH'), with the onsets at
        trigger_time_sec.
    freq_vec : ndarray
        Frequencies (Hz): the DFT bins from 0 to fs/2 ('STFT'), the wavelet center frequencies
        ('CWT', ascending), 1, ..., 40 ('NBCH').
    synch_emg : list of ndarray
        Synchronized EMG trials (units of emg; only returned when emg is given).

    Raises
    ------
    TypeError
        If method is not a string.
    ValueError
        For an unknown method; window lengths that are not positive and finite or shorter than
        one sample; an invalid stft_overlap, stft_freq_step, cwt_freq_limits (checked against
        fs/2 for 'CWT' only) or cwt_voices_per_octave; trials shorter than the STFT window.

    Notes
    -----
    - 'STFT': the evoked (phase-locked) map alone is the spectrogram power of the trial average
      (the STFT is linear), e.g. of np.mean(np.vstack(synch_eeg), 0).
    - 'CWT' is computed as an FFT-domain filterbank, identical to the MATLAB version: the trial,
      extended by its mirror image ([x, x[::-1]], so that the transform is not affected by a
      jump between the ends), is multiplied in the frequency domain by
      psihat(f) = 2 exp(-(omega0 (f / fc - 1))^2 / 2) for 0 < f < fs/2 (zero otherwise), for
      each center frequency fc; the first N samples are kept. The peak gain 2 on the positive
      frequencies (L1 normalization) gives |W| = A for a sinusoid A cos(2 pi fc t), at every
      scale. The time resolution (standard deviation of the wavelet envelope) is
      omega0 / (2 pi fc), about 0.95 s at 1 Hz and 24 ms at 40 Hz; the bandwidth (standard
      deviation of psihat) is fc / omega0.
    - 'NBCH': the 4-Hz bands centered at 1 and 2 Hz extend below 0 Hz, so their power includes
      the slow baseline of the trials.

    Examples
    --------
    Beta and alpha ERD/ERS map of 20 trials at 512 Hz, 2 s after the onsets, by the Morlet CWT
    from 4 to 40 Hz:

    >>> P, _, t_on, t, f = trigger_avg_tf_erp(eeg, 512, onset_time, 2, "CWT",
    ...                                       cwt_freq_limits=[4, 40])  # doctest: +SKIP
    """
    # method, window lengths (seconds) and frequency grids; the defaults are the samples tuned
    # for 2048 Hz
    method = "STFT" if method is None else method
    if not isinstance(method, str):
        raise TypeError("specified time-frequency representation method have to be a string")
    if method not in ("STFT", "CWT", "NBCH"):
        raise ValueError("typo in your specified time-frequency representation method string")
    stft_window = 1024 / 2048 if stft_window is None else stft_window
    stft_overlap = 1020 / 2048 if stft_overlap is None else stft_overlap
    stft_freq_step = 1 if stft_freq_step is None else stft_freq_step
    baseline_windows = np.array([500, 500]) / 2048 if baseline_windows is None else baseline_windows
    cwt_freq_limits = [1, 40] if cwt_freq_limits is None else cwt_freq_limits
    cwt_voices_per_octave = 10 if cwt_voices_per_octave is None else cwt_voices_per_octave
    # window lengths in samples and checks of the method parameters
    nwin = _window_samples(stft_window, fs, "stft_window", 1)[0]
    if not (np.isscalar(stft_overlap) and np.isfinite(stft_overlap) and 0 <= stft_overlap < stft_window):
        raise ValueError("stft_overlap must be a finite length (seconds) from 0 to less than stft_window")
    hop = max(1, int(mround((stft_window - stft_overlap) * fs)))  # at least one sample
    noverlap = nwin - hop
    if not (np.isscalar(stft_freq_step) and np.isfinite(stft_freq_step) and stft_freq_step > 0):
        raise ValueError("stft_freq_step must be a positive finite frequency (Hz)")
    nfft = max(int(mround(fs / stft_freq_step)), nwin)  # never shorter than the window
    L = _window_samples(baseline_windows, fs, "baseline_windows", 2)
    flim = np.ravel(np.asarray(cwt_freq_limits, dtype=float))
    if not (flim.size == 2 and np.all(np.isfinite(flim)) and 0 < flim[0] < flim[1]
            and (flim[1] < fs / 2 or method != "CWT")):
        raise ValueError("cwt_freq_limits must be [lowest highest] with 0 < lowest < highest < fs/2 (Hz)")
    nv = cwt_voices_per_octave
    if not (np.isscalar(nv) and np.isfinite(nv) and nv >= 1 and nv == round(nv)):
        raise ValueError("cwt_voices_per_octave must be a positive integer")
    # align the trials on their onsets, then the time-frequency power averaged over the trials
    res = trigger_synch(eeg, fs, onset_time, duration, emg)
    ensemble, synch_eeg, trigger_time_sec, time_vec = res[:4]
    M, N = ensemble.shape
    if method == "STFT":  # power averaged over the trials
        if N < nwin:
            raise ValueError(f"the synchronized trials ({N} samples) are shorter than the STFT "
                             f"window ({nwin} samples)")
        maps = [spectrogram(ensemble[i], nwin, noverlap, nfft, fs) for i in range(M)]
        erp_tf = sum(np.abs(m[0]) ** 2 for m in maps) / M
        freq_vec, time_vec = maps[-1][1], maps[-1][2]
    elif method == "CWT":  # analytic Morlet filterbank, power averaged over the trials
        erp_tf, freq_vec = _morlet_power(ensemble, fs, flim, int(nv))
    else:  # NBCH: squared outputs of 4-Hz band-pass filters at 1, ..., 40 Hz, smoothed in time
        f0 = np.arange(1, 41)
        power = np.zeros((len(f0), ensemble.shape[1]))
        for k in range(M):
            power += np.vstack([bp_filter_complex_ma(ensemble[k], f / fs, 4 / fs, 10) for f in f0]) ** 2
        erp_tf = baseline_sliding_window_twice(power / M, L[0], L[1], "mn")[0]
        freq_vec = f0.astype(float)
    return (erp_tf, synch_eeg, trigger_time_sec, time_vec, freq_vec) + res[4:]


def _window_samples(w, fs, name, n):
    """Window lengths in samples: w (seconds) holds n lengths, or one length for all when n = 2,
    each positive, finite and of at least one sample (else ValueError, name labels the input);
    returns the list of the n values round(w * fs) (MATLAB rounding)."""
    w = np.ravel(np.asarray(w, dtype=float))
    if w.size not in {1, n} or not np.all(np.isfinite(w)) or not np.all(w > 0):
        raise ValueError(f"{name} must be {n} positive finite length(s) (seconds)")
    if np.any(w * fs < 1):
        raise ValueError(f"{name} is shorter than one sample at fs = {fs:g} Hz")
    return [int(v) for v in mround(w * fs) * np.ones(n)]


def _morlet_power(X, fs, flim, nv):
    """Analytic Morlet CWT power of the rows of X, averaged over the rows.

    The center frequencies fc (Hz) are flim[0] * 2^(j / nv) up to flim[1]. Each row (a trial of N
    samples) is extended by its mirror image to 2N samples, so that the circular FFT
    convolution sees no jump between the ends; its DFT is multiplied by the analytic Morlet
    response 2 exp(-(omega0 (f / fc - 1))^2 / 2) on 0 < f < fs/2 (zero elsewhere: the wavelet is
    analytic), and the inverse DFT gives the complex wavelet coefficients, of which the first N
    samples are kept. The peak gain 2 (L1 normalization) gives |W| = A for a sinusoid of
    amplitude A at fc. Returns P (frequencies x N), the average of |W|^2 over the rows, and fc.
    """
    omega0 = 6.0  # Morlet center parameter (MATLAB's 'amor')
    M, N = X.shape
    J = int(np.floor(nv * np.log2(flim[1] / flim[0])))
    fc = flim[0] * 2.0 ** (np.arange(J + 1) / nv)  # center frequencies (Hz), ascending
    Ne = 2 * N
    F = np.fft.fft(np.hstack([X, X[:, ::-1]]), axis=1)  # mirror extension
    k = np.arange(Ne)
    f = k * fs / Ne  # bin frequencies (Hz)
    pos = (k > 0) & (2 * k < Ne)  # 0 < f < fs/2
    P = np.zeros((J + 1, N))
    for j in range(J + 1):
        # analytic Morlet response of center frequency fc[j], then the coefficients of all rows
        psihat = np.zeros(Ne)
        psihat[pos] = 2 * np.exp(-(omega0 * (f[pos] / fc[j] - 1)) ** 2 / 2)
        W = np.fft.ifft(F * psihat, axis=1)
        P[j] = np.sum(np.abs(W[:, :N]) ** 2, axis=0) / M
    return P, fc
