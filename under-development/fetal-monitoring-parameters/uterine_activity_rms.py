"""
uterine_activity_rms - Uterine activity index from multichannel abdominal recordings, by sliding RMS and principal component analysis.

Under development (not part of the OSET API): the method is implemented and checked on synthetic
signals, but it is not validated against a reference of the uterine activity; see the README of this
folder.

Revision History:
    2026 (v5.1.0): First version, in MATLAB and Python, under development: the cancellation of the maternal
        ECG is left to the caller; the mains frequency is an input (no notch filter when it is
        not given); any ratio of the input and output sampling frequencies is accepted (the
        input rate had to be a multiple of the output rate); the RMS window shrinks at the ends
        of the record; the RMS series of the channels and the explained variance are returned.

Authors:
    Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import movmean
from oset.generic.filters.lp_filter_zero_phase import lp_filter_zero_phase
from oset.generic.filters.notch_filter_iir import notch_filter_iir


def uterine_activity_rms(x, fs, f_mains, band=(15.0, 80.0), notch_q=15.0, wlen_s=10.0, fs_out=5.0):
    """Uterine activity index from multichannel abdominal recordings, by sliding RMS and PCA.

    During a contraction the electrical activity of the uterine muscle (the electrohysterogram,
    EHG) and of the abdominal muscles raises the power of the abdominal electrodes. Each channel
    is limited to ``band`` (zero-phase second-order highpass and lowpass,
    ``lp_filter_zero_phase``), notch filtered at the mains frequency, and reduced to its root
    mean square (RMS) in a centered sliding window of ``wlen_s`` seconds, sampled at ``fs_out``.
    The contractions are common to the channels and the electrode gains are not, so the RMS
    series are standardized and their first principal component is returned as the uterine
    activity.

    Parameters
    ----------
    x : array_like, shape (channels, samples)
        Abdominal signals, at least two channels (any amplitude unit), without NaN. With the
        default band they must be free of the maternal ECG, whose QRS complexes are in the band
        (cancel it first, for example with ``oset.bss.deflation_pica_den_wden``).
    fs : float
        Sampling frequency in Hz (any positive real value).
    f_mains : float or None
        Power-line frequency in Hz (50 or 60), removed by a notch filter when it is inside the
        band; None or NaN: no notch filter.
    band : (float, float), optional
        Pass band [low, high] in Hz, with high < fs/2. Default (15, 80), the band of the
        muscle activity above the ECG T waves and the motion artifacts, for recordings sampled
        at 200 Hz or more. For electrohysterograms recorded at a low rate use the EHG band
        itself, for example (0.3, 3).
    notch_q : float, optional
        Quality factor of the notch (center frequency over bandwidth). Default 15.
    wlen_s : float, optional
        RMS window in s. Default 10, short relative to a contraction (about 1 min).
    fs_out : float, optional
        Sampling frequency of the outputs in Hz, at most ``fs``. Default 5.

    Returns
    -------
    ua : ndarray, shape (samples_out,)
        Uterine activity (no unit; zero mean), increasing with the RMS of the channels.
    rms : ndarray, shape (channels, samples_out)
        RMS series of each channel (unit of ``x``).
    explained : float
        Fraction of the variance of the standardized RMS series explained by ``ua`` (0 to 1).
    time : ndarray, shape (samples_out,)
        Time of the output samples in s, from the first input sample.

    Raises
    ------
    ValueError
        For fewer than two channels with a varying RMS, NaN samples, and a band, a window or a
        frequency out of range.

    Notes
    -----
    Output sample k is taken at the input sample nearest to k fs/fs_out. At both ends of the
    record the RMS is that of the available part of the window. ``ua`` is an index of activity
    without a physical unit: it is not a pressure, and its scale depends on the record.

    References
    ----------
    Jezewski J, Horoba K, Matonia A, Wrobel J. Quantitative analysis of contraction patterns in
    electrical activity signal of pregnant uterus as an alternative to mechanical approach.
    Physiological Measurement, 2005; 26(5): 753-767, doi:10.1088/0967-3334/26/5/014 (RMS of
    the electrohysterogram as a contraction signal).

    Examples
    --------
    An 8-channel abdominal recording at 1 kHz, after maternal ECG cancellation, 60 Hz mains:

    >>> ua, rms, explained, time = uterine_activity_rms(x, 1000.0, 60.0)  # doctest: +SKIP
    """
    x = np.asarray(x, dtype=float)
    if x.ndim != 2 or x.shape[0] < 2:
        raise ValueError("x must be a matrix (channels x samples) of at least two channels")
    if not np.all(np.isfinite(x)):
        raise ValueError("x must not contain NaN or infinite samples")
    if not (np.isfinite(fs) and fs > 0):
        raise ValueError("fs must be a positive finite sampling frequency (Hz)")
    if np.size(band) != 2 or not 0 < band[0] < band[1] < fs / 2:
        raise ValueError("band must be [low, high] with 0 < low < high < fs/2 (Hz)")
    if not 0 < fs_out <= fs:
        raise ValueError("fs_out must be positive and at most fs (Hz)")
    wlen = int(np.floor(wlen_s * fs + 0.5))
    if not 1 <= wlen <= x.shape[1]:
        raise ValueError("wlen_s must be at least one sample and at most the record length (s)")
    if f_mains is not None and np.isnan(f_mains):
        f_mains = None
    if f_mains is not None and not 0 < f_mains < fs / 2:
        raise ValueError("f_mains must be between 0 and fs/2 (Hz)")

    # Highpass then lowpass: keeps the band of the uterine and abdominal muscle activity
    y = x - lp_filter_zero_phase(x, band[0] / fs)
    y = lp_filter_zero_phase(y, band[1] / fs)

    # Mains interference inside the band would add a constant power to every window
    if f_mains is not None and band[0] < f_mains < band[1]:
        y = notch_filter_iir(y, fs, f_mains, notch_q)

    # Mean power in a centered window, over the available samples only at both ends
    power = movmean(y ** 2, wlen, 2)

    # Output sample k at the input sample nearest to k*fs/fs_out
    num_out = int(np.floor((x.shape[1] - 1) * fs_out / fs + 1e-9)) + 1
    pick = np.floor(np.arange(num_out) * fs / fs_out + 0.5).astype(int)
    rms = np.sqrt(np.maximum(power[:, pick], 0))  # clip rounding errors
    time = pick / fs

    # Standardize the channels: the contractions are shared, the electrode gains are not
    sd = rms.std(axis=1, ddof=1) if num_out > 1 else np.zeros(rms.shape[0])
    used = sd > 0
    if np.count_nonzero(used) < 2:
        raise ValueError("at least two channels with a varying activity are required")
    z = (rms[used] - rms[used].mean(axis=1, keepdims=True)) / sd[used][:, None]

    # First principal component of the RMS series, the activity common to the channels
    _, s, vt = np.linalg.svd(z, full_matrices=False)
    ua = vt[0] * s[0]
    if ua @ z.mean(axis=0) < 0:  # the sign of a principal component is arbitrary
        ua = -ua
    return ua, rms, float(s[0] ** 2 / np.sum(s ** 2)), time
