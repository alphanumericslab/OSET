"""
resp_est_ecg - Respiration estimate from the R-peak amplitude modulation of the ECG.

Revision History:
    2026 (v5.1.0): First version in OSET, in MATLAB and Python: the amplitudes are held before
        the first and after the last R-peak; the filter order is an input; the output is
        normalized over the interval between the first and last R-peaks.

Authors:
    Masoud Nateghi, 2026
    Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
from scipy.interpolate import PchipInterpolator

from oset.generic.filters.butterworth_filter_zero_phase import butterworth_filter_zero_phase


def resp_est_ecg(ecg, fs, peak_indexes, resp_band=(0.1, 0.5), fs_out=10.0, order=3):
    """Respiration estimate from the R-peak amplitude modulation of one ECG lead.

    Breathing moves the heart relative to the electrodes and changes the thoracic impedance,
    which modulates the amplitude of the R wave (ECG-derived respiration). The ECG amplitudes at
    the R-peaks, one sample of the respiration per beat at irregular times, are interpolated on a
    uniform time grid of ``fs_out`` (monotone piecewise cubic, which does not overshoot between
    the beats; the first and last amplitudes are held outside the R-peaks), band-pass filtered
    in the respiratory band (zero-phase Butterworth) and normalized.

    Parameters
    ----------
    ecg : array_like
        Single-lead ECG, a vector in any orientation (any amplitude unit), with its baseline
        wander removed: the amplitude of a beat is the sample at its R-peak.
    fs : float
        Sampling frequency of the ECG in Hz (any positive real value).
    peak_indexes : array_like of int
        R-peak sample indexes (0-based), at least two; repeated indexes count once.
    resp_band : (float, float), optional
        Respiratory band [low, high] in Hz, with high < fs_out/2. Default (0.1, 0.5): 6 to 30
        breaths/min.
    fs_out : float, optional
        Sampling frequency of the output in Hz. Default 10.
    order : int, optional
        Order of the Butterworth band-pass design (the zero-phase filter has twice its
        attenuation). Default 3.

    Returns
    -------
    respiration : ndarray
        Respiration estimate, 1-D, no unit: zero mean and unit variance over the interval
        between the first and last R-peaks. Its sign depends on the lead.
    time : ndarray
        Time of the output samples in s, from the first ECG sample: k/``fs_out``, up to the
        last ECG sample.

    Raises
    ------
    ValueError
        For an ECG that is not a vector, fewer than two R-peaks or R-peaks outside the ECG, and
        a band or a frequency out of range.

    Notes
    -----
    The heart beats sample the respiration: a respiratory rate above half the heart rate is
    aliased and cannot be recovered. The modulation depth depends on the lead; combine the
    estimates of several leads with ``resp_fusion_pca``, and detect the breaths with
    ``resp_features``.

    References
    ----------
    Moody GB, Mark RG, Zoccola A, Mantero S. Derivation of respiratory signals from multi-lead
    ECGs. Computers in Cardiology, 1985; 12: 113-116.

    Charlton PH, Bonnici T, Tarassenko L, Clifton DA, Beale R, Watkinson PJ. An assessment of
    algorithms to estimate respiratory rate from the electrocardiogram and
    photoplethysmogram. Physiological Measurement, 2016; 37(4): 610-626,
    doi:10.1088/0967-3334/37/4/610.

    Examples
    --------
    R-peaks from an ECG peak detector, then the respiration at 10 Hz:

    >>> _, peak_indexes = peak_det_local_search(ecg, 1.2 / fs)  # doctest: +SKIP
    >>> respiration, time = resp_est_ecg(ecg, fs, peak_indexes)  # doctest: +SKIP
    """
    ecg = np.asarray(ecg, dtype=float)
    if ecg.ndim > 2 or ecg.size != max(ecg.shape, default=0):
        raise ValueError("ecg must be a vector")
    ecg = ecg.ravel()
    if not (np.isfinite(fs) and fs > 0 and np.isfinite(fs_out) and fs_out > 0):
        raise ValueError("fs and fs_out must be positive finite sampling frequencies (Hz)")
    if np.size(resp_band) != 2 or not 0 < resp_band[0] < resp_band[1] < fs_out / 2:
        raise ValueError("resp_band must be [low, high] with 0 < low < high < fs_out/2 (Hz)")
    peaks = np.unique(np.asarray(peak_indexes, dtype=int).ravel())
    if peaks.size < 2 or peaks[0] < 0 or peaks[-1] >= ecg.size:
        raise ValueError("at least two R-peaks within the ECG are required")

    # The heart beats sample the respiration at irregular times: go to a uniform time grid
    t_peaks = peaks / fs
    time = np.arange(int(np.floor((ecg.size - 1) * fs_out / fs + 1e-9)) + 1) / fs_out

    # Hold the first and last amplitudes outside the R-peaks
    amp = PchipInterpolator(t_peaks, ecg[peaks])(np.clip(time, t_peaks[0], t_peaks[-1]))

    # Keep the respiratory modulation, without the slow drift and the beat-to-beat noise;
    # the padding of one period of the lowest frequency limits the edge transients
    resp = np.ravel(butterworth_filter_zero_phase(amp, fs_out, resp_band, "bandpass", order=order,
                                                  pad_s=1 / resp_band[0]))

    # Normalize over the interval with R-peaks only, not over the held ends
    measured = resp[(time >= t_peaks[0]) & (time <= t_peaks[-1])]
    return (resp - measured.mean()) / (measured.std() + np.finfo(float).eps), time
