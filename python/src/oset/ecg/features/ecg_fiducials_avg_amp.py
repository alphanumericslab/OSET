"""
ecg_fiducials_avg_amp - Mean and median P, R and T wave amplitudes (peak minus the
mean of the onset and offset samples).

Revision History:
    2026: First release
    2026: Python implementation
    2026: Renamed from mean_median_ecg_amp (the MATLAB name mean_median_ecg_amp remains as a
        deprecated wrapper)

Authors:
    Seyedeh Somayyeh Mousavi, Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.ecg.features._fiducials import field, valid


def ecg_fiducials_avg_amp(data, position, length_data):
    """Mean and median amplitudes of the P, R and T waves at the fiducial points.

    For every beat with a complete and in-range set of fiducial points, the amplitude of the P
    wave, the QRS complex (R wave) and the T wave is the ECG value at the wave peak minus a
    local baseline, taken as the mean of the ECG values at the wave onset and offset::

        A = x[peak] - (x[onset] + x[offset]) / 2

    Referencing each wave to its own onset and offset removes the residual baseline wander and
    offset of the beat. The mean and the median of A over the valid beats are returned for each
    wave; the median is robust to mis-delineated beats. A beat is valid for a wave when its
    onset, peak and offset are all non-NaN and inside 0..length_data-1; each wave uses its own
    set of valid beats.

    Parameters
    ----------
    data : array_like
        Single-lead ECG (vector, e.g. microvolts).
    position : dict
        Fiducial points of the beats (one entry per beat, 0-based sample indexes, NaN if
        missing) with the keys Pon, P, Poff, QRSon, R, QRSoff, Ton, T and Toff, e.g. the
        output of ecg_delineate_lsim.
    length_data : int
        Number of samples of ``data`` (fiducial points outside 0..length_data-1 are ignored).

    Returns
    -------
    mean_amplitude : dict
        Keys 'P', 'R' and 'T': mean wave amplitude over the valid beats (units of ``data``);
        NaN when no beat is valid for the wave.
    median_amplitude : dict
        Keys 'P', 'R' and 'T': median wave amplitude over the valid beats.

    Notes
    -----
    Malformed fiducials (a missing key, fiducial vectors of different lengths) give NaN for all
    the waves.

    Examples
    --------
    >>> position = ecg_delineate_lsim(ecg, fs, r_peaks, 1)[0]  # doctest: +SKIP
    >>> mean_amp, median_amp = ecg_fiducials_avg_amp(ecg, position, len(ecg))  # doctest: +SKIP
    >>> qrs_amplitude = median_amp["R"]  # doctest: +SKIP
    """
    mean_amp, median_amp = {}, {}
    try:
        data = np.asarray(data, dtype=float).ravel()
        # Onset, peak and offset field of each wave
        for key, (on, pk, off) in {"P": ("Pon", "P", "Poff"), "R": ("QRSon", "R", "QRSoff"),
                                   "T": ("Ton", "T", "Toff")}.items():
            o, p, f = field(position, on), field(position, pk), field(position, off)
            # A beat is used only when its onset, peak and offset are present and inside the record
            ok = valid(length_data, p, o, f)
            if not np.any(ok):
                mean_amp[key] = median_amp[key] = np.nan
                continue
            # Peak value minus the mean of the onset and offset values (local baseline of the wave)
            amp = data[p[ok].astype(int)] - (data[o[ok].astype(int)] + data[f[ok].astype(int)]) / 2
            mean_amp[key], median_amp[key] = float(np.nanmean(amp)), float(np.nanmedian(amp))
    # Malformed fiducials (missing key, inconsistent lengths): no amplitude
    except (KeyError, IndexError, ValueError):
        mean_amp = dict.fromkeys("PRT", np.nan)
        median_amp = dict.fromkeys("PRT", np.nan)
    return mean_amp, median_amp
