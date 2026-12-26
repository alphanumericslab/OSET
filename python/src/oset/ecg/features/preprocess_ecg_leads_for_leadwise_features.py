"""
preprocess_ecg_leads_for_leadwise_features - ECG preprocessing for the lead-wise features.

Revision History:
    2026: First release (ECG feature extraction)
    2026: Python port
    2026 (v5.1.0): A notch frequency or band edge at or above the Nyquist frequency fs/2 raises a
        ValueError that names it (the notch was designed without an error where MATLAB's iirnotch
        stops, and a band edge between fs/2 and fs ran with an aliased cut-off)

Authors:
    Seyedeh Somayyeh Mousavi and Reza Sameni, 2026
    Emory University, Georgia, USA
    Reza Sameni, 2026: Python port

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import filtfilt, iirnotch
from oset.ecg.features.preprocess_for_ecg_angle_features import _baseline_removed, _check_below_nyquist
from oset.generic.filters.lp_filter_zero_phase import lp_filter_zero_phase


def preprocess_ecg_leads_for_leadwise_features(data, fs, f_notch, Q_factor, low_pass_fre,
                                               high_pass_fre, median_window_coff,
                                               mean_window_coff):
    """ECG preprocessing for the lead-wise features.

    Each lead is cleaned in four steps before the lead-wise feature extraction
    (e.g. 12-lead ECG at fs = 500 Hz):

    1. NaN samples are replaced by the median of the lead, so that the filters
       can run over gaps;
    2. the powerline is removed by a second-order IIR notch at f_notch with
       bandwidth f_notch/Q_factor, applied forward-backward (zero phase);
    3. the baseline wander, estimated by a centered moving median (robust to
       the QRS complexes) smoothed by a centered moving mean, is subtracted;
    4. the residual is band-limited by zero-phase lowpass filters: the output
       of a lowpass at low_pass_fre is subtracted (highpass step), then a
       lowpass at high_pass_fre is applied.

    Parameters
    ----------
    data : array_like
        Raw ECG, leads x samples (a vector is one lead; any amplitude unit).
    fs : float
        Sampling frequency (Hz).
    f_notch : float
        Powerline frequency (Hz), below fs/2.
    Q_factor : float
        Quality factor of the notch filter.
    low_pass_fre, high_pass_fre : float
        Lower and upper band edges of the bandpass (Hz), i.e. its highpass and
        lowpass cut-off frequencies; both below fs/2.
    median_window_coff, mean_window_coff : float
        Half-lengths (s) of the centered moving median and moving mean windows
        of the baseline estimate (each window spans 2*round(coff*fs) + 1
        samples).

    Returns
    -------
    data_filtered : ndarray
        Preprocessed ECG, leads x samples (a vector input gives a 1 x samples
        array; units of data).

    Raises
    ------
    ValueError
        f_notch or a band edge is at or above the Nyquist frequency fs/2.
    """
    data = np.atleast_2d(np.asarray(data, dtype=float))
    _check_below_nyquist(fs, f_notch=f_notch, low_pass_fre=low_pass_fre, high_pass_fre=high_pass_fre)
    # Notch at f_notch (normalized by the Nyquist frequency), -3 dB bandwidth f_notch/Q
    w0 = f_notch / (fs / 2)
    b, a = iirnotch(w0, w0 / Q_factor)
    out = np.zeros_like(data)
    for c in range(data.shape[0]):
        x = data[c].copy()
        # Fill NaN samples with the lead median so that the filters run over gaps
        x[np.isnan(x)] = np.nanmedian(x)
        # Zero-phase powerline notch
        x1 = filtfilt(b, a, x)
        # Baseline: centered moving median (robust to the QRS) smoothed by a centered
        # moving mean; half-lengths round(coff*fs) samples
        x2 = _baseline_removed(x1, fs, median_window_coff, mean_window_coff)
        # Zero-phase band limitation: subtracting a lowpass at low_pass_fre gives the
        # highpass step, then a lowpass at high_pass_fre removes high-frequency noise
        x3 = x2 - lp_filter_zero_phase(x2, low_pass_fre / fs)
        out[c] = lp_filter_zero_phase(x3, high_pass_fre / fs)
    return out
