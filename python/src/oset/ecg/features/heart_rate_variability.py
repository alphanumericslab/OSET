"""
heart_rate_variability - Heart rate and heart rate variability (HRV) of a beat series: alias of hrv (same arguments and outputs).

Revision History:
    2026 (v5.1.0): First version.

Authors:
    Reza Sameni, 2026

References:
    Task Force of the European Society of Cardiology and the North American Society of Pacing and
    Electrophysiology, "Heart rate variability: standards of measurement, physiological
    interpretation and clinical use," Circulation 93(5):1043-1065, 1996.
    doi:10.1161/01.CIR.93.5.1043.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from oset.ecg.features.hrv import hrv


def heart_rate_variability(beat_times, is_sinus=None, nn_min=None, nn_max=None, time_step=None,
                           is_pvc=None, params=None):
    """Heart rate and heart rate variability (HRV) of a beat series: alias of hrv (same arguments and outputs; see hrv).

    Parameters
    ----------
    beat_times, is_sinus, nn_min, nn_max, time_step, is_pvc, params
        As in hrv: beat times (s), sinus-beat flags, NN-interval bounds (s), time resolution of
        the beat times (s), PVC flags and the settings (with their units in the help of hrv).

    Returns
    -------
    metrics, info
        As in hrv: the measures (NN statistics in ms, heart rates in bpm, spectral powers in
        ms^2, ...) and the intermediate results.

    References
    ----------
    Task Force of the European Society of Cardiology and the North American Society of Pacing and
    Electrophysiology, "Heart rate variability: standards of measurement, physiological
    interpretation and clinical use," Circulation 93(5):1043-1065, 1996.
    doi:10.1161/01.CIR.93.5.1043.

    The references of each measure are in the help of hrv.
    """
    return hrv(beat_times, is_sinus, nn_min, nn_max, time_step, is_pvc, params)
