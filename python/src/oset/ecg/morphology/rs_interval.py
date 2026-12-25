"""
rs_interval - The RS complex of one QRS and its RS interval: from the onset of the QRS to the nadir of the S wave.

    res = rs_interval(waves, qrs_onset, fs)

`waves` is the labelled split of `qrs_wave_segments` (name, sign, peak, ...). A complex is an RS complex when it has
an R wave (a positive wave) followed by an S wave (a negative wave labelled S, S', ...): 'When an RS complex is
present in one or more precordial leads, an RS interval of more than 100 msec is highly specific for ventricular
tachycardia' (Brugada et al. 1991, abstract). The RS interval is measured from the QRS onset (the onset of the R
wave, or of the Q wave before it; a choice of this implementation) to the peak (nadir) of the first S wave. In
ecg_morphology_qrs_12lead, the RS complexes and intervals of V1-V6 give the 'bizarre' QRS of ventricular origin.

Revision History:
    2026: First release (ecg-diagnosis project)
    2026: A fixed key set: a missing number is NaN (was None), a missing point or label None

Authors:
    Reza Sameni, 2026

References:
    P. Brugada, J. Brugada, L. Mont, J. Smeets, E. W. Andries, A new approach to the differential diagnosis of a
    regular tachycardia with a wide QRS complex, Circulation 1991;83:1649-1659, doi:10.1161/01.CIR.83.5.1649.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""


def rs_interval(waves, qrs_onset, fs):
    """Decide whether one QRS is an RS complex and measure its RS interval (QRS onset to the S nadir, ms).

    Parameters
    ----------
    waves : list of dict
        The waves of `qrs_wave_segments` (keys name, sign, peak), in time order.
    qrs_onset : float
        Sample index (0-based) of the QRS onset, on the axis of the waves' `peak` indices.
    fs : float
        Sampling frequency (Hz).

    Returns
    -------
    dict
        rs : bool, the complex has an R wave followed by an S wave (a QS or Q-only complex is not an RS complex);
        interval_ms : float, QRS onset to the nadir of the first S wave after the first R wave (NaN
        without an RS complex). The key set is fixed.
    """
    # The first positive wave is the R wave; without one there is no RS complex.
    first_r = next((i for i, w in enumerate(waves) if w["sign"] > 0), None)
    if first_r is None:
        return {"rs": False, "interval_ms": float("nan")}
    # The first negative wave after it that is labelled S (S, S', ...) is the S wave.
    s = next((w for w in waves[first_r + 1:] if w["sign"] < 0 and w["name"].startswith("S")), None)
    if s is None:
        return {"rs": False, "interval_ms": float("nan")}
    return {"rs": True, "interval_ms": 1000.0 * (float(s["peak"]) - float(qrs_onset)) / fs}
