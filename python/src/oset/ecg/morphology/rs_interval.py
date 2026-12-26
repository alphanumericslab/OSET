"""
rs_interval - The RS complex of one QRS and its RS interval: from the onset of the R wave to the nadir of the S wave.

    res = rs_interval(waves, qrs_onset, fs, rs_definition="brugada")

`waves` is the labeled split of `qrs_wave_segments` (name, sign, peak, ...); the wave labels (Q, R, S, R', ...,
QS) and the smallest deflection that counts as a wave (`min_amp_uV` of `qrs_wave_segments`) are those of that
function: `rs_interval` adds no threshold of its own.

Definition (default, `rs_definition` "brugada"; Brugada et al. 1991, doi:10.1161/01.CIR.83.5.1649). 'The interval
from the onset of the R wave to the deepest part of the S wave was measured'; 'Complexes with QR, QRS, QS,
monophasic R, or rSR morphology are not considered RS complexes. Only when an RS interval is measurable can the
complex be considered an RS complex.' A complex is therefore an RS complex only when its first wave is an R wave (a
positive wave of any size: RS, rS, Rs), its second wave an S wave, and no positive wave (R') follows the S wave.
A complex that begins with a Q wave (QR, QRS, qRS), a QS complex, a monophasic R and an rSR' complex are not RS
complexes: `rs` is False and `interval_ms` NaN. The RS interval runs from the onset of the R wave, which is the
QRS onset `qrs_onset` of such a complex, to the nadir (deepest point) of the S wave, in ms.

Option (`rs_definition` "any_r_then_s"; the behavior of OSET 5.0.0, not the definition of the paper): any first
positive wave followed by a negative wave labeled S (S, S', ...) is an RS complex, whatever comes before or after
(qRS and rSR' are counted), and the interval runs from the QRS onset (the onset of the Q wave when there is one)
to the nadir of the first S wave after the first R wave.

In ecg_morphology_qrs_12lead, the RS complexes and intervals of V1-V6 give the 'bizarre' QRS of ventricular origin:
'absence of an RS complex in all precordial leads', or 'an RS interval of more than 100 msec in one precordial
lead' (the longest RS interval of the precordial leads with an RS complex).

Revision History:
    2026: First release (ecg-diagnosis project)
    2026: A fixed key set: a missing number is NaN (was None), a missing point or label None
    2026 (v5.1.0): The RS complex follows Brugada et al. 1991 by default (rs_definition "brugada"): only a complex
        of an R wave followed by an S wave, with no Q wave before and no R' after (a qRS or rSR' complex was counted,
        and the interval of a qRS complex included the Q wave); rs_definition "any_r_then_s" gives the 5.0.0
        behavior

Authors:
    Reza Sameni, 2026

References:
    P. Brugada, J. Brugada, L. Mont, J. Smeets, E. W. Andries, A new approach to the differential diagnosis of a
    regular tachycardia with a wide QRS complex, Circulation 1991;83(5):1649-1659, doi:10.1161/01.CIR.83.5.1649.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

RS_DEFINITIONS = ("brugada", "any_r_then_s")


def rs_interval(waves, qrs_onset, fs, rs_definition="brugada"):
    """Decide whether one QRS is an RS complex and measure its RS interval (R-wave onset to the S nadir, ms).

    Parameters
    ----------
    waves : list of dict
        The waves of `qrs_wave_segments` (keys name, sign, peak), in time order; empty for a QRS not split into
        waves.
    qrs_onset : float
        Sample index (0-based) of the QRS onset, on the axis of the waves' `peak` indices. In an RS complex of
        the default definition it is the onset of the R wave.
    fs : float
        Sampling frequency (Hz).
    rs_definition : {"brugada", "any_r_then_s"}, default "brugada"
        "brugada": the definition of Brugada et al. 1991 (doi:10.1161/01.CIR.83.5.1649): the complex begins with
        an R wave, followed by an S wave and by no further positive wave; QR, QRS (qRS), QS, monophasic R and
        rSR' complexes are not RS complexes; the interval runs from the onset of the R wave (`qrs_onset`) to the
        nadir of the S wave. "any_r_then_s": the behavior of OSET 5.0.0: any first positive wave followed by an
        S wave (qRS and rSR' counted), measured from the QRS onset, the Q wave included.

    Returns
    -------
    dict
        rs : bool, the complex is an RS complex by `rs_definition`;
        interval_ms : float, the RS interval (ms): `qrs_onset` to the nadir of the S wave (the first S wave after
        the first R wave); NaN without an RS complex. The key set is fixed.

    Raises
    ------
    ValueError
        `rs_definition` is not "brugada" or "any_r_then_s".
    """
    if rs_definition not in RS_DEFINITIONS:
        raise ValueError(f"rs_definition: {rs_definition!r} is not 'brugada' or 'any_r_then_s'")
    none = {"rs": False, "interval_ms": float("nan")}
    # The first positive wave is the R wave; without one there is no RS complex (QS, Q only, no wave).
    first_r = next((i for i, w in enumerate(waves) if w["sign"] > 0), None)
    if first_r is None:
        return none
    if rs_definition == "brugada":
        # The complex begins with the R wave (no Q wave: not QR, QRS), the next wave is its S wave (not a
        # monophasic R) and no positive wave follows the S wave (not rSR').
        if first_r != 0 or len(waves) < 2:
            return none
        s = waves[1]
        if not (s["sign"] < 0 and s["name"].startswith("S")) or any(w["sign"] > 0 for w in waves[2:]):
            return none
    else:
        # The first negative wave after the R wave that is labeled S (S, S', ...) is the S wave.
        s = next((w for w in waves[first_r + 1:] if w["sign"] < 0 and w["name"].startswith("S")), None)
        if s is None:
            return none
    # Samples to ms, from the QRS onset (the R-wave onset of a complex that begins with its R wave) to the S nadir.
    return {"rs": True, "interval_ms": 1000.0 * (float(s["peak"]) - float(qrs_onset)) / fs}
