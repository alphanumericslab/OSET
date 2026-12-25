"""
qt_correction - Heart-rate correction of the QT interval (QTc, ms) by the formula of Bazett, Fridericia,
Framingham or Hodges.

    qtc = qt_correction(qt_ms, rr_ms, method="bazett")

    Bazett       QT / (RR/1000)^(1/2)
    Fridericia   QT / (RR/1000)^(1/3)
    Framingham   QT + 154 x (1 - RR/1000)
    Hodges       QT + 1.75 x (60000/RR - 60)

QT and RR are in ms; the heart rate of Hodges is 60000 / RR. Which RR (mean, median, which beats) is the caller's
choice.

Bazett and Fridericia divide QT by a power of RR in s (1/2 and 1/3); Framingham and Hodges add a linear term in
RR (Sagie et al. 1992) or in the heart rate (Hodges et al. 1983).

Revision History:
    2026: First release (ecg-diagnosis project, ecg_diagnosis/measure/qtc.py)
    2026: Comments and help text (code-comments guide)

Authors:
    Reza Sameni, 2026

References:
    H. C. Bazett, An analysis of the time-relations of electrocardiograms, Heart 1920;7:353-370; reprinted in
    Ann Noninvasive Electrocardiol 1997;2:177-194, doi:10.1111/j.1542-474X.1997.tb00325.x.
    L. S. Fridericia, Die Systolendauer im Elektrokardiogramm bei normalen Menschen und bei Herzkranken,
    Acta Med Scand 1920;53:469-486; English translation in Ann Noninvasive Electrocardiol 2003;8:343-351,
    doi:10.1046/j.1542-474X.2003.08413.x.
    A. Sagie et al., An improved method for adjusting the QT interval for heart rate (the Framingham Heart Study),
    Am J Cardiol 1992;70:797-801, doi:10.1016/0002-9149(92)90562-D.
    M. Hodges et al., Bazett's QT correction reviewed: evidence that a linear QT correction for heart rate is
    better, J Am Coll Cardiol 1983;1:694.
    ecg-diagnosis project (2026), ecg_diagnosis/measure/qtc.py.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import math

import numpy as np

METHODS = ("bazett", "fridericia", "framingham", "hodges")
MS_PER_S = 1000.0  # ms per s
MS_PER_MIN = 60000.0  # ms per minute
BPM_REF = 60.0  # bpm: the reference heart rate of the Hodges correction
FRAMINGHAM_SLOPE_MS = 154.0  # ms: QT + 154 ms x (1 - RR in s) (Sagie et al. 1992)
HODGES_SLOPE_MS_PER_BPM = 1.75  # ms per bpm: QT + 1.75 ms/bpm x (HR - 60 bpm) (Hodges et al. 1983)
CUBE_ROOT = 1.0 / 3.0  # unitless: the exponent of the Fridericia correction


def _one(qt, rr, method):
    """QTc (ms) of one QT and RR (ms); NaN for a missing input or an RR that is not positive (no rate)."""
    # A missing or non-positive RR defines no heart rate: no correction
    if math.isnan(qt) or math.isnan(rr) or rr <= 0:
        return float("nan")
    if method == "bazett":
        return qt / (rr / MS_PER_S) ** 0.5
    if method == "fridericia":
        return qt / (rr / MS_PER_S) ** CUBE_ROOT
    if method == "framingham":
        return qt + FRAMINGHAM_SLOPE_MS * (1.0 - rr / MS_PER_S)
    return qt + HODGES_SLOPE_MS_PER_BPM * (MS_PER_MIN / rr - BPM_REF)  # heart rate 60000 / RR bpm


def qt_correction(qt_ms, rr_ms, method="bazett"):
    """Heart-rate corrected QT interval (QTc, ms) by the formula of Bazett, Fridericia, Framingham or Hodges.

    The QT interval shortens as the heart rate rises; QTc refers it to a heart rate of 60 bpm
    (RR = 1000 ms), where all four formulas return QT unchanged. Bazett divides QT by
    sqrt(RR in s) and Fridericia by its cube root; Framingham adds 154 ms x (1 - RR in s) and
    Hodges adds 1.75 ms per bpm of heart rate above 60 bpm. Bazett over-corrects at high heart
    rates, which is why the cube-root and linear formulas are often preferred there.

    Parameters
    ----------
    qt_ms : float or array_like
        QT interval(s) in ms (NaN = missing).
    rr_ms : float or array_like
        RR interval(s) in ms, broadcast against `qt_ms`.
    method : {"bazett", "fridericia", "framingham", "hodges"}
        The correction formula (see the module help).

    Returns
    -------
    qtc : float or ndarray
        QTc in ms, in the broadcast shape of the inputs; NaN where QT or RR is NaN or RR is not positive.

    Raises
    ------
    ValueError
        Unknown `method`.

    Examples
    --------
    QT = 400 ms at 75 bpm (RR = 800 ms):

    >>> round(qt_correction(400.0, 800.0, method="bazett"), 1)
    447.2
    >>> round(qt_correction(400.0, 800.0, method="fridericia"), 1)
    430.9

    References
    ----------
    Bazett 1920; Fridericia 1920; Sagie et al. 1992 (Framingham); Hodges et al. 1983 (see the module help).
    ecg-diagnosis project (2026), ecg_diagnosis/measure/qtc.py.

    See Also
    --------
    oset.ecg.features.ecg_time_intervals_features : the interval features of a record (QT, QTc).
    """
    if method not in METHODS:
        raise ValueError(f"unknown QTc method {method!r}; known: {', '.join(METHODS)}")
    qt, rr = np.broadcast_arrays(np.asarray(qt_ms, dtype=float), np.asarray(rr_ms, dtype=float))
    # Scalars give a float; arrays are corrected element by element in their broadcast shape.
    if qt.ndim == 0:
        return _one(float(qt), float(rr), method)
    return np.vectorize(lambda a, b: _one(float(a), float(b), method), otypes=[float])(qt, rr)
