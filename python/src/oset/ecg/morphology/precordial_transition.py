"""
precordial_transition - Where the QRS transition lies in the precordial leads V1..V6.

    cat = precordial_transition(r_uV, s_uV, params)

The precordial QRS transition is the first lead, going from V1 towards V6, in which the R wave equals (equiphasic) or
exceeds the S wave. Its position is used, for example, to localise an accessory pathway in Wolff-Parkinson-White
pattern and to judge rotation of the heart.

Method. Each lead is classified from its largest R amplitude R and its largest S depth |S|: equiphasic when
|R - |S|| <= `equiphasic_tol` x (R + |S|), R-dominant when R > |S| beyond that tolerance, S-dominant otherwise (a lead
with neither R nor S counts as S-dominant). The tolerance is a choice of this implementation; no document prints it.
The leads V1 to V4 are then scanned in order: the first equiphasic lead gives 'at Vk', the first R-dominant lead after
an S-dominant one gives 'V(k-1)-Vk'. The categories are those of the Glasgow 12-lead ECG Analysis Program
(Physician's Guide, pp. 26-27) for the Wolff-Parkinson-White algorithm of Fitzpatrick et al. (1994): 'before V1' (V1
already R-dominant), 'at V1', 'V1-V2', 'at V2', 'V2-V3', 'at V3', 'V3-V4', 'at V4', 'after V4' (V1 to V4 all
S-dominant). V5 and V6, when given, do not change the category.

Revision History:
    2026: First release (ecg-diagnosis project); help text and comments for OSET

Authors:
    Reza Sameni, 2026

References:
    A. P. Fitzpatrick, R. P. Gonzales, M. D. Lesh, G. W. Modin, R. J. Lee, M. M. Scheinman, New algorithm for the
    localization of accessory atrioventricular connections using a baseline electrocardiogram, J Am Coll Cardiol
    1994;23:107-116, doi:10.1016/0735-1097(94)90508-8 (precordial R/S transition).
    Glasgow 12-lead ECG Analysis Program, Physician's Guide v1.0 (P/N 04145.02), pp. 26-27 (Wolff-Parkinson-White
    pattern: the QRS transition categories).

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

DEFAULTS = {"equiphasic_tol": 0.1}   # fraction of R + |S| (chosen; no document prints it)


def precordial_transition(r_uV, s_uV, params=None):
    """Classify the precordial QRS transition from the R and S amplitudes of V1, V2, V3, V4, ...

    Parameters
    ----------
    r_uV : sequence of float, length >= 4
        Largest R amplitude (>= 0) of V1, V2, V3, V4, ... (µV; any common unit works, the test uses ratios only).
    s_uV : sequence of float, length >= 4
        Largest S depth of the same leads (any sign; its magnitude is used); when the lengths differ the shorter one
        is used.
    params : dict, optional
        Overrides of `DEFAULTS`: equiphasic_tol (0.1), the equiphasic tolerance as a fraction of R + |S| (chosen).

    Returns
    -------
    str
        One of the categories of the module docstring.

    Raises
    ------
    ValueError
        When fewer than 4 leads (V1 to V4) are given.

    Examples
    --------
    S-dominant V1-V2, equiphasic V3: transition at V3.

    >>> precordial_transition([100, 300, 800, 1200], [-900, -1000, -750, -400])
    'at V3'
    """
    p = dict(DEFAULTS, **(params or {}))
    # State of each lead: 0 equiphasic, +1 R-dominant, -1 S-dominant (a lead with neither R nor S counts as -1).
    # Only the magnitudes matter, so S may be given signed or as a depth.
    state = []
    for r, s in zip(r_uV, s_uV):
        r, s = abs(float(r)), abs(float(s))
        tot = r + s
        if tot > 0 and abs(r - s) <= p["equiphasic_tol"] * tot:
            state.append(0)
        else:
            state.append(1 if r > s else -1)
    if len(state) < 4:  # V1 to V4
        raise ValueError("precordial_transition: need V1 to V4 at least")
    # V1 already R-dominant: the transition lies before V1.
    if state[0] == 1:
        return "before V1"
    # The first lead of V1..V4 that is not S-dominant places the transition: at it (equiphasic) or just before it.
    for k in range(4):  # V1 to V4
        if state[k] == 0:
            return f"at V{k + 1}"  # k is 0-based: lead V(k + 1)
        if state[k] == 1:
            return f"V{k}-V{k + 1}"  # between the previous lead and this one
    # V1 to V4 all S-dominant.
    return "after V4"
