"""
ecg_morphology_p_12lead - P-wave shape detections of the average beats of a delineated 12-lead ECG: notches, the notch
interval, the terminal P axis, and low-amplitude or undetected P waves.

- p_notch (per lead): a notch in any part of the P wave (oset.ecg.morphology.p_wave_notches);
- P_notch (per lead): a notch in its positive part;
- P_notch_interval_ms (record): the largest interval between the two peaks of a P notch over
  ``notch_interval_leads`` ('widely notched P wave (40 ms or more)', Hancock et al. 2009); 0 when the P waves of
  those leads have no notch;
- P_terminal_axis_deg (record): the frontal axis of the mean level over the last ``terminal_ms`` of the P wave (the
  global P points, else the lead's own), against the P-onset level, in I and aVF ('left axis of the terminal P
  wave (-30 to -90)');
- P_low_amplitude (record): True when no lead has a P wave (all P points absent); with P waves, True when the
  largest abs(P) over ``p_low_leads`` is below ``p_low_uv`` ('Reduced PVL1 was defined as a P-wave voltage in lead
  I less than 0.10 mV', Alexander et al. 2017; applied to the largest P over the twelve leads, not
  in the paper; ``p_low_leads`` = ("I",) is the paper's reading).

The notch limits of p_wave_notches are not printed in the cited sources; they are parameters (``notch_params``). The P
points read are the delineator's own per-lead points (before the Bayesian fusion); the terminal axis prefers the
record's global P points, one window shared by I and aVF.

Revision History:
    2026: First release (ecg-diagnosis project, ecg_diagnosis/delineate/detections/morphology_p.py)
    2026: Moved to OSET from ecg-diagnosis
    2026 (v5.1.0): A lead whose P wave is shorter than p_min_samples is not judged (None) and the other leads are
          measured (the error of p_wave_notches stopped the whole record)

Authors:
    Reza Sameni, 2026

References:
    E. W. Hancock et al., AHA/ACCF/HRS Recommendations for the standardization and interpretation of the ECG, part
    V: electrocardiogram changes associated with cardiac chamber hypertrophy, J Am Coll Cardiol 2009;53:992-1002.
    doi:10.1016/j.jacc.2008.12.015 (p. 998: left atrial abnormality).
    B. Alexander et al., Reduced P-wave voltage in lead I is associated with development of atrial fibrillation in
    patients with coronary artery disease, J Atr Fibrillation 2017;10:1657. doi:10.4022/jafib.1657.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import math

import numpy as np

from oset._compat import mround
from oset.ecg._detections_12lead import MS_PER_S, DelineationView, is_number, morph, per_lead
from oset.ecg.features.ecg_frontal_axis import ecg_frontal_axis
from oset.ecg.morphology.p_wave_notches import p_wave_notches

#: the twelve standard leads
TWELVE_LEADS = ("I", "II", "III", "aVR", "aVL", "aVF", "V1", "V2", "V3", "V4", "V5", "V6")


def _p_leads(v):
    """The leads whose P wave can be judged on the average beat.

    [(lead, beat, p_onset, p_offset, absent)] for every lead with an average beat and P points: either both P
    points are numbers with offset after onset (absent False), or both are None, i.e. the delineator found no P
    wave in that lead (absent True; beat and points None). Leads not delineated (no P keys) or with an
    inconsistent P (one point only, offset not after onset) are left out.
    """
    out = []
    for lead in v.leads:
        x = v.avg.get(lead)
        pts = v.avg_points.get(lead) if v.avg_points.get(lead) else {}
        if x is None or "p_onset" not in pts or "p_offset" not in pts:
            continue
        on, off = pts["p_onset"], pts["p_offset"]
        if on is None and off is None:
            out.append((lead, np.asarray(x, dtype=float), None, None, True))
        elif is_number(on) and is_number(off) and off > on:
            out.append((lead, np.asarray(x, dtype=float), float(on), float(off), False))
    return out


def _terminal_axis(v, terminal_ms):
    """Frontal axis (deg) of the terminal P wave.

    In I and aVF, the mean level over the last ``terminal_ms`` of the P wave, against the level at P onset, is the
    projection of the terminal P vector on the lead; the two projections give the frontal axis
    (ecg_frontal_axis). The P points are the record's (detection points) where given, else the lead's own: the
    record's points come from the multilead curves, one window for I and aVF, so both projections share it. None
    without leads I and aVF, without a P wave in either, or when the axis is undefined (both projections zero).
    """
    vals = []
    g = v.detection_points if v.detection_points else {}
    for lead in ("I", "aVF"):
        x = v.avg.get(lead)
        pts = v.avg_points.get(lead) if v.avg_points.get(lead) else {}
        on, off = g.get("p_onset", pts.get("p_onset")), g.get("p_offset", pts.get("p_offset"))
        if x is None or not (is_number(on) and is_number(off) and off > on):
            return None
        x = np.asarray(x, dtype=float)
        on, off = mround(on), mround(off)
        # the terminal window never starts before P onset (P waves shorter than terminal_ms)
        lo = max(off - mround(terminal_ms * v.fs / MS_PER_S), on)
        vals.append(float(np.mean(x[lo:off + 1]) - x[on]))
    a = ecg_frontal_axis(*vals)
    return a if math.isfinite(a) else None


def ecg_morphology_p_12lead(delineation, fs, *, notch_params=None, notch_interval_leads=TWELVE_LEADS, terminal_ms=40.0,
                     p_low_uv=100.0, p_low_leads=TWELVE_LEADS):
    """P-wave shape detections of the average beats of a delineated 12-lead ECG.

    Method. The P wave of every lead's average beat, between the delineator's own P onset and P offset, is the
    model of one atrial depolarization. (1) Each lead's P wave is split, against its onset level, into positive
    and negative parts, and each part is searched for a notch: two peaks with a dip between them
    (oset.ecg.morphology.p_wave_notches). (2) The notch interval of the record is the largest peak-to-peak
    interval of a notch over ``notch_interval_leads`` ('widely notched P wave (40 ms or more)', Hancock et al.
    2009). (3) The terminal P axis is the frontal axis of the last ``terminal_ms`` of the P wave in I and aVF
    ('left axis of the terminal P wave (-30 to -90)', Hancock et al. 2009). (4) The P amplitude is the largest
    absolute P part over ``p_low_leads``; below ``p_low_uv`` it is low ('P-wave voltage in lead I less than 0.10
    mV', Alexander et al. 2017), and with no P wave in any lead the record has undetected P waves.

    Parameters
    ----------
    delineation : dict
        The result of oset.ecg.delineation.ecg_delineate_12lead; its ECG must be in microvolts (uV): the
        absolute thresholds (``*_uv``, ``*_uV``) are in uV. A delineation built by hand must hold the
        beats (``r_peaks`` and the beats' points in ``named_points``): the average beats and their points are read
        only when it has beats.
    fs : float
        Sampling frequency (Hz).
    notch_params : dict, optional
        Overrides of the DEFAULTS of p_wave_notches (``from oset.ecg.morphology.p_wave_notches import DEFAULTS``;
        ``oset.ecg.morphology.p_wave_notches`` itself is the function).
    notch_interval_leads : tuple of str, default the twelve standard leads
        Leads of P_notch_interval_ms (all twelve; no source names the leads).
    terminal_ms : float, default 40.0
        The terminal P wave: its last this many ms (ms; the cited source prints no length).
    p_low_uv : float or None, default 100.0
        Largest abs(P) over ``p_low_leads`` below this: low amplitude (uV; None: decided only without P waves).
    p_low_leads : tuple of str, default the twelve standard leads
        Leads of P_low_amplitude (all twelve: a P wave low in every lead; ("I",) is the paper's
        reading).

    Returns
    -------
    out : dict
        Always the same keys; None for a missing flag, NaN for a missing number.

        ``leads`` : tuple of str
        ``p_notch``, ``P_notch`` : list of bool or None
            Per lead of ``leads`` (False for an absent P wave; None where not delineated).
        ``P_notch_interval_ms`` : float
            ms (NaN missing).
        ``P_terminal_axis_deg`` : float
            deg (NaN missing).
        ``P_low_amplitude`` : bool or None
            True without a P wave in any lead, or with the largest abs(P) over ``p_low_leads`` below ``p_low_uv``.

    Notes
    -----
    P_notch_interval_ms is 0 when the P waves of ``notch_interval_leads`` have no notch, and NaN when none of those
    leads is judged. P_terminal_axis_deg is NaN without a P wave in I or aVF. P_low_amplitude is None without
    judged leads, without a judged lead among ``p_low_leads``, or with ``p_low_uv`` None and P waves present. A
    lead whose average beat contains NaN, or whose P wave is shorter than the ``p_min_samples`` of p_wave_notches
    (4 samples by default), is not judged (None in the per-lead lists); the other leads are measured.

    References
    ----------
    See the module docstring.

    Authors
    -------
    Reza Sameni, 2026
    """
    # A uniform view of the delineation: lead names, average beats and their points.
    v = DelineationView(delineation, fs)
    npar = {} if notch_params is None else dict(notch_params)
    # Per-lead notches and P amplitudes; an absent P wave has no notch and zero amplitude.
    leads = _p_leads(v)
    intervals, have, amps, nan_leads = {}, [], {}, []
    pn, pp = {}, {}
    for lead, x, on, off, absent in leads:
        if absent:
            pn[lead], pp[lead] = False, False
            intervals[lead] = 0.0
            amps[lead] = 0.0
            continue
        r = morph(p_wave_notches, x, v.fs, on, off, npar)
        if r is None:
            nan_leads.append(lead)
            continue                     # the lead's beat contains NaN, or its P wave is too short: not judged
        pn[lead], pp[lead] = r["any_notch"], r["positive_notch"]
        mi = r["max_interval_ms"]
        intervals[lead] = mi if is_number(mi) else 0.0      # NaN or None: no notch
        have.append(lead)
        # P amplitude of the lead: the largest absolute part (positive or negative) of its P wave.
        amps[lead] = max([abs(w["amp_uV"]) for w in r["parts"]], default=0.0)
    # Record-level measures over the selected leads: the widest notch interval, then the P amplitude.
    out = {"leads": v.leads, "p_notch": per_lead(v.leads, pn), "P_notch": per_lead(v.leads, pp),
           "P_notch_interval_ms": np.nan, "P_terminal_axis_deg": np.nan, "P_low_amplitude": None}
    sel = [intervals[lead] for lead in notch_interval_leads if lead in intervals]
    if sel:
        out["P_notch_interval_ms"] = float(max(sel))
    if leads:
        # P waves absent in every judged lead: 'low amplitude or undetected P waves'
        if not have and not nan_leads:
            out["P_low_amplitude"] = True
        elif p_low_uv is not None:
            sel_amp = [amps[lead] for lead in p_low_leads if lead in amps]
            if sel_amp:
                out["P_low_amplitude"] = bool(max(sel_amp) < p_low_uv)
    # Terminal P axis from the mean terminal P levels of I and aVF.
    ax = _terminal_axis(v, terminal_ms)
    if ax is not None:
        out["P_terminal_axis_deg"] = ax
    return out
