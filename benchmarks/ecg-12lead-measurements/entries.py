"""The measurement entries of the 12-lead measurement benchmark: each GE 12SL measurement of PTB-XL+ that OSET's
oset.ecg.features.ecg_features_12lead or ECGDeli gives, with its family, unit and the transforms that bring the
three sources to one unit and one sign convention.

Sources and units:

* GE 12SL: PTB-XL+ 1.0.1 features/12sl_features.csv, in the harmonized ids of features/feature_description.csv
  ("id"; per-lead ids end in _<lead>). The file holds the values already scaled by consistent_units_12sl: amplitudes
  in mV, with Q, S and S' negative (factor -0.001: 12SL's magnitudes made levels), durations and intervals in ms,
  axes in degrees (-89 to 269, 12SL's range), rates in bpm. Three ids keep 12SL's µV (consistent_units_12sl 1
  although feature_description.csv says mV): ST_Amp116 (STM, the QRS offset + RR/16), ST_Amp18 (STE, the QRS offset
  + RR/8) and Tp_Amp (T'); the benchmark's unit check prints their medians beside those of the mV ids
  (ST_Amp: STJ). The ecg-diagnosis project found the same units (its tools/ptbxl_ge.py).
* ECGDeli, two sources, each read in the way that matches 12SL's definition best (the choice made on training
  records only and disclosed in the report):

  - the four global intervals (PR, P duration, QRS duration, QT; ``deli_global``) from ECGDeli's own global
    (multilead) points, ``fiducial_points/ecgdeli/<id>_points_global.atr``, the record's interval the median over
    its beats: the loader and definition of the delineation benchmarks (benchmarks/common/external/ecgdeli.py,
    ``SCORED``), chosen on 300 records of the PTB-XL v2 training pool. The PTB-XL+ "Global" columns of
    ecgdeli_features.csv (PRi_max, PWd_max, QRSd_max, QTi_max) are NOT used for them: they are the largest
    per-lead interval over the leads (and agreed far worse with 12SL's multilead intervals on the training pool),
    so they would bias the comparison against ECGDeli; the report's appendix shows them beside the scored
    definition (a definitions check, never bold). QT_IntFramingham_Global has no ECGDeli counterpart from the
    global points (PTB-XL+'s column corrects QTi_max), so ECGDeli gives no value for it;
  - the per-lead entries (amplitudes, the per-lead P duration) and the RR interval from PTB-XL+ 1.0.1
    features/ecgdeli_features.csv, the same ids as 12SL's (the median over the beats; _iqr and _count columns
    beside them, not used), amplitudes in mV (signed levels of its fiducial points against its baseline),
    durations in ms, where feature_description.csv gives ECGDeli the same definition as 12SL. An id that 12SL does
    not have is not compared (ST_Elev, PQ_Int, the per-lead QRS_Dur, QT_Int and PR_Int).
* OSET: ecg_features_12lead's flat dict (units in the names: _uV, _ms, _deg, _bpm, _count).

Conventions (one per entry, the same for every source):

* amplitudes in µV: a positive wave's size max(0, level); a negative wave (Q, S, S') its depth max(0, -level) (OSET
  gives depths already); T and P' signed; 0 for an absent wave in every source;
* OSET's QS complex: Q and S are 0 and the depth is QS_amp_uV; 12SL writes a QS complex as a Q wave (no R, no S in
  that lead), so OSET's Q depth is Q_amp_uV + QS_amp_uV and its Q duration Q_dur_ms + QS_dur_ms (one of each pair is
  0);
* a 12SL value of 0 that means "not measured" (config/protocol.json, measurements.zero_not_measured: the global
  intervals and the per-lead P duration of a lead without a P wave) is no reference value;
* angles: the difference wrapped to (-180, 180] deg;
* "exact": the same definition in 12SL and OSET; False marks an approximate correspondence (ST at J + 40 ms against
  STM, at J + 80 ms against STE: other instants after J), reported in the appendix and left out of the family
  scores.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import math

LEADS = ("I", "II", "III", "aVR", "aVL", "aVF", "V1", "V2", "V3", "V4", "V5", "V6")
UV_PER_MV = 1000.0
#: the families of the headline table, in its order: (key, label)
FAMILIES = (("intervals", "Global intervals (ms)"), ("durations", "Wave durations per lead (ms)"),
            ("amplitudes", "Wave amplitudes per lead (µV)"), ("st", "ST levels per lead (µV)"),
            ("axes", "Frontal axes (deg)"), ("rates", "Rates and RR (bpm, ms, count)"))
#: unit of each family's entries (a family's entries share a unit, except rates)
FAMILY = dict(FAMILIES)


def E(key, family, unit, oset=None, ecgdeli=None, sl="", deli="", per_lead=False, kind="linear", exact=True,
      note="", deli_global=None):
    """One entry: key the PTB-XL+ id (without _<lead>); oset the OSET source (a feature name, or a tuple of names
    summed; None when OSET does not give it); ecgdeli the ECGDeli id of ecgdeli_features.csv (None: not read from
    it); deli_global the interval of ECGDeli's global points (a key of benchmarks.common.external.ecgdeli.INTERVALS:
    "PR", "Pdur", "QRSdur", "QT"; the global intervals); sl and deli the transforms of the 12SL and ECGDeli values
    (TRANSFORMS)."""
    return {"key": key, "family": family, "unit": unit, "oset": oset, "ecgdeli": ecgdeli, "sl": sl or "id",
            "deli": deli or "id", "per_lead": per_lead, "kind": kind, "exact": exact, "note": note,
            "deli_global": deli_global}


ENTRIES = [
    # global intervals (ms)
    E("PR_Int_Global", "intervals", "ms", "PR_interval_ms", deli_global="PR", note="P onset to QRS onset"),
    E("P_Dur_Global", "intervals", "ms", "P_dur_ms", deli_global="Pdur"),
    E("QRS_Dur_Global", "intervals", "ms", "QRS_dur_ms", deli_global="QRSdur"),
    E("QT_Int_Global", "intervals", "ms", "QT_interval_ms", deli_global="QT"),
    E("QT_IntBazett_Global", "intervals", "ms", "QTc_bazett_ms"),
    E("QT_IntFridericia_Global", "intervals", "ms", "QTc_fridericia_ms"),
    E("QT_IntFramingham_Global", "intervals", "ms", "QTc_framingham_ms",
      note="ECGDeli: none (PTB-XL+'s column corrects the maximum over the leads, QTi_max)"),
    # wave durations per lead (ms)
    E("P_DurFull", "durations", "ms", "P_lead_dur_ms", "P_DurFull", per_lead=True,
      note="P and P' together (12SL P_Dur + Pp_Dur)"),
    E("Q_Dur", "durations", "ms", ("Q_dur_ms", "QS_dur_ms"), per_lead=True, note="OSET: Q or QS"),
    E("R_Dur", "durations", "ms", "R_dur_ms", per_lead=True),
    E("S_Dur", "durations", "ms", "S_dur_ms", per_lead=True),
    E("Rp_Dur", "durations", "ms", "Rp_dur_ms", per_lead=True),
    # wave amplitudes per lead (µV)
    E("P+_Amp", "amplitudes", "µV", "P_amp_uV", sl="mv_size", per_lead=True,
      note="the positive P component (12SL P_Amp if positive, else Pp_Amp); OSET the largest upright component"),
    E("P_Amp", "amplitudes", "µV", None, "P_Amp", sl="mv", deli="mv", per_lead=True,
      note="signed first P component; OSET gives no signed P amplitude"),
    E("Q_Amp", "amplitudes", "µV", ("Q_amp_uV", "QS_amp_uV"), "Q_Amp", sl="mv_depth", deli="mv_depth",
      per_lead=True, note="depth; OSET: Q or QS"),
    E("R_Amp", "amplitudes", "µV", "R_amp_uV", "R_Amp", sl="mv_size", deli="mv_size", per_lead=True),
    E("S_Amp", "amplitudes", "µV", "S_amp_uV", "S_Amp", sl="mv_depth", deli="mv_depth", per_lead=True,
      note="depth"),
    E("Rp_Amp", "amplitudes", "µV", "Rp_amp_uV", sl="mv_size", per_lead=True),
    E("Sp_Amp", "amplitudes", "µV", "Sp_amp_uV", sl="mv_depth", per_lead=True, note="depth"),
    E("QRS_AmpPP", "amplitudes", "µV", "QRS_pp_uV", sl="mv", per_lead=True, note="R minus S (peak to peak)"),
    E("T_Amp", "amplitudes", "µV", "T_amp_uV", "T_Amp", sl="mv", deli="mv", per_lead=True, note="signed"),
    # ST levels per lead (µV)
    E("ST_Amp", "st", "µV", "STJ_uV", sl="mv", per_lead=True, note="at the J point (12SL STJ)"),
    E("ST_Amp116", "st", "µV", "ST_J40_uV", sl="uv", per_lead=True, exact=False,
      note="12SL STM at the QRS offset + RR/16 (62.5 ms at 60 bpm); OSET at J + 40 ms: approximate"),
    E("ST_Amp18", "st", "µV", "ST80_uV", sl="uv", per_lead=True, exact=False,
      note="12SL STE at the QRS offset + RR/8 (125 ms at 60 bpm); OSET at J + 80 ms: approximate"),
    # frontal axes (deg)
    E("R_AxisFrontal_Global", "axes", "deg", "QRS_axis_deg", kind="angle", note="12SL RAxis, the QRS axis"),
    E("P_AxisFront_Global", "axes", "deg", "P_axis_deg", kind="angle"),
    E("T_AxisFront_Global", "axes", "deg", None, kind="angle", note="OSET gives no T axis"),
    # rates and RR
    E("HR_Ventr_Global", "rates", "bpm", "ventricular_rate_bpm"),
    E("HR_Atrial_Global", "rates", "bpm", "atrial_rate_bpm"),
    E("RR_Mean_Global", "rates", "ms", "RR_mean_ms", "RR_Mean_Global", note="ECGDeli: the maximum over the leads"),
    E("QRS_Count_Global", "rates", "count", "R_peaks_count", note="QRS complexes in the 10 s record"),
]
#: the P wave presence (agreement and Cohen's kappa, not an error): 12SL P_Found_Global against OSET's P_waves label
P_PRESENT = {"key": "P_Found_Global", "oset": "P_waves", "note": "12SL: P waves found (1/0); OSET: P_waves not "
             "'none' (a label; None, undecided, is a miss)"}
BY_KEY = {e["key"]: e for e in ENTRIES}


def _f(v):
    try:
        v = float(v)
    except (TypeError, ValueError):
        return None
    return v if math.isfinite(v) else None


def _depth(v):
    return max(0.0, -v)


#: transform name -> function of the source value (None for a missing value)
TRANSFORMS = {
    "id": lambda v: v,                                  # already in the entry's unit
    "uv": lambda v: v,                                  # µV kept (12SL STM, STE)
    "mv": lambda v: v * UV_PER_MV,                      # signed mV -> µV
    "mv_size": lambda v: max(0.0, v) * UV_PER_MV,       # positive wave: its size (µV)
    "mv_depth": lambda v: _depth(v) * UV_PER_MV,        # negative wave: its depth (µV)
}


def columns(e):
    """[(lead or None, PTB-XL+ column)] of entry `e` (12 per-lead columns or the global one)."""
    return [(ld, f"{e['key']}_{ld}") for ld in LEADS] if e["per_lead"] else [(None, e["key"])]


def sl_value(e, row, lead, zero_missing):
    """The 12SL reference value of entry `e` (its unit) in a 12sl_features.csv row, or None (missing, or a 0 that
    means not measured: `zero_missing`)."""
    col = f"{e['key']}_{lead}" if lead else e["key"]
    v = _f(row.get(col))
    if v is None or (v == 0 and e["key"] in zero_missing):
        return None
    return TRANSFORMS[e["sl"]](v)


def deli_value(e, row, lead, intervals=None):
    """ECGDeli's value of entry `e` (its unit), or None: a global interval (``deli_global``) from `intervals` (the
    record's {interval: ms} of ECGDeli's global points, benchmarks.common.external.ecgdeli.record_intervals,
    'global_file'), any other entry from its ecgdeli_features.csv row `row`."""
    if e.get("deli_global"):
        return (intervals or {}).get(e["deli_global"])
    if not e["ecgdeli"] or row is None:
        return None
    v = _f(row.get(f"{e['ecgdeli']}_{lead}" if lead else e["ecgdeli"]))
    return None if v is None else TRANSFORMS[e["deli"]](v)


def deli_given(e):
    """True when ECGDeli gives entry `e` (its global points or an id of ecgdeli_features.csv)."""
    return bool(e.get("deli_global") or e["ecgdeli"])


def oset_value(e, feats, lead):
    """OSET's value of entry `e` (its unit) from the features `feats` (ecg_features_12lead's dict), or None; a sum
    of names (Q or QS) is missing when any part is."""
    if not e["oset"] or feats is None:
        return None
    names = e["oset"] if isinstance(e["oset"], tuple) else (e["oset"],)
    vals = [_f(feats.get(f"{n}[{lead}]" if lead else n)) for n in names]
    return None if any(v is None for v in vals) else float(sum(vals))


def oset_p_present(feats):
    """1.0 / 0.0 from OSET's P_waves label ('none': 0), None when undecided or not given."""
    v = (feats or {}).get(P_PRESENT["oset"])
    return None if not isinstance(v, str) else float(v != "none")


def oset_keys():
    """The names (global, or per-lead base names) of the OSET features the entries read."""
    out = set()
    for e in ENTRIES:
        if e["oset"]:
            out |= set(e["oset"] if isinstance(e["oset"], tuple) else (e["oset"],))
    return out | {P_PRESENT["oset"]}
