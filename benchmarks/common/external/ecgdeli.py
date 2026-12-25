"""ECGDeli as a compared method: its fiducial points as PTB-XL+ ships them, read (never run), and the global PR,
P duration, QRS duration and QT of a record derived from them.

ECGDeli (Pilia et al. 2021, the KIT delineator, MATLAB) was run by the PTB-XL+ authors (Strodthoff et al. 2023) on
every PTB-XL record; PTB-XL+ 1.0.1 ships its points per beat, as WFDB annotation files of the 500 Hz records
(``fiducial_points/ecgdeli/<NN000>/<id>_points_lead_<lead>.atr`` for each of the 12 leads and
``<id>_points_global.atr``; every mark a note annotation '"' whose text names the point: "p-wave onset",
"QRS onset", "R peak", "QRS offset", "t-wave offset" ...), and per-lead features (``features/ecgdeli_features.csv``,
mapped in ``feature_description.csv``). Nothing of ECGDeli is run, installed or shipped here.

**The global interval of a record** (``record_intervals``; the definition scored by ptbxl_12sl, ``SCORED``):

1. the beats of the record are ECGDeli's own, with ECGDeli's own global (multilead) points of each beat, its file
   ``<id>_points_global.atr`` (per beat, the median over the leads: checked on the files, the global point lies at
   the median lead point);
2. the beat's intervals are PR = QRS onset - P onset, P duration = P end - P onset, QRS duration = QRS end - QRS onset
   and QT = T end - QRS onset (ms, at the 500 Hz of the files);
3. the record's interval is the median over the beats that give it (GE 12SL measures its global intervals once, on
   its median beat; the median over the beats is the per-beat counterpart);
4. a record without the file, or an interval no beat gives, has no value: a miss of ECGDeli, never an exclusion.

Why this definition. 12SL's global intervals are multilead measurements: one onset and one end per wave for the 12
leads together. ECGDeli's own multilead points are the counterpart of that (and of OSET's global_points
"multilead"). Two other definitions were considered (``DEFINITIONS``): the earliest onset and the latest end over the
12 leads' own ECGDeli points per beat (the extremes, the across-lead rule of 12SL's description), and the PTB-XL+
"Global" columns of ``ecgdeli_features.csv`` (PRi_max, PWd_max, QRSd_max, QTi_max: the largest per-lead interval
over the leads, PTB-XL+'s harmonised feature). The choice was made on the PTB-XL v2 **training pool**, never on a
scored record (``python -m benchmarks.common.external.ecgdeli``: 300 records drawn with numpy default_rng(0) from
the training list of config/splits/ptbxl_patient_v2.json, against 12SL): the median over the beats of the global
file gave the RMS 14.0 / 35.3 / 33.2 / 56.2 ms (PR, P duration, QRS duration, QT), the extremes 50.5 / 111.0 /
88.1 / 177.7 ms and the PTB-XL+ "Global" columns 109.3 / 94.0 / 68.8 / 131.8 ms: an extreme over 12 automatic
per-lead marks picks up the lead whose mark lies farthest out. ptbxl_12sl scores the chosen definition and shows
the other two in its definition-sensitivity appendix (never ranked, never bold).

References:
    Pilia N, Nagel C, Lenis G, Becker S, Dössel O, Loewe A. ECGdeli - An open source ECG delineation toolbox for
    MATLAB. SoftwareX 2021;13:100639. doi:10.1016/j.softx.2020.100639
    Strodthoff N, Mehari T, Nagel C, et al. PTB-XL+, a comprehensive electrocardiographic feature dataset. Sci Data
    2023;10:279. doi:10.1038/s41597-023-02153-8

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import csv
import hashlib

import numpy as np

from benchmarks.common import archive, config, data, matching
from benchmarks.common.stats import MS_PER_S

KEY = "ecgdeli"
FOLDER = ("fiducial_points", "ecgdeli")       # under the PTB-XL+ folder
LEADS = ("I", "II", "III", "aVR", "aVL", "aVF", "V1", "V2", "V3", "V4", "V5", "V6")
FS = 500.0                      # Hz: the time resolution of the files (their first note, "## time resolution: 500")
#: the annotation texts of ECGDeli's files -> the point names of the benchmarks
MARKS = {"p-wave onset": "p_onset", "p-wave peak": "p_peak", "p-wave offset": "p_offset", "QRS onset": "qrs_onset",
         "R peak": "r", "QRS offset": "qrs_offset", "t-wave onset": "t_onset", "t-wave peak": "t_peak",
         "t-wave offset": "t_offset"}
INTERVALS = {"PR": ("p_onset", "qrs_onset"), "Pdur": ("p_onset", "p_offset"), "QRSdur": ("qrs_onset", "qrs_offset"),
             "QT": ("qrs_onset", "t_offset")}
#: the PTB-XL+ "Global" feature columns of ECGDeli (feature_description.csv: PRi_max, PWd_max, QRSd_max, QTi_max)
FEATURE_GLOBAL = {"PR": "PR_Int_Global", "Pdur": "P_Dur_Global", "QRSdur": "QRS_Dur_Global", "QT": "QT_Int_Global"}
#: definition key -> its text
DEFINITIONS = {
    "global_file": ("ECGDeli's own global (multilead) points of each beat (per beat, the median over the leads); "
                    "the median over the beats (the definition scored)"),
    "extremes": "per beat, the earliest onset and the latest end over the 12 leads' own points; the median over the beats",
    "ptbxl_plus_global": ("the PTB-XL+ 'Global' feature (the largest per-lead interval over the 12 leads: PRi_max, "
                          "PWd_max, QRSd_max, QTi_max)"),
}
SCORED = "global_file"          # the definition scored by ptbxl_12sl (module text: chosen on the training pool)
SELECTION_RECORDS = 300         # count: the training-pool records of the definition check (module text)
SELECTION_SEED = 0              # numpy default_rng seed of their draw


def folder():
    return data.db_dir("ptbxl_plus").joinpath(*FOLDER)


@archive.taped("ecgdeli.available")
def available():
    """(True, '') when the ECGDeli points of PTB-XL+ are under the data root, else (False, the reason)."""
    if folder().is_dir():
        return True, ""
    return False, f"the ECGDeli points of PTB-XL+ ({'/'.join(FOLDER)}) are not under the data root"


def _path(eid, suffix):
    eid = int(eid)
    return folder() / f"{eid // 1000 * 1000:05d}" / f"{eid:05d}_points_{suffix}"


def read_beats(eid, suffix):
    """[{point: sample}] of one ECGDeli file of record `eid` (suffix 'global' or 'lead_<lead>'), one dict per beat, in
    file order: a beat starts at a P onset or at a QRS onset that follows a QRS, and every later mark up to the next
    beat belongs to it. [] when the file is missing."""
    p = _path(eid, suffix)
    if not p.with_suffix(".atr").is_file():
        return []
    s, _, aux = data.read_annotations(p, "atr", with_aux=True)
    beats, cur, pending = [], None, {}
    for t, text in zip(s, aux):
        k = MARKS.get(text.strip())
        if k is None:
            continue
        if k.startswith("p_"):
            if k == "p_onset" or not pending:
                pending = {}
            pending[k] = int(t)
            continue
        if k == "qrs_onset" or (k == "r" and (cur is None or "r" in cur)):
            cur = dict(pending)
            pending = {}
            beats.append(cur)
        if cur is not None:
            cur.setdefault(k, int(t))
    return [b for b in beats if "r" in b]


def _median(v):
    v = [x for x in v if x is not None and np.isfinite(x)]
    return float(np.median(v)) if v else None


def beat_intervals(beats):
    """{interval: the median over the beats (ms)} of per-beat point dicts (None where no beat gives it)."""
    ms = MS_PER_S / FS
    out = {}
    for k, (u, v) in INTERVALS.items():
        out[k] = _median([(b[v] - b[u]) * ms for b in beats if u in b and v in b])
    return out


def extremes(gbeats, lead_beats):
    """Per global beat, the earliest onset and the latest end over the leads (peaks: the median), the lead beats
    matched one to one to the global beats by the R peak within beat_match_ms."""
    tol = config.protocol()["beat_match_ms"] * FS / MS_PER_S
    gr = [b["r"] for b in gbeats]
    per = [{} for _ in gbeats]
    for lb in lead_beats:
        pairs, _, _ = matching.match(gr, [b["r"] for b in lb], tol)
        for i, j in pairs:
            for k, v in lb[j].items():
                per[i].setdefault(k, []).append(v)
    out = []
    for d in per:
        b = {}
        for k, v in d.items():
            b[k] = min(v) if k.endswith("onset") else max(v) if k.endswith("offset") else int(np.median(v))
        out.append(b)
    return out


def record_intervals(eid, with_extremes=False):
    """{definition: {interval: ms or None}} of PTB-XL record `eid` computed from the files: 'global_file' (the one
    scored) and, with `with_extremes`, 'extremes' (12 more files read); {} when ECGDeli has no global file for the
    record."""
    g = read_beats(eid, "global")
    if not g:
        return {}
    out = {"global_file": beat_intervals(g)}
    if with_extremes:
        leads = [read_beats(eid, f"lead_{ld}") for ld in LEADS]
        out["extremes"] = beat_intervals(extremes(g, [b for b in leads if b]))
    return out


_FEATURES = {}


def feature_globals():
    """{ecg_id: {interval: ms or None}} of the PTB-XL+ 'Global' ECGDeli features (ecgdeli_features.csv)."""
    if "t" not in _FEATURES:
        tab = {}
        with open(data.db_dir("ptbxl_plus") / "features" / "ecgdeli_features.csv", newline="",
                  encoding="utf-8-sig") as f:
            for row in csv.DictReader(f):
                vals = {}
                for k, c in FEATURE_GLOBAL.items():
                    try:
                        v = float(row.get(c, ""))
                    except (TypeError, ValueError):
                        v = float("nan")
                    vals[k] = v if np.isfinite(v) else None
                tab[int(float(row["ecg_id"]))] = vals
        _FEATURES["t"] = tab
    return _FEATURES["t"]


@archive.taped("ecgdeli.definitions")
def definitions(eid, from_files=None):
    """{definition: {interval: ms or None}} of every definition of DEFINITIONS for record `eid` (`from_files`:
    record_intervals(eid, True) when already computed)."""
    out = dict(from_files if from_files is not None else record_intervals(eid, True))
    out["ptbxl_plus_global"] = feature_globals().get(int(eid), {})
    return out


@archive.taped("ecgdeli.task")
def task(eid, with_extremes=True):
    """record_intervals(eid, with_extremes) for a worker process (benchmarks.common.runner.pmap); {'error'} on a
    failure."""
    try:
        return record_intervals(eid, with_extremes)
    except Exception as e:      # noqa: BLE001 - a record that cannot be read is a miss, reported
        return {"error": repr(e)}


@archive.taped("ecgdeli.provenance")
def provenance():
    """The provenance of the precomputed outputs (metadata.json): the PTB-XL+ version and the sha256 of the feature
    file (the points are read in place; their folder is named)."""
    out = {"ptbxl_plus_version": data.db_info("ptbxl_plus")["version"], "points": "/".join(FOLDER)}
    f = data.db_dir("ptbxl_plus") / "features" / "ecgdeli_features.csv"
    if f.is_file():
        out["ecgdeli_features_sha256"] = hashlib.sha256(f.read_bytes()).hexdigest()
    return out


REFERENCES = (
    ("Pilia N, Nagel C, Lenis G, Becker S, Dössel O, Loewe A. ECGdeli - An open source ECG delineation toolbox for "
     "MATLAB. SoftwareX. 2021;13:100639. doi:10.1016/j.softx.2020.100639"),
)


def select(n=SELECTION_RECORDS, seed=SELECTION_SEED):
    """The definition check of the module text on `n` records of the PTB-XL v2 training pool (drawn with
    default_rng(seed); never a scored record): {definition: {interval: (records, median, robust SD, RMS) ms}}."""
    from benchmarks.common.stats import MAD_TO_SD
    from benchmarks.ecg_fiducial_points.scoring import sl_table
    pool = sorted(int(r) for r in config.split("ptbxl_patient_v2")["lists"]["tune"])
    ids = np.random.default_rng(seed).choice(pool, n, replace=False)
    err = {}
    for eid in ids:
        ref = sl_table().get(int(eid), {})
        for d, v in definitions(int(eid)).items():
            for k in INTERVALS:
                if ref.get(k) is not None and v.get(k) is not None:
                    err.setdefault(d, {}).setdefault(k, []).append(v[k] - ref[k])
    out = {}
    for d, by in err.items():
        for k, e in by.items():
            e = np.asarray(e)
            m = float(np.median(e))
            out.setdefault(d, {})[k] = (int(e.size), m, float(MAD_TO_SD * np.median(np.abs(e - m))),
                                        float(np.sqrt(np.mean(e ** 2))))
    return out


if __name__ == "__main__":
    for d, by in select().items():
        for k, (n, m, rsd, rms) in by.items():
            print(f"{d:18s} {k:7s} records {n:4d}  median {m:+7.1f}  robust SD {rsd:6.1f}  RMS {rms:6.1f} ms")
