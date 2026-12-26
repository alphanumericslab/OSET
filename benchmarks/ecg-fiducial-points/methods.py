"""The delineators compared by the delineation benchmarks, and their parameter records.

Every method is oset.ecg.delineation.ecg_delineate_12lead with one ``fiducial_source`` (the chain is the same up to
the points: filter, R peaks, beat groups, average beat); the methods differ in how the points are found. Model
(label, config/methods.json) -> the call made by ``delineate`` -> the function of the points (as ecg_delineate_12lead
documents it):

* "Bayesian fusion, 12SL-trained (OSET)" (``bayes``): ``ecg_delineate_12lead(x, fs, leads,
  fiducial_source='bayes', bayes_reference='12sl')``; points: oset.ecg.delineation.ecg_delineate_fusion_bayes, the
  fusion of the per-beat median, wavedet and a third configuration per wave, calibrated against GE 12SL on the 400
  PTB-XL tuning records (python/src/oset/data/ecg_delineate_fusion_bayes_12sl.json; ecg_delineate_12lead's own
  default when fiducial_source is None);
* "Per-beat median (OSET)" (``per_beat_median``): ``ecg_delineate_12lead(x, fs, leads,
  fiducial_source='per_beat_median')``; points: oset.ecg.delineation.ecg_delineate_per_beat_median, every dominant
  beat delineated on its own, each point the median over the beats. It is the OSET default of these benchmarks
  (config/protocol.json, reference_method): the reference row of the paired comparisons (``DEFAULT``);
* "Average beat (OSET)" (``average``): ``ecg_delineate_12lead(x, fs, leads, fiducial_source='average')``; points:
  oset.ecg.delineation.ecg_delineate_avg_beat on the average (median) beat;
* "wavedet reimplementation (OSET)" (``wavedet``): ``ecg_delineate_12lead(x, fs, leads,
  fiducial_source='wavedet')``; points: oset.ecg.delineation.ecg_delineate_wavedet, OSET's reimplementation of
  wavedet (inspired by the ecg-kit code and the authors' papers; not the reference implementation), given the
  pipeline's R peaks;
* "LSIM (OSET)" (``lsim``): ``ecg_delineate_12lead(x, fs, leads, fiducial_source='lsim')``; points:
  oset.ecg.delineation.ecg_delineate_lsim (latent structure influence models), lead by lead, given the pipeline's R
  peaks; numpy.random.seed(0) before every call.

The external comparison methods (config/methods.json, external_delineators; benchmarks/common/external/README.md)
are listed after OSET's methods: ecg-kit 1.0's original wavedet (MATLAB; raw signal, and with the median baseline
removed) and NeuroKit2 0.3.0's ecg_delineate ("dwt", "cwt", "peak"), each given the pipeline's R peaks. They are
compared methods, never references and never the reference row; their raw outputs come from
benchmarks.common.external.records, not from ``delineate`` (``EXTERNAL``; ``available`` says whether one can run
here). ECGDeli (config/methods.json, precomputed_delineators; ``PRECOMPUTED``) is a compared method whose outputs
were computed by PTB-XL+ and are read, never run (benchmarks/common/external/ecgdeli.py); ptbxl_12sl adds it with
``register``.

The options sensitivity benchmark (benchmarks.ecg_fiducial_points.options) adds the variants of config/methods.json,
option_variants (``VARIANTS``: one documented option of ecg_delineate_12lead changed on its base fiducial_source),
with ``register``; ``delineate`` runs a variant from its kwargs, in any process (worker processes included).

The cardiologist-trained fusion (config/methods.json, cross_reference_methods, ``CROSS``: ``ecg_delineate_12lead(x,
fs, leads, fiducial_source='bayes', bayes_reference='cardiologists')``, the shipped calibration fitted on the LUDB
tuning half) is scored on PTB-XL against 12SL and Uni-G (ptbxl_12sl, ptbxl_unig) and on QTDB against the
cardiologists (qtdb), out of sample there, and cross-fitted on LUDB (ludb_crossfit). The fusion calibrated against
Uni-G (config/methods.json, unig_calibration_methods, ``bayes_unig``: the benchmark-only calibration of
benchmarks.ecg_fiducial_points.ptbxl_unig.refit_unig) is one more entry of ``CROSS``, registered only once its
calibration file exists, and scored by ptbxl_12sl, ptbxl_unig, ludb_lead, ludb_across and qtdb. OSET's sum-of-Gaussians QT estimator (qt_estimator_sum_of_gaussians) detects its own R peaks and gives no P points, so it
is not one of the 12-lead methods here.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import inspect
from pathlib import Path

import numpy as np

from benchmarks.common import archive, config, metadata
from benchmarks.common.data import NEW

#: the external comparison methods (config/methods.json, external_delineators), in config order
EXTERNAL = tuple(m["key"] for m in config.methods()["external_delineators"])
#: the precomputed compared methods (config/methods.json, precomputed_delineators: ECGDeli), read, never run
PRECOMPUTED = {m["key"]: m for m in config.methods()["precomputed_delineators"]}
#: the option variants of the options benchmark (config/methods.json, option_variants), key -> entry
VARIANTS = {m["key"]: m for m in config.methods()["option_variants"]}
#: the fusion calibrations scored against a reference they were not fitted on (config/methods.json,
#: cross_reference_methods: the cardiologist-trained fusion on PTB-XL), key -> entry; added with ``register``
CROSS = {m["key"]: m for g in ("cross_reference_methods", "unig_calibration_methods")
         for m in config.methods().get(g, [])}
#: key -> (label, keyword arguments of ecg_delineate_12lead (an external method: its own arguments), training note or
#: None), from config/methods.json (the method set is fixed in config): OSET's delineators, then the external ones
METHODS = {m["key"]: (m["label"], m.get("kwargs", {}), m.get("training"))
           for m in config.methods()["delineators"] + config.methods()["external_delineators"]}
#: key -> the method's entry of config/methods.json (function, points_by, kwargs, training; external, requires)
SPECS = {m["key"]: m for m in config.methods()["delineators"] + config.methods()["external_delineators"]}
#: the OSET default of the benchmarks, the reference row of the paired comparisons (config/protocol.json,
#: reference_method: "per_beat_median", labeled "Per-beat median (OSET)")
DEFAULT = config.protocol()["reference_method"]
#: the reference row of a benchmark's paired comparisons, where it is not DEFAULT (config/protocol.json,
#: reference_method_by_scenario: benchmark -> method, both its interval and its point scenarios)
REFERENCE_BY_BENCHMARK = dict(config.protocol().get("reference_method_by_scenario", {}))
#: the active reference row (``use_reference_row``; DEFAULT outside a benchmark that sets it)
_REFERENCE = {"benchmark": None, "requested": DEFAULT, "row": DEFAULT}
#: the calibration of the default fusion (versioned with the results)
CALIBRATION = NEW / next(m["calibration"] for m in config.methods()["delineators"] if m["key"] == "bayes")
#: the split and list the fusion was trained on ("ptbxl_legacy:tune"): its rows on those records are in sample
TRAINING = {m["key"]: m["training_split"] for m in config.methods()["delineators"] if m.get("training_split")}
LSIM_SEED = 0                   # scalar: numpy's global random state before every record (LSIM draws from it)


def is_external(m):
    """True for an external comparison method (not OSET's; config/methods.json, external_delineators, and the
    precomputed ECGDeli)."""
    return m in EXTERNAL or m in PRECOMPUTED


def is_precomputed(m):
    """True for a compared method whose outputs are read, never run (config/methods.json, precomputed_delineators)."""
    return m in PRECOMPUTED


def register(m):
    """Add the precomputed method, option variant or cross-reference fusion `m` to METHODS and SPECS (after the
    methods already there; its figure style is that of benchmarks.common.style.METHOD_STYLES); returns `m`."""
    spec = PRECOMPUTED.get(m) or VARIANTS.get(m) or CROSS[m]
    METHODS[m] = (spec["label"], spec.get("kwargs", {}), spec.get("training"))
    SPECS[m] = spec
    return m


def register_cross(db):
    """Register the cross-reference fusions (CROSS) scored on database `db` (their entry's "databases") whose
    calibration file exists (the Uni-G calibration only once refit_unig has been run); returns their keys."""
    return [register(m) for m, s in CROSS.items()
            if db in s.get("databases", ()) and (NEW / s.get("calibration", "")).is_file()]


def resolved_kwargs(kw):
    """`kw` with a bayes_calibration relative to public/ (config/methods.json) made absolute."""
    c = kw.get("bayes_calibration")
    if c and not Path(c).is_absolute():
        return dict(kw, bayes_calibration=str(NEW / c))
    return kw


def unregister_cross():
    for m in CROSS:
        unregister(m)


def unregister(m):
    """Remove `m` (added by ``register``) from METHODS and SPECS."""
    if m in PRECOMPUTED or m in VARIANTS or m in CROSS:
        METHODS.pop(m, None)
        SPECS.pop(m, None)


@archive.taped("methods.available")
def available(m):
    """(True, '') when method `m` can run here, else (False, the reason): an external method needs its program or
    package (benchmarks.common.external.records.available); OSET's always run."""
    if not is_external(m):
        return True, ""
    if is_precomputed(m):
        from benchmarks.common.external import ecgdeli
        return ecgdeli.available()
    from benchmarks.common.external import records
    return records.available(m)


def selected(names=None):
    """The method keys of a comma-separated list (None or '' or 'all': every method, the external ones included;
    'oset': OSET's methods only), in METHODS order."""
    if names == "oset":
        return [m for m in METHODS if not is_external(m)]
    if not names or names == "all":
        return list(METHODS)
    want = [n.strip() for n in names.split(",") if n.strip()]
    bad = [n for n in want if n not in METHODS]
    if bad:
        raise SystemExit(f"unknown method(s) {bad}; known: {list(METHODS)}")
    return [m for m in METHODS if m in want]


def label(m):
    return METHODS[m][0]


def index(m):
    """The method's style key in every figure: its key (benchmarks.common.style.METHOD_STYLES: one color and
    marker per method, the same in every section)."""
    return m


def default_label():
    """'the OSET default, Per-beat median (OSET)': the reference row of the paired comparisons, named in the text."""
    return f"the OSET default, {label(DEFAULT)}"


def delineate(x, fs, names, method):
    """oset.ecg.delineation.ecg_delineate_12lead(x, fs, names, **kwargs of `method`) on x (leads x samples, uV), the
    global random state reset first; the kwargs of every method are in the module text (config/methods.json)."""
    from oset.ecg.delineation import ecg_delineate_12lead
    np.random.seed(LSIM_SEED)
    kw = METHODS[method][1] if method in METHODS else (VARIANTS.get(method) or CROSS[method])["kwargs"]
    return ecg_delineate_12lead(x, fs, names, **resolved_kwargs(kw))


def run_settings(rd=None):
    """The arguments of ecg_delineate_12lead of an archived run (default: the current run folder) that differ from the
    function's defaults in this checkout (config/methods.json, "run_settings"); {} for a run without an entry."""
    rd = rd or archive.run_dir()
    conf = config.methods().get("run_settings", {})
    return dict(conf.get(Path(rd).name, {})) if rd else {}


def parameter_record(methods):
    """The parameter record of every method: its keyword arguments, the defaults of ecg_delineate_12lead and of
    the average-beat delineator, and, for the fusion, its calibration (path, sha256, last commit)."""
    from oset.ecg.delineation import ecg_delineate_12lead
    from oset.ecg.delineation.ecg_delineate_avg_beat import DEFAULTS
    sig = {k: v.default for k, v in inspect.signature(ecg_delineate_12lead).parameters.items()
           if v.default is not inspect.Parameter.empty}
    if archive.replaying():  # the record describes the archived outputs, not this checkout's defaults
        sig.update(run_settings())
    out = {}
    for m in methods:
        if is_external(m):
            out[m] = external_record(m)
            continue
        lab, kw, trained = METHODS[m]
        rec = {"label": lab, "function": SPECS[m]["function"], "points_by": SPECS[m].get("points_by"), "kwargs": kw,
               "trained": trained}
        if m == "bayes":
            rec["calibration"] = metadata.file_record(CALIBRATION)
            rec["training_split"] = TRAINING.get(m)
        if m in CROSS:
            rec["calibration"] = metadata.file_record(NEW / CROSS[m]["calibration"])
        if m == "lsim":
            rec["random_state"] = f"numpy.random.seed({LSIM_SEED}) before every record"
        out[m] = rec
    return {"methods": out, "ecg_delineate_12lead_defaults": sig,
            "ecg_delineate_avg_beat_DEFAULTS": {k: (list(v) if isinstance(v, tuple) else v)
                                                for k, v in DEFAULTS.items()}}


def external_record(m):
    """The parameter record of an external method: its config entry, and the version of what it ran (NeuroKit2's
    version; the sha256 of the ecg-kit files on the MATLAB path), when it can run here."""
    rec = {k: v for k, v in SPECS[m].items() if k != "key"}
    ok, why = available(m)
    rec["available"] = ok
    if not ok:
        rec["unavailable"] = why
    elif is_precomputed(m):
        from benchmarks.common.external import ecgdeli
        rec.update(ecgdeli.provenance())
    elif m.startswith("neurokit"):
        from benchmarks.common.external import neurokit
        rec["neurokit2_version"] = neurokit.version()
    else:
        from benchmarks.common.external import ecgkit
        rec["ecgkit_tree_sha256"] = ecgkit.tree_hash()
        rec["ecgkit_version"] = ecgkit.VERSION
    return rec


def training_ids(m):
    """The record ids `m` was trained on (strings; empty for an untrained method)."""
    if m not in TRAINING:
        return set()
    name, lst = TRAINING[m].split(":")
    return {str(r) for r in config.split(name)["lists"][lst]}


def calibration_sha(m):
    """The first 12 characters of the sha256 of `m`'s calibration (None for an untrained method)."""
    return metadata.file_record(CALIBRATION)["sha256"][:12] if m == "bayes" else None


def reference_row_for(benchmark):
    """The pre-registered reference row of `benchmark` (reference_method_by_scenario), else DEFAULT."""
    return REFERENCE_BY_BENCHMARK.get(benchmark, DEFAULT)


def use_reference_row(benchmark, available=None):
    """Make the reference row of `benchmark` the active one (``reference_row``) for its comparisons: the mapped row
    when it is among `available` (the methods with rows; None: not checked), else DEFAULT, the fallback, which
    ``reference_note`` states. Returns the row."""
    want = reference_row_for(benchmark)
    row = want if available is None or want in available else DEFAULT
    _REFERENCE.update(benchmark=benchmark, requested=want, row=row)
    return row


def reset_reference_row():
    """Back to DEFAULT (the end of a benchmark that set its own row)."""
    _REFERENCE.update(benchmark=None, requested=DEFAULT, row=DEFAULT)


def reference_row():
    """The active reference row of the paired comparisons (DEFAULT unless a benchmark set its own)."""
    return _REFERENCE["row"]


def _name(m):
    """The label of method `m`, registered or not (a cross-reference fusion the run did not score: its config
    label)."""
    return METHODS[m][0] if m in METHODS else CROSS.get(m, {}).get("label", m)


def reference_note(used=None):
    """The report sentence of the reference row of a benchmark with its own (reference_method_by_scenario): which
    row the paired comparisons use, and why when the pre-registered one is not used (`used`: the rows actually used
    by the tables, default the active row); '' for a benchmark with reference_method."""
    used = sorted(set(used or [_REFERENCE["row"]]))
    want = _REFERENCE["requested"]
    names = ", ".join(_name(u) for u in used)
    if want == DEFAULT:
        # a benchmark with the suite's reference row: the Methods text names it already
        return ""
    src = f"config/protocol.json, reference_method_by_scenario, {_REFERENCE['benchmark']}"
    if used == [want]:
        return f"Reference row of the paired comparisons: {_name(want)} ({src}, pre-registered)."
    return (f"Reference row of the paired comparisons: {names}. The pre-registered row, {_name(want)} ({src}), is "
            f"not in {'this run' if want not in used else 'every table'} of this benchmark, so the tables without "
            f"it fall back to {_name(DEFAULT)} (reference_method); each table and scores.csv row names the row used "
            "(reference_row).")
