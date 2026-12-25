"""Every model of the benchmarks, the OSET function it calls and its keyword arguments (config/methods.json), with
links to the function's source files: the Methods tables of the reports, the model tables of the leaderboards and
benchmarks/README.md ("Models and the functions they call") are built from here.

A model label ending in " (OSET)" is an OSET tool. The function of a model is fully qualified (e.g.
``oset.ecg.delineation.ecg_delineate_12lead``); its Python source is the module of the same name under python/src
and its MATLAB twin, when one exists, the file of the same name under matlab/tools. An external comparison method
(``"external": true``, the groups external_delineators: ecg-kit 1.0's wavedet, NeuroKit2's ecg_delineate, and
precomputed_delineators: ECGDeli as precomputed by PTB-XL+) names a
function that is not OSET's: its cell reads "external, not OSET" and links benchmarks/common/external/README.md
instead of an OSET source, and its label carries no " (OSET)". A precomputed external method (``"precomputed"``:
ECGDeli, in the delineation and measurement sections) is not run: its keyword-argument cell states where its
outputs come from and how they are read (the same global-interval definition in both sections).

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import os
from functools import cache

from benchmarks.common import config
from benchmarks.common.data import NEW

PY_SRC = NEW / "python" / "src"
MATLAB = NEW / "matlab" / "tools"
#: the documentation of the external comparison methods (linked instead of an OSET source)
EXTERNAL_README = NEW / "benchmarks" / "common" / "external" / "README.md"
#: the benchmarks the external delineators are scored in (wavedet_martinez: the ecg-kit methods only)
EXTERNAL_USED_IN = ("ludb_lead, ludb_across, qtdb, pwave, ptbxl_12sl, ptbxl_unig, nstdb (self-consistency of the "
                    "points); the ecg-kit methods also in wavedet_martinez")
#: application -> the method groups of config/methods.json it uses, with the benchmarks that use each group
GROUPS = {"ecg-fiducial-points": (("delineators", ("every delineation benchmark but wavedet_martinez, features_fusion and "
                                               "ludb_crossfit")),
                              ("wavedet_variants", "wavedet_martinez"), ("feature_fusion_methods", "features_fusion"),
                              ("crossfit_methods", "ludb_crossfit"),
                              ("refit_methods", "ptbxl_12sl and ptbxl_unig (once the refit has been run)"),
                              ("cross_reference_methods",
                               "ptbxl_12sl, ptbxl_unig and qtdb (the calibration x reference grid)"),
                              ("unig_calibration_methods",
                               ("ptbxl_12sl, ptbxl_unig, ludb_lead, ludb_across and qtdb (once refit_unig has been "
                                "run; the calibration x reference grid)")),
                              ("external_delineators", EXTERNAL_USED_IN),
                              ("precomputed_delineators",
                               "ptbxl_12sl and ptbxl_unig (its outputs exist for PTB-XL only)"),
                              ("option_variants", "options (each paired against its base fiducial_source)")),
          "ecg-r-peak-detection": (("peak_detectors", "mitdb, ludb, nstdb (each detector on the databases it lists)"),
                                ("external_peak_detectors", "mitdb, ludb, nstdb (when neurokit2 is installed)")),
          "ecg-st-level": (("st_level_methods", "edb"),),
          # (a third item: only these keys of the group)
          "ecg-wavedet-variants": (("delineators", "implementations", ("wavedet",)),
                                   ("external_delineators", "implementations",
                                    ("ecgkit_wavedet", "ecgkit_wavedet_baseline"))),
          "ecg-12lead-measurements": (("measurement_methods", "ptbxl_12sl"),)}


def short(function):
    """The function's own name: 'oset.ecg.delineation.ecg_delineate_12lead' -> 'ecg_delineate_12lead'."""
    return function.rsplit(".", 1)[-1]


@cache
def sources(function):
    """(Python source, MATLAB twin or None) of a fully qualified OSET function, paths relative to the repository root; None for the Python
    source when the module file does not exist."""
    py = PY_SRC.joinpath(*function.split(".")).with_suffix(".py")
    ms = sorted(MATLAB.rglob(f"{short(function)}.m")) if MATLAB.is_dir() else []
    return (py if py.is_file() else None), (ms[0] if ms else None)


def _rel(path, start):
    return os.path.relpath(path, start).replace(os.sep, "/")


def external_cell(function, start):
    """Markdown of the function column of an external comparison method: 'external, not OSET', the function and a
    link (relative to the folder `start`) to benchmarks/common/external/README.md."""
    return f"external, not OSET: `{function}` ([README]({_rel(EXTERNAL_README, start)}))"


def function_cell(function, start, points_by=None, external=False):
    """Markdown of the OSET function column: the function linked to its Python source, its MATLAB twin, and the
    function computing the points (`points_by`), all links relative to the folder `start`; an external method
    (`external`): ``external_cell``."""
    if external:
        return external_cell(function, start)

    def one(f):
        py, m = sources(f)
        out = f"[`{short(f)}`]({_rel(py, start)})" if py else f"`{f}`"
        return out + (f" ([MATLAB]({_rel(m, start)}))" if m else "")
    cell = one(function)
    if points_by:
        cell += f"; points: {one(points_by)}"
    return cell


def kwargs_text(kw):
    """`k=v, ...` of a keyword-argument dict, repr values (empty dict: 'defaults')."""
    if not kw:
        return "defaults"
    return ", ".join(f"{k}={v!r}" for k, v in kw.items())


def peak_kwargs(spec, hp_cutoff_hz):
    """The keyword arguments and input of a peak detector, as the benchmark calls it (detectors.detect)."""
    parts = []
    if spec.get("kwargs"):
        parts.append(f"`{kwargs_text(spec['kwargs'])}`")
    elif "pan_tompkins" in spec["function"]:
        parts.append("`defaults`")
    if "peak_det_likelihood" in spec["function"]:
        parts.append(f"`params={spec.get('params')!r}`" + ("" if spec.get("params") else " (multilead mode ENV, the "
                                                            "default)"))
    if spec.get("lead_rule"):
        parts.append(f"input: {spec['lead_rule']}, after `{spec['preprocess']}`" if spec.get("preprocess")
                     else f"input: {spec['lead_rule']}")
        return "; ".join(parts)
    if spec.get("preprocess"):
        lead = f"lead {spec['lead']}" if spec.get("lead") else (
            "the first lead" if "pan_tompkins" in spec["function"] else "all leads")
        parts.append(f"input: {lead} after `{short(spec['preprocess'])}(x, fs, hp_cutoff={hp_cutoff_hz:g})`")
    else:
        parts.append("input: all leads")
    return "; ".join(parts)


def external_kwargs(spec):
    """The keyword arguments and input of an external comparison method (config/methods.json,
    external_delineators): its own arguments, the R peaks given, the preprocessing and the multilead rule; a
    precomputed one (precomputed_delineators): the files read and its global rule."""
    if spec.get("precomputed"):
        parts = ["outputs precomputed by others, read, never run", f"source: `{spec['source']}`",
                 f"global: {spec['multilead']}", "requires " + ", ".join(spec["requires"])]
        return "; ".join(parts)
    parts = [f"`{kwargs_text(spec['kwargs'])}`" if spec.get("kwargs") else "its defaults",
             f"R peaks given (r_source {spec.get('r_source', 'pipeline')!r}; 'reference' in wavedet_martinez)",
             f"input: {spec['preprocess']}" if spec.get("preprocess") else None,
             f"multilead: {spec['multilead']}" if spec.get("multilead") else None,
             "requires " + ", ".join(spec["requires"]) if spec.get("requires") else None]
    return "; ".join(p for p in parts if p)


def catalogue(application=None):
    """Rows {application, group, used_in, key, label, function, points_by, preprocess, kwargs (markdown), training}
    of every model in config/methods.json (the models of `application` only when given)."""
    from benchmarks.ecg_r_peak_detection.detectors import HP_CUTOFF_HZ
    mj = config.methods()
    out = []
    for app, groups in GROUPS.items():
        if application and app != application:
            continue
        for group, used, *only in groups:
            for m in mj[group]:
                if only and m["key"] not in only[0]:
                    continue
                if group in ("peak_detectors", "external_peak_detectors"):
                    kw = peak_kwargs(m, HP_CUTOFF_HZ)
                elif group == "st_level_methods":
                    kw = f"delineator `{m['delineator']}`; `{kwargs_text(m['kwargs'])}`"
                elif m.get("external"):
                    kw = external_kwargs(m)
                elif group == "wavedet_variants":
                    kw = (f"`{kwargs_text(m['kwargs'])}`; R peaks given; "
                          + ("median baseline removed first (`baseline_sliding_window`, 200 then 600 ms)"
                             if m["baseline_removal"] else "the signal as recorded"))
                else:
                    kw = f"`{kwargs_text(m['kwargs'])}`"
                out.append({"application": app, "group": group, "used_in": used, "key": m["key"],
                            "label": m["label"], "function": m["function"], "points_by": m.get("points_by"),
                            "preprocess": m.get("preprocess"), "kwargs": kw, "training": m.get("training"),
                            "note": m.get("note"), "external": bool(m.get("external"))})
    return out


def models_table(application, start):
    """The markdown table of the models of `application`: label, OSET function (linked from `start`), keyword
    arguments and the benchmarks using it."""
    from benchmarks.common import report
    rows = [[r["label"], function_cell(r["function"], start, r["points_by"], r["external"]), r["kwargs"],
             r["used_in"]]
            for r in catalogue(application)]
    return report.table(["Method", "OSET function", "Keyword arguments", "Used in"], rows, [None] * 4)
