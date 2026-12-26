"""NeuroKit2's R-peak detectors (ecg_peaks): external comparison methods of the QRS-detection benchmarks.

Labels: "NeuroKit2 0.3.0 ecg_peaks, <method>" (config/methods.json, external_peak_detectors). They are compared
methods, never references, and they are not OSET: NeuroKit2 (terms: README.md) is a benchmark-only dependency, never
a dependency of oset (never in python/pyproject.toml), imported lazily; without it ``available`` is False and the
detectors are skipped with a message (benchmarks.ecg_r_peak_detection.detectors.selected). Written for NeuroKit2 0.3.0
(the version is recorded in the reported call).

Usage, as NeuroKit2 documents it (ecg_process: ecg_clean then ecg_peaks with the same method), on ONE lead:

    cleaned = nk.ecg_clean(lead_mV, sampling_rate=fs, method=m)
    _, info = nk.ecg_peaks(cleaned, sampling_rate=fs, method=m, correct_artifacts=False)
    r_peaks = info["ECG_R_Peaks"]                                       # 0-based samples

* ``sampling_rate`` is fs (Hz, not assumed integer); every other argument is NeuroKit2's default except
  ``correct_artifacts=False`` (its default too, stated because the artifact correction would move or add peaks);
* ``ecg_clean`` (0.3.0) per method: "neurokit": a 0.5 Hz high-pass Butterworth filter of order 5 and a 50 Hz
  powerline filter; "hamilton2002": an 8-16 Hz Butterworth band-pass of order 1; "elgendi2010": 8-20 Hz, order 2;
  "engzeemod2012": a 48-52 Hz band-stop of order 4; "christov2004" and "kalidas2017": the signal unchanged (their
  filtering is inside the detector);
* the lead (``lead``): MLII (MIT-BIH, NSTDB; benchmarks.common.data reads it as "II") or II (LUDB), else the
  record's first signal (MIT-BIH 102 and 104 have no MLII: V5); the detectors are single-lead and NeuroKit2 states
  no multilead rule. NeuroKit2 states no unit; its examples are in mV and its thresholds are relative to the
  signal, so the lead is passed in mV.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import warnings

import numpy as np

from benchmarks.common.external.marks import Unavailable

TESTED_VERSION = "0.3.0"
UV_PER_MV = 1000.0              # uV per mV
#: the lead read, in order of preference (case ignored); none of them: the record's first signal
LEAD_PREFERENCE = ("MLII", "II")


def nk():
    """The neurokit2 module; raises Unavailable naming the package when it is not installed, or when the installed
    version is not TESTED_VERSION (the rows are labeled with that version, so another one is not run under it)."""
    try:
        import neurokit2
    except ImportError as e:
        raise Unavailable(f"NeuroKit2 R-peak detectors: the package neurokit2 is not installed (pip install "
                          f"neurokit2=={TESTED_VERSION}; benchmark-only, not an oset dependency): {e}") from e
    if str(getattr(neurokit2, "__version__", "")) != TESTED_VERSION:
        raise Unavailable(f"NeuroKit2 R-peak detectors: neurokit2 {getattr(neurokit2, '__version__', '?')} is installed, the "
                          f"benchmark rows are those of neurokit2=={TESTED_VERSION} (pip install "
                          f"neurokit2=={TESTED_VERSION}, or change TESTED_VERSION and the labels together)")
    return neurokit2


def available():
    """True when neurokit2 can be imported."""
    try:
        nk()
    except Unavailable:
        return False
    return True


def version():
    return nk().__version__


def lead(names):
    """Index of the lead read among the signal names `names` (LEAD_PREFERENCE, else 0)."""
    low = [str(n).lower() for n in names]
    for want in LEAD_PREFERENCE:
        if want.lower() in low:
            return low.index(want.lower())
    return 0


def detect(x_uv, fs, names, method, clean_method=None):
    """R peaks (0-based samples, increasing) of NeuroKit2's `method` on one lead of `x_uv` (leads x samples, uV;
    signal names `names`; the lead: ``lead``), cleaned first by nk.ecg_clean(method=`clean_method`, default
    `method`)."""
    k = nk()
    x = np.atleast_2d(np.asarray(x_uv, float))
    y = x[lead(names)] / UV_PER_MV
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        cleaned = k.ecg_clean(y, sampling_rate=float(fs), method=clean_method or method)
        _, info = k.ecg_peaks(cleaned, sampling_rate=float(fs), method=method, correct_artifacts=False)
    r = np.asarray(info["ECG_R_Peaks"], float)
    return np.unique(r[np.isfinite(r)].astype(int))
