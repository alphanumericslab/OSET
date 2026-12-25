"""The reference of the ST-level benchmark: the cardiologists' peak ST deviations of the European ST-T database.

The EDB reference annotation files (.atr, annotator "atr") mark each ST episode by three ST-change annotations
(code STCH, mnemonic "s") whose auxiliary text names the episode type, the signal (0 or 1) and the direction
(EDB annotations.shtml, "Definition of ST and T episodes"): "(ST<s><±>" its beginning, "AST<s><±><uV>" its peak and
"ST<s><±>)" its end. The peak annotation "is placed before the beat judged to exhibit the greatest ST deviation;
this annotation contains a manual measurement of the peak ST deviation" (µV, the sign of the direction). The ST
deviation is "measured relative to a reference waveform for each subject (usually selected from the first 30
seconds of each record)", "80 milliseconds after the J point if the heart rate does not exceed 120 bpm, and 60
milliseconds after the J point otherwise", and an episode holds at least 30 s with |deviation| >= 100 µV, so every
peak value has a magnitude of at least 100 µV. In six records, axis shifts that look like ST changes are marked
by comment annotations (mnemonic '"') with the same text in lower case ("ast<s><±><uV>"): they are not ST changes
and are not scored (counted apart).

``st_peaks(rec)`` gives the peaks of one record: {"k": index of the peak among the record's ST peaks (axis shifts
included, in time order), "sample": the annotation's sample (0-based), "signal": 0 or 1, "uv": the signed peak
deviation (µV), "axis_shift": bool}.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import re

from benchmarks.common import data

DB = "edb"
ANNOTATOR = "atr"
#: the auxiliary text of an ST-episode peak (upper case) or of an axis shift that looks like one (lower case)
PEAK = re.compile(r"^(AST|ast)([01])([+-])(\d+)$")


def parse_peak(aux):
    """(signal, signed deviation in µV, axis shift) of an ST-peak auxiliary text, or None for any other text."""
    m = PEAK.match(aux or "")
    if not m:
        return None
    sign = 1.0 if m.group(3) == "+" else -1.0
    return int(m.group(2)), sign * float(m.group(4)), m.group(1) == "ast"


def st_peaks(rec):
    """The ST-episode peaks of EDB record `rec` (module help), in time order."""
    samples, _, aux = data.ann(DB, rec, ANNOTATOR, with_aux=True)
    out = []
    for s, a in zip(samples, aux):
        p = parse_peak(a)
        if p is not None:
            out.append({"k": len(out), "sample": int(s), "signal": p[0], "uv": p[1], "axis_shift": p[2]})
    return out


def counts(recs):
    """{records, records_with_peaks, st_peaks, axis_shift_peaks} of the records `recs` (expected_counts.json)."""
    peaks = {r: st_peaks(r) for r in recs}
    real = {r: [p for p in v if not p["axis_shift"]] for r, v in peaks.items()}
    return {"records": len(recs), "records_with_peaks": sum(1 for v in real.values() if v),
            "st_peaks": sum(len(v) for v in real.values()),
            "axis_shift_peaks": sum(1 for v in peaks.values() for p in v if p["axis_shift"])}
