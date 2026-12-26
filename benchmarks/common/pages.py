r"""Build the benchmark pages of one run: the overview, HOW-TO-READ and, per application, the README (the answer
and its evidence), the LEADERBOARD (every method and statistic) and, for the fiducial points, METHODS and the
agreement appendix, with their figures.

Every number, figure, title and caption comes from one run folder of the archive (benchmarks.common.archive) and
the checkout's configuration (benchmarks.common.pagedata): the scores and metadata the run's benchmarks wrote, its
per-record, per-beat and value tables, its record context (records.csv) and its post-hoc analyses
(ecg-fiducial-points/archive_analyses.py, run from the archive when missing). Nothing is synthetic: a figure, table
or section whose data the run does not hold is left out, with the one-line note "Not available in this run (...)".

The build fails (exit 1) on any check: two texts that collide, a text that crosses a line or marker or leaves the
canvas, two series of a panel with the same color, marker and fill, more than eight colored series in a panel, a
Markdown table row with a wrong cell count, or an image that no page shows.

    python -m benchmarks.common.pages --run RUN_DIR [--out DIR] [--pdf]

(from the public folder of the repository). The pages are written under --out (default benchmarks/): OVERVIEW.md and HOW-TO-READ.md at its
root, README.md, LEADERBOARD.md, METHODS.md, APPENDIX-agreement.md, figures/ and figures-leaderboard/ in each
application folder. The evidence links point at the reports of the same root (<app>/<benchmark>/results/LATEST/).
`python -m benchmarks.run_all --from-archive RUN_DIR` and every complete run end with this build.

Reza Sameni, 2026
The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""
import argparse
import math
import os
import re
import sys
from collections import Counter
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from benchmarks.common import figures_fiducial as FF
from benchmarks.common import figures_other as FO
from benchmarks.common import pagedata as D
from benchmarks.common import pagestyle as S
from benchmarks.common import report, splits, stats, test_split
from benchmarks.common.external import neurokit_peaks

PUBLIC = D.PUBLIC
BENCH = D.BENCH
OUT = {"root": BENCH}
M = S.DELIN

# Stated rules of the pages (parameters, not results)
FOUND_MARGIN_PP = 2.0      # NeuroKit2 pre-registration: found rate within this many points of the reference row
STRATUM_MIN_RECORDS = 10   # strata with fewer records: "n too small"
WORST_SHARE = 0.05         # failure cases: the worst share by absolute error per database x fiducial
FAILURE_SEED = 0           # the seed that picks one example per cause
NOISE_QUANTILE = 0.10      # failure cause "noise": the record's signal quality in the lowest decile of its database
FAILURE_POINTS = ("qrs_onset", "t_offset", "p_onset")
CAUSE_ORDER = ("point on a search bound", "paced", "QRS ≥ 120 ms", "P wave absent or atrial fibrillation or flutter",
               "noise", "no cause identified")

#: the fallbacks of the build: [(what, exception type, message)]; printed at the end
FALLBACKS = []
CATCH = (D.NotAvailable, KeyError, IndexError, ValueError, ZeroDivisionError, StopIteration, TypeError,
         AttributeError)


# ------------------------------------------------------------------------------------- missing data, sections
class Missing:
    """A value the run does not hold: any use (formatting, arithmetic, indexing, comparison) raises NotAvailable,
    so the section that needs it writes its note instead."""

    def __init__(self, what):
        self.what = what

    def _na(self, *a, **k):
        raise D.NotAvailable(self.what)

    __format__ = __str__ = __getitem__ = __iter__ = __len__ = __float__ = __int__ = __index__ = _na
    __add__ = __radd__ = __sub__ = __rsub__ = __mul__ = __rmul__ = __truediv__ = __rtruediv__ = _na
    __lt__ = __gt__ = __le__ = __ge__ = __bool__ = __contains__ = __neg__ = __abs__ = __round__ = __call__ = _na

    def __getattr__(self, name):
        if name.startswith("__"):
            raise AttributeError(name)
        raise D.NotAvailable(self.__dict__.get("what", "?"))

    def __repr__(self):
        return f"<not in this run: {self.what}>"


def _fallback(what, e):
    FALLBACKS.append((what, type(e).__name__, str(e)))
    plt.close("all")


def safe(fn, what, n=None):
    """fn(), or Missing(what) (n Missing values) when the run does not hold what it needs."""
    try:
        return fn()
    except CATCH as e:
        _fallback(what, e)
        return Missing(what) if n is None else tuple(Missing(what) for _ in range(n))


def block(what, fn):
    """The Markdown of fn(), or the one-line note when the run does not hold what it needs."""
    try:
        return fn().strip("\n")
    except CATCH as e:
        _fallback(what, e)
        return D.NOT_IN_RUN.format(what=what)


def assemble(parts):
    """A page from its parts: strings as written, (what, fn) blocks through block()."""
    out = []
    for p in parts:
        out.append(block(*p) if isinstance(p, tuple) else p.strip("\n"))
    return "\n\n".join(out)


def table_errors(text):
    """Markdown tables whose rows do not have as many unescaped | separators as their header row:
    [(line number, found, expected)]. A bare | inside a cell splits it on GitHub."""
    out, expected, fence = [], None, False
    for i, line in enumerate(text.splitlines(), 1):
        if line.lstrip().startswith("```"):
            fence = not fence
        if fence or not line.lstrip().startswith("|"):
            expected = None
            continue
        n = len(re.findall(r"(?<!\\)\|", line.replace("`|`", "")))
        if expected is None:
            expected = n
        elif n != expected:
            out.append((i, n, expected))
    return out


TABLE_PROBLEMS = []
WRITTEN = []


def write(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    text = stats.unsigned_zero(text.rstrip() + "\n")
    if path.suffix == ".md":
        text = report.define_unig(report.define_robust(text))
        bad = table_errors(text)
        if bad:
            TABLE_PROBLEMS.append(f"{path.name}: table rows with a wrong cell count (line, separators, expected): "
                                  f"{bad}")
    path.write_text(text, encoding="utf-8")
    WRITTEN.append(path)


def fig(src_dir, path, alt, num=None):
    """The image with its assertion title above it (as a journal prints it; no title inside the PNG); NotAvailable
    when the figure was not drawn."""
    path = Path(path)
    if not path.is_file():
        raise D.NotAvailable(f"figure {path.name}")
    t = S.TITLES.get(path.resolve())
    img = f"![{alt}]({os.path.relpath(path, src_dir)})"
    if num is None and not t:
        return img
    head = f"Figure {num}." if num is not None else ""
    return f"**{head}{' ' + t if t and head else t or ''}**\n\n{img}"


def draw(what, fn, n=None):
    """Draw a figure; Missing when the run does not hold its data (no file is written)."""
    return safe(fn, f"figure: {what}", n)


# -------------------------------------------------------------------------------------------------- links
def app_dir(app=""):
    return OUT["root"] / app if app else OUT["root"]


def link(src_dir, target):
    """Relative link from a page's folder to a path under public/."""
    return os.path.relpath(PUBLIC / target, src_dir).replace(os.sep, "/")


def code(src_dir, name, folder):
    py = link(src_dir, f"python/src/oset/{folder}/{name}.py")
    ml = link(src_dir, f"matlab/tools/{folder}/{name}.m")
    return f"[`{name}`]({py}) ([MATLAB]({ml}))"


def real_report(src_dir, bench):
    """The report of benchmark '<app>/<bench>' written with the pages (under the same root)."""
    return os.path.relpath(app_dir() / bench / "results" / "LATEST" / "report.md", src_dir).replace(os.sep, "/")


def meta(bench):
    app, b = bench.split("/")
    return D.metadata(app, b)


def dbver(bench, key):
    return meta(bench)["databases"][key]["version"]


# ------------------------------------------------------------------------------------------------ wording
def f1(v, d=1, sign=False):
    return FF.f1(D.num(v), d, sign)


def ci(r, a, lo, hi, d=1, sign=False, scale=1.0):
    g = lambda k: scale * D.num(r[k])
    return f"{f1(g(a), d, sign)} [{f1(g(lo), d, sign)}, {f1(g(hi), d, sign)}]"


def diff_words(d, lo, hi, unit="ms", dec=1):
    """A paired difference (method − comparison method) as it is reported. Where the 95 % CI excludes 0 the size
    of the reduction or increase is given with the interval of that size, both endpoints positive and in
    increasing order: 'lower by 7.5 ms (95 % CI 6.1 to 8.9 ms)' for a difference of −7.5 [−8.9, −6.1], or
    'higher by ...'. Otherwise the signed difference with its signed interval: 'no difference detected (Δ = +0.7 ms,
    95 % CI -3.2 to +6.5 ms)'. One convention with ``stats.verdict``. No minimum effect size; the reader judges
    relevance."""
    if not D.finite(D.num(d), D.num(lo), D.num(hi)):
        return "no paired value"
    d, lo, hi = D.num(d), D.num(lo), D.num(hi)
    if hi < 0:
        return f"lower by {abs(d):.{dec}f} {unit} (95 % CI {abs(hi):.{dec}f} to {abs(lo):.{dec}f} {unit})"
    if lo > 0:
        return f"higher by {d:.{dec}f} {unit} (95 % CI {lo:.{dec}f} to {hi:.{dec}f} {unit})"
    return f"no difference detected (Δ = {d:+.{dec}f} {unit}, 95 % CI {lo:+.{dec}f} to {hi:+.{dec}f} {unit})"


def named(name, words):
    """'RMS lower by …' or 'RMS: no difference detected (…)'."""
    return f"{name} {words}" if words.startswith(("lower", "higher")) else f"{name}: {words}"


def dr(r, unit="ms"):
    """The paired RMS difference of a scores row against its reference row (its reference_row column; FF.vs gives a
    row against a named one)."""
    return named("RMS", diff_words(r['d_rms_vs_default'], r['d_rms_low'], r['d_rms_high'], unit))


def dsd(r, unit="ms"):
    return named("SD", diff_words(r['d_sd'], r['d_sd_low'], r['d_sd_high'], unit))


def drb(r, unit="ms"):
    return named("abs. robust bias", diff_words(r['d_rbias'], r['d_rbias_low'], r['d_rbias_high'], unit))


def msd(r):
    if not D.finite(D.num(r["err_mean"])):
        raise D.NotAvailable("a mean error")
    return f"{f1(r['err_mean'], 1, True)} ± {f1(r['err_sd'])} ms"


def shift(r, ref):
    """The bias shift of a method from the reference row, with the paired interval of the absolute robust bias."""
    return f"mean error {f1(ref['err_mean'], 1, True)} → {f1(r['err_mean'], 1, True)} ms; paired {drb(r)}"


def pdiff(r, unit="ms"):
    return f"paired {drb(r, unit)}; {dsd(r, unit)}"


def sd_verdict(r, unit="ms"):
    return f"paired {dsd(r, unit)}"


def per_hour(k):
    s = PER_HOUR[k]
    return f"{s:.0f} s" if s < 120 else f"{s / 60:.0f} min"


def claims_table(rows):
    """'What the claims rest on': [(claim, database, records, beats, data use)], a row the run lacks left out."""
    out = ["| Claim | Database | Records | Beats or values | Data use |", "|---|---|---|---|---|"]
    for row in rows:
        try:
            a, b, c, d, e = row()
            out.append(f"| {a} | {b} | {c} | {d} | {e} |")
        except CATCH as ex:
            _fallback("a claims row", ex)
    if len(out) == 2:
        raise D.NotAvailable("the claims table")
    return "\n".join(out)


# ---------------------------------------------------------------------------------------------- the numbers
SEEN = "validation (seen)"
XFIT = "cross-fitted validation (seen)"
UNSEEN = "validation, not used for calibration"
DESC = "descriptive, no recommendation"
NOT_CMP = "not compared with OSET wavedet or ecg-kit wavedet"


def wavedet_extra():
    """The optional extra that ships OSET wavedet (python/pyproject.toml)."""
    txt = (PUBLIC / "python" / "pyproject.toml").read_text(encoding="utf-8")
    return "oset[wavedet]" if "\nwavedet = [" in txt else "an optional extra"


WD_EXTRA = wavedet_extra()
WD_SHIPS = f"the reimplementation ships in the optional extra {WD_EXTRA} (its terms: third_party/wavedet)"
TUNED = ("> [!IMPORTANT]\n"
         "> **Tuned on these records.** OSET's methods were tuned and selected on LUDB, QTDB, EDB, MIT-BIH DS1 and "
         "PTB-XL records of the legacy lists; the external methods were not tuned on any of them. Performance "
         "estimates for OSET on those records may therefore be optimistic. In cross-fitting, each held-out fold is "
         "excluded from the calibration that scores it; this cannot undo earlier use of the records in method "
         "development. The locked test (PTB-XL fold 10) is a separate analysis, scored once.\n")


def nrec(db):
    return FF.nrec_of(db)


def nbeats(db, p="qrs_onset"):
    return int(SC[db][(FF.REF, p)]["reference_points"])


def nst_rpeaks(snr):
    for r in D.nstdb_fp():
        if r["part"] == "r_peaks" and r["method"] == "per_beat_median" and r["condition"] == snr:
            return r
    raise D.NotAvailable(f"noise stress test, R peaks at {snr} dB")


def qrs_nst(det, snr):
    for r in D.qrs_scores("nstdb"):
        if r["detector"] == det and r["snr"] == snr:
            return {k: D.num(v) for k, v in r.items() if k not in ("detector", "snr")}
    raise D.NotAvailable(f"R-peak noise stress test, {det} at {snr}")


#: the page-wide numbers of the bound run (bind_numbers); Missing until bound
CF = Missing("CF")
DS1 = Missing("DS1")
EK_LABEL = Missing("EK_LABEL")
FOLDS = Missing("FOLDS")
FSHZ = Missing("FSHZ")
HOUR_FACTOR = Missing("HOUR_FACTOR")
L = Missing("L")
L0 = Missing("L0")
LUDB_TUNE = Missing("LUDB_TUNE")
LUQ = Missing("LUQ")
MEAS = Missing("MEAS")
NBEAT = Missing("NBEAT")
NK = Missing("NK")
NK_LABEL = Missing("NK_LABEL")
NREC = Missing("NREC")
NST_NOISY = Missing("NST_NOISY")
NST_SNR = Missing("NST_SNR")
NST_SRC = Missing("NST_SRC")
N_E2E = Missing("N_E2E")
N_HELDOUT = Missing("N_HELDOUT")
N_TIMING = Missing("N_TIMING")
N_TUNE = Missing("N_TUNE")
P0 = Missing("P0")
PACED = Missing("PACED")
PER_HOUR = Missing("PER_HOUR")
PROTO = Missing("PROTO")
PX = Missing("PX")
QT_ = Missing("QT_")
RED_HI = Missing("RED_HI")
RED_LO = Missing("RED_LO")
RHO12_HI = Missing("RHO12_HI")
RHO12_LO = Missing("RHO12_LO")
RHO_HI = Missing("RHO_HI")
RHO_LO = Missing("RHO_LO")
SC = Missing("SC")
SPLIT = Missing("SPLIT")
STR = Missing("STR")
TIME = Missing("TIME")
UG = Missing("UG")
FOLD = Missing("FOLD")              # {"ptbxl" | "unig": "fold 9" or "fold 10 (test)"}: the PTB-XL list the run scored
LIST_WORDS = Missing("LIST_WORDS")  # {"ptbxl" | "unig" | "meas": "validation records" or "test records"}
UNSEEN_OF = Missing("UNSEEN_OF")    # {"ptbxl" | "unig" | "meas": the data-use label of that list}


def bind_numbers():
    """The page-wide numbers of the bound run; each one the run lacks is Missing."""
    g = globals()
    g["SC"] = FF.SCORES
    # The PTB-XL list of the run (its scenario parameters): every label of the pages follows it.
    lists = {db: D.scored_list_of(db) for db in ("ptbxl", "unig")}
    lists["meas"] = D.bench_list(D.APP_MS, "ptbxl_12sl")
    g["FOLD"] = {db: D.PTBXL_FOLD[v] for db, v in lists.items()}
    g["LIST_WORDS"] = {db: f"{v} records" for db, v in lists.items()}
    unseen = lambda v: ("validation, not used for calibration" if v == "validation" else
                        "test (pre-registered), not used for calibration")
    g["UNSEEN"] = unseen(lists["ptbxl"])
    g["UNSEEN_OF"] = {db: unseen(v) for db, v in lists.items()}
    for db, v in ((k, v) for k, v in lists.items() if k != "meas"):
        D.FP_DB[db]["label"] = f"PTB-XL {v}"
        D.FP_DB[db]["use"] = f"{v} (records not used for calibration)"
    g["L"], g["CF"], g["QT_"], g["PX"], g["UG"] = (SC[k] for k in ("ludb", "crossfit", "qtdb", "ptbxl", "unig"))
    g["PROTO"] = D.json_file("config/protocol.json")
    g["HOUR_FACTOR"] = 3600 / PROTO["window_s"]
    g["TIME"] = safe(D.timing, "the timing benchmark")
    g["PER_HOUR"] = safe(lambda: {k: HOUR_FACTOR * v["median_s"] for k, v in TIME.items()}, "the timing benchmark")
    g["N_TIMING"] = safe(lambda: int(next(iter(TIME.values()))["records"]), "the timing benchmark")
    g["SPLIT"] = D.json_file("config/splits/ptbxl_patient_v2.json")
    g["LUDB_TUNE"] = len(D.json_file("config/splits/ludb.json")["lists"]["tune"])
    g["N_TUNE"] = len(D.json_file("config/sources/ptbxl_tune_ids.json"))
    g["N_HELDOUT"] = len(D.json_file("config/sources/ptbxl_heldout_ids.json"))
    g["N_E2E"] = len(D.json_file("config/sources/ptbxl_e2e_ids.json")["ecg_ids"])
    g["FOLDS"] = D.json_file("config/splits/ludb_crossfit.json")["folds"]
    mlab = D.json_file("config/methods.json")
    labels = {m["key"]: m["label"] for grp in mlab.values() if isinstance(grp, list) for m in grp
              if isinstance(m, dict) and "key" in m}
    g["EK_LABEL"] = labels.get("ecgkit_wavedet", "ecg-kit wavedet")
    g["NK_LABEL"] = labels.get("neurokit_dwt", "NeuroKit2").rsplit(",", 1)[0]
    g["NREC"] = {db: safe(lambda db=db: nrec(db), f"{D.FP_DB[db]['label']} records")
                 for db in ("ludb", "crossfit", "qtdb", "ptbxl", "unig")}
    g["NBEAT"] = {db: safe(lambda db=db: nbeats(db), f"{D.FP_DB[db]['label']} beats")
                  for db in ("ludb", "crossfit", "qtdb")}
    nst = D.json_file("config/splits/nstdb.json")["lists"]["validation"]
    g["NST_NOISY"] = len(nst)                       # noisy records (record x SNR)
    g["NST_SRC"] = len({r[:3] for r in nst})        # MIT-BIH source records
    g["NST_SNR"] = len({r[3:] for r in nst})        # SNR levels
    g["DS1"] = safe(lambda: FO.qrs_rows("ds1"), "MIT-BIH DS1")
    g["PACED"] = safe(lambda: FO.qrs_rows("paced"), "the MIT-BIH paced records")
    g["LUQ"] = safe(lambda: FO.qrs_rows("ludb"), "R-peak detection on LUDB")
    g["MEAS"] = safe(FO.meas_rows, "the 12-lead measurements")
    g["STR"] = safe(lambda: FO.st_rows("base"), "the ST level")
    g["P0"] = safe(lambda: qrs_nst("pipeline", "0"), "R-peak noise stress test")
    g["L0"] = safe(lambda: qrs_nst("likelihood", "0"), "R-peak noise stress test")
    g["RHO_LO"], g["RHO_HI"], g["RED_LO"], g["RED_HI"] = safe(FF.calibration_summary, "the calibrations", 4)
    g["RHO12_LO"], g["RHO12_HI"], _, _ = safe(lambda: FF.calibration_summary(("12sl",)), "the 12SL calibration", 4)
    # a test run reads the variant recorded in PROTOCOL.md (no choice on the test scores); a validation run the rule
    g["NK"] = (recorded_nk2_variant(required=True) if D.scored_list_of("ptbxl") == "test"
               else safe(lambda: nk2_choice()[0], "the NeuroKit2 variants on PTB-XL"))
    g["FSHZ"] = database_rates()


def na(what):
    """Raise NotAvailable (in an expression)."""
    raise D.NotAvailable(what)


def need(x):
    """x, or NotAvailable when it is Missing."""
    return na(x.what) if isinstance(x, Missing) else x


def database_rates():
    """{database: sampling rate (Hz)} from the run's record context (records.csv)."""
    out = {}
    for (db, _), r in D.records().items():
        v = D.num(r.get("fs_Hz", math.nan))
        if D.finite(v):
            out.setdefault(db, v)
    return D.Rows(out, what="sampling rate of")


def nk(default=None):
    return NK if not isinstance(NK, Missing) else default


def nst_max_stable(snr="0 dB", p="qrs_onset"):
    """The delineator that keeps most of its clean points at this SNR: (share %, method)."""
    v = [(100 * D.num(r["se_cse"]), r["method"]) for r in D.nstdb_fp()
         if r["part"] == snr and r["point"] == p and D.finite(D.num(r["se_cse"]))]
    return max(v)


def tied_fastest(db, p, candidates):
    """Among the candidates tied with the reference row (paired RMS interval includes 0), plus the reference row,
    the fastest one that needs no optional dependency; returns (method, tied list)."""
    rows = SC[db]
    tied = [FF.REF] + [k for k in candidates if (k, p) in rows and D.finite(rows[(k, p)].get("d_rms_low", math.nan))
                       and rows[(k, p)]["d_rms_low"] <= 0 <= rows[(k, p)]["d_rms_high"]]
    nodep = [k for k in tied if k in PER_HOUR and k not in ("wavedet", "bayes")]
    return min(nodep, key=lambda k: PER_HOUR[k]), tied


def st_tied_fastest():
    rows = STR
    keymap = {"pbm_st_edb": "per_beat_median", "avg_st_edb": "average", "wd_st_edb": "wavedet",
              "lsim_st_edb": "lsim"}
    tied = ["pbm_st_edb"] + [k for k in keymap if k != "pbm_st_edb" and k in rows
                             and D.finite(D.num(rows[k]["d_rms_low"]))
                             and D.num(rows[k]["d_rms_low"]) <= 0 <= D.num(rows[k]["d_rms_high"])]
    nodep = [k for k in tied if keymap[k] not in ("wavedet", "bayes")]
    best = min(nodep, key=lambda k: PER_HOUR[keymap[k]])
    return best, keymap[best], tied


NK_IVS = ["QRSdur", "QT", "PR", "Pdur"]


def nk2_choice():
    """The pre-registered NeuroKit2 variant: found rate within FOUND_MARGIN_PP of the reference row on every 12SL
    interval, then the smallest mean SD ratio; else the highest minimum found rate."""
    ivs = [p for p in NK_IVS if (FF.REF, p) in PX]
    out = []
    for k in ("neurokit_dwt", "neurokit_cwt", "neurokit_peak"):
        fr = [FF.found(PX[(k, p)]) if (k, p) in PX else 0.0 for p in ivs]
        ref = [FF.found(PX[(FF.REF, p)]) for p in ivs]
        ok = all(D.finite(a) and abs(a - b) <= FOUND_MARGIN_PP for a, b in zip(fr, ref))
        sdr = [PX[(k, p)]["err_sd"] / PX[(FF.REF, p)]["err_sd"] for p in ivs
               if (k, p) in PX and D.finite(PX[(k, p)]["err_sd"])]
        fr = [a if D.finite(a) else 0.0 for a in fr]
        worst = ivs[fr.index(min(fr))] if fr and max(fr) > 0 else None
        out.append((k, ok, min(fr) if fr else 0.0, sum(sdr) / len(sdr) if sdr and len(sdr) == len(ivs) else math.nan,
                    worst))
    if not ivs or not any((k, p) in PX for k, *_ in out for p in ivs):
        raise D.NotAvailable("the NeuroKit2 variants on PTB-XL")
    q = [x for x in out if x[1] and D.finite(x[3])]
    sd_only = min((x for x in out if D.finite(x[3])), key=lambda x: x[3])[0]
    out = [x[:4] + (x[4], sd_only) for x in out]
    if q:
        return min(q, key=lambda x: x[3])[0], "rule", out, ivs
    return max(out, key=lambda x: x[2])[0], "fallback", out, ivs


class NK2VariantPending(SystemExit):
    """The build of a test run stops here: PROTOCOL.md does not record the NeuroKit2 variant yet."""


#: the pre-registered protocol, whose 'Chosen variant' line names the NeuroKit2 variant of the locked test
PROTOCOL_MD = BENCH / "PROTOCOL.md"
NK_KEYS = ("neurokit_dwt", "neurokit_cwt", "neurokit_peak")


def recorded_nk2_variant(required=False, text=None):
    """The NeuroKit2 variant recorded on PROTOCOL.md's 'Chosen variant' line (a method key of NK_KEYS), or None
    while the line says pending (or is absent); with required, NK2VariantPending instead of None. The line names
    the key, in backticks or not; a line that names no key, or more than one, is an error, never a guess."""
    text = PROTOCOL_MD.read_text(encoding="utf-8") if text is None else text
    m = re.search(r"^\s*-?\s*\**Chosen variant\**\s*:\**\s*(.*)$", text, flags=re.MULTILINE | re.IGNORECASE)
    line = m.group(1).strip() if m else ""
    found = sorted({k for k in NK_KEYS if re.search(rf"\b{k}\b", line)})
    if len(found) == 1:
        return found[0]
    if found or (line and "pending" not in line.lower()):
        raise ValueError(f"PROTOCOL.md, Chosen variant: '{line}' names {len(found)} NeuroKit2 variants; "
                         f"it must name exactly one of {', '.join(NK_KEYS)}")
    if required:
        raise NK2VariantPending(
            "this run scored the locked PTB-XL test list, but PROTOCOL.md does not record the NeuroKit2 variant "
            f"yet (Chosen variant: '{line or 'absent'}'). The variant is chosen on the validation run before the "
            "test and recorded there (with the sha256 of its scores.csv); the pages of a test run never choose it "
            "from the test scores.")
    return None


def data_section(app):
    """The section every page opens with: training, validation and the unseen test set of the databases of `app`
    (benchmarks.common.splits; every database for None)."""
    dbs = splits.spec()["applications"][app] if app else None
    return ["## Data: training, validation and unseen test", splits.markdown(dbs)]


def disjoint_statement():
    """The legacy PTB-XL lists are patient-disjoint from folds 9 and 10 (read from the split file)."""
    c = SPLIT["counts"]
    return (f"The legacy PTB-XL lists of ecg-diagnosis ({N_TUNE} tuning, {N_HELDOUT} held-out and {N_E2E} end-to-end "
            f"records) are **patient-disjoint** from folds 9 and 10: the split by patient v2 leaves out every record "
            f"whose patient has a record in any used list ({SPLIT['excluded_patients']} patients; "
            f"`config/splits/ptbxl_patient_v2.json`). Fold 9 keeps {c['validation']['records']} records of "
            f"{c['validation']['patients']} patients, fold 10 {c['test']['records']} of {c['test']['patients']}.")


# --------------------------------------------------------------------------------------------- decision rows
def decision_rows(src_dir):
    """{group: [fn -> (situation, reference, method, evidence, data use, caveat, note or '')]}; every number read
    from the run; a row without a paired test is labeled descriptive; a row the run cannot fill is left out."""
    rep = lambda b: real_report(src_dir, b)
    cf = lambda p: CF[("bayes_cardiologists_crossfit", p)]
    cb = lambda p: CF[(FF.REF, p)]
    g = lambda r, k: D.num(r[k])
    d1 = lambda: f"MIT-BIH DS1, {int(DS1['pipeline']['records'])} records"

    def fc_rec(p):
        return (f"OSET fusion (human annotations, cross-fitted): {D.FP_NAME[p]} {dr(cf(p))} against OSET per-beat "
                f"median, same records; {NOT_CMP}")

    def qtdb_row():
        two, tied2 = tied_fastest("qtdb", "QT", ["average", "lsim", "wavedet", "bayes", "ecgkit_wavedet"])
        close2 = min((k for k in tied2 if k != FF.REF), key=lambda k: QT_[(k, "QT")]["err_rms"], default=None)
        avq = QT_.get(("average", "QT"))
        return ("Two-lead records (G)", "one human annotator (q1c)", f"{M[two].short} (fastest eligible method)",
                (f"QT {msd(QT_[(two, 'QT')])}; paired ΔRMS interval includes 0 for: {', '.join(M[k].short for k in tied2)}"
                 + (f"; closest of them, {M[close2].short}: {pdiff(QT_[(close2, 'QT')])}" if close2 else "")),
                (f"[QTDB]({rep('ecg-fiducial-points/qtdb')}), {SEEN}, {int(QT_[(two, 'QT')]['err_records'])} records "
                 "with a QT"), "direction unresolved",
                ("Among the methods whose paired interval includes 0 and that need no optional dependency, "
                 f"{M[two].short} was the fastest in this run."
                 + (f" OSET average beat is not among them ({dr(avq)})." if avq and "average" not in tied2 else "")
                 + f" {FF.qtdb_fusion_note()}"))

    def ds1_row():
        p_ = DS1["pipeline"]
        worst = max((100 * r["d_se_high"] for k, r in DS1.items() if k != "pipeline" and D.finite(r["d_se_high"])),
                    default=math.nan)
        pa = PACED["pipeline"]
        return ("Beat detection, 2-lead ambulatory", "beat labels", "OSET 12-lead pipeline",
                (f"Se {ci(p_, 'se', 'se_low', 'se_high', 2, scale=100)} %; every other detector's Se is lower, paired "
                 f"CI below 0 (largest upper bound {worst:+.2f} points)") if D.finite(worst) and worst < 0 else
                (f"Se {ci(p_, 'se', 'se_low', 'se_high', 2, scale=100)} %; "
                 + (f"paired Se against the other detectors: largest upper bound {worst:+.2f} points"
                    if D.finite(worst) else "no paired Se against another detector in this run")),
                f"[{d1()}]({rep('ecg-r-peak-detection/mitdb')}), {SEEN}", "paced records (open point)",
                (f"On the {int(pa['records'])} paced records the pipeline's R peak lies "
                 f"{f1(pa['r_robust_bias'], 1, True)} [{f1(pa['r_robust_bias_low'], 1, True)}, "
                 f"{f1(pa['r_robust_bias_high'], 1, True)}] ms from the reference R (robust bias)."))

    def ludb_rp_row():
        lt_ = [k for k, r in LUQ.items() if r["se"] == 1 and r["ppv"] == 1]
        # the OSET detectors only (not Pan-Tompkins, not the NeuroKit2 detectors of an addition)
        dlo = lambda r: r.get("d_se_low", math.nan)
        tie = all(k == "likelihood" or not D.finite(dlo(r)) or dlo(r) <= 0 <= r.get("d_se_high", math.nan)
                  for k, r in LUQ.items() if not k.startswith(("modified", "neurokit")))
        return ("Beat detection, resting 12-lead", "human QRS annotations",
                "no OSET detector singled out" if tie else "see the R-peak page",
                ((f"{', '.join(S.QRS[k].short for k in lt_)}: Se 100 %, PPV 100 %; " if lt_ else "")
                 + ("paired Se: the CI includes 0 for every OSET detector, so the direction is unresolved" if tie else
                    "paired Se: see Table 1 of the R-peak page")),
                f"[LUDB]({rep('ecg-r-peak-detection/ludb')}), {SEEN}, {int(LUQ['likelihood']['records'])} records",
                "direction unresolved" if tie else "–", "")

    def noise_row():
        r0 = nst_rpeaks("0")
        mx, mxk = nst_max_stable()
        return ("Beat detection, noisy recordings", "beat labels", DESC,
                f"PPV at 0 dB: OSET likelihood ENV {100 * L0['ppv']:.1f} %, OSET 12-lead pipeline {100 * P0['ppv']:.1f} %",
                f"[noise stress test]({rep('ecg-r-peak-detection/nstdb')}), {SEEN}",
                f"{NST_SRC} source records, one noise type",
                (f"The bootstrap resamples the (record, segment) units of {NST_NOISY} noisy records built from "
                 f"{NST_SRC} MIT-BIH records, so its intervals are not a paired test across subjects. At 0 dB the "
                 f"shared OSET R peaks keep Se {100 * D.num(r0['det_se']):.1f} %; the delineator with the highest share "
                 f"({M[mxk].short}) keeps {mx:.1f} % of its clean QRS onsets within the CSE tolerance."))

    def st_row():
        stk, _stm, sttied = st_tied_fastest()
        st, sta = STR["pbm_st_edb"], STR[stk]
        return ("ST deviation", "EDB human ST annotations", f"{S.ST[stk].short} (fastest eligible method)",
                (f"SD {ci(st, 'err_sd', 'ci_sd_low', 'ci_sd_high')} µV (OSET per-beat median); {S.ST[stk].short}: "
                 f"{named('RMS', diff_words(sta['d_rms'], sta['d_rms_low'], sta['d_rms_high'], 'µV'))} against OSET "
                 f"per-beat median; {pdiff(sta, 'µV')}"),
                f"[EDB]({rep('ecg-st-level/edb')}), {SEEN}, {int(D.num(st['err_records']))} records",
                "the reading moves the SD more",
                (f"The paired ΔRMS interval includes 0 for: {', '.join(S.ST[k].short for k in sttied)}. Among those "
                 f"without an optional dependency, {S.ST[stk].short} was the fastest in this run. The reference is read in {PROTO['st_level']['reference_step_uv']:g} µV steps."))

    def meas_row():
        qtm, qte = MEAS[("QT_Int_Global", "oset_default")], MEAS[("QT_Int_Global", "ecgdeli")]
        return ("The numbers a report prints", "GE 12SL", "OSET default (ECGDeli as the comparator)",
                (f"QT: {g(qtm, 'err_mean'):+.1f} ± {g(qtm, 'err_sd'):.1f} ms against ECGDeli {g(qte, 'err_mean'):+.1f}"
                 f" ± {g(qte, 'err_sd'):.1f} ms (SD over records); ECGDeli − OSET, paired: {pdiff(qte)}"),
                (f"[PTB-XL {FOLD['meas']}]({rep('ecg-12lead-measurements/ptbxl_12sl')}), {UNSEEN_OF['meas']}, "
                 f"{int(g(qte, 'common_keys'))} common records"), "concordance, not accuracy",
                f"Compared on the {len(FO.common_entries())} entries both give; the other entries have no ECGDeli value.")

    def unig_row():
        (uq, ag), ur = FF.vs_any("unig", "bayes_unig", "QT"), UG[(FF.REF, "QT")]
        ug = FF.UNIG_VS_12SL["QT"]
        return ("Intervals, 12 leads (G)", "Uni-G (G)", "OSET fusion (Uni-G), calibrated to Uni-G (benchmark-only)",
                f"QT {shift(uq, ur)}; {sd_verdict(uq)}",
                f"[PTB-XL {FOLD['unig']}]({rep('ecg-fiducial-points/ptbxl_unig')}), {UNSEEN}, {int(uq['err_records'])} records",
                "concordance, not accuracy",
                (f"QT {dr(uq)} against {FF.short(ag)}, same records. Uni-G − 12SL on the same records, QT: "
                 f"{ug[1]:+.1f} ± {ug[2]:.1f} ms. The Uni-G calibration is fitted on the PTB-XL v2 training pool and "
                 "is not distributed with OSET."))

    def unig_12sl_row():
        uq, ag = FF.vs_any("unig", "bayes", "QT")
        ur = UG[(ag, "QT")]  # the arrow starts at the row the paired difference is taken against
        return ("Intervals, 12 leads (G)", "Uni-G (G)", "OSET fusion (12SL), the default",
                f"QT {shift(uq, ur)}; {sd_verdict(uq)}",
                f"[PTB-XL {FOLD['unig']}]({rep('ecg-fiducial-points/ptbxl_unig')}), {UNSEEN}, {int(uq['err_records'])} records",
                "calibrated to another program", f"QT {dr(uq)} against {FF.short(ag)}, same records.")

    return {
        "cardiologists": [
            lambda: ("QRS and T boundaries, 12 leads", "human annotations (X)", fc_rec("QT"),
                     f"QT {shift(cf('QT'), cb('QT'))}; {sd_verdict(cf('QT'))}",
                     f"[LUDB]({rep('ecg-fiducial-points/ludb_crossfit')}), {XFIT}, {NREC['crossfit']} records",
                     "LUDB only",
                     (f"QRS onset: {sd_verdict(cf('qrs_onset'))}; QRS end: {sd_verdict(cf('qrs_offset'))}. "
                      "Compared with OSET per-beat median on the same records; the fusion against each other method "
                      "is in [the full method comparison](LEADERBOARD.md#the-fusion-against-each-method).")),
            lambda: ("P boundaries, 12 leads", "human annotations (X)", fc_rec("p_onset"),
                     f"P onset {shift(cf('p_onset'), cb('p_onset'))}; {sd_verdict(cf('p_onset'))}",
                     f"[LUDB]({rep('ecg-fiducial-points/ludb_crossfit')}), {XFIT}, {NREC['crossfit']} records",
                     "no P wave in AF or flutter",
                     f"P duration: {sd_verdict(cf('Pdur'))}. Non-conducted P waves are missed by construction."),
            qtdb_row, ds1_row, ludb_rp_row, noise_row, st_row,
        ],
        "12sl": [
            lambda: ("Intervals, 12 leads (G)", "GE 12SL (G)", "OSET fusion (12SL), the default",
                     (f"QT {shift(FF.vs('ptbxl', 'bayes', 'QT'), PX[(FF.REF, 'QT')])}; "
                      f"{sd_verdict(FF.vs('ptbxl', 'bayes', 'QT'))}"),
                     f"[PTB-XL {FOLD['ptbxl']}]({rep('ecg-fiducial-points/ptbxl_12sl')}), {UNSEEN}, {NREC['ptbxl']} records",
                     "concordance, not accuracy",
                     (f"QT {dr(FF.vs('ptbxl', 'bayes', 'QT'))} against OSET per-beat median, same records."
                      + (f" Against the LUDB human annotations its QT mean error is "
                         f"{f1(L[('bayes', 'QT')]['err_mean'], 1, True)} ms, a difference of convention: for that "
                         "reference the human-annotation calibration applies." if ("bayes", "QT") in L else ""))),
            meas_row,
        ],
        "unig": [unig_row, unig_12sl_row],
        "practical": [
            lambda: ("Speed, long records", "–", f"{DESC}: OSET average beat is the fastest",
                     f"{per_hour('average')} per hour; OSET LSIM {per_hour('lsim')}, OSET fusion {per_hour('bayes')}",
                     f"[timing]({rep('ecg-fiducial-points/timing')}), {N_TIMING} PTB-XL records", "one machine",
                     (f"Extrapolated from {PROTO['window_s']:g} s records. Beyond 60 s the R peaks come from "
                      "peak_det_likelihood_long_recs, which no benchmark scores.")),
            lambda: ("MATLAB or Python", "–", f"{DESC}: either", "every OSET method exists in both", "–",
                     "the benchmarks ran Python",
                     (f"The MATLAB twins are checked against Python reference outputs "
                      f"([test_python_reference.m]({link(src_dir, 'matlab/tests/unit/test_python_reference.m')})).")),
            lambda: ("No annotated data to train on", "–", f"{DESC}: any OSET method",
                     ("per-beat median, average beat, wavedet and LSIM are untrained; the fusion calibrations ship "
                     "with OSET"), "–", f"calibrations fitted at {D.calibration('12sl')['fs_hz']:g} Hz, 12 leads", ""),
            lambda: ("Single lead or wearable", "–", DESC, "no benchmark", "–", "–",
                     "With fewer leads the fusion drops the components that need several leads."),
        ],
    }


GROUP_TITLE = {"cardiologists": "Against human annotations", "12sl": "Against GE 12SL", "unig": "Against Uni-G",
               "practical": "Practical"}


def decision(src_dir, select):
    """The decision tables: select = [(group, [row indexes] or None)]; numbered notes after each table; a row the
    run cannot fill is left out (and said so under the table)."""
    rows = decision_rows(src_dir)
    out, n = [], 0
    for group, keep in select:
        fns = rows[group] if keep is None else [rows[group][i] for i in keep]
        filled, missing = [], 0
        for fn in fns:
            try:
                filled.append(fn())
            except CATCH as e:
                _fallback(f"a decision row ({GROUP_TITLE[group]})", e)
                missing += 1
        out.append(f"**{GROUP_TITLE[group]}**\n")
        if not filled:
            out += [D.NOT_IN_RUN.format(what=GROUP_TITLE[group].lower()), ""]
            continue
        notes = []
        out.append("| Situation | Reference | Method | Measured result (paired 95 % CI) | Data use | Caveat |")
        out.append("|---|---|---|---|---|---|")
        for sit, ref, rec, ev, use, cav, note in filled:
            if note:
                n += 1
                notes.append(f"{n}. {note}")
                cav = f"{cav} [{n}]"
            out.append(f"| {sit} | {ref} | {rec} | {ev} | {use} | {cav} |")
        out.append("")
        if missing:
            out += [f"*{missing} row{'s' if missing > 1 else ''} of this table: not available in this run.*", ""]
        if notes:
            out += notes + [""]
    return "\n".join(out)


def decision_rule():
    fs = FSHZ.get("ludb")
    return ("Each paired comparison uses the observations available for both methods. Δ is the method's score "
            "minus the score of the comparison method (the reference row of the table), with its 95 % CI. Where "
            "the CI excludes 0 the text gives the size of the change and the interval of that size, *lower by 7.5 ms "
            "(95 % CI 6.1 to 8.9 ms)* for Δ = -7.5 ms; otherwise it gives the signed difference, *no difference "
            "detected (Δ = +0.7 ms, 95 % CI -3.2 to +6.5 ms)*: an interval that includes 0 leaves the direction "
            "unresolved and does not show that the methods are equivalent. The rule sets no minimum effect size "
            "for practical importance: the reader judges relevance. Where the intervals include 0 the row lists "
            "those methods and states how one was selected (the fastest in this run without an optional "
            f"dependency); a row without a paired comparison is *{DESC}*. The robust bias moves in whole samples"
            + (f" ({1000 / fs:g} ms at {fs:g} Hz on LUDB)" if fs else "") + ", which is why its CI can touch the "
            "estimate.")


#: the sentence every page that marks differences carries (HOW-TO-READ.md states it once more in full)
MULTIPLICITY = ("The intervals are not adjusted for the number of comparisons: each is a 95 % interval for its own "
                "difference, so among many comparisons a few marked differences are expected by chance (about one "
                "in twenty of the comparisons with no true difference).")
BOLD_RULE = ("**Bold** indicates that the entire 95 % CI of the paired difference against the reference row favors "
             "the method: a lower error, or a higher sensitivity or positive predictive value. One rule for every "
             f"statistic (ΔRMS, ΔSD, Δ|robust bias|, Δrobust SD, ΔSe). {MULTIPLICITY}")
GRADES = ("**Evidence grades.** **A**: a paired 95 % CI on the same records supports the row. **B**: validation "
          "numbers only (no paired CI supports the choice, e.g. the fastest of several methods whose intervals include 0). **C**: not scored "
          "in this run.")
SCORING_RULE = ("Every comparison is reported as the paired difference (method − reference row) with its 95 % "
                "percentile bootstrap CI over records (over patients where a patient has several records), in "
                "the unit of the measure; the two methods are compared on the same resampled records. A CI that "
                "excludes 0 is reported as \"lower (or higher) by X (95 % CI a to b)\", the size of the change "
                "with the interval of that size, both endpoints positive; otherwise as \"no difference detected "
                "(Δ = X, 95 % CI a to b)\", signed. No p value is printed and none is adjusted. The rule sets no "
                "minimum effect size, and the sampling floor is descriptive only; the words better, relevant, "
                "clinically meaningful and negligible are not used. Bold marks a CI that lies entirely on the "
                "favorable side of 0; an interval that includes 0 leaves the direction unresolved. "
                f"{MULTIPLICITY} Where several pairs are shown the number of comparisons is stated. The CSE 2σ tolerances are descriptive context (the share within tolerance, the ECDF "
                "markers), never a threshold for a claim. The sample quantization (Ts/√6 for a point, Ts/√3 for an "
                "interval) is quoted only where it explains the width of a CI. On a measure quantized to the "
                "sampling grid (a median of errors that are whole samples, e.g. a robust bias in steps of 2 ms at "
                "500 Hz) an interval can end exactly at 0 or be a single value such as [+2.0, +2.0]; it is read by "
                "the same rule (marked only when it excludes 0), and a zero is printed without a minus sign.")

# Who made each reference, as its source states it (quoted; the PhysioNet page of each database)
ANNOTATORS = [
    ("LUDB", "https://physionet.org/content/ludb/1.0.1/",
     ("\"The boundaries and peaks of P, T waves and QRS complexes were determined by certified cardiologists\" by "
     "\"an eye inspection of each ECG signal and independently for each of 12 leads\"; the page does not say how "
     "many (Kalyakulina et al., IEEE Access 8, 2020, "
     "[doi:10.1109/ACCESS.2020.3029211](https://doi.org/10.1109/ACCESS.2020.3029211))")),
    ("QTDB", "https://physionet.org/content/qtdb/1.0.0/",
     ("q1c: \"manually determined waveform boundary measurements for selected beats (annotator 1 only -- second "
     "pass)\"; q2c: \"(annotator 2 only -- second pass; available for only 11 records)\"; the page names the "
     "annotators \"annotator 1\" and \"annotator 2\" only (Laguna et al., Computers in Cardiology 24, 1997)")),
    ("European ST-T (EDB)", "https://physionet.org/content/edb/1.0.0/",
     ("\"Two cardiologists worked independently to annotate each record beat-by-beat\"; \"Annotations made by the "
     "two cardiologists were compared, disagreements were resolved by the coordinating group in Pisa\" (Taddei et "
     "al., Eur. Heart J. 13, 1992)")),
    ("MIT-BIH arrhythmia", "https://physionet.org/content/mitdb/1.0.0/",
     ("\"Two cardiologists independently reviewed each recording, correcting beat detections and classifications\"; "
     "\"Disagreements were reviewed and resolved by consensus to produce the reference annotations\" (Moody and "
     "Mark, MIT-BIH Arrhythmia Database Directory)")),
    ("PTB-XL", "https://physionet.org/content/ptb-xl/1.0.3/",
     ("the diagnostic statements: \"The raw waveform data was annotated by up to two cardiologists\" (Wagner et al., "
     "Sci. Data 7, 2020, [doi:10.1038/s41597-020-0495-6](https://doi.org/10.1038/s41597-020-0495-6)). The "
     "fiducial and measurement references of these pages are not those statements but the GE 12SL and Uni-G "
     "outputs of PTB-XL+, two algorithms")),
]


def annotators_table():
    out = ["| Database | Who made the reference, as the source states it |", "|---|---|"]
    out += [f"| [{db}]({url}) | {txt} |" for db, url, txt in ANNOTATORS]
    return "\n".join(out)


def how_to_read_results():
    return f"""\
- **The reference** is the measurement an error is calculated against. LUDB, QTDB, EDB and MIT-BIH provide human
  annotations for the tasks listed here (who made them: [below](#who-made-the-references)). For interval
  measurements on PTB-XL, the PTB-XL+ tables report agreement with two programs, GE 12SL and Uni-G, separately:
  they are algorithms, so those benchmarks measure concordance. The PTB-XL diagnostic statements are not a
  reference of these pages. The **comparison method** (the reference row of a table) is the algorithm against
  which a difference in error is computed: in the PTB-XL QT rows GE 12SL or Uni-G is the reference and an OSET
  method is the comparison method. The references place the
  boundaries by different conventions (L, X, G: see the
  [fiducial page](ecg-fiducial-points/README.md#1-the-references-disagree)); a method calibrated to one shows an
  offset against another.
- **Data use.** *Validation (seen)*: records used while the methods were developed. *Cross-fitted*: each record is
  scored by a calibration fitted on the other folds. *Validation, not used for calibration*: PTB-XL fold 9. *Test*:
  PTB-XL fold 10, {test_state()}.
- **Mean ± SD of the error** (method − reference) is the pair these pages show first; the reports' headline
  tables give the robust bias and robust SD. Every SD names its observation: **over beats** (LUDB, QTDB: the SD
  of the beat-level errors, one error per reference beat), **over records** (PTB-XL: one global value per record)
  or **over episode peaks** (EDB). "Over beats" names the observations, not the resampling unit: confidence
  intervals resample records, keeping the beats of a record together. The leaderboards add the within-record and
  between-record SDs; beside them the **robust bias** (the median over records of each record's median error),
  the **robust SD** (1.4826 × the median absolute deviation of those record medians), the RMS (RMS² = mean² +
  SD²) and the MAE.
- **Limits of agreement.** The Bland–Altman lines of a figure are the bias and the bias ± 1.96 SD of the scored
  records (peaks on EDB), the points outside the axes included, so they equal the mean and SD of the tables;
  the captions add the repeated-measures limits over beats (Bland and Altman 2007, several observations per
  subject) with their 95 % CIs.
- **Differences.** {decision_rule()} {BOLD_RULE}
- **Uncertainty in the estimates.** An ECG parameter, from a human or an algorithm, is an estimate valid only
  within the model and estimation scheme that produced it, and is reported with its confidence interval
  ({FF.FATTAHI_CITE}); these pages follow that rule.
- **Resampling.** {PROTO['bootstrap']['resamples']} bootstrap resamples, seed {PROTO['bootstrap']['seed']}. The
  resampling unit is the {PROTO['bootstrap']['unit']}; the patient-clustered tables (labeled as such) resample
  patients, and the noise stress tests resample (record, segment) units. A paired comparison uses the same
  resampled units for both methods.
"""


HOW_TO_READ_FIGURES = """\
- **One fixed color per method**, the same on every page, from one 8-color palette (blue, orange, aqua, yellow,
  magenta, green, violet, red; checked for color-vision deficiency; benchmarks/common/style.py): OSET per-beat
  median blue, ecg-kit wavedet orange, OSET fusion (12SL) green, OSET fusion (human annotations) violet, OSET
  wavedet red, NeuroKit2 DWT aqua, OSET average beat yellow, ECGDeli magenta; further methods are gray and differ by
  marker. The references (12SL, Uni-G, the human annotations and the inter-observer band) are neutral grays and
  black. No panel has more than eight colored series, and no two series of a panel share color and marker (a
  build check).
- **Marker fill is the family and the record set.** Filled: an OSET method; hollow with a thicker edge: an external
  method (ecg-kit, ECGDeli, NeuroKit2); hollow on a dashed bar: a bias-corrected variant (its base method's color);
  half-filled: the same method on another record set (the cross-fitted LUDB records); faded: the paired 95 % CI
  includes 0. Four colors are pale on white, so a method is always **named in text** (the y axis of an
  error-interval chart, a direct label or the legend), never by color alone.
- **The error-interval (forest) chart** is the lead figure of each page: one panel per measure, each on its own
  scale; per method a dot at the mean error, a thick bar for ± 1 SD and thin caps for the 95 % CI of the mean. The
  gray band is the reference disagreement (two human annotators on QTDB; Uni-G against 12SL on PTB-XL). A row far off
  the scale is clipped at the edge with its mean ± SD written there. The fusion has the largest filled marker; a
  *bias-corrected* single method (the method minus its per-point bias, estimated on the other folds, the fair contrast for
  the fusion) is hollow with a dashed bar.
- **One quantity per axis.** No axis carries two measures, and no claim compares or averages different measures.
- **Titles and captions.** Each figure's assertion title is printed above it and its caption below; the images
  carry no title. Both are written from the run's numbers. Every figure passes a collision check (no two texts
  overlap; none leaves the canvas or crosses a line or marker) when it is built.
- **Not available in this run.** A figure, table or section whose data the run does not hold is left out with that
  note; nothing is drawn from invented values.
- Bias–SD planes, the full method sets and the paired ΔRMS charts are in the full method comparison of each page.
"""


def honesty():
    parts = [("- **The PTB-XL test set (fold 10) was scored once**, by a sealed run of the pre-registered rows; its "
              f"numbers are only in the {TEST_LINK}, beside the validation numbers. Every other number on these "
              "pages is a validation number." if TEST["dir"] else
              "- **The PTB-XL test set (fold 10) is locked.** No number on these pages is a test number."),
             ("- **No untouched human-annotation test set exists.** LUDB, QTDB, EDB, MIT-BIH DS1 and the noise "
              "stress test were used during development.")]

    def paced():
        p = PACED["pipeline"]
        return (f"- **Paced MIT-BIH records (open point).** The R peaks of ecg_delineate_12lead lie "
                f"{f1(p['r_robust_bias'], 1, True)} [{f1(p['r_robust_bias_low'], 1, True)}, "
                f"{f1(p['r_robust_bias_high'], 1, True)}] ms from the reference R on the {int(p['records'])} paced "
                f"records (robust bias).")
    parts.append(block("the paced MIT-BIH records", paced))
    parts.append("- **Known failure modes.** Non-conducted P waves are missed by construction; no P wave is reported "
                 "in atrial fibrillation or flutter.")
    return "\n".join(parts)


# ------------------------------------------------------------------------------------------- method cards
SNIPPET_PY = """```python
from oset.ecg.delineation import ecg_delineate_12lead
out = ecg_delineate_12lead(ecg_uv, fs, leads{kw})  # ecg_uv: leads x samples (uV); leads: names
g = out["global_points"]                            # samples (0-based) on the average-beat axis
qt_ms = 1000 * (g["Toff"] - g["QRSon"]) / fs
```"""
SNIPPET_M = """```matlab
out = ecg_delineate_12lead(ecg_uv, fs, leads{kw});  % ecg_uv: leads x samples (uV); leads: cell of names
g = out.global_points;                              % samples on the average-beat axis
qt_ms = 1000*(g.Toff - g.QRSon)/fs;
```"""


def card(key, what, fn, inputs, trained, strengths, weaknesses, kw_py, kw_m):
    if isinstance(PER_HOUR, Missing):
        t = "not timed in this run"
    else:
        t = (per_hour(key) + " per hour of 12-lead ECG (median)" if key in PER_HOUR else
             "as OSET fusion (12SL): the same chain, another calibration")
    out = [f"#### {M[key].short}", "", "| | |", "|---|---|", f"| What it is | {what} |", f"| Functions | {fn} |",
           f"| Input, output | {inputs} |", f"| Trained on | {trained} |", f"| Strengths | {strengths()} |",
           f"| Weaknesses | {weaknesses()} |", f"| Run time | {t} |", ""]
    out += [SNIPPET_PY.format(kw=kw_py), "", SNIPPET_M.format(kw=kw_m), ""]
    return "\n".join(out)


def cards(d):
    fn = code(d, "ecg_delineate_12lead", "ecg/delineation")
    io = ("multilead ECG in µV (the 12 standard leads expected; fewer accepted); finds its own R peaks; returns "
          "global, per-lead and per-beat P onset, peak and end, QRS onset and end, T onset, peak and end")
    hs = D.shipped_hashes()[0]
    sha = lambda ref: f"sha256 {hs[ref][0][:12]}…, {hs[ref][1]}" if ref in hs else "hash not recorded by the run"
    specs = [
        ("per_beat_median", ("every dominant beat delineated alone; each point the median over the beats. The "
         "reference row of every paired comparison."),
         f"{fn}; points: {code(d, 'ecg_delineate_per_beat_median', 'ecg/delineation')}", io, "none",
         lambda: f"QTDB QT {msd(QT_[('per_beat_median', 'QT')])}",
         lambda: f"LUDB QT {msd(L[('per_beat_median', 'QT')])} against human annotations",
         ', fiducial_source="per_beat_median"', ", fiducial_source='per_beat_median'"),
        ("bayes_cardiologists_crossfit", ("Bayesian fusion of OSET per-beat median, OSET wavedet and a third "
         "configuration per wave, calibrated to the across-lead marks of the LUDB human annotations; each input is "
         "corrected by its average offset on the calibration records and the inputs are weighted by "
         "minimum-variance (BLUE) weights"),
         f"{fn} with `bayes_reference='cardiologists'`; points: {code(d, 'ecg_delineate_fusion_bayes', 'ecg/delineation')}",
         io + "; needs OSET wavedet: " + WD_SHIPS,
         (f"the LUDB tuning half, {LUDB_TUNE} records (calibration distributed with OSET, {sha('cardiologists')}); the "
          f"benchmark scores {FOLDS}-fold cross-fitted calibrations"),
         lambda: (f"QRS onset {msd(CF[('bayes_cardiologists_crossfit', 'qrs_onset')])}, "
                  f"{dr(CF[('bayes_cardiologists_crossfit', 'qrs_onset')])} against OSET per-beat median "
                  f"({NREC['crossfit']} records)"),
         lambda: "scored on LUDB only; no unseen human-annotation test", ', bayes_reference="cardiologists"',
         ", bayes_reference='cardiologists'"),
        ("bayes", "the same fusion calibrated to GE 12SL's global points; the default of `ecg_delineate_12lead`",
         f"{fn}; points: {code(d, 'ecg_delineate_fusion_bayes', 'ecg/delineation')}",
         io + "; needs OSET wavedet: " + WD_SHIPS, f"GE 12SL on {N_TUNE} PTB-XL tuning records ({sha('12sl')})",
         lambda: (f"PTB-XL {FOLD['ptbxl']} QT {msd(PX[('bayes', 'QT')])}, {dr(FF.vs('ptbxl', 'bayes', 'QT'))} "
                  "against OSET per-beat median"),
         lambda: f"against the LUDB human annotations: QRS onset {dr(L[('bayes', 'qrs_onset')])} (12SL's convention)",
         "", ""),
        ("wavedet", FF.WAVEDET_SENTENCE + " Run on the R peaks of the chain; its per-beat marks are merged as medians.",
         f"{fn}; points: {code(d, 'ecg_delineate_wavedet', 'ecg/delineation')}", io + "; " + WD_SHIPS, "none",
         lambda: f"LUDB QRS onset {msd(L[('wavedet', 'qrs_onset')])}, {dr(L[('wavedet', 'qrs_onset')])}",
         lambda: (f"PTB-XL QRS duration {msd(PX[('wavedet', 'QRSdur')])} against "
                  f"{msd(PX[('per_beat_median', 'QRSdur')])} for OSET per-beat median"),
         ', fiducial_source="wavedet"', ", fiducial_source='wavedet'"),
        ("average", "the delineation of the median beat of the dominant beats",
         f"{fn}; points: {code(d, 'ecg_delineate_avg_beat', 'ecg/delineation')}", io, "none",
         lambda: f"PTB-XL QT {msd(PX[('average', 'QT')])}",
         lambda: f"LUDB QRS onset {dr(L[('average', 'qrs_onset')])}", ', fiducial_source="average"',
         ", fiducial_source='average'"),
        ("lsim", ("LSIM-Deli: a latent structure influence model (coupled hidden Markov models) per lead; a beat's "
         "global point is the median over the leads"),
         f"{fn}; points: {code(d, 'ecg_delineate_lsim', 'ecg/delineation')}",
         io + "; random initialization (seed OSET's random stream for repeatable points)", "none (fitted per record)",
         lambda: f"QTDB QRS onset {msd(QT_[('lsim', 'qrs_onset')])}",
         lambda: f"LUDB QT {dr(L[('lsim', 'QT')])}", ', fiducial_source="lsim"', ", fiducial_source='lsim'"),
    ]
    out = []
    for key, what, fns, inp, trained, good, bad, kp, km in specs:
        out.append(block(f"the profile of {M[key].short}",
                         lambda a=(key, what, fns, inp, trained, good, bad, kp, km): card(*a)))
    out.append("#### External comparators (benchmark-only, not part of OSET)\n\n"
               f"ecg-kit wavedet ({EK_LABEL}), NK2 dwt, cwt and peak ({NK_LABEL}) and ECGDeli (read from PTB-XL+, "
               "never run) are scored with OSET's R peaks and were not tuned on these databases; see "
               f"[common/external/README.md]({link(d, 'benchmarks/common/external/README.md')}).")
    return "\n\n".join(out)


def methods_table():
    rows = [("OSET components", "wavedet", "OSET's wavedet reimplementation (" + WD_EXTRA + ")", "none"),
            ("", "lsim", "latent structure influence model per lead (LSIM-Deli)", "none (fitted per record)"),
            ("", "per_beat_median", "every beat delineated alone, the median over beats; the reference row", "none"),
            ("", "average", "delineation of the median beat", "none"),
            ("OSET fusion", "bayes_cardiologists_crossfit",
             f"calibrated to the LUDB human annotations; scored by {FOLDS}-fold cross-fitting (LUDB only)",
             f"LUDB tuning half, {LUDB_TUNE} records (distributed with OSET); the other folds (scored)"),
            ("", "bayes", "calibrated to GE 12SL; the default of `ecg_delineate_12lead`", f"{N_TUNE} PTB-XL tuning records"),
            ("", "bayes_refit_v2", "refitted on the PTB-XL v2 training pool (benchmark-only; PTB-XL only)",
             f"{SPLIT['counts']['tune']['records']} PTB-XL training records"),
            ("", "bayes_unig", "calibrated to Uni-G on the PTB-XL v2 training pool (benchmark-only)",
             f"{SPLIT['counts']['tune']['records']} PTB-XL training records"),
            ("External", "ecgkit_wavedet", EK_LABEL, "none"),
            ("", "ecgdeli", "ECGDeli's points as precomputed by PTB-XL+ (PTB-XL only, never run)", "–"),
            ("", "neurokit_dwt", f"{NK_LABEL}, each method", "none")]
    out = ["| Group | Short name (used everywhere) | What it is | Trained on | Time per hour of ECG |",
           "|---|---|---|---|---|"]
    for grp, k, what, trained in rows:
        t = (per_hour(k) if not isinstance(PER_HOUR, Missing) and k in PER_HOUR else
             "as OSET fusion (12SL)" if k.startswith("bayes") else "not run" if k == "ecgdeli" else "not timed")
        name = "NK2 dwt, NK2 cwt, NK2 peak" if k == "neurokit_dwt" else (
            FF.FUSION_UNIG.short if k == "bayes_unig" else M[k].short)
        out.append(f"| {grp} | {name} | {what} | {trained} | {t} |")
    return "\n".join(out)


def degenerate_text():
    one, zero = FF.degenerate_inputs()
    if not one:
        return ""
    nm = {"cardiologists": "human annotations", "12sl": "12SL"}
    lst = ", ".join(f"{D.FP_NAME[p]} ({nm[r]})" for r, p in one)
    same = one == zero
    return (f"A correlation printed as 1.00 ({lst}) comes from inputs that share code: on those points two "
            "configurations return nearly the same mark, so their errors move together. "
            + ("The same points carry the weights of 0.00: " if same else "A weight of 0.00 arises where ")
            + "the minimum-variance (BLUE) weights are bounded at 0, and with two nearly identical inputs the "
            "covariance is close to singular, so the solution puts the weight on one of them and 0 on the other. The "
            "fused SD is then that of the remaining inputs.")


# ------------------------------------------------------------------------------------------- shared prose
def note(src_dir):
    """The one line every page carries instead of the repeated boilerplate."""
    rd = D.run_dir()
    m = D.manifest()
    return (f"> [!NOTE]\n> Run `{rd.name}` (OSET commit {m.get('commit', '?')[:10]}, {m.get('start_utc', '?')}; test "
            f"set: {m.get('test_set', '?')}). The rules, colors, data-use labels and caveats are explained in "
            f"[How to read these pages]({os.path.relpath(app_dir() / 'HOW-TO-READ.md', src_dir)}).\n")


def method_clauses(keys, nk_=None):
    """One short clause per method: what the method does and which data calibrate it."""
    c = {
        "bayes_cardiologists_crossfit": (
            "OSET fusion (human annotations) †: Bayesian fusion of OSET per-beat median, OSET wavedet and a third "
            "configuration per wave, calibrated to the LUDB human annotations on the other folds "
            f"({FOLDS}-fold cross-fitting)"),
        "bayes": (f"OSET fusion (12SL): the same fusion, calibrated to GE 12SL on the {N_TUNE} PTB-XL tuning records "
                  "(not in fold 9)"),
        "bayes_unig": "OSET fusion (Uni-G): the same fusion, calibrated to Uni-G on the PTB-XL v2 training pool",
        "per_beat_median": ("OSET per-beat median: every dominant beat delineated alone, each point the median over "
                            "the beats"),
        "wavedet": "OSET wavedet: OSET's reimplementation of wavedet, its per-beat marks merged as medians",
        "average": "OSET average beat: the delineation of the median beat",
        "lsim": "OSET LSIM: a latent structure influence model per lead (LSIM-Deli)",
        "calibrated": ("bias-corrected: the single method minus its per-point bias, estimated on the other folds (the run's "
                       "analyses)"),
        "ecgkit_wavedet": "ecg-kit wavedet: the original MATLAB code",
        "ecgdeli": "ECGDeli: the PTB-XL+ annotations (read, not run)",
    }
    for k in ("neurokit_dwt", "neurokit_cwt", "neurokit_peak"):
        c[k] = f"{M[k].short}: NeuroKit2's delineator" + (", the variant chosen by the pre-registered rule"
                                                          if k == nk_ else "")
    return "; ".join(c[k] for k in keys if k in c)


FOREST_MARKS = ("One color per method. Dot: mean error (filled: OSET; hollow: external; half-filled: OSET per-beat "
                "median on the cross-fitted records); thick bar: ± 1 SD; caps: 95 % CI of the mean; hollow marker on a "
                "dashed bar: a bias-corrected single method; dashed vertical line: zero error")


def ludb_across_rule():
    """The convention of the LUDB across-lead reference, as the scoring states it (scoring.LUDB_ACROSS_RULE: which
    leads enter, earliest onset and latest end, a lead without the mark)."""
    from benchmarks.ecg_fiducial_points import scoring
    return scoring.LUDB_ACROSS_RULE


def forest_legend(ref, nk_):
    """The self-contained part of a fiducial forest caption: quantity, data, reference, methods, marks, band."""
    if ref == "cardiologists":
        data = (f"Error, method − human annotations (ms), per measure. LUDB validation half: {NREC['ludb']} "
                f"records, {NBEAT['ludb']} beats, 12 leads, {FSHZ['ludb']:g} Hz; † the {NREC['crossfit']} "
                "cross-fitted records; SD over beats. Reference: the LUDB human annotations taken across the 12 "
                "leads (earliest onset, latest end)")
        keys = ["bayes_cardiologists_crossfit", "per_beat_median", "wavedet", "calibrated", "ecgkit_wavedet", nk_]
        band = ("gray band: two human annotators (QTDB q1c − q2c), 0 ± the SD of their difference (none for the P wave)"
                if "QT" in FF.IOBS else "no inter-observer band in this run")
    else:
        data = (f"Error, method − GE 12SL (ms), per interval. PTB-XL {FOLD['ptbxl']}: {NREC['ptbxl']} {LIST_WORDS['ptbxl']}, "
                f"{FSHZ['ptbxl']:g} Hz, not used for calibration; one global value per record; SD over records. "
                "Reference: GE 12SL's global measurements (PTB-XL+)")
        keys = ["bayes", "per_beat_median", "wavedet", "calibrated", "ecgkit_wavedet", "ecgdeli", nk_]
        band = ("gray band: Uni-G − 12SL on the same records, mean ± SD" if FF.UNIG_VS_12SL else
                "no Uni-G band in this run")
    return f"{data}. Methods: {method_clauses(keys, nk_)}. {FOREST_MARKS}; {band}"


def rm_note(db, keys, p):
    """The repeated-measures limits of agreement over beats (Bland and Altman 2007; the run's spread analysis) of
    the methods of an agreement figure, with their 95 % CIs."""
    out = []
    for k in keys:
        r = FF.spread_row(db, k, p)
        if not D.finite(r.get("loa_lo", math.nan), r.get("loa_hi", math.nan)):
            continue
        out.append(f"{M[k].short} {r['loa_lo']:+.1f} [{f1(r.get('loa_lo_low'), 1, True)}, "
                   f"{f1(r.get('loa_lo_high'), 1, True)}] to {r['loa_hi']:+.1f} [{f1(r.get('loa_hi_low'), 1, True)}, "
                   f"{f1(r.get('loa_hi_high'), 1, True)}] ms (between-record SD {f1(r.get('between_sd'))}, "
                   f"within-record SD {f1(r.get('within_sd'))} ms; {int(r['records'])} records)")
    if not out:
        return "The run holds no repeated-measures limits for these methods."
    return ("Repeated-measures 95 % limits of agreement over beats (Bland and Altman 2007), with their 95 % CIs: "
            + "; ".join(out) + ".")


def ba_claim(db, keys, p="QT"):
    w = FF.loa_widths(db, keys, p)
    src = lambda k: CF if k == "bayes_cardiologists_crossfit" else SC[db]
    b = [src(k)[(k, p)]["err_mean"] for k in w]
    if len(w) < 2 or max(b) - min(b) <= 0:
        return (f"The {D.FP_NAME[p]} limits of agreement are {min(w.values()):.0f} to {max(w.values()):.0f} ms wide "
                "for the methods shown")
    return (f"The {D.FP_NAME[p]} limits of agreement are {min(w.values()):.0f} to {max(w.values()):.0f} ms wide for "
            f"the methods shown, {min(w.values()) / (max(b) - min(b)):.0f} or more times the "
            f"{max(b) - min(b):.0f} ms spread of their mean errors")


# ----------------------------------------------------------------------- strata, failure causes, analyses
def strata_table(db, p="QT"):
    """The pre-registered strata of one database (the run's scores): per stratum and method the robust bias and
    robust SD of the error (over record medians) and the records, beside all scored records; fewer than
    STRATUM_MIN_RECORDS records: n too small."""
    st = D.strata_scores(db)
    if not st:
        raise D.NotAvailable(f"{D.FP_DB[db]['label']}: strata")
    keys = [k for k in M if any(m == k and q == p for m, q, _ in st)]
    strata = list(dict.fromkeys(s for _, q, s in st if q == p))
    if not keys or not strata:
        raise D.NotAvailable(f"{D.FP_DB[db]['label']}: {D.FP_NAME[p]} strata")
    head = ["Stratum"] + [M[k].short for k in keys]
    out = ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
    for s in strata:
        cells = []
        for k in keys:
            r = st.get((k, p, s))
            n = r.get("records", math.nan) if r else math.nan
            if r is None or not D.finite(r.get("err_robust_bias", math.nan), n):
                cells.append("–")
            elif n < STRATUM_MIN_RECORDS:
                cells.append(f"n too small ({int(n)})")
            else:
                cells.append(f"{r['err_robust_bias']:+.1f} / {f1(r.get('err_robust_sd'))} ({int(n)})")
        out.append(f"| {s} | " + " | ".join(cells) + " |")
    return "\n".join(out)


def _cause(beat, rec, sqi_cut, p):
    if beat.get("on_bound", "0") not in ("0", ""):
        return "point on a search bound"
    if rec.get("paced") == "1":
        return "paced"
    if rec.get("wide_qrs") == "1":
        return "QRS ≥ 120 ms"
    if p.startswith("p_") and rec.get("af_flutter") == "1":
        return "P wave absent or atrial fibrillation or flutter"
    q = D.num(rec.get("noise_sqi_dB", math.nan))
    if D.finite(q, sqi_cut) and q <= sqi_cut:
        return "noise"
    return "no cause identified"


def failure_rows(db, p, method=FF.REF):
    """The worst WORST_SHARE of the matched beats of `method` by absolute error on point p (the run's per-beat
    table), each given the first cause that applies (CAUSE_ORDER; record context of records.csv): {cause: (count,
    example record, its error ms)}, one example per cause drawn with FAILURE_SEED."""
    spec = D.FP_DB[db]
    D.beat_errors(db, method, p)                    # NotAvailable when the run holds none
    sid = D.scenario_id(db)
    beats = [r for r in D.table("per_beat", D.APP_FP, spec["bench"])
             if r["scenario_id"] == sid and r["method"] == method and r["fiducial"] == p and r["lead"] == "global"
             and r["matched"] == "1" and D.finite(D.num(r["error_ms"]))]
    keep = D._scored_records(db)
    if keep is not None:
        beats = [r for r in beats if r["record"] in keep]
    ctx = {r: row for (d, r), row in D.records().items() if d == spec["db"]}
    sqi = np.array([D.num(ctx[r].get("noise_sqi_dB", math.nan)) for r in {b["record"] for b in beats} if r in ctx])
    sqi = sqi[np.isfinite(sqi)]
    sqi_cut = float(np.quantile(sqi, NOISE_QUANTILE)) if sqi.size else math.nan
    n = max(1, round(WORST_SHARE * len(beats)))
    worst = sorted(beats, key=lambda b: -abs(D.num(b["error_ms"])))[:n]
    by = {}
    for b in worst:
        by.setdefault(_cause(b, ctx.get(b["record"], {}), sqi_cut, p), []).append(b)
    rng = np.random.default_rng(FAILURE_SEED)
    out = {}
    for c in CAUSE_ORDER:
        if c in by:
            ex = by[c][int(rng.integers(len(by[c])))]
            out[c] = (len(by[c]), ex["record"], D.num(ex["error_ms"]))
    return out, n, len(beats)


def failure_table(p):
    # PTB-XL is scored on the 12SL intervals only: it has no wave boundaries to rank the beats by
    dbs = [db for db in ("ludb", "qtdb") if D.has(D.APP_FP, D.FP_DB[db]["bench"])]
    res = {}
    for db in dbs:
        try:
            res[db] = failure_rows(db, p)
        except CATCH as e:
            _fallback(f"failure causes {db} {p}", e)
    if not res:
        raise D.NotAvailable(f"failure causes of the {D.FP_NAME[p]}")
    head = ["Cause"] + [f"{D.FP_DB[db]['label']} (worst {n} of {nb} beats)" for db, (_, n, nb) in res.items()]
    out = ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
    for c in CAUSE_ORDER:
        cells = []
        for db, (rows, _, _) in res.items():
            if c in rows:
                k, rec, err = rows[c]
                cells.append(f"{k} (e.g. record {rec}, {err:+.0f} ms)")
            else:
                cells.append("0")
        out.append(f"| {c} | " + " | ".join(cells) + " |")
    return "\n".join(out)


def best_vs_second_table():
    """The run's best-against-second analysis: per scenario and measure the lowest-RMS method against the next,
    paired on the same beats (the interval is not adjusted for the number of comparisons)."""
    rows = [r for r in D.analyses_table("best_vs_second") if r["fiducial"] in D.FP_NAME]
    if not rows:
        raise D.NotAvailable("the best-against-second analysis")
    head = ["Scenario", "Measure", "Lowest RMS", "Next", "ΔRMS, lowest − next (ms) [95 % CI]", "Records"]
    out = ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
    for r in rows:
        nm = lambda k: FF.FUSION_UNIG.short if k == "bayes_unig" else (M[k].short if k in M else k)
        out.append(f"| {scenario_label(r['scenario_id'])} | {D.FP_NAME[r['fiducial']]} | {nm(r['best'])} | "
                   f"{nm(r['second'])} | {diff_words(r['d_rms'], r['d_rms_low'], r['d_rms_high'])} | "
                   f"{int(r['common_records']) if D.finite(r['common_records']) else '–'} |")
    return "\n".join(out)


def scenario_label(sid):
    for db, spec in D.FP_DB.items():
        if D.scenario_id(db) == sid:
            return spec["label"] + ("" if db != "unig" else ", against Uni-G")
    return sid


def fusion_vs_methods_table():
    """The run's paired comparison of each fusion with each other method (same beats; unadjusted intervals)."""
    rows = [r for r in D.analyses_table("fusion_vs_methods") if r["fiducial"] in ("qrs_onset", "qrs_offset",
                                                                                  "t_offset", "QT", "QRSdur")]
    if not rows:
        raise D.NotAvailable("the fusion against each method")
    nm = lambda k: FF.FUSION_UNIG.short if k == "bayes_unig" else (M[k].short if k in M else k)
    head = ["Scenario", "Fusion", "Method", "Measure", "ΔRMS, fusion − method (ms) [95 % CI]",
            "ΔSD (ms) [95 % CI]", "Records"]
    out = ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
    for r in rows:
        out.append(f"| {scenario_label(r['scenario_id'])} | {nm(r['fusion'])} | {nm(r['method'])} | "
                   f"{D.FP_NAME[r['fiducial']]} | {diff_words(r['d_rms'], r['d_rms_low'], r['d_rms_high'])} | "
                   f"{diff_words(r['d_sd'], r['d_sd_low'], r['d_sd_high'])} | "
                   f"{int(r['common_records']) if D.finite(r['common_records']) else '–'} |")
    return "\n".join(out)


def calibrated_table():
    """The run's bias-corrected single methods: raw and bias-corrected RMS, and the paired change."""
    rows = [r for r in D.analyses_table("calibrated") if r["fiducial"] in ("qrs_onset", "qrs_offset", "t_offset",
                                                                           "QT", "QRSdur")]
    if not rows:
        raise D.NotAvailable("the bias-corrected single methods")
    nm = lambda k: FF.FUSION_UNIG.short if k == "bayes_unig" else (M[k].short if k in M else k)
    head = ["Scenario", "Method", "Measure", "Mean ± SD, raw (ms)", "Mean ± SD, bias-corrected (ms)",
            "RMS raw → bias-corrected (ms)", "ΔRMS, bias-corrected − raw (ms) [95 % CI]", "Records"]
    out = ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
    for r in rows:
        raw = (f"{r['raw_mean']:+.1f} ± {r['raw_sd']:.1f}" if D.finite(r.get("raw_mean", math.nan),
                                                                     r.get("raw_sd", math.nan)) else "–")
        cal = (f"{r['cal_mean']:+.1f} ± {r['cal_sd']:.1f}" if D.finite(r.get("cal_mean", math.nan),
                                                                     r.get("cal_sd", math.nan)) else "–")
        out.append(f"| {scenario_label(r['scenario_id'])} | {nm(r['method'])} | {D.FP_NAME[r['fiducial']]} | {raw} | "
                   f"{cal} | {f1(r['raw_rms'])} → {f1(r['cal_rms'])} | "
                   f"{diff_words(r['cal_vs_raw_d_rms'], r['cal_vs_raw_d_rms_low'], r['cal_vs_raw_d_rms_high'])} | "
                   f"{int(r['cal_records']) if D.finite(r['cal_records']) else '–'} |")
    return "\n".join(out)


def unig_table():
    """Every method against Uni-G on PTB-XL (ptbxl_unig): mean ± SD over records and the paired RMS change against
    the reference row of the table (scores.csv reference_row), per interval."""
    keys = [k for k in list(M) + ["bayes_unig"] if any((k, p) in UG for p in FF.UNIG_POINTS)]
    if not keys:
        raise D.NotAvailable("the methods against Uni-G")
    head = ["Method"] + [f"{D.FP_NAME[p]}: mean ± SD (ms); paired ΔRMS" for p in FF.UNIG_POINTS]
    out = ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
    for k in keys:
        cells = []
        for p in FF.UNIG_POINTS:
            r = UG.get((k, p))
            if r is None or not D.finite(r.get("err_mean", math.nan)):
                cells.append("–")
                continue
            cells.append(f"{r['err_mean']:+.1f} ± {r['err_sd']:.1f} (n {int(r['err_records'])}); "
                         + ("reference row" if k == FF.ref_key("unig", p) else dr(r)))
        nm = FF.FUSION_UNIG.short if k == "bayes_unig" else M[k].short
        out.append(f"| {nm} | " + " | ".join(cells) + " |")
    return "\n".join(out)


def unig_vs_12sl_table():
    out = ["| Measure | n (records) | Mean (ms) [95 % CI] | SD over records (ms) [95 % CI] | Median (ms) |",
           "|---|---|---|---|---|"]
    for p in FF.UNIG_POINTS:
        if p not in FF.UNIG:
            continue
        r = FF.UNIG[p]
        out.append(f"| {D.FP_NAME[p]} | {int(r['n'])} | {r['mean']:+.1f} [{f1(r.get('mean_low'), 1, True)}, "
                   f"{f1(r.get('mean_high'), 1, True)}] | {r['sd']:.1f} [{f1(r.get('sd_low'))}, {f1(r.get('sd_high'))}]"
                   f" | {r['median']:+.1f} |")
    if len(out) == 2:
        raise D.NotAvailable("Uni-G against 12SL")
    return "\n".join(out)


#: the PTB-XL tables with a patient-clustered sensitivity column: (FP_DB key, scenario condition, reference label)
PATIENT_REFS = (("ptbxl", "12sl", "GE 12SL"), ("unig", "unig", "Uni-G"))
PATIENT_LINE = ("The highlight rule is the suite's, on the record bootstrap (bold: the record column); the "
                "patient-clustered interval (the patients resampled, every record of a drawn patient counting as often "
                "as it is drawn) is a sensitivity column beside it and decides nothing.")


def patient_rows(cond):
    """{(method, measure): row of the run's analyses/patient_bootstrap.csv} of one PTB-XL scenario condition."""
    D.ensure_analyses()
    return {(r["method"], r["fiducial"]): r for r in D.analyses_table("patient_bootstrap")
            if D.condition_of(r["scenario_id"]) == cond}


def patient_lists():
    """The PTB-XL lists (validation, test) the run's patient-clustered bootstrap covers."""
    D.ensure_analyses()
    return sorted({str(r.get("list", "")) for r in D.analyses_table("patient_bootstrap")} - {""})


def patient_table(db, cond, ref):
    """Every method against one PTB-XL reference, per interval: the mean, SD and paired ΔRMS against the reference
    row, each with its record-bootstrap 95 % CI (the suite's, which carries the bold rule) and its
    patient-clustered 95 % CI (archive_analyses, the sensitivity)."""
    rows, pat = SC[db], patient_rows(cond)
    keys = [k for k in list(M) + ["bayes_unig"] if any((k, p) in rows for p in FF.UNIG_POINTS)]
    if not keys:
        raise D.NotAvailable(f"the methods against {ref}")
    iv = lambda r, a, lo, hi, d=1, sign=True: (f"[{f1(r.get(lo), d, sign)}, {f1(r.get(hi), d, sign)}]"
                                               if r is not None and D.finite(D.num(r.get(lo, math.nan)),
                                                                             D.num(r.get(hi, math.nan))) else "–")
    head = ["Method", "Measure", "Mean (ms)", "95 % CI, records", "95 % CI, patients", "SD (ms)",
            "95 % CI, records", "95 % CI, patients", "ΔRMS vs ref. row (ms)", "95 % CI, records (bold rule)",
            "95 % CI, patients"]
    out = ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
    for k in keys:
        nm = FF.FUSION_UNIG.short if k == "bayes_unig" else FF.name_of(k, db)
        for p in FF.UNIG_POINTS:
            r, q = rows.get((k, p)), pat.get((k, p))
            if r is None or not D.finite(r.get("err_mean", math.nan)):
                continue
            if k == FF.ref_key(db, p):
                drms = ("reference row", "–", "–")
            else:
                g = FF.rms_gain(r)
                drms = (FF.bold(f1(r.get("d_rms_vs_default"), 2, True), g),
                        FF.bold(iv(r, "d_rms_vs_default", "d_rms_low", "d_rms_high", 2), g),
                        iv(q, "vs_ref_d_rms", "vs_ref_d_rms_low", "vs_ref_d_rms_high", 2))
            out.append(f"| {nm} | {D.FP_NAME[p]} | {f1(r['err_mean'], 1, True)} | "
                       f"{iv(r, 'err_mean', 'ci_mean_low', 'ci_mean_high')} | "
                       f"{iv(q, 'mean', 'mean_low', 'mean_high')} | {f1(r['err_sd'])} | "
                       f"{iv(r, 'err_sd', 'ci_sd_low', 'ci_sd_high', 1, False)} | "
                       f"{iv(q, 'sd', 'sd_low', 'sd_high', 1, False)} | " + " | ".join(drms) + " |")
    pref = sorted({str(r.get("reference_row")) for r in pat.values() if r.get("reference_row")})
    if pat and pref != sorted({FF.ref_key(db, p) for p in FF.UNIG_POINTS if any((k, p) in rows for k in keys)}):
        out.append(f"\n*The reference rows differ: {ref_names(db)} for the records, {', '.join(pref)} for the "
                   "patients (a run analyzed before the reference rows of config/protocol.json changed).*")
    if not pat:
        out.append("\n" + D.NOT_IN_RUN.format(what=f"the patient-clustered bootstrap, analyses/{D.PATIENT_TABLE}"))
    return "\n".join(out)


def patient_counts(cond):
    """(patients, records) of the reference row's QT in the patient-clustered bootstrap of one condition."""
    r = max((r for (_k, p), r in patient_rows(cond).items() if p == "QT"),
            key=lambda r: D.num(r.get("records", math.nan)), default=None)
    if r is None or not D.finite(D.num(r.get("patients", math.nan)), D.num(r.get("records", math.nan))):
        raise D.NotAvailable("the patient counts")
    return int(r["patients"]), int(r["records"])


def patient_md(num_):
    """Table `num_`: record and patient intervals against GE 12SL and Uni-G, with the one-line sensitivity rule."""
    parts = []
    for db, cond, ref in PATIENT_REFS:
        try:
            npat, nrec_ = patient_counts(cond)
            cnt = f"{nrec_} records of {npat} patients"
        except CATCH:
            cnt = f"{NREC[db]} records"
        parts.append(f"*Against {ref} ({cnt}); reference row of the paired ΔRMS: {ref_names(db)}.*\n\n"
                     + patient_table(db, cond, ref))
    return (f"**Table {num_}. Record and patient intervals on PTB-XL.** Error, method − reference (ms), per "
            "interval; each statistic with its 95 % CI with the records as the resampled units (the suite's "
            "bootstrap) and with the patients as the resampled units. " + PATIENT_LINE + "\n\n" + "\n\n".join(parts))


def ref_names(db):
    """The reference row(s) of the paired columns of a database block, by name (scores.csv reference_row)."""
    rows = SC.get(db, {})
    refs = sorted({FF.row_ref(r) for r in rows.values()}) or [FF.REF]
    return ", ".join(FF.short(k) for k in refs)


def ref_sentence():
    """Which reference row the paired comparisons of each reference use (config/protocol.json)."""
    return (f"{FF.short(FF.REF)} against human annotations, {ref_names('ptbxl')} against GE 12SL and "
            f"{ref_names('unig')} against Uni-G (config/protocol.json, reference_method and "
            "reference_method_by_scenario)")


#: the sealed run that scored the PTB-XL test set once (--test-run), presented beside the validation run
TEST = {"dir": None}

#: where the pages put the test numbers
TEST_LINK = "[fiducial page, Section 8](ecg-fiducial-points/README.md#8-the-locked-test-pre-registered)"


def test_state():
    """The data-use words of PTB-XL fold 10 for the pages' texts."""
    return (f"scored once (the locked test), its numbers only in the {TEST_LINK}, beside validation" if TEST["dir"]
            else "locked")


def test_status():
    """The state of the PTB-XL test set (fold 10) in the run's manifest: (scored, its label)."""
    m = D.manifest()
    label = str(m.get("test_set", "locked"))
    return bool(m.get("sealed")) or label in ("sealed", "unlocked"), label


def locked_test_section(d):
    tst = SPLIT["counts"]["test"]
    scored, label = test_status()
    nk_ivs = ", ".join(D.FP_NAME[p] for p in NK_IVS)
    if TEST["dir"]:
        head = (f"**PTB-XL fold 10, {tst['records']} records of {tst['patients']} patients: scored once, by the "
                f"sealed run {test_split.run_id(TEST['dir'])}, after the plan below was fixed.** The numbers follow the "
                "plan; the full test reports: [12SL](ptbxl_12sl/results/TEST/report.md), "
                "[Uni-G](ptbxl_unig/results/TEST/report.md).")
    else:
        head = (f"**PTB-XL fold 10, {tst['records']} records of {tst['patients']} patients: "
                + ("a test run exists (" + label + "); its numbers are in its own reports, not on these pages.**"
                   if scored else f"locked (this run: {label}).**")
                + " Until a sealed or unlocked test run exists, this section shows the plan and no number.")
    rmap = PROTO.get("reference_method_by_scenario", {})
    r12, rug = (FF.short(rmap.get(b, PROTO["reference_method"])) for b in ("ptbxl_12sl", "ptbxl_unig"))
    ivs_order = ", ".join(D.FP_NAME[p] for p in FF.UNIG_POINTS)
    plan = (f"Pre-registered ([the protocol](../PROTOCOL.md#the-locked-test-pre-registered)): references GE 12SL "
            f"({FF.CONV['ptbxl']}) and Uni-G, each scored apart, never pooled; reference rows {r12} against 12SL and "
            f"{rug} against Uni-G (config/protocol.json, reference_method_by_scenario); rows: the reference row, OSET "
            "per-beat median, OSET wavedet, OSET LSIM, OSET average beat, ecg-kit wavedet, ECGDeli (read from "
            "PTB-XL+) and both NeuroKit2 variants, DWT and CWT (the variant chosen by the rule below is the one the "
            f"overview shows), no row added after scoring; measures {ivs_order}, then the global points; "
            "95 % CIs from the record bootstrap (the suite's, which carries the bold rule) with the patient-clustered "
            "CIs beside them, against the same reference rows, as a sensitivity (archive_analyses; "
            + PATIENT_LINE[0].lower() + PATIENT_LINE[1:] + "); a crash or a timeout counts as a miss.")
    rule = (f"> **The rule (before fold 10 is scored, a precondition of the unlock).** *The NeuroKit2 variant of the "
            f"PTB-XL test is chosen on the fold-9 scores of the validation run. Only variants whose found rate lies "
            f"within {FOUND_MARGIN_PP:g} percentage points of the reference row's on every 12SL interval ({nk_ivs}) "
            f"(the row of the recorded choice: {M[FF.REF].short}) "
            "are ranked; among those the variant with the smallest mean SD ratio to the reference row over those "
            "intervals is taken. If none qualifies, the variant with the highest minimum found rate is taken and "
            "the report says so. The chosen variant is recorded with the sha256 of the scores file it came from, "
            "both before fold 10 is scored.*")

    def choice():
        if D.scored_list_of("ptbxl") != "validation":
            # the rule reads the validation run's scores, never the test run's
            return (f"This run scored {FOLD['ptbxl']}: the variant, **{M[need(NK)].short}**, was chosen on the "
                    "fold-9 scores of the validation run before, and is recorded in "
                    "[the protocol](../PROTOCOL.md#the-locked-test-pre-registered) (Chosen variant); every figure and "
                    "table of this run that shows the NeuroKit2 variant shows that one.")
        k, how, rows, _ivs = nk2_choice()
        nk_rows = "; ".join(f"{M[x].short}: {'qualifies' if ok else 'fails'} (minimum found rate {mn:.2f} %"
                            + (f" on the {D.FP_NAME[w]}" if w and not ok else "" if w else ", no intervals given")
                            + (f"; mean SD ratio {sdr:.2f})" if D.finite(sdr) else ")")
                            for x, ok, mn, sdr, w, _ in rows)
        sd_only = rows[0][5]
        gate = (f" On the SD ratio alone {M[sd_only].short} would be chosen, which is why the found-rate gate comes "
                "first." if sd_only != k else "")
        return (f"On this run's fold-9 scores: {nk_rows}; "
                f"{'chosen by the rule' if how == 'rule' else 'none qualified, so the highest minimum found rate'}: "
                f"**{M[k].short}**.{gate}")
    parts = [head, plan, rule, ("the NeuroKit2 variants on PTB-XL fold 9", choice)]
    try:
        lists = patient_lists()
    except CATCH:
        lists = []
    if scored and "test" in lists:
        parts.append(("the test tables, record and patient intervals", lambda: patient_md("T1")))
    if TEST["dir"]:
        fp = d / "figures" / "test_vs_validation_ptbxl.png"
        parts += ["### Validation and the unseen test set, side by side",
                  ("the unseen test set beside validation", lambda: test_split.section(
                      D.RESCORED["dir"] or D.run_dir(), TEST["dir"], fp, os.path.relpath(fp, d))
                   or na("the test run's PTB-XL scores"))]
    return assemble(parts)


# ------------------------------------------------------------------------------------------- fiducial points
def merge_sensitivity(d):
    """The per-beat median against the mean and the trimmed mean of the same per-beat points, from the stored scores of
    ecg_fiducial_points.per_beat_merge (run by hand; its scores belong to one run, named in its metadata)."""
    from benchmarks.ecg_fiducial_points.per_beat_merge import benchmark as B
    if not (report.results_dir(B.APP, B.BENCH) / report.LATEST / "scores.csv").is_file():
        raise D.NotAvailable("per_beat_merge")
    rows, about = B.read_results()
    if about["run_id"] != D.run_dir().name:
        raise D.NotAvailable(f"per_beat_merge of {D.run_dir().name}")
    return ("The per-beat median delineates every beat of the dominant cluster and merges the beats' points by their "
            f"median. This sensitivity analysis changes the merge only. {B.SETTING_TEXT} "
            f"[Every point, statistic and the beats per record]({real_report(d, B.APP + '/' + B.BENCH)}).\n\n"
            + B.summary_md(rows))


def fiducial_page():
    d = app_dir(D.APP_FP)
    fg = d / "figures"
    lb = d / "figures-leaderboard"
    nk_ = nk()
    rep = lambda b: real_report(d, b)
    # the figures (each one the run cannot draw is left out)
    xon, xoff = draw("conventions", lambda: FF.fig_conventions(fg / "conventions_ludb.png"), 2)
    _t, clip_card = draw("forest, human annotations",
                         lambda: FF.fig_forest(fg / "forest_human.png", "cardiologists", nk_), 2)
    _t, clip_12 = draw("forest, 12SL", lambda: FF.fig_forest(fg / "forest_12sl.png", "12sl", nk_), 2)
    draw("slope, human annotations", lambda: FF.fig_slope(fg / "slope_human.png", "cardiologists"))
    draw("slope, 12SL", lambda: FF.fig_slope(fg / "slope_12sl.png", "12sl"))
    draw("ECDF", lambda: FF.fig_ecdf(fg / "ecdf_abs_error.png", nk_))
    agr = {}
    for db, p, low in (("ludb", "QT", "ludb_qt"), ("ludb", "QRSdur", "ludb_qrsdur"),
                       ("ptbxl", "QT", "ptbxl_qt"), ("ptbxl", "QRSdur", "ptbxl_qrsdur")):
        ttl = f"{D.FP_NAME[p]}, method against reference and Bland–Altman, one point per record"
        agr[(db, p)] = draw(f"agreement {db} {p}", lambda db=db, p=p, low=low, ttl=ttl: FF.fig_agreement(
            fg / f"agreement_{low}.png", db, p, title=ttl), 4)
    c_rob = draw("noise", lambda: FF.fig_robust(lb / "robustness_nstdb.png"))
    c_lad, lad_files = draw("paired ΔRMS ladder", lambda: FF.fig_ladder(lb / "ladder_each_step.png"), 2)
    draw("arrows on the bias-SD plane", lambda: FF.fig_q3(lb / "q3_arrows_plane.png"))
    n_pc = draw("plane, human annotations", lambda: FF.fig_plane_competitors(lb / "plane_human.png", "cardiologists", nk_))
    n_p12 = draw("plane, 12SL", lambda: FF.fig_plane_competitors(lb / "plane_12sl.png", "12sl", nk_))
    all_planes = draw("planes of every method", lambda: FF.fig_q1_plane_all(lb / "bias_sd_planes_all_methods.png"))
    draw("run time", lambda: FF.fig_timing(lb / "time_per_hour.png"))
    appendix = safe(lambda: FF.appendix_agreement(fg, lambda f: os.path.relpath(f, d)), "the agreement appendix")
    ug = FF.UNIG_VS_12SL
    clip_txt = lambda c: ("; clipped at the edge, their mean ± SD written there: " + ", ".join(c)) if c else ""
    cal_line = ("The *bias-corrected* rows are the fair contrast for the fusion: the same single method minus its "
                "per-point bias, estimated on the other folds (the run's analyses), so that a gain of the fusion "
                "over them is a gain of the fusion, not of the bias correction.")
    beats_rec = lambda db: NBEAT[db] / NREC[db]

    def answer():
        cfq, cfpq = CF[("bayes_cardiologists_crossfit", "QT")], CF[(FF.REF, "QT")]
        pxq = FF.vs("ptbxl", "bayes", "QT")
        txt = ("The references (the human annotations, GE 12SL, Uni-G) disagree with each other, so the results are "
               f"given per reference and never pooled. **Against human annotations**, OSET fusion (human annotations) "
               f"on {NREC['crossfit']} cross-fitted LUDB records: QT {msd(cfq)}, {dr(cfq)} against OSET per-beat "
               f"median on the same records (mean error {f1(cfpq['err_mean'], 1, True)} → "
               f"{f1(cfq['err_mean'], 1, True)} ms). **Against GE 12SL**, OSET fusion (12SL), the default, on "
               f"{NREC['ptbxl']} PTB-XL {LIST_WORDS['ptbxl']} not used for calibration: QT {msd(pxq)}, {dr(pxq)} "
               "against OSET per-beat median.")
        if ("bayes_unig", "QT") in UG:
            uq, ag = FF.vs_any("unig", "bayes_unig", "QT")
            txt += (f" **Against Uni-G**, OSET fusion (Uni-G), calibrated to Uni-G (benchmark-only): QT {msd(uq)}, "
                    f"{dr(uq)} against {FF.short(ag)}.")
        return txt + " No number here is a test number."

    def refs_disagree():
        io, io_qt = FF.IOBS["qrs_onset"], FF.IOBS["QT"][0]
        on0, on1, _e0, _e1 = FF.references_claim()
        return (f"Two commercial programs disagree on the same records: on the QRS duration Uni-G and 12SL differ by "
                f"an SD of {ug['QRSdur'][2]:.1f} ms, on the QT by {ug['QT'][2]:.1f} ms (Table 1). Two QTDB human "
                f"annotators differ by {FF.IOBS['QRSdur'][0]:.1f} and {io_qt:.1f} ms, but the two are not like for "
                f"like: the QTDB figure is per beat, on two leads, from {io[3]} records ({io[2]} pairs), the Uni-G "
                f"figure per record, on 12-lead global measurements, from {ug['QT'][0]} records. The human "
                f"annotations and 12SL differ again by their conventions: 12SL places the QRS onset {on0:.0f} to "
                f"{on1:.0f} ms later than the LUDB human annotations (by the two inputs of the calibrations; per point "
                "in [the full method comparison](LEADERBOARD.md#where-the-references-lie-relative-to-each-other)).")

    def table1():
        return ("**Table 1. Uni-G and 12SL, two commercial programs, disagree on every interval of the same "
                f"records.** Uni-G − 12SL on the scored PTB-XL {FOLD['unig']} records (ptbxl_unig, the PTB-XL+ feature "
                f"tables; [report]({rep('ecg-fiducial-points/ptbxl_unig')})); PTB-XL is used at 500 Hz only "
                "(records500).\n\n" + unig_vs_12sl_table())

    def fig1():
        return (fig(d, fg / "conventions_ludb.png", "One LUDB beat with each lead mark L, the human annotations X "
                    "and a global point G", 1) + "\n\n"
                + "One LUDB beat (record 1; leads II, V1, V3 and V5 scaled to equal height; the excerpt and "
                "[make_ludb_beat.py](../common/reference/make_ludb_beat.py) in common/reference/). Each lead's human "
                f"annotation L differs; X, the earliest onset and latest end over the 12 leads ({xon:+.0f} and "
                f"{xoff:+.0f} ms from the R peak), is what LUDB scores against; a method's global point G (drawn at "
                "the median of the lead marks) lies inside X. Every figure names its convention: LUDB across leads "
                f"**{FF.CONV['ludb']}**, LUDB lead by lead **{FF.CONV['ludb_lead']}**, QTDB **{FF.CONV['qtdb']}**, "
                f"PTB-XL **{FF.CONV['ptbxl']}**.\n\n**The across-lead reference X, precisely.** "
                f"{ludb_across_rule()}. The [LUDB report]({rep('ecg-fiducial-points/ludb_across')}) (The reference) "
                "gives the size of the effect on the reference T end of an outlier rule over the leads, computed "
                "from the human annotations alone: a study that applies such a rule reports a T-end and QT bias "
                "that is less negative by about that amount, with no difference in the methods.")

    def fig2():
        cap = FF.forest_claim("cardiologists", nk_)[1]
        return (fig(d, fg / "forest_human.png", "Error of each method against the LUDB human annotations, per "
                    "measure", 2) + "\n\n"
                + f"{cap}. {forest_legend('cardiologists', nk_)}. Convention: {FF.CONV['ludb']}"
                f"{clip_txt(clip_card)}. {cal_line} Bias–SD planes and every method: "
                "[the full method comparison](LEADERBOARD.md#bias-sd-planes).")

    def fig3():
        two_txt = ""
        try:
            two, _ = tied_fastest("qtdb", "QT", ["average", "lsim", "wavedet", "bayes", "ecgkit_wavedet"])
            two_txt = (" On QTDB (two leads, one human annotator) the paired CIs include 0, so the direction is "
                       f"unresolved; {M[two].short} was the fastest of those methods without an optional dependency.")
        except CATCH as e:
            _fallback("the QTDB selection", e)
        return (fig(d, fg / "slope_human.png", "Absolute mean error and SD at each OSET step, against human "
                    "annotations", 3) + "\n\n"
                + "|Mean error| (top) and SD over beats (bottom) of the error, method − LUDB human annotations (ms), "
                f"per measure; LUDB, 12 leads, {FSHZ['ludb']:g} Hz. Methods: "
                f"{method_clauses(['wavedet', 'per_beat_median', 'bayes_cardiologists_crossfit', 'calibrated'])}. OSET "
                f"wavedet → OSET per-beat median on the {NREC['ludb']} validation records, OSET per-beat median → OSET "
                f"fusion (human annotations) on the {NREC['crossfit']} cross-fitted records (half-filled: the per-beat "
                "median on those). Dashed: the |mean error| of a bias-corrected single method (its SD is that of the "
                f"bias-corrected errors).{two_txt}")

    def fig4():
        return (fig(d, fg / "ecdf_abs_error.png", "ECDF of the absolute error per method", 4) + "\n\n"
                + "Share of beats (%) whose absolute error, |method − LUDB human annotations| (ms, log scale), is at "
                f"most x, per point; LUDB, {NREC['ludb']} validation records ({NREC['crossfit']} cross-fitted for "
                f"OSET fusion (human annotations) †), 12 leads, {FSHZ['ludb']:g} Hz; the run's per-beat errors. "
                "Methods: "
                f"{method_clauses(['bayes_cardiologists_crossfit', 'per_beat_median', 'wavedet', 'ecgkit_wavedet', nk_], nk_)}. "
                "Dashed: the CSE tolerance of the point, descriptive context only (the QT, an interval, has none). "
                "Table 2 gives the shares at the tolerance.")

    def table2():
        fd = FF.found_claim()
        return ("**Table 2. The share within the CSE tolerance and the found rate, per point.** Se within the CSE "
                "tolerance (%) / found rate (%) (n reference marks); the Records column says whether a row is on the "
                f"{NREC['ludb']} LUDB records or the {NREC['crossfit']} cross-fitted ones. Bold Se: the paired 95 % "
                f"CI excludes 0 above. The OSET methods find at least {fd[0]:.1f} % of the human annotations on "
                "every point.\n\n" + FF.table_se_found())

    def agreement_md(db, p, num, layout=None):
        ext, comp, n, _sizes = agr[(db, p)]
        keys = [k for k, _ in FF.headline_columns(db, p)[0]]
        low = f"{db}_{'qt' if p == 'QT' else 'qrsdur'}"
        path = fg / f"agreement_{low}.png"
        ref = "human annotations" if db == "ludb" else "GE 12SL"
        cols = (f"Columns: the fusion calibrated to this reference ({M[keys[0]].short}"
                + (f", {FOLDS}-fold cross-fitted, n = {NREC['crossfit']} records" if db == "ludb" else "") + ")"
                + (f"; the external method with the lowest RMS, {M[ext].short}" if ext else "")
                + (f"; the OSET component with the lowest RMS, {M[comp].short}" if comp else "") + f" (n = {n} records "
                "in the first column).")
        if layout:
            body = (f"{ba_claim(db, keys, p)}. {D.FP_NAME[p]}, {D.FP_DB[db]['label']}, laid out as Figure {layout}. "
                    f"{cols} {S.agree_note(path)}. {rm_note(db, keys, p)}")
        else:
            body = (f"{ba_claim(db, keys, p)}. {D.FP_NAME[p]}, {D.FP_DB[db]['label']} against {ref}; per method the "
                    f"scatter (method against {ref}, identity line, the same range on both axes; top) and the "
                    f"Bland–Altman plot (method − {ref}, ms, against the mean of the two; bottom), on shared axes, "
                    + "one translucent dot per record (the record's median values of the run's per-record table). "
                    f"{cols} Lines: {FF.AGREE_LINES.removeprefix('the lines give ')}, each labeled with its "
                    f"value. {S.agree_note(path)}. "
                    f"{rm_note(db, keys, p)}")
        alt = f"Scatter and Bland-Altman plots of the {D.FP_NAME[p]}, {D.FP_DB[db]['label']}"
        return fig(d, path, alt, num) + "\n\n" + body

    def sec3_intro():
        f_sd = {p: PX[("bayes", p)]["err_sd"] for p in ("QT", "QRSdur")}
        return (f"Against 12SL, the OSET fusion's SD over records is {f_sd['QT']:.1f} ms on the QT and "
                f"{f_sd['QRSdur']:.1f} ms on the QRS duration; Uni-G − 12SL on the same records has an SD of "
                f"{ug['QT'][2]:.1f} and {ug['QRSdur'][2]:.1f} ms (Table 1; no paired test between them). 12SL is an "
                "algorithm, so this measures concordance, not accuracy.")

    def fig6():
        cap = FF.forest_claim("12sl", nk_)[1]
        return (fig(d, fg / "forest_12sl.png", "Error of each method against GE 12SL, per interval", 6) + "\n\n"
                + f"{cap}. {forest_legend('12sl', nk_)}. Convention: {FF.CONV['ptbxl']}{clip_txt(clip_12)}. {cal_line}")

    def fig7():
        return (fig(d, fg / "slope_12sl.png", "Absolute mean error and SD at each OSET step, against GE 12SL", 7)
                + "\n\n|Mean error| (top) and SD over records (bottom) of the error, method − GE 12SL (ms), per "
                f"interval; PTB-XL {FOLD['ptbxl']}, {NREC['ptbxl']} {LIST_WORDS['ptbxl']}, {FSHZ['ptbxl']:g} Hz, not "
                "used for calibration. OSET wavedet → OSET per-beat median → OSET fusion (12SL) on the same records. Methods: "
                f"{method_clauses(['wavedet', 'per_beat_median', 'bayes', 'calibrated'])}; dashed: a bias-corrected single "
                "method.")

    def unig_md():
        return (f"**Table 4. Every method against Uni-G, per interval.** PTB-XL {FOLD['unig']}, "
                f"{NREC['unig']} {LIST_WORDS['unig']} not used for calibration; mean ± SD over records of the error, "
                f"method − Uni-G (ms), and the paired RMS change against the reference row, {ref_names('unig')}, on "
                "the same records. "
                f"Convention: G against Uni-G's global measurements. [Report]({rep('ecg-fiducial-points/ptbxl_unig')})."
                "\n\n" + unig_table())

    def table3():
        q = lambda src, k: f"{src[(k, 'QT')]['err_mean']:+.1f} ms"
        parts = []
        for txt, src, k in (("the fusion calibrated to 12SL against 12SL", PX, "bayes"),
                            ("the fusion calibrated to human annotations against human annotations", CF,
                             "bayes_cardiologists_crossfit"),
                            ("the fusion calibrated to Uni-G against Uni-G", UG, "bayes_unig"),
                            ("the fusion calibrated to 12SL against human annotations", L, "bayes")):
            if (k, "QT") in src:
                parts.append(f"{txt}: {q(src, k)}")
        return ("**Table 3. The QT error of each fusion calibration against each reference.** QT mean error, "
                + "; ".join(parts) + ".\n\n" + FF.table_2x2("QT"))

    def theory():
        lr = FF.block("ludb")
        tq = {k: lr[(k, "t_offset")]["err_sd"] / lr[(k, "qrs_onset")]["err_sd"] for k in FF.PAGE_METHODS
              if (k, "t_offset") in lr and (k, "qrs_onset") in lr
              and D.finite(lr[(k, "t_offset")]["err_sd"]) and D.finite(lr[(k, "qrs_onset")]["err_sd"])}
        tq_up = {k: v for k, v in tq.items() if v > 1}
        if tq_up:
            ex = FF.REF if FF.REF in tq_up else next(iter(tq_up))
            tq_txt = (("Consistent" if len(tq_up) > len(tq) / 2 else "Partly") + f": on LUDB the T-end SD is {min(tq_up.values()):.1f} to {max(tq_up.values()):.1f} "
                      f"times the QRS-onset SD for {len(tq_up)} of the {len(tq)} methods scored on both "
                      f"({M[ex].short}: {lr[(ex, 't_offset')]['err_sd']:.1f} against "
                      f"{lr[(ex, 'qrs_onset')]['err_sd']:.1f} ms")
            tq_not = [k for k in tq if k not in tq_up]
            if tq_not:
                tq_txt += ("; the exception: " + ", ".join(
                    f"{M[k].short}, whose QRS-onset SD ({lr[(k, 'qrs_onset')]['err_sd']:.1f} ms) exceeds its T-end "
                    f"SD ({lr[(k, 't_offset')]['err_sd']:.1f} ms)" for k in tq_not))
            tq_txt += "; [Figure 2](#2-against-human-annotations)). The points are reported separately as well as the QT."
        else:
            tq_txt = ("Not so on this run: on LUDB no method's T-end SD exceeds its QRS-onset SD "
                      "([Figure 2](#2-against-human-annotations)). The points are reported separately as well as the QT.")
        return f"""\
Estimation theory gives the pattern to expect. {FF.FATTAHI_CITE} derive Cramér–Rao lower bounds for model-based ECG
parameter estimation; each row pairs a finding of the paper (paraphrased) with what these results show. Our side is
*consistent with* the theory, not a proof of it.

| What the paper finds | What our results show |
|---|---|
| Every ECG annotation, human or algorithmic, is (implicitly or explicitly) a model-based estimate whose accuracy bound depends on the data model and the estimation scheme, not on the algorithm. | The references are estimates too: this is why the results are split by reference and why the references disagree ([Section 1](#1-the-references-disagree)). |
| The error bound of a wave's center and width scales with the wave's effective width: narrow waves (QRS) are estimated more accurately than wide ones (T). The QT error is dominated by the T end, and the paper recommends studying the Q onset and the T end separately. | {tq_txt} |
| Synchronous use of K beats improves the bound by a factor K; in a recording of fixed length the number of beats, and so the bound, depends on the heart rate. | This motivates the multi-beat steps (OSET per-beat median, OSET average beat; [Figure 3](#2-against-human-annotations)) and the pre-registered heart-rate strata ([results by stratum](LEADERBOARD.md#strata-and-failure-causes)). |
| The Fisher information grows linearly with the sampling rate: oversampling above the Nyquist rate improves the bound. | This is why PTB-XL is evaluated at 500 Hz only (records500; [Section 1](#1-the-references-disagree)). |
| Priors lower the Bayesian bound only when they are accurate; misspecified priors (for example many abnormal beats) can make a Bayesian estimator worse than maximum likelihood. | Consistent with the fusion helping most against the reference it was calibrated on ([Table 3](#4-the-fusion-follows-its-calibration)); the strata show the abnormal-beat behavior ([results by stratum](LEADERBOARD.md#strata-and-failure-causes)). |
| The channels are not independent, so the information of several leads does not simply add — | the gain of fusing the leads is therefore measured here, not assumed (Figure 3, Table 3). |
| ECG parameters should be reported with confidence intervals and are valid only within the model and estimation scheme used. | This is the reporting rule of these pages ([how to read these pages](../HOW-TO-READ.md)). |

On QTDB, the SDs of published delineators compiled in the paper frame ours (context, not a comparison):
[the full method comparison](LEADERBOARD.md#qtdb)."""

    def breaks():
        return (f"{c_rob} (noise stress test, against each method's own clean point, so stability, not accuracy; "
                "[noise results](LEADERBOARD.md#noise)). Where the methods fail by stratum (heart rate, wide QRS, "
                "paced, AF or flutter, LVH) and by cause: [results by stratum](LEADERBOARD.md#strata-and-failure-causes).")

    def claims():
        return claims_table([
            lambda: ("Against human annotations (Figures 2 to 5)",
                     f"[LUDB]({rep('ecg-fiducial-points/ludb_across')}) {dbver('ecg-fiducial-points/ludb_across', 'ludb')}",
                     NREC["ludb"], f"{NBEAT['ludb']} beats ({beats_rec('ludb'):.1f} per record)", SEEN),
            lambda: ("The fusion calibrated to human annotations (Figures 2 and 3, Table 3)",
                     f"[LUDB, all folds]({rep('ecg-fiducial-points/ludb_crossfit')})", NREC["crossfit"],
                     f"{NBEAT['crossfit']} beats ({beats_rec('crossfit'):.1f} per record)", XFIT),
            lambda: ("Two human annotators (the band of Figure 2; Section 1)",
                     f"[QTDB]({rep('ecg-fiducial-points/qtdb')}) {dbver('ecg-fiducial-points/qtdb', 'qtdb')}",
                     NREC["qtdb"], (f"{NBEAT['qtdb']} beats; second human annotator on {FF.IOBS['qrs_onset'][3]} "
                                    f"records / {FF.IOBS['qrs_onset'][2]} pairs"), SEEN),
            lambda: ("Against GE 12SL (Figures 6 to 8, Table 3)",
                     (f"[PTB-XL {FOLD['ptbxl']}]({rep('ecg-fiducial-points/ptbxl_12sl')}) "
                      f"{dbver('ecg-fiducial-points/ptbxl_12sl', 'ptbxl')}"),
                     (f"{NREC['ptbxl']} ({SPLIT['counts'][D.scored_list_of('ptbxl')]['patients']} patients in "
                      f"{FOLD['ptbxl']})"),
                     "one global value per record", UNSEEN),
            lambda: ("Against Uni-G (Tables 1, 3 and 4)", f"[PTB-XL {FOLD['unig']}]({rep('ecg-fiducial-points/ptbxl_unig')})",
                     NREC["unig"], "one global value per record", UNSEEN),
            lambda: ("Noise (LEADERBOARD)", f"[noise stress test]({rep('ecg-fiducial-points/nstdb')})",
                     f"{NST_SRC} ({NST_NOISY} noisy)", f"{NST_SNR} SNR levels", SEEN) if D.has(D.APP_FP, "nstdb")
            else na("the noise stress test"),
            lambda: ("Run time (decision table)", f"[timing]({rep('ecg-fiducial-points/timing')})", N_TIMING, "–",
                     "PTB-XL records, one machine")])

    text = assemble([
        "# ECG fiducial points: where each wave starts and ends",
        ("The timing (ms) of the P, QRS and T onsets, peaks and ends, beat by beat, against human annotations, GE "
         "12SL or Uni-G. *How this differs:* fiducial points are **times per beat**; the "
         "[12-lead measurements](../ecg-12lead-measurements/README.md) are per-record values derived from them; "
         "[R-peak detection](../ecg-r-peak-detection/README.md) comes before both."),
        note(d),
        *data_section(D.APP_FP),
        "## 0. The answer",
        ("the answer", answer),
        ("the decision tables", lambda: decision(d, [("cardiologists", [0, 1, 2]), ("12sl", [0]), ("unig", None)])),
        ("The methods, their calls in Python and MATLAB and the fusion's calibrations: [the description of the methods](METHODS.md). Every "
         "method and statistic, the bias–SD planes and the paired ΔRMS charts: [the full method comparison](LEADERBOARD.md)."),
        "## 1. The references disagree",
        ("the reference disagreement", refs_disagree),
        ("Table 1, Uni-G against 12SL", table1),
        ("Figure 1, the conventions", fig1),
        "## 2. Against human annotations",
        ("Figure 2", fig2), ("Figure 3", fig3), ("Figure 4", fig4), ("Table 2", table2),
        ("Figure 5a", lambda: agreement_md("ludb", "QT", "5a")),
        ("Figure 5b", lambda: agreement_md("ludb", "QRSdur", "5b", layout="5a")
         + " Every method: [the agreement plots](APPENDIX-agreement.md)."),
        "## 3. Against GE 12SL and Uni-G",
        ("the 12SL summary", sec3_intro), ("Figure 6", fig6), ("Figure 7", fig7),
        ("Figure 8a", lambda: agreement_md("ptbxl", "QT", "8a")),
        ("Figure 8b", lambda: agreement_md("ptbxl", "QRSdur", "8b", layout="8a")),
        "### Against Uni-G",
        ("Table 4, every method against Uni-G", unig_md),
        "### Record and patient intervals",
        ("Table 5, record and patient intervals", lambda: patient_md(5)),
        "## 4. The fusion follows its calibration",
        ("Table 3, the calibration × reference grid", table3),
        "## 5. What estimation theory predicts",
        ("the estimation-theory table", theory),
        "## 6. Where it breaks",
        ("the noise summary", breaks),
        "## 7. Limits, and what each claim rests on",
        ("the data use of the numbers", lambda: (
            "Every number above is a validation number: on records OSET was developed on, or on PTB-XL fold 9, which "
            "no calibration used; the locked test set is fold 10 (Section 8). The table gives the records behind "
            "each claim." if D.scored_list_of("ptbxl") == "validation" else
            f"The PTB-XL numbers above are on {FOLD['ptbxl']}, the pre-registered test list (Section 8); the LUDB and "
            "QTDB numbers are validation numbers, on records OSET was developed on. The table gives the records "
            "behind each claim.")),
        ("the claims table", claims),
        ("- No unseen human-annotation test set exists; OSET's methods were tuned on LUDB and QTDB, the external "
         "methods were not.\n- GE 12SL and Uni-G are algorithms: the PTB-XL numbers measure concordance, not "
         f"accuracy.\n- The paired comparisons are against the reference row of each table: {ref_sentence()}; the "
         "fusion against each other method "
         "and the best against the second are in [the full method comparison](LEADERBOARD.md#paired-evidence)."),
        "## 8. The locked test (pre-registered)",
        ("the locked-test plan", lambda: locked_test_section(d)),
        ("**More:** [the full method comparison](LEADERBOARD.md) (every method and statistic, planes, paired evidence, noise, "
         "strata, run time), [the agreement plots](APPENDIX-agreement.md) (scatter and Bland–Altman), "
         f"[the description of the methods](METHODS.md), and the reports: [LUDB]({rep('ecg-fiducial-points/ludb_across')}), "
         f"[lead by lead]({rep('ecg-fiducial-points/ludb_lead')}), [cross-fitted]({rep('ecg-fiducial-points/ludb_crossfit')}), "
         f"[QTDB]({rep('ecg-fiducial-points/qtdb')}), [PTB-XL, 12SL]({rep('ecg-fiducial-points/ptbxl_12sl')}), "
         f"[PTB-XL, Uni-G]({rep('ecg-fiducial-points/ptbxl_unig')}), [noise]({rep('ecg-fiducial-points/nstdb')}), "
         f"[timing]({rep('ecg-fiducial-points/timing')}), "
         f"[wavedet against Martínez et al.]({rep('ecg-fiducial-points/wavedet_martinez')})."),
    ])
    write(d / "README.md", text)

    def calibrations_par():
        h = D.shipped_hashes()[0]
        shas = ", ".join(f"{nm} sha256 {h[r][0][:12]}…" for r, nm in (("cardiologists", "human annotations"),
                                                                     ("12sl", "12SL")) if r in h)
        return (f"**The fusion's calibrations (distributed with OSET: {shas}; fitted at OSET "
                f"{D.calibration('12sl')['oset_commit']}).** Each input is corrected by its average offset on the "
                "calibration records and weighted by non-negative minimum-variance weights. The fused SD is "
                f"**predicted** from the calibration records' covariance, not measured: it lies {RED_LO:.1f} to "
                f"{RED_HI:.0f} % below the smallest input SD. The input errors correlate at {RHO_LO:.2f} to "
                f"{RHO_HI:.2f} over both calibrations ({RHO12_LO:.2f} to {RHO12_HI:.2f} for 12SL). {degenerate_text()} "
                "Offsets, SDs, correlation matrices and weights: "
                "[the full method comparison](LEADERBOARD.md#the-fusions-calibrations).")

    def data_table():
        io = FF.IOBS.get("qrs_onset")
        q2 = f"; q2c on {io[3]} records" if io else ""
        rows = ["| Database | fs (Hz) | Leads | Reference | Convention |", "|---|---|---|---|---|"]
        for bench, key, txt, leads, refx, conv in (
                ("ecg-fiducial-points/ludb_across", "ludb", "LUDB", 12, "human annotations", FF.CONV["ludb"]),
                ("ecg-fiducial-points/qtdb", "qtdb", "QTDB", 2, f"one human annotator (q1c){q2}", FF.CONV["qtdb"]),
                ("ecg-fiducial-points/ptbxl_12sl", "ptbxl", "PTB-XL", 12, "GE 12SL global intervals (PTB-XL+)",
                 FF.CONV["ptbxl"]),
                ("ecg-fiducial-points/ptbxl_unig", "ptbxl", "PTB-XL", 12, "Uni-G global intervals (PTB-XL+)",
                 "G against Uni-G")):
            try:
                rows.append(f"| {txt} {dbver(bench, key)} | {FSHZ[key]:g} | {leads} | {refx} | {conv} |")
            except CATCH as e:
                _fallback(f"the data row {bench}", e)
        if len(rows) == 2:
            raise D.NotAvailable("the databases")
        return "\n".join(rows)

    write(d / "METHODS.md", assemble([
        "# ECG fiducial points: method profiles",
        note(d),
        *data_section(D.APP_FP),
        ("The methods, the data they were scored on, and one profile per method: functions in both languages, inputs "
         "and outputs, training data, strengths and weaknesses tied to the run's numbers, run time, and a call in "
         "Python and MATLAB. Short names as on [the results page](README.md)."),
        """```mermaid
flowchart LR
    X["12-lead ECG (µV)"] --> R["R peaks, beat groups, average beat"]
    R --> C["components: per-beat median, wavedet,<br/>third configuration, average beat, LSIM"]
    C --> F["Bayesian fusion<br/>(human annotations, 12SL or Uni-G)"]
    R -. "same R peaks" .-> E["external: ecg-kit wavedet, NK2; ECGDeli (precomputed)"]
```""",
        (f"Every OSET method is one call of {code(d, 'ecg_delineate_12lead', 'ecg/delineation')} with a different "
         f"`fiducial_source`. {FF.WAVEDET_SENTENCE} {WD_SHIPS[0].upper() + WD_SHIPS[1:]}."),
        ("the methods table", methods_table),
        ("the fusion's calibrations", calibrations_par),
        "**Data.**",
        ("the databases", data_table),
        ("the method profiles", lambda: cards(d)),
        ("**Estimation theory.** Each method is a model-based estimator of the fiducial points; the Cramér–Rao lower "
         "bounds of such estimators, and how they depend on the wave width, the number of beats, the sampling rate, "
         f"the priors and the leads, are derived in {FF.FATTAHI_CITE} (README, Section 5)."),
        "## References",
        (f"- {FF.FATTAHI_2022}.\n"
         "- J. P. Martínez, R. Almeida, S. Olmos, A. P. Rocha and P. Laguna, \"A wavelet-based ECG delineator: "
         "evaluation on standard databases\", IEEE Trans. Biomed. Eng., vol. 51, no. 4, pp. 570–581, 2004, "
         "[doi:10.1109/TBME.2003.821031](https://doi.org/10.1109/TBME.2003.821031).\n"
         "- J. M. Bland and D. G. Altman, \"Agreement between methods of measurement with multiple observations per "
         "individual\", J. Biopharm. Stat., vol. 17, no. 4, pp. 571–582, 2007, "
         "[doi:10.1080/10543400701329422](https://doi.org/10.1080/10543400701329422)."),
    ]))
    write(d / "APPENDIX-agreement.md", assemble([
        "# ECG fiducial points: agreement of every method with every reference",
        note(d),
        *data_section(D.APP_FP),
        ("One column per method: the scatter of method against reference (identity line, the same range on both axes; "
         "top) and the Bland–Altman plot (method − reference against the mean of the two; bottom), the axes shared "
         "within each row, one point per record (the record's median values of the run's per-record table). The "
         "range covers the 0.5–99.5 percentiles of the values; points outside it are not drawn and are counted in "
         "each panel (\"n outside\") and in the caption. The lines are the bias and 95 % limits of agreement of the "
         "scored records (those of the points outside the axes included). The QTDB panels carry the band of two human annotators (QTDB q1c − q2c). LUDB human "
         "annotations first, then QTDB (annotator q1c), then GE 12SL; † OSET fusion (human annotations), "
         "cross-fitted."),
        "## Every method",
        ("the agreement appendix", lambda: need(appendix)),
    ]))

    def ladder_md():
        out = [(f"**{c_lad}.**{FF.LADDER_NOTE['text']} Each panel: the paired ΔRMS against the reference row "
                "named under the figure, on the same records, with its 95 % CI.")]
        for db, f in lad_files:
            base = FF.short(FF.ladder_base(db))
            out.append(fig(d, f, f"Paired RMS change against {base}, {db}") + "\n\n"
                       + f"*Δ = method − {base} (the reference row); {D.FP_DB[db]['label']}, against "
                       + ("the human annotations († on the cross-fitted records).*" if db == "ludb"
                          else f"GE 12SL ({NREC['ptbxl']} {LIST_WORDS['ptbxl']}).*"))
        return "\n\n".join(out)

    def martinez_md():
        step, step_p = FF.wavedet_step()
        mz = FF.martinez_check()
        mz_n = max(v[2] for v in mz.values())
        return (f"The step from the original code (ecg-kit wavedet) to the reimplementation (OSET wavedet) differs by "
                f"at most {step:.1f} ms in that ΔRMS on LUDB ({D.FP_NAME[step_p]}; no paired CI for this pair). On "
                f"all {mz_n} QTDB records (best lead; a check against Martínez et al., not a split) the "
                f"reimplementation's corrections give a pooled T-end SD of {mz['t_offset'][1]:.1f} ms against "
                f"{mz['t_offset'][0]:.1f} ms for the original code, and a QRS-end SD of {mz['qrs_offset'][1]:.1f} "
                f"against {mz['qrs_offset'][0]:.1f} ms ([report]({rep('ecg-fiducial-points/wavedet_martinez')})).")

    def planes_md():
        nk_txt = f" and {M[nk_].short} (the NeuroKit2 variant chosen by the pre-registered rule)" if nk_ else ""
        return (fig(d, lb / "plane_human.png", "Bias-SD planes against human annotations") + "\n\n"
                + f"*Against the LUDB human annotations ({FF.CONV['ludb']}), SD over beats: the fusion, OSET wavedet, "
                f"ecg-kit wavedet{nk_txt}; half-filled: the cross-fitted records; dashed vertical line: where 12SL "
                "lies (mean offset); dashed arc: the q1c−q2c SD on QTDB; dotted: iso-RMS.*"
                + ((" Beyond the axes or unlabeled: " + "; ".join(n_pc) + ".") if n_pc else ""))

    def planes12_md():
        return (fig(d, lb / "plane_12sl.png", "Bias-SD planes against GE 12SL") + "\n\n"
                + f"*Against GE 12SL on PTB-XL {FOLD['ptbxl']}, SD over records; gray cross: Uni-G − 12SL; dashed line: where "
                "the human annotations lie.*" + ((" Beyond the axes or unlabeled: " + "; ".join(n_p12) + ".")
                                                 if n_p12 else ""))

    def all_planes_md():
        return "\n\n".join(fig(d, f, f"Bias-SD planes of every method, {db}") + "\n\n"
                           + f"*{D.FP_DB[db]['label']} ({FF.CONV[db]}), SD {FF.SD_LEVEL[db]}; every method."
                           + (f" Beyond the axes: {'; '.join(nn)}.*" if nn else "*")
                           for db, (f, nn) in all_planes.items())

    def within_md():
        out = []
        for db in ("ludb", "qtdb", "ptbxl"):
            out.append(block(f"{D.FP_DB[db]['label']}: within- and between-record SD", lambda db=db: (
                f"**{D.FP_DB[db]['label']}.** Each cell: SD {FF.SD_LEVEL[db]} / within-record SD / between-record "
                "SD (the run's spread analysis), ms."
                + (" A record has one global value here, so there is no within-record SD (–) and the SD over "
                   "records is the between-record SD." if FF.SD_LEVEL[db] == "over records" else "")
                + f"\n\n{FF.table_within_between(db)}")))
        return "\n\n".join(out)

    def strata_md():
        out = [(f"Pre-registered. Strata: the robust bias / robust SD of the QT error (ms, over record medians) and the "
                f"records, per stratum of the run's record context; fewer than {STRATUM_MIN_RECORDS} records prints \"n too small\"; descriptive. "
                f"Causes: the worst {100 * WORST_SHARE:.0f} % of the matched beats by absolute error for "
                f"{M[FF.REF].short}, each given the first cause that applies in the order {', '.join(CAUSE_ORDER)} "
                f"(\"noise\": the record's signal quality in the lowest {100 * NOISE_QUANTILE:.0f} % of its database), "
                f"one example per cause (seed {FAILURE_SEED}); a likely reference error is kept, never removed.")]
        for db in ("ludb", "ptbxl"):  # QTDB: its strata are the beat classes of its own report
            out.append(f"**Strata, {D.FP_DB[db]['label']}.**\n\n" + block(f"{D.FP_DB[db]['label']} strata",
                                                                          lambda db=db: strata_table(db)))
        for p in FAILURE_POINTS:
            out.append(f"**Failure causes, {D.FP_NAME[p]}.**\n\n" + block(f"the failure causes of the {D.FP_NAME[p]}",
                                                                           lambda p=p: failure_table(p)))
        return "\n\n".join(out)

    def comparisons():
        n = {db: FF.comparisons(db) for db in ("ludb", "crossfit", "qtdb", "ptbxl")}
        return (f"Paired ΔRMS comparisons per table: LUDB {n['ludb']}, cross-fitted {n['crossfit']}, QTDB "
                f"{n['qtdb']}, PTB-XL {n['ptbxl']}. With no true difference anywhere, about "
                f"{stats.expected_by_chance(sum(n.values())):.0f} of these {sum(n.values())} intervals would "
                "exclude 0 by chance.")

    write(d / "LEADERBOARD.md", assemble([
        "# ECG fiducial points: leaderboard (full tables)",
        note(d),
        *data_section(D.APP_FP),
        (f"Generated by `benchmarks.common.pages` from the archived run {D.run_dir().name} (the numbers and "
         f"intervals the run stored; marks by protocol version {PROTO['protocol_version']}). "
         f"{BOLD_RULE} Rows with identical outputs are merged. Short names as on [the results page](README.md)."),
        ("the number of comparisons", comparisons),
        "## Bias-SD planes",
        ("the plane against human annotations", planes_md),
        ("the plane against 12SL", planes12_md),
        ("the planes of every method", all_planes_md),
        "## Paired evidence",
        ("the paired ΔRMS charts", ladder_md),
        ("the wavedet check", martinez_md),
        ("the arrows plane", lambda: fig(d, lb / "q3_arrows_plane.png", "Arrows from OSET per-beat median to each "
                                         "fusion on the bias-SD plane") + f"\n\n*{FF.q3_caption()}.*"),
        "### The fusion against each method",
        ("Paired on the same beats (the run's analyses, `fusion_vs_methods`); the intervals are not adjusted for "
         "the number of comparisons."),
        ("the fusion against each method", fusion_vs_methods_table),
        "### The best against the second",
        ("The lowest-RMS method of each scenario and measure against the next (the run's analyses, "
         "`best_vs_second`), paired on the beats both scored; the intervals are not adjusted for the number of "
         "comparisons, and the lowest of several RMS values is lower than the next partly by selection."),
        ("the best against the second", best_vs_second_table),
        "### Bias-corrected single methods",
        ("Bias correction: each single method minus its per-point robust bias, estimated on the other folds (the "
         "run's analyses, table `calibrated`): the fair contrast for the fusion."),
        ("the bias-corrected single methods", calibrated_table),
        "### Sensitivity analysis: the merge of the per-beat points",
        ("the sensitivity to the merge of the per-beat points", lambda: merge_sensitivity(d)),
        "## Where the references lie relative to each other",
        ("The offsets drawn as dashed lines on the planes, per boundary point (the two calibrations come from "
         "different databases, so convention and population are mixed)."),
        ("the reference offsets", FF.table_references),
        "## Noise",
        ("the noise figure", lambda: fig(d, lb / "robustness_nstdb.png", "Found rate and mean absolute error against "
                                         "the SNR") + f"\n\n*{FF.robust_caption()}. Noise stress test ({NST_SRC} source "
         f"records, {NST_NOISY} noisy records, {NST_SNR} SNR levels); each method against its own clean point, so this "
         "is stability, not accuracy; the CIs resample the noisy records, not subjects.*"),
        "## Strata and failure causes",
        ("the strata and failure causes", strata_md),
        "## Within- and between-record SD",
        ("The SD over beats (LUDB, QTDB) mixes the spread within a record and the spread of the record means; on "
         "PTB-XL a record has one global value, so its SD is over records."),
        ("the within- and between-record SDs", within_md),
        "## Summary tables",
        (f"**LUDB and PTB-XL, every method and measure.** {BOLD_RULE} † cross-fitted, compared with the "
         f"\"{FF.PBM200}\" row under it."),
        ("the LUDB table", lambda: FF.table_main("ludb")),
        ("the PTB-XL table", lambda: FF.table_main("ptbxl")),
        (f"**QTDB ({FF.CONV['qtdb']}).** {BOLD_RULE}"),
        ("the QTDB table", lambda: FF.table_main("qtdb")),
        ("**Se within the CSE tolerance (%) / found rate (%) (n reference marks)** of the five boundary points. Bold "
         "Se: the paired 95 % CI excludes 0 above."),
        ("the Se table", FF.table_se_found),
        "## Run time",
        ("the run-time figure", lambda: fig(d, lb / "time_per_hour.png", "Run time per hour of ECG")
         + f"\n\n*Run time per hour of 12-lead ECG: {HOUR_FACTOR:.0f} × the median time of a {PROTO['window_s']:g} s "
         f"record ({N_TIMING} PTB-XL records, one machine).*"),
        ("the per-database tables", FF.leaderboard_tables),
        "## The fusion's calibrations",
        ("The average offset and SD of each input on the calibration records, the error correlations, the "
         "non-negative minimum-variance weights and the **predicted** fused SD, for the calibrations distributed with "
         "OSET. Summary first:"),
        ("the calibration summary", FF.calibration_brief),
        ("the calibration tables", FF.calibration_tables),
    ]))


# ---------------------------------------------------------------------------------------------- R-peak detection
def rpeak_page():
    d = app_dir(D.APP_RP)
    fg = d / "figures"
    lbq = d / "figures-leaderboard"
    rep = lambda b: real_report(d, b)
    q = S.QRS
    fs_mit = FSHZ.get("mitdb", 360.0)

    def miss_claim():
        p = DS1["pipeline"]
        lud = isinstance(LUQ, Missing) or not LUQ
        lud_all = (not lud) and all(r["se"] == 1 for r in LUQ.values())
        best = max(DS1, key=lambda k: DS1[k]["se"])
        c = (f"{q[best].short} misses the fewest DS1 beats"
             + ("" if lud else ("; on LUDB every detector finds every beat" if lud_all else
                                "; on LUDB see Table 1")))
        others = {k: r for k, r in DS1.items() if k != "pipeline" and D.finite(r["se"])}
        cap = f"OSET 12-lead pipeline misses {100 * (1 - p['se']):.2f} % of the MIT-BIH DS1 beats"
        if "modified_pan_tompkins" in others and p["se"] < 1:
            cap += (f", Pan-Tompkins (OSET) {(1 - others['modified_pan_tompkins']['se']) / (1 - p['se']):.0f} "
                    "times as many")
        return c, cap

    c_miss, cap_miss = safe(miss_claim, "MIT-BIH DS1", 2)
    clipped = draw("missed beats", lambda: FO.fig_qrs_misses(fg / "q1_missed_and_false.png", str(c_miss)))

    def snr_claim():
        ppv0 = {k: qrs_nst(k, "0") for k in q if any(r["detector"] == k for r in D.qrs_scores("nstdb"))}
        ppv0 = {k: r["ppv"] for k, r in ppv0.items() if D.finite(r.get("ppv", math.nan))}
        pk = max(ppv0, key=ppv0.get)
        SNR_TOP["key"] = pk
        return (f"At 0 dB SNR {q[pk].short} has the highest PPV of the detectors",
                "PPV at 0 dB: " + ", ".join(f"{q[k].short} {100 * v:.1f} %" for k, v in
                                            sorted(ppv0.items(), key=lambda x: -x[1]))
                + f"; Se at 0 dB of OSET 12-lead pipeline {100 * P0['se']:.1f} %")

    SNR_TOP = {"key": None}     # the detector Figure 2's title names: drawn in Figure 2 with the headline ones
    c_snr, c_snr_cap = safe(snr_claim, "the R-peak noise stress test", 2)
    snr_keys = draw("Se and PPV against the SNR", lambda: FO.fig_qrs_snr(
        fg / "robustness_snr.png", str(c_snr), also=[SNR_TOP["key"]] if SNR_TOP["key"] else ()))
    snr_all = draw("Se and PPV against the SNR, every detector",
                   lambda: FO.fig_qrs_snr_all(lbq / "robustness_snr_all.png",
                                              "Se and PPV against the SNR, every detector"))

    write(d / "LEADERBOARD.md", assemble([
        "# R-peak detection: every detector",
        note(d),
        *data_section(D.APP_RP),
        ("the SNR figure of every detector", lambda: fig(d, lbq / "robustness_snr_all.png", "Se and PPV against the "
                                                         "SNR for every detector, in groups of four")
         + f"\n\n*Se (top) and PPV (bottom), %, against the signal-to-noise ratio of the MIT-BIH noise stress test "
         f"({NST_SRC} source records, {NST_NOISY} noisy records, 2 leads, {fs_mit:g} Hz; reference: the clean "
         f"records' human beat labels), every detector the run scored ({len(snr_all)}: "
         f"{', '.join(q[k].short for k in snr_all)}) in groups of four; marker: the score at each SNR, slightly "
         "offset in x so that the CI bars do not hide each other; bar: 95 % CI over (record, segment) units, "
         "descriptive. \"clean\": the records without added noise.*"),
        ("the detector table", lambda: f"**Every detector, MIT-BIH DS1 and LUDB.** {FO.qrs_sets_note()}\n\n"
         f"{FO.qrs_table()}"),
    ]))

    def answer():
        p, lk = DS1["pipeline"], DS1["likelihood"]
        txt = (f"The reference is the beat annotations. OSET 12-lead pipeline on MIT-BIH DS1 (2-lead ambulatory "
               f"records, seen during development) finds {ci(p, 'se', 'se_low', 'se_high', 2, scale=100)} % of the "
               f"beats with a PPV of {ci(p, 'ppv', 'ppv_low', 'ppv_high', 2, scale=100)} %; OSET likelihood ENV finds "
               f"{100 * lk['se']:.2f} % ({named('Se', diff_words(100 * lk['d_se'], 100 * lk['d_se_low'], 100 * lk['d_se_high'], 'points', 2))})")
        if "modified_pan_tompkins" in DS1:
            txt += f" and Pan-Tompkins (OSET) {100 * DS1['modified_pan_tompkins']['se']:.2f} %"
        return txt + "."

    def fig1():
        p, pa = DS1["pipeline"], PACED.get("pipeline") if not isinstance(PACED, Missing) else None
        sets = [f"MIT-BIH DS1 ({int(p['records'])} records, 2 leads, {fs_mit:g} Hz)"]
        if pa:
            sets.append(f"the MIT-BIH paced records ({int(pa['records'])})")
        if not isinstance(LUQ, Missing) and LUQ:
            sets.append(f"LUDB ({int(LUQ['likelihood']['records'])} records, 12 leads, {FSHZ['ludb']:g} Hz)")
        return (fig(d, fg / "q1_missed_and_false.png", "Missed beats and false detections per detector", 1) + "\n\n"
                + f"{cap_miss}. Missed beats (100 − Se) and false detections (100 − PPV), % of beats, each in its own "
                f"panel, log scale (0 drawn at the left edge), per database: {', '.join(sets)}; reference: the human "
                "beat labels (MIT-BIH) and the LUDB human QRS annotations grouped into beats. Detectors: OSET 12-lead "
                "pipeline, the R peaks of the delineation chain on all leads; OSET likelihood ENV, EIG and EIG-ENV k, "
                "the likelihood detector with its multilead modes; Pan-Tompkins (OSET), OSET's implementation of the "
                "published method, with and without the refractory period; NeuroKit2's detectors (external, gray "
                "and hollow) where the run scored them. Marker: the score; bar: its 95 % CI; faded: the paired "
                "95 % CI against the reference row includes 0, or the detector has no paired test in this run."
                + (FO.clipped_note(clipped) if isinstance(clipped, list) else ""))

    def table1():
        se_best = max(DS1, key=lambda k: DS1[k]["se"])
        tested = [k for k, r in DS1.items() if k != "pipeline" and D.paired_side(r, "d_ppv") is not None]
        ppv_tie = [k for k in tested if D.paired_side(DS1[k], "d_ppv") == 0]
        c_tab = (f"On DS1 {q[se_best].short} has the highest Se ({100 * DS1[se_best]['se']:.2f} %); in PPV no "
                 f"difference is detected for {len(ppv_tie)} of the {len(tested)} other detectors with a paired test")
        ds1_rb = max(abs(r["r_robust_bias"]) for r in DS1.values() if D.finite(r["r_robust_bias"]))
        return (f"**Table 1. {c_tab}.** Se and PPV (%) with the R-peak timing error (robust statistics). Bold: the "
                "paired 95 % CI against the reference row lies wholly above 0 (not adjusted for the number of "
                "comparisons). Detectors whose stored scores are equal in every column (identical detections) are "
                f"merged. {FO.qrs_sets_note()}\n{FO.qrs_table()}\n\n**R-peak timing.** On DS1 every detector's R "
                f"peak lies within {ds1_rb:.1f} ms of the reference R (robust bias; one sample is "
                f"{1000 / fs_mit:.1f} ms).")

    def fig2():
        return (fig(d, fg / "robustness_snr.png", "Se and PPV against the signal-to-noise ratio", 2) + "\n\n"
                + f"{c_snr_cap}. Se and PPV (%) against the signal-to-noise ratio of the MIT-BIH noise stress test "
                f"({NST_SRC} source records, {NST_NOISY} noisy records, 2 leads, {fs_mit:g} Hz; reference: the clean "
                "records' human beat labels), each in its own panel, for the headline detectors "
                f"({', '.join(q[k].short for k in snr_keys)}); markers are offset slightly in x so that the CI bars "
                f"do not hide each other; bars: 95 % CIs that resample (record, segment) units of {NST_SRC} source "
                "records, not subjects, so they are descriptive. A noisy record is scored on its six whole "
                "two-minute noisy segments (minutes 5 to 27); the last noisy stretch, cut short by the end of the "
                "record after about 66 s, is not scored. Every detector: [the detector comparison](LEADERBOARD.md).")

    def dbs():
        rows = ["| Database | fs (Hz) | Leads | Reference | Data use |", "|---|---|---|---|---|"]
        for bench, key, txt, fs, leads, ref, use in (
                ("ecg-r-peak-detection/mitdb", "mitdb", "MIT-BIH arrhythmia", fs_mit, "2 (ambulatory)",
                 "human beat labels (AAMI EC57)", "DS1: development; paced: in neither DS1 nor DS2; DS2 locked"),
                ("ecg-r-peak-detection/ludb", "ludb", "LUDB", FSHZ.get("ludb", 500.0), "12 (resting)",
                 "human QRS annotations grouped into beats", SEEN),
                ("ecg-r-peak-detection/nstdb", "nstdb", "MIT-BIH noise stress test", fs_mit, "2",
                 "the clean records' beat labels", SEEN)):
            try:
                rows.append(f"| {txt} {dbver(bench, key)} | {fs:g} | {leads} | {ref} | {use} |")
            except CATCH as e:
                _fallback(f"the data row {bench}", e)
        if len(rows) == 2:
            raise D.NotAvailable("the R-peak databases")
        return "\n".join(rows)

    def claims():
        return claims_table([
            lambda: ("Beat detection, 2-lead ambulatory (Table 1, Figure 1)",
                     f"[MIT-BIH DS1]({rep('ecg-r-peak-detection/mitdb')})", int(DS1["pipeline"]["records"]),
                     f"{int(DS1['pipeline']['tp'] + DS1['pipeline']['fn'])} beats", SEEN),
            lambda: ("Paced records, open point", "MIT-BIH paced", int(PACED["pipeline"]["records"]),
                     f"{int(PACED['pipeline']['tp'] + PACED['pipeline']['fn'])} beats", "in neither DS1 nor DS2"),
            lambda: ("Beat detection, resting 12-lead (Table 1, Figure 1)", f"[LUDB]({rep('ecg-r-peak-detection/ludb')})",
                     int(LUQ["likelihood"]["records"]),
                     f"{int(LUQ['likelihood']['tp'] + LUQ['likelihood']['fn'])} beats", SEEN),
            lambda: ("Noise (Figure 2)", f"[noise stress test]({rep('ecg-r-peak-detection/nstdb')})",
                     f"{NST_SRC} ({NST_NOISY} noisy)",
                     f"{int(qrs_nst('pipeline', 'clean')['tp'] + qrs_nst('pipeline', 'clean')['fn'])} beats per SNR",
                     SEEN)])

    def nk_row():
        """The Methods row of the external detectors the run scored (S.QRS entries of the external group)."""
        sets = [rows for rows in (DS1, LUQ) if not isinstance(rows, Missing) and rows]
        ext = [k for k in q if q[k].external and any(k in rows for rows in sets)]
        if not ext:
            return "| External (benchmark-only, not OSET) | none scored in this run | – | – |"
        return (f"| External (benchmark-only, not OSET; never a reference) | {', '.join(q[k].short for k in ext)} | "
                f"`neurokit2.ecg_peaks` (NeuroKit2 {neurokit_peaks.TESTED_VERSION}) | `nk.ecg_peaks(nk.ecg_clean(lead, fs, method), fs, method, "
                "correct_artifacts=False)` on one lead in mV (MLII or II, else the record's first signal); "
                f"[common/external/README.md]({link(d, 'benchmarks/common/external/README.md')}) |")

    text = assemble([
        "# R-peak detection: finding every beat",
        ("Beat detection (Se, PPV) against the beat annotations, and under noise. *How this differs:* R-peak "
         "detection comes **before** the [fiducial points](../ecg-fiducial-points/README.md) and the "
         "[12-lead measurements](../ecg-12lead-measurements/README.md)."),
        note(d),
        *data_section(D.APP_RP),
        "## 0. The answer",
        ("the answer", answer),
        ("the decision tables", lambda: decision(d, [("cardiologists", [3, 4, 5]), ("practical", [1])])),
        "## 1. The reference: beat annotations",
        ("Two kinds of beat annotation are used and scored separately: MIT-BIH's beat labels (2-lead ambulatory; "
         "\"Two cardiologists independently reviewed each recording, correcting beat detections and "
         "classifications\", [PhysioNet](https://physionet.org/content/mitdb/1.0.0/)) and the LUDB human QRS "
         "annotations grouped into beats (12-lead resting)."),
        ("the databases", dbs),
        "## 2. Against the MIT-BIH/LUDB beat annotations",
        ("Figure 1", fig1),
        ("Table 1", table1),
        ("Table 2, the paced records", lambda: "**Table 2. The paced records (open point).**\n\n" + FO.paced_row()),
        "## 3. Where it breaks",
        ("Figure 2", fig2),
        "## 4. Limits, and what each claim rests on",
        ("Every scored record was seen during development; MIT-BIH DS2 (the test list of de Chazal et al.) is locked "
         "until the detectors are frozen."),
        ("the claims table", claims),
        (f"- The noise stress test has {NST_SRC} source records and one noise type.\n"
         "- Pan-Tompkins is OSET's implementation of a published method. The external detectors are NeuroKit2's, "
         "run on one lead with NeuroKit2's own cleaning and defaults (the Methods table below); no other external "
         "detector is compared."),
        "**Methods.**",
        f"""| Group | Short name | Function | Call |
|---|---|---|---|
| OSET 12-lead pipeline (default) | {q['pipeline'].short} | {code(d, 'ecg_delineate_12lead', 'ecg/delineation')} | the R peaks of the delineation chain (`out["r_peaks"]`), all leads |
| OSET likelihood detectors | {q['likelihood'].short}, EIG, EIG-ENV k | {code(d, 'peak_det_likelihood', 'ecg/peak_detection')} | `params=None` (ENV), `{{'MULTILEAD_MODE': 'EIG'}}` or `{{'MULTILEAD_MODE': 'EIG-ENV', 'NUM_EIG_COMPONENTS': k}}` |
| Classical baseline (OSET implementation) | {q['modified_pan_tompkins'].short}, no refractory | {code(d, 'peak_det_modified_pan_tompkins', 'ecg/peak_detection')} | defaults; `refractory=False` for the pre-2026 behavior |
{nk_row()}

```python
from oset.ecg.peak_detection import peak_det_likelihood
_, _, r_peaks, _ = peak_det_likelihood(ecg, fs)   # ecg: channels x samples; r_peaks: 0-based indexes
```

```matlab
[~, ~, r_peaks] = peak_det_likelihood(ecg, fs);   % ecg: channels x samples; r_peaks: 1-based indexes
```""",
        (f"Reports: [MIT-BIH]({rep('ecg-r-peak-detection/mitdb')}), [LUDB]({rep('ecg-r-peak-detection/ludb')}), "
         f"[noise stress test]({rep('ecg-r-peak-detection/nstdb')}); every detector: [the detector comparison](LEADERBOARD.md)."),
    ])
    write(d / "README.md", text)


# -------------------------------------------------------------------------------------- 12-lead measurements
def meas_page():
    d = app_dir(D.APP_MS)
    fg = d / "figures"
    lbf = d / "figures-leaderboard"
    rep = lambda b: real_report(d, b)
    g = lambda r, k: D.num(r[k])
    cen = FO.MEAS_CENTRAL

    def st(e, k, c):
        return D.num(MEAS[(e, k)][c]) if (e, k) in MEAS else math.nan

    def fig_claim():
        with_ed = [e for e in cen if D.finite(st(e, "ecgdeli", "err_rms"))]
        closer = [e for e in with_ed if st(e, "oset_default", "err_rms") < st(e, "ecgdeli", "err_rms")]
        if not with_ed:
            return "The error of each method against 12SL, per central measure"
        return (f"Against 12SL, OSET default has a lower RMS than ECGDeli on {len(closer)} of the {len(with_ed)} "
                "central measures ECGDeli gives")

    c_fig = safe(fig_claim, "the 12-lead measurements")
    draw("measurement forest", lambda: FO.fig_meas_forest(fg / "forest_measurements.png", str(c_fig)))
    agr = {}
    for e, low in (("QT_Int_Global", "qt"), ("QRS_Dur_Global", "qrsdur")):
        agr[e] = draw(f"agreement {e}", lambda e=e, low=low: FO.fig_meas_agreement(
            fg / f"agreement_{low}.png", e, f"{FO.MEAS_NAME[e]}, method against 12SL and Bland–Altman"), 2)
    draw("measurement planes", lambda: FO.fig_meas_planes(lbf / "bias_sd_planes.png"))

    write(d / "LEADERBOARD.md", assemble([
        "# 12-lead ECG measurements: every measure",
        note(d),
        *data_section(D.APP_MS),
        ("One row per measure, one column per method: mean ± SD over records of the error against GE 12SL in the "
         "measure's own unit, with the number of records; the last column is Uni-G − 12SL on the same records where "
         "both programs report the measure. Compare methods within a row only: the rows are different quantities."),
        ("the planes", lambda: fig(d, lbf / "bias_sd_planes.png", "Bias-SD plane of each central measurement against "
                                   "12SL") + "\n\n*One bias–SD plane per central measure, each in its own unit; gray "
         "cross: Uni-G − 12SL; dotted: iso-RMS.*"),
        ("the table of every measure", FO.meas_native_table),
    ]))

    def answer():
        qt, qte = MEAS[("QT_Int_Global", "oset_default")], MEAS.get(("QT_Int_Global", "ecgdeli"))
        txt = ("The reference here is GE 12SL, an algorithm, so every number is concordance, not accuracy. "
               f"{code(d, 'ecg_features_12lead', 'ecg/features')} with its default delineation on PTB-XL {FOLD['meas']}: QT "
               f"{g(qt, 'err_mean'):+.1f} ± {g(qt, 'err_sd'):.1f} ms against 12SL (SD over records)")
        if qte:
            txt += f", ECGDeli {g(qte, 'err_mean'):+.1f} ± {g(qte, 'err_sd'):.1f} ms"
        return (txt + ". The default delineation was calibrated to 12SL on other patients, which favors it on this "
                "reference; against human annotations the "
                "[fiducial-point page](../ecg-fiducial-points/README.md#2-against-human-annotations) applies.")

    def reference():
        ug = D.unig_vs_12sl()
        return ("12SL measures on its own median beat with its own conventions (G), and a second commercial program "
                f"does not agree with it: on the same records Uni-G − 12SL has an SD of {ug['QT']['sd']:.1f} ms on the "
                f"QT and {ug['QRSdur']['sd']:.1f} ms on the QRS duration (the gray band in Figure 1). PTB-XL is used "
                "at 500 Hz only (records500).")

    def db_table():
        md = meta("ecg-12lead-measurements/ptbxl_12sl")
        return ("| Database | fs (Hz) | Leads | Reference | Data use |\n|---|---|---|---|---|\n"
                f"| [PTB-XL]({rep('ecg-12lead-measurements/ptbxl_12sl')}) {md['databases']['ptbxl']['version']} + "
                f"PTB-XL+ {md['databases']['ptbxl_plus']['version']} | {FSHZ['ptbxl']:g} | 12 | GE 12SL measurement "
                f"matrix (G) | {UNSEEN_OF['meas']} |")

    def fig1():
        qt = MEAS[("QT_Int_Global", "oset_default")]
        cap = ("Mean ± SD over records against 12SL, per measure: " + "; ".join(
            f"{FO.MEAS_NAME[e]} " + ", ".join(f"{S.MEAS[k].short.replace('OSET features ', 'OSET ')} "
                                              f"{st(e, k, 'err_mean'):+.1f} ± {st(e, k, 'err_sd'):.1f}"
                                              for k in S.MEAS if D.finite(st(e, k, "err_mean")))
            + " ms" for e in cen if any(D.finite(st(e, k, "err_mean")) for k in S.MEAS)))
        return (fig(d, fg / "forest_measurements.png", "Error of each method against 12SL, per central "
                    "measurement", 1) + "\n\n"
                + f"{cap}. Error, method − GE 12SL, per central measure in its own unit (one panel each). PTB-XL "
                f"{FOLD['meas']}: {int(g(qt, 'n_ref'))} {LIST_WORDS['meas']}, {FSHZ['ptbxl']:g} Hz, not used for calibration; one "
                "value per record; SD over records. Reference: GE 12SL's measurement matrix (PTB-XL+). Methods: OSET "
                "default: `ecg_features_12lead` on the OSET fusion (12SL) delineation (the fusion calibrated to 12SL "
                f"on the {N_TUNE} PTB-XL tuning records); OSET per-beat median: the same on the OSET per-beat median "
                "delineation (untrained); ECGDeli: the PTB-XL+ values (read, not run). Dot: mean; thick bar: ± 1 SD; "
                "caps: 95 % CI of the mean; gray band: Uni-G − 12SL on the same records, mean ± SD; dashed line: zero "
                "error; \"not given\": the method does not report the measure. Measures are never compared with each "
                "other, only methods within a measure. Bias–SD planes: [the full method comparison](LEADERBOARD.md).")

    def table1():
        small = [e for e in cen if min((k for k in S.MEAS if D.finite(st(e, k, "err_sd"))),
                                       key=lambda k: st(e, k, "err_sd")) == "oset_default"]
        return (f"**Table 1. On {len(small)} of the {len(cen)} central measures OSET default has the smallest SD "
                "against 12SL of the scored methods.** Mean ± SD over records of the error against 12SL in the "
                "measure's own unit (n records). Every other measure: [the full method comparison](LEADERBOARD.md).\n\n"
                + FO.meas_native_table(FO.MEAS_CENTRAL))

    def agreement(i, e):
        n_e, names = agr[e]
        f = fg / f"agreement_{'qt' if e == 'QT_Int_Global' else 'qrsdur'}.png"
        return (fig(d, f, f"Scatter and Bland-Altman plots of the {FO.MEAS_NAME[e]} against 12SL", i) + "\n\n"
                + f"*{FO.MEAS_NAME[e]}, PTB-XL {FOLD['meas']}, up to {n_e} records per method ({', '.join(names)}): per "
                "method the scatter against GE 12SL (identity line, the same range on both axes; top) and the "
                "Bland–Altman plot (method − 12SL; bottom) on shared axes, one translucent dot per record (the run's "
                "values table; denser regions read darker). OSET default: ecg_features_12lead on the OSET fusion "
                "(12SL) delineation; OSET per-beat median: the same on the OSET per-beat median delineation; ECGDeli: "
                "the PTB-XL+ values. Lines: the bias and 95 % limits of agreement of the records with a value (those of the "
                "points outside the axes included), each labeled with its value. "
                f"{S.agree_note(f)}.*")

    def qt_share():
        r = MEAS[("QT_Int_Global", "oset_default")]
        return D.share_pct(g(r, "err_records"), g(r, "n_ref"))

    def claims():
        return claims_table([
            lambda: ("Every measurement against GE 12SL (Figures 1 to 3, Table 1)",
                     f"[PTB-XL {FOLD['meas']}]({rep('ecg-12lead-measurements/ptbxl_12sl')})",
                     f"{int(g(MEAS[('QT_Int_Global', 'oset_default')], 'n_ref'))}",
                     # the share from the stored counts: the stored coverage is already rounded (13-11)
                     ("one value per record and entry; QT given on "
                      f"{int(g(MEAS[('QT_Int_Global', 'oset_default')], 'err_records'))} "
                      f"({qt_share():.1f} %)"), UNSEEN_OF["meas"]),
            lambda: ("OSET against ECGDeli (Figure 1, Table 1)", f"PTB-XL {FOLD['meas']}, the common entries",
                     f"QT: {int(g(MEAS[('QT_Int_Global', 'ecgdeli')], 'common_keys'))} records both give",
                     f"{len(FO.common_entries())} entries", UNSEEN_OF["meas"])])

    text = assemble([
        "# 12-lead ECG measurements: the numbers a report prints",
        ("The per-record clinical values computed from the fiducial points (durations, amplitudes in µV, ST levels "
         "and axes) against GE 12SL's measurement matrix. *How this differs:* these are **per-record values** derived "
         "from the [fiducial points](../ecg-fiducial-points/README.md) (times per beat)."),
        note(d),
        *data_section(D.APP_MS),
        "## 0. The answer",
        ("the answer", answer),
        ("the decision tables", lambda: decision(d, [("12sl", [1, 0]), ("practical", [1])])),
        "## 1. The reference: GE 12SL's measurement matrix",
        ("the reference", reference),
        ("the database", db_table),
        "## 2. Against GE 12SL",
        ("Figure 1", fig1),
        ("Table 1", table1),
        "## 3. Agreement and where it breaks",
        ("The scatter shows alignment, bias and spread at once; the Bland–Altman plot beside it shows whether the "
         "error grows with the value."),
        ("Figure 2", lambda: agreement(2, "QT_Int_Global")),
        ("Figure 3", lambda: agreement(3, "QRS_Dur_Global")),
        "## 4. Limits, and what each claim rests on",
        ("the data use of the measurements", lambda: (
            ("Concordance with an algorithm, on validation records not used for calibration; the PTB-XL test list "
             "(fold 10) was scored once for the fiducial points only ([fiducial page, Section 8]"
             "(../ecg-fiducial-points/README.md#8-the-locked-test-pre-registered)), not for these measurements."
             if TEST["dir"] else
             "Concordance with an algorithm, on validation records not used for calibration; the PTB-XL test list "
             "(fold 10) is locked.") if FOLD["meas"] == D.PTBXL_FOLD["validation"] else
            f"Concordance with an algorithm, on PTB-XL {FOLD['meas']}, records not used for calibration.")),
        ("the claims table", claims),
        "- ECGDeli is read from PTB-XL+, never run; some of its definitions differ from 12SL's (stated in the report).",
        "**Methods.**",
        f"""| Group | Short name | What it is |
|---|---|---|
| OSET default | {S.MEAS['oset_default'].short} | `ecg_features_12lead` with the default delineation (OSET fusion (12SL)) |
| OSET component delineation | {S.MEAS['oset_pbm'].short} | the same with OSET per-beat median |
| External comparator | ECGDeli | ECGDeli's measurements as precomputed by PTB-XL+ (read, never run) |

```python
from oset.ecg.features import ecg_features_12lead
f = ecg_features_12lead(ecg_uv, fs, leads)          # ecg_uv: leads x samples (uV)
qt_ms, st80_v2_uv = f["QT_interval_ms"], f["ST80_uV[V2]"]
```

```matlab
[f, info] = ecg_features_12lead(ecg_uv, fs, leads);  % ecg_uv: leads x samples (uV)
qt_ms = f.QT_interval_ms;  st80_v2_uv = f.ST80_uV_V2_;
```""",
        (f"Report: [ptbxl_12sl]({rep('ecg-12lead-measurements/ptbxl_12sl')}); every measure: "
         "[the full method comparison](LEADERBOARD.md)."),
    ])
    write(d / "README.md", text)


# ------------------------------------------------------------------------------------------------- ST level
def st_page():
    d = app_dir(D.APP_ST)
    fg = d / "figures"
    rep = lambda b: real_report(d, b)
    sl = PROTO["st_level"]
    v = lambda k, c: D.num(STR[k][c])

    def claims_of():
        dels = [k for k in ("pbm_st_edb", "avg_st_edb", "wd_st_edb", "lsim_st_edb") if k in STR]
        reads = [k for k in STR if k.startswith("pbm_")]
        dsd_, rsd = [v(k, "err_sd") for k in dels], [v(k, "err_sd") for k in reads]
        dm = [v(k, "err_mean") for k in dels]
        c_fig = (f"Against the EDB human ST annotations every delineator's ST error has an SD of {min(dsd_):.0f} to "
                 f"{max(dsd_):.0f} µV over episode peaks and a mean of {min(dm):+.0f} to {max(dm):+.0f} µV")
        cap_fig = (f"The readings of OSET per-beat median span an SD of {min(rsd):.0f} to {max(rsd):.0f} µV, the "
                   f"delineators (EDB reading) {min(dsd_):.0f} to {max(dsd_):.0f} µV")
        lower = [k for k in STR if k != "pbm_st_edb" and not STR[k]["identical_to"]
                 and D.finite(v(k, "d_rms_high")) and v(k, "d_rms_high") < 0]
        higher = [k for k in STR if k != "pbm_st_edb" and not STR[k]["identical_to"]
                  and D.finite(v(k, "d_rms_low")) and v(k, "d_rms_low") > 0]
        hname = lambda k: FO.ST_SHORT.get(FO.st_label(k, STR[k])[1], FO.st_label(k, STR[k])[1])
        if lower:
            head = f"{len(lower)} rows have a lower RMS than OSET per-beat median"
        elif higher:
            head = (f"No row has a lower RMS than OSET per-beat median; {len(higher)} has a higher one ("
                    + ", ".join(f"{hname(k)}: RMS {diff_words(STR[k]['d_rms'], STR[k]['d_rms_low'], STR[k]['d_rms_high'], 'µV')}"
                                for k in higher) + ")")
        else:
            head = "No difference in RMS is detected against OSET per-beat median for any delineator or reading"
        c_tab = (head + f"; the reading moves the SD over {max(rsd) - min(rsd):.0f} µV, the delineator over "
                 f"{max(dsd_) - min(dsd_):.0f} µV")
        return c_fig, cap_fig, c_tab

    c_fig, cap_fig, c_tab = safe(claims_of, "the ST level", 3)
    nrows = draw("ST forest", lambda: FO.fig_st(fg / "forest_st.png", str(c_fig)))
    n_ag, ag_names = draw("ST agreement", lambda: FO.fig_st_agreement(
        fg / "agreement_st.png", "ST deviation, method against human annotations and Bland–Altman"), 2)
    edb_fs = FSHZ.get("edb", 250.0)

    def answer():
        stk, _stm, _tied = st_tied_fastest()
        r, rk = STR["pbm_st_edb"], STR[stk]
        return (f"The reference is the EDB human ST annotations. {S.ST[stk].short} (for the delineators the "
                "paired ΔRMS interval against OSET per-beat median includes 0, so the direction is unresolved; the "
                f"fastest in this run without an optional dependency is reported), at {int(D.num(r['err_n']))} episode peaks in "
                f"{int(D.num(r['err_records']))} records with the EDB reading (J + {sl['at_ms']:g} ms, J + "
                f"{sl['at_fast_ms']:g} ms above {sl['fast_rate_bpm']:g} bpm): {f1(D.num(rk['err_mean']), 1, True)} ± "
                f"{f1(D.num(rk['err_sd']))} µV (SD over episode peaks). The choice of reading moves the SD more than "
                "the delineator does.")

    def reference():
        md = meta("ecg-st-level/edb")
        return ("\"Two cardiologists worked independently to annotate each record beat-by-beat\"; \"Annotations made "
                "by the two cardiologists were compared, disagreements were resolved by the coordinating group in "
                "Pisa\" ([PhysioNet](https://physionet.org/content/edb/1.0.0/); Taddei et al. 1992). The ST deviation "
                f"is annotated at each episode peak in steps of {sl['reference_step_uv']:g} µV (a quantization of "
                f"step / √12 = {FO.ST_FLOOR:.1f} µV, small against the CI widths below). Read as a line fitted over "
                "the ST segment, the ST level is a case in which a maximum-likelihood estimator reaches the "
                f"Cramér–Rao bound ({FF.FATTAHI_CITE}); the bound itself is not computed here. Database: European ST-T "
                f"database {md['databases']['edb']['version']}, 2 leads, {edb_fs:g} Hz; data use: {SEEN}.")

    def fig1():
        r = STR["pbm_st_edb"]
        st_methods = method_clauses(["per_beat_median", "average", "wavedet", "lsim"])
        return (fig(d, fg / "forest_st.png", "ST error of every delineator and reading", 1) + "\n\n"
                + f"{cap_fig}. ST deviation error, method − EDB human ST annotations (µV). European ST-T database: "
                f"{int(D.num(r['err_records']))} records, {int(D.num(r['err_n']))} episode peaks, 2 leads, "
                f"{edb_fs:g} Hz; SD over episode peaks. One row per delineator and reading ({nrows} rows; OSET fusion "
                "(12SL) gives the ST values of OSET per-beat median and is merged into it). Delineators, read with "
                f"the EDB reading (J + {sl['at_ms']:g} ms, J + {sl['at_fast_ms']:g} ms above {sl['fast_rate_bpm']:g} "
                f"bpm): {st_methods}; none is trained on EDB. The other rows read OSET per-beat median's average beat "
                "with another time or baseline, or are the ST values of `ecg_features_12lead`. Color: the "
                "delineator (EDB-reading rows); gray: the other readings, told apart by marker and name. Dot: mean; "
                "thick bar: ± 1 SD; caps: 95 % CI of the mean; dashed line: zero error.")

    def fig2():
        return (fig(d, fg / "agreement_st.png", "Scatter and Bland-Altman plots of the ST deviation", 2) + "\n\n"
                + f"*ST deviation (µV), European ST-T database, {n_ag} episode peaks per delineator, EDB reading "
                f"({', '.join(ag_names)}; the other rows are in Figure 1 and Table 1): per delineator the scatter "
                "against the EDB human ST annotations (identity line, the same range on both axes; top) and the "
                "Bland–Altman plot (method − human annotations, µV; bottom), on shared axes, one point per episode "
                "peak (the run's values table). Lines: the bias and 95 % limits of agreement of the scored peaks (those of "
                "the points outside the axes included). "
                f"{S.agree_note(fg / 'agreement_st.png')}.*")

    text = assemble([
        "# ST level: ischaemia-relevant ST deviation",
        ("The ST deviation (µV) against the European ST-T database annotations. *How this differs:* one **value per "
         "episode peak**, read from the average beat at a time set by the "
         "[fiducial points](../ecg-fiducial-points/README.md) (the J point)."),
        note(d),
        *data_section(D.APP_ST),
        "## 0. The answer",
        ("the answer", answer),
        ("the decision table", lambda: decision(d, [("cardiologists", [6])])),
        "## 1. The reference: the EDB human ST annotations",
        ("the reference", reference),
        "## 2. Against human annotations",
        ("Figure 1", fig1),
        ("Table 1", lambda: f"**Table 1. {c_tab}.** Every delineator and reading; rows with identical outputs are "
         f"merged. {BOLD_RULE}\n\n{FO.st_table()}"),
        "## 3. Agreement and where it breaks",
        ("Figure 2", fig2),
        "## 4. Limits, and what each claim rests on",
        "Every EDB record was seen during development and no locked ST test set exists; two leads only.",
        ("the claims table", lambda: claims_table([lambda: (
            "ST deviation (Figures 1 and 2, Table 1)", f"[EDB]({rep('ecg-st-level/edb')})",
            int(D.num(STR['pbm_st_edb']['err_records'])), f"{int(D.num(STR['pbm_st_edb']['err_n']))} episode peaks",
            SEEN)])),
        (f"**Methods.** The ST deviation is read by the benchmark from the average beat of each delineator (its J "
         f"point), and by {code(d, 'ecg_features_12lead', 'ecg/features')} (`ST80_uV`, `STJ_uV`, ...). Report: "
         f"[edb]({rep('ecg-st-level/edb')})."),
    ])
    write(d / "README.md", text)


# ---------------------------------------------------------------------------------------- overview, HOW-TO-READ
def overview_rows():
    """The overview's rows: (situation, method, measured error, evidence grade and its basis); a row the run cannot
    fill is graded C."""
    g = lambda r, k: D.num(r[k])

    def human():
        cfq, cfb = CF[("bayes_cardiologists_crossfit", "QT")], CF[(FF.REF, "QT")]
        return (f"QT {msd(cfq)} (SD over beats; {NREC['crossfit']} cross-fitted LUDB records)",
                (f"**A**: QT {dr(cfq)} against OSET per-beat median on the same records (mean "
                 f"{f1(cfb['err_mean'], 1, True)} → {f1(cfq['err_mean'], 1, True)} ms)"))

    def gesl():
        pxq = FF.vs("ptbxl", "bayes", "QT")
        return (f"QT {msd(pxq)} (SD over records; {int(pxq['err_records'])} PTB-XL {FOLD['ptbxl']} records)",
                f"**A**: QT {dr(pxq)} against OSET per-beat median on the same records")

    def unig():
        uq, ag = FF.vs_any("unig", "bayes_unig", "QT")
        return (f"QT {msd(uq)} (SD over records; {int(uq['err_records'])} PTB-XL {FOLD['unig']} records)",
                f"**A**: QT {dr(uq)} against {FF.short(ag)} on the same records")

    def ds1():
        p_ = DS1["pipeline"]
        worst = max((100 * r["d_se_high"] for k, r in DS1.items() if k != "pipeline" and D.finite(r["d_se_high"])),
                    default=math.nan)
        if not D.finite(worst):
            na("a paired Se against another detector")
        return ((f"Se {ci(p_, 'se', 'se_low', 'se_high', 2, scale=100)} %, PPV "
                 f"{ci(p_, 'ppv', 'ppv_low', 'ppv_high', 2, scale=100)} % (MIT-BIH DS1, {int(p_['records'])} records)"),
                (f"**A**: every other detector's Se is lower, paired CI below 0 (largest upper bound {worst:+.2f} "
                 "points)") if worst < 0 else
                f"**B**: the paired Se CIs against the other detectors reach {worst:+.2f} points")

    def stl():
        stk, _stm, sttied = st_tied_fastest()
        sta = STR[stk]
        return (f"{g(sta, 'err_mean'):+.1f} ± {g(sta, 'err_sd'):.1f} µV (SD over episode peaks; EDB)",
                (f"**B**: against OSET per-beat median, "
                 f"{named('RMS', diff_words(sta['d_rms'], sta['d_rms_low'], sta['d_rms_high'], 'µV'))}; the interval also includes 0 for "
                 f"{', '.join(S.ST[k].short for k in sttied if k != stk)}; among the eligible methods without an "
                 f"optional dependency, {S.ST[stk].short} was the fastest in this run"))

    out = []
    for sit, meth, fn in (
            ("QRS and T boundaries, 12 leads, against human annotations", "OSET fusion (human annotations)", human),
            ("Intervals, 12 leads, against GE 12SL", "OSET fusion (12SL), the default", gesl),
            ("Intervals, 12 leads, against Uni-G", "OSET fusion (Uni-G) (benchmark-only)", unig),
            ("Beat detection, 2-lead ambulatory", "OSET 12-lead pipeline", ds1),
            ("ST deviation against human annotations", lambda: S.ST[st_tied_fastest()[0]].short, stl)):
        try:
            meth = meth() if callable(meth) else meth
            a, b = fn()
        except CATCH as e:
            _fallback(f"the overview row {sit}", e)
            a, b = "–", "**C**: not scored in this run"
            meth = "–" if callable(meth) else meth
        out.append((sit, meth, a, b))
    return out


def overview():
    d = app_dir()
    nk_ = nk()
    draw("overview", lambda: FF.fig_overview(d / "figures" / "overview_qt.png", nk_))
    rows = "\n".join(f"| {a} | {b} | {c} | {e} |" for a, b, c, e in overview_rows())

    def fig1():
        band = (f"(a): two human annotators (QTDB q1c − q2c, {FF.IOBS['QT'][3]} records), 0 ± the SD of their "
                "difference" if "QT" in FF.IOBS else "(a): none in this run")
        band += "; (b): Uni-G − 12SL on the same records, mean ± SD" if "QT" in FF.UNIG_VS_12SL else "; (b): none"
        return (fig(d, d / "figures" / "overview_qt.png", "QT error of each method against human annotations and "
                    "against GE 12SL") + "\n\n"
                + "*QT error, method − reference (ms); each panel has its own rows and scale. (a) Against the LUDB "
                f"human annotations (taken across the 12 leads): the LUDB validation half, {NREC['ludb']} records, "
                f"{NBEAT['ludb']} beats, 12 leads, {FSHZ['ludb']:g} Hz, SD over beats; † on the {NREC['crossfit']} "
                f"cross-fitted records. (b) Against GE 12SL's global QT (PTB-XL+): PTB-XL {FOLD['ptbxl']}, "
                f"{NREC['ptbxl']} {LIST_WORDS['ptbxl']}, {FSHZ['ptbxl']:g} Hz, not used for calibration, SD over records. "
                "Methods: "
                f"{method_clauses(['bayes_cardiologists_crossfit', 'bayes', 'per_beat_median', 'wavedet', 'calibrated', 'ecgkit_wavedet', 'ecgdeli', nk_], nk_)}. "
                f"{FOREST_MARKS}. Gray band, {band}.*")

    write(d / "OVERVIEW.md", assemble([
        "# OSET benchmarks: which method, for which reference",
        note(d),
        f"""| Situation | Method | Measured error (mean ± SD) | Evidence |
|---|---|---|---|
{rows}""",
        (f"{GRADES} Every number is a validation number"
         + (f" (the PTB-XL test set, scored once, is in the {TEST_LINK})" if TEST["dir"] else " (no test set has been scored)")
         + "; the full decision tables, with their data use and caveats, are on each page. "
         "[How to read these pages](HOW-TO-READ.md) gives the rules."),
        ("the overview figure", fig1),
        *data_section(None),
        "## The pages",
        ("- [R-peak detection](ecg-r-peak-detection/README.md): finding every beat (Se, PPV), and under noise.\n"
         "- [ECG fiducial points](ecg-fiducial-points/README.md): where each wave starts and ends, against human "
         "annotations, GE 12SL and Uni-G.\n"
         "- [12-lead measurements](ecg-12lead-measurements/README.md): the per-record values a report prints, against "
         "12SL.\n"
         "- [ST level](ecg-st-level/README.md): the ST deviation against the European ST-T database.\n"
         "- [How to read these pages](HOW-TO-READ.md): the rules, colors, data use, who made the references, honesty notes "
         "and the protocol."),
    ]))


def how_to_read_page():
    d = app_dir()
    write(d / "HOW-TO-READ.md", assemble([
        "# How to read the benchmark pages",
        "## The results",
        how_to_read_results(),
        GRADES,
        "## The figures",
        HOW_TO_READ_FIGURES,
        "## How differences are reported",
        SCORING_RULE,
        "## Who made the references",
        ("The references of LUDB, QTDB, EDB and MIT-BIH are called *human annotations* on these pages; GE 12SL and Uni-G "
         "are named as programs. This table quotes what each "
         "database's source says about it, attributed."),
        annotators_table(),
        "## Data use and the test set",
        TUNED,
        splits.markdown(),
        disjoint_statement(),
        "## Honesty notes",
        honesty(),
        "## Protocol in brief",
        (f"See also [the full protocol]({os.path.relpath(BENCH / 'PROTOCOL.md', d)}) (protocol version "
         f"{PROTO['protocol_version']}). Each reference beat is matched one to one to a method beat within "
         f"{PROTO['beat_match_ms']:g} ms; errors are method − reference; every interval is a 95 % percentile interval "
         f"of the {PROTO['bootstrap']['unit']} bootstrap ({PROTO['bootstrap']['resamples']} resamples, seed "
         f"{PROTO['bootstrap']['seed']}); each method is compared with the reference row on the same resampled "
         "records. The seed is fixed, so a rebuild from the same run prints the same intervals and the same marks. "
         f"{MULTIPLICITY} The databases are never merged."),
        "## Where the numbers come from",
        where_from(),
        "## How the pages are made",
        ("From the public folder of the repository: `python -m benchmarks.common.pages --run RUN_DIR` regenerates every page, table and "
         "figure from one run folder of the archive (`python -m benchmarks.run_all --from-archive RUN_DIR` does it "
         "after regenerating the reports). Figures are 7.2 in wide (double column) at 300 dpi; `--pdf` writes a "
         "vector PDF beside each PNG (not committed). The build checks every figure for text collisions, texts "
         "crossing lines or markers, color clashes and the number of colored series, every Markdown table for its "
         "cell count, and every image for a page that shows it."),
    ]))


# ------------------------------------------------------------------------------------------------ the build
FIG_DIRS = ("figures", "figures-leaderboard")
APPS = (D.APP_FP, D.APP_RP, D.APP_MS, D.APP_ST)
PAGES = ("README.md", "LEADERBOARD.md", "METHODS.md", "APPENDIX-agreement.md")


def clean():
    """Remove the generated figures and pages, so that no stale figure or page survives."""
    root = app_dir()
    dirs = [root / "figures"] + [root / a / f for a in APPS for f in FIG_DIRS]
    for p in dirs:
        if p.is_dir():
            for f in list(p.glob("*.png")) + list(p.glob("*.pdf")):
                f.unlink()
    for a in APPS:
        for name in ("METHODS.md", "APPENDIX-agreement.md"):
            if (root / a / name).is_file() and a != D.APP_FP:
                (root / a / name).unlink()


def orphan_images():
    """Every PNG of the pages' figure folders must be shown (a relative Markdown link) by a page of its own folder
    (the root's by the root pages), so that the site build places it on the right page."""
    root = app_dir()
    shown = set()
    for md in WRITTEN:
        for t in re.findall(r"\]\(([^)\s]+\.png)\)", md.read_text(encoding="utf-8")):
            shown.add(((md.parent / t).resolve(), md.parent.resolve()))
    out = []
    homes = [(root / "figures", root)] + [(root / a / f, root / a) for a in APPS for f in FIG_DIRS]
    for folder, home in homes:
        for png in sorted(folder.glob("*.png")) if folder.is_dir() else ():
            if (png.resolve(), home.resolve()) not in shown:
                out.append(str(png.relative_to(root)))
    return out


def reset():
    for x in (S.PROBLEMS, S.CHECKS, S.COLOR_CHECKS, FALLBACKS, TABLE_PROBLEMS, WRITTEN):
        x.clear()
    for x in (S.TITLES, S.AGREE_OUT, S.AGREE_MOVED):
        x.clear()


def where_from():
    """The paragraph of HOW-TO-READ on the source of the numbers: the archived run, and, when the pages read the
    run scored again (pagedata.rescored), that every table is the one of its report."""
    v = PROTO["protocol_version"]
    text = (f"Every number on the pages comes from the archived run {D.run_dir().name}; no method is run to build "
            "them. The marks (bold cells, faded markers, the counts of marked differences) are decided from the "
            f"paired intervals by the rule of protocol version {v}.")
    if D.RESCORED["dir"] is None:
        return text + " The scores and intervals are those the run stored."
    done = sorted(k for k, c in D.RESCORED["rows"].items() if c[1])
    kept = sorted(k for k, c in D.RESCORED["rows"].items() if not c[1])
    text += (" Each per-benchmark report under `results/LATEST/` scores the stored method outputs of that run, and the "
             f"pages read the score tables of those reports ({len(done)} benchmarks, "
             f"{sum(D.RESCORED['rows'][k][0] for k in done)} score rows): every estimate, interval, paired "
             "difference, reference row and stratum on a page is the one its report prints.")
    import oset
    from benchmarks.ecg_fiducial_points.methods import run_settings
    if run_settings(D.run_dir()).get("cluster_exclude_incomplete") is False:
        text += (" The 12-lead delineators ran with `cluster_exclude_incomplete=False`: a beat cut by the start or end of "
                 "the record is clustered and delineated like the others. The function leaves such beats out by default, so "
                 f"pass this argument to reproduce the numbers with OSET v{oset.__version__}.")
    if D.RESCORED["analyses"] is not None:
        text += (" The post-hoc analyses of the pages (the bias-corrected single methods, the fusion against each "
                 "method, the spread decomposition, the patient-clustered intervals) are computed from the run's "
                 "per-beat tables by the same protocol.")
    if kept:
        text += (" Read from the run as stored, because no separate report exists for it: "
                 + ", ".join(f"{a}/{b}" for a, b in kept) + ".")
    return text


def build(run, out=None, quiet=False, test_run=None, rescored=None, analyses=None):
    """Write every page of the run folder `run` under `out` (default benchmarks/), with the sealed run `test_run`
    (the PTB-XL test, scored once) beside it if given; returns the list of problems of the build checks (empty: the
    build passed). `rescored`: a benchmarks folder whose results/LATEST hold the same run scored again from its
    archive by the current protocol (``run_all --from-archive``); the pages then read the score tables of those
    reports entirely (pagedata.rescored) in place of the ones the run stored. `analyses`: the folder of the run's
    post-hoc analyses computed again by the current protocol (``archive_analyses --run RUN --out DIR``), read in
    place of the run's analyses/ folder."""
    reset()
    TEST["dir"] = Path(test_run).expanduser().resolve() if test_run else None
    D.bind(run)
    D.rescored(rescored, analyses)
    OUT["root"] = Path(out).expanduser().resolve() if out else BENCH
    D.ensure_analyses()
    FF.bind()
    bind_numbers()
    clean()
    for page in (fiducial_page, rpeak_page, meas_page, st_page, how_to_read_page, overview):
        page()
    plt.close("all")
    orphans = orphan_images()
    problems = S.PROBLEMS + TABLE_PROBLEMS + [f"orphan image: {o}" for o in orphans]
    if not quiet:
        n_txt = sum(n for _, n in S.CHECKS)
        print(f"pages: {len(WRITTEN)} pages under {OUT['root']}")
        print(f"collision check: {len(S.CHECKS)} figures, {n_txt} text artists")
        print(f"color check: {len(S.COLOR_CHECKS)} figures, {sum(n for _, n in S.COLOR_CHECKS)} method series "
              "(color + marker + fill unique per panel; at most 8 colored)")
        print(f"orphan check: {len(orphans)} images not shown by any page")
        if D.RESCORED["dir"] is not None:
            print(f"re-scored tables (from {D.RESCORED['dir']}):")
            for (app, bench), c in sorted(D.RESCORED["rows"].items()):
                print(f"  {app}/{bench}: {c[0]} rows, " + ("the re-scored table" if c[1] else "THE RUN'S STORED TABLE"))
            print(f"analyses: {D.analyses_dir()}")
        kinds = Counter(k for _, k, _ in FALLBACKS)
        print(f"not available in this run: {len(FALLBACKS)} items ({', '.join(f'{k} {n}' for k, n in kinds.items())})")
        for what, k, msg in FALLBACKS:
            print(f"  - {what}: {k}: {msg}")
        for p in problems:
            print(f"PROBLEM: {p}")
    return problems


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.add_argument("--run", required=True, help="a run folder of the archive ($OSET_BENCH_ARCHIVE/<run_id>)")
    ap.add_argument("--out", default="", help="the root of the pages (default benchmarks/)")
    ap.add_argument("--pdf", action="store_true", help="write a vector PDF beside each PNG")
    ap.add_argument("--test-run", default="", help="the PTB-XL test, scored once, shown beside the validation run "
                    "(fiducial page, Section 8): the sealed run folder, or benchmarks/ for its reports in "
                    "<app>/<bench>/results/TEST/")
    ap.add_argument("--rescored", default="", help="a benchmarks folder whose <app>/<bench>/results/LATEST hold this "
                    "run scored again from its archive (run_all --from-archive): the pages read the score tables "
                    "of those reports entirely (for a run archived before protocol version 3)")
    ap.add_argument("--analyses", default="", help="the folder of the run's post-hoc analyses computed again by "
                    "the current protocol (python -m benchmarks.ecg_fiducial_points.archive_analyses --run RUN "
                    "--out DIR), read in place of RUN/analyses")
    args = ap.parse_args(argv)
    S.PDF["on"] = args.pdf
    problems = build(args.run, args.out or None, test_run=args.test_run or None, rescored=args.rescored or None,
                     analyses=args.analyses or None)
    if problems:
        raise SystemExit(1)
    return 0


if __name__ == "__main__":
    sys.exit(main())
