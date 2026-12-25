"""The publication style of the benchmark pages (benchmarks.common.pages) and their figure types.

One place for the method short names, their order and group, markers and fills (the colours are those of the one
colour table of the suite, benchmarks.common.style.METHOD_COLOR) and the figure types (error-interval chart,
bias-spread plane, scatter + Bland-Altman pairs, curves against SNR, dodged rows), so that every figure of every
application looks the same; and the build checks every figure passes when it is saved (``save``): no two texts
overlap or leave the canvas, no text crosses a line or a marker of its axes, the width is a column width, no two
series of a panel share colour, marker and fill, at most eight coloured methods per panel. The problems are
collected in PROBLEMS; the page generator fails the build when any is left.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""
import logging
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.colors
import matplotlib.patches
import matplotlib.pyplot as plt
import matplotlib.text
import matplotlib.ticker
import matplotlib.transforms
import numpy as np
from matplotlib.lines import Line2D

from benchmarks.common import style

logging.getLogger("fontTools").setLevel(logging.ERROR)

# ONE shared, publication-ready style for every figure (carried into the report code).
# Colour = the individual METHOD: one fixed colour per method, the same on every page, from the validated 8-slot
# palette below (fixed order; adjacent-pair CVD check: worst dE 11.8, normal vision 20.5). The headline methods hold
# the strongest-contrast slots (blue, orange, green, violet, red); methods beyond the eight are a neutral grey and are
# told apart by marker. The family is shown by marker fill: OSET methods filled, external methods (ecg-kit, ECGDeli,
# NeuroKit2) hollow with a thicker edge; a calibrated variant keeps its base colour (hollow marker, dashed bar).
# Four slots fall below 3:1 contrast on white, so a method is always NAMED in text (axis label, direct label or
# legend), never by colour alone; text is never in a series colour. At most eight coloured series per panel; no two
# series of a panel share colour and marker (checked after every savefig).
PALETTE = style.PALETTE_SLOTS
METHOD_GREY = style.GREY  # methods beyond the eight slots (never a reference line)
OSET_BLUE = PALETTE["blue"]
INK = "#191919"           # text, and the references (12SL, Uni-G, the human annotations): neutral, never a hue
MUTED = "#666666"         # secondary text, spines, reference lines
BAND = "#d9d9d9"          # the reference-disagreement band (the only shading allowed)
BAND_LIGHT = "#efefef"
GRID = "#e6e6e6"
EXTERNAL = ("ext", "nk")  # the external families: hollow markers
#: the one colour table (method key -> slot), shared with the per-run report figures
METHOD_COLOR = style.METHOD_COLOR
GROUP_COLOR = {"ref": INK}
SINGLE_IN, DOUBLE_IN = 3.5, 7.2   # printed column widths (in); figures are built at these widths
DPI = 300
LW_DATA, LW_ERR, LW_REF = 1.2, 1.0, 0.8
MS, MS_FUSION = 5.5, 7.5          # marker sizes (pt), with a 0.8 pt white edge
FS_TITLE, FS_LABEL, FS_TICK, FS_NOTE = 9, 8, 7, 7

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
    "mathtext.fontset": "dejavusans",
    "font.size": FS_LABEL, "axes.titlesize": FS_TITLE, "axes.labelsize": FS_LABEL, "xtick.labelsize": FS_TICK,
    "ytick.labelsize": FS_TICK, "legend.fontsize": FS_NOTE, "legend.frameon": False, "legend.handlelength": 1.6,
    "figure.dpi": 100, "savefig.dpi": DPI, "axes.edgecolor": MUTED, "axes.linewidth": 0.6,
    "axes.labelcolor": INK, "axes.titlecolor": INK, "text.color": INK, "xtick.color": MUTED, "ytick.color": MUTED,
    "xtick.labelcolor": INK, "ytick.labelcolor": INK, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5, "xtick.minor.size": 1.5, "ytick.minor.size": 1.5,
    "axes.spines.top": False, "axes.spines.right": False, "axes.grid": False, "grid.color": GRID,
    "grid.linewidth": 0.5, "lines.linewidth": LW_DATA, "lines.markersize": MS, "lines.markeredgewidth": 0.8,
    "axes.titlepad": 4, "axes.labelpad": 2, "figure.constrained_layout.use": True,
    "figure.constrained_layout.h_pad": 0.06, "figure.constrained_layout.w_pad": 0.06, "pdf.fonttype": 42,
})


def mstyle(m, hollow=False, big=None, half=False, faded=False):
    """Marker keywords of a method: OSET filled with a white edge; external (or hollow=True: a calibrated variant)
    hollow with a coloured edge, thicker for the external families; half=True: half-filled (the same method on
    another record set); faded=True: drawn at 35 % opacity (the paired 95 % CI includes 0). The gid names the
    series for the colour-and-marker check."""
    kw = _mstyle(m, hollow, big, half)
    if faded:
        kw["alpha"] = 0.35
    return kw


def _mstyle(m, hollow, big, half):
    big = m.group == "fusion" if big is None else big
    ms = MS_FUSION if big else MS
    if m.marker == "*":
        ms += 2
    if half:
        return {"marker": m.marker, "ms": ms, "mfc": m.color, "mfcalt": "white", "fillstyle": "left", "mec": m.color,
                "mew": 1.0, "color": m.color, "gid": f"{m.key}|half"}
    if hollow or m.external:
        return {"marker": m.marker, "ms": ms, "mfc": "white", "mec": m.color, "mew": 1.3 if m.external else 1.0,
                "color": m.color, "gid": f"{m.key}|{'hollow' if hollow else 'ext'}"}
    return {"marker": m.marker, "ms": ms, "mfc": m.color, "mec": "white", "mew": 0.8, "color": m.color,
            "gid": f"{m.key}|filled"}


def handle(m, hollow=False, label=None, ls="", big=None, half=False, faded=False):
    """A legend key of a method (marker, and a line if ls is given)."""
    kw = mstyle(m, hollow, big, half, faded)
    kw.pop("gid")
    return Line2D([], [], ls=ls, lw=LW_DATA, label=label or m.short, **kw)


def panel_letter(ax, letter):
    """Bold 9 pt panel letter at the top left, outside the axes."""
    ax.annotate(letter, xy=(0, 1), xycoords="axes fraction", xytext=(-3, 5), textcoords="offset points",
                ha="right", va="bottom", fontsize=FS_TITLE, fontweight="bold", color=INK)


def panel_title(ax, text, letter=None):
    ax.set_title(text, loc="left", fontsize=FS_TITLE, color=INK, pad=5)
    if letter:
        panel_letter(ax, letter)


def ref_line(ax, x=None, y=None):
    """A reference line: 0.8 pt dashed grey."""
    if x is not None:
        ax.axvline(x, color=MUTED, lw=LW_REF, ls="--", zorder=1)
    if y is not None:
        ax.axhline(y, color=MUTED, lw=LW_REF, ls="--", zorder=1)


LETTERS = "abcdefghijklmnopqrstuvwxyz"


class Method:
    """A method as every table and figure shows it."""

    def __init__(self, key, short, group, marker, note=""):
        self.key, self.short, self.group, self.marker, self.note = key, short, group, marker, note

    @property
    def color(self):
        slot = METHOD_COLOR.get(self.key)
        if slot:
            return PALETTE.get(slot, METHOD_GREY)
        return GROUP_COLOR.get(self.group, self.group if self.group.startswith("#") else METHOD_GREY)

    @property
    def external(self):
        return self.group in EXTERNAL


def registry(entries):
    """{key: Method} in the given (display) order."""
    return {e[0]: Method(*e) for e in entries}


# ECG delineation: components, then fusion, then external comparators (the order of every table and figure).
DELIN = registry([
    ("wavedet", "OSET wavedet", "comp", "o"),
    ("lsim", "OSET LSIM", "comp", "s"),
    ("per_beat_median", "OSET per-beat median", "comp", "D"),
    ("average", "OSET average beat", "comp", "^"),
    ("bayes", "OSET fusion (12SL)", "fusion", "P"),
    ("bayes_refit_v2", "OSET fusion (12SL, refit)", "fusion", "X"),
    ("bayes_unig", "OSET fusion (Uni-G)", "fusion", "p"),
    ("bayes_cardiologists", "OSET fusion (human annotations)", "fusion", "H"),
    ("bayes_cardiologists_crossfit", "OSET fusion (human annotations, cross-fitted)", "fusion", "*"),
    ("ecgkit_wavedet", "ecg-kit wavedet", "ext", "v"),
    ("ecgkit_wavedet_baseline", "ecg-kit wavedet (baseline removed)", "ext", "H"),
    ("ecgdeli", "ECGDeli", "ext", "h"),
    ("neurokit_dwt", "NeuroKit2 DWT", "nk", "d"),
    ("neurokit_cwt", "NeuroKit2 CWT", "nk", "<"),
    ("neurokit_peak", "NeuroKit2 peak", "nk", "8"),
])
DELIN_GROUPS = {"comp": "OSET components", "fusion": "OSET fusion", "ext": "Academic external", "nk": "NeuroKit2"}

# QRS detection: every detector is OSET's (Pan-Tompkins is OSET's implementation of a published method), so every
# one is in the OSET colour; the default pipeline has the largest marker.
QRS = registry([
    ("likelihood", "OSET likelihood ENV", "comp", "o"),
    ("likelihood_eig", "OSET likelihood EIG", "comp", "s"),
    ("likelihood_eig_env_k1", "OSET likelihood EIG-ENV k=1", "comp", "D"),
    ("likelihood_eig_env_k2", "OSET likelihood EIG-ENV k=2", "comp", "^"),
    ("likelihood_eig_env_k3", "OSET likelihood EIG-ENV k=3", "comp", "v"),
    ("pipeline", "OSET 12-lead pipeline", "fusion", "P"),
    ("modified_pan_tompkins", "Pan-Tompkins (OSET)", "comp", ">"),
    ("modified_pan_tompkins_no_refractory", "Pan-Tompkins, no refractory (OSET)", "comp", "<"),
    ("likelihood_lead_ii", "OSET likelihood, lead II", "comp", "8"),
    ("neurokit_peaks_neurokit", "NeuroKit2 (neurokit)", "nk", "d"),
    ("neurokit_peaks_hamilton2002", "NeuroKit2 Hamilton 2002", "nk", "p"),
    ("neurokit_peaks_engzeemod2012", "NeuroKit2 Engelse-Zeelenberg", "nk", "H"),
    ("neurokit_peaks_christov2004", "NeuroKit2 Christov 2004", "nk", "h"),
    ("neurokit_peaks_elgendi2010", "NeuroKit2 Elgendi 2010", "nk", "X"),
    ("neurokit_peaks_kalidas2017", "NeuroKit2 Kalidas 2017", "nk", "*"),
])
QRS_GROUPS = {"comp": "OSET detectors", "fusion": "OSET 12-lead pipeline (default)", "nk": "NeuroKit2 (external)"}

MEAS = registry([
    ("oset_pbm", "OSET features (per-beat median)", "comp", "D"),
    ("oset_default", "OSET features (default: fusion 12SL)", "fusion", "P"),
    ("ecgdeli", "ECGDeli", "ext", "h"),
])
MEAS_GROUPS = {"comp": "OSET component delineation", "fusion": "OSET default", "ext": "External comparator"}

ST = registry([
    ("wd_st_edb", "OSET wavedet", "comp", "o"),
    ("lsim_st_edb", "OSET LSIM", "comp", "s"),
    ("pbm_st_edb", "OSET per-beat median", "comp", "D"),
    ("avg_st_edb", "OSET average beat", "comp", "^"),
    ("bayes_st_edb", "OSET fusion (12SL)", "fusion", "P"),
])
ST_GROUPS = {"comp": "OSET components", "fusion": "OSET fusion"}


def group_legend(fig, groups, methods=None, loc="lower center", ncol=3, y=0.0, extra=()):
    """Legend outside the data: the groups (colour) and, optionally, the methods (marker)."""
    handles = []
    if methods is None:
        for g, name in groups.items():
            handles.append(Line2D([], [], marker="o", ls="", color=GROUP_COLOR[g], ms=9, label=name))
    else:
        for m in methods:
            handles.append(Line2D([], [], marker=m.marker, ls="", color=m.color, ms=9, label=m.short))
    handles.extend(extra)
    fig.legend(handles=handles, loc=loc, ncol=ncol, frameon=False, bbox_to_anchor=(0.5, y))


def _finite(*v):
    return all(x is not None and not (isinstance(x, float) and math.isnan(x)) for x in v)


# ------------------------------------------------------------------------------------------ the collision check
TITLES = {}      # {resolved png path: the assertion title}; the Markdown prints it above the image
CHECKS = []      # [(png name, number of text artists checked)]
PROBLEMS = []    # ["png: what collides"]; benchmarks.common.pages fails the build if any


def _bb_overlap(a, b, tol=0.5):
    return (min(a.x1, b.x1) - max(a.x0, b.x0) > tol) and (min(a.y1, b.y1) - max(a.y0, b.y0) > tol)


def _texts(fig, renderer):
    """Every visible, non-empty text artist of a figure with its window extent: titles, axis labels, the drawn
    tick labels, legends, annotations, figure texts."""
    ticks, keep = set(), []
    for ax in fig.get_axes():
        for axis in (ax.xaxis, ax.yaxis):
            if not (ax.get_visible() and ax.axison and axis.get_visible()):
                for t in axis.get_major_ticks() + axis.get_minor_ticks():
                    ticks.update((id(t.label1), id(t.label2)))
                continue
            drawn = {id(t) for t in axis._update_ticks()}
            for t in axis.get_major_ticks() + axis.get_minor_ticks():
                for lab in (t.label1, t.label2):
                    ticks.add(id(lab))
                    if id(t) in drawn and lab.get_visible() and lab.get_text().strip():
                        keep.append((lab, f"tick '{lab.get_text()}'"))
    for t in fig.findobj(matplotlib.text.Text):
        if id(t) in ticks or not t.get_visible() or not t.get_text().strip() or t.get_alpha() == 0:
            continue
        keep.append((t, repr(t.get_text()[:48])))
    out = []
    for t, name in keep:
        bb = t.get_window_extent(renderer)
        if bb.width > 0 and bb.height > 0:
            out.append((bb, name))
    return out


def _segments_hit(xy, bb, tol=0.5):
    """Whether the polyline xy (display coordinates, N x 2) enters the box bb (shrunk by tol on each side)."""
    x0, y0, x1, y1 = bb.x0 + tol, bb.y0 + tol, bb.x1 - tol, bb.y1 - tol
    if x1 <= x0 or y1 <= y0 or len(xy) == 0:
        return False
    a, b = xy[:-1], xy[1:]
    ok = np.all(np.isfinite(a), axis=1) & np.all(np.isfinite(b), axis=1)
    a, b = a[ok], b[ok]
    if not len(a):
        return False
    # Liang-Barsky: the part of each segment inside the box
    d = b - a
    t0, t1 = np.zeros(len(a)), np.ones(len(a))
    for p, q in ((-d[:, 0], a[:, 0] - x0), (d[:, 0], x1 - a[:, 0]), (-d[:, 1], a[:, 1] - y0), (d[:, 1], y1 - a[:, 1])):
        with np.errstate(divide="ignore", invalid="ignore"):
            r = q / p
        par = p == 0
        out = par & (q < 0)
        t0 = np.where(~par & (p < 0), np.maximum(t0, r), t0)
        t1 = np.where(~par & (p > 0), np.minimum(t1, r), t1)
        t0 = np.where(out, 2.0, t0)
    return bool(np.any(t0 <= t1))


def _text_box(t, renderer):
    """The drawn box of a text: its frame (bbox patch) when it has one, else its extent."""
    patch = t.get_bbox_patch()
    return patch.get_window_extent(renderer) if patch is not None else t.get_window_extent(renderer)


def _marker_boxes(ln, renderer):
    """The display boxes of the markers of a line (squares of the marker size)."""
    if ln.get_marker() in (None, "None", "", " ") or not ln.get_markersize():
        return []
    xy = ln.get_transform().transform(np.column_stack([ln.get_xdata(orig=False), ln.get_ydata(orig=False)]))
    h = ln.get_markersize() * ln.figure.dpi / 72 / 2
    return [matplotlib.transforms.Bbox.from_extents(x - h, y - h, x + h, y + h) for x, y in xy if np.isfinite(x + y)]


def _hit(t, ax, renderer):
    """'crosses a line' or 'covers a marker' when a line or marker of the axes (zorder > 0) meets the text t."""
    bb = _text_box(t, renderer)
    if bb.width <= 0 or bb.height <= 0:
        return None
    for ln in ax.get_lines():
        if not ln.get_visible() or ln.get_zorder() <= 0 or ln.get_alpha() == 0:
            continue
        if (ln.get_linestyle() not in ("None", "", " ") and ln.get_linewidth() > 0
                and _segments_hit(ln.get_transform().transform(ln.get_xydata()), bb)):
            return "crosses a line"
        if any(_bb_overlap(bb, m) for m in _marker_boxes(ln, renderer)):
            return "covers a marker"
    return None


def line_problems(fig, name, renderer):
    """The texts inside an axes (annotations, labels placed on the data, notes, the bias/LoA box) that a line or a
    marker of the same axes crosses. Lines at zorder <= 0 (background guides: iso-RMS circles) and the lines of
    legends are not checked."""
    out = []
    for ax in fig.get_axes():
        if not ax.get_visible():
            continue
        for t in ax.texts:
            if t.get_visible() and t.get_text().strip():
                h = _hit(t, ax, renderer)
                if h:
                    out.append(f"{name}: text {t.get_text()[:40]!r} {h}")
    return out


#: the gid of a label that is drawn only where it finds free room (an iso-RMS label): save() removes it when the
#: final layout makes it collide, instead of failing the build
OPTIONAL = "optional-label"


def _drop_optional(fig, rounds=5):
    """Remove the optional labels that collide in the final layout (repeated: a removal can move the layout)."""
    for _ in range(rounds):
        fig.canvas.draw()
        r = fig.canvas.get_renderer()
        dropped = False
        for ax in fig.get_axes():
            for t in [t for t in ax.texts if t.get_gid() == OPTIONAL]:
                mine = _text_box(t, r)
                n_same = sum(1 for bb, _ in _texts(fig, r) if _bb_overlap(bb, mine))  # itself, at least
                if _hit(t, ax, r) or n_same > 1:
                    t.remove()
                    dropped = True
        if not dropped:
            return


def check_figure(fig, name):
    """Fail-the-build check: no two text artists overlap, none falls outside the canvas, no line or marker of an
    axes crosses a text placed in it."""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    items = _texts(fig, r)
    W, H = fig.bbox.width, fig.bbox.height
    w_in = fig.get_figwidth()
    if not any(abs(w_in - w) < 0.01 for w in (SINGLE_IN, DOUBLE_IN)):
        PROBLEMS.append(f"{name}: width {w_in:.2f} in is not a column width ({SINGLE_IN} or {DOUBLE_IN} in)")
    for bb, nm in items:
        if bb.x0 < -1 or bb.y0 < -1 or bb.x1 > W + 1 or bb.y1 > H + 1:
            PROBLEMS.append(f"{name}: {nm} falls outside the canvas")
    for i in range(len(items)):
        for j in range(i + 1, len(items)):
            if _bb_overlap(items[i][0], items[j][0]):
                PROBLEMS.append(f"{name}: {items[i][1]} overlaps {items[j][1]}")
    PROBLEMS.extend(line_problems(fig, name, r))
    CHECKS.append((name, len(items)))
    check_series(fig, name)


COLOR_CHECKS = []   # [(png name, number of method series checked)]


def check_series(fig, name):
    """Fail-the-build check of the method series of every axes: no two series (gid 'method|variant', set by mstyle)
    share colour, marker and fill, and at most eight methods carry a palette colour."""
    pal = {matplotlib.colors.to_hex(c) for c in PALETTE.values()}
    n = 0
    for ax in fig.get_axes():
        seen = {}
        for ln in ax.get_lines():
            gid = ln.get_gid() or ""
            if "|" not in gid or len(ln.get_xdata()) == 0:
                continue
            fill = {"filled": "filled", "half": "half"}.get(gid.split("|")[1], "white")
            key = (matplotlib.colors.to_hex(ln.get_color()), ln.get_marker(), fill)
            seen.setdefault(key, set()).add(gid)
        series = set().union(*seen.values()) if seen else set()
        n += len(series)
        for key, gids in seen.items():
            if len(gids) > 1:
                PROBLEMS.append(f"{name}: series {sorted(gids)} share colour {key[0]}, marker {key[1]!r} and fill")
        coloured = {g.split("|")[0] for k, gs in seen.items() if k[0] in pal for g in gs}  # methods, any fill
        if len(coloured) > 8:
            PROBLEMS.append(f"{name}: {len(coloured)} coloured series in one panel (at most 8)")
    COLOR_CHECKS.append((name, n))


def place_label(ax, text, candidates, avoid=(), **kw):
    """Place a label at the first candidate (x, y, ha, va, transform or None for data) whose text lies inside the
    axes and overlaps no other text of the figure; None if every candidate collides (the caller then names it in
    the caption)."""
    fig = ax.figure
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    others = [bb for bb, _ in _texts(fig, r)]
    axbb = ax.get_window_extent(r)
    style = {"fontsize": FS_NOTE, "color": MUTED} | kw
    lines = [ln for ln in ax.get_lines() if ln.get_visible() and ln.get_zorder() > 0 and ln.get_alpha() != 0]
    for x, y, ha, va, tr in candidates:
        t = ax.text(x, y, text, ha=ha, va=va, transform=tr or ax.transData, **style)
        bb = _text_box(t, r)
        inside = axbb.x0 <= bb.x0 and bb.x1 <= axbb.x1 and axbb.y0 <= bb.y0 and bb.y1 <= axbb.y1
        boxes = [matplotlib.transforms.Bbox.from_extents(*ax.transData.transform(a[:2]),
                                                         *ax.transData.transform(a[2:])) for a in avoid]
        hit = any((ln.get_linestyle() not in ("None", "", " ") and ln.get_linewidth() > 0
                   and _segments_hit(ln.get_transform().transform(ln.get_xydata()), bb))
                  or any(_bb_overlap(bb, m) for m in _marker_boxes(ln, r)) for ln in lines)
        if inside and not hit and not any(_bb_overlap(bb, o) for o in others + boxes):
            return t
        t.remove()
    return None


#: write a vector PDF beside each PNG (pages --pdf; for a manuscript, never committed)
PDF = {"on": False}


def save(fig, path, title=None, pdf=None):
    """Save at 300 dpi (PNG for GitHub; with PDF["on"] a vector PDF beside it for the manuscript), record
    the assertion title for the Markdown (no title inside the image) and run the collision check."""
    path = Path(path)
    TITLES[path.resolve()] = title
    path.parent.mkdir(parents=True, exist_ok=True)
    _drop_optional(fig)
    fig.savefig(path, dpi=DPI)
    if PDF["on"] if pdf is None else pdf:
        fig.savefig(path.with_suffix(".pdf"))
    check_figure(fig, path.name)
    plt.close(fig)


def bottom_legend(fig, handles, ncol=3):
    """The one legend of a figure, below the panels, outside the data."""
    fig.legend(handles=handles, loc="outside lower center", ncol=ncol, frameon=False, fontsize=FS_NOTE,
               columnspacing=1.2, handletextpad=0.5)


def legend_cell(ax, handles, ncol=1):
    """The legend in an empty panel cell."""
    ax.axis("off")
    ax.legend(handles=handles, loc="center", ncol=ncol, frameon=False, fontsize=FS_NOTE, handletextpad=0.5)


# --------------------------------------------------------------------------------------- error-interval chart
def error_interval(ax, rows, band=None, show_labels=True, xlabel="", title="", letter=None, clip=3.0, xlim=None,
                   band_label=None):
    """Error-interval (forest) chart of one quantity: one row per method, top to bottom.

    rows = [dict(m=Method, label=str, mean, sd, lo, hi, kind)], kind 'measured' (filled), 'hollow' (another record
    set), 'other' (half-filled: the same method on another record set), 'calibrated' (hollow marker, dashed bar) or a missing mean (the row's 'missing' text is written). Each row:
    a dot at the mean error, a thick bar for mean +- 1 SD and thin caps for the 95 % CI of the mean. band = (lo, hi):
    the reference disagreement, the only shading. A row whose mean lies beyond clip x the median extent of the
    rows is clipped at the edge with its mean +- SD written there. band_label names the band inside the panel, in
    a free row above the methods (placed by place_label; one that finds no place is returned as "band: ...").
    Returns the labels of the clipped rows.
    """
    n = len(rows)
    ok = [r for r in rows if _finite(r.get("mean"), r.get("sd"))]
    if xlim is None:
        ext = [abs(r["mean"]) + r["sd"] for r in ok]
        med = float(np.median(ext)) if ext else 1.0
        keep = [r for r in ok if abs(r["mean"]) <= clip * med] or ok
        lo = min([r["mean"] - r["sd"] for r in keep] + [0.0] + ([band[0]] if band else []))
        hi = max([r["mean"] + r["sd"] for r in keep] + [0.0] + ([band[1]] if band else []))
        pad = 0.06 * (hi - lo or 1.0)
        xlim = (lo - pad, hi + pad)
    x0, x1 = xlim
    span = x1 - x0
    if band:
        ax.axvspan(band[0], band[1], color=BAND, lw=0, zorder=0)
    ref_line(ax, x=0)
    clipped = []
    for i, r in enumerate(rows):
        y = n - 1 - i
        m, kind = r["m"], r.get("kind", "measured")
        if not _finite(r.get("mean"), r.get("sd")):
            ax.text(x0 + 0.02 * span, y, r.get("missing", "not scored"), va="center", ha="left",
                    fontsize=FS_NOTE, color=MUTED)
            continue
        mu, sd = r["mean"], r["sd"]
        if mu > x1 or mu < x0:
            right = mu > x1
            e = x1 if right else x0
            ax.plot(e, y, ls="", marker=">" if right else "<", ms=MS, color=m.color, mec="white", mew=0.8,
                    clip_on=False, zorder=6)
            ax.text(e - 0.035 * span if right else e + 0.035 * span, y, f"{mu:+.0f} ± {sd:.0f}".replace("-", "−"),
                    ha="right" if right else "left", va="center", fontsize=FS_NOTE, color=INK)
            clipped.append(r["label"])
            continue
        a, b = max(mu - sd, x0), min(mu + sd, x1)
        if kind == "calibrated":
            ax.plot([a, b], [y, y], color=m.color, lw=1.4, ls=(0, (3, 1.6)), zorder=3)
        else:
            ax.plot([a, b], [y, y], color=m.color, lw=4.2, alpha=0.30 if kind in ("hollow", "other") else 0.45,
                    solid_capstyle="butt", zorder=3)
        if _finite(r.get("lo"), r.get("hi")):
            ax.plot([r["lo"], r["hi"]], [y, y], color=INK, lw=LW_ERR, zorder=4)
            for c in (r["lo"], r["hi"]):
                ax.plot([c, c], [y - 0.17, y + 0.17], color=INK, lw=LW_ERR, zorder=4)
        ax.plot(mu, y, ls="", zorder=5, **mstyle(m, hollow=kind in ("hollow", "calibrated"), big=r.get("big"),
                                                 half=kind == "other"))
    ax.set_xlim(x0, x1)
    ax.set_ylim(-0.6, n - 0.4 + (1.0 if band and band_label else 0.0))
    ax.set_yticks(range(n))
    ax.set_yticklabels([r["label"] for r in reversed(rows)])
    ax.tick_params(axis="y", length=0, labelleft=show_labels)
    ax.grid(axis="y", color=GRID, lw=0.5)
    ax.set_axisbelow(True)
    ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(nbins=4, steps=[1, 2, 2.5, 5, 10]))
    ax.set_xlabel(xlabel)
    if title or letter:
        panel_title(ax, title, letter)
    if band and band_label:
        yb = n - 0.4 + 0.5
        c = (band[0] + band[1]) / 2
        cands = [(c, yb, "center", "center", None), (band[1] + 0.01 * span, yb, "left", "center", None),
                 (band[0] - 0.01 * span, yb, "right", "center", None), (0.99, 0.99, "right", "top", ax.transAxes),
                 (0.01, 0.99, "left", "top", ax.transAxes)]
        box = {"boxstyle": "square,pad=0.15", "facecolor": BAND, "edgecolor": "none"}
        if place_label(ax, band_label, cands, bbox=box, zorder=7) is None:
            clipped.append(f"band: {band_label}")
    return clipped


def interval_keys(band_label=None, calibrated=True, hollow_label=None):
    """Legend keys of the error-interval chart (in ink, never in a series colour)."""
    g = "#9a9a9a"
    out = [Line2D([], [], color=g, lw=4.2, alpha=0.6, label="mean ± 1 SD (thick bar)"),
           Line2D([], [], color=INK, lw=LW_ERR, marker="|", ms=6, mew=LW_ERR, label="95 % CI of the mean (caps)")]
    if hollow_label:
        out.append(Line2D([], [], ls="", marker="o", ms=MS, mfc="white", mec=INK, mew=1.0, label=hollow_label))
    if calibrated:
        out.append(Line2D([], [], color=g, lw=1.4, ls=(0, (3, 1.6)), marker="o", ms=MS, mfc="white", mec=INK,
                          mew=1.0, label="single method, calibrated (cross-fitted offset)"))
    if band_label:
        out.append(matplotlib.patches.Patch(color=BAND, label=band_label))
    out.append(Line2D([], [], color=MUTED, lw=LW_REF, ls="--", label="zero error"))
    return out


# -------------------------------------------------------------------------------------------- bias-SD plane
def bias_spread(ax, pts, arrows, title="", unit="ms", arcs=(), labels=None, bulk=None, notes=False, xmarks=(),
                small=(), letter=None, rms_labels=True):
    """Bias-spread plane: pts = {Method: (bias, blo, bhi, sd, slo, shi, hollow)}; arrows = [(Method, Method)].

    arcs: [(radius, label)] dashed arcs (e.g. the inter-observer SD); labels: {Method: text} beside each point;
    bulk: the methods that set the axis limits (the others, beyond them, are returned as notes for the caption).
    xmarks: [(x, label)] vertical dashed lines (where the other reference lies; named in the legend).
    small: the methods drawn as small hollow markers without intervals (context, not the story).
    Returns the notes (the points beyond the axes, the arcs and any label that found no free place).
    """
    xm = [x for x, _ in xmarks]
    out_notes = []
    lims = None
    if bulk is not None:
        lim = {m: v for m, v in pts.items() if m in bulk and _finite(v[0], v[3])}
        if lim:
            xs0 = [v for p in lim.values() for v in (p[1], p[2], p[0]) if _finite(v)] + [0.0] + xm
            ys0 = [v for p in lim.values() for v in (p[5], p[3]) if _finite(v)] + [0.0]
            bx0, bx1, by1 = min(xs0), max(xs0), max(ys0)
            pad = 0.1 * (bx1 - bx0 or 1.0)
            bx0, bx1, by1 = bx0 - pad, bx1 + pad, by1 * 1.12
            out = {m for m, v in pts.items() if _finite(v[0], v[3]) and not (bx0 <= v[0] <= bx1 and v[3] <= by1)}
            for m in [m for m in pts if m in out]:  # in the methods' order (a set has no fixed order)
                v = pts[m]
                out_notes.append(f"{m.short} ({v[0]:+.0f}, {v[3]:.0f})")
            pts = {m: (v if m not in out else (math.nan,) * 6 + (v[6],)) for m, v in pts.items()}
            lims = (bx0, bx1, by1)
    for m, (b, blo, bhi, s, slo, shi, hollow) in pts.items():
        if not _finite(b, s):
            continue
        if m in small:
            ax.plot(b, s, ls="", zorder=4, **(mstyle(m, half=True, big=False) | {"ms": MS - 1}))
            continue
        ax.plot([blo, bhi], [s, s], color=m.color, lw=LW_ERR, zorder=3)
        ax.plot([b, b], [slo, shi], color=m.color, lw=LW_ERR, zorder=3)
        ax.plot(b, s, ls="", zorder=5, **mstyle(m, half=hollow))  # half-filled: another record set
    for a, b in arrows:
        if a in pts and b in pts and _finite(pts[a][0], pts[b][0]):
            ax.annotate("", xy=(pts[b][0], pts[b][3]), xytext=(pts[a][0], pts[a][3]),
                        arrowprops={"arrowstyle": "-|>", "color": MUTED, "lw": LW_ERR, "shrinkA": 5, "shrinkB": 6,
                                    "mutation_scale": 8, "connectionstyle": "arc3,rad=0.12"}, zorder=4)
    ref_line(ax, x=0)
    for rad, lab in arcs:
        tt = np.linspace(0, math.pi, 200)
        ax.plot(rad * np.cos(tt), rad * np.sin(tt), color=INK, lw=LW_REF, ls=(0, (4, 2)), zorder=2)
        if lab:
            out_notes.append(f"dashed arc: {lab}")
    for x, _lab in xmarks:
        ax.axvline(x, color=INK, lw=LW_REF, ls="--", zorder=3)
    xs = [v for p in pts.values() for v in (p[1], p[2]) if _finite(v)] + [0.0] + xm
    ys = [v for p in pts.values() for v in (p[4], p[5]) if _finite(v)] + [0.0]
    pad_x = 0.1 * (max(xs) - min(xs) or 1.0)
    x0, x1 = min(xs) - pad_x, max(xs) + pad_x
    y1 = max(ys) * 1.12 or 1.0
    if lims:
        x0, x1, y1 = lims[0], lims[1], lims[2]
    ax.set_xlim(x0, x1)
    ax.set_ylim(0, y1)
    for axis in (ax.xaxis, ax.yaxis):  # round ticks: steps of 1, 2, 5 or 10, no needless decimals
        axis.set_major_locator(matplotlib.ticker.MaxNLocator(nbins=4, steps=[1, 2, 5, 10], integer=True))
    ax.set_xlabel(f"mean error ({unit})")
    ax.set_ylabel(f"SD of the error ({unit})")
    if title or letter:
        panel_title(ax, title, letter)
    # iso-RMS contours (RMS^2 = mean^2 + SD^2): dotted half circles, labelled where a label finds free room
    rmax = math.hypot(max(abs(x0), abs(x1)), y1)
    step = _nice_step(rmax / 4)
    t = np.linspace(0, math.pi, 200)
    rr = []
    r = step
    while r <= rmax * 1.01:
        ax.plot(r * np.cos(t), r * np.sin(t), color="#bdbdbd", lw=0.5, ls=":", zorder=0)
        rr.append(r)
        r += step
    placed = 0
    padx, pady = 0.03 * (x1 - x0), 0.03 * y1
    avoid = [(min(v[1], v[0]) - padx, min(v[4], v[3]) - pady, max(v[2], v[0]) + padx, max(v[5], v[3]) + pady)
             for v in pts.values() if _finite(v[0], v[3]) and _finite(*v[1:6])]
    if rms_labels:
        for r in reversed(rr):
            if placed >= 2:
                break
            cand = []
            for ang in (60, 120, 75, 105, 45, 135):
                xl, yl = r * math.cos(math.radians(ang)), r * math.sin(math.radians(ang))
                if x0 < xl < x1 and 0 < yl < y1:
                    cand.append((xl, yl, "center", "bottom", None))
            t = place_label(ax, f"RMS {r:g}", cand, avoid=avoid, zorder=1)
            if t is not None:
                t.set_gid(OPTIONAL)
                placed += 1
    if rms_labels and not placed:
        out_notes.append(f"dotted: iso-RMS circles every {step:g} {unit}")
    ax.set_axisbelow(True)
    return out_notes


def _nice_step(x):
    """A round step (1, 2 or 5 x 10^k) near x."""
    if x <= 0:
        return 1.0
    e = 10 ** math.floor(math.log10(x))
    return min((m * e for m in (1, 2, 5, 10)), key=lambda v: abs(v - x))


def _edge(values, lo, hi):
    """Values clipped to [lo, hi] and the mask of those that were outside."""
    v = np.asarray(values, float)
    out = (v < lo) | (v > hi)
    return np.clip(v, lo, hi), out


EDGE_COLOR = "#8A8A8A"
EDGE_DIR = {"right": (1, 0), "left": (-1, 0), "top": (0, 1), "bottom": (0, -1)}


def _edge_marks(ax, x, y, xlo, xhi, ylo, yhi):
    """Points beyond the axes: a short thin grey arrow on the edge, pointing outward (no method marker shape)."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    n = 0
    for xi, yi in zip(x, y):
        side = ("right" if xi > xhi else "left" if xi < xlo else "top" if yi > yhi else "bottom" if yi < ylo
                else "")
        if not side:
            continue
        n += 1
        dx, dy = EDGE_DIR[side]
        ax.annotate("", xy=(min(max(xi, xlo), xhi), min(max(yi, ylo), yhi)), xytext=(-6 * dx, -6 * dy),
                    textcoords="offset points", annotation_clip=False, zorder=8,
                    arrowprops={"arrowstyle": "->", "color": EDGE_COLOR, "lw": 0.8, "shrinkA": 0, "shrinkB": 0,
                                "mutation_scale": 6})
    return n


# ------------------------------------------------------------------------------- scatter and Bland-Altman grid
def point_style(n):
    """(marker size in points, opacity) of a scatter of n points: full-size, fairly opaque dots for a few hundred
    records, smaller and more transparent ones as n grows, so that dense regions read darker and every point stays
    visible (100 records: 3.2 pt at 0.70; 1400 records: 1.6 pt at 0.25)."""
    k = math.sqrt(150 / max(n, 1))
    return min(3.2, max(1.6, 3.2 * k * 1.6)), min(0.70, max(0.18, 0.77 * k))


def _points(ax, x, y, color, n):
    ms, alpha = point_style(n)
    ax.plot(x, y, ls="", marker="o", ms=ms, color=color, alpha=alpha, mew=0, rasterized=n > 2000)


HEADER = {"OSET fusion (human annotations, cross-fitted)": ("OSET fusion (human annotations) †",
                                                           "OSET fusion (human ann.) †"),
          "OSET fusion (human annotations)": ("OSET fusion (human annotations)", "OSET fusion (human ann.)"),
          "OSET features (default: fusion 12SL)": ("OSET default", "OSET default"),
          "OSET features (per-beat median)": ("OSET per-beat median", "OSET per-beat median"),
          "OSET fusion (12SL, refit)": ("OSET fusion (12SL, refit)", "OSET fusion (refit)")}
AGREE_OUT = {}   # {resolved png path: (points outside the scatter axes, outside the Bland-Altman axes, points)}
AGREE_MOVED = {}  # {resolved png path: [panel texts that found no free place, written in the caption instead]}


def header(m, narrow=False):
    """The one-line column header of a method: its name only (the role goes in the caption)."""
    full, short = HEADER.get(m.short, (m.short, m.short))
    return short if narrow else full


def _round_range(lo, hi, step):
    return step * math.floor(lo / step), step * math.ceil(hi / step)


def agreement_grid(path, quantity, ref_name, columns, caption_note="", unit="ms",
                   interobserver=None, title=None, level="over records", step=None):
    """One column per method: the scatter (method against reference, identity line, the same range and aspect on x
    and y) in the top row, the Bland-Altman plot below; the axes are shared within each row.

    columns = [(Method, label_suffix, ref_values, method_values, (bias, SD))]; the column header is
    the method name only. The range is the 0.5-99.5 percentile of the reference and method values (and of the
    differences), padded by 5 % and rounded to step (50 units; 10 for a spread under 150). Points beyond it are not
    drawn; their count is noted in each panel ("n outside") and stored in AGREE_OUT for the caption. The bias and
    95 % limits of agreement (mean +- 1.96 SD of the points shown and those outside) are lines in the Bland-Altman
    panel, each labelled with its value at its right end. The points are translucent dots in the method colour, smaller and more transparent for
    large n (point_style), so that dense regions read darker.
    """
    ncol = len(columns)
    narrow = ncol >= 3
    fig, axes = plt.subplots(2, ncol, figsize=(DOUBLE_IN, 4.8), squeeze=False, sharex="row", sharey="row")
    vals = np.concatenate([c[2] for c in columns] + [c[3] for c in columns])
    lo, hi = np.percentile(vals, [0.5, 99.5])
    st = step or (50 if hi - lo >= 150 else 10)
    pad = 0.05 * (hi - lo)
    lo, hi = _round_range(lo - pad, hi + pad, st)
    diffs = np.concatenate([c[3] - c[2] for c in columns])
    dlo, dhi = np.percentile(diffs, [0.5, 99.5])
    dl = max(abs(dlo), abs(dhi)) * 1.05
    dstep = 50 if dl >= 75 else 10 if dl >= 15 else 5
    dl = dstep * math.ceil(dl / dstep)
    n_out = n_out2 = n_all = 0
    for j, col in enumerate(columns):
        m, _suffix, ref, val = col[:4]
        stored = col[4] if len(col) > 4 else None
        ax, bx = axes[0, j], axes[1, j]
        n_all += ref.size
        # scatter: method against reference
        out = (ref < lo) | (ref > hi) | (val < lo) | (val > hi)
        _points(ax, ref[~out], val[~out], m.color, ref.size)
        ax.plot([lo, hi], [lo, hi], color=MUTED, lw=LW_REF, ls="--")
        ax.set_xlim(lo, hi)
        ax.set_ylim(lo, hi)
        ax.set_aspect("equal", adjustable="box")
        ax.locator_params(nbins=4)
        panel_title(ax, header(m, narrow), LETTERS[j])
        ax.set_xlabel(f"{ref_name} ({unit})")
        if j == 0:
            ax.set_ylabel(f"method ({unit})")
        # Bland-Altman: difference against mean
        mean = (ref + val) / 2
        d = val - ref
        bias, sd = stored if stored and _finite(*stored) else (math.nan, math.nan)
        out2 = (mean < lo) | (mean > hi) | (d < -dl) | (d > dl)
        _points(bx, mean[~out2], d[~out2], m.color, ref.size)
        if _finite(bias, sd):
            bx.axhline(bias, color=INK, lw=LW_DATA)
            for z in (-1.96, 1.96):
                bx.axhline(bias + z * sd, color=INK, lw=LW_REF, ls="--")
        ref_line(bx, y=0)
        if interobserver:
            bx.axhspan(-1.96 * interobserver[0], 1.96 * interobserver[0], color=BAND_LIGHT, zorder=0, lw=0)
        bx.set_xlim(lo, hi)
        bx.set_ylim(-dl, dl)
        if _finite(bias, sd):
            fig._ba_lines = [*getattr(fig, "_ba_lines", []), (bx, dl, (bias + 1.96 * sd, bias, bias - 1.96 * sd))]
        bx.set_box_aspect(1)
        bx.locator_params(nbins=4)
        panel_letter(bx, LETTERS[ncol + j])
        bx.set_xlabel(f"mean of the two ({unit})")
        if j == 0:
            bx.set_ylabel(f"method − {ref_name} ({unit})")
        n_out += int(out.sum())
        n_out2 += int(out2.sum())
        AGREE_OUT.setdefault(Path(path).resolve(), {})[m.key] = (int(out.sum()), int(out2.sum()), ref.size)
        fig._agree_notes = [*getattr(fig, "_agree_notes", []), (ax, int(out.sum()), LETTERS[j]),
                            (bx, int(out2.sum()), LETTERS[ncol + j])]

    key = [Line2D([], [], color=MUTED, lw=LW_REF, ls="--", label="identity / zero"),
           Line2D([], [], color=INK, lw=LW_DATA, label="bias"),
           Line2D([], [], color=INK, lw=LW_REF, ls="--", label=f"95 % LoA (mean ± 1.96 SD {level})")]
    if interobserver:
        key.append(matplotlib.patches.Patch(color=BAND_LIGHT, label=interobserver[1]))
    bottom_legend(fig, key, ncol=len(key))
    # The texts in the panels go where no line, marker or other text lies; one that finds no place goes to the
    # caption (agree_note), never over the data.
    corners = lambda a: [(0.03, 0.97, "left", "top", a.transAxes), (0.97, 0.97, "right", "top", a.transAxes),
                         (0.03, 0.03, "left", "bottom", a.transAxes), (0.97, 0.03, "right", "bottom", a.transAxes),
                         (0.5, 0.97, "center", "top", a.transAxes), (0.5, 0.03, "center", "bottom", a.transAxes)]
    moved = AGREE_MOVED.setdefault(Path(path).resolve(), [])
    # the values of the three lines of each Bland-Altman panel, just right of the panel at their level (outside the
    # data, so they never cover a point), pushed apart to one line of text when the lines are close (their order
    # kept); placed once the layout is final
    fig.canvas.draw()
    for bx, dl, values in getattr(fig, "_ba_lines", []):
        gap = (FS_NOTE + 2.0) / (bx.get_window_extent().height * 72 / fig.dpi)
        pos = []
        for v in values:
            if -dl < v < dl:
                f = (v + dl) / (2 * dl)
                pos.append((min(f, pos[-1][0] - gap) if pos else f, v))
        if pos and pos[-1][0] < 0:
            pos = [(f - pos[-1][0], v) for f, v in pos]
        for f, v in pos:
            bx.annotate(f"{v:+.0f}".replace("-", "−"), (1.0, f), xycoords="axes fraction", xytext=(2, 0),
                        textcoords="offset points", ha="left", va="center", fontsize=FS_NOTE, color=INK,
                        annotation_clip=False, zorder=9)
    for a, k, letter in getattr(fig, "_agree_notes", []):
        if place_label(a, f"n outside: {k}", corners(a)[::-1]) is None:
            moved.append(f"{letter}: {k} outside")
    save(fig, path, title)


def agree_note(path):
    """Caption text: the points outside the axes, in total, of an agreement figure."""
    d = AGREE_OUT.get(Path(path).resolve(), {})
    a, b, n = (sum(v[i] for v in d.values()) for i in range(3))
    moved = AGREE_MOVED.get(Path(path).resolve(), [])
    return (f"Outside the axes and not drawn (the range covers the 0.5–99.5 percentiles): {a} of {n} points on the "
            f"scatter plots, {b} on the Bland–Altman plots, counted per panel"
            + (f". Panel notes that found no free place inside their panel: {'; '.join(moved)}" if moved else ""))


# ------------------------------------------------------------------------------------------- curves and rows
def curves_vs_snr(ax, series, ylabel, title="", letter=None):
    """series = [(Method, snr list (dB; None = clean), values, lo, hi)] as lines with CI bars; clean at the right."""
    for i, (m, snr, v, lo, hi) in enumerate(series):
        x = np.array([30.0 if s is None else s for s in snr]) + 0.6 * (i - (len(series) - 1) / 2)  # dodge
        order = np.argsort(x)
        x, v, lo, hi = x[order], np.asarray(v)[order], np.asarray(lo)[order], np.asarray(hi)[order]
        ax.errorbar(x, v, yerr=[v - lo, hi - v], color=m.color, lw=LW_DATA, elinewidth=LW_ERR, capsize=0,
                    label=m.short, **{k: w for k, w in mstyle(m, big=False).items() if k != "color"})
    ticks = [-6, 0, 6, 12, 18, 24, 30]
    ax.set_xticks(ticks)
    ax.set_xticklabels([str(t) for t in ticks[:-1]] + ["clean"])
    ax.set_xlabel("signal-to-noise ratio (dB)")
    ax.set_ylabel(ylabel)
    ax.grid(axis="y", color=GRID, lw=0.5)
    ax.set_axisbelow(True)
    if title or letter:
        panel_title(ax, title, letter)


def dodged_rows(ax, row_labels, methods, values, xlim, log=True, ref_lines=(), xlabel="", title="",
                show_labels=True, center_line=None, spread=0.32, letter=None):
    """One row per item, the methods as offset markers within it (fixed method order, top to bottom).

    values = {(row, method key): (value, lo, hi, filled)}; a value beyond xlim is drawn on the edge (named in the
    caption by the caller). filled False draws a faded marker (a paired CI that includes 0).
    """
    n, k = len(row_labels), len(methods)
    offs = np.linspace(-spread, spread, k) if k > 1 else np.zeros(1)
    lo_x, hi_x = xlim
    for i, row in enumerate(row_labels):
        y0 = n - 1 - i
        for j, m in enumerate(methods):
            v = values.get((row, m.key))
            if v is None or not _finite(v[0]):
                continue
            val, lo, hi, filled = v
            y = y0 - offs[j]
            if val > hi_x or val < lo_x:
                edge = hi_x if val > hi_x else lo_x
                ax.plot(edge, y, ls="", clip_on=False, zorder=6, **(mstyle(m, faded=not filled) | {"ms": MS - 1}))
                continue
            if _finite(lo, hi):
                ax.plot([max(lo, lo_x), min(hi, hi_x)], [y, y], color=m.color, lw=LW_ERR, zorder=4)
            ax.plot(val, y, ls="", zorder=5, **mstyle(m, faded=not filled))
    for x, _lab in ref_lines:
        ax.axvline(x, color=MUTED, lw=LW_REF, ls="--", zorder=1)
    if center_line is not None:
        ax.axvline(center_line, color=INK, lw=LW_REF, zorder=2)
    if log:
        ax.set_xscale("log")
        ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
        ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        ticks = sorted({x for x, _ in ref_lines} | ({center_line} if center_line else set()))
        if ticks:
            ax.set_xticks(ticks)
    ax.set_xlim(lo_x, hi_x)
    ax.set_ylim(-0.5, n - 0.5)
    ax.set_yticks(range(n))
    ax.set_yticklabels(list(reversed(row_labels)) if show_labels else [""] * n)
    ax.tick_params(axis="y", length=0)
    for y in np.arange(n - 1) + 0.5:
        ax.axhline(y, color=GRID, lw=0.5, zorder=0)
    ax.set_xlabel(xlabel)
    if title or letter:
        panel_title(ax, title, letter)
