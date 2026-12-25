"""The figure style of the OSET benchmarks (one style for every report) and the agreement plots.

Every method keeps one colour and one marker in every figure of every section (``METHOD_STYLES``, keyed by the
method's key in config/methods.json; ``method_style``); the colour comes from the one colour table of the suite
(``METHOD_COLOR``, an 8-slot colour-vision-checked palette and a grey; the benchmark pages, benchmarks.common.pagestyle,
read the same table), and each panel or legend also names its method, so identity never rests on colour alone. Figures are
saved as 300-dpi PNG (quantized to a palette to keep the files small; the reports embed it) and as vector PDF next to
it (written by every run; under results/ the PDFs are not committed, see benchmarks/README.md).

``agreement_grid`` draws, per method (rows), a scatter plot of the method against the reference and a Bland-Altman
plot (difference against the mean) with the bias, the 95 % limits of agreement and the floors: the sampling floor
(grey band of +-1.96 x the floor), the inter-observer floor (QTDB second cardiologist against the first, dashed) and
the across-lead offset of the LUDB reference (dotted), where given; the 95 % record-bootstrap intervals of the bias
and of the limits are drawn as bands. ``ecdf_grid`` draws the distribution of the absolute errors per point and
``tolerance_grid`` the sensitivity against the matching tolerance; ``correlation_grid`` the Pearson correlation of
the per-record median errors between methods, one heat map per point (a diverging colour map from -1 to 1);
``forest`` (the one forest plot of every section) a value and its 95 % interval per row (an item: a method, an
option variant), panel (a group or a statistic) and series, ``binned_panels`` statistics against a binned quantity
(e.g. the error against the size of the reference QT). The agreement and ECDF plots take the unit of their values
(``unit``: ms by default, µV for the ST levels and amplitudes).

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import os
import textwrap

import matplotlib

matplotlib.use("Agg")
import matplotlib.lines
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np

from benchmarks.common.stats import LOA_Z

#: The publication palette of every benchmark figure: eight slots in a fixed order (adjacent-pair colour-vision-
#: deficiency check: worst dE 11.8, normal vision 20.5); a method beyond the eight is GREY and told apart by marker.
PALETTE_SLOTS = {"blue": "#257de0", "orange": "#f47230", "aqua": "#00b894", "yellow": "#f2a600",
                 "magenta": "#ee7fac", "green": "#008a17", "violet": "#6a4ce2", "red": "#ec4647"}
PALETTE = tuple(PALETTE_SLOTS.values())
#: the colour of the methods beyond the eight slots (never a reference line)
GREY = "#8c8c8c"
#: THE one colour table of the suite: method key -> palette slot ("grey": GREY), the same in every figure of every
#: page and report (the measurement and ST rows take the colour of their delineation; a variant of a method its
#: base's colour or grey)
METHOD_COLOR = {
    # ECG delineation (fiducial points)
    "per_beat_median": "blue", "ecgkit_wavedet": "orange", "bayes": "green", "bayes_cardiologists_crossfit": "violet",
    "bayes_cardiologists": "violet", "wavedet": "red", "neurokit_dwt": "aqua", "average": "yellow",
    "ecgdeli": "magenta", "lsim": "grey", "bayes_refit_v2": "grey", "ecgkit_wavedet_baseline": "grey",
    "neurokit_cwt": "grey", "neurokit_peak": "grey", "bayes_unig": "grey",
    "fused_points": "blue", "fused_features": "blue", "faithful_raw": "red", "faithful": "red", "port": "red",
    # the measurement and ST-level rows (their delineation's colour)
    "oset_pbm": "blue", "oset_default": "green", "pbm200": "blue",
    "pbm_st_edb": "blue", "avg_st_edb": "yellow", "wd_st_edb": "red", "lsim_st_edb": "grey", "bayes_st_edb": "green",
    # R-peak detection
    "pipeline": "blue", "modified_pan_tompkins": "orange", "likelihood": "green", "likelihood_eig_env_k1": "red",
    "likelihood_eig": "violet", "likelihood_eig_env_k2": "yellow", "likelihood_eig_env_k3": "magenta",
    "modified_pan_tompkins_no_refractory": "aqua", "likelihood_lead_ii": "grey",
    "neurokit_peaks_neurokit": "grey", "neurokit_peaks_hamilton2002": "grey", "neurokit_peaks_engzeemod2012": "grey",
    "neurokit_peaks_christov2004": "grey", "neurokit_peaks_elgendi2010": "grey", "neurokit_peaks_kalidas2017": "grey",
}


def colour_of(key):
    """The colour of a method (METHOD_COLOR; GREY for a method beyond the eight slots or not in the table)."""
    return PALETTE_SLOTS.get(METHOD_COLOR.get(key, "grey"), GREY)


MARKERS = ("o", "s", "^", "D", "v", "P", "X", "*")
CI_ALPHA = 0.18                 # opacity of the confidence bands
TEXT = "#1f1f1f"                # the text ink
MUTED = "#6b6b6b"               # secondary ink: axes, reference lines
FLOOR_FILL = "#e6e6e6"          # the sampling-floor band
PNG_DPI = 300                   # dots per inch of the PNG copies
PNG_COLOURS = 256               # colours of the quantized PNG palette
PANEL_W_IN, PANEL_H_IN = 3.1, 2.9       # in: one panel of a grid (fonts of 8 pt or more at this print size)
FONT_PT = 8.5                   # pt: body text, axis labels
SMALL_PT = 8                    # pt: tick labels, legends, panel notes (the smallest text of a figure)
TITLE_PT = 9                    # pt: panel titles
SUPTITLE_PT = 10                # pt: figure titles
JITTER_SEED = 0                 # seed of the display jitter of values on a sampling grid
MARKER_PT2 = 9                  # pt^2: scatter marker area
MARKER_ALPHA = 0.55             # opacity of the scatter markers
RANGE_PCT = (0.5, 99.5)         # percent: the axis range of a scatter plot, between these percentiles
GRID_COLS = 3                   # count: panels per row of the ECDF and tolerance grids
LEGEND_ROOM = 0.06              # figure fraction kept for the legend below a grid
ECDF_XMAX_MS = 150.0            # ms: the right end of the ECDF axes
BA_YLIM_SD = 3.0                # count of SDs: the Bland-Altman y range covers |bias| + this many SDs ...
BA_YLIM_MIN_MS = 20.0           # ms: ... and at least this

STYLE = {
    "font.family": "DejaVu Sans", "font.size": FONT_PT, "axes.titlesize": TITLE_PT, "axes.labelsize": FONT_PT,
    "xtick.labelsize": SMALL_PT, "ytick.labelsize": SMALL_PT, "legend.fontsize": SMALL_PT, "axes.spines.top": False,
    "axes.spines.right": False, "axes.edgecolor": MUTED, "axes.labelcolor": TEXT, "xtick.color": MUTED,
    "ytick.color": MUTED, "text.color": TEXT, "axes.linewidth": 0.6, "xtick.major.width": 0.6,
    "ytick.major.width": 0.6, "lines.linewidth": 1.0, "pdf.fonttype": 42, "svg.fonttype": "none",
    "savefig.bbox": "tight", "savefig.pad_inches": 0.03, "figure.dpi": 100,
}
plt.rcParams.update(STYLE)


#: method key -> marker of the per-run report figures; the colour is METHOD_COLOR's (colour_of). Every (colour,
#: marker) pair is unique, so a method is told apart by its marker as well as its colour.
METHOD_MARKERS = {
    "bayes": "o", "per_beat_median": "s", "average": "^", "wavedet": "D", "lsim": "v",
    "bayes_refit_v2": "P", "bayes_cardiologists_crossfit": "X", "bayes_cardiologists": "*", "bayes_unig": ">",
    "fused_points": "P", "fused_features": "X", "faithful_raw": "P", "faithful": "X", "port": "*",
    "ecgkit_wavedet": "o", "ecgkit_wavedet_baseline": "s", "neurokit_dwt": "o", "neurokit_cwt": "^",
    "neurokit_peak": "<", "ecgdeli": "h",
    "pipeline": "<", "likelihood": "8", "likelihood_eig": "s", "likelihood_eig_env_k1": "^",
    "likelihood_eig_env_k2": "D", "likelihood_eig_env_k3": "v", "likelihood_lead_ii": "o",
    "modified_pan_tompkins": "D", "modified_pan_tompkins_no_refractory": "v",
    "neurokit_peaks_neurokit": "d", "neurokit_peaks_hamilton2002": "p", "neurokit_peaks_engzeemod2012": "H",
    "neurokit_peaks_christov2004": "x", "neurokit_peaks_elgendi2010": "+", "neurokit_peaks_kalidas2017": "1",
}
#: method key -> (colour, marker): ONE style per method, the same in every figure of every section
METHOD_STYLES = {k: (colour_of(k), m) for k, m in METHOD_MARKERS.items()}


def method_style(key):
    """(colour, marker) of a method: `key` a method key of config/methods.json (METHOD_STYLES; an option variant
    takes the style of its base delineator), the same in every figure of every section. An integer is a series slot
    of one figure (e.g. the points of a forest plot, not methods): PALETTE and MARKERS in order."""
    if isinstance(key, (int, np.integer)):
        return PALETTE[key % len(PALETTE)], MARKERS[key % len(MARKERS)]
    if key in METHOD_STYLES:
        return METHOD_STYLES[key]
    from benchmarks.common import config
    base = {v["key"]: v["base"] for v in config.methods().get("option_variants", [])}.get(key)
    if base:
        return METHOD_STYLES[base]
    raise KeyError(f"no figure style for the method {key!r}: add it to benchmarks/common/style.py, METHOD_STYLES")


def save(fig, folder, name):
    """Save `fig` as folder/name.pdf (vector) and folder/name.png (300 dpi, palette PNG with its dpi in the pHYs
    chunk); returns the two file names."""
    os.makedirs(folder, exist_ok=True)
    pdf, png = os.path.join(folder, name + ".pdf"), os.path.join(folder, name + ".png")
    fig.savefig(pdf)
    fig.savefig(png, dpi=PNG_DPI)
    plt.close(fig)
    try:
        from PIL import Image
        im = Image.open(png).convert("RGB")
        # Quantizing drops the resolution metadata: write it again, so the PNG prints at the figure's size.
        im.quantize(colors=PNG_COLOURS, method=Image.Quantize.MEDIANCUT).save(png, optimize=True,
                                                                               dpi=(PNG_DPI, PNG_DPI))
    except ImportError:         # pillow is a matplotlib dependency; keep the full PNG without it
        pass
    return name + ".pdf", name + ".png"


def agreement_grid(rows, unit_label, ref_label, floors=None, title=None, jitter_ms=0.0, unit="ms",
                   ba_min=BA_YLIM_MIN_MS):
    """Scatter and Bland-Altman plots, one row per method.

    Parameters
    ----------
    rows : list of (label, index, pairs[, ci])
        The method's label, its slot index (colour and marker), an n x 2 array of (reference, method) values and,
        optionally, the record-bootstrap intervals {'mean', 'loa_lo', 'loa_hi': (low, high)} drawn as bands.
    unit_label : str
        The quantity and its unit, e.g. "QT interval (ms)".
    ref_label : str
        The reference, e.g. "cardiologists (LUDB)".
    floors : dict, optional
        "sampling" (ms, the floor of one value), "interobserver" (ms, SD of the second cardiologist minus the first)
        and "spread" (ms, the expected offset of an across-lead extreme reference), each optional.
    title : str, optional
        Figure title.

    jitter_ms : float, optional
        Values on a sampling grid are drawn with a uniform jitter of +/- jitter_ms / 2 (display only), so points on
        the same grid value do not hide each other; the statistics use the values as they are.
    unit : str, optional
        The unit of the values and of the floors ("ms" by default; e.g. "µV" for ST levels), printed on the axes.
    ba_min : float, optional
        The least half-range of the Bland-Altman y axis, in `unit` (BA_YLIM_MIN_MS ms by default).

    Returns
    -------
    matplotlib.figure.Figure
    """
    floors = floors or {}
    rows = [r for r in rows if len(r[2])]
    fig, axs = plt.subplots(max(1, len(rows)), 2, figsize=(2 * PANEL_W_IN, PANEL_H_IN * max(1, len(rows))),
                            squeeze=False)
    rng = np.random.default_rng(JITTER_SEED)

    def clipped(ax, x, y, xl, yl, col, mk):
        """Points inside the axes as filled markers; points outside drawn hollow on the edge; returns their count."""
        xc, yc = np.clip(x, *xl), np.clip(y, *yl)
        out = (xc != x) | (yc != y)
        ax.scatter(xc[~out], yc[~out], s=MARKER_PT2, marker=mk, color=col, alpha=MARKER_ALPHA, lw=0, zorder=2)
        ax.scatter(xc[out], yc[out], s=MARKER_PT2, marker=mk, facecolor="none", edgecolor=col, lw=0.6, zorder=2,
                   clip_on=False)
        return int(out.sum())

    allp = np.vstack([np.asarray(r[2], float) for r in rows]) if rows else np.zeros((0, 2))
    lo, hi = (np.percentile(allp, RANGE_PCT) if allp.size else (0.0, 1.0))
    pad = 0.04 * (hi - lo or 1.0)
    lo, hi = lo - pad, hi + pad
    for i, row in enumerate(rows):
        label, idx, p = row[:3]
        ci = row[3] if len(row) > 3 else {}
        p = np.asarray(p, float)
        col, mk = method_style(idx)
        x, y = p[:, 0], p[:, 1]
        d, m = y - x, (x + y) / 2.0
        b, sd = float(d.mean()), float(d.std(ddof=1)) if d.size > 1 else 0.0
        jx, jy = (rng.uniform(-jitter_ms / 2, jitter_ms / 2, (2, x.size)) if jitter_ms else (0.0, 0.0))
        ax = axs[i][0]
        ax.plot([lo, hi], [lo, hi], color=MUTED, lw=0.6, zorder=1)
        k = clipped(ax, x + jx, y + jy, (lo, hi), (lo, hi), col, mk)
        ax.set_xlim(lo, hi)
        ax.set_ylim(lo, hi)
        ax.set_aspect("equal", adjustable="box")
        r = float(np.corrcoef(x, y)[0, 1]) if d.size > 2 and np.std(x) > 0 and np.std(y) > 0 else float("nan")
        ax.set_title(f"{label}\nn = {d.size}, r = {r:.2f}" + (f"; {k} outside (hollow)" if k else ""),
                     loc="left", fontsize=SMALL_PT)
        ax.set_ylabel(f"method ({unit})")
        ax.set_xlabel(f"reference ({unit}): {ref_label}" if i == len(rows) - 1 else "")
        ax = axs[i][1]
        lim = max(BA_YLIM_SD * sd + abs(b), ba_min)
        if floors.get("sampling"):
            f = LOA_Z * floors["sampling"]
            ax.axhspan(-f, f, color=FLOOR_FILL, lw=0, zorder=0)
        if floors.get("interobserver"):
            for s in (-1, 1):
                ax.axhline(s * LOA_Z * floors["interobserver"], color=MUTED, lw=0.7, ls=(0, (4, 2)), zorder=1)
        if floors.get("spread") is not None:
            ax.axhline(floors["spread"], color=MUTED, lw=0.8, ls=(0, (1, 1.5)), zorder=1)
        ax.axhline(0, color=MUTED, lw=0.5, zorder=1)
        k = clipped(ax, m + (jx + jy) / 2 if jitter_ms else m, d + (jy - jx) if jitter_ms else d, (lo, hi),
                    (-lim, lim), col, mk)
        for v, ls in ((b, "-"), (b - LOA_Z * sd, (0, (3, 1.5))), (b + LOA_Z * sd, (0, (3, 1.5)))):
            ax.axhline(v, color=col, lw=0.9, ls=ls, zorder=3)
        for key in ("mean", "loa_lo", "loa_hi"):
            c = ci.get(key)
            if c and all(np.isfinite(c)):
                ax.axhspan(c[0], c[1], color=col, alpha=CI_ALPHA, lw=0, zorder=1)
        ax.set_ylim(-lim, lim)
        ax.set_xlim(lo, hi)
        ax.set_title(f"bias {b:+.1f} {unit}\n95 % LoA {b - LOA_Z * sd:+.1f} to {b + LOA_Z * sd:+.1f} {unit}"
                     + (f"; {k} outside (hollow)" if k else ""), loc="left", fontsize=SMALL_PT)
        ax.set_ylabel(f"method − reference ({unit})")
        ax.set_xlabel(f"mean of method and reference ({unit})" if i == len(rows) - 1 else "")
    if rows:
        notes = []
        if floors.get("sampling"):
            notes.append(f"grey band: ±1.96 × {floors.get('sampling_name', 'sampling floor')} "
                         f"({floors['sampling']:.2f} {unit})")
        if floors.get("interobserver"):
            notes.append(f"dashed: ±1.96 × inter-observer SD ({floors['interobserver']:.1f} ms, QTDB q2c − q1c)")
        if floors.get("spread") is not None:
            notes.append(f"dotted: across-lead offset of the reference ({floors['spread']:+.1f} ms)")
        notes.append("coloured lines: bias and 95 % limits of agreement; coloured bands: their 95 % record-bootstrap "
                     "intervals")
        if jitter_ms:
            notes.append(f"points jittered by ±{jitter_ms / 2:g} {unit} for display")
        fig.text(0.5, 0.0, "; ".join(notes), ha="center", va="top", fontsize=SMALL_PT, color=MUTED, wrap=True)
    fig.suptitle(f"{title}: {unit_label}" if title else unit_label, fontsize=SUPTITLE_PT, y=1.0)
    fig.tight_layout(w_pad=1.5)
    return fig


def bar_panel(labels, indices, values, errors, ylabel, title=None):
    """A horizontal dot plot with intervals (e.g. time per record, median and IQR), one row per method."""
    fig, ax = plt.subplots(figsize=(2 * PANEL_W_IN, 0.35 * len(labels) + 0.8))
    for j, (lab, idx, v, e) in enumerate(zip(labels, indices, values, errors)):
        col, mk = method_style(idx)
        ax.errorbar(v, j, xerr=np.asarray(e, float).reshape(2, 1), fmt=mk, color=col, ms=5, lw=1.2, capsize=0)
    ax.set_yticks(range(len(labels)))
    ax.set_yticklabels(labels)
    ax.set_ylim(len(labels) - 0.5, -0.5)
    ax.set_xscale("log")
    ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
    ax.xaxis.set_minor_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
    ax.set_xlabel(ylabel)
    if title:
        ax.set_title(title)
    fig.tight_layout()
    return fig


def _grid(n):
    cols = min(n, GRID_COLS)
    rows = int(np.ceil(n / cols))
    fig, axs = plt.subplots(rows, cols, figsize=(PANEL_W_IN * cols, PANEL_H_IN * rows), squeeze=False)
    for ax in axs.ravel()[n:]:
        ax.set_visible(False)
    return fig, axs.ravel()


def _legend(fig, axs):
    h, lab = axs[0].get_legend_handles_labels()
    fig.tight_layout(rect=(0, LEGEND_ROOM, 1, 1))
    fig.legend(h, lab, frameon=False, loc="lower center", ncol=min(len(lab), GRID_COLS))


def ecdf_grid(panels, title=None, xmax_ms=ECDF_XMAX_MS, unit="ms"):
    """Empirical distribution of |error| per point: panels = [(point label, [(label, index, abs errors)])];
    `xmax_ms` the right end of the axes and `unit` the unit of the errors ("ms" by default, e.g. "µV")."""
    fig, axs = _grid(len(panels))
    for ax, (pt, curves) in zip(axs, panels):
        for label, idx, e in curves:
            e = np.sort(np.asarray(e, float))
            if not e.size:
                continue
            col, _ = method_style(idx)
            ax.step(e, np.arange(1, e.size + 1) / e.size, where="post", color=col, lw=1.0, label=label)
        ax.set_xlim(0, xmax_ms)
        ax.set_ylim(0, 1)
        ax.set_title(pt, loc="left", fontsize=TITLE_PT)
        ax.set_xlabel(f"|error| ({unit})")
        ax.set_ylabel("share of pairs")
    _legend(fig, axs)
    if title:
        fig.suptitle(title, fontsize=SUPTITLE_PT, y=1.0)
    return fig


def tolerance_grid(panels, title=None, marks=None):
    """Sensitivity (%) against the tolerance (ms) with 95 % bands: panels = [(point label, [(label, index, tol, se,
    se_low, se_high)])]; marks {point label: ms} draws a vertical line (e.g. the CSE tolerance)."""
    fig, axs = _grid(len(panels))
    marks = marks or {}
    for ax, (pt, curves) in zip(axs, panels):
        for label, idx, tol, se, lo, hi in curves:
            col, mk = method_style(idx)
            ax.plot(tol, 100 * np.asarray(se, float), color=col, marker=mk, ms=3, lw=1.0, label=label)
            ax.fill_between(tol, 100 * np.asarray(lo, float), 100 * np.asarray(hi, float), color=col,
                            alpha=CI_ALPHA, lw=0)
        if pt in marks:
            ax.axvline(marks[pt], color=MUTED, lw=0.8, ls=(0, (3, 2)))
        ax.set_ylim(0, 100)
        ax.set_title(pt, loc="left", fontsize=TITLE_PT)
        ax.set_xlabel("tolerance (ms)")
        ax.set_ylabel("Se (%)")
    _legend(fig, axs)
    if title:
        fig.suptitle(title, fontsize=SUPTITLE_PT, y=1.0)
    return fig


#: the colour map of the correlation matrices: a diverging, colour-blind-safe map centred on 0
CORR_CMAP = "PuOr_r"
CORR_LABEL_CHARS = 28           # characters: a method label is cut to this length on the matrix axes


def correlation_grid(panels, labels, title=None):
    """Pearson correlation matrices of the per-record median errors between methods, one panel per point:
    panels = [(point label, matrix (methods x methods, NaN where undefined), records n)]; labels: the method labels
    (rows and columns, in order). Each cell prints its r; the colour runs from -1 to 1."""
    fig, axs = _grid(len(panels))
    short = [lb if len(lb) <= CORR_LABEL_CHARS else lb[:CORR_LABEL_CHARS - 1] + "…" for lb in labels]
    im = None
    for ax, (pt, mat, n) in zip(axs, panels):
        mat = np.asarray(mat, float)
        im = ax.imshow(np.ma.masked_invalid(mat), cmap=CORR_CMAP, vmin=-1, vmax=1)
        for i in range(mat.shape[0]):
            for j in range(mat.shape[1]):
                if np.isfinite(mat[i, j]):
                    ax.text(j, i, f"{mat[i, j]:.2f}", ha="center", va="center", fontsize=SMALL_PT,
                            color="white" if abs(mat[i, j]) > 0.6 else TEXT)
        ax.set_xticks(range(len(short)))
        ax.set_yticks(range(len(short)))
        ax.set_xticklabels(short, rotation=60, ha="right")
        ax.set_yticklabels(short)
        ax.set_title(f"{pt} ({n} records)", loc="left", fontsize=TITLE_PT)
        ax.spines[:].set_visible(False)
    if im is not None:
        fig.colorbar(im, ax=axs, shrink=0.6, label="Pearson r of the per-record median errors")
    if title:
        fig.suptitle(title, fontsize=SUPTITLE_PT, y=1.0)
    return fig


#: the geometry of a forest plot
FOREST_STEP = 0.16              # rows: the vertical offset between the series of one row of a forest plot
FOREST_PANEL_IN = 1.4           # in: the title, axis and legend room of one row of forest panels
FOREST_LEGEND_IN = 0.35         # in: the room of the legend under a forest plot
FOREST_ROW_IN = 0.26            # in: the height of one row of a forest plot
FOREST_LABEL_IN = 2.4           # in: the room of the row labels, left of the first column of panels
FOREST_LABEL_CHARS = 60         # characters: a row label is cut to this length
FOREST_XLABEL_CHARS = 40        # characters: an axis label longer than this wraps (one panel's width at FONT_PT)


def forest(panels, labels, series=None, xlabel="", title=None, cols=None, row_styles=None, note=None):
    """The forest plot of every section: one panel per group (e.g. a database or a statistic), one row per item
    (e.g. a method or an option variant), one marker with its 95 % interval per (row, series).

    Parameters
    ----------
    panels : list of (title, {(row index, series index): (value, low, high, marked)}[, xlabel[, ref]])
        `marked`: the value is significant (filled marker); else hollow. A panel's own x label (with its unit)
        replaces `xlabel`; `ref` is its vertical reference line (default 0; None: none).
    labels : list of str
        The row labels (top to bottom).
    series : list of str or None
        The series labels (the legend; series i takes the series slot i of ``method_style``). None: one series per
        row coloured by `row_styles` (no legend).
    xlabel : str
        The quantity and its unit, e.g. "ΔRMS, variant − base (ms)".
    cols : int or None
        Panels per row (None: all in one row); the rows of panels share the row labels.
    row_styles : list or None
        The style key of each row (``method_style``: a method key), used when `series` is None, so a method keeps
        its colour of every other figure.
    note : str or None
        A note printed under the panels.

    Returns
    -------
    matplotlib.figure.Figure
    """
    n = max(1, len(labels))
    cols = cols or len(panels)
    nrow = -(-len(panels) // cols)
    fig, axs = plt.subplots(nrow, cols, figsize=(FOREST_LABEL_IN + PANEL_W_IN * cols,
                                                 (FOREST_ROW_IN * n + FOREST_PANEL_IN) * nrow),
                            squeeze=False, sharey=True)
    for ax in axs.ravel()[len(panels):]:
        ax.set_visible(False)
    nser = len(series) if series else 1
    off = (np.arange(nser) - (nser - 1) / 2) * FOREST_STEP
    for ax, panel in zip(axs.ravel(), panels):
        pt, vals = panel[:2]
        ref = panel[3] if len(panel) > 3 else 0.0
        if ref is not None:
            ax.axvline(ref, color=MUTED, lw=0.7, zorder=1)
        for (i, j), (v, lo, hi, mk) in vals.items():
            if not np.isfinite(v):
                continue
            col, mark = method_style(j if series else row_styles[i])
            y = i + off[j if series else 0]
            if np.isfinite(lo) and np.isfinite(hi):
                ax.plot([lo, hi], [y, y], color=col, lw=1.2, zorder=2, solid_capstyle="butt")
            first = series and i == min(r for r, s in vals if s == j)
            ax.plot([v], [y], marker=mark, ms=4.5, color=col, mfc=col if mk else "white", mew=0.9, ls="none",
                    zorder=3, label=series[j] if first else None)
        if pt:
            ax.set_title(pt, loc="left", fontsize=TITLE_PT)
        # A long axis label wraps to the panel's width (a panel is PANEL_W_IN wide).
        ax.set_xlabel(textwrap.fill(panel[2] if len(panel) > 2 and panel[2] else xlabel, FOREST_XLABEL_CHARS))
        ax.set_ylim(n - 0.5, -0.5)
        ax.grid(axis="x", color=FLOOR_FILL, lw=0.5, zorder=0)
    for row in axs:
        row[0].set_yticks(range(len(labels)))
        row[0].set_yticklabels([lb if len(lb) <= FOREST_LABEL_CHARS else lb[:FOREST_LABEL_CHARS - 1] + "…"
                                for lb in labels])
    bottom = (FOREST_LEGEND_IN if series else 0.0) + (FOREST_LEGEND_IN if note else 0.0)
    # The legend and the note keep a fixed height, whatever the height of the figure.
    fig.tight_layout(rect=(0, bottom / fig.get_figheight(), 1, 1))
    if series:
        handles = [matplotlib.lines.Line2D([], [], color=method_style(j)[0], marker=method_style(j)[1], ls="-",
                                           ms=4, label=s) for j, s in enumerate(series)]
        fig.legend(handles=handles, frameon=False, loc="lower center", ncol=min(len(series), 6),
                   bbox_to_anchor=(0.5, (FOREST_LEGEND_IN if note else 0.0) / fig.get_figheight()))
    if note:
        fig.text(0.5, 0.0, note, ha="center", va="bottom", fontsize=SMALL_PT, color=MUTED, wrap=True)
    if title:
        fig.suptitle(title, fontsize=SUPTITLE_PT, y=1.0)
    return fig


def forest_rows(values, cis, marked=None):
    """The {(row, 0): (value, low, high, marked)} of a forest panel with one series (``forest``, `series` None): a
    value and its 95 % interval ((low, high), or None) per row; `marked` (one flag per row) fills the marker
    (default: every marker filled)."""
    nan = float("nan")
    out = {}
    for i, (v, c) in enumerate(zip(values, cis)):
        lo, hi = c if c is not None and len(c) == 2 else (nan, nan)
        out[(i, 0)] = (nan if v is None else float(v), nan if lo is None else float(lo),
                       nan if hi is None else float(hi), True if marked is None else bool(marked[i]))
    return out


def binned_panels(panels, xlabel, title=None):
    """Statistics against a binned quantity, one panel per statistic: panels = [(panel title, y label,
    [(label, index, x, y, low, high)])], one line with its interval bars per method (its colour and marker)."""
    fig, axs = plt.subplots(1, len(panels), figsize=(PANEL_W_IN * len(panels), PANEL_H_IN), squeeze=False)
    for ax, (pt, ylab, curves) in zip(axs[0], panels):
        for label, idx, x, y, lo, hi in curves:
            col, mk = method_style(idx)
            x, y, lo, hi = (np.asarray(v, float) for v in (x, y, lo, hi))
            ax.errorbar(x, y, yerr=np.vstack([y - lo, hi - y]), color=col, marker=mk, ms=4, lw=1.0, capsize=2,
                        label=label)
        ax.axhline(0, color=MUTED, lw=0.5)
        ax.set_title(pt, loc="left", fontsize=TITLE_PT)
        ax.set_xlabel(xlabel)
        ax.set_ylabel(ylab)
    _legend(fig, axs[0])
    if title:
        fig.suptitle(title, fontsize=SUPTITLE_PT, y=1.0)
    return fig
