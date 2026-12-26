"""
ecg_strip_viewer_standard_grid - Plot a multilead ECG on a standard ECG paper grid and print it to
PDF.

Revision History:
    2023: First release (MATLAB)
    2026: Python implementation (0-based reference lead; pdf_path argument)
    2026: The unused beat stacking and averaging of the reference lead is no longer computed
        (no change of the figure)
    2026: The short strips are spaced over the page width and the x-limit covers the page width
        (strips longer together than the rhythm strip were drawn beyond the axes and clipped)
    2026: The short strips are drawn from their first sample (t1_small > 0 shifted every strip
        right by t1_small seconds)
    2026: Calibration pulse with MATLAB's mod round-off (oset._compat.mmod) instead of np.mod
    2026 (v5.1.0): The axes are sized from the time and amplitude ranges that they show, so the
        page is at 25 mm/s and 10 mm/mV with 5 mm squares for every layout (it was at 24.2 mm/s
        and 8.2 to 9.1 mm/mV: the axes were 1 cm smaller than the scale needs and the limits
        larger); the scale and the PDF page size no longer depend on the global matplotlib
        layout and save settings (constrained layout, tight bounding box)

Authors:
    Reza Sameni, 2023-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.transforms import Bbox

from oset._compat import colon, mmod
from oset.ecg.peak_detection.peak_det_likelihood import peak_det_likelihood
from oset.plot._ecg_strip import peaks_within, time_window

# Usual grids (rows, cols) of the short strips; other lead counts use rows of 4 leads
_GRID = {1: (1, 1), 2: (1, 2), 3: (1, 3), 4: (2, 2), 6: (2, 3), 12: (3, 4), 15: (3, 5)}


def ecg_strip_viewer_standard_grid(data, fs, ch_names, ref_ch, t1_small, t2_small, title="",
                                   pdf_path="LandscapePage.pdf"):
    """Plot a multilead ECG on a standard ECG paper grid and print it to PDF.

    Draws the leads as on a printed ECG: one set of axes with a grid of 0.2 s x 0.5 mV major
    squares (5 mm squares at the standard 25 mm/s and 10 mm/mV paper scale), the short strips of
    all leads arranged in rows and columns, a long rhythm strip of a reference lead (the whole
    record) with its R-peaks at the bottom, and a 1 mV / 0.2 s calibration pulse at the end of
    the rhythm strip. The figure is then saved to a PDF file.

    The leads are placed in the usual grids (1 x 1, 1 x 2, 1 x 3, 2 x 2, 2 x 3, 3 x 4 and 3 x 5
    for 1, 2, 3, 4, 6, 12 and 15 leads; 4 columns otherwise), 4 mV apart vertically, each lead
    name written above the start of its strip. The short strips of a row are spaced evenly over
    the page width: the larger of the rhythm strip (including the calibration pulse and its
    label) and the row of short strips with one 0.2 s major square between strips. The axes are
    sized in centimeters from this paper scale (0.4 s and 1 mV per cm) for the time and
    amplitude ranges that they show, so that a major square is 5 mm x 5 mm for every number of
    leads; the figure is the axes plus a 0.5 cm border on each side and 1 cm for the title, and
    the PDF page has the size of the figure. The R-peaks are detected with
    ``peak_det_likelihood`` (default parameters).

    Parameters
    ----------
    data : array_like
        Multilead ECG (leads x samples), in mV (the grid assumes mV).
    fs : float
        Sampling frequency (Hz).
    ch_names : list of str
        Lead names, one per row of ``data``.
    ref_ch : int
        0-based row of the lead of the rhythm strip.
    t1_small, t2_small : float
        Time span (s) of the short strips; must lie within the record (0 <= t1_small,
        t2_small <= record length).
    title : str, optional
        Figure title. Default: '' (no title).
    pdf_path : str or None, optional
        Output PDF file. Default 'LandscapePage.pdf' in the current folder (as in MATLAB);
        None or '' skips the PDF.

    Returns
    -------
    fig : matplotlib.figure.Figure
        The figure (saved to pdf_path on a page of the size of the figure, i.e. at 25 mm/s and
        10 mm/mV).

    Raises
    ------
    ValueError
        If t2_small exceeds the record length or t1_small is negative.

    Notes
    -----
    - The PDF page has the size of the figure (it is not a standard paper size); printed at 100%
      (no "fit to page") it is at the paper scale.
    - The y-offsets assume amplitudes of a few mV; leads with large amplitudes or offsets
      overlap the neighboring rows.

    Examples
    --------
    12-lead ECG (rows = leads, in mV, fs = 500 Hz, 10 s): 2.5 s strips of all leads in a 3 x 4
    grid and a lead II rhythm strip, saved as ecg.pdf:

    >>> leads = ["I", "II", "III", "aVR", "aVL", "aVF", "V1", "V2", "V3", "V4", "V5", "V6"]
    >>> fig = ecg_strip_viewer_standard_grid(ecg, 500, leads, 1, 0, 2.5, "Record 100",
    ...                                      "ecg.pdf")  # doctest: +SKIP
    """
    data = np.atleast_2d(np.asarray(data, dtype=float))
    num_channels, n = data.shape
    t1_long, t2_long = 0.0, n / fs  # the rhythm strip covers the whole record
    rows, cols = _GRID.get(num_channels, (int(np.ceil(num_channels / 4)), 4))
    # The short strips must lie within the record
    if t2_small > t2_long:
        raise ValueError("requested end time is longer than the signal length")
    if t1_small < 0:
        raise ValueError("negative time is unacceptable")

    short_len = abs(t2_small - t1_small)
    long_len = abs(t2_long - t1_long)
    # Paper scale: 25 mm/s (0.4 s per cm) and 10 mm/mV, with 5 mm major squares (0.2 s, 0.5 mV)
    cm_per_s, cm_per_mv = 0.4, 1.0
    major_t, major_a = 0.2, 0.5
    # Calibration pulse: 0 for 0.2 s, 1 mV for 0.2 s, 0 for 0.2 s
    pulse_duration, square_w, square_a = 0.6, 0.2, 1.0
    vgap = 4.0  # vertical spacing of the rows (mV)
    # Page width (s): the larger of the row of short strips (with one major square between
    # strips) and the rhythm strip followed by the calibration pulse and its label (the last 5
    # squares). The short strips of a row are spaced over the page width; the rhythm strip is
    # centered when the row of short strips is wider.
    min_short_total = cols * short_len + (cols + 1) * major_t
    long_total = long_len + pulse_duration + 3 * major_t + 5.0 * square_w
    width_s = max(long_total, min_short_total)
    tgap = (width_s - cols * short_len) / cols  # > 0, page width
    side_gap = abs(long_total - width_s) / 2.0
    # Page height (mV): the rows of short strips above the rhythm strip
    height_mv = (rows + 1) * vgap
    first_row = 1.5 * vgap
    strip_row = vgap / 2
    left = square_w

    # Calibration pulse after the rhythm strip, starting on a major grid line
    stripe_left = left + side_gap
    pt = np.arange(int(fs * pulse_duration)) / fs
    pulse = square_a * (mmod(pt, 2.0 * square_w) >= square_w)
    pulse_start = np.ceil((long_len + stripe_left + major_t) / major_t) * major_t

    # Ranges shown by the axes. Time: the page ends 0.8 s (2 cm) after the calibration pulse, and
    # covers at least the page width with its left and right margins. Amplitude: the rows and
    # half a calibration pulse above them.
    x_max = max(left + pt[-1] + pulse_start + 2 * cm_per_s, width_s + 2 * left)
    y_max = height_mv + square_a / 2

    # Axes sized in centimeters from the paper scale for exactly these ranges (x_max s at 0.4 s
    # per cm, y_max mV at 1 mV per cm), so that a major square is 5 mm x 5 mm for every layout;
    # the figure is the axes plus a 0.5 cm border on each side and 1 cm for the title
    border, title_border = 0.5, 1.0
    ax_w_cm = x_max / cm_per_s
    ax_h_cm = y_max / cm_per_mv
    w_cm = ax_w_cm + 2 * border
    h_cm = ax_h_cm + 2 * border + title_border
    # No layout engine and the full page on saving: the scale holds whatever the global matplotlib settings
    fig = plt.figure(figsize=(w_cm / 2.54, h_cm / 2.54), layout="none")
    ax = fig.add_axes([border / w_cm, border / h_cm, ax_w_cm / w_cm, ax_h_cm / h_cm])
    # Sample ranges of the short strips and of the rhythm strip
    t = np.arange(n) / fs
    n1s, n2s = time_window(t, t1_small, t2_small)
    n1l, n2l = time_window(t, t1_long, t2_long)
    # Short strips, row by row from the top, each shifted to its place on the page, with the lead
    # name above its start
    for ch in range(num_channels):
        row = ch // cols + 1
        col = ch - (row - 1) * cols + 1
        h_off = (col - 1) * abs(short_len + tgap) + left + tgap / 2
        v_off = (rows - row) * vgap + first_row  # rows are counted from the bottom of the page
        # strip time measured from its first sample, so that it starts at h_off
        ax.plot(t[n1s:n2s + 1] - t[n1s] + h_off, data[ch, n1s:n2s + 1] + v_off, color="k",
                linewidth=0.25)
        ax.text(h_off - 0.25, data[ch, n1s] + v_off + major_a, ch_names[ch], color="b",
                fontsize=12)

    # Rhythm strip of the reference lead at the bottom, with its R-peaks (default detector)
    peak_indexes = np.asarray(peak_det_likelihood(data[ref_ch], fs)[1], dtype=int)
    pk = peaks_within(peak_indexes, n1l, n2l)
    ax.plot(t[n1l:n2l + 1] + stripe_left, data[ref_ch, n1l:n2l + 1] + strip_row, color="k",
            linewidth=0.25)
    ax.plot(t[pk] + stripe_left, data[ref_ch, pk] + strip_row, "ro", markersize=4)
    ax.text(t[n1l] + stripe_left, data[ref_ch, n1l] + strip_row + 0.5, ch_names[ref_ch], color="b",
            fontsize=12)

    # Calibration pulse
    ax.plot(pt + pulse_start, pulse + strip_row, "k", linewidth=0.5)
    ax.text(pt[-1] + pulse_start, strip_row, "1mV/0.2s", color="k", fontsize=12)

    # ECG paper: grid lines on the major ticks, no tick labels, very short ticks; the limits are
    # those for which the axes were sized
    ax.set_xticks(colon(0, major_t, width_s + left))
    ax.set_yticks(colon(0, major_a, height_mv + first_row))
    ax.tick_params(length=0.4, labelbottom=False, labelleft=False)
    ax.grid(True, linewidth=0.25)
    ax.axis([0, x_max, 0, y_max])
    fig.suptitle(title or "", fontsize=12)
    if pdf_path:
        fig.savefig(pdf_path, orientation="landscape", bbox_inches=Bbox.from_bounds(0, 0, w_cm / 2.54, h_cm / 2.54))
    return fig
