"""
ecg_strip_viewer_multichannel - Multilead ECG overview with the heart rate and average beats of a
reference lead.

Revision History:
    2022: First release (MATLAB)
    2023: Renamed from deprecated version MultiLeadECGPlotter
    2026: Python implementation (0-based reference lead)
    2026: Any number of leads (was 1, 3, 6, 12 or 15); panel positions computed from the grid;
        smaller font for more than 16 leads; default lead names are the lead numbers;
        average-beat axis with 10% margins of the range
    2026: The average-beat time axis puts the R-peak (center sample) at 0 ms (it was half a
        sample early)
    2026 (v5.1.0): A vector data of any orientation is one lead (a column, shape (samples, 1), was
        taken as one-sample leads and failed)

Authors:
    Reza Sameni, 2022-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import matplotlib.pyplot as plt
import numpy as np

from oset._compat import mround
from oset.plot._ecg_strip import peaks_within, reference_beats, time_window


def _layout(n, has_title):
    """Panel positions of the viewer, in figure fractions [left, bottom, width, height].

    The n leads fill a grid of about 1.5 columns per row (rows = round(sqrt(n/1.5)), which gives
    the usual 1 x 3, 2 x 3, 3 x 4 and 3 x 5 layouts for 3, 6, 12 and 15 leads) in the upper part
    of the figure; below it, the heart rate and the long strip span the left part and the average
    beats the right part, aligned with the last lead column(s). lead_pos lists the leads row by
    row; font_size (MATLAB points) is 14 up to 16 leads and decreases (down to 8) beyond; a
    non-empty title leaves room for the figure title. Same layout as the MATLAB local function
    strip_layout.
    """
    rows = max(1, mround(np.sqrt(n / 1.5)))
    cols = -(-n // rows)
    font_size = max(8, mround(14 * np.sqrt(15 / max(n, 15))))  # 14 up to 16 leads
    left, right, gap_x, gap_y = 0.05, 0.98, 0.045, 0.045
    top = 0.95 - 0.04 * bool(has_title)  # room for the title
    bottom_top = 0.27  # top of the heart rate panel
    lead_bottom = bottom_top + 0.06  # room for the time ticks of the lowest leads
    col_w = (right - left - (cols - 1) * gap_x) / cols
    row_h = (top - lead_bottom - (rows - 1) * gap_y) / rows
    # Lead panels, row by row from the top
    lead_pos = []
    for k in range(n):
        r, c = divmod(k, cols)
        lead_pos.append([left + c * (col_w + gap_x), top - (r + 1) * row_h - r * gap_y, col_w, row_h])
    # Width of the average-beat panel: whole lead columns, so that it lines up with the grid
    if col_w > 0.3:  # few wide columns (1, 2 or 4 leads): a fixed width
        avg_w = 0.25
    else:  # the last columns, at least 0.14 wide
        k = int(np.ceil((0.14 + gap_x) / (col_w + gap_x)))
        avg_w = k * col_w + (k - 1) * gap_x
    strip_w = right - avg_w - gap_x - left
    avg_pos = [right - avg_w, 0.05, avg_w, bottom_top - 0.05]
    hr_pos = [left, 0.21, strip_w, bottom_top - 0.21]
    long_pos = [left, 0.05, strip_w, 0.12]
    return lead_pos, hr_pos, long_pos, avg_pos, font_size


def ecg_strip_viewer_multichannel(data, fs, ch_names=None, ref_ch=0, t1_small=0.0, t2_small=3.0,
                                  t1_long=0.0, t2_long=10.0, title=""):
    """Plot a multilead ECG overview with the heart rate and average beats of a reference lead.

    Plots, in one landscape figure, a short time window of every lead in a grid and, below it,
    three panels for a reference lead: the beat-to-beat heart rate, a long strip with the
    detected R-peaks, and the ensemble of all beats with their robust mean and median. It is
    meant for a quick visual check of a multilead ECG (signal quality, rhythm, beat morphology
    and the reliability of the R-peak detection).

    The R-peaks of the reference lead are detected with ``peak_det_likelihood`` (default
    parameters). The heart rate is 60*fs/RR (BPM) for each pair of consecutive R-peaks within
    the long window, plotted at the second peak. For the average beat, every beat is cut out
    around its R-peak (``event_stacker``) with a window of 1.05 times the median RR interval,
    rounded to an odd number of samples so that the R-peak is the center sample, and the
    ensemble is averaged by robust weighted averaging (``robust_weighted_average``): each beat
    is weighted by the inverse of its residual variance about the ensemble mean, so noisy or
    ectopic beats count less [1]_. The 'Median' curve is the same weighted average with the
    residuals taken about the sample-wise median beat (less sensitive to outlier beats).

    Parameters
    ----------
    data : array_like
        Multilead ECG (leads x samples), one lead per row. Any number of leads: the leads are
        arranged in a grid of about 1.5 columns per row (1 x 3 for 3 leads, 2 x 3 for 6,
        3 x 4 for 12, 3 x 5 for 15). A vector (any orientation: (samples,), (1, samples) or
        (samples, 1)) is one lead.
        Any amplitude unit (plotted as given; the y-axes carry no unit).
    fs : float
        Sampling frequency (Hz).
    ch_names : list of str, optional
        Lead names, one per row of ``data``, shown as 'Lead <name>' on the y-axes. Default: the
        lead numbers (1-based, as in MATLAB).
    ref_ch : int, optional
        0-based row of the reference lead of the heart rate, long strip and average-beat
        panels. Default 0 (None also gives 0).
    t1_small, t2_small : float, optional
        Time span (s) of the short strips of all leads. Default 0 to 3 s.
    t1_long, t2_long : float, optional
        Time span (s) of the long strip and of the heart rate panel. Default 0 to 10 s.
    title : str, optional
        Figure title. Default: '' (no title).

    Returns
    -------
    fig : matplotlib.figure.Figure
        The new 20 x 9-inch figure.

    Notes
    -----
    - The R-peaks and the average beats are computed on the whole reference lead; only the heart
      rate and long strip are limited to the long window.
    - The time spans are clipped to the signal: each window runs from the first sample at or
      after its start time to the last sample at or before its end time. A window that contains
      no sample gives an IndexError (MATLAB errors only for an empty long window and leaves the
      lead panels empty for an empty short window).
    - Beats near the signal edges are zero-padded by ``event_stacker``.
    - The font sizes are those of MATLAB scaled by 0.72 (the MATLAB figure is larger relative to
      its fonts); they decrease for more than 16 leads. The average-beat panel spans the last lead
      column(s), at least 0.14 of the figure width (0.25 when the columns are wide).

    References
    ----------
    .. [1] J. M. Leski, "Robust weighted averaging," IEEE Trans. Biomed. Eng., vol. 49, no. 8,
       pp. 796-804, 2002. doi:10.1109/TBME.2002.800757

    Examples
    --------
    Overview of a 12-lead ECG (rows = leads, in mV, fs = 500 Hz), lead II as the reference,
    2.5 s strips and a 10 s rhythm strip:

    >>> leads = ["I", "II", "III", "aVR", "aVL", "aVF", "V1", "V2", "V3", "V4", "V5", "V6"]
    >>> fig = ecg_strip_viewer_multichannel(ecg, 500, leads, 1, 0, 2.5, 0, 10,
    ...                                     "Record 100")  # doctest: +SKIP
    """
    data = np.atleast_2d(np.asarray(data, dtype=float))
    if 1 in data.shape:
        data = data.reshape(1, -1)  # a vector of any orientation is one lead
    num_channels = data.shape[0]
    lead_pos, hr_pos, long_pos, avg_pos, font_size = _layout(num_channels, title)
    # MATLAB's 2000 x 900-pixel figure is about 28 x 12.5 inches (72 pixels per inch), so its font
    # sizes are 0.72 times smaller relative to the figure than in this 20 x 9-inch figure
    font_size = max(6, mround(0.72 * font_size))
    ch_names = list(ch_names) if ch_names is not None else [str(k + 1) for k in range(num_channels)]
    ref_ch = 0 if ref_ch is None else int(ref_ch)
    # R-peaks of the reference lead over the whole record, and its stacked beats with their
    # robust weighted mean and median (beat window 1.05 times the median RR interval, odd)
    peak_indexes, stacked, ecg_mean, ecg_median = reference_beats(data[ref_ch], fs, 1.05)

    fig = plt.figure(figsize=(20, 9))
    # Sample ranges of the short and long windows (clipped to the signal) and the R-peaks within
    # the long window
    t = np.arange(data.shape[1]) / fs
    n1s, n2s = time_window(t, t1_small, t2_small)
    n1l, n2l = time_window(t, t1_long, t2_long)
    pk = peaks_within(peak_indexes, n1l, n2l)
    # Short strips of all leads, one panel per lead
    for ch in range(num_channels):
        ax = fig.add_axes(lead_pos[ch])
        ax.plot(t[n1s:n2s + 1], data[ch, n1s:n2s + 1], color="k", linewidth=1)
        ax.grid(True)
        ax.set_ylabel(f"Lead {ch_names[ch]}", fontsize=font_size)
        ax.tick_params(labelsize=font_size)
        ax.autoscale(tight=True)

    # Heart rate (BPM) from consecutive RR intervals, plotted at the second R-peak of each pair,
    # on the same time axis as the long strip below
    ax = fig.add_axes(hr_pos)
    rr = 60.0 * fs / np.diff(pk)
    ax.plot(t[pk[1:]], rr, "k")
    ax.plot(t[pk[1:]], rr, "o", color="r", markerfacecolor="none", markersize=10)
    ax.grid(True)
    ax.set_ylabel("HR (BPM)", fontsize=font_size)
    ax.tick_params(labelsize=font_size)
    ax.set_xlim(t[n1l], t[n2l])
    ax.set_xticklabels([])  # shares the time axis of the long strip

    # Long strip of the reference lead with its R-peaks (open circles)

    ax = fig.add_axes(long_pos)
    ax.plot(t[n1l:n2l + 1], data[ref_ch, n1l:n2l + 1], color="k", linewidth=1)
    ax.plot(t[pk], data[ref_ch, pk], "o", color="r", markerfacecolor="none", markersize=10)
    ax.grid(True)
    ax.set_ylabel(f"Lead {ch_names[ref_ch]}", fontsize=font_size)
    ax.set_xlabel("time (s)", fontsize=font_size)
    ax.tick_params(labelsize=font_size)
    ax.autoscale(tight=True)

    # All beats of the reference lead with their robust mean and median, on a time axis (ms)
    # centered on the R-peak (the center sample of the odd-length stacked beats, event_stacker);
    # the averages are drawn over the beats (zorder)
    w = stacked.shape[1]
    tm = 1000.0 * (np.arange(w) - (w - 1) / 2) / fs
    ax = fig.add_axes(avg_pos)
    h0 = ax.plot(tm, stacked.T, color=(0.7, 0.7, 0.7), zorder=1)[0]
    h1 = ax.plot(tm, ecg_median, linewidth=3, zorder=3)[0]
    h2 = ax.plot(tm, ecg_mean, linewidth=3, zorder=3)[0]
    ax.legend([h1, h2, h0], ["Median", "Mean", "All beats"], loc="best", fontsize=font_size - 1)
    ax.grid(True)
    ax.set_xlabel("time (ms)", fontsize=font_size)
    ax.set_ylabel(f"Lead {ch_names[ref_ch]}", fontsize=font_size)
    ax.tick_params(labelsize=font_size)
    # Amplitude axis: range of the averages with 10% margins (np.spacing guards a flat average)
    lo = min(ecg_mean.min(), ecg_median.min())
    hi = max(ecg_mean.max(), ecg_median.max())
    pad = 0.1 * max(hi - lo, np.spacing(max(abs(lo), abs(hi)) + 1))
    ax.set_xlim(tm[0], tm[-1])
    ax.set_ylim(lo - pad, hi + pad)
    fig.suptitle(title or "", fontsize=18)
    return fig
