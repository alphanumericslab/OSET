"""
plot_multichannel_data - Plot multichannel signals in several panels and figures.

Revision History:
    2008: First release
    2018: Added title and sampling frequency inputs
    2023: Renamed from deprecated version PlotECG
    2026: Python implementation
    2026: fs is required (it defaulted to a time axis in samples labelled 'index'); the time axis
        is always in seconds
    2026: Figures 14 in wide with 1.3 in per panel (they used the 6.4 x 4.8 in default), panels
        share the time axis, optional time window time_window = [t1, t2] in seconds; the time
        label is on the last panel of every figure (the last figure had none when the number of
        channels was not a multiple of L)

Authors:
    Reza Sameni, 2008-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import matplotlib.pyplot as plt
import numpy as np

FIG_WIDTH_IN = 14.0  # figure width (inches)
PANEL_HEIGHT_IN = 1.3  # height of each panel (inches)
MARGIN_HEIGHT_IN = 1.0  # extra height for the title and the time label (inches)


def plot_multichannel_data(data, L, color, fs, title=None, time_window=None):
    """Plot multichannel signals in several panels and figures.

    Plots each channel of a multichannel recording (e.g. multilead ECG, EEG or the outputs of a
    source separation) in its own panel, stacked vertically, L panels per figure; a new figure is
    opened every L channels. The panels are labelled with the channel numbers (1-based, as in
    MATLAB), share the time axis, the title is shown above the first panel of each figure and the
    time label under the last panel of each figure. Each figure is 14 in wide and
    1.3 in tall per panel (plus 1 in for the title and the time label).

    Parameters
    ----------
    data : array_like
        Multichannel signal (channels x samples). An array with more rows than columns is
        transposed, so the channels are always along the shorter dimension.
        Any amplitude unit (plotted as given; the y-axes carry no unit).
    L : int
        Number of panels per figure.
    color : str or None
        Matplotlib color or format string ('b', 'r', 'k', 'r--', ...); None for the default 'b'.
    fs : float
        Sampling frequency (Hz; required, positive): the time axis is in seconds. No default
        (give fs = 1 for a time axis in samples).
    title : str, optional
        Title shown on each figure. Default: no title.
    time_window : sequence of two floats, optional
        [t1, t2] (s, t1 < t2): only the samples with t1 <= t <= t2 are plotted, t = 0 at the
        first sample, so short windows of long records stay readable. Default (None or empty):
        the whole record.

    Returns
    -------
    figs : list of matplotlib.figure.Figure
        The ceil(channels / L) new figures.

    Notes
    -----
    The time label and the time tick labels are placed on the last panel of each figure.

    Examples
    --------
    12-lead ECG at 500 Hz, six leads per figure (two figures), the first 5 s only:

    >>> figs = plot_multichannel_data(ecg, 6, "k", 500, "Record 100", [0, 5])  # doctest: +SKIP
    """
    color = color or "b"
    if fs is None or np.size(fs) != 1 or not np.isfinite(float(fs)) or float(fs) <= 0:
        raise ValueError("fs (the sampling frequency, in Hz) is required and must be a positive finite scalar")
    lbl = "Time (s)"
    data = np.atleast_2d(np.asarray(data, dtype=float))
    if data.shape[0] > data.shape[1]:  # channels along the shorter dimension
        data = data.T
    t = np.arange(data.shape[1]) / fs
    if time_window is not None and np.size(time_window) > 0:  # empty: the whole record (as MATLAB [])
        tw = np.asarray(time_window, dtype=float).ravel()
        if tw.size != 2 or not np.all(np.isfinite(tw)) or tw[0] >= tw[1]:
            raise ValueError("time_window must be [t1, t2] in seconds with t1 < t2")
        keep = (t >= tw[0]) & (t <= tw[1])
        if not np.any(keep):
            raise ValueError("time_window contains no sample of the record")
        t, data = t[keep], data[:, keep]
    figs = []
    # One panel per channel; a new figure every L channels, with the title on its first panel and
    # the time label on its last panel
    for i in range(data.shape[0]):
        if i % L == 0:
            figs.append(plt.figure(figsize=(FIG_WIDTH_IN, PANEL_HEIGHT_IN * L + MARGIN_HEIGHT_IN),
                                   layout="constrained"))
            ax0 = None
        ax = figs[-1].add_subplot(L, 1, i % L + 1, sharex=ax0)
        ax0 = ax0 or ax
        ax.plot(t, data[i], color)
        if t.size > 1:
            ax.set_xlim(t[0], t[-1])
        ax.set_ylabel(str(i + 1))
        ax.grid(True)
        if i % L == 0:
            ax.set_title(title or "")
        if i % L == L - 1 or i == data.shape[0] - 1:
            ax.set_xlabel(lbl)
        else:
            ax.tick_params(labelbottom=False)
    return figs
