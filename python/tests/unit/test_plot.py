"""Plotting tools: smoke tests (figures are created and closed, the PDF is written)."""

import matplotlib
import numpy as np
import pytest
from _signals import ecg_like

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from oset.plot import (
    ecg_strip_viewer_multichannel,
    ecg_strip_viewer_standard_grid,
    plot_multichannel_data,
)
from oset.plot._ecg_strip import peaks_within

pytestmark = pytest.mark.unit
FS = 250


@pytest.fixture(scope="module")
def leads():
    x, _ = ecg_like(FS, 12, hr=1.2)
    return np.vstack([x, 0.6 * x, -0.4 * x])


def test_plot_multichannel_data(leads):
    figs = plot_multichannel_data(leads.T, 2, "r", FS, "test")  # transposed input is accepted
    assert len(figs) == 2 and len(figs[0].axes) == 2
    assert figs[0].axes[1].get_xlabel() == "Time (s)"
    assert figs[1].axes[0].get_xlabel() == "Time (s)"  # the last (partial) figure has a time label too
    assert np.allclose(figs[0].get_size_inches(), (14.0, 2 * 1.3 + 1.0))  # 14 in wide, 1.3 in per panel
    plt.close("all")
    for bad in (None, 0, -1.0):  # fs has no default
        with pytest.raises(ValueError, match="fs"):
            plot_multichannel_data(leads, 2, "r", bad)
    # optional time window (s): only the samples with t1 <= t <= t2 are plotted
    figs = plot_multichannel_data(leads, 3, None, FS, None, [1.0, 2.0])
    x = figs[0].axes[0].lines[0].get_xdata()
    assert x[0] == pytest.approx(1.0) and x[-1] == pytest.approx(2.0) and x.size == FS + 1
    assert np.allclose(figs[0].axes[2].lines[0].get_ydata(), leads[2, FS:2 * FS + 1])
    plt.close("all")
    figs = plot_multichannel_data(leads, 3, None, FS, None, [])  # empty: the whole record (as MATLAB [])
    assert figs[0].axes[0].lines[0].get_xdata().size == leads.shape[1]
    plt.close("all")
    for bad in ([2.0, 1.0], [1.0], [1e6, 2e6]):
        with pytest.raises(ValueError, match="time_window"):
            plot_multichannel_data(leads, 3, None, FS, None, bad)


def test_strip_viewers(leads, tmp_path):
    fig = ecg_strip_viewer_multichannel(leads, FS, ["I", "II", "III"], 1, 0, 3, 0, 10, "demo")
    assert len(fig.axes) == 6
    for n in (1, 2, 5, 16):  # open item 33: any number of leads, panels inside and not overlapping
        fig = ecg_strip_viewer_multichannel(np.tile(leads, (-(-n // 3), 1))[:n], FS, None, 0, 0, 3, 0, 10,
                                            "t" if n > 2 else "")
        assert len(fig.axes) == n + 3
        pos = np.array([ax.get_position().bounds for ax in fig.axes])
        assert np.all((pos[:, 0] >= 0) & (pos[:, 1] >= 0) & (pos[:, 0] + pos[:, 2] <= 1) & (pos[:, 1] + pos[:, 3] <= 1))
        for a in range(n + 3):
            for b in range(a + 1, n + 3):
                w = min(pos[a, 0] + pos[a, 2], pos[b, 0] + pos[b, 2]) - max(pos[a, 0], pos[b, 0])
                h = min(pos[a, 1] + pos[a, 3], pos[b, 1] + pos[b, 3]) - max(pos[a, 1], pos[b, 1])
                assert not (w > 1e-9 and h > 1e-9), (n, a, b)
        assert max(pos[:, 0] + pos[:, 2]) == pytest.approx(0.98)  # the average beats end with the grid
        assert f"Lead {n}" in [ax.get_ylabel() for ax in fig.axes]  # default names: the lead numbers
        plt.close(fig)
    pdf = tmp_path / "grid.pdf"
    fig = ecg_strip_viewer_standard_grid(leads, FS, ["I", "II", "III"], 0, 1, 3, "grid", pdf)
    assert pdf.stat().st_size > 0 and len(fig.axes) == 1
    assert len(fig.axes[0].lines) == 3 + 3  # 3 short strips, long strip, R-peaks, pulse
    assert len(peaks_within(np.array([], dtype=int), 0, 10)) == 0  # no R-peak: empty, no error
    np.testing.assert_array_equal(peaks_within(np.array([2, 5, 9, 14]), 5, 10), [5, 9])
    with pytest.raises(ValueError):
        ecg_strip_viewer_standard_grid(leads, FS, ["I", "II", "III"], 0, 1, 30, "", None)
    plt.close("all")
