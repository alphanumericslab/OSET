"""ecg_strip_viewer_standard_grid: the short strips stay inside the page (tracker item 200)."""

import matplotlib
import numpy as np
import pytest

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from oset.plot import ecg_strip_viewer_standard_grid

pytestmark = pytest.mark.unit
FS = 250.0


def _leads(n_leads, seconds):
    """Gaussian pulses at 1.2 Hz (amplitude 1 mV), one row per lead (mV)."""
    t = np.arange(int(seconds * FS)) / FS
    x = sum(np.exp(-(((t - c) / 0.02) ** 2)) for c in np.arange(0.3, seconds, 1 / 1.2))
    return np.tile(x, (n_leads, 1))


@pytest.mark.parametrize("t2_small", [2.5, 4.0])
def test_strips_inside_the_x_limits(t2_small):
    # 12 leads (3 x 4), 10 s: four 4 s strips are wider than the rhythm strip
    leads = _leads(12, 10)
    names = [f"L{k}" for k in range(12)]
    fig = ecg_strip_viewer_standard_grid(leads, FS, names, 1, 0.0, t2_small, "grid", None)
    ax = fig.axes[0]
    x0, x1 = ax.get_xlim()
    for ln in ax.lines:
        xd = np.asarray(ln.get_xdata(), dtype=float)
        assert xd.min() >= x0 and xd.max() <= x1
    plt.close(fig)


def test_strips_start_at_their_place_whatever_t1_small():
    # The short strips are drawn from their first sample: t1_small = 5 s places them where
    # t1_small = 0 does (they were shifted right by t1_small and clipped)
    leads = _leads(12, 10)
    names = [f"L{k}" for k in range(12)]
    starts = []
    for t1, t2 in [(0.0, 2.5), (5.0, 7.5)]:
        fig = ecg_strip_viewer_standard_grid(leads, FS, names, 1, t1, t2, "grid", None)
        ax = fig.axes[0]
        x0, x1 = ax.get_xlim()
        strips = ax.lines[:12]
        for ln in ax.lines:
            xd = np.asarray(ln.get_xdata(), dtype=float)
            assert xd.min() >= x0 and xd.max() <= x1
        starts.append([float(np.asarray(ln.get_xdata(), dtype=float)[0]) for ln in strips])
        plt.close(fig)
    np.testing.assert_allclose(starts[1], starts[0], atol=1e-12)
