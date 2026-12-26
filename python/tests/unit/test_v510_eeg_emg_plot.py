"""Regression tests of the v5.1.0 fixes in oset.eeg, oset.emg, oset.plot and the package: short trials in
trigger_synch and emg_quantification, the paper scale of ecg_strip_viewer_standard_grid, column vectors as one
channel in plv_raw_sig, phase_features, eog_canceller_nsca and ecg_strip_viewer_multichannel, every domain as an
attribute of oset, and the docstring examples of fiducial_det_ppg and html_generator. Mirrored by
matlab/tests/unit/test_v510_eeg_emg_plot.m.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import doctest
import importlib
import os
import pathlib
import subprocess
import sys

import matplotlib
import numpy as np
import pytest

matplotlib.use("Agg")
import matplotlib.pyplot as plt

import oset
from oset.eeg.artifacts import eog_canceller_nsca
from oset.eeg.connectivity import plv_raw_sig
from oset.eeg.erp import trigger_synch
from oset.eeg.phase import phase_features
from oset.emg import emg_quantification
from oset.plot import ecg_strip_viewer_multichannel, ecg_strip_viewer_standard_grid

pytestmark = pytest.mark.unit


# trigger_synch, emg_quantification: a trial that ends before onset + duration is an error

def test_trigger_synch_short_trial_is_an_error():
    rs = np.random.default_rng(0)
    trials = [rs.standard_normal(3000), rs.standard_normal(3000)]  # 12 s at 250 Hz
    # onset at 11 s + 4 s: 3750 samples needed (the ensemble had 3000 columns, time_vec 3750)
    with pytest.raises(ValueError, match="EEG trial 1 has 3000 samples: 3750 are needed"):
        trigger_synch(trials, 250.0, [11.0, 11.0], 4.0)
    with pytest.raises(ValueError, match="EEG trial 2 has 3000 samples: 3750 are needed"):
        trigger_synch(trials, 250.0, [4.0, 11.0], 4.0)  # (np.vstack failed without naming the cause)
    emg = [rs.standard_normal(3000), rs.standard_normal(2500)]
    with pytest.raises(ValueError, match="EMG trial 2 has 2500 samples: 2750 are needed"):
        trigger_synch(trials, 250.0, [4.0, 7.0], 4.0, emg)
    # trials of exactly the needed length pass
    ens, _, _, tv, synch_emg = trigger_synch(trials, 250.0, [8.0, 8.0], 4.0, [trials[1], trials[0]])
    assert ens.shape == (2, 3000) and tv.shape == (3000,) and synch_emg[0].shape == (3000,)


def test_emg_quantification_short_trial_is_an_error():
    rs = np.random.default_rng(0)
    trials = [rs.standard_normal(6000), rs.standard_normal(6000)]
    # 0-based onset 2000 + round(2 * 2048) samples: 6097 needed (the trials were cut to 6000 samples)
    with pytest.raises(ValueError, match="EMG trial 1 has 6000 samples: 6097 are needed"):
        emg_quantification(trials, 2048, [2000, 2000], 2)
    with pytest.raises(ValueError, match="EMG trial 2 has 6000 samples: 6097 are needed"):
        emg_quantification(trials, 2048, [1000, 2000], 2)
    # a trial of exactly the needed length passes: onset (1-based) 1904 + 4096 = 6000
    q, synch, _, tv = emg_quantification(trials, 2048, [1903, 1903], 2)
    assert synch.shape == (2, 6000) and q.shape == (6000,) and tv.shape == (6000,)


# ecg_strip_viewer_standard_grid: 25 mm/s and 10 mm/mV, 5 mm squares, for every layout

@pytest.mark.parametrize("n_leads", [1, 3, 12])
def test_standard_grid_paper_scale(n_leads, tmp_path):
    fs = 500.0
    t = np.arange(int(10 * fs)) / fs
    x = sum(np.exp(-(((t - c) / 0.02) ** 2)) for c in np.arange(0.3, 10, 1 / 1.2))
    data = np.tile(x, (n_leads, 1))
    pdf = tmp_path / "page.pdf"
    fig = ecg_strip_viewer_standard_grid(data, fs, [f"L{k}" for k in range(n_leads)], 0, 0, 2.5, "t", str(pdf))
    ax = fig.axes[0]
    w_cm, h_cm = fig.get_size_inches() * 2.54
    pos = ax.get_position()
    x0, x1 = ax.get_xlim()
    y0, y1 = ax.get_ylim()
    # 0.4 s per cm (25 mm/s) and 1 mV per cm (10 mm/mV): it was 24.2 mm/s and 8.2 to 9.1 mm/mV
    assert pos.width * w_cm * 0.4 == pytest.approx(x1 - x0, abs=1e-6)
    assert pos.height * h_cm == pytest.approx(y1 - y0, abs=1e-6)
    # the PDF page has the size of the figure (points: 72 per inch)
    box = [float(v) for v in pdf.read_bytes().split(b"/MediaBox [")[1].split(b"]")[0].split()]
    assert box[2] == pytest.approx(w_cm / 2.54 * 72, abs=0.5) and box[3] == pytest.approx(h_cm / 2.54 * 72, abs=0.5)
    plt.close(fig)


# A single channel given as a column vector is one channel

def _two_signals():
    rs = np.random.default_rng(0)
    fs = 250.0
    t = np.arange(5000) / fs
    x = np.sin(2 * np.pi * 10 * t) + 0.5 * rs.standard_normal(t.size)
    x2 = np.sin(2 * np.pi * 10 * t + 1) + 0.5 * rs.standard_normal(t.size)
    return fs, t, x, x2


def test_plv_raw_sig_column_vectors():
    fs, _, x, x2 = _two_signals()
    ref = plv_raw_sig("Trad", x, fs, 10, None, None, None, x2)
    assert plv_raw_sig("Trad", x[:, None], fs, 10, None, None, None, x2[:, None]) == ref
    assert plv_raw_sig("Trad", x[None, :], fs, 10, None, None, None, x2) == ref
    with pytest.raises(ValueError, match="at Least TWO Channels"):
        plv_raw_sig("Trad", x[:, None], fs, 10)  # one channel alone, whatever its orientation


def test_phase_features_column_vectors():
    fs, t, _, _ = _two_signals()
    ph = 2 * np.pi * 10 * t + np.pi * (t >= 5)
    ph2 = 2 * np.pi * 10 * t + 0.3
    for ref, col in ((phase_features(ph, fs, 0.2), phase_features(ph[:, None], fs, 0.2)),
                     (phase_features(ph, fs, 0.2, ph2), phase_features(ph[:, None], fs, 0.2, ph2[:, None]))):
        assert len(ref) == len(col)
        for a, b in zip(ref, col):
            np.testing.assert_array_equal(a, b)


def test_eog_canceller_nsca_column_reference():
    rs = np.random.default_rng(0)
    eeg = rs.standard_normal((4, 5000))
    eog = rs.standard_normal(5000)
    eog[1000:1200] *= 20
    eeg += np.outer(rs.standard_normal(4), eog)
    args = (250.0, 0.5, 1, "envelope-mean-fraction", 2.0, "fixed", "remove", {"num_noise_gevds": 1}, "no", 0)
    ref = eog_canceller_nsca(eeg, eog, *args)[0]
    for other in (eog[None, :], eog[:, None]):
        np.testing.assert_array_equal(eog_canceller_nsca(eeg, other, *args)[0], ref)


def test_strip_viewer_multichannel_column_vector():
    fs = 250.0
    t = np.arange(int(12 * fs)) / fs
    x = sum(np.exp(-(((t - c) / 0.02) ** 2)) for c in np.arange(0.3, 12, 1 / 1.2))
    figs = [ecg_strip_viewer_multichannel(v, fs) for v in (x, x[:, None])]
    assert len(figs[0].axes) == len(figs[1].axes)
    np.testing.assert_array_equal(figs[0].axes[0].lines[0].get_ydata(), figs[1].axes[0].lines[0].get_ydata())
    plt.close("all")


# import oset: every domain is an attribute of the package

def test_every_domain_is_an_attribute_of_the_package():
    root = pathlib.Path(oset.__file__).parent
    domains = sorted(p.name for p in root.iterdir()
                     if p.is_dir() and (p / "__init__.py").exists() and not p.name.startswith("_"))
    assert domains == ["acoustic", "bp", "bss", "ecg", "eda", "eeg", "emg", "generic", "io", "plot", "ppg", "resp",
                       "sqi"]
    # in a fresh interpreter: reachable after "import oset" alone, and the lazy ones are not loaded before use
    code = ("import sys, oset; "
            f"names = {domains!r}; "
            "assert 'oset.eeg' not in sys.modules and 'oset.sqi' not in sys.modules; "
            "assert all(n in oset.__all__ and n in dir(oset) for n in names); "
            "assert all(getattr(oset, n).__name__ == 'oset.' + n for n in names); "
            "assert callable(oset.eeg.phase_est) and callable(oset.ppg.fiducial_det_ppg); "
            "print('ok')")
    out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, check=False,
                         env={**os.environ, "PYTHONPATH": str(root.parent)})
    assert out.stdout.strip() == "ok", out.stderr
    with pytest.raises(AttributeError):
        oset.no_such_domain  # noqa: B018


# Docstring examples run (or are marked as illustrative)

@pytest.mark.parametrize("module", ["oset.ppg.fiducial_det_ppg", "oset.plot.html_generator", "oset.bss.ica.easi"])
def test_docstring_examples(module):
    assert doctest.testmod(importlib.import_module(module)).failed == 0


# the scale holds under global matplotlib settings that resize or crop a figure

def test_standard_grid_paper_scale_under_global_settings(tmp_path):
    with plt.rc_context({"savefig.bbox": "tight", "figure.constrained_layout.use": True}):
        test_standard_grid_paper_scale(12, tmp_path)
