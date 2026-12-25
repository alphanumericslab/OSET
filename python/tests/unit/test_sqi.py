"""Signal quality indexes: behaviour on clean vs corrupted channels."""

import sys
from pathlib import Path

import numpy as np
import pytest
from _signals import ecg_like

from oset.sqi import (
    sqi_beat_shape_variability,
    sqi_level_crossing,
    sqi_multi_matched_filter,
    sqi_negentropy,
    sqi_power_fluctuation,
    sqi_power_level_crossing,
    sqi_pseudo_periodicity,
    sqi_saturation_detector,
    sqi_zero_crossing,
)

pytestmark = pytest.mark.unit
FS = 250


@pytest.fixture(scope="module")
def channels():
    rng = np.random.default_rng(3)
    ecg, _ = ecg_like(FS, 20, hr=1.2)
    clean = ecg + 0.02 * rng.standard_normal(ecg.size)
    noisy = ecg + 1.0 * rng.standard_normal(ecg.size)
    return np.vstack([noisy, clean])


@pytest.mark.parametrize("f", [
    lambda x: sqi_beat_shape_variability(x, 1.2, FS),
    lambda x: sqi_beat_shape_variability(x, 1.2, FS, "AVG_BEAT_VAR"),
    lambda x: sqi_pseudo_periodicity(x, 1.2, FS),
    lambda x: sqi_multi_matched_filter(x, 1.2, FS, 1, 1)[::4],
    lambda x: sqi_multi_matched_filter(x, 1.2, FS, 1, 2, [0.08, 0.015])[::4],
])
def test_periodicity_sqis_prefer_clean_channel(channels, f):
    index, rank = f(channels)
    assert index[1] > index[0] and rank[0] == 1


def test_negentropy_and_crossings(channels):
    rng = np.random.default_rng(0)
    gauss = rng.standard_normal(20000)
    for m in ("J", "Ja", "Jb"):
        index, rank = sqi_negentropy(np.vstack([gauss, channels[1, :20000 // 4].repeat(4)]), "ascend", m)
        assert index[0] < 0.01 < index[1] and rank[0] == 0
    zc, _ = sqi_zero_crossing(np.vstack([gauss, np.sin(np.arange(20000) / 100)]))
    assert zc[0] > 40 and zc[1] < 1
    lc, _ = sqi_level_crossing(gauss[None], [-1], [1])
    assert abs(lc[0] - 68.3) < 1.5


def test_power_indexes(channels):
    index, rank, y = sqi_power_fluctuation(channels, 50)
    assert y.shape == channels.shape and rank.shape == (2,)
    index, rank, _ = sqi_power_level_crossing(channels, 25, 0.5, "ascend", 0)
    assert index[1] < index[0]
    with pytest.raises(ValueError):
        sqi_power_level_crossing(channels, 25, 0.5, "sideways")


def test_saturation_detector():
    rng = np.random.default_rng(1)
    x = rng.standard_normal((3, 10000))
    x[1] = np.minimum(x[1], 1)
    index, rank = sqi_saturation_detector(x)
    assert index[0] < 1 and index[2] < 1 and index[1] > 10 and rank[-1] == 1


def test_matched_filter_unknown_template_type(channels):
    with pytest.raises(ValueError):
        sqi_multi_matched_filter(channels, 1.2, FS, 1, 3)


def test_matched_filter_peaks_at_true_centre():
    # matlab_issues item 207: Gaussian QRS complexes centred at samples 499, 1499, ..., 4499
    # (0-based, fs = 1000 Hz) with the widths of the type-0 and type-1 templates: the outputs of the
    # odd templates (r1, r3), the envelope and the R-peaks are at the true centres; they were one
    # sample late (floor(L/2) alignment of the odd templates). The even first-difference template
    # is aligned on its sample L/2 + 1 (1-based; peak_det_matched_filter convention for even L),
    # half a sample after its centre, so its antisymmetric output is centred at c + 1/2
    mmf = sys.modules["oset.sqi.sqi_multi_matched_filter"]
    fs = 1000.0
    n = np.arange(5000)
    c = np.arange(499, 5000, 1000)
    for tt in (0, 1):
        for sd in (0.007, 0.01):
            x = np.exp(-((n[None, :] - c[:, None]) / fs) ** 2 / sd ** 2).sum(axis=0)
            _, _, templates = mmf._templates(fs, tt, -0.03, 0.03, 0.01)
            r1, r2, r3 = (mmf._matched(x, t) for t in templates)
            env = np.sqrt(r1 ** 2 + r2 ** 2 + r3 ** 2)
            for r in (r1, r3, env):
                assert np.argmax(r[:1000]) == c[0]
            k = np.arange(20)
            np.testing.assert_allclose(r2[c[1] - k], -r2[c[1] + 1 + k], rtol=0, atol=1e-12)
            _, _, p1, p2, _, _ = sqi_multi_matched_filter(x, 1.0, fs, 1, tt)
            np.testing.assert_array_equal(np.flatnonzero(p1), c)
            np.testing.assert_array_equal(np.flatnonzero(p2), c)


def test_pseudo_periodicity_bounded_methods():
    """matlab_issues item 134: GEVD, TRACE and AUTOCORR are in [-1, 1]; on the DaISy fetal ECG record
    (8 leads) plus two white-noise channels, AUTOCORR scores every ECG lead above the noise channels and
    GEVD stays finite on the noise channels, where GEVD-LEGACY gave 684.6 and -10.8. EVD, STACKED_BEATS
    and the -LEGACY methods: parity references."""
    examples = Path(__file__).resolve().parents[2] / "examples"
    if not (examples.parents[1] / "datasets" / "sample-data" / "fetal_ecg_0001.mat").exists():
        pytest.skip("datasets/ not available")
    sys.path.insert(0, str(examples))
    from oset_examples import load_sample

    rec = load_sample("fetal_ecg_0001")
    rng = np.random.default_rng(0)
    x = np.vstack([rec["data"], np.std(rec["data"]) * rng.standard_normal((2, rec["data"].shape[1]))])
    ecg, noise = slice(0, 8), slice(8, 10)
    for m in ("GEVD", "TRACE", "AUTOCORR"):
        index, _ = sqi_pseudo_periodicity(x, 1, rec["fs"], m)
        assert np.all(np.isfinite(index)) and np.all(np.abs(index) <= 1 + 1e-12), m
    index, _ = sqi_pseudo_periodicity(x, 1, rec["fs"], "AUTOCORR")
    assert index[ecg].min() > index[noise].max()
    index, _ = sqi_pseudo_periodicity(x, 1, rec["fs"], "GEVD")
    assert np.all(index[ecg] > 0.8) and np.all(index[noise] < 0.5)
    # omit_close_peaks (item 134 follow-up): the one-sample double detections on leads 3, 7, 8
    # misaligned the beats (GEVD 0.83-0.86, AUTOCORR 0.24-0.40); now GEVD 0.984, 0.990, 0.987 and
    # AUTOCORR 0.919, 0.983, 0.973
    double_peak_leads = [2, 6, 7]
    assert np.all(index[double_peak_leads] > 0.95)
    autocorr, _ = sqi_pseudo_periodicity(x, 1, rec["fs"], "AUTOCORR")
    assert np.all(autocorr[double_peak_leads] > 0.9)
    legacy, _ = sqi_pseudo_periodicity(x, 1, rec["fs"], "GEVD-LEGACY")
    np.testing.assert_allclose(legacy[noise], [684.6, -10.8], atol=0.05)


def test_pseudo_periodicity_gevd_rank_deficient_12_lead():
    """'GEVD' with linearly dependent channels, as the limb leads of a 12-lead ECG (III = II - I,
    aVR, aVL, aVF from I and II): Bavg is singular, so the plain Cholesky-based GEVD failed (Python
    LinAlgError; MATLAB values far outside [-1, 1], e.g. on LUDB). Through gevd_spd it is defined and
    in [-1, 1] on every channel."""
    rng = np.random.default_rng(1)
    ecg, _ = ecg_like(FS, 20, hr=1.2)
    lead_i = ecg + 0.05 * rng.standard_normal(ecg.size)
    lead_ii = 0.8 * ecg + 0.05 * rng.standard_normal(ecg.size)
    limb = [lead_i, lead_ii, lead_ii - lead_i, -(lead_i + lead_ii) / 2, lead_i - lead_ii / 2,
            lead_ii - lead_i / 2]
    chest = [g * ecg + 0.05 * rng.standard_normal(ecg.size) for g in (0.5, 0.7, 0.9, 1.1, 1.3, 1.5)]
    x = np.vstack(limb + chest)
    index, _ = sqi_pseudo_periodicity(x, 1.2, FS, "GEVD")
    assert np.all(np.isfinite(index)) and np.all(np.abs(index) <= 1 + 1e-9)
    assert np.all(index > 0.5)


@pytest.mark.parametrize("method", ["AVG_BEAT_MAX", "AVG_BEAT_VAR_PEAK_ALIGNED"])
def test_beat_shape_avg_methods_use_the_full_beat_width(channels, method, monkeypatch):
    # item 205: beat_width is the full width in every method; avg_beat_calculator gets the half-window
    # (beat_width - 1)/2 (it got beat_width, so each averaged beat spanned two RR intervals); MATLAB: the
    # ChannelIndex9/14 wrappers of test_deprecated.m pass 2*hw + 1 and match the legacy half-window hw
    import importlib

    mod = importlib.import_module("oset.sqi.sqi_beat_shape_variability")  # the module, not the function
    seen = []
    real = mod.avg_beat_calculator

    def spy(x, peaks, wlen, *args, **kwargs):
        seen.append(wlen)
        return real(x, peaks, wlen, *args, **kwargs)

    monkeypatch.setattr(mod, "avg_beat_calculator", spy)
    sqi_beat_shape_variability(channels, 1.2, FS, method, 1, 201)
    assert seen and all(w == 100 for w in seen)
