"""Utilities migrated in 2026: coordinates, event cancellation, instantaneous correlation, heart rate
helpers, phase-matched samples, peak detectors, block-wise smoothers, deflation and the HTML report."""

import warnings

import numpy as np
import pytest

from oset.bss.deflation import deflation_pica_den_kf, deflation_pica_den_wden
from oset.ecg.denoising import (
    ecg_den_seg_wise_smoother_adaptive,
    ecg_den_seg_wise_smoother_filtfilt,
)
from oset.ecg.peak_detection import (
    peak_det_matched_filter_segment,
    peak_det_top_local_maxima,
    peak_det_two_stage_matched_filter,
)
from oset.ecg.phase import find_in_phase_samples, phase_calculator, synchronous_phase_samples
from oset.ecg.rhythm import hr_from_peaks, hr_smoother, hr_smoother_conditional
from oset.generic.events import event_canceller
from oset.generic.linear_algebra import cartesian_spherical_transform
from oset.generic.time_frequency import instantaneous_correlation
from oset.plot import html_generator

pytestmark = pytest.mark.unit

FS = 1000


@pytest.fixture(scope="module")
def ecg():
    t = np.arange(8 * FS) / FS
    R = np.arange(400, len(t) - 300, 800)
    x = np.zeros_like(t)
    for r in R:
        x += np.exp(-((np.arange(len(t)) - r) / 10) ** 2) - 0.2 * np.exp(-((np.arange(len(t)) - r - 250) / 60) ** 2)
    pk = np.zeros(len(t))
    pk[R] = 1
    return x + 0.01 * np.random.default_rng(0).standard_normal(len(t)), R, pk


def test_cartesian_spherical_round_trip():
    v = np.random.default_rng(1).standard_normal((7, 4))
    s = cartesian_spherical_transform(v, "CARTtoSPHR")
    np.testing.assert_allclose(cartesian_spherical_transform(s, "SPHRtoCART"), v, atol=1e-12)
    iso = cartesian_spherical_transform(np.array([1.0, 1.0, np.sqrt(2)]), "CARTtoSPHR-ISO")
    np.testing.assert_allclose(iso, [2, np.pi / 4, np.pi / 4])
    # 2026: an n x 1 column is one point, as in MATLAB (it was n one-dimensional points)
    col = cartesian_spherical_transform(np.array([[1.0], [1.0], [np.sqrt(2)]]), "CARTtoSPHR-ISO")
    np.testing.assert_allclose(col, [[2], [np.pi / 4], [np.pi / 4]])
    p = np.array([[3.0], [4.0]])
    np.testing.assert_allclose(cartesian_spherical_transform(cartesian_spherical_transform(p, "CARTtoSPHR"), "SPHRtoCART"), p)
    assert cartesian_spherical_transform(p, "CARTtoSPHR")[0, 0] == 5


def test_event_canceller_removes_the_template(ecg):
    x, R, _ = ecg
    tmpl = np.exp(-((np.arange(-30, 31)) / 10) ** 2)
    y = event_canceller(x, tmpl, R)
    assert np.max(np.abs(y[R])) < 0.1 and y.shape == x.shape


def test_instantaneous_correlation():
    x = np.arange(1.0, 11.0)
    r = instantaneous_correlation(x, [0, 2])
    np.testing.assert_allclose(r[:, 0], x ** 2)
    assert r[4, 1] == x[3] * x[5] and r[0, 1] == 0


def test_heart_rate_helpers(ecg):
    _, _, pk = ecg
    assert hr_from_peaks(pk, FS, 0, "median") == pytest.approx(75)
    hr = np.full(20, 75.0)
    hr[5] = 150
    assert hr_smoother(hr, 20, 2)[5] == 75
    assert np.isnan(hr_smoother_conditional(hr, 20, 2, "nan")[5])


def test_in_phase_samples_are_one_beat_apart(ecg):
    _, _, pk = ecg
    T0, T1 = find_in_phase_samples(pk, phase_calculator(pk)[0])
    assert np.median(T1[1000:2000] - T0[1000:2000]) == 800
    T0s, _T1s = synchronous_phase_samples(pk)
    assert len(T0) > 0 and len(T0s) > 0


def test_peak_detectors(ecg):
    x, R, _ = ecg
    pk = peak_det_top_local_maxima(x, 300, 3)
    assert pk.sum() == 3 and np.all(np.min(np.abs(np.flatnonzero(pk)[:, None] - R[None, :]), axis=1) <= 2)
    assert peak_det_top_local_maxima(x, 300, 100).sum() <= len(R) + 2
    rr, _rr_raw, _idx = peak_det_matched_filter_segment(x, R[2] - 40, R[2] + 40, "median", 30, 5, 50, 1.25, FS)
    assert np.median(rr) == pytest.approx(800, abs=2)
    _p, _rrc, pc, _rrr = peak_det_two_stage_matched_filter(x, x[R[2] - 40:R[2] + 41], x[R[2] - 10:R[2] + 11], "median",
                                                       30, 10, 5, 50, 1.25, FS)
    assert np.median(np.diff(pc)) == pytest.approx(800, abs=2)


def test_block_wise_smoothers():
    t = np.arange(3000) / FS
    s = np.sin(2 * np.pi * 3 * t)
    x = s + 0.1 * np.random.default_rng(2).standard_normal(len(t))
    out = ecg_den_seg_wise_smoother_adaptive(x, 100, 0, 2, 300)
    assert len(out) == 14 and np.std(out[1] - s) < np.std(x - s)
    _s1, s2, s3, _g1, _g2 = ecg_den_seg_wise_smoother_filtfilt(x, 100, 0, 2, 300)
    assert np.std(s2 - s) < np.std(x - s) and np.std(s3 - s2) < 0.05


def test_periodic_deflation_removes_the_periodic_component(ecg):
    x, _R, pk = ecg
    rs = np.random.default_rng(3)
    mix = np.vstack([x + 0.1 * rs.standard_normal(len(x)), 0.5 * x + 0.1 * rs.standard_normal(len(x)),
                     0.1 * rs.standard_normal(len(x))])
    T0, T1 = synchronous_phase_samples(pk)
    y, crit = deflation_pica_den_wden(mix, 1, 1, T0, T1, "rigrsure", "s", "mln", 4, "coif5")
    assert y.shape == mix.shape and crit[0] > 0.3
    y, crit = deflation_pica_den_kf(mix, 1, pk, 250, 1, FS, "auto", 0.5, 3)  # EKS windows (s)
    assert np.std(y[0]) < 0.7 * np.std(mix[0] - np.mean(mix[0]))  # down to about the 0.1 noise level
    y, _ = deflation_pica_den_kf(mix, 1, pk, 250, 1, FS, {"init_phases": "extrema"}, 0.5, 3)
    assert np.std(y[0]) < 0.7 * np.std(mix[0] - np.mean(mix[0]))  # non-interactive fit from given phases
    with pytest.raises(ValueError):
        deflation_pica_den_kf(mix, 1, pk, 250, 1, FS, "bogus", 0.5, 3)


def test_html_generator(tmp_path):
    with html_generator(tmp_path, "r.html", "Results", "QT analysis") as rep:
        rep.add_table("QT")
        rep.add_table_row(["Lead", "QT"], ["H", "H"], False)
        rep.add_table_row(["II", "402"], ["D", "D"], True)
    txt = (tmp_path / "r.html").read_text()
    assert "<h1>QT analysis</h1>" in txt and "<td> 402" in txt and txt.rstrip().endswith("</html>")
    assert "width: 750px;" in txt and "750%" not in txt  # table width in pixels (legacy CSS had 750%)
    with pytest.raises(ValueError):
        rep.add_table("closed")


def test_data_scaling_quantization():
    from oset.generic import data_scaling_quantization
    x = np.vstack([np.sin(np.arange(1000) / 20), 5 + 0.1 * np.cos(np.arange(1000) / 7)])
    p = {"quant_bits": 12, "plot_mode": "noplots", "remove_mean": True}
    q, bias, gains, max_amp, snr, _, levs = data_scaling_quantization(x, "max_scale", p)
    assert q.dtype == np.int16 and max_amp == 2047 and np.abs(q).max() == 2047
    np.testing.assert_allclose(bias + q.T / gains, x.T, atol=1e-3)
    assert np.all(snr > 60) and np.all(levs > 100)
    q, *_ = data_scaling_quantization(x, "clip", {**p, "clip_level": 0.5})
    assert np.abs(q[0]).max() == 2047  # both polarities clipped at the full range
    with pytest.raises(ValueError):
        data_scaling_quantization(x, "max_scale", {**p, "quant_bits": 65})


def test_data_scaling_quantization_bit_widths_and_reserved_code():
    # every supported width (2 to 54) reaches both endpoints +/- (2^(b-1) - 1) exactly and never the reserved
    # missing code -2^(b-1); 1 bit and 55 to 64 bits are rejected
    from oset.generic import data_scaling_quantization
    for b in range(2, 55):
        q, _, _, max_amp, *_ = data_scaling_quantization([-1.0, 0.0, 1.0], "max_scale", {"quant_bits": b})
        limit = (1 << (b - 1)) - 1
        assert max_amp == limit and [int(v) for v in q[0]] == [-limit, 0, limit], b
        assert int(q.min()) > -(1 << (b - 1))
        x = np.random.default_rng(b).standard_normal(500)
        q, *_ = data_scaling_quantization(x, "clip", {"quant_bits": b, "clip_level": 1.0})
        assert int(q.min()) >= -limit and int(q.max()) <= limit
    for b in (1, 55, 64, 65, 0, 2.5, True, np.nan):
        with pytest.raises(ValueError, match="an integer from 2 to 54"):
            data_scaling_quantization([-1.0, 1.0], "max_scale", {"quant_bits": b})


@pytest.mark.parametrize("remove_mean", [False, True])
def test_data_scaling_quantization_vector_orientation(remove_mean):
    # a 1-D vector, a single row and a single column are one channel, returned as a 1 x samples row
    from oset.generic import data_scaling_quantization
    x = np.array([1.0, 2.0, 3.0, -0.5])
    p = {"quant_bits": 16, "remove_mean": remove_mean}
    ref = data_scaling_quantization(x, "max_scale", p)
    assert ref[0].shape == (1, 4) and ref[1].shape == (1,) and ref[2].shape == (1,)
    for signal in (x[None, :], x[:, None]):
        out = data_scaling_quantization(signal, "max_scale", p)
        for a, b in zip(out, ref):
            np.testing.assert_array_equal(a, b)
    bias, gains = ref[1], ref[2]
    x_hat = bias[:, None] + ref[0].astype(float) / gains[:, None]    # the reconstruction of the manual
    np.testing.assert_allclose(x_hat[0], x, atol=1.0 / gains[0])


@pytest.mark.parametrize("method", ["max_scale", "tanh_sat", "clip"])
@pytest.mark.parametrize("remove_mean", [False, True])
def test_data_scaling_quantization_missing_samples(method, remove_mean):
    # audit X-02 / TODO T12 (v5.1.0): a NaN sample is written as the reserved missing code and left
    # out of the bias, the limiter, the gain and the SNRs (one NaN made the gain NaN and erased the
    # channel); +/-Inf are written as +/- max_amp
    from oset.generic import data_scaling_quantization
    p = {"quant_bits": 16, "k_sigma_sat": 3, "clip_level": 0.8, "remove_mean": remove_mean}
    x = np.array([0.0, 1.0, -1.0, 0.5, -0.25, 0.75])
    ref = data_scaling_quantization(x, method, p)
    xn = np.array([0.0, 1.0, np.nan, -1.0, 0.5, np.inf, -0.25, -np.inf, 0.75])
    keep = np.isfinite(xn)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        out = data_scaling_quantization(xn, method, p)
    q = out[0][0].astype(np.int64)
    np.testing.assert_array_equal(q[keep], ref[0][0])
    assert q[2] == -32768 and q[5] == 32767 and q[7] == -32767
    for a, b in zip(out[1:], ref[1:]):  # bias, gains, max_amp, snr, snr_med, num_quant_levs
        np.testing.assert_array_equal(a, b)
    if method == "max_scale" and not remove_mean:
        q, _, gains, *_ = data_scaling_quantization([0.0, 1.0, np.nan, -1.0], method, p)
        np.testing.assert_array_equal(q, [[0, 32767, -32768, -32767]])
        assert gains[0] == 32767


def test_data_scaling_quantization_channels_without_finite_samples():
    # audit X-02: a missing sample in one channel leaves the other channels unchanged; a channel
    # without finite samples has a zero bias, a NaN gain, NaN SNRs and no quantization level
    from oset.generic import data_scaling_quantization
    p = {"quant_bits": 8, "k_sigma_sat": 3, "clip_level": 1.0, "remove_mean": True}
    x = np.array([[np.nan, np.nan, np.inf, -np.inf], [0.0, 0.0, 0.0, 0.0], [1.0, np.nan, 3.0, -2.0]])
    for method in ("max_scale", "tanh_sat", "clip"):
        q, bias, gains, max_amp, snr, snr_med, levs = data_scaling_quantization(x, method, p)
        assert q.dtype == np.int8 and max_amp == 127
        np.testing.assert_array_equal(q[0], [-128, -128, 127, -127])
        np.testing.assert_array_equal(q[1], [0, 0, 0, 0])
        # the same codes as MATLAB (bias 2/3; gain 127/(8/3), or 127 after clipping at 1)
        np.testing.assert_array_equal(q[2], [42, -128, 127, -127] if method == "clip" else [16, -128, 111, -127])
        np.testing.assert_allclose(bias, [0, 0, 2.0 / 3])
        assert np.isnan(gains[0]) and np.isnan(snr[0]) and np.isnan(snr_med[0])
        np.testing.assert_array_equal(levs, [0, 1, 3])
        one = data_scaling_quantization(x[2], method, p)
        np.testing.assert_array_equal(one[0][0], q[2])
        assert one[2][0] == gains[2] and one[4][0] == snr[2]
