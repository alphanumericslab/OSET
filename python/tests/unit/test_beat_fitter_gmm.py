"""Gaussian-kernel ECG beat fitters: the fit core, the automatic fitters and the GUI (scripted)."""

import warnings

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pytest

from oset._compat import rng
from oset.ecg.modeling import (
    ecg_beat_fitter_gmm,
    ecg_beat_fitter_gmm_auto,
    ecg_beat_fitter_gmm_auto_segments,
    ecg_beat_fitter_gmm_gui,
    ecg_beat_fitter_gmm_optimize,
    ecg_gen_from_phase,
    gaussian_mixture_model,
)
from oset.ecg.modeling._beat_fitter_gui import EcgBeatFitterGui
from oset.generic.filters.baseline_sliding_window import baseline_sliding_window

pytestmark = pytest.mark.unit

TRUE = np.array([0.1, -0.15, 1.0, -0.2, 0.3,   # amplitudes
                 0.2, 0.05, 0.04, 0.05, 0.4,    # widths (rad)
                 -1.2, -0.15, 0.0, 0.15, 1.5])  # centers (rad)


@pytest.fixture(scope="module")
def beat():
    phase = np.linspace(-np.pi, np.pi, 300, endpoint=False)
    return ecg_gen_from_phase(TRUE, phase), phase


def test_fit_recovers_the_synthesis(beat):
    x, ph = beat
    p0 = TRUE + np.r_[0.05 * np.ones(5), 0.01 * np.ones(5), 0.05 * np.ones(5)]
    p, model, err, info = ecg_beat_fitter_gmm(x, ph, p0)
    np.testing.assert_allclose(p, TRUE, atol=1e-6)
    assert err < 1e-8 and info["iterations"] < 200
    np.testing.assert_allclose(model, x, atol=1e-8)


def test_fit_respects_the_bounds(beat):
    x, ph = beat
    lb = np.r_[-np.inf * np.ones(5), 0.06 * np.ones(5), -np.pi * np.ones(5)]
    p, *_ = ecg_beat_fitter_gmm(x, ph, TRUE, {"lb": lb})
    assert np.all(p[5:10] >= 0.06 - 1e-12)


def test_optimize_from_kernel_samples(beat):
    x, ph = beat
    idx = [int(np.argmin(np.abs(ph - c))) for c in TRUE[10:]]
    p, _model, err = ecg_beat_fitter_gmm_optimize(x, idx, ph)
    assert len(p) == 15 and err < 1.0


def test_auto_segments_fits_well(beat):
    x, ph = beat
    p, _model, err, approach = ecg_beat_fitter_gmm_auto_segments(x, ph)
    assert err < 2.0 and 1 <= approach <= 6 and len(p) % 3 == 0


@pytest.fixture(scope="module")
def noisy_beat():
    """Two waves (QRS-like, T-like) plus deterministic ripple: noise segments between zero crossings."""
    phase = -np.pi + 2 * np.pi * np.arange(250) / 250
    x = (ecg_gen_from_phase([1.0, 0.3, 0.1, 0.35, 0.0, 1.5], phase)
         + 0.02 * np.sin(13 * phase) + 0.01 * np.cos(19 * phase + 1))
    return x, phase


# Fit of the noisy two-wave beat with the default threshold; the MATLAB unit test checks the same values.
NOISY_PARAMS = np.array([
    0.9450244694720049, 0.020679689602636844, 0.28337824690276137, 0.04304972937730329,
    0.10427010159628765, -0.05849270854197594, 0.3624449175019894, 0.06579130323120143,
    0.0009408010012579703, 0.16082978468002937, 1.4942237119920034, 1.5799772795882898])


def test_auto_segments_default_threshold_few_kernels(noisy_beat):
    x, ph = noisy_beat
    p, _model, err, approach = ecg_beat_fitter_gmm_auto_segments(x, ph)
    assert len(p) == 12 and approach == 6
    # MATLAB-Python parity (the same values are checked in matlab/tests/unit/test_beat_fitter_gmm.m)
    np.testing.assert_allclose(p, NOISY_PARAMS, rtol=0, atol=1e-8)
    assert err == pytest.approx(0.46402131883992564, abs=1e-8)
    # The default is 0.002 (also when None is passed).
    for thr in (0.002, None):
        np.testing.assert_array_equal(ecg_beat_fitter_gmm_auto_segments(x, ph, thr)[0], p)


def test_auto_segments_legacy_threshold_fits_noise(noisy_beat):
    x, ph = noisy_beat
    # The legacy threshold (0.0002) gives kernels to the noise segments; the smallest-error rules (15 and 18
    # kernels) are singular and are skipped: the best non-singular rule is kept.
    p, _model, err, approach = ecg_beat_fitter_gmm_auto_segments(x, ph, 0.0002)
    assert len(p) // 3 == 11 and approach == 4
    assert err == pytest.approx(0.328174144245469, abs=1e-8)
    # Without the rank check (rank_tol = 0, the legacy selection of the deprecated MATLAB ECGBeatFitterAuto0)
    # Which of the singular fits has the smallest error stops at the iteration limit and is decided by rounding
    # (Python: rule 5, 15 kernels; MATLAB: rule 6, 18 kernels).
    p_legacy, _model, err_legacy, approach = ecg_beat_fitter_gmm_auto_segments(x, ph, 0.0002, 0)
    assert len(p_legacy) // 3 in (15, 18) and approach in (5, 6) and err_legacy < err
    # A higher threshold keeps only the waves.
    assert len(ecg_beat_fitter_gmm_auto_segments(x, ph, min_segment_energy=0.05)[0]) // 3 <= 4


def test_auto_segments_all_singular_falls_back(noisy_beat):
    x, ph = noisy_beat
    # rank_tol = 1 makes every fit singular: the smallest error is kept, with a warning.
    with pytest.warns(RuntimeWarning, match="singular fit"):
        p, _model, err, approach = ecg_beat_fitter_gmm_auto_segments(x, ph, 0.002, rank_tol=1.0)
    p0, _model0, err0, approach0 = ecg_beat_fitter_gmm_auto_segments(x, ph, 0.002, 0)
    np.testing.assert_array_equal(p, p0)
    assert err == err0 and approach == approach0


def test_auto_segments_rule6_two_kernels_on_a_skewed_segment():
    # Item 159: on an off-center segment, rule 6 places the quarter and half points only (as in the
    # original ECGBeatFitterAuto0, whose three-quarter line wrote to the row of rule 5), so it differs
    # from rule 5 (three kernels). Positive two-wave beat: one segment (samples 1 to 250), peak at
    # sample 92, i.e. skewed. Rule 5 (three kernels) is singular; rule 6 (two kernels) fits the two
    # waves; with the three-quarter kernel added to rule 6 (the earlier 2026 revision), rule 1 was kept.
    ph = -np.pi + 2 * np.pi * np.arange(250) / 250
    x = ecg_gen_from_phase([0.59, 0.92, 0.13, 0.38, -1.62, -0.86], ph)
    sm = np.ravel(baseline_sliding_window(x, 5, "mn"))
    w = 250
    assert np.all(sm > 0) and abs(int(np.argmax(np.abs(sm))) + 1 - w / 2) > np.floor(w / 10)
    p, model, err, approach = ecg_beat_fitter_gmm_auto_segments(x, ph)
    assert approach == 6 and len(p) == 6 and err < 1e-4
    # Faithful transcription of the original rule 6 on this segment: kernels at ceil(w/4), ceil(w/2)
    idx = np.array([int(np.ceil(w / 4)), int(np.ceil(w / 2))]) - 1
    p6, model6, err6, _info = ecg_beat_fitter_gmm(sm, ph, np.r_[sm[idx], 0.01, 0.01, ph[idx]])
    np.testing.assert_array_equal(p, p6)
    np.testing.assert_array_equal(model, model6)
    assert err == err6
    # MATLAB-Python parity (the same values are checked in matlab/tests/unit/test_beat_fitter_gmm.m)
    np.testing.assert_allclose(p, [0.5688092244468096, 0.9159979726563604, 0.13490354883176156,
                                   0.3816296024531419, -1.6199837287891588, -0.8599637727833451],
                               rtol=0, atol=1e-8)


def test_fit_reports_the_jacobian_conditioning(beat):
    x, ph = beat
    _p, _model, _err, info = ecg_beat_fitter_gmm(x, ph, TRUE)
    assert 1e-6 < info["jacobian_sv_ratio"] <= 1
    # Two identical kernels: the Jacobian is rank-deficient.
    p2 = np.r_[0.5, 0.5, 0.05, 0.05, 0.0, 0.0]
    _p, _model, _err, info = ecg_beat_fitter_gmm(x, ph, p2, {"max_iter": 0})
    assert info["jacobian_sv_ratio"] < 1e-12


def test_auto_reaches_the_target_and_falls_back(beat):
    x, ph = beat
    rng(1)
    _, _, err, idx, method = ecg_beat_fitter_gmm_auto(x, ph, "min error", 5, 10, 2)
    assert err < 5 and method in range(14) and np.all((idx >= 0) & (idx < len(x)))
    rng(1)  # unreachable target: the 'fixed number' search follows and the best fit is returned
    _p, _model, err, idx, method = ecg_beat_fitter_gmm_auto(x, ph, "min error", 1e-12, 10, 1)
    assert method == 14 and np.isfinite(err)


def _ramp_beat():
    n = np.arange(1, 401)
    ph = -np.pi + 2 * np.pi * (n - 1) / 400

    def g(c, a, s):
        return a * np.exp(-(n - c) ** 2 / (2 * s ** 2))

    ramp = ((n >= 180) & (n <= 300)) * (n - 180) / 120 + (n > 300) * np.exp(-(n - 300.0))
    return g(90, 1, 6) + g(130, 0.02, 5) + g(170, -0.02, 5) + ramp + g(340, 0.03, 5), ph


def test_auto_significant_points_rule(beat):
    # 2026 update: each significant point is kept once and the energy
    # of a segment is counted from the last kept point; legacy=True keeps the rule of
    # ECGBeatFitterAuto. stopth = inf stops at the first candidate set: the returned indexes are
    # the significant peaks (method 0). Same values (1-based) as in MATLAB. The beat is the plain
    # (unwrapped) sum of the kernels of TRUE: the wrapped T-wave tail at the start of the beat
    # (2.2e-4 of the T amplitude) would add a significant point at sample 37 and hide the legacy
    # duplicate.
    _x, ph = beat
    x = gaussian_mixture_model({"alpha": TRUE[:5], "b": TRUE[5:10], "theta": TRUE[10:]}, ph)
    _p, _m, _e, idx_new, method = ecg_beat_fitter_gmm_auto(x, ph, "min error", np.inf, 10, 1)
    assert method == 0
    np.testing.assert_array_equal(idx_new + 1, [94, 143, 151, 158, 223])  # no duplicate kernel
    _p, _m, _e, idx_legacy, _ = ecg_beat_fitter_gmm_auto(x, ph, "min error", np.inf, 10, 1, legacy=True)
    np.testing.assert_array_equal(idx_legacy + 1, [94, 94, 143, 151, 158, 223])  # 94 stored twice
    # Constructed beat: peaks at 90 (wave), 130 and 170 (ripples), 297 (end of a slow ramp from
    # sample 180, sharp fall) and 340 (ripple). With energyth = 0.09, 170 is skipped (segment
    # 130:170 is weak) and 297 is kept (130:297 holds the ramp). The segment of 340 is 297:340
    # (sharp fall and ripple, about 7% of the energy): not kept. The legacy segment starts at the
    # skipped candidate 170 and counts the ramp again (170:340, about 79%): kept.
    x, ph = _ramp_beat()
    idx_new = ecg_beat_fitter_gmm_auto(x, ph, "min error", np.inf, 10, 1, 0.09)[3]
    np.testing.assert_array_equal(idx_new + 1, [90, 130, 297])
    idx_legacy = ecg_beat_fitter_gmm_auto(x, ph, "min error", np.inf, 10, 1, 0.09, legacy=True)[3]
    np.testing.assert_array_equal(idx_legacy + 1, [90, 130, 297, 340])


@pytest.mark.parametrize("n", [40, 60])
def test_auto_short_beat_skips_the_lowpass(n):
    # 45/N >= 0.5: the lowpass is skipped (N <= 45 raised an error, 45 < N <= 90 an aliased cut-off warning)
    ph = -np.pi + 2 * np.pi * np.arange(n) / n
    x = 1.2 * np.exp(-(ph / 0.1) ** 2 / 2) + 0.3 * np.exp(-((ph - 1.5) / 0.3) ** 2 / 2)
    rng(1)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        _p, model, err, _idx, _method = ecg_beat_fitter_gmm_auto(x, ph, "min error", 5, 10, 1)
    assert model.shape == (n,) and np.isfinite(err)


def test_gui_non_interactive(beat):
    x, ph = beat
    p, _model, err = ecg_beat_fitter_gmm_gui(x, None, ph, options={"init_phases": TRUE[10:], "interactive": False})
    assert err < 0.5 and len(p) == 15
    p2, _, err2 = ecg_beat_fitter_gmm_gui(x, None, ph, options={"init_params": TRUE, "interactive": False,
                                                                 "optimize": False})
    np.testing.assert_array_equal(p2, TRUE)
    assert err2 < 1e-20


def test_gui_scripted_actions(beat):
    x, ph = beat
    gui = EcgBeatFitterGui(x, 0.01 * np.ones_like(x), ph, "test")
    fig = gui.show(interactive=True)
    for th in TRUE[10:]:
        gui.add_kernel(th)
    assert len(gui.K) == 5
    gui.move_kernel(4, 1.45, 0.25)
    gui.scale_width(4, 2.0)
    gui.optimize()
    _, _, err = gui.result()
    assert err < 0.5 and "fitted" in gui.fit_info
    gui.remove_kernel(0)
    assert len(gui.K) == 4
    gui.undo()
    assert len(gui.K) == 5
    gui.reset()
    assert len(gui.K) == 0
    gui.auto()
    assert len(gui.K) > 0
    gui.export()
    assert gui.exported and gui.closed
    plt.close(fig)


def test_gui_mouse_events(beat):
    x, ph = beat
    gui = EcgBeatFitterGui(x, None, ph)
    gui.show(interactive=True)

    class Ev:
        def __init__(self, xd, yd, button):
            self.inaxes, self.xdata, self.ydata, self.button, self.key = gui.ax, xd, yd, button, None

    gui._on_press(Ev(0.0, 0.5, 1))      # add
    assert len(gui.K) == 1
    gui._on_press(Ev(0.0, gui.K[0, 0], 1))  # drag the marker
    gui._on_motion(Ev(0.05, 0.9, 1))
    gui._on_release(None)
    assert gui.K[0, 2] == pytest.approx(0.05) and gui.K[0, 0] == pytest.approx(0.9)
    gui._on_scroll(Ev(0.05, 0.9, "down"))  # as MATLAB: scrolling down widens
    assert gui.K[0, 1] == pytest.approx(0.044)
    gui._on_scroll(Ev(0.05, 0.9, "up"))
    assert gui.K[0, 1] == pytest.approx(0.04)
    gui._on_press(Ev(0.05, 0.9, 3))     # right click: delete
    assert len(gui.K) == 0
    gui.cancel()
    assert not gui.exported


def test_gui_extrema_initialization(beat):
    x, ph = beat
    p, _, err = ecg_beat_fitter_gmm_gui(x, None, ph, options={"init_phases": "extrema", "interactive": False})
    L = len(p) // 3
    assert 3 <= L <= 8 and err < 5.0  # the small P wave (below 10% prominence) has no kernel
    assert np.min(np.abs(p[2 * L:] - TRUE[12])) < 0.05  # a kernel at the R wave
    with pytest.raises(ValueError):
        ecg_beat_fitter_gmm_gui(x, None, ph, options={"init_phases": "bogus", "interactive": False})


def test_help_example_runs():
    # The Examples section of the help is a valid doctest (an import line had lost its prompt).
    import doctest
    import importlib

    mod = importlib.import_module("oset.ecg.modeling.ecg_beat_fitter_gmm")  # the module, not the function
    rng(0)
    result = doctest.testmod(mod, optionflags=doctest.ELLIPSIS)
    assert result.attempted > 0 and result.failed == 0
