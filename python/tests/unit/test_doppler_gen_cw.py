"""Unit tests of doppler_gen_cw: the Doppler shift and the amplitude of a reflector at constant velocity, the phase
and the attenuation along a known path, the beam angle, the leakage (a constant term, not attenuated), a receding
reflector, vectors of any orientation, and input validation. Mirrored by matlab/tests/unit/test_doppler_gen_cw.m.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
import pytest

from oset.acoustic import doppler_gen_cw

pytestmark = pytest.mark.unit

FS, F0, C = 4000.0, 2e6, 1540.0


def _inst_freq(x, fs=FS):
    return np.diff(np.unwrap(np.angle(x))) * fs / (2 * np.pi)


def test_constant_velocity():
    v = 0.1
    x, fd = doppler_gen_cw(np.full(8000, v), FS, F0, 0.5, 5.0)
    assert x.shape == fd.shape == (8000,) and np.iscomplexobj(x)
    assert np.allclose(fd, 2 * F0 * v / C)
    assert np.allclose(_inst_freq(x), fd[0], rtol=1e-6)
    # amplitude exp(-2 alpha d) and phase -4 pi f0 d / c along d(t) = 0.5 - v t
    d = 0.5 - v * np.arange(8000) / FS
    assert np.allclose(np.abs(x), np.exp(-2 * 5.0 * d)) and abs(x[0]) == pytest.approx(np.exp(-5.0))
    assert np.allclose(x, np.exp(-10 * d) * np.exp(-4j * np.pi * F0 * d / C), atol=1e-9)


def test_angle_reflectivity_and_receding():
    v = np.full(2000, -0.2)  # away from the transducer: negative shift, growing distance
    x, fd = doppler_gen_cw(v, FS, F0, 0.05, 2.0, 0.3, np.pi / 3, 0.0, 1500.0)
    assert np.allclose(fd, 2 * F0 * (-0.2) * 0.5 / 1500.0) and np.allclose(_inst_freq(x), fd[0], rtol=1e-6)
    d = 0.05 + 0.1 * np.arange(2000) / FS
    assert np.allclose(np.abs(x), 0.3 * np.exp(-4.0 * d))
    # motion across the beam: no shift, a constant echo
    x90, fd90 = doppler_gen_cw(v, FS, F0, 0.05, 2.0, 1.0, np.pi / 2)
    assert np.max(np.abs(fd90)) < 1e-9 and np.allclose(x90, x90[0])


def test_leakage_is_a_constant_term():
    v = 0.05 * np.sin(2 * np.pi * 2 * np.arange(4000) / FS)
    x0, _ = doppler_gen_cw(v, FS, F0, 0.1, 5.0)
    x1, fd = doppler_gen_cw(v, FS, F0, 0.1, 5.0, 1.0, 0.0, 0.25)
    assert np.allclose(x1 - x0, 0.25)
    # the distance is the trapezoidal integral of the velocity: back to the depth after each period
    assert abs(x0[2000]) == pytest.approx(abs(x0[0]), rel=1e-9)
    assert np.allclose(_inst_freq(x0)[100:-100], ((fd[1:] + fd[:-1]) / 2)[100:-100], atol=1e-6)


def test_orientation_and_empty():
    v = np.linspace(0, 0.1, 50)
    a = doppler_gen_cw(v, FS, F0, 0.5, 5.0)
    for u in (v.reshape(1, -1), v.reshape(-1, 1), list(v)):
        b = doppler_gen_cw(u, FS, F0, 0.5, 5.0)
        assert np.array_equal(a[0], b[0]) and np.array_equal(a[1], b[1]) and b[0].ndim == 1
    x, fd = doppler_gen_cw([], FS, F0, 0.5, 5.0)
    assert x.size == 0 and fd.size == 0


def test_bad_input():
    with pytest.raises(ValueError, match="exceeds fs/2"):
        doppler_gen_cw(np.full(10, 5.0), FS, F0, 0.1, 5.0)
    with pytest.raises(ValueError, match="reaches the transducer"):
        doppler_gen_cw(np.full(8000, 0.5), FS, F0, 0.5, 5.0)
    for args in ((0.0, F0, 0.5), (FS, 0.0, 0.5), (FS, F0, 0.0)):
        with pytest.raises(ValueError, match="positive"):
            doppler_gen_cw(np.zeros(5), *args, 5.0)
    with pytest.raises(ValueError, match="positive"):
        doppler_gen_cw(np.zeros(5), FS, F0, 0.5, 5.0, c=0)
