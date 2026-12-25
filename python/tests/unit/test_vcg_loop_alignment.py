"""Unit tests of oset.ecg.features.vcg_loop_alignment (Sornmo 1998 loop alignment), mirrored in
matlab/tests/unit/test_vcg_loop_alignment.m.

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

import numpy as np
import pytest

from oset.ecg.features.vcg_loop_alignment import vcg_loop_alignment

SEG, DELTA = 100, 10  # segment length and largest shift (samples)


def reference_loop():
    """A non-planar loop of SEG + 2 DELTA samples (3 leads)."""
    t = np.linspace(0, 1, SEG + 2 * DELTA)
    return np.vstack([np.sin(2 * np.pi * t), 0.5 * np.sin(4 * np.pi * t), t * np.cos(2 * np.pi * t)])


def rot(axis, a):
    """Right-handed rotation by a (rad) about axis 'x', 'y' or 'z'."""
    c, s = np.cos(a), np.sin(a)
    return {"x": np.array([[1, 0, 0], [0, c, -s], [0, s, c]]),
            "y": np.array([[c, 0, s], [0, 1, 0], [-s, 0, c]]),
            "z": np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])}[axis]


def record(q, scale, tau, center=200, n=400):
    """A record holding scale * q * (reference loop) placed so that the segment at `center` (0-based) is the
    reference shifted by tau samples."""
    ref = reference_loop()
    x = np.zeros((3, n))
    start = center - SEG // 2 - DELTA - tau  # window start minus the shift
    x[:, start:start + ref.shape[1]] = scale * q @ ref
    return x, ref


@pytest.mark.parametrize("tau", [-4, 0, 7])
def test_recovers_shift_scale_and_rotation(tau):
    q = rot("x", 0.1) @ rot("y", -0.2) @ rot("z", 0.3)
    x, ref = record(q, 1.3, tau)
    aligned, t, a, qh, res, theta, euler = vcg_loop_alignment(x, [200], SEG, DELTA, ref, True)
    assert t[0] == tau
    assert a[0] == pytest.approx(1.3, rel=1e-12)
    np.testing.assert_allclose(qh[:, :, 0], q, atol=1e-12)
    np.testing.assert_allclose(euler[:, 0], [0.1, -0.2, 0.3], atol=1e-12)
    assert theta[0] == pytest.approx(np.arccos((np.trace(q) - 1) / 2), abs=1e-12)
    assert res[0] < 1e-12
    # the aligned segment is the reference segment
    np.testing.assert_allclose(aligned[:, :, 0], ref[:, DELTA:DELTA + SEG], atol=1e-12)


def test_reflection_unconstrained_and_proper():
    q = rot("z", 0.4) @ np.diag([1.0, 1.0, -1.0])  # an improper orthonormal matrix
    x, ref = record(q, 0.8, 2)
    _, _, _, qh, res, theta, euler = vcg_loop_alignment(x, [200], SEG, DELTA, ref)
    np.testing.assert_allclose(qh[:, :, 0], q, atol=1e-12)  # Sornmo (1998): Q may include the reflection
    assert np.linalg.det(qh[:, :, 0]) < 0 and np.isnan(theta[0]) and np.all(np.isnan(euler))
    _, _, _, qp, resp, thetap, _ = vcg_loop_alignment(x, [200], SEG, DELTA, ref, True)
    assert np.linalg.det(qp[:, :, 0]) == pytest.approx(1.0)
    assert resp[0] > res[0] and np.isfinite(thetap[0])


def test_default_reference_window_outside_and_orientation():
    q = rot("y", 0.2)
    x, _ = record(q, 1.0, 0)
    centers = np.array([[200, 5]])  # a row; the second window leaves the record
    out = vcg_loop_alignment(x, centers, SEG, DELTA)
    aligned, t, a, qh, res, theta, euler = out
    assert aligned.shape == (3, SEG, 2) and qh.shape == (3, 3, 2) and euler.shape == (3, 2)
    for v in (t, a, res, theta):
        assert v.shape == (2,) and np.isnan(v[1])
    # one valid window: the default reference is that window, so the fit is exact
    assert t[0] == 0 and a[0] == pytest.approx(1.0) and res[0] < 1e-12
    np.testing.assert_allclose(qh[:, :, 0], np.eye(3), atol=1e-12)


def test_window_with_nan_is_skipped():
    # A window holding a NaN sample gives NaN outputs and stays out of the default reference (the SVD failed on it)
    x, _ = record(rot("z", 0.1), 1.0, 0)
    x[1, 330] = np.nan
    aligned, t, a, qh, res, theta, euler = vcg_loop_alignment(x, [200, 330], SEG, DELTA)
    for v in (t, a, res, theta):
        assert np.isnan(v[1]) and np.isfinite(v[0])
    assert np.all(np.isnan(aligned[:, :, 1])) and np.all(np.isnan(qh[:, :, 1])) and np.all(np.isnan(euler[:, 1]))
    assert t[0] == 0 and a[0] == pytest.approx(1.0) and res[0] < 1e-12  # the reference is the finite window
    with pytest.raises(ValueError, match="no window"):
        vcg_loop_alignment(x, [330], SEG, DELTA)


def test_two_leads_have_no_angles():
    x, ref = record(np.eye(3), 1.0, 0)
    _, _, _, qh, _, theta, euler = vcg_loop_alignment(x[:2], [200], SEG, DELTA, ref[:2], True)
    assert qh.shape == (2, 2, 1) and np.isnan(theta[0]) and np.all(np.isnan(euler))


def test_errors():
    x, ref = record(np.eye(3), 1.0, 0)
    with pytest.raises(ValueError):
        vcg_loop_alignment(x[0], [200], SEG, DELTA)  # a single lead
    with pytest.raises(ValueError):
        vcg_loop_alignment(x, [200.5], SEG, DELTA)
    with pytest.raises(ValueError):
        vcg_loop_alignment(x, [200], 0, DELTA)
    with pytest.raises(ValueError):
        vcg_loop_alignment(x, [200], SEG, -1)
    with pytest.raises(ValueError):
        vcg_loop_alignment(x, [200], SEG, DELTA, ref[:, :-1])
    with pytest.raises(ValueError):
        vcg_loop_alignment(x, [5], SEG, DELTA)  # no window inside the record (default reference)
