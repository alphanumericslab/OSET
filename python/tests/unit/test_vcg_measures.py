"""Unit tests of the VCG functions (oset.ecg.modeling.vcg_construction and the vcg_* features of oset.ecg.features),
ported from the ecg-diagnosis project (tests/measure/test_vcg.py); the lead-vector method tests (item 68) are
mirrored in matlab/tests/unit/test_ecg_vcg_features.m.

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

import math

import numpy as np
import pytest

import oset.ecg.features
from oset.ecg.features import _vcg_window
from oset.ecg.features.vcg_at import vcg_at
from oset.ecg.features.vcg_magnitude import vcg_magnitude
from oset.ecg.features.vcg_max_vector import vcg_max_vector
from oset.ecg.features.vcg_mean_spatial_velocity import vcg_mean_spatial_velocity
from oset.ecg.features.vcg_mean_vector import vcg_mean_vector
from oset.ecg.features.vcg_plane_angle import vcg_plane_angle
from oset.ecg.features.vcg_rotation_index import vcg_rotation_index
from oset.ecg.features.vcg_spatial_velocity import vcg_spatial_velocity
from oset.ecg.modeling.vcg_construction import (
    DEFAULT_LEAD_VECTORS,
    INDEPENDENT_LEADS,
    INVERSE_DOWER_MATRIX,
    KORS_MATRIX,
    LEADS,
    vcg_construction,
)

FS_HZ = 500.0


X_ROW, Y_ROW, Z_ROW = 0, 1, 2


X_ROW, Y_ROW, Z_ROW = 0, 1, 2


X_ROW, Y_ROW, Z_ROW = 0, 1, 2


N_SAMPLES = 50


RIGHT_ANGLE_DEG = 90.0


HALF_TURN_DEG = 180.0


def _rows(**amps):
    """8 x 1 independent leads with the given amplitudes (others 0)."""
    return np.array([[amps.get(lead, 0.0)] for lead in INDEPENDENT_LEADS])


EXTRA_LEAD_AMP = 5.0


def test_published_coefficients_as_reproduced_by_vondrak2022():
    """Spot checks of Tables 1 and 2 of Vondrak 2022 (doi:10.1109/JTEHM.2022.3167009)."""
    kors_x_v6, kors_y_ii, kors_z_v1 = 0.54, 0.93, -0.43                  # unitless
    dower_x_v5, dower_y_ii, dower_z_v2 = 0.239, 0.887, -0.310            # unitless
    v6, ii, v1, v5, v2 = (INDEPENDENT_LEADS.index(n) for n in ("V6", "II", "V1", "V5", "V2"))
    assert KORS_MATRIX[X_ROW, v6] == kors_x_v6 and KORS_MATRIX[Y_ROW, ii] == kors_y_ii
    assert KORS_MATRIX[Z_ROW, v1] == kors_z_v1
    assert INVERSE_DOWER_MATRIX[X_ROW, v5] == dower_x_v5 and INVERSE_DOWER_MATRIX[Y_ROW, ii] == dower_y_ii
    assert INVERSE_DOWER_MATRIX[Z_ROW, v2] == dower_z_v2
    assert KORS_MATRIX.shape == INVERSE_DOWER_MATRIX.shape == (len("XYZ"), len(INDEPENDENT_LEADS))


@pytest.mark.parametrize('method, matrix', [('kors', KORS_MATRIX), ('inverse_dower', INVERSE_DOWER_MATRIX)])
def test_one_lead_gives_its_column(method, matrix):
    for k, lead in enumerate(INDEPENDENT_LEADS):
        out = vcg_construction(_rows(**{lead: 1.0}), INDEPENDENT_LEADS, method=method)
        assert np.allclose(out[:, 0], matrix[:, k])


def test_rows_are_found_by_name_and_extra_leads_ignored():
    names = ("aVR",) + tuple(reversed(INDEPENDENT_LEADS))
    ecg = np.vstack([[[EXTRA_LEAD_AMP]], _rows(V6=1.0)[::-1]])
    v6 = INDEPENDENT_LEADS.index("V6")
    assert np.allclose(vcg_construction(ecg, names, method="kors")[:, 0], KORS_MATRIX[:, v6])


def test_matrix_methods_ignore_case_and_underscore():
    rng = np.random.default_rng(5)
    ecg = rng.standard_normal((len(INDEPENDENT_LEADS), 40))
    odd = [n.upper() if k % 2 else n.lower() for k, n in enumerate(INDEPENDENT_LEADS)]
    odd[-1] = "V_6"
    for method in ("kors", "inverse_dower", "quasi_orthogonal"):
        assert np.allclose(vcg_construction(ecg, odd, method=method),
                           vcg_construction(ecg, INDEPENDENT_LEADS, method=method))
    m = ((1.0, 0.0), (0.0, 1.0), (1.0, 1.0))
    assert np.allclose(vcg_construction(ecg, odd, method="matrix", matrix=m, matrix_leads=("i", "v6")),
                       np.asarray(m) @ ecg[[INDEPENDENT_LEADS.index("I"), INDEPENDENT_LEADS.index("V6")]])


def test_custom_matrix_and_refusals():
    m = ((1.0, 0.0), (0.0, 1.0), (0.0, -1.0))
    i_mv, v2_mv = 2.0, 3.0                                              # mV
    out = vcg_construction([[i_mv], [v2_mv]], ("I", "V2"), method="matrix", matrix=m, matrix_leads=("I", "V2"))
    assert out[:, 0].tolist() == [i_mv, v2_mv, -v2_mv]
    with pytest.raises(ValueError):
        vcg_construction([[1.0]], ("I",), method="kors")                                   # V1-V6, II missing
    with pytest.raises(ValueError):
        vcg_construction(_rows(), INDEPENDENT_LEADS, method="frank")
    with pytest.raises(ValueError):
        vcg_construction([[1.0]], ("I",), method="matrix", matrix=((1.0,),), matrix_leads=("I",))


@pytest.mark.parametrize('v, plane, want', [((1, 0, 0), 'frontal', 0.0), ((0, 1, 0), 'frontal', RIGHT_ANGLE_DEG), ((0, -1, 0), 'frontal', -RIGHT_ANGLE_DEG), ((-1, 0, 0), 'frontal', HALF_TURN_DEG), ((0, 0, 1), 'horizontal', RIGHT_ANGLE_DEG), ((0, 0, -1), 'horizontal', -RIGHT_ANGLE_DEG), ((-1, 0, 0), 'horizontal', HALF_TURN_DEG), ((0, 1, 1), 'sagittal', RIGHT_ANGLE_DEG / 2)])
def test_plane_angles(v, plane, want):
    assert vcg_plane_angle(v, plane) == pytest.approx(want)


@pytest.mark.parametrize('v, plane, want', [((0, 0, 1), 'horizontal', -RIGHT_ANGLE_DEG), ((0, 0, -1), 'horizontal', RIGHT_ANGLE_DEG), ((1, 0, 0), 'horizontal', 0.0), ((-1, 0, 0), 'horizontal', HALF_TURN_DEG), ((0, 0, -1), 'sagittal', 0.0), ((0, 0, 1), 'sagittal', HALF_TURN_DEG), ((0, 1, 0), 'sagittal', RIGHT_ANGLE_DEG), ((0, 1, -1), 'sagittal', RIGHT_ANGLE_DEG / 2), ((1, 1, 1), 'frontal', RIGHT_ANGLE_DEG / 2)])
def test_plane_angles_anterior_convention(v, plane, want):
    # Sur et al. 2013: the anterior end of Z (Z posterior +) is +90 deg of the azimuth.
    assert vcg_plane_angle(v, plane, convention="anterior") == pytest.approx(want)


def test_plane_angle_conventions():
    rng = np.random.default_rng(156)
    loop = rng.standard_normal((3, 50))
    for plane in ("frontal", "horizontal", "sagittal"):
        # The default is the posterior convention, bitwise.
        assert np.array_equal(vcg_plane_angle(loop, plane), vcg_plane_angle(loop, plane, convention="posterior"))
        # The anterior convention equals the posterior one of the vector with Z reversed.
        mirrored = loop * np.array([[1.0], [1.0], [-1.0]])
        assert np.array_equal(vcg_plane_angle(loop, plane, convention="anterior"), vcg_plane_angle(mirrored, plane))
    # A single vector in any orientation gives a float.
    for shape in ((3,), (1, 3), (3, 1)):
        assert vcg_plane_angle(np.reshape([1.0, 1.0, -1.0], shape), "horizontal") == pytest.approx(-RIGHT_ANGLE_DEG / 2)
    with pytest.raises(ValueError):
        vcg_plane_angle((1, 0, 0), "horizontal", convention="frank")


def test_plane_angle_flip_and_zero():
    assert vcg_plane_angle((0, 0, 1), "horizontal", flip_second=True) == pytest.approx(-RIGHT_ANGLE_DEG)
    assert math.isnan(vcg_plane_angle((0, 0, 0), "frontal"))
    assert math.isnan(vcg_plane_angle((0, 0, 1), "frontal"))


def _line_loop(direction, peak=1.0):
    """A triangle along one direction: 0 -> peak -> 0 over N_SAMPLES + 1 samples."""
    half = N_SAMPLES // 2
    s = np.concatenate([np.linspace(0, peak, half + 1), np.linspace(peak, 0, half + 1)[1:]])
    return np.outer(np.asarray(direction, dtype=float), s)


def test_max_and_mean_vector():
    d = np.array([3.0, 4.0, 12.0])
    loop = _line_loop(d)
    k, v = vcg_max_vector(loop, 0, loop.shape[1] - 1)
    assert k == N_SAMPLES // 2 and np.allclose(v, d)
    assert vcg_magnitude(v[:, None])[0] == pytest.approx(np.linalg.norm(d))
    assert vcg_magnitude(v[:, None], "horizontal")[0] == pytest.approx(np.hypot(d[X_ROW], d[Z_ROW]))
    trapezoid = (loop[:, :-1] + loop[:, 1:]).sum(axis=1) / 2 / N_SAMPLES
    assert np.allclose(vcg_mean_vector(loop, 0, N_SAMPLES), trapezoid)
    half = N_SAMPLES / 2
    assert np.allclose(vcg_mean_vector(loop, 0, half), d / 2)              # the mean of the rising half
    assert np.allclose(vcg_at(loop, half / 2), d / 2)
    with pytest.raises(ValueError):
        vcg_max_vector(loop, 0, N_SAMPLES + 1)


def test_vcg_at():
    loop = np.array([[0.0, 2.0, 4.0, 6.0], [1.0, 1.0, 3.0, 3.0], [0.0, -1.0, -2.0, -3.0]])
    assert np.array_equal(vcg_at(loop, 2), loop[:, 2])                      # a whole sample: that sample, exactly
    assert np.allclose(vcg_at(loop, 1.5), [3.0, 2.0, -1.5])                 # midpoint of samples 1 and 2
    assert np.allclose(vcg_at(loop, 1.25), [2.5, 1.5, -1.25])
    assert np.array_equal(vcg_at(loop, 3), loop[:, 3])                      # the last sample: no right neighbour
    assert np.array_equal(vcg_at(loop, 0), loop[:, 0])
    five = np.arange(20.0).reshape(4, 5).T                                  # k = 5 leads x 4 samples
    v = vcg_at(five, 0.5)
    assert v.shape == (5,) and np.allclose(v, (five[:, 0] + five[:, 1]) / 2)
    assert np.allclose(vcg_at([0.0, 10.0, 20.0], 1.5), [15.0])              # a 1-D array is one lead
    for t in (-0.5, 3.01, np.nan):
        with pytest.raises(ValueError):
            vcg_at(loop, t)


def test_vcg_at_public_and_private_paths_are_one_object():
    """ecg-diagnosis imports the former private path; it must stay the public function."""
    assert _vcg_window.vcg_at is oset.ecg.features.vcg_at is vcg_at
    assert oset.ecg.vcg_at is vcg_at


def test_spatial_velocity_of_a_ramp():
    slope = np.array([1.0, -2.0, 2.0])          # mV per sample, per lead
    ramp = np.outer(slope, np.arange(N_SAMPLES, dtype=float))
    euc = vcg_spatial_velocity(ramp, FS_HZ)
    l1 = vcg_spatial_velocity(ramp, FS_HZ, norm="sum_abs")
    assert np.allclose(euc, np.linalg.norm(slope) * FS_HZ)
    assert np.allclose(l1, np.abs(slope).sum() * FS_HZ)
    with pytest.raises(ValueError):
        vcg_spatial_velocity(ramp, FS_HZ, norm="max")
    window = (2.5, 10.25)                                                  # samples (fractional ends)
    assert vcg_mean_spatial_velocity(ramp, FS_HZ, *window) == pytest.approx(np.linalg.norm(slope) * FS_HZ)
    assert vcg_mean_spatial_velocity(ramp, FS_HZ, *window, norm="sum_abs") == pytest.approx(np.abs(slope).sum() * FS_HZ)


def test_rotation_index_of_circles():
    t = np.linspace(0, 2 * math.pi, N_SAMPLES)
    ccw = np.vstack([np.cos(t), np.zeros_like(t), np.sin(t)])          # X, Y, Z: counterclockwise in (X, Z)
    cw = ccw * np.array([[1.0], [1.0], [-1.0]])
    full_scale_pct = 100.0                                              # pct
    assert vcg_rotation_index(ccw, 0, N_SAMPLES - 1) == pytest.approx(full_scale_pct)
    assert vcg_rotation_index(cw, 0, N_SAMPLES - 1) == pytest.approx(-full_scale_pct)
    assert vcg_rotation_index(cw, 0, N_SAMPLES - 1, clockwise_positive=True) == pytest.approx(full_scale_pct)
    assert math.isnan(vcg_rotation_index(_line_loop((1, 0, 1)), 0, N_SAMPLES))


# ------------------------------------------------------------------ the "lead_vectors" method (item 68)
TWELVE_LEADS = LEADS[:12]
INV_DOWER_ROUNDING = 5e-4   # unitless: half the last printed decimal of the inverse Dower matrix (3 decimals)
DIPOLE_TOL = 1e-12          # unit of the heart vector: least-squares recovery of an exact dipole


#: Dower et al. 1980, Table I (12 leads), and the unit Frank lead vectors (rows [X, Y, Z], Frank frame), typed here
#: independently of the module so that a mistyped coefficient fails the dipole test
DOWER_TABLE = np.array([
    [0.632, -0.235, 0.059], [0.235, 1.066, -0.132], [-0.397, 1.301, -0.191], [-0.434, -0.415, 0.037],
    [0.515, -0.768, 0.125], [-0.081, 1.184, -0.162], [-0.515, 0.157, -0.917], [0.044, 0.164, -1.387],
    [0.882, 0.098, -1.277], [1.213, 0.127, -0.601], [1.125, 0.127, -0.086], [0.831, 0.076, 0.230],
    [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]])


def _dower(leads):
    return DOWER_TABLE[[LEADS.index(lead) for lead in leads]]


def test_vcg_default_lead_vectors_are_dower_table():
    assert np.array_equal(DEFAULT_LEAD_VECTORS, DOWER_TABLE)
    # through the function: each lead with Vx, Vy, Vz recovers a dipole only if its default vector is the table's
    h = np.random.default_rng(2).standard_normal((3, N_SAMPLES))
    for lead in TWELVE_LEADS:
        leads = ("Vx", "Vy", "Vz", lead)
        np.testing.assert_allclose(vcg_construction(_dower(leads) @ h, leads), h, rtol=0, atol=DIPOLE_TOL)
    # III, aVR, aVL, aVF of Table I follow from I and II (Einthoven, Goldberger) to the table's rounding
    i, ii = DOWER_TABLE[0], DOWER_TABLE[1]
    derived = np.vstack([ii - i, -(i + ii) / 2, i - ii / 2, ii - i / 2])
    assert np.abs(DOWER_TABLE[2:6] - derived).max() <= INV_DOWER_ROUNDING + DIPOLE_TOL


@pytest.mark.parametrize("leads", [INDEPENDENT_LEADS, TWELVE_LEADS,
                                   ("V1", "V2", "V3", "V4", "V5", "V6", "II", "aVF"), ("Vx", "Vy", "Vz"),
                                   ("III", "aVL", "V1", "V2", "V3", "V4", "V5", "V6"),
                                   ("aVL", "aVR", "V1", "V2", "V3", "V4", "V5", "V6")])
def test_vcg_lead_vectors_recover_dipole(leads):
    h = np.random.default_rng(3).standard_normal((3, N_SAMPLES))
    np.testing.assert_allclose(vcg_construction(_dower(leads) @ h, list(leads)), h, rtol=0, atol=DIPOLE_TOL)
    # a 12-lead name variant: case and '_' ignored
    np.testing.assert_allclose(vcg_construction(_dower(leads) @ h, [n.upper().replace("V", "V_") for n in leads]),
                               h, rtol=0, atol=DIPOLE_TOL)


def test_vcg_lead_vectors_equal_inverse_dower():
    w = vcg_construction(np.eye(len(INDEPENDENT_LEADS)), INDEPENDENT_LEADS)      # the transform, column by column
    assert np.abs(w - INVERSE_DOWER_MATRIX).max() < INV_DOWER_ROUNDING
    e = np.random.default_rng(4).standard_normal((12, N_SAMPLES))
    rows = [TWELVE_LEADS.index(lead) for lead in INDEPENDENT_LEADS]
    np.testing.assert_allclose(vcg_construction(e, TWELVE_LEADS), w @ e[rows], rtol=0, atol=DIPOLE_TOL)


def test_vcg_lead_vectors_12_leads_equal_8():
    e = np.random.default_rng(5).standard_normal((12, N_SAMPLES))
    rows = [TWELVE_LEADS.index(lead) for lead in INDEPENDENT_LEADS]
    assert np.array_equal(vcg_construction(e, TWELVE_LEADS), vcg_construction(e[rows], INDEPENDENT_LEADS))
    # without I and II: the first two limb leads in the order I, II, III, aVF, aVL, aVR (here III and aVF)
    names = ["aVR", "aVF", "III", "V1", "V2", "V3", "V4", "V5", "V6"]
    x = np.random.default_rng(6).standard_normal((len(names), N_SAMPLES))
    np.testing.assert_allclose(vcg_construction(x, names), np.linalg.pinv(_dower(names[1:])) @ x[1:], rtol=0,
                               atol=DIPOLE_TOL)


def test_vcg_lead_vectors_custom_used_as_given():
    h = np.random.default_rng(7).standard_normal((3, N_SAMPLES))
    leads = ("I", "II", "V2")
    lv = {lead: 2.0 * DEFAULT_LEAD_VECTORS[LEADS.index(lead)] for lead in leads}     # not normalized
    np.testing.assert_allclose(vcg_construction(_dower(leads) @ h, leads, lv), h / 2, rtol=0, atol=DIPOLE_TOL)
    # a custom I or II: III, aVR, aVL, aVF follow by Einthoven's and Goldberger's equations
    i, ii = np.array([1.0, 0.0, 0.0]), np.array([0.5, 1.0, 0.0])
    names = ("aVR", "aVL", "V1", "V6")
    e = np.vstack([-(i + ii) / 2, i - ii / 2, _dower(("V1", "V6"))]) @ h
    np.testing.assert_allclose(vcg_construction(e, names, {"I": i, "II": ii}), h, rtol=0, atol=DIPOLE_TOL)


def test_vcg_lead_vectors_legacy():
    """legacy=True: the 2023 method (unit vectors, division by their sum); bitwise checked against the stored
    pre-change outputs in tests/reference/python_data/vcg_construction/*_legacy.mat."""
    e = np.random.default_rng(8).standard_normal((3, N_SAMPLES))
    np.testing.assert_allclose(vcg_construction(e, ["Vx", "Vy", "Vz"], legacy=True), e, rtol=0, atol=DIPOLE_TOL)
    old_i, old_vx = np.array([0.0, 1.0, 0.0]), np.array([1.0, 0.0, 0.0])         # 2023 frame: y left, x anterior
    with np.errstate(invalid="ignore"):                                          # 0/0 on z
        out = vcg_construction(e[:2], ["I", "Vx"], legacy=True)
        want = (np.outer(old_i, e[0]) + np.outer(old_vx, e[1])) / (old_i + old_vx)[:, None]
    np.testing.assert_allclose(out, want)
    assert np.isnan(out[2]).all()                                               # no lead vector on z
    k = vcg_construction(_rows(V6=1.0), INDEPENDENT_LEADS, method="kors", legacy=True)   # no effect on a matrix
    assert np.array_equal(k, vcg_construction(_rows(V6=1.0), INDEPENDENT_LEADS, method="kors"))


def test_vcg_lead_vectors_errors():
    e = np.ones((3, N_SAMPLES))
    with pytest.raises(ValueError, match="lead I is given more than once"):
        vcg_construction(e, ["I", "i", "V1"])
    with pytest.raises(ValueError, match=r"span 2 dimension\(s\)"):
        vcg_construction(e, ["I", "II", "aVF"])                                     # aVF not used: rank 2
    with pytest.raises(ValueError, match="undefined lead name: Q"):
        vcg_construction(e, ["Vx", "Vy", "Q"])
    with pytest.raises(ValueError, match="unknown lead in lead_vectors: v1"):
        vcg_construction(e, ["Vx", "Vy", "Vz"], {"v1": [1, 0, 0]})
    with pytest.raises(ValueError, match="the lead vector of Vx must have 3 elements"):
        vcg_construction(e, ["Vx", "Vy", "Vz"], {"Vx": [1, 0]})
    with pytest.raises(ValueError, match="2 lead names for 3 rows"):
        vcg_construction(e, ["Vx", "Vy"])


def test_vcg_quasi_orthogonal():
    e = np.random.default_rng(9).standard_normal((12, N_SAMPLES))
    out = vcg_construction(e, TWELVE_LEADS, method="quasi_orthogonal")
    v6, ii, v2 = (TWELVE_LEADS.index(n) for n in ("V6", "II", "V2"))
    np.testing.assert_allclose(out, np.vstack([e[v6], e[ii], -0.5 * e[v2]]), rtol=0, atol=DIPOLE_TOL)


def test_vcg_vector_input_is_one_lead():
    """A 1-D array, a single row, and a single column with one lead name are one lead (as in MATLAB); a single
    column with k names is k leads of one sample."""
    x = np.arange(1.0, 8.0)
    m = ((1.0,), (2.0,), (3.0,))
    want = np.outer([1.0, 2.0, 3.0], x)
    for ecg in (x, x[None, :], x[:, None]):
        assert np.array_equal(vcg_construction(ecg, ["I"], method="matrix", matrix=m, matrix_leads=["I"]), want)
    assert np.array_equal(vcg_construction(x[:, None], "I", method="matrix", matrix=m, matrix_leads=["I"]), want)
    assert np.array_equal(vcg_construction(x, ["I"], method="matrix", matrix=m, matrix_leads="I"), want)  # one name
    e = np.random.default_rng(10).standard_normal((12, N_SAMPLES))
    np.testing.assert_allclose(vcg_construction(e[:, [4]], TWELVE_LEADS), vcg_construction(e, TWELVE_LEADS)[:, [4]],
                               rtol=0, atol=DIPOLE_TOL)
