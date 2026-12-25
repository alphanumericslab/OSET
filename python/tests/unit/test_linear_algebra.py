"""Subspace and matrix decomposition tools."""

import numpy as np
import pytest

from oset._compat import rng as oset_rng
from oset.generic.linear_algebra import (
    column_subspace_angle,
    dimension_estimation,
    generalized_svd,
    laplacian_eigenmap,
    polar_decomposition,
    random_mat_max_col_space_ang,
    rotation_matrix_3d,
    subspace_mapping,
    subspace_principal_angles,
)

pytestmark = pytest.mark.unit
rng = np.random.default_rng(0)


def test_rotation_matrix_is_orthonormal():
    R = rotation_matrix_3d(0.3, -0.7, 1.2)
    np.testing.assert_allclose(R @ R.T, np.eye(3), atol=1e-14)
    assert np.linalg.det(R) == pytest.approx(1)


def test_polar_decomposition_reconstructs():
    A = rng.standard_normal((4, 4))
    Q, P = polar_decomposition(A)
    np.testing.assert_allclose(Q @ P, A, atol=1e-12)
    Q, P = polar_decomposition(A, "left")
    np.testing.assert_allclose(P @ Q, A, atol=1e-12)
    with pytest.raises(ValueError):
        polar_decomposition(rng.standard_normal((3, 2)))


def test_generalized_svd_constraints():
    A = rng.standard_normal((4, 3))
    M = rng.standard_normal((4, 4))
    X = M @ M.T + 4 * np.eye(4)
    M = rng.standard_normal((3, 3))
    Y = M @ M.T + 3 * np.eye(3)
    U, _S, V = generalized_svd(A, X, Y)
    np.testing.assert_allclose(U.T @ X @ U, np.eye(4), atol=1e-10)
    np.testing.assert_allclose(V.T @ Y @ V, np.eye(3), atol=1e-10)


def test_subspace_angles():
    A = rng.standard_normal((6, 3))
    cos, _U, _V = subspace_principal_angles(A, A @ rng.standard_normal((3, 2)))
    np.testing.assert_allclose(cos, 1, atol=1e-12)
    ang = column_subspace_angle(np.eye(3), np.eye(3))[0]
    np.testing.assert_allclose(np.diag(ang), 0, atol=1e-6)
    np.testing.assert_allclose(ang[0, 1], 90)
    with pytest.raises(ValueError):
        subspace_principal_angles(A[:, :1], A)
    # 2026: (anti)parallel columns give 0 or 180 degrees (the unclamped cosine gave NaN)
    r = np.random.default_rng(0)
    for _ in range(2000):
        v, g = r.standard_normal((5, 1)), r.standard_normal()
        a = column_subspace_angle(v, g * v)[0][0, 0]
        assert abs(a - 90 * (1 - np.sign(g))) < 1e-5


def test_subspace_mapping_recovers_scaling_and_rotation():
    B = rng.standard_normal((8, 3))
    R0 = rotation_matrix_3d(0.2, 0.4, -0.3)
    S0 = np.diag([2.0, 0.5, 1.5])
    _S, R, e = subspace_mapping(B @ S0 @ R0, B, 50, "rotate")
    assert e < 1e-6 and np.linalg.det(R) > 0
    with pytest.raises(ValueError):
        subspace_mapping(B, B[:, :2])


def test_random_matrices_respect_angle():
    oset_rng(0)
    A, B, ang = random_mat_max_col_space_ang(30, 8, 2, 1)
    assert np.min(ang) >= 30 and A.shape == B.shape == (8, 2)
    oset_rng(0)
    with pytest.warns(UserWarning):
        assert random_mat_max_col_space_ang(89.9, 8, 2, 1, 3) == (None, None, None)
    # 2026: a pair found on the last allowed trial is returned (it was discarded)
    oset_rng(3)
    A, B, ang = random_mat_max_col_space_ang(1, 8, 2, 1, 1)
    assert A.shape == B.shape == (8, 2) and np.min(ang) >= 1
    with pytest.raises(ValueError):
        random_mat_max_col_space_ang(30, 5, 3, 2)
    A, _B, ang = random_mat_max_col_space_ang(0, 5, 3, 1)  # at least one trial
    assert A.shape == (5, 3) and ang.shape == (3,)
    A, _B, ang = random_mat_max_col_space_ang(90, 5, 3, 0)
    assert A.shape == (5, 3) and np.max(ang) <= 90


def test_dimension_estimation_counts_sources():
    s = rng.standard_normal((2, 2000)) * 10
    x = rng.standard_normal((6, 2)) @ s + rng.standard_normal((6, 2000))
    lam, _AIC, _MDL, _NEW, _th, ens, fh = dimension_estimation(x, 1.2)
    assert ens == 2 and np.all(np.diff(lam) <= 0) and fh == []
    # 2026 (plots): the threshold line is at the detection threshold noisevar * ENSTh
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    th, fh = dimension_estimation(x, 1.2, True)[4::2]
    dashed = [ln for ln in fh[2].axes[0].lines if ln.get_linestyle() == "--"]
    np.testing.assert_allclose(dashed[0].get_ydata(), 1.2 * th)
    plt.close("all")


def test_dimension_estimation_fewer_samples_than_channels():
    # item 112: N < L (the criteria were NaN, with a warning; MATLAB's geomean errored): eigenvalues
    # clamped at 0, the criteria on the N - 1 = 3 non-zero ones, Inf for k = 3
    import warnings

    r = np.random.default_rng(1)
    for _ in range(20):
        y = r.standard_normal((6, 4))
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            lam, AIC, MDL, NEW = dimension_estimation(y, 1)[:4]
        assert np.all(lam >= 0) and np.count_nonzero(lam) == 3
        assert np.all(np.isfinite(np.concatenate([AIC[:3], MDL[:3], NEW[:3]])))
        np.testing.assert_array_equal([AIC[3], MDL[3], NEW[3]], [np.inf] * 3)
    # 3 sources in 64 channels, 20 samples: MDL and NEW find them
    r = np.random.default_rng(7)
    y = r.standard_normal((64, 3)) @ (3 * r.standard_normal((3, 20))) + r.standard_normal((64, 20))
    _lam, _AIC, MDL, NEW = dimension_estimation(y, 1)[:4]
    assert (int(np.argmin(MDL)), int(np.argmin(NEW))) == (3, 3)


def test_dimension_estimation_ens_rule():
    # item 193: white noise with zero sources. 'bbp' (default, 1 + sqrt(L/N)) counts noise
    # eigenvalues (the documented means); 'mp' ((1 + sqrt(L/N))^2, Marchenko-Pastur edge) about 0
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    r = np.random.default_rng(3)
    for (L, N), bbp_mean in zip([(19, 64), (8, 1000), (32, 256)], [3.6, 1.6, 6.2]):
        ens_bbp, ens_mp = [], []
        for _ in range(200):
            w = r.standard_normal((L, N))
            ens_bbp.append(dimension_estimation(w, 1.0)[5])
            out = dimension_estimation(w, 1.0, None, "mp")
            ens_mp.append(out[5])
        assert abs(np.mean(ens_bbp) - bbp_mean) < 0.4
        assert np.mean(ens_mp) < 0.3
        np.testing.assert_allclose(out[4], (1 + np.sqrt(L / N)) ** 2, rtol=1e-12)
    np.testing.assert_allclose(dimension_estimation(w, 1.0, False, "bbp")[4], 1 + np.sqrt(L / N))
    # an empty rule gives the default
    np.testing.assert_allclose(dimension_estimation(w, 1.0, False, "")[4], 1 + np.sqrt(L / N))
    # the plot threshold and label follow the rule
    fh = dimension_estimation(w, 2.0, True, "MP")[6]
    ax = fh[2].axes[0]
    dashed = [ln for ln in ax.lines if ln.get_linestyle() == "--"]
    np.testing.assert_allclose(dashed[0].get_ydata(), 2.0 * (1 + np.sqrt(L / N)) ** 2)
    assert ax.texts[0].get_text().endswith(")^2$")
    plt.close("all")
    with pytest.raises(ValueError):
        dimension_estimation(w, 1.0, False, "other")


def test_laplacian_eigenmap_shapes():
    C = np.stack([np.eye(3) * (k + 1) for k in range(4)], axis=2)
    V, d, delta, _sim, _eps = laplacian_eigenmap(C, 1.0)
    assert V.shape == (4, 4) and np.all(np.diff(d) <= 0)
    np.testing.assert_allclose(delta, delta.T)
