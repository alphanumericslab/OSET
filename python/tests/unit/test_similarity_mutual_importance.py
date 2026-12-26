"""Unit tests of similarity_mutual_importance: the product of the variance fractions, the exponential scale, equal
channels, vectors, and input validation. Mirrored by matlab/tests/unit/test_similarity_mutual_importance.m.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
import pytest

from oset.bss.similarity import similarity_mutual_importance

pytestmark = pytest.mark.unit

X1 = np.array([[3.0, -3.0, 3.0, -3.0], [1.0, -1.0, 1.0, -1.0]])            # variances 12, 4/3: fractions 0.9, 0.1
X2 = np.array([[1.0, -1.0, 1.0, -1.0, 1.0, -1.0], [2.0, -2.0, 2.0, -2.0, 2.0, -2.0],
               [0.0, 0.0, 0.0, 0.0, 0.0, 0.0]])                              # fractions 0.2, 0.8, 0


def test_linear_scale():
    m = similarity_mutual_importance(X1, X2)
    assert np.allclose(m, np.outer([0.9, 0.1], [0.2, 0.8, 0.0])) and m.sum() == pytest.approx(1)
    # offsets and signs have no effect; the default mode is case-insensitive
    assert np.allclose(similarity_mutual_importance(5 - X1, X2, "LINEAR-SCALE"), m)


def test_exp_scale():
    m = np.outer([0.9, 0.1], [0.2, 0.8, 0.0])
    for kappa in (1.0, 0.25):
        e = np.exp(-(1 - m) / (kappa * (1 - np.median(m))))
        expected = (e - e.min()) / (e.max() - e.min())
        out = similarity_mutual_importance(X1, X2, "exp-scale", kappa)
        assert np.allclose(out, expected) and out.min() == 0 and out.max() == 1
        assert np.array_equal(np.argsort(out, axis=None), np.argsort(expected, axis=None))


def test_equal_channels_and_vectors():
    x = np.array([[1.0, -1.0, 1.0], [-1.0, 1.0, -1.0]])
    assert np.allclose(similarity_mutual_importance(x, x), 0.25)
    assert np.array_equal(similarity_mutual_importance(x, x, "exp-scale"), np.ones((2, 2)))
    v = np.array([1.0, 2.0, 4.0])
    for a, b in ((v, v.reshape(-1, 1)), (v.reshape(1, -1), v)):
        assert similarity_mutual_importance(a, b).tolist() == [[1.0]]
        assert similarity_mutual_importance(a, b, "exp-scale").tolist() == [[1.0]]


def test_bad_input():
    for args in ((X1, X2, "log"), (X1, X2, "exp-scale", 0), (X1, np.zeros((2, 5))), ([[1.0]], X2)):
        with pytest.raises(ValueError):
            similarity_mutual_importance(*args)
