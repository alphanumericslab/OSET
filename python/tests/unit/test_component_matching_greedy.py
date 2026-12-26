"""Unit tests of component_matching_greedy: a known permutation, the difference from the row-wise maximum and from
the optimal assignment, rectangular matrices, equal similarities, negative and infinite values, the matching of
separated components with similarity_autocorr_spectral, and input validation. Mirrored by
matlab/tests/unit/test_component_matching_greedy.m.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
import pytest
from scipy.optimize import linear_sum_assignment
from scipy.signal import lfilter

from oset.bss.similarity import component_matching_greedy, similarity_autocorr_spectral

pytestmark = pytest.mark.unit


def test_known_permutation():
    order = [2, 0, 3, 1]
    s = 0.1 * np.ones((4, 4))
    s[np.arange(4), order] = [0.9, 0.6, 0.8, 0.7]
    permutation, pairs = component_matching_greedy(s)
    assert np.array_equal(permutation, np.eye(4, dtype=int)[order])
    assert pairs.tolist() == [[0, 2], [2, 3], [3, 1], [1, 0]]  # by decreasing similarity
    assert permutation.dtype.kind == "i" and pairs.dtype.kind == "i"
    # the permutation reorders the second set as the first
    x2 = np.arange(4.0).reshape(4, 1) * np.ones((1, 3))
    assert np.array_equal((permutation @ x2)[:, 0], order)


def test_one_to_one_where_the_row_maximum_is_not():
    s = np.array([[0.9, 0.8, 0.1], [0.95, 0.2, 0.3], [0.1, 0.2, 0.7]])
    assert np.argmax(s, axis=1).tolist() == [0, 0, 2]  # column 0 twice, column 1 never
    permutation, pairs = component_matching_greedy(s)
    assert pairs.tolist() == [[1, 0], [0, 1], [2, 2]]
    assert np.all(permutation.sum(axis=0) == 1) and np.all(permutation.sum(axis=1) == 1)


def test_greedy_is_not_the_optimal_assignment():
    s = np.array([[1.0, 0.9], [0.9, 0.0]])
    _, pairs = component_matching_greedy(s)
    assert pairs.tolist() == [[0, 0], [1, 1]] and s[pairs[:, 0], pairs[:, 1]].sum() == 1.0
    rows, cols = linear_sum_assignment(s, maximize=True)
    assert cols.tolist() == [1, 0] and s[rows, cols].sum() == 1.8


def test_rectangular():
    permutation, pairs = component_matching_greedy([[1, 2, 3], [4, 9, 6]])
    assert pairs.tolist() == [[1, 1], [0, 2]] and np.array_equal(permutation, [[0, 0, 1], [0, 1, 0]])
    permutation, pairs = component_matching_greedy(np.array([[1, 2, 3], [4, 9, 6]]).T)
    assert pairs.tolist() == [[1, 1], [2, 0]] and permutation.shape == (3, 2)
    permutation, pairs = component_matching_greedy(np.zeros((0, 3)))
    assert permutation.shape == (0, 3) and pairs.shape == (0, 2)


def test_ties_negative_and_infinite_values():
    # equal similarities: smallest row, then smallest column
    _, pairs = component_matching_greedy(np.ones((3, 3)))
    assert pairs.tolist() == [[0, 0], [1, 1], [2, 2]]
    _, pairs = component_matching_greedy([[0.5, 0.7, 0.7], [0.7, 0.1, 0.7]])
    assert pairs.tolist() == [[0, 1], [1, 0]]
    _, pairs = component_matching_greedy([[-3.0, -1.0], [-2.0, -5.0]])
    assert pairs.tolist() == [[0, 1], [1, 0]]
    permutation, pairs = component_matching_greedy([[-np.inf, -np.inf], [-np.inf, 1.0]])
    assert pairs.tolist() == [[1, 1], [0, 0]] and permutation.sum() == 2
    assert component_matching_greedy(3.0)[1].tolist() == [[0, 0]]  # a scalar is a 1 x 1 matrix
    # the input is not modified
    s = np.array([[1.0, 2.0], [3.0, 4.0]])
    component_matching_greedy(s)
    assert np.array_equal(s, [[1.0, 2.0], [3.0, 4.0]])


def test_matching_of_permuted_components():
    g = np.random.default_rng(2)
    poles = (0.95, 0.5, -0.6, 0.0)
    a = np.array([lfilter([1], [1, -p], g.standard_normal(6000)) for p in poles])
    order = [3, 1, 0, 2]
    b = np.array([-2.0 * lfilter([1], [1, -poles[k]], g.standard_normal(6000)) for k in order])
    permutation, _ = component_matching_greedy(similarity_autocorr_spectral(a, b))
    assert np.array_equal(np.argmax(permutation, axis=1), np.argsort(order))


def test_bad_input():
    for s in ([[1.0, np.nan], [0.0, 1.0]], [1.0, 2.0, 3.0], np.zeros((2, 2, 2)), np.nan):
        with pytest.raises(ValueError):
            component_matching_greedy(s)
