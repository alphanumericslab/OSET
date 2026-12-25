"""oset.generic.random.rng: seeds OSET's MATLAB-compatible stream as MATLAB's rng(seed).

The expected values were drawn by MATLAB R2024b (default generator 'twister'): rng(0); rand(2, 3),
rng(42); randi(10, 1, 6) and rng(7); randi([3 9], 2, 2).
"""

import numpy as np
import pytest

import oset.generic
from oset._compat import rand, randi, randn, replay_random
from oset.generic.random import rng

MATLAB_RAND_SEED0 = np.array([[0.8147236863931789, 0.12698681629350606, 0.6323592462254095],
                              [0.9057919370756192, 0.9133758561390194, 0.09754040499940952]])


def test_rand_matches_matlab_bitwise_after_the_same_seed():
    rng(0)
    assert np.array_equal(rand(2, 3), MATLAB_RAND_SEED0)
    rng("default")  # MATLAB's start-up state, the same as rng(0)
    assert np.array_equal(rand(2, 3), MATLAB_RAND_SEED0)


def test_randi_matches_matlab_after_the_same_seed():
    rng(42)
    assert np.array_equal(randi(10, 1, 6), [[4, 10, 8, 6, 2, 2]])
    rng(7)
    assert np.array_equal(randi([3, 9], 2, 2), [[3, 6], [8, 8]])


def test_the_same_seed_gives_the_same_normal_draws():
    rng(3)
    a = randn(4, 5)
    rng(3.0)  # an integral float is accepted
    assert np.array_equal(randn(4, 5), a)
    rng(4)
    assert not np.array_equal(randn(4, 5), a)


def test_numpy_generators_are_independent_of_the_oset_stream():
    rng(0)
    np.random.seed(1)
    np.random.random_sample(10)
    assert np.array_equal(rand(2, 3), MATLAB_RAND_SEED0)


@pytest.mark.parametrize("seed", [-1, 1.5, 2 ** 32, "shuffle", None, [1, 2], float("nan")])
def test_invalid_seeds_are_refused_as_in_matlab(seed):
    with pytest.raises(ValueError, match="nonnegative integer"):
        rng(seed)


def test_the_seed_is_ignored_while_replaying_matlab_draws():
    with replay_random(rand=[0.25, 0.5]):
        rng(0)
        assert rand() == 0.25 and rand() == 0.5


def test_public_names():
    assert oset.generic.rng is rng
    rng(0)
    assert np.array_equal(rand(2, 3), MATLAB_RAND_SEED0)
