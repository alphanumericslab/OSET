"""Unit tests of similarity_sync_avg_cov: permuted, inverted and scaled components are matched (given and detected
events), identical signals, the affine-invariant distance of a known pair, kappa, vectors, and input validation.
Mirrored by matlab/tests/unit/test_similarity_sync_avg_cov.m.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
import pytest
from _similarity_inputs import FS, ORDER, components

from oset.bss.similarity import similarity_sync_avg_cov
from oset.generic.events import event_stacker

pytestmark = pytest.mark.unit


def test_matches_permuted_components():
    a, b, peaks = components()
    for sim in (similarity_sync_avg_cov(a, b, FS, 71, peaks, peaks),
                similarity_sync_avg_cov(a, b, FS, 70, f0=FS / 220)):  # even width: 71; detected peaks
        assert sim.shape == (3, 3) and sim.min() > 0 and sim.max() <= 1
        # b[i] is a[ORDER[i]]: the largest entry of the column i is in the row ORDER[i]
        assert sim.argmax(axis=0).tolist() == ORDER


def test_identical_signals_and_scale_invariance():
    a, _b, peaks = components()
    sim = similarity_sync_avg_cov(a, a, FS, 71, peaks, peaks)
    assert np.allclose(np.diag(sim), 1) and np.allclose(sim, sim.T) and sim[0, 1] < 0.5
    scaled = np.diag([-2.0, 5.0, 0.1]) @ a + np.array([[3.0], [0.0], [-1.0]])
    assert np.allclose(similarity_sync_avg_cov(a, scaled, FS, 71, peaks, peaks), sim, atol=1e-9)
    # one channel against itself: no scale for the map, similarity 1
    assert similarity_sync_avg_cov(a[0], a[0].reshape(-1, 1), FS, 71, peaks, peaks).tolist() == [[1.0]]


def test_known_distance_and_kappa():
    a, b, peaks = components()
    x1, x2 = a[:2], b[:1]
    # distances from the definition: mean squared log of the eigenvalues of inv(C2) C1
    def cov(ch):
        ch = (ch - ch.mean()) / ch.std(ddof=1)
        c = np.cov(event_stacker(ch, peaks, 31)[0], rowvar=False)
        return c + 1e-2 * np.trace(c) / 31 * np.eye(31)
    delta = np.array([np.mean(np.log(np.linalg.eigvals(np.linalg.solve(cov(x2[0]), cov(ch))).real) ** 2) for ch in x1])
    for kappa in (1.0, 2.5):
        sim = similarity_sync_avg_cov(x1, x2, FS, 31, peaks, peaks, kappa=kappa, reg=1e-2)
        assert np.allclose(sim.ravel(), np.exp(-delta / (kappa * np.median(delta))), rtol=1e-8)


def test_duplicated_candidates():
    # two copies of a channel among the candidates: the median distance is zero, the other channel is not a match
    a, _b, peaks = components()
    sim = similarity_sync_avg_cov(a[:1], a[[0, 0, 1]], FS, 71, peaks, peaks)
    assert sim.tolist() == [[1.0, 1.0, 0.0]]
    # copies of another scale, sign and offset are equal up to round-off
    scaled = np.vstack([-3 * a[0] + 100, 0.1 * a[0], a[1]])
    assert similarity_sync_avg_cov(a[:1], scaled, FS, 71, peaks, peaks).tolist() == [[1.0, 1.0, 0.0]]


def test_identical_events_have_no_covariance():
    a, _b, peaks = components()
    x = np.zeros(a.shape[1])
    for p in peaks:
        x[p - 20:p + 21] = np.hanning(41)
    for y in (x, 0.1 * x + 0.3, x + 1e6):
        with pytest.raises(ValueError, match="identical"):
            similarity_sync_avg_cov(y, a, FS, 41, peaks, peaks)
    # any variation of the events above the rounding of the samples is compared
    y = x + 1e-6 * np.random.default_rng(0).standard_normal(x.size)
    assert similarity_sync_avg_cov(y, a[0], FS, 41, peaks, peaks)[0, 0] == pytest.approx(np.exp(-1))


def test_bad_input():
    a, b, peaks = components()
    with pytest.raises(ValueError, match="f0 is required"):
        similarity_sync_avg_cov(a, b, FS, 71, peaks)
    with pytest.raises(ValueError, match="constant"):
        similarity_sync_avg_cov(np.vstack([a[0], np.ones(a.shape[1])]), b, FS, 71, peaks, peaks)
    with pytest.raises(ValueError, match="fewer than two events"):
        similarity_sync_avg_cov(a, b, FS, 71, peaks[:1], peaks)
    for kw in ({"kappa": 0}, {"reg": 0}):
        with pytest.raises(ValueError, match="positive"):
            similarity_sync_avg_cov(a, b, FS, 71, peaks, peaks, **kw)
