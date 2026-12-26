"""
fuzzy_c_means - Fuzzy c-means clustering (Bezdek's algorithm).

Revision History:
    2026: First release (MATLAB and Python; replaces the Fuzzy Logic Toolbox fcm in the LSIM
    ECG delineators)
    2026: Memberships without overflow for an exponent close to 1 (they were NaN for an
    observation on a center)
    2026-12-24: Memberships without underflow: the distances of an observation are also taken
    relative to its nearest center when the sum of dist^(-2/(exponent-1)) is zero, subnormal or
    not finite (all its terms underflowed after a change of units, e.g. the data in uV instead of
    mV, which made the memberships and centers NaN); the results no longer depend on the scale
    of the data
    2026 (v5.1.0): max_iter below 1 raises a ValueError (it failed with an unbound variable; an
    unassigned output in MATLAB). Results unchanged.

Authors:
    Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import rand


def fuzzy_c_means(data, num_clusters, exponent=None, max_iter=None, min_improvement=None):
    """Fuzzy c-means clustering (Bezdek's algorithm).

    Partitions N observations into ``num_clusters`` fuzzy clusters by minimizing the objective
    ``J_m = sum_k sum_n U[k, n]**m * ||x_n - c_k||**2``, where U[k, n] in [0, 1] is the
    membership of observation n in cluster k (memberships of an observation sum to 1), c_k the
    cluster centers and m > 1 the fuzzy partition exponent (m -> 1 approaches hard k-means;
    larger m gives softer partitions). The memberships are initialized at random (uniform
    values, normalized per observation); each iteration then alternates the two optimality
    conditions of J_m: the centers are the U**m weighted means of the data, and the new
    memberships are proportional to dist**(-2 / (m - 1)), with dist the Euclidean distances to
    the centers. The iterations stop when the objective (computed with the centers of the
    current iteration) changes by at most ``min_improvement``. OSET uses it, e.g., to cluster the
    beat morphologies and the wave detection scores in the LSIM ECG delineators.

    Parameters
    ----------
    data : array_like
        N x D data matrix (one observation per row); a 1-D vector is N x 1.
    num_clusters : int
        Number of clusters (at most N).
    exponent : float, optional
        Fuzzy partition exponent m > 1 (default 2).
    max_iter : int, optional
        Maximum number of iterations, at least 1 (default 100).
    min_improvement : float, optional
        Stopping threshold on the change of the objective function between two iterations, in
        the units of the data squared (default 1e-5).

    Returns
    -------
    centers : ndarray
        num_clusters x D cluster centers.
    U : ndarray
        num_clusters x N fuzzy partition matrix (columns sum to 1).
    obj_fcn : ndarray
        Objective function value at each iteration.

    Raises
    ------
    ValueError
        If exponent <= 1, there are more clusters than observations, or max_iter < 1.

    Notes
    -----
    The random initialization uses oset._compat.rand (MATLAB's stream after
    oset.generic.random.rng); from the same state, the results equal MATLAB's fuzzy_c_means and the
    default (Euclidean) fcm of the Fuzzy Logic Toolbox up to rounding. Distances are floored at
    eps, so an observation on a center gets (almost) full membership of that cluster instead of
    a division by zero; when dist^(-2/(exponent-1)) overflows (an exponent close to 1) or the sum
    of these terms over the centers underflows (zero or subnormal: large distances, e.g. after a
    change of units) or is not finite, the memberships of that observation are computed from its
    distances relative to the nearest center (the same values, without the overflow or underflow
    that made them NaN), so the memberships do not depend on the scale of the data. The stopping
    threshold min_improvement is in the units of the data squared: scale it with the data for
    the same iterations.

    References
    ----------
    J. C. Bezdek, Pattern Recognition with Fuzzy Objective Function Algorithms, Plenum Press,
    New York, 1981.

    Examples
    --------
    Two well-separated groups of 2-D features (e.g., amplitude and width of two beat
    morphologies); hard labels from the largest membership:

    >>> from oset._compat import randn
    >>> from oset.generic.random import rng
    >>> rng(0)
    >>> X = np.vstack([randn(50, 2), randn(50, 2) + 4])
    >>> centers, U, _ = fuzzy_c_means(X, 2)
    >>> label = np.argmax(U, axis=0)
    """
    exponent = 2.0 if exponent is None else float(exponent)
    max_iter = 100 if max_iter is None else int(max_iter)
    min_improvement = 1e-5 if min_improvement is None else float(min_improvement)
    X = np.asarray(data, dtype=float)
    X = X.reshape(-1, 1) if X.ndim == 1 else X
    N = X.shape[0]
    c = int(num_clusters)
    if exponent <= 1:
        raise ValueError("The exponent must be greater than 1.")
    if c > N:
        raise ValueError("More clusters than observations.")
    if max_iter < 1:
        raise ValueError("max_iter must be at least 1.")
    # Random initial memberships (MATLAB's rand stream), normalized per observation.
    U = np.reshape(rand(c, N), (c, N))
    U = U / U.sum(axis=0)
    obj = np.zeros(max_iter)
    eps = np.finfo(float).eps
    it = 0
    for it in range(max_iter):
        # Centers: membership-weighted means of the data.
        W = U ** exponent
        centers = (W @ X) / W.sum(axis=1, keepdims=True)
        # Euclidean distances of every observation to every center.
        dist = np.vstack([np.sqrt(np.sum((X - centers[k]) ** 2, axis=1)) for k in range(c)])
        obj[it] = np.sum(dist ** 2 * np.maximum(W, eps))
        # Memberships proportional to dist^(-2/(m-1)); the eps floor avoids a division by zero
        # for an observation on a center.
        with np.errstate(over="ignore"):
            g = np.maximum(dist, eps) ** (-2 / (exponent - 1))
        total = g.sum(axis=0)
        over = np.isinf(g).any(axis=0) | ~np.isfinite(total) | (total < np.finfo(float).tiny)
        if over.any():
            # dist^(-2/(m-1)) overflows for an observation (almost) on a center (exponent close
            # to 1), and inf/inf would make its memberships NaN; or it underflows for every center
            # (large distances, exponent close to 1), and 0/0 would make them NaN: the same
            # memberships from the distances relative to the nearest center (the nearest gets
            # the term 1, so the sum is at least 1)
            dn = np.maximum(dist[:, over], eps)
            g[:, over] = (dn / dn.min(axis=0)) ** (-2 / (exponent - 1))
        U = g / g.sum(axis=0)
        # Stop when the objective no longer improves (or becomes undefined).
        if it > 0:
            d = obj[it] - obj[it - 1]
            if abs(d) <= min_improvement or np.isnan(d):
                break
    return centers, U, obj[:it + 1]
