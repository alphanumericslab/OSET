"""
component_matching_greedy - One-to-one matching of the components of two sets, by decreasing
similarity.

Revision History:
    2023: First release.
    2026 (v5.1.0): First version in OSET: rectangular similarity matrices, the matched pairs as
        an output, defined order of equal similarities, NaN rejected.

Authors:
    Giulia Baldazzi, 2023
    Reza Sameni, 2026: update

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def component_matching_greedy(similarity):
    """One-to-one matching of the components of two sets, by decreasing similarity.

    Source separation returns its components in an arbitrary order, so the components of two runs
    (two segments of a recording, two algorithms) must be paired before they are compared or
    concatenated. Given a matrix of similarities between the components of the two sets (for
    example from similarity_autocorr_spectral or similarity_sync_avg_cov), the pair with the
    largest similarity is matched first, its row and column are removed, and the search is
    repeated on what remains. Each component is matched at most once, unlike the row-wise maximum,
    which can assign one component of the second set to several of the first. The most reliable
    pairs are fixed first; the optimal assignment (Hungarian algorithm) instead maximizes the sum
    of the similarities, and can give up a clear pair to improve the weak ones.

    Parameters
    ----------
    similarity : array_like
        Similarity matrix (N1 x N2; larger is more similar, any real values): entry (i, j) is
        the similarity of component i of the first set and component j of the second. Without
        NaN.

    Returns
    -------
    permutation : ndarray of int
        Binary matrix (N1 x N2) with a 1 at every matched pair: at most one per row and per
        column, min(N1, N2) in all. For a square matrix it is a permutation matrix, and
        permutation @ x2 reorders the components x2 (N2 x samples) of the second set as those of
        the first.
    pairs : ndarray of int
        Matched (row, column) indexes (min(N1, N2) x 2; 0-based), in the order of the matching:
        by decreasing similarity.

    Raises
    ------
    ValueError
        If similarity is not a matrix or has NaN.

    Notes
    -----
    Among equal similarities the pair with the smallest row index, then the smallest column
    index, is matched first (in both languages).

    The MATLAB component_matching_greedy gives the same results (with 1-based pairs).

    Examples
    --------
    >>> permutation, pairs = component_matching_greedy([[0.9, 0.8, 0.1], [0.95, 0.2, 0.3], [0.1, 0.2, 0.7]])
    >>> pairs.tolist()
    [[1, 0], [0, 1], [2, 2]]
    """
    s = np.array(similarity, dtype=float)  # a copy: the input is not modified
    if s.ndim == 0:
        s = s.reshape(1, 1)  # a scalar is a 1 x 1 matrix
    if s.ndim != 2:
        raise ValueError("similarity should be a matrix (N1 x N2).")
    if np.isnan(s).any():
        raise ValueError("similarity should not contain NaN.")
    permutation = np.zeros(s.shape, dtype=int)
    pairs = np.zeros((min(s.shape), 2), dtype=int)
    free = np.ones(s.shape, dtype=bool)
    for k in range(min(s.shape)):
        # Best pair among the rows and columns that are still free (first in row-major order)
        i, j = np.unravel_index(np.argmax(np.where(free, s, -np.inf)), s.shape)
        if not free[i, j]:  # only -Inf similarities are left: take the first free pair
            i, j = np.argwhere(free)[0]
        pairs[k] = i, j
        permutation[i, j] = 1
        free[i, :] = False
        free[:, j] = False
    return permutation, pairs
