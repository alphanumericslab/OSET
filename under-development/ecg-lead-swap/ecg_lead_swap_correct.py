"""
ecg_lead_swap_correct - Detection and correction of swapped ECG electrodes, by matching the
lagged covariances of the leads to a template.

Revision History:
    2026 (v5.1.0): First version (under development: see the README of this folder).

Authors:
    Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numbers
from itertools import permutations

import numpy as np

from ecg_lead_lagged_cov import ecg_lead_lagged_cov

from oset.ecg.modeling import ecg_electrode_to_lead_matrix


def ecg_lead_swap_correct(ecg, template, lags, num_best=1):
    """Detect and correct swapped ECG electrodes, by matching lead covariances to a template.

    Swapping the cables of two or more electrodes permutes the electrode potentials, which
    mixes the leads linearly (e.g. a right arm / left arm swap inverts lead I, exchanges II
    with III and aVR with aVL). The normalized lagged covariances of the leads
    (ecg_lead_lagged_cov) of the record and of a template of correctly recorded ECGs are
    mapped to the electrodes (ecg_electrode_to_lead_matrix), where a swap is a plain
    permutation of rows and columns. All the electrode permutations (3! = 6 for the limb
    leads, 9! = 362880 with the precordial leads) are scored by the correlation between the
    permuted covariances of the record and those of the template, averaged over the lags; the
    leads are recomputed from the best permutation.

    Parameters
    ----------
    ecg : array_like
        ECG (leads x samples; any units, the same for all the leads) with 2, 3, 6, 8 or 12
        leads, in the order of ecg_electrode_to_lead_matrix.
    template : array_like
        Template (number of lags x leads x leads): the average of ecg_lead_lagged_cov over
        correctly recorded ECGs with the same leads, filtered in the same way and sampled at
        the same frequency as ecg. No template is distributed with OSET.
    lags : array_like of int
        Lags of the template (samples), as given to ecg_lead_lagged_cov.
    num_best : int, optional
        Number of permutations returned (>= 1, at most the number of permutations). Default 1.

    Returns
    -------
    ecg_corrected : ndarray
        ECG recomputed with the best permutation (leads x samples; units of ecg); equal to ecg,
        up to round-off, when the best permutation is the identity (no swap found).
    best : ndarray of int
        The num_best best permutations (num_best x electrodes), by decreasing score:
        best[k, i] is the cable (0-based, in the order RA, LA, LL, V1-V6) found on the site i.
        The identity 0, 1, 2, ... means no swap.
    scores : ndarray
        Their scores (num_best,; unitless, at most 1): the mean over the lags of the
        correlation between the permuted electrode covariances of the record and those of the
        template.

    Raises
    ------
    ValueError
        If the number of leads is not 2, 3, 6, 8 or 12, the template does not have the shape
        number of lags x leads x leads, a lagged covariance of the record or of the template
        is zero, or num_best is out of range.

    Notes
    -----
    Equal scores are ranked in the lexicographic order of the permutations, so that the
    identity comes first among equals.

    A swap involving the right-leg electrode (RL) is not a permutation of these electrodes and
    is not detected. Dextrocardia and abnormal axes can resemble a swap, and a template
    built from few records is specific to them: compare the best score with the score of the
    identity (request several permutations) before accepting a correction. The matrices of two
    leads (I, II) and of three leads carry the same information (III = II - I).

    With the precordial leads the scores of all the 362880 permutations are computed at once
    (a few tens of MB of memory).

    References
    ----------
    V. N. Batchvarov, M. Malik, and A. J. Camm, "Incorrect electrode cable connection during
    electrocardiographic recording," Europace, vol. 9, no. 11, pp. 1081-1090, 2007,
    doi:10.1093/europace/eum198 (effects of the electrode swaps on the leads).

    Examples
    --------
    >>> lags = [0, 5, 10]
    >>> template = np.mean([ecg_lead_lagged_cov(r, lags) for r in records], axis=0)  # doctest: +SKIP
    >>> ecg_corrected, best, scores = ecg_lead_swap_correct(ecg, template, lags, 3)  # doctest: +SKIP
    """
    ecg = np.asarray(ecg, dtype=float)
    if ecg.ndim != 2:
        raise ValueError("ecg must be a matrix of leads x samples.")
    A, Ai = ecg_electrode_to_lead_matrix(ecg.shape[0])
    n = A.shape[1]

    def to_electrodes(stats):
        b = Ai @ stats @ Ai.T
        norms = np.linalg.norm(b, axis=(1, 2), keepdims=True)
        if np.any(norms == 0) or not np.all(np.isfinite(norms)):
            raise ValueError("A lagged covariance of the record or of the template is zero or not finite.")
        return b / norms

    # In the electrode domain a swap is a plain permutation of rows and columns
    stats = ecg_lead_lagged_cov(ecg, lags)
    template = np.asarray(template, dtype=float)
    if template.shape != stats.shape:
        raise ValueError(f"The template must have the shape number of lags x leads x leads {stats.shape}.")
    b_rec = to_electrodes(stats)
    b_ref = to_electrodes(template)

    # The score sum_ij B_rec[p_i, p_j] B_ref[i, j] is a sum of entries of one n x n x n x n table
    table = np.einsum("kab,kij->iajb", b_rec, b_ref) / len(b_rec)

    # Exhaustive search: every assignment of the cables to the sites, in lexicographic order
    perms = np.array(list(permutations(range(n))))
    if isinstance(num_best, bool) or not isinstance(num_best, (numbers.Integral, numbers.Real)) \
            or num_best != np.round(num_best) or not 1 <= num_best <= len(perms):
        raise ValueError(f"num_best must be an integer between 1 and the number of permutations ({len(perms)}).")
    scores = np.zeros(len(perms))
    for i in range(n):
        for j in range(n):
            scores += table[i, perms[:, i], j, perms[:, j]]

    # Best permutations first; ties keep the lexicographic order (the identity ahead)
    order = np.argsort(-scores, kind="stable")[:int(num_best)]
    best = perms[order]

    # Electrode potentials, cables reassigned to the sites, and back to the leads
    return A @ (Ai @ ecg)[best[0]], best, scores[order]
