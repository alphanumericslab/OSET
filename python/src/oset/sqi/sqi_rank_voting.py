"""
sqi_rank_voting - Channel ranking by voting between several channel rankings.

Revision History:
    2020: First release
    2026: Renamed from VotingSQIs. The score is divided by the number of rankings (it was
          divided by 6 whatever their number); the ranking is unchanged
    2026: Python port (Reza Sameni; 0-based channel numbers)
    2026-12-24: A ranking that is not a complete permutation of 0 .. channels-1 raises ValueError
        (a 1-based MATLAB ranking made an absent channel win); checked before the integer
        conversion; same check (1-based) in MATLAB

Authors:
    Fahimeh Jamshidian Tehrani, 2020
    Reza Sameni, 2026: Python port

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def sqi_rank_voting(rankings):
    """Channel ranking by voting between several channel rankings.

    Each ranking lists the channel numbers from best to worst. The score of a channel is its mean
    position over the rankings (1 = best), i.e. a Borda count: the sum of its positions divided by
    the number of rankings (e.g. the six rankings of sqi_rank_pseudo_periodicity,
    sqi_rank_rpeak_amplitude, sqi_rank_non_gaussianity, sqi_rank_spectral_energy,
    sqi_rank_power_variability and sqi_rank_periodicity). Channels are ranked by increasing score,
    so a channel ranked well by most indexes comes first even when one index ranks it poorly;
    equal scores keep the channel order. Each ranking must be a permutation of 0 .. channels-1.

    Parameters
    ----------
    rankings : array_like
        Channel rankings, one ranking per row (the 0-based 'ranking' outputs of the sqi_rank_*
        functions), number of rankings x channels. Every row must be a permutation of
        0 .. channels-1 (integer values); otherwise ValueError (e.g. a 1-based MATLAB ranking).

    Returns
    -------
    ranking : ndarray of int
        0-based channel numbers ranked by the vote (best first).
    score : ndarray
        Mean position (1 = best) of the channels in the same order.
    """
    r = np.atleast_2d(np.asarray(rankings, dtype=float))
    if r.ndim != 2:
        raise ValueError("rankings must be a matrix: one ranking per row.")
    n_ch = r.shape[1]
    # Every row a complete permutation of the 0-based channel numbers, checked before the integer
    # conversion (which would truncate fractional values)
    if not np.all(np.sort(r, axis=1) == np.arange(n_ch)):
        raise ValueError(f"Every ranking must be a permutation of the 0-based channel numbers "
                         f"0 .. {n_ch - 1} (a 1-based MATLAB ranking minus 1).")
    rankings = r.astype(int)
    # Mean 1-based position of each channel over the rankings
    score = np.array([np.sum(np.nonzero(rankings == ch)[1] + 1) / rankings.shape[0]
                      for ch in range(n_ch)])
    # Increasing score; ties keep the channel order, as MATLAB sort
    ranking = np.argsort(score, kind="stable")
    return ranking, score[ranking]
