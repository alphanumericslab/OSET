"""
im_para_eqhmm - Equivalent hidden Markov model of a latent structure influence model (LSIM to
CHMM to HMM).

Source:
    From the chmm-lsim-matlab-toolbox of Sajjad Karimi (a MATLAB toolbox for HMMs, CHMMs and
    LSIMs in multichannel data processing, modeling and classification;
    https://github.com/sajjadkarimi91/chmm-lsim-matlab-toolbox), file common
    function/im_para_eqhmm.m; included in OSET with the author's permission (confirmed
    2026-12-22), with an OSET help header and a Python port. The rest of the toolbox is kept in
    third_party/chmm-lsim-matlab-toolbox/. Details under Revision History.

Revision History:
    2026: Python port
    2026 (v5.1.0): Help only (code unchanged): the source toolbox is cited under its present name
        and address, chmm-lsim-matlab-toolbox (the repository was renamed; the former address is
        dead)

Authors:
    Sajjad Karimi
    Reza Sameni, 2026: Python port

Reference:
    Karimi, S., & Shamsollahi, M. B. (2023). Tractable maximum likelihood estimation for latent
    structure influence models with applications to EEG & ECoG processing. IEEE Transactions on
    Pattern Analysis and Machine Intelligence, 45(8), 10466-10477. doi:10.1109/TPAMI.2023.3244130

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.generic.machine_learning.chmm_cartesian_product import (
    _index_matrix,
    chmm_cartesian_product,
)


def im_para_eqhmm(pi_0_lsim, lsim_gmm_para, coupling_tetha_convex_comb,
                  transition_matrices_convex_comb):
    """Equivalent coupled HMM and HMM of an LSIM (LSIM to CHMM to HMM), for exact inference.

    An LSIM (e.g., trained with ``em_lsim``) defines the transition of every channel z as a
    convex combination of pairwise transitions,
    P(v^z_t = i | v_{t-1}) = sum_c theta(c, z) * A^{c,z}(v^c_{t-1}, i). Evaluating this sum for
    every joint state v_{t-1} (every combination of the channel states) gives the equivalent
    coupled HMM (CHMM), whose channel transition matrices are prod(M) x M_z.
    ``chmm_cartesian_product`` then turns the CHMM into the single HMM whose states are the
    Cartesian product of the channel states, on which exact inference (e.g., Viterbi decoding
    with ``viterbi_chmm``) is possible. The initial probabilities and GMM emissions of the LSIM
    are those of the CHMM. The size of the equivalent HMM grows as prod(M).

    Parameters
    ----------
    pi_0_lsim : list of array_like
        Initial state probabilities of every channel.
    lsim_gmm_para : list of list of dict
        GMM parameters of every state of every channel (format of ``em_lsim``).
    coupling_tetha_convex_comb : array_like
        C x C coupling coefficients theta(c, z) (columns sum to 1).
    transition_matrices_convex_comb : list of list of array_like
        transition_matrices_convex_comb[c][z] is the M_c x M_z transition matrix A^{c,z}.

    Returns
    -------
    pi_0_ehmm, coupling_tetha_ehmm, transition_ehmm, ehmm_gmm_para :
        Equivalent HMM (see ``chmm_cartesian_product``), directly usable by ``viterbi_chmm``.
    index_matrix : ndarray
        1-based channel states (rows) of every joint state (columns); the last channel varies
        fastest.
    pi_0_chmm, transition_chmm, chmm_gmm_para :
        Equivalent coupled HMM: transition_chmm[z] is the prod(M) x M_z matrix of
        P(v^z_t | joint state at t-1).
    """
    C = len(pi_0_lsim)
    S = [np.size(p) for p in pi_0_lsim]
    idx = _index_matrix(S)
    theta = np.asarray(coupling_tetha_convex_comb, dtype=float)
    # Mixed-radix weights: row number of a joint state from its channel states.
    weight = np.cumprod(np.asarray(S[::-1][:-1], dtype=int))
    weight = np.r_[1, weight][::-1]
    # Equivalent CHMM transitions of channel z: for every previous joint state j and next state
    # i of channel z, the theta-weighted sum of the pairwise transition probabilities from the
    # channel states of j.
    transition_chmm = []
    for z in range(C):
        tz = np.zeros((idx.shape[1], S[z]))
        for i in range(S[z]):
            for j in range(idx.shape[1]):
                col = int(weight @ (idx[:, j] - 1))
                tmp = np.array([np.asarray(transition_matrices_convex_comb[c][z])[idx[c, j] - 1, i]
                                for c in range(C)])
                tz[col, i] = theta[:, z] @ tmp
        transition_chmm.append(tz)
    # Equivalent HMM on the Cartesian product of the channel states (exact inference).
    pi_0_chmm = list(pi_0_lsim)
    pe, ce, te, ge, _ = chmm_cartesian_product(pi_0_chmm, transition_chmm, lsim_gmm_para)
    return pe, ce, te, ge, idx, pi_0_chmm, transition_chmm, lsim_gmm_para
