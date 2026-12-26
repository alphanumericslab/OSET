"""
chmm_cartesian_product - Equivalent hidden Markov model of a coupled HMM (Cartesian product of
the channel states).

Source:
    From the chmm-lsim-matlab-toolbox of Sajjad Karimi (a MATLAB toolbox for HMMs, CHMMs and
    LSIMs in multichannel data processing, modeling and classification;
    https://github.com/sajjadkarimi91/chmm-lsim-matlab-toolbox), file
    chmm/chmm_cartesian_product.m; included in OSET with the author's permission (confirmed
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

References:
    Rabiner, L. R. (1989). A tutorial on hidden Markov models and selected applications in
    speech recognition. Proceedings of the IEEE, 77(2), 257-286, doi:10.1109/5.18626.
    Karimi, S., & Shamsollahi, M. B. (2023). Tractable maximum likelihood estimation for latent
    structure influence models with applications to EEG & ECoG processing. IEEE Transactions on
    Pattern Analysis and Machine Intelligence, 45(8), 10466-10477. doi:10.1109/TPAMI.2023.3244130

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def _index_matrix(counts):
    """Index matrix of a Cartesian product.

    Returns the C x prod(counts) matrix of the 1-based values of every channel for every
    element of the Cartesian product, in Kronecker order (the last channel varies fastest), as
    the MATLAB ``index_matrix``.
    """
    counts = [int(c) for c in counts]
    out = np.zeros((len(counts), int(np.prod(counts))), dtype=int)
    for i, m in enumerate(counts):
        after = int(np.prod(counts[i + 1:]))
        before = int(np.prod(counts[:i]))
        out[i] = np.tile(np.repeat(np.arange(1, m + 1), after), before)
    return out


def chmm_cartesian_product(pi_0_chmm, transition_chmm, chmm_gmm_para):
    """Equivalent HMM of a coupled HMM (Cartesian product of the channel states).

    A coupled HMM of C channels with M_c hidden states each is rewritten as a single HMM whose
    states are the prod(M_c) combinations (Cartesian product) of the channel states. The
    channels are assumed conditionally independent given the previous joint state, so the
    initial probabilities are the Kronecker product of the channel ones, each row of the joint
    transition matrix is the Kronecker product of the channel rows P(state of channel c at t |
    joint state at t-1), and the emission of a joint state is a GMM over the stacked channel
    observations with one component per combination of channel components (means stacked,
    covariances block diagonal, weights multiplied). The equivalent HMM can be decoded with
    standard HMM tools (e.g., ``viterbi_chmm`` with one channel). Its state space grows
    exponentially with C.

    Parameters
    ----------
    pi_0_chmm : list of array_like
        pi_0_chmm[c] is the vector of the M_c initial state probabilities of channel c.
    transition_chmm : list of array_like
        transition_chmm[c] is the prod(M) x M_c matrix of P(state of channel c at t | joint
        state at t-1), with the joint states ordered as the columns of ``index_matrix``.
    chmm_gmm_para : list of list of dict
        chmm_gmm_para[c][s] holds the GMM of state s of channel c: ``"P"`` (K_c weights),
        ``"mu"`` (list of K_c means of length D_c) and ``"sigma"`` (list of K_c variance
        vectors, diagonal covariance, or D_c x D_c covariance matrices; the format of the first
        entry selects the format of the output). Same layout as in ``em_lsim``.

    Returns
    -------
    pi_0_ehmm : list of ndarray
        One-element list: the prod(M) initial probabilities of the joint states.
    coupling_tetha_ehmm : int
        1 (single-channel coupling of the equivalent HMM).
    transition_ehmm : list of ndarray
        One-element list: the prod(M) x prod(M) joint transition matrix (rows: previous state).
    ehmm_gmm_para : list of list of dict
        One-element list of the prod(M) joint-state GMMs, each with prod(K) components
        (``"P"``: weights; ``"mu"``: stacked means of length sum(D); ``"sigma"``: stacked
        variances or sum(D) x sum(D) block-diagonal covariances).
    index_matrix : ndarray, shape (C, prod(M))
        1-based channel states (rows) of every joint state (columns); the last channel varies
        fastest.
    """
    # Initial joint-state probabilities: product of the channel probabilities.
    C = len(pi_0_chmm)
    pi = np.ones(1)
    for c in range(C):
        pi = np.kron(pi, np.ravel(pi_0_chmm[c]))
    # Covariance format (vector of variances or full matrix), read from the first state.
    sigma_diag = np.ndim(chmm_gmm_para[0][0]["sigma"][0]) <= 1 or         np.shape(chmm_gmm_para[0][0]["sigma"][0])[-1] == 1
    # Observation dimension, number of states and number of GMM components per channel.
    D = np.array([np.size(chmm_gmm_para[z][0]["mu"][0]) for z in range(C)])
    S = np.array([np.size(pi_0_chmm[z]) for z in range(C)])
    K = np.array([np.size(chmm_gmm_para[z][0]["P"]) for z in range(C)])
    nS = int(np.prod(S))
    # Joint transition matrix: given the previous joint state (row), the channels move
    # independently, so the row is the Kronecker product of the channel rows.
    A = np.zeros((nS, nS))
    for row in range(nS):
        temp = np.ones(1)
        for c in range(C):
            temp = np.kron(temp, np.asarray(transition_chmm[c], dtype=float)[row])
        A[row] = temp
    # Channel indices of every joint state and of every joint GMM component.
    idx = _index_matrix(S)
    idx_g = _index_matrix(K)
    dni = np.r_[0, np.cumsum(D)]  # offsets of each channel in the stacked observation
    nK = int(np.prod(K))
    # Joint emissions: stack the channel means, place the channel covariances on the
    # diagonal blocks and multiply the channel component weights.
    states = []
    for i in range(nS):
        st = {"P": np.ones(nK), "mu": [], "sigma": []}
        for k in range(nK):
            mu = np.zeros(D.sum())
            sig = np.zeros(D.sum()) if sigma_diag else np.zeros((D.sum(), D.sum()))
            for c in range(C):
                s_c, k_c = idx[c, i] - 1, idx_g[c, k] - 1
                par = chmm_gmm_para[c][s_c]
                mu[dni[c]:dni[c + 1]] = np.ravel(par["mu"][k_c])
                if sigma_diag:
                    sig[dni[c]:dni[c + 1]] = np.ravel(par["sigma"][k_c])
                else:
                    sig[dni[c]:dni[c + 1], dni[c]:dni[c + 1]] = par["sigma"][k_c]
                st["P"][k] *= np.ravel(par["P"])[k_c]
            st["mu"].append(mu)
            st["sigma"].append(sig)
        states.append(st)
    return [pi], 1, [A], [states], idx
