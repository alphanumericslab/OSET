"""
viterbi_chmm - Most likely hidden state sequence of a coupled hidden Markov model (Viterbi
decoding).

Source:
    From the chmm-lsim-matlab-toolbox of Sajjad Karimi (a MATLAB toolbox for HMMs, CHMMs and
    LSIMs in multichannel data processing, modeling and classification;
    https://github.com/sajjadkarimi91/chmm-lsim-matlab-toolbox), file chmm/viterbi_chmm.m;
    included in OSET with the author's permission (confirmed 2026-12-22), with an OSET help
    header and a Python port. The rest of the toolbox is kept in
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

from oset.generic.machine_learning.gmm_pdf import gmm_pdf
from oset.generic.machine_learning.gmm_pdf_fast import gmm_pdf_fast


def _nanmax_rows(M):
    """Row maxima and their positions, as MATLAB [m, i] = max(M, [], 2).

    NaN entries are ignored and the first maximum is taken; the index is 1-based. An all-NaN row
    gives (NaN, 1).
    """
    filled = np.where(np.isnan(M), -np.inf, M)
    i = np.argmax(filled, axis=1)
    m = filled[np.arange(M.shape[0]), i]
    allnan = np.all(np.isnan(M), axis=1)
    m[allnan] = np.nan
    i[allnan] = 0
    return m, i + 1


def viterbi_chmm(pi_0_chmm, coupling_tetha_convex_comb, transition_matrices_convex_comb,
                 chmm_gmm_para, Y_in):
    """Viterbi decoding of a coupled HMM in influence (LSIM) form, or of the equivalent HMM.

    The transition of channel z is the convex combination
    P(v^z_t = i | v_{t-1}) = sum_c theta(c, z) * A^{c,z}(v^c_{t-1}, i). A forward pass first
    computes, for every channel, the predicted state probabilities and the emission likelihoods
    scaled by the per-channel predictive likelihoods. Each channel z then runs its own Viterbi
    recursion::

        log_Phi^z_t(i) = log b^z_t(i) + max_j [log(theta(z,z) A^{z,z}(j, i)
                         + sum_{c != z} theta(c,z) * (forward prediction from c)(i))
                         + log_Phi^z_{t-1}(j)],

    in which the other channels enter through their forward predictions, followed by
    back-tracking. With a single channel (C = 1, theta = 1), e.g., the equivalent HMM returned
    by ``im_para_eqhmm``, this is the exact Viterbi algorithm of an HMM with GMM emissions; the
    joint channel states are then read with the ``index_matrix`` of ``im_para_eqhmm``.

    Parameters
    ----------
    pi_0_chmm : list of array_like
        Initial state probabilities of every channel.
    coupling_tetha_convex_comb : array_like
        C x C coupling coefficients theta(c, z) (columns sum to 1; 1 for an HMM).
    transition_matrices_convex_comb : list of list of array_like
        transition_matrices_convex_comb[c][z] is the M_c x M_z transition matrix A^{c,z} (a list
        of one matrix is the transition matrix of an HMM).
    chmm_gmm_para : list of list of dict
        GMM parameters of every state of every channel (format of ``em_lsim``); vectors of
        variances select diagonal covariances (``gmm_pdf_fast``), matrices full ones
        (``gmm_pdf``).
    Y_in : list of array_like
        D_c x T observations of every channel (NaN = missing value, marginalized out).

    Returns
    -------
    P_star_model : float
        Log-probability of the best path given the observations (the emissions are scaled by the
        predictive likelihoods), summed over the channels; exact for a single channel (HMM), an
        approximation for coupled channels.
    X_star : ndarray
        C x T best state sequence (1-based states, as in MATLAB).
    """
    # Dimensions, then the model in stacked form: the states of all channels in one vector of
    # sum(M) rows, the GMM parameters as arrays (dimension x state x component).
    C = len(Y_in)
    Y_in = [np.atleast_2d(np.asarray(y, dtype=float)) for y in Y_in]
    theta = np.atleast_2d(np.asarray(coupling_tetha_convex_comb, dtype=float))
    trans = transition_matrices_convex_comb
    if C == 1 and not isinstance(trans[0], (list, tuple)):
        trans = [[trans[0]]]
    D = np.array([y.shape[0] for y in Y_in])
    S = np.array([np.size(pi_0_chmm[z]) for z in range(C)])
    K = np.array([np.size(chmm_gmm_para[z][0]["P"]) for z in range(C)])
    sni = np.r_[0, np.cumsum(S)]
    dni = np.r_[0, np.cumsum(D)]
    n = sni[-1]
    # Covariance format (vector of variances or full matrix), read from the first state.
    sig0 = np.asarray(chmm_gmm_para[0][0]["sigma"][0])
    sigma_diag = sig0.ndim <= 1 or sig0.shape[-1] == 1
    P_all = np.zeros((C, S.max(), K.max()))
    mu_all = np.zeros((D.sum(), S.max(), K.max()))
    sigma_all = np.ones((D.sum(), S.max(), K.max())) if sigma_diag else         np.ones((D.sum(), D.max(), S.max(), K.max()))
    A = np.ones((n, n))
    pi_0 = np.zeros(n)
    for z in range(C):
        for i in range(S[z]):
            par = chmm_gmm_para[z][i]
            for k in range(K[z]):
                P_all[z, i, k] = np.ravel(par["P"])[k]
                if sigma_diag:
                    sigma_all[dni[z]:dni[z + 1], i, k] = np.ravel(par["sigma"][k])
                else:
                    sigma_all[dni[z]:dni[z + 1], :D[z], i, k] = par["sigma"][k]
                mu_all[dni[z]:dni[z + 1], i, k] = np.ravel(par["mu"][k])
        pi_0[sni[z]:sni[z + 1]] = np.ravel(pi_0_chmm[z])
        for c in range(C):
            A[sni[c]:sni[c + 1], sni[z]:sni[z + 1]] = trans[c][z]
    # Emission densities of every state on the stacked observations.
    Y = np.vstack(Y_in)
    T = Y.shape[1]
    pdf = gmm_pdf_fast if sigma_diag else gmm_pdf
    P_obs = pdf(P_all, mu_all, sigma_all, Y, S, dni, K)[0]
    # Index helpers: one[i, c] = 1 for the states of channel c; coup_zero carries the couplings
    # from the other channels; diagT the within-channel term theta(z, z) * A^{z,z}' (row: next
    # state).
    one = np.zeros((n, C))
    coup = np.zeros((n, C))
    coup_zero = np.zeros((n, C))
    diagT = np.zeros((n, S.max()))
    chan = np.zeros(n, dtype=int)
    for z in range(C):
        zi = slice(sni[z], sni[z + 1])
        one[zi, z] = 1
        chan[zi] = z
        coup[zi, :] = theta[:, z]
        cz = theta[:, z].copy()
        cz[z] = 0
        coup_zero[zi, :] = cz
        diagT[zi, :S[z]] = theta[z, z] * A[zi, zi].T
    alpha = np.zeros((n, T))
    b = np.zeros((n, T))
    aab = np.zeros((n, C, max(T - 1, 0)))
    # Forward pass: predicted state probabilities and emission likelihoods scaled by the
    # per-channel predictive likelihoods (as in em_lsim).
    alpha[:, 0] = pi_0
    P_ot = one.T @ (alpha[:, 0] * P_obs[:, 0])
    b[:, 0] = P_obs[:, 0] / (one @ P_ot)
    for t in range(1, T):
        mm = one * (alpha[:, t - 1] * b[:, t - 1])[:, None]
        aab[:, :, t - 1] = A.T @ mm  # prediction of every channel from every source channel
        alpha[:, t] = np.sum(aab[:, :, t - 1] * coup, axis=1)
        P_ot = one.T @ (alpha[:, t] * P_obs[:, t])
        b[:, t] = P_obs[:, t] / (one @ P_ot)
    # Viterbi recursion in the log domain, per channel.
    log_phi = np.zeros((n, T))
    Si = np.zeros((n, T), dtype=int)
    with np.errstate(divide="ignore", invalid="ignore"):
        log_phi[:, 0] = np.log(b[:, 0] * pi_0)
        for t in range(1, T):
            phi = np.full((S.max(), C), np.nan)  # MATLAB -inf*zeros: NaN padding
            for z in range(C):
                phi[:S[z], z] = log_phi[sni[z]:sni[z + 1], t - 1]
            phi_out = phi[:, chan].T  # row r: the previous log-phi of the states of its channel
            # Best predecessor of every state: within-channel transition plus the forward
            # contribution of the other channels; NaN padding is ignored.
            M = np.log(diagT + np.sum(aab[:, :, t - 1] * coup_zero, axis=1)[:, None]) + phi_out
            m, arg = _nanmax_rows(M)
            log_phi[:, t] = np.log(b[:, t]) + m
            Si[:, t] = arg
        # Best final state of every channel.
        phi = np.full((S.max(), C), np.nan)
        for z in range(C):
            phi[:S[z], z] = log_phi[sni[z]:sni[z + 1], T - 1]
        p_star, x_last = _nanmax_rows(phi.T)
    # Back-tracking through the stored best predecessors.
    X = np.zeros((C, T), dtype=int)
    X[:, T - 1] = x_last
    for t in range(T - 2, -1, -1):
        for z in range(C):
            X[z, t] = Si[sni[z] + X[z, t + 1] - 1, t + 1]
    return float(np.sum(p_star)), X
