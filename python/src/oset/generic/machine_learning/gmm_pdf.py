"""
gmm_pdf - Emission probabilities of Gaussian mixture models with full covariance matrices
(missing values allowed).

Source:
    From the chmm-lsim-matlab-toolbox of Sajjad Karimi (a MATLAB toolbox for HMMs, CHMMs and
    LSIMs in multichannel data processing, modeling and classification;
    https://github.com/sajjadkarimi91/chmm-lsim-matlab-toolbox), file common function/gmm_pdf.m;
    included in OSET with the author's permission (confirmed 2026-12-22), with an OSET help
    header and a Python port. The rest of the toolbox is kept in
    third_party/chmm-lsim-matlab-toolbox/. Details under Revision History.

Revision History:
    2026: Python port
    2026 (v5.1.0): Help only (code unchanged): the source toolbox is cited under its present name
        and address, chmm-lsim-matlab-toolbox (the repository was renamed; the former address is
        dead)
    2026 (v5.1.0): Help and comments only (code unchanged): references to internal review records
        removed; the text states each change.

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


def _mvnpdf(X, mu, sigma):
    """Multivariate normal density of the rows of X, as MATLAB mvnpdf(X, mu, Sigma).

    Uses the Cholesky factor R of Sigma (Sigma = R' R): the Mahalanobis distance is the squared
    norm of the whitened residual and log det(Sigma) = 2 sum(log diag(R)). Raises
    numpy.linalg.LinAlgError if Sigma is not positive definite.
    """
    d = X.shape[1]
    R = np.linalg.cholesky(sigma).T  # upper triangular, sigma = R' R
    Z = np.linalg.solve(R.T, (X - mu).T).T
    return np.exp(-0.5 * np.sum(Z ** 2, axis=1) - np.sum(np.log(np.diag(R))) - d * np.log(2 * np.pi) / 2)


def gmm_pdf(P_all, mu_all, sigma_all, observations_time_series, state_numbers,
            dimension_numbers_index, num_gmm_component):
    """GMM emission densities of every state of every channel (full covariances, NaN allowed).

    Evaluates, for every hidden state of every channel of a multichannel HMM/CHMM/LSIM, the GMM
    emission density of the observation at every time sample::

        p(y^c_t | v^c_t = s) = sum_k P[c, s, k] * N(y^c_t; mu[c, s, k], Sigma[c, s, k]),

    where y^c_t is the D_c-dimensional observation of channel c. Missing values (NaN) are
    marginalized out exactly: the marginal Gaussian of the observed dimensions uses the
    corresponding entries of the mean and sub-block of the covariance. The samples are grouped
    by their pattern of missing dimensions so that each pattern is evaluated at once.
    ``gmm_pdf_fast`` is the faster equivalent for diagonal covariances.

    Parameters
    ----------
    P_all : array_like
        C x max(M) x max(K) mixture weights.
    mu_all : array_like
        sum(D) x max(M) x max(K) means; rows dimension_numbers_index[c]:dimension_numbers_index[c+1]
        belong to channel c.
    sigma_all : array_like
        sum(D) x max(D) x max(M) x max(K) covariance matrices; the D_c x D_c covariance of
        channel c occupies the rows of channel c and the first D_c columns. Must be positive
        definite.
    observations_time_series : array_like
        sum(D) x T stacked observations of all channels (NaN = missing).
    state_numbers : array_like
        Number of states M_c of each channel.
    dimension_numbers_index : array_like
        [0, cumsum(D)] (C + 1 values).
    num_gmm_component : array_like
        Number of GMM components K_c of each channel.

    Returns
    -------
    P_observ_cond_to_state : ndarray
        sum(M) x T emission densities; row sum(M[:c]) + s is state s of channel c.
    P_observ_cond_to_state_comp : ndarray
        sum(M) x max(K) x T weighted contribution P[c, s, k] * N(...) of every component (zero
        for unused components).

    Raises
    ------
    ValueError
        An observation with all dimensions of a channel missing (as MATLAB's mvnpdf,
        stats:mvnpdf:TooFewDimensions).

    TODO
    ----
    - MATLAB tests ~isempty(~temp_pattern), which is always true (probably any(~temp_pattern)),
      so an observation with all dimensions missing reaches mvnpdf with no columns and errors
      ("X must have at least one column.") instead of a probability of 1; this port raises the
      same error. Kept.
    - An unused variable (indexvalid) in the MATLAB code. Kept.
    """
    S = np.asarray(state_numbers, dtype=int).ravel()
    Kc = np.asarray(num_gmm_component, dtype=int).ravel()
    dni = np.asarray(dimension_numbers_index, dtype=int).ravel()
    Y = np.atleast_2d(np.asarray(observations_time_series, dtype=float))
    T = Y.shape[1]
    P_all = np.asarray(P_all, dtype=float)
    mu_all = np.asarray(mu_all, dtype=float).reshape(Y.shape[0], S.max(), -1)
    sigma_all = np.asarray(sigma_all, dtype=float)
    comp = np.zeros((S.sum(), Kc.max(), T))
    for c in range(len(S)):
        # Observations of channel c and their distinct patterns of missing dimensions.
        obs = Y[dni[c]:dni[c + 1]]
        nan_idx = np.isnan(obs.T)
        patterns = np.unique(nan_idx, axis=0)
        d = dni[c + 1] - dni[c]
        for s in range(S[c]):
            for k in range(Kc[c]):
                mu = mu_all[dni[c]:dni[c + 1], s, k]
                sig = sigma_all[dni[c]:dni[c + 1], :d, s, k]
                # Marginal density of the observed dimensions, one pattern at a time.
                for pat in patterns:
                    loc = np.all(nan_idx == pat, axis=1)
                    keep = ~pat
                    X = obs[keep][:, loc].T
                    # TODO: see the docstring (all-missing errors, as MATLAB)
                    if not keep.any():
                        raise ValueError("gmm_pdf: X must have at least one column (an observation "
                                         "with all dimensions missing; MATLAB "
                                         "stats:mvnpdf:TooFewDimensions)")
                    pdf = _mvnpdf(X, mu[keep], sig[np.ix_(keep, keep)])
                    comp[S[:c].sum() + s, k, loc] = P_all[c, s, k] * pdf
    # State densities: sum of the weighted component densities.
    return comp.sum(axis=1), comp
