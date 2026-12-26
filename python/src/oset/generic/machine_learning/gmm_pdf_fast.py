"""
gmm_pdf_fast - Emission probabilities of Gaussian mixture models with diagonal covariances
(vectorized).

Source:
    From the chmm-lsim-matlab-toolbox of Sajjad Karimi (a MATLAB toolbox for HMMs, CHMMs and
    LSIMs in multichannel data processing, modeling and classification;
    https://github.com/sajjadkarimi91/chmm-lsim-matlab-toolbox), file common
    function/gmm_pdf_fast.m; included in OSET with the author's permission (confirmed
    2026-12-22), with an OSET help header and a Python port. The rest of the toolbox is kept in
    third_party/chmm-lsim-matlab-toolbox/. Details under Revision History.

Revision History:
    2026: Python port
    2026 (v5.1.0): Help only (code unchanged): padding of the unused component slots stated;
        TODO note on the cancellation between channels for a very large residual; the missing
        sample note says that the log-likelihood is lowered and AIC and BIC are raised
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


def gmm_pdf_fast(P_all, mu_all, sigma_all, observations_time_series, state_numbers,
                 dimension_numbers_index, num_gmm_component):
    """GMM emission densities of every state of every channel (diagonal covariances, vectorized).

    Same outputs as ``gmm_pdf``, for diagonal covariance matrices (``sigma_all`` holds the
    variances). With a diagonal covariance the Gaussian density of a channel is the product of
    univariate densities of its dimensions, so the log-density is a sum over the dimensions::

        log N(y; mu, diag(s2)) = sum_d [-(y_d - mu_d)^2 / (2 s2_d) - log(s2_d) / 2 - log(2 pi) / 2].

    All states, components and time samples are evaluated at once on sum(D) x T x max(M) x
    max(K) arrays; the per-channel sums are cumulative sums over the stacked dimensions
    differenced at the channel boundaries. Missing values (NaN) are marginalized out by dropping
    their terms from the sum. Used by ``em_lsim`` and ``viterbi_chmm`` for diagonal covariances.

    Parameters
    ----------
    P_all : array_like
        C x max(M) x max(K) mixture weights.
    mu_all, sigma_all : array_like
        sum(D) x max(M) x max(K) means and variances; rows
        dimension_numbers_index[c]:dimension_numbers_index[c+1] belong to channel c.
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
        sum(M) x max(K) x T weighted contribution of every component.

    Notes
    -----
    Unused slots: every state slot up to max(M) and every component slot up to max(K) is evaluated
    (the outputs keep the M_c states of channel c, summed over all max(K) component slots). The
    slots beyond a channel's own K_c components must therefore be padded with weight 0, mean 0 and
    variance 1, as em_lsim and viterbi_chmm do; a variance of 0 there gives 0/0 and NaN densities
    for that channel.

    TODO
    ----
    - When every channel is one-dimensional, log(2*pi)/2 is subtracted for missing (NaN) samples
      too: a missing sample contributes P/sqrt(2*pi) instead of P (the multi-dimensional branch
      zeroes it). Same scale for all states (no effect on the posteriors), but the log-likelihood of
      em_lsim is lowered by 0.919 (log(2*pi)/2) per missing sample, and its AIC and BIC are raised
      by 1.838. Candidate: always use the general branch. Kept.
    - Several dimensions: the log-density of a channel is the difference of a cumulative sum over
      the stacked dimensions of all channels, so a very large standardized residual in one channel
      (an outlier or a very small variance: about 1e8 standard deviations and more) removes, by
      round-off, the terms of the channels stacked after it; their densities then tend to exp(-1)
      and to 1 instead of their own values (for a standard normal at its mean, 0.3989). Candidate:
      sum the log terms over each channel's own rows, with a test of invariance to the channel
      order. Kept (frozen LSIM family; v5.1.0 audit, item X-07).
    """
    S = np.asarray(state_numbers, dtype=int).ravel()
    K = int(np.max(num_gmm_component))
    dni = np.asarray(dimension_numbers_index, dtype=int).ravel()
    Y = np.atleast_2d(np.asarray(observations_time_series, dtype=float))
    mu = np.asarray(mu_all, dtype=float).reshape(Y.shape[0], S.max(), -1, order="F")[:, :, :K]
    sig = np.asarray(sigma_all, dtype=float).reshape(Y.shape[0], S.max(), -1, order="F")[:, :, :K]
    P = np.asarray(P_all, dtype=float).reshape(len(S), S.max(), -1, order="F")[:, :, :K]
    # (sum(D), T, max(states), K) arrays, as MATLAB's repmat
    obs = np.repeat(np.repeat(Y[:, :, None, None], S.max(), axis=2), K, axis=3)
    MU = np.broadcast_to(mu[:, None, :, :], obs.shape)
    SIG = np.broadcast_to(sig[:, None, :, :], obs.shape)
    # Per-dimension Gaussian log terms; a missing value is replaced by the mean (zero quadratic
    # term) and its log-variance term is dropped.
    nan = np.isnan(obs)
    obs = np.where(nan, MU, obs)
    with np.errstate(divide="ignore", invalid="ignore"):
        quad = (obs - MU) ** 2 / SIG
        logdet = 0.5 * np.log(SIG)
    logdet = np.where(nan, 0.0, logdet)
    PP = np.broadcast_to(P[:, None, :, :], (len(S),) + obs.shape[1:])
    with np.errstate(over="ignore", invalid="ignore"):
        # One dimension per channel: the density is the univariate one.
        if np.all(np.diff(dni) == 1):
            # TODO: see the docstring (missing samples not excluded here)
            pdfs = PP * np.exp(-0.5 * quad - logdet - np.log(2 * np.pi) / 2)
        else:
            # Several dimensions: sum the log terms of each channel (cumulative sum differenced
            # at the channel boundaries), the normalization term dropped for missing dimensions.
            D = np.where(nan, 0.0, np.log(2 * np.pi) / 2)
            logv = np.cumsum(-0.5 * quad - logdet - D, axis=0)
            logv = np.concatenate([np.zeros((1,) + logv.shape[1:]), logv], axis=0)
            pdfs = PP * np.exp(logv[dni[1:]] - logv[dni[:-1]])
    # Stack the states of all channels (rows: state s of channel c, in channel order); sum over
    # the components.
    comp = np.concatenate([np.transpose(pdfs[c, :, :S[c], :], (1, 2, 0)) for c in range(len(S))])
    return comp.sum(axis=1), comp
