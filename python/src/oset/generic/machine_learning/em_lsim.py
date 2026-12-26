"""
em_lsim - Expectation-maximization training of a latent structure influence model (LSIM) with
Gaussian mixture emissions.

Source:
    From the chmm-lsim-matlab-toolbox of Sajjad Karimi (a MATLAB toolbox for HMMs, CHMMs and
    LSIMs in multichannel data processing, modeling and classification;
    https://github.com/sajjadkarimi91/chmm-lsim-matlab-toolbox), file lsim hmm/em_lsim.m;
    included in OSET with the author's permission (confirmed 2026-12-22), with an OSET help
    header and a Python port. The rest of the toolbox is kept in
    third_party/chmm-lsim-matlab-toolbox/. Details under Revision History.

Revision History:
    2026: Python port (with init_model; the fitgmdist initialization of MATLAB is not ported)
    2026 (v5.1.0): Help only (code unchanged): TODO notes on the parameter count of AIC and BIC
        and on the sign of the missing-sample bias
    2026 (v5.1.0): Help only (code unchanged): the source toolbox is cited under its present name
        and address, chmm-lsim-matlab-toolbox (the repository was renamed; the former address is
        dead)
    2026 (v5.1.0): Help and comments only (code unchanged): references to internal review records
        removed; the text states each change.

Authors:
    Sajjad Karimi
    Reza Sameni, 2026: Python port

References:
    Karimi, S., & Shamsollahi, M. B. (2023). Tractable maximum likelihood estimation for latent
    structure influence models with applications to EEG & ECoG processing. IEEE Transactions on
    Pattern Analysis and Machine Intelligence, 45(8), 10466-10477. doi:10.1109/TPAMI.2023.3244130
    Rabiner, L. R. (1989). A tutorial on hidden Markov models and selected applications in
    speech recognition. Proceedings of the IEEE, 77(2), 257-286, doi:10.1109/5.18626.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.generic.machine_learning.gmm_pdf import gmm_pdf
from oset.generic.machine_learning.gmm_pdf_fast import gmm_pdf_fast


def _var_omitnan(Y):
    """Sample variance (N - 1) of every row of Y ignoring NaN, as MATLAB var(Y, [], 2, 'omitnan')
    (0 for one valid sample, NaN for none)."""
    out = np.empty(Y.shape[0])
    for i, y in enumerate(Y):
        y = y[~np.isnan(y)]
        out[i] = np.var(y, ddof=1) if y.size > 1 else (0.0 if y.size == 1 else np.nan)
    return out


def _forward_backward(pi_0, A, coupling, P_all, mu_all, sigma_all, Y, sni, S, dni, K, sigma_diag):
    """Scaled forward-backward pass of an LSIM on one trial (MATLAB forward_backward_chmm_kernel).

    All quantities are per channel (marginal one-slice) on the stacked states (channel c on
    rows sni[c]:sni[c+1]): ``alpha`` are the predicted state probabilities, ``b`` the emission
    likelihoods divided by the per-channel predictive likelihoods P(o^c_t | o_1..t-1) (the
    scaling coefficients, whose logs sum to ``P_O``), ``beta`` the scaled backward variables and
    ``alpha_T`` the posterior state probabilities (each channel normalized to 1). ``P_obs`` and
    ``P_comp`` are the state and component emission densities.
    """
    C = len(S)
    T = Y.shape[1]
    n = sni[-1]
    # Emission densities of every state and component (NaN dimensions marginalized).
    pdf = gmm_pdf_fast if sigma_diag else gmm_pdf
    P_obs, P_comp = pdf(P_all, mu_all, sigma_all, Y, S, dni, K)
    P_ot = np.zeros((C, T))
    b = np.zeros((n, T))
    alpha = np.zeros((n, T))
    alpha_T = np.zeros((n, T))
    beta = np.zeros((n, T))
    # Index helpers: one[i, c] = 1 when stacked state i belongs to channel c; diag_zero masks
    # the within-channel blocks; theta(:, z) on the rows of channel z (forward pass) and
    # theta(z, :) for the backward pass.
    one = np.zeros((n, C))  # mat_mult_one: state rows of channel c in column c
    coup = np.zeros((n, C))  # cuopling_repmat
    coup_beta = np.zeros((n, C))
    diag_zero = np.ones((n, n))
    pi_0 = np.array(pi_0, dtype=float)
    for z in range(C):
        zi = slice(sni[z], sni[z + 1])
        pi_0[zi] = (1e-10 + pi_0[zi]) / np.sum(1e-10 + pi_0[zi])  # no exact zeros
        one[zi, z] = 1
        coup[zi, :] = coupling[:, z]
        diag_zero[zi, zi] = 0
        coup_beta[zi, :] = coupling[z, :]
    # Coupled transition matrix theta(c, z) * A^{c,z}.
    coup_trans = np.zeros((n, n))
    for z in range(C):
        zi = slice(sni[z], sni[z + 1])
        coup_trans[:, zi] = coup_beta[:, [z]] * A[:, zi]
    # First sample: prior, per-channel predictive likelihood (scaling coefficient) and scaled
    # emission likelihood.
    alpha[:, 0] = pi_0
    P_ot[:, 0] = one.T @ (alpha[:, 0] * P_obs[:, 0])
    b[:, 0] = P_obs[:, 0] / (one @ P_ot[:, 0])
    cond = np.zeros((n, n, T))
    joint = np.zeros((n, n, T))
    # Forward pass: filtered probabilities at t-1, prediction of every channel from every source
    # channel combined with the coupling coefficients, scaling coefficients per channel.
    for t in range(1, T):
        a_prev = alpha[:, t - 1] * b[:, t - 1]  # filtered P(v^c_{t-1} | o_1..t-1)
        mm = one * a_prev[:, None]
        alpha[:, t] = np.sum((A.T @ mm) * coup, axis=1)
        P_ot[:, t] = one.T @ (alpha[:, t] * P_obs[:, t])
        b[:, t] = P_obs[:, t] / (one @ P_ot[:, t])
        # Pairwise terms (state at t-1, state at t) used by the backward pass.
        cond[:, :, t] = coup_trans + (diag_zero * a_prev[None, :]) @ coup_trans
        joint[:, :, t] = cond[:, :, t] * a_prev[:, None]
    # Backward initialization at the last sample.
    beta[:, T - 1] = b[:, T - 1]
    alpha_T[:, T - 1] = alpha[:, T - 1] * beta[:, T - 1]
    flag_nan = np.sum(np.sum(coupling, axis=1) <= 1e-10) > 0  # a channel without influence
    ends = sni[1:]
    # Backward pass: backward messages from every source channel, combined with the closed-form
    # weights d_hat of Karimi and Shamsollahi (2023), then the posteriors normalized per channel.
    for t in range(T - 2, -1, -1):
        beta_C = cond[:, :, t + 1] @ (one * beta[:, t + 1][:, None])
        if C > 1:
            # Per channel pair, the quadratic terms f (pairwise) and h (filtered probabilities)
            # are summed over the states by cumulative sums differenced at the channel
            # boundaries; d_hat = (f - g) / (f - h).
            tmp = joint[:, :, t + 1]
            f2d = tmp ** 2 / alpha[:, t + 1][None, :]
            ta = alpha[:, t] * b[:, t]
            hc = np.cumsum(ta ** 2)
            h = hc[ends - 1] - np.r_[0, hc[ends[:-1] - 1]]
            h = np.repeat(h, C)
            fc = np.cumsum(f2d, axis=0)
            fc = fc[ends - 1, :] - np.vstack([np.zeros((1, n)), fc[ends[:-1] - 1, :]])
            fc = np.cumsum(fc, axis=1)
            f = (fc[:, ends - 1] - np.hstack([np.zeros((C, 1)), fc[:, ends[:-1] - 1]])).T.ravel(order="F") + 1e-6
            cidx = np.arange(C, C * C + 1, C)
            num = np.cumsum(f / (f - h))
            num = num[cidx - 1] - np.r_[0, num[cidx[:-1] - 1]]
            num = h * np.repeat(num, C)
            den = np.cumsum(1 / (f - h))
            den = den[cidx - 1] - np.r_[0, den[cidx[:-1] - 1]]
            den = 1 + h * np.repeat(den, C)
            g = num / den
            d_hat = (f - g) / (f - h)
            weights = one @ d_hat.reshape(C, C, order="F").T
        else:
            # A single channel: the plain HMM backward recursion.
            weights = one
        beta[:, t] = b[:, t] * np.fmax(1e-7, np.sum(beta_C * weights, axis=1))  # MATLAB max: NaN ignored
        if flag_nan:
            bad = np.isnan(beta[:, t])
            beta[bad, t] = b[bad, t]
        # Posteriors, normalized to sum to 1 within every channel (beta likewise).
        alpha_T[:, t] = beta[:, t] * alpha[:, t]
        ts = np.cumsum(alpha_T[:, t])
        norm = ts[ends - 1] - np.r_[0, ts[ends[:-1] - 1]]
        nv = one @ norm
        beta[:, t] = beta[:, t] / nv
        alpha_T[:, t] = alpha_T[:, t] / nv
    # Log-likelihood: sum of the log scaling coefficients of all channels.
    with np.errstate(divide="ignore"):
        P_O = np.sum(np.log(P_ot.ravel(order="F")))
    if np.isnan(P_O):
        raise ValueError("failed to compute log likelyhood")
    return P_O, alpha, beta, alpha_T, b, P_obs, P_comp


def em_lsim(channels_observations, channel_num_states, num_gmm_component, max_itration, extra,
            init_model=None):
    """EM training of a latent structure influence model (LSIM) with Gaussian mixture emissions.

    An LSIM describes C interacting channels (e.g., ECG leads, EEG/ECoG electrodes, or several
    features of the same beat), each with its own hidden Markov chain v^c_t of M_c states and
    its own Gaussian mixture (GMM) emission density. The channels influence each other through a
    convex combination of pairwise transition matrices (influence model)::

        P(v^z_t | v_{t-1}) = sum_c theta(c, z) * A^{c,z}(v^c_{t-1}, v^z_t),

    where A^{c,z} is the M_c x M_z transition matrix from channel c to channel z and the
    coupling coefficients theta(:, z) sum to 1. Unlike the coupled HMM, the number of parameters
    grows quadratically, not exponentially, with the number of channels.

    The parameters are estimated with the re-estimation (EM) algorithm of Karimi and
    Shamsollahi (2023). E-step: a scaled forward-backward pass on the marginal (per-channel)
    one-slice posteriors of every trial; the backward variables of the source channels are
    combined with closed-form weights from the reference. M-step: initial probabilities
    (posterior at the first sample of every trial), pairwise transition matrices and coupling
    coefficients (from the expected pairwise transitions), and the GMM weights, means and
    covariances of every state (posterior-weighted, missing values ignored; 0.001 times the
    channel variance is added to the covariances to keep them positive definite). The
    log-likelihood is the sum of the log scaling coefficients of the forward pass; AIC and BIC
    use the number of free parameters of the model. Typical use in OSET: fitting a two-channel
    LSIM to ECG beat features to locate wave boundaries (``lsim_fit_detect``).

    Parameters
    ----------
    channels_observations : list of list of array_like
        channels_observations[c][r] is the D_c x T_r observation sequence of channel c in trial r
        (NaN = missing value); all channels of a trial have the same length. A flat list of
        arrays is one trial.
    channel_num_states : array_like
        Number of hidden states M_c of every channel.
    num_gmm_component : array_like
        Number of GMM components K_c per state of every channel.
    max_itration : int
        Maximum number of EM iterations.
    extra : dict
        Options: ``sigma_diag`` (1 for diagonal covariances, default; 0 for full ones),
        ``plot`` (required as in MATLAB; ignored, the plots are not ported),
        ``check_convergence`` (required; > 0 stops, from iteration 10 on, when at least two of
        the last five log-likelihood increments are below 0.001), ``left2right`` (1 keeps zero
        initial probabilities of ``init_model``; 0, default, adds 1e-4 to them before
        normalization).
    init_model : dict
        Initial model: ``pi_0_lsim`` (list of C vectors), ``coupling_tetha_IM`` (C x C),
        ``transition_matrices_IM_cell`` (C x C nested list of M_c x M_z matrices) and
        ``gmm_para_lsim`` (same format as the output). Required in Python (see Raises).

    Returns
    -------
    pi_0_lsim : list of ndarray
        Initial state probabilities of every channel.
    coupling_tetha_IM : ndarray
        C x C coupling coefficients theta(c, z) (influence of channel c on channel z; columns sum
        to 1).
    transition_matrices_IM : list of list of ndarray
        transition_matrices_IM[c][z] is the M_c x M_z transition matrix A^{c,z} (rows sum to 1).
    gmm_para_lsim : list of list of dict
        gmm_para_lsim[c][s] = {"P": weights (K_c,), "mu": [K_c means (D_c,)],
        "sigma": [K_c variances (D_c,) or covariance matrices (D_c, D_c)]}.
    AIC, log_likelyhood, BIC : ndarray
        Values of every EM iteration.
    pi_steady : list of ndarray
        Average posterior state probabilities of every channel over all samples.

    Raises
    ------
    NotImplementedError
        Without ``init_model``: MATLAB then initializes the emissions with fitgmdist (Statistics
        and Machine Learning Toolbox, random starts), which is not ported.
    KeyError
        If ``extra`` lacks ``plot`` or ``check_convergence`` (as MATLAB, which errors).
    ValueError
        If the log-likelihood is NaN, or (full covariances) an observation has all dimensions
        missing.

    Notes
    -----
    The parameters of the iteration with the largest log-likelihood (from the third iteration
    on) are returned, as in MATLAB. MATLAB displays 'Error: reducing the state or gmm numbers'
    when a posterior or mean becomes NaN; the Python port does not print it.

    TODO
    ----
    - Full covariances (sigma_diag = 0): the covariance is repaired only when two or more
      eigenvalues are non-positive (MATLAB sum(eig(sig_temp)<=0)>1; probably > 0), so a matrix
      with one is kept. Kept.
    - The model stored as the best is the one after the M-step of the iteration whose
      log-likelihood was computed before it: the returned model is one M-step ahead of the
      iteration with the largest log-likelihood. Kept.
    - extra["plot"] and extra["check_convergence"] are required (MATLAB reads them without
      isfield; KeyError here); MATLAB's warning('off') ... warning('on') around fitgmdist (not
      ported) and a dead debug line (yu = 0). Candidate: defaults. Kept.
    - AIC and BIC: the number of parameters counts D^2 entries for a full covariance (D(D+1)/2 are
      free) and does not count the estimated initial state probabilities (M_c - 1 per channel).
      Candidate: the independent covariance entries, the initial probabilities and the sum-to-one
      constraints; it changes the AIC and BIC values, so it is left for a major release (v5.1.0
      audit, item X-08). Kept.
    - Missing values with one-dimensional channels: see the TODO of gmm_pdf_fast (the log-likelihood
      is lowered by 0.919 per missing sample, AIC and BIC are raised by 1.838). Kept.
    """
    if init_model is None:
        raise NotImplementedError("em_lsim needs init_model in Python (MATLAB initializes the "
                                  "emissions with fitgmdist)")
    # TODO: see the docstring (plot, check_convergence required)
    _ = extra["plot"]  # required as in MATLAB (the plots are not ported)
    check_convergence = extra["check_convergence"]
    # Observations as a C x R nested list of 2-D arrays (a flat list is one trial).
    obs = channels_observations
    if obs and not isinstance(obs[0], (list, tuple)):
        obs = [[o] for o in obs]
    obs = [[np.atleast_2d(np.asarray(o, dtype=float)) for o in ch] for ch in obs]
    sigma_diag = extra.get("sigma_diag", 1)
    left2right = extra.get("left2right", 0)
    # Dimensions and storage. The states of all channels are stacked in one vector of sum(M)
    # rows (channel z on rows sni[z]:sni[z+1]); the GMM parameters are stored as arrays
    # (dimension x state x component) for the vectorized GMM densities; trials are concatenated
    # in time (boundaries tti).
    C = len(obs)
    S = np.atleast_1d(np.asarray(channel_num_states, dtype=int)).ravel()
    K = np.atleast_1d(np.asarray(num_gmm_component, dtype=int)).ravel()
    D = np.array([obs[z][0].shape[0] for z in range(C)])
    R = len(obs[0])
    lengths = np.array([obs[0][r].shape[1] for r in range(R)])
    T_all = lengths.sum()
    sni = np.r_[0, np.cumsum(S)]
    dni = np.r_[0, np.cumsum(D)]
    tti = np.r_[0, np.cumsum(lengths)]
    n = sni[-1]
    coupling = np.array(init_model["coupling_tetha_IM"], dtype=float)
    A = np.ones((n, n))
    pi_0 = np.zeros(n)
    P_all = np.zeros((C, S.max(), K.max()))
    mu_all = np.zeros((D.sum(), S.max(), K.max()))
    sigma_all = np.ones((D.sum(), S.max(), K.max())) if sigma_diag else         np.ones((D.sum(), D.max(), S.max(), K.max()))
    # Copy the initial model into the stacked arrays.
    Yall = np.zeros((D.sum(), T_all))
    for z in range(C):
        Yall[dni[z]:dni[z + 1]] = np.hstack(obs[z])
        gp = init_model["gmm_para_lsim"][z]
        for i in range(S[z]):
            for k in range(K[z]):
                P_all[z, i, k] = np.ravel(gp[i]["P"])[k]
                if sigma_diag:
                    sigma_all[dni[z]:dni[z + 1], i, k] = np.ravel(gp[i]["sigma"][k])
                else:
                    sigma_all[dni[z]:dni[z + 1], :D[z], i, k] = np.asarray(gp[i]["sigma"][k])
                mu_all[dni[z]:dni[z + 1], i, k] = np.ravel(gp[i]["mu"][k])
        p0 = np.asarray(init_model["pi_0_lsim"][z], dtype=float).ravel()
        p0 = p0 + 0.0001 if left2right == 0 else p0  # keep every state reachable unless left-to-right
        pi_0[sni[z]:sni[z + 1]] = p0 / p0.sum()
        for c in range(C):
            A[sni[c]:sni[c + 1], sni[z]:sni[z + 1]] = init_model["transition_matrices_IM_cell"][c][z]

    one = np.zeros((n, C))
    for z in range(C):
        one[sni[z]:sni[z + 1], z] = 1
    L_T_1 = T_all - R  # number of transitions within the trials
    var_all = [_var_omitnan(Yall[dni[z]:dni[z + 1]]) for z in range(C)]
    AIC, BIC, loglik = [], [], []
    best = None
    max_AIC = -np.inf
    eps = np.finfo(float).eps
    for itr in range(1, int(max_itration) + 1):
        # Coupled transition matrix: A^{c,z} weighted by theta(c, z).
        coup_trans = np.zeros((n, n))
        for z in range(C):
            zi = slice(sni[z], sni[z + 1])
            coup_trans[:, zi] = (one @ coupling[:, z])[:, None] * A[:, zi]
        alpha_T = np.zeros((n, T_all))
        Pobs = np.zeros((n, T_all))
        Pcomp = np.zeros((n, K.max(), T_all))
        P_O = np.zeros(R)
        # E-step on every trial: posteriors and the expected pairwise transitions, accumulated
        # over time and trials.
        sum3 = np.zeros((n, n))
        for r in range(R):
            sl = slice(tti[r], tti[r + 1])
            P_O[r], al, be, alT, bb, po, pc = _forward_backward(
                pi_0, A, coupling, P_all, mu_all, sigma_all, Yall[:, sl], sni, S, dni, K, sigma_diag)
            alpha_T[:, sl], Pobs[:, sl], Pcomp[:, :, sl] = alT, po, pc
            sum3 = sum3 + (al[:, :-1] * bb[:, :-1]) @ be[:, 1:].T
        sum3 = sum3 * coup_trans
        # M-step. Initial probabilities: average posterior at the first sample of the trials.
        pi_0_new = alpha_T[:, tti[:-1]].mean(axis=1)
        A_new = A.copy()
        coupling_new = coupling.copy()
        P_new, mu_new, sigma_new = P_all.copy(), mu_all.copy(), sigma_all.copy()
        for z in range(C):
            zi = slice(sni[z], sni[z + 1])
            dz = slice(dni[z], dni[z + 1])
            # Transition matrices into channel z: normalized expected transitions (uniform rows
            # for states never visited).
            s3 = sum3[:, zi]
            s32 = s3.sum(axis=1)
            with np.errstate(invalid="ignore", divide="ignore"):
                tz = s3 / s32[:, None]
            tz[np.isnan(tz)] = 1 / S[z]
            A_new[:, zi] = tz
            # Coupling: share of the expected transitions into channel z that originate from
            # each channel (normalized over the channels below).
            tc = np.r_[0, np.cumsum(s32)]
            coupling_new[:, z] = (tc[sni[1:]] - tc[sni[:-1]]) / L_T_1
            # Emissions: posterior of every component of every state, then weighted means and
            # covariances; missing samples get zero weight.
            for i in range(S[z]):
                row = sni[z] + i
                g = np.zeros((K[z], T_all))
                for k in range(K[z]):
                    with np.errstate(invalid="ignore", divide="ignore"):
                        g[k] = alpha_T[row] * (Pcomp[row, k] / Pobs[row])
                    g[k, np.isnan(g[k])] = 0
                    Yu = Yall[dz].copy()
                    w = np.repeat(g[[k]], D[z], axis=0)
                    w[np.isnan(Yu)] = 0
                    Yu[np.isnan(Yu)] = 0
                    # Too few supporting samples: add a unit weight to all samples so that the
                    # estimate stays defined.
                    if np.sum(g[k] > 1e-8) <= 3 or np.sum(~np.isnan(w * Yu) & (w > 0)) < 2 * D[z]:
                        w = w + 1
                    m = np.sum(w * Yu, axis=1) / np.sum(w, axis=1)
                    mu_new[dz, i, k] = m
                    if sigma_diag:
                        rc = Yu - m[:, None]
                        sigma_new[dz, i, k] = 0.001 * var_all[z] + np.diag((w * rc) @ rc.T) / np.sum(w, axis=1)
                    else:
                        rc = Yall[dz] - m[:, None]
                        rc[np.isnan(rc)] = 0
                        w = np.repeat(g[[k]], D[z], axis=0)
                        if np.sum(g[k] > 1e-8) <= 3 or np.sum(~np.isnan(w * Yu) & (w > 0)) < 2 * D[z]:
                            w = w + 1
                        st = np.diag(0.001 * var_all[z]) + ((w * rc) @ rc.T) / np.sum(w[0])
                        st = (st + st.T) / 2  # enforce symmetry
                        ev = np.linalg.eigvalsh(st)
                        # TODO: see the docstring (> 1 non-positive eigenvalues)
                        if np.sum(ev <= 0) > 1:
                            st = st + np.diag(-ev.min() + 0.001 * var_all[z])
                        sigma_new[dz, :D[z], i, k] = st
                # Component weights (eps avoids empty components).
                P_new[z, i, :K[z]] = np.sum(g + eps, axis=1) / np.sum(g.ravel() + eps)
        # Normalize the coupling so that the influences on each channel sum to 1.
        coupling_new[np.isnan(coupling_new)] = 1 / C
        coupling_new = coupling_new / coupling_new.sum(axis=0)
        pi_steady = alpha_T.sum(axis=1) / T_all
        pi_0, A, coupling = pi_0_new, A_new, coupling_new
        P_all, mu_all, sigma_all = P_new, mu_new, sigma_new
        # Model selection criteria; the number of free parameters counts the coupling, the
        # transition matrices, the GMM means and (co)variances and the GMM weights.
        npar = C * (C - 1) + S.sum() ** 2 - C * S.sum() + np.sum(S * (K - 1))
        npar += np.sum(S * K * 2 * D) if sigma_diag else np.sum(S * K * (D + D ** 2))
        AIC.append(-2 * P_O.sum() + 2 * npar)
        BIC.append(-2 * P_O.sum() + np.log(T_all) * npar)
        loglik.append(P_O.sum())
        # Convergence: at least two of the last five log-likelihood increments below 0.001.
        if check_convergence > 0 and itr > 9 and \
                np.sum(np.diff(loglik[itr - 6:itr]) < 0.001) >= 2:
            break
        # Keep the best model (largest log-likelihood), from the third iteration on.
        # TODO: see the docstring (best model one M-step ahead)
        if itr <= 2 or max_AIC < loglik[-1]:
            max_AIC = loglik[-1]
            best = (P_all, mu_all, sigma_all, A, coupling, pi_0, pi_steady)
    # Unpack the best model into the per-channel outputs.
    P_all, mu_all, sigma_all, A, coupling, pi_0, pi_steady = best
    gmm_para_lsim, pi_0_lsim, pi_st = [], [], []
    for z in range(C):
        states = []
        for i in range(S[z]):
            st = {"P": np.array([P_all[z, i, k] for k in range(K[z])]), "mu": [], "sigma": []}
            for k in range(K[z]):
                st["sigma"].append(sigma_all[dni[z]:dni[z + 1], i, k].copy() if sigma_diag
                                   else sigma_all[dni[z]:dni[z + 1], :D[z], i, k].copy())
                st["mu"].append(mu_all[dni[z]:dni[z + 1], i, k].copy())
            states.append(st)
        gmm_para_lsim.append(states)
        pi_0_lsim.append(pi_0[sni[z]:sni[z + 1]].copy())
        pi_st.append(pi_steady[sni[z]:sni[z + 1]].copy())
    trans = [[A[sni[c]:sni[c + 1], sni[z]:sni[z + 1]].copy() for z in range(C)] for c in range(C)]
    return (pi_0_lsim, coupling, trans, gmm_para_lsim, np.array(AIC), np.array(loglik),
            np.array(BIC), pi_st)
