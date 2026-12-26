"""
dimension_estimation - Estimate the signal subspace dimension of noisy multichannel data.

Revision History:
    2013: First release.
    2023: Renamed from deprecated version EstimateDimension().
    2026: Python port. Rank-deficient covariance (e.g. N <= L): eigenvalues below the rank tolerance
        are set to 0 and the criteria are computed on the non-zero ones (they were NaN). Plots: the
        threshold line is drawn at noisevar*ENSTh (the detection threshold; it was at
        ENSTh + noisevar) and the natural-log axis is no longer labeled dB.
        ens_rule option: 'mp' uses the Marchenko-Pastur edge (1 + sqrt(L/N))^2 as ENS threshold;
        'bbp' (default) keeps 1 + sqrt(L/N). The threshold plot label follows the rule.
    2026 (v5.1.0): A single channel (a 1-D vector or a 1 x N matrix) returns its variance as the
        only eigenvalue, with AIC = MDL = 0, as in MATLAB (it raised LinAlgError).

Authors:
    Reza Sameni, 2013-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def dimension_estimation(x, noisevar, flagplot=None, ens_rule=None):
    """Estimate the signal subspace dimension of noisy multichannel data.

    Estimates the number of signals (sources) mixed in L-channel data x
    observed in additive white noise, from the eigenvalues
    lambda_1 >= ... >= lambda_L of the sample covariance of x (normalized by N,
    mean removed). Three information-theoretic criteria are returned as
    functions of the candidate number of signals k = 0, 1, ...; the estimate is
    the k that minimizes each criterion (index k):

    - AIC (Akaike) and MDL (Rissanen, minimum description length), in the form
      of Wax and Kailath: with g and a the geometric and arithmetic means of
      the n - k smallest eigenvalues (n channels, m samples)::

          AIC(k) = -2 (n - k) m log(g/a) + 2 k (2n - k)
          MDL(k) = -(n - k) m log(g/a) + k (2n - k) log(m) / 2

      The log-likelihood term measures how far the n - k smallest eigenvalues
      are from being equal (white noise); the second term penalizes the number
      of free parameters.
    - NEW (Nadakuditi-Edelman, real-valued data, beta = 1), designed for few
      samples per channel (m of the order of n)::

          t(k) = n [ (n - k) sum(l^2) / (sum l)^2 - (1 + n/m) ] - (2/beta - 1) n/m
          NEW(k) = beta/4 (m/n)^2 t(k)^2 + 2 (k + 1)

      with the sums over the n - k smallest eigenvalues l.

    With a known noise variance, the effective number of signals ENS is the
    number of eigenvalues above noisevar*ENSTh, with ENSTh set by ens_rule:

    - 'bbp' (default): ENSTh = 1 + sqrt(L/N), the threshold used in the
      ocular artifact removal of Sameni and Gouy-Pailler (2014), where the
      channels are normalized to a common variance. 1 + sqrt(L/N) is the
      detectability (BBP) threshold of Baik, Ben Arous and Peche (2005): a
      population eigenvalue (in units of noisevar) above it produces a sample
      eigenvalue separated from the noise bulk. It is not the edge of the
      bulk itself: the sample eigenvalues of pure white noise extend up to
      (1 + sqrt(L/N))^2 (see Notes), so this rule also counts noise
      eigenvalues.
    - 'mp': ENSTh = (1 + sqrt(L/N))^2, the upper edge of the
      Marchenko-Pastur distribution of white-noise sample eigenvalues
      (Marchenko and Pastur, 1967): ENS counts the sample eigenvalues above
      the noise bulk.

    The criteria do not use noisevar.

    Parameters
    ----------
    x : array_like
        Data matrix (L channels x N samples); a 1-D vector is one channel (L = 1), for which
        the only eigenvalue is the variance of x and AIC = MDL = 0. Any amplitude unit.
    noisevar : float
        Noise variance (per channel, in the squared units of x); used for ENS
        only.
    flagplot : bool, optional
        True to plot the normalized eigenvalues, the three criteria and the
        eigenvalues with the ENS threshold. Default False (None also gives
        the default).
    ens_rule : str, optional
        ENS threshold rule, 'bbp' (1 + sqrt(L/N), Sameni and Gouy-Pailler
        2014) or 'mp' ((1 + sqrt(L/N))^2, Marchenko-Pastur edge). Default
        'bbp' (None or '' also gives the default).

    Returns
    -------
    lambda_ : ndarray
        Covariance eigenvalues in descending order (L,); eigenvalues at or
        below the rank tolerance max(L, N) * spacing(lambda_[0]) are returned
        as 0. In the squared units of x.
    AIC, MDL, NEW : ndarray
        Akaike, minimum description length and Nadakuditi-Edelman criteria for
        k = 0, ..., min(N, L) - 1 signals (min(N, L),). Dimensionless.
    ENSTh : float
        Effective number of signals threshold relative to noisevar
        (dimensionless): 1 + sqrt(L/N) for 'bbp', (1 + sqrt(L/N))^2 for 'mp'.
    ENS : int
        Effective number of signals: the number of eigenvalues above
        noisevar * ENSTh.
    fhand : list
        The three matplotlib figures (empty unless plotted).

    Notes
    -----
    The criteria are computed on the r non-zero eigenvalues only (r, the rank
    of the covariance, is L for full-rank data with N > L), as an r-channel
    problem (n = r) with m = max(N, L) samples. For N > L this is the usual
    definition (r = L channels, N samples); with linearly dependent channels
    (e.g. the derived leads of a 12-lead ECG) r < L. For N <= L the covariance
    has at most N - 1 non-zero eigenvalues (the mean is removed); they are, up
    to a common factor, those of the N x N covariance with the roles of
    channels and samples exchanged, hence r channels and L samples (the
    criteria are scale-invariant). Entries k >= r are Inf (no non-zero
    eigenvalue left to test; never the minimum).

    ENS of pure white noise (zero sources, noisevar the true noise variance,
    mean over 500 realizations): with 'bbp' about 3.6, 1.6 and 6.2 for
    (L, N) = (19, 64), (8, 1000) and (32, 256); with 'mp' about 0.1 (the
    largest noise eigenvalue fluctuates around the edge on the Tracy-Widom
    scale).

    References
    ----------
    M. Wax and T. Kailath, "Detection of signals by information theoretic
    criteria," IEEE Transactions on Acoustics, Speech, and Signal Processing,
    vol. 33, no. 2, pp. 387-392, 1985, doi:10.1109/TASSP.1985.1164557.

    R. R. Nadakuditi and A. Edelman, "Sample eigenvalue based detection of
    high-dimensional signals in white noise using relatively few samples,"
    IEEE Transactions on Signal Processing, vol. 56, no. 7, pp. 2625-2638,
    2008, doi:10.1109/TSP.2008.917356.

    R. Sameni and C. Gouy-Pailler, "An iterative subspace denoising algorithm
    for removing electroencephalogram ocular artifacts," Journal of
    Neuroscience Methods, vol. 225, pp. 97-105, 2014.
    https://doi.org/10.1016/j.jneumeth.2014.01.024

    V. A. Marchenko and L. A. Pastur, "Distribution of eigenvalues for some
    sets of random matrices," Mathematics of the USSR-Sbornik, vol. 1, no. 4,
    pp. 457-483, 1967, doi:10.1070/SM1967v001n04ABEH001994.

    J. Baik, G. Ben Arous and S. Peche, "Phase transition of the largest
    eigenvalue for nonnull complex sample covariance matrices," The Annals of
    Probability, vol. 33, no. 5, pp. 1643-1697, 2005, doi:10.1214/009117905000000233.

    Examples
    --------
    Three sources mixed in 8 channels with unit-variance white noise:

    >>> rng = np.random.default_rng(0)
    >>> x = rng.standard_normal((8, 3)) @ rng.standard_normal((3, 2000)) + rng.standard_normal((8, 2000))
    >>> lam, AIC, MDL, NEW, ENSTh, ENS, _ = dimension_estimation(x, 1.0)
    >>> int(np.argmin(MDL))  # estimated number of signals
    3

    ENS with the Marchenko-Pastur edge (eigenvalues above the noise bulk):

    >>> ENS_mp = dimension_estimation(x, 1.0, False, "mp")[5]
    """
    ens_rule = "bbp" if ens_rule is None or ens_rule == "" else str(ens_rule).lower()
    if ens_rule not in ("bbp", "mp"):
        raise ValueError("ens_rule must be 'bbp' or 'mp'.")
    x = np.atleast_2d(np.asarray(x, dtype=float))
    L, N = x.shape
    # Eigenvalues of the sample covariance (normalized by N)
    lam = np.sort(np.linalg.eigvalsh(np.atleast_2d(np.cov(x, bias=True))))[::-1].copy()  # 2-D for L = 1
    # Numerically zero eigenvalues (rank tolerance as MATLAB's rank(); rounding makes some slightly
    # negative)
    lam[lam <= max(L, N) * np.spacing(max(lam[0], 0.0))] = 0.0
    P = min(N, L)
    AIC, MDL, NEW = np.full(P, np.inf), np.full(P, np.inf), np.full(P, np.inf)
    # Criteria on the r non-zero eigenvalues: an n-channel problem with m samples (n = L, m = N
    # for full-rank data with N > L; see Notes). k signals leave the n - k smallest eigenvalues to
    # the noise, which should then be equal.
    n = int(np.count_nonzero(lam > 0))
    m = max(N, L)
    for k in range(min(P, n)):
        tail = lam[k:n]
        # Geometric over arithmetic mean of the noise eigenvalues: 1 if they are all equal
        g = np.exp(np.mean(np.log(tail)))
        a = np.mean(tail)
        AIC[k] = -2 * (n - k) * m * np.log(g / a) + 2 * k * (2 * n - k)
        MDL[k] = -(n - k) * m * np.log(g / a) + 0.5 * k * (2 * n - k) * np.log(m)
        # Nadakuditi-Edelman statistic of the noise eigenvalues (beta = 1: real-valued data)
        beta = 1
        t = n * ((n - k) * np.sum(tail**2) / np.sum(tail) ** 2 - (1 + n / m)) - (2 / beta - 1) * n / m
        NEW[k] = beta / 4 * (m / n) ** 2 * t**2 + 2 * (k + 1)
    # Effective number of signals: eigenvalues above the scaled noise variance
    if ens_rule == "bbp":  # detectability (BBP) threshold, Sameni and Gouy-Pailler (2014)
        ENSTh = 1 + np.sqrt(L / N)
        th_label = r"$\delta^2(1 + \sqrt{N_c/T})$"
    else:  # Marchenko-Pastur upper edge of the white-noise eigenvalues
        ENSTh = (1 + np.sqrt(L / N)) ** 2
        th_label = r"$\delta^2(1 + \sqrt{N_c/T})^2$"
    ENS = int(np.sum(lam > noisevar * ENSTh))
    fhand = []
    if flagplot:
        import matplotlib.pyplot as plt

        nn = np.arange(1, P + 1)
        f1 = plt.figure()
        plt.plot(nn, np.log(lam[:P] / lam[0]), linewidth=3)
        plt.plot(nn, np.log(lam[:P] / lam[0]), "ro")
        plt.xlabel("n")
        plt.ylabel(r"$\log(\lambda_n/\lambda_1)$")
        plt.title("Normalized Eigenvalues")
        plt.grid(True)
        # AIC, MDL and NEW (index k for k signals)
        f2 = plt.figure()
        plt.plot(np.log(AIC), "-", linewidth=4, color="0.0", label="AIC")
        plt.plot(np.log(MDL), "-.", linewidth=4, color="0.6", label="MDL")
        plt.plot(np.log(NEW), "--", linewidth=4, color="0.3", label="NE")
        plt.grid(True)
        plt.legend()
        plt.xlabel("m")
        # Eigenvalues and the ENS threshold (channels normalized to a common noise variance)
        f3 = plt.figure()
        plt.plot(nn, lam[:P], linewidth=3, color="0.2")
        plt.plot(nn, lam[:P], ".", markersize=30, color="0.2")
        plt.plot(nn, np.full(P, noisevar * ENSTh), "--", linewidth=4, color="0.5")
        plt.text(round(max(nn) / 2), noisevar * ENSTh, th_label, fontsize=18)
        plt.yscale("log")
        plt.grid(True)
        plt.xlabel("$n$")
        plt.ylabel(r"$\log(l_n)$")
        fhand = [f1, f2, f3]
    return lam, AIC, MDL, NEW, ENSTh, ENS, fhand
