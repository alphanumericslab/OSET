"""
gaus_fit_log_poly - Closed-form fit of one Gaussian kernel, from a parabola fitted to the
logarithm of the samples.

Revision History:
    2021: First release.
    2026 (v5.1.0): First version in OSET: the logarithm of the samples is fitted (an offset of 3
        was added to them, which biased the three parameters); iteratively reweighted
        regression (Guo, 2011) on the samples of the wave above a fraction of its peak.

Authors:
    Davood Fattahi, 2021
    Reza Sameni, 2026: update

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def gaus_fit_log_poly(t, x, threshold=0.2, num_iter=5):
    """Closed-form fit of one Gaussian kernel, from a parabola fitted to the logarithm of the samples.

    The logarithm of a Gaussian kernel is a parabola,

        log(a exp(-(t - c)^2 / (2 b^2))) = c0 + c1 t + c2 t^2,
        b = sqrt(-1 / (2 c2)),   c = -c1 / (2 c2),   a = exp(c0 - c1^2 / (4 c2)),

    so the amplitude a, width b and center c follow from a linear least-squares fit of the
    logarithm of the samples, without an initial guess or iterations of a nonlinear solver
    (Caruana et al., 1986). The logarithm amplifies the noise of the small samples; the
    regression is therefore weighted by the squared samples and repeated with the squared values
    of the fitted kernel as weights (Guo, 2011), and only the samples of the wave above a
    fraction of its peak are used. The result is a fast estimate of a well-sampled wave (for
    example a T or P wave on a removed baseline), or the starting point of the maximum-likelihood
    fit gaus_fit.

    Parameters
    ----------
    t : array_like
        Sample times (vector, any orientation; any time unit).
    x : array_like
        Samples of one positive or negative wave on a zero baseline (vector, same length as t;
        any amplitude unit). The polarity is that of the sample of largest magnitude.
    threshold : float, optional
        Fraction of the peak, in [0, 1): the fit uses the consecutive samples around the peak
        that exceed threshold times the peak. Default 0.2.
    num_iter : int, optional
        Number of weighted regressions, >= 1 (1: weights from the samples only). Default 5.

    Returns
    -------
    p : ndarray
        [a, b, c] (1-D): amplitude a (units of x, signed), width b (standard deviation) and
        center c (units of t), as the parameters of gaus_val. NaN when fewer than three samples
        exceed the threshold or the samples are not concave (no Gaussian fits them).

    Raises
    ------
    ValueError
        If t and x do not have the same length, threshold is outside [0, 1) or num_iter is not
        a positive integer.

    Notes
    -----
    The estimate is biased when the wave stands on an offset or overlaps another wave, and its
    variance is above the Cramer-Rao bound, which the least-squares fit gaus_fit reaches at a
    high signal-to-noise ratio.

    The MATLAB gaus_fit_log_poly gives the same results (as a 3 x 1 column).

    References
    ----------
    R. A. Caruana, R. B. Searle, T. Heller and S. I. Shupack, "Fast algorithm for the resolution
    of spectra," Analytical Chemistry, vol. 58, no. 6, pp. 1162-1167, 1986,
    doi:10.1021/ac00297a041.

    H. Guo, "A simple algorithm for fitting a Gaussian function," IEEE Signal Processing
    Magazine, vol. 28, no. 5, pp. 134-137, 2011, doi:10.1109/MSP.2011.941846.

    Examples
    --------
    >>> import numpy as np
    >>> t = np.arange(200) / 500
    >>> x = 0.3 * np.exp(-(t - 0.2) ** 2 / (2 * 0.04 ** 2))
    >>> np.round(gaus_fit_log_poly(t, x), 6)
    array([0.3 , 0.04, 0.2 ])
    """
    t = np.asarray(t, dtype=float).ravel()
    x = np.asarray(x, dtype=float).ravel()
    if t.size != x.size:
        raise ValueError("t and x should have the same length.")
    if not 0 <= threshold < 1:
        raise ValueError("threshold should be in [0, 1).")
    if num_iter != np.round(num_iter) or num_iter < 1:
        raise ValueError("num_iter should be a positive integer.")
    nan = np.full(3, np.nan)
    if x.size < 3 or not np.all(np.isfinite(x)) or not np.all(np.isfinite(t)):
        return nan

    # Work on a positive wave
    peak = int(np.argmax(np.abs(x)))
    sign = 1.0 if x[peak] >= 0 else -1.0
    y = sign * x
    if y[peak] <= 0:
        return nan

    # Consecutive samples around the peak above the threshold: the tails, where the logarithm
    # amplifies the noise (or does not exist), and the neighboring waves are left out
    above = y > threshold * y[peak]
    first = peak
    while first > 0 and above[first - 1]:
        first -= 1
    last = peak
    while last < y.size - 1 and above[last + 1]:
        last += 1
    if last - first + 1 < 3:
        return nan
    y = y[first:last + 1]

    # Centered and scaled time, for a well-conditioned regression
    t0 = t[first:last + 1].mean()
    scale = np.ptp(t[first:last + 1])
    if not scale > 0:
        return nan
    tn = (t[first:last + 1] - t0) / scale
    log_y = np.log(y)
    basis = np.column_stack([np.ones_like(tn), tn, tn ** 2])

    # The noise of log(y) has a standard deviation proportional to 1 / y: weight the residuals
    # by the amplitude, first of the samples, then of the fitted kernel
    weight = y
    for _ in range(int(num_iter)):
        c = np.linalg.lstsq(basis * weight[:, None], log_y * weight, rcond=None)[0]
        if not c[2] < 0:
            return nan  # a Gaussian needs a downward parabola
        weight = np.exp(basis @ c)

    # Amplitude, width and center from the parabola coefficients, back in the units of t
    amplitude = sign * np.exp(c[0] - c[1] ** 2 / (4 * c[2]))
    width = scale * np.sqrt(-0.5 / c[2])
    center = t0 - scale * c[1] / (2 * c[2])
    return np.array([amplitude, width, center])
