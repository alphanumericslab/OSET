"""
adaptive_filter_lms - LMS adaptive noise canceller / line enhancer with a delayed self-reference.

Revision History:
    2007: First release.
    2018: Updated.
    2023: Renamed from deprecated version AdaptiveFilter().
    2026: Renamed from adaptive_filter (purpose-based names; the MATLAB name adaptive_filter
        remains as a deprecated wrapper).
    2026: Fixed the reference indexing: tap k now sees x[i - delay - k]; it saw
        x[i - delay - taps + 1 - k], an effective delay of delay + taps - 1 (the old results are
        those of delay + taps - 1 with the new code).
    2026: Python version rewritten from the MATLAB code.

Authors:
    Reza Sameni, 2007-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def adaptive_filter_lms(x, delay, taps, mu):
    """LMS adaptive noise canceller / line enhancer with a delayed self-reference.

    Adapts an L-tap FIR filter, sample by sample with the least-mean-squares
    (LMS) rule, to predict the signal from its own past delayed by ``delay``
    samples (Widrow et al., 1975). At sample i (0-based) the filter output is::

        n[i] = sum_k w[k] * x[i - delay - k],   k = 0, ..., L-1
        e[i] = x[i] - n[i]

    and the weights follow the steepest descent of e[i]**2::

        w <- w + 2*mu*e[i]*[x[i - delay], x[i - delay - 1], ..., x[i - delay - L + 1]]

    The delay decorrelates the broadband part of x from the reference while
    the periodic (narrowband) part stays correlated with it. The filter
    therefore learns to predict only the periodic component: ``n`` is the
    periodic part and ``e`` the unpredictable (broadband) part. Typical uses are
    removing powerline or other periodic interference from a biosignal, or
    enhancing a periodic component buried in broadband noise.

    Modes of operation:

    - Noise canceller (signal in periodic noise): ``e`` = output (cleaned
      signal), ``n`` = periodic noise estimate.
    - Adaptive line enhancer (periodic signal in noise): ``e`` = noise, ``n`` =
      output (enhanced periodic signal).

    Parameters
    ----------
    x : array_like
        Input signal (vector, any orientation; any amplitude unit).
    delay : int
        Delay of the reference signal (the signal itself), in samples, >= 0.
        It should exceed the correlation length of the broadband part;
        ``delay = 0`` makes the filter reproduce x itself.
    taps : int
        Number of filter taps L (positive).
    mu : float
        Adaptation rate (step size, positive; units of 1/x^2, since the weights are
        dimensionless). Larger values track faster with more misadjustment; mu must be small
        with respect to 1/(L * power of x) for the update to remain stable, so the same mu adapts
        differently to the same record in another amplitude unit.

    Returns
    -------
    e : ndarray
        Residual ``x - n``, 1-D, same length and units as x.
    n : ndarray
        Filter output, the prediction of x from the delayed reference, 1-D,
        same length and units as x.

    Notes
    -----
    - Samples before the start of the record (index < 0) are taken as zero.
    - The weights start at ones, not zeros, so the first output samples carry
      a transient of the order of the sum of L reference samples until the
      weights adapt.

    References
    ----------
    B. Widrow, J. R. Glover, J. M. McCool, J. Kaunitz, C. S. Williams,
    R. H. Hearn, J. R. Zeidler, E. Dong and R. C. Goodlin, "Adaptive noise
    cancelling: Principles and applications," Proceedings of the IEEE,
    vol. 63, no. 12, pp. 1692-1716, 1975, doi:10.1109/PROC.1975.10036.

    Examples
    --------
    Separate a 50 Hz interference (``n``) from broadband noise (``e``):

    >>> fs = 500; t = np.arange(10 * fs) / fs
    >>> x = 0.5 * np.sin(2 * np.pi * 50 * t) + 0.1 * np.random.randn(t.size)
    >>> e, n = adaptive_filter_lms(x, 5, 20, 1e-3)
    """
    x = np.asarray(x, dtype=float).ravel()  # the signal as a vector
    T = x.size
    # Delayed reference, zero-padded so that xref[m] = x[m - delay - taps + 1]: the L taps of
    # every sample then index inside it (zero before the start)
    xref = np.concatenate((np.zeros(delay + taps - 1), x[:max(T - delay, 0)]))
    w = np.ones(taps)  # initial weights: all ones

    n = np.zeros(T)  # filter output (the periodic part)
    e = np.zeros(T)  # residual

    # Sample-by-sample LMS: predict, compute the error, step along -grad(e[i]**2)
    for i in range(T):
        xr = xref[i:i + taps][::-1]  # [x[i-delay], x[i-delay-1], ..., x[i-delay-taps+1]]
        n[i] = w @ xr  # prediction from the delayed reference
        e[i] = x[i] - n[i]  # residual (cleaned signal or broadband noise)
        w = w + 2 * mu * e[i] * xr  # LMS weight update
    return e, n
