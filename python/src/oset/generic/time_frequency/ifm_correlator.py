"""
ifm_correlator - Instantaneous frequency deviation by a square-law lagged-correlation (IFM)
discriminator.

Revision History:
    2019: First release
    2023: Renamed from deprecated version IFMCorrelator()
    2026: Python implementation
    2026: All eight square-law terms of the lag product (four were missing, which left a
        bias oscillating at 2|f_x - f0|); docstring: the output is the deviation f0 - f_x
        normalized by the sampling frequency (it was described as the instantaneous
        frequency), units of f0, BW and tau stated

Authors:
    Reza Sameni, 2019-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.generic.filters.lp_filter_zero_phase import lp_filter_zero_phase


def ifm_correlator(x, f0, BW, tau):
    """Instantaneous frequency deviation by a square-law lagged-correlation (IFM) discriminator.

    Estimates, sample by sample, how far the instantaneous frequency ``f_x`` of a
    narrow-band component of ``x`` lies from a reference frequency ``f0``. The signal is
    mixed down to complex baseband around ``f0``, and the phase advance of the baseband
    over ``tau`` samples, ``2 pi (f_x - f0) tau``, is read from the lag product
    ``z(n + tau) z*(n)``. As in an instantaneous frequency measurement (IFM) receiver, the
    real and imaginary parts of the lag product are formed from squared sums and
    differences only (square-law detection), then smoothed and combined by ``atan2``. A
    typical biosignal use is tracking the exact powerline frequency (50 or 60 Hz) in an
    ECG recording, e.g. to tune a notch filter or a mains canceller.

    Parameters
    ----------
    x : array_like
        Input signal (vector, any orientation).
    f0 : float
        Reference frequency (frequency of the local oscillator), normalized by the
        sampling frequency (cycles per sample), e.g. ``50 / fs``.
    BW : float
        -3 dB cut-off frequency of the zero-phase low-pass filters
        (``lp_filter_zero_phase``), normalized by the sampling frequency; must exceed
        ``|f0 - f_x|``.
    tau : int
        Time lag in samples (positive integer).

    Returns
    -------
    f : ndarray
        Estimated deviation ``f0 - f_x`` of the reference from the instantaneous
        frequency of ``x``, normalized by the sampling frequency (1-D, ``len(x)``). The
        instantaneous frequency in Hz is ``(f0 - f) * fs``. Example: for a 50.3 Hz
        sinusoid and ``f0 = 50 / fs`` the output is about ``-0.3 / fs``.

    Notes
    -----
    Method:

    1. Mix-down: ``x`` is multiplied by the local oscillator ``exp(-j 2 pi f0 n)`` and
       low-pass filtered with cut-off ``BW``, which keeps the component near ``f0`` and
       removes the image at ``f_x + f0``. This gives the complex baseband
       ``z = z_i + j z_q``, rotating at ``f_x - f0``.
    2. Lag product: ``z(n + tau) z*(n)`` has the phase ``2 pi (f_x - f0) tau``,
       independent of the signal amplitude.
    3. Square-law detection: with ``a = z_i(n + tau)``, ``b = z_q(n + tau)``,
       ``c = z_i(n)``, ``d = z_q(n)``, the identities
       ``(b+d)^2 + (a+c)^2 - (b-d)^2 - (a-c)^2 = 4(ac + bd)`` and
       ``(b-c)^2 + (a+d)^2 - (a-d)^2 - (b+c)^2 = -4(bc - ad)`` give the real and
       imaginary parts of the lag product from eight squared terms. The squared terms are
       low-pass filtered by ``lp`` (``lp_filter_zero_phase`` with cut-off ``BW``) before
       the differences::

           E = lp((zq_lag - zi)^2 + (zi_lag + zq)^2) - lp((zi_lag - zq)^2 + (zq_lag + zi)^2)
             = -4 lp(Im{z(n + tau) z*(n)})
           F = lp((zq_lag + zq)^2 + (zi_lag + zi)^2) - lp((zq_lag - zq)^2 + (zi_lag - zi)^2)
             = 4 lp(Re{z(n + tau) z*(n)})

       All eight terms are needed: with only one square of each pair, ``E`` and ``F``
       keep the I/Q power differences ``z_i^2 - z_q^2`` (of ``z(n)`` and ``z(n + tau)``),
       which oscillate at ``2|f_x - f0|``.
    4. ``f = atan2(E, F) / (2 pi tau) = f0 - f_x`` (the minus sign of ``E`` sets the
       deviation convention).

    The deviation is unambiguous for ``|f0 - f_x| < 1 / (2 tau)``; a larger ``tau``
    gives a finer resolution but a narrower range. The last ``tau`` samples use a
    zero-padded lagged signal and are not valid; the first and last samples are also
    affected by the transients of the zero-phase filters.

    Related reading (the code implements the general square-law delay-line discriminator
    principle, not the exact circuit of this book): J. Tsui and C.-H. Cheng, Digital
    Techniques for Wideband Receivers, 3rd ed. SciTech Publishing, 2016.
    """
    x = np.asarray(x, dtype=float).ravel()
    n = np.arange(len(x))
    # Mix-down by the quadrature local oscillator exp(-j 2 pi f0 n), then low-pass filtering:
    # keeps the baseband z = z_i + j z_q (rotating at f_x - f0) and removes the image at f_x + f0
    z_i = lp_filter_zero_phase(x * np.cos(2 * np.pi * f0 * n), BW)
    z_q = lp_filter_zero_phase(x * -np.sin(2 * np.pi * f0 * n), BW)
    # Lagged baseband z(n + tau); the last tau samples are zero-padded (invalid output there)
    z_i_lag = np.concatenate([z_i[tau:], np.zeros(tau)])
    z_q_lag = np.concatenate([z_q[tau:], np.zeros(tau)])
    # Square-law detection: each pair of squares is a squared magnitude of a sum or difference
    # of z(n + tau) and a rotated z(n); the differences cancel the magnitude terms and leave the
    # imaginary (E = -4 Im) and real (F = 4 Re) parts of the lag product z(n + tau) z*(n),
    # smoothed by lp
    E = lp_filter_zero_phase((z_q_lag - z_i) ** 2 + (z_i_lag + z_q) ** 2, BW) - lp_filter_zero_phase(
        (z_i_lag - z_q) ** 2 + (z_q_lag + z_i) ** 2, BW
    )
    F = lp_filter_zero_phase((z_q_lag + z_q) ** 2 + (z_i_lag + z_i) ** 2, BW) - lp_filter_zero_phase(
        (z_q_lag - z_q) ** 2 + (z_i_lag - z_i) ** 2, BW
    )
    # Phase of the lag product over the lag: -(f_x - f0) = f0 - f_x, normalized by fs
    return np.arctan2(E, F) / (2 * np.pi * tau)
