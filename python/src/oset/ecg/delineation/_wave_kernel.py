"""
_wave_kernel - Private kernels of the half-wave models (half_gaussian_bounds, model_curve): the half-Gaussian and the
half raised cosine, and the clip of the sigmoid's exponent.

Revision History:
    2026: First release (ecg-diagnosis project, in half_gaussian_bounds); own module when moved to OSET, shared by
        half_gaussian_bounds and model_curve.

Authors:
    Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

#: unitless: the exponent of the sigmoid is clipped to +/- this (exp overflow guard; the sigmoid is 0 or 1 beyond it)
EXP_CLIP = 50


def _kernel(t, s, shape):
    """Unit-amplitude half-wave kernel g(t; s), 1 at t = 0, of half_gaussian_bounds and model_curve.

    Each side of an ECG wave is modelled by a half kernel scaled to the wave's amplitude; the two shapes give a smooth
    infinite-support model or a compact-support one whose end is reached at a finite time.

    "hann": the raised cosine (1 + cos(pi t / s)) / 2 for |t| < s and 0 beyond (finite support: it reaches its level
    at |t| = s); otherwise the Gaussian exp(-t^2 / (2 s^2)). `t` (samples from the centre) and `s` (width or support,
    samples) broadcast against each other, so a grid of widths is evaluated at once.

    Parameters
    ----------
    t : array_like
        Time from the centre (samples).
    s : array_like
        Width or support (samples), broadcast against `t`.
    shape : {"gauss", "hann"}
        Kernel shape; any value other than "hann" gives the Gaussian.

    Returns
    -------
    g : ndarray
        The kernel, of the broadcast shape of `t` and `s`.
    """
    # The clip keeps the cosine's argument in [-pi, pi]; the samples beyond the support are set to 0 by the mask.
    if shape == "hann":
        return np.where(np.abs(t) < s, 0.5 * (1.0 + np.cos(np.pi * np.clip(t / s, -1.0, 1.0))), 0.0)
    return np.exp(-0.5 * (t / s) ** 2)  # the Gaussian exp(-t^2 / (2 s^2)) by design
