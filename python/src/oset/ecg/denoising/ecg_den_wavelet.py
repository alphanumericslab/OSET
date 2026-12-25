"""
ecg_den_wavelet - Wavelet ECG denoiser combining multiple wavelet denoising configurations by
median or mean.

Revision History:
    2023: First release (MATLAB)
    2026: Python port (MATLAB wden equivalent with MATLAB's wavelet filters)

Authors:
    Reza Sameni, 2023-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import wden

_DEFAULTS = {
    "TPTR": ["rigrsure"],
    "SORH": ["s"],
    "SCAL": ["sln"],
    "WLEVELS": [5, 7, 9],
    "WNAME": ["coif2", "coif3", "coif4", "coif5", "sym5", "sym6", "sym7", "sym8", "db2"],
}


def _as_list(v):
    """A string as a one-element list; any other scalar or array as a flat list."""
    if isinstance(v, str):
        return [v]
    return list(np.ravel(v)) if not isinstance(v, (list, tuple)) else list(v)


def ecg_den_wavelet(x, params=None):
    """Wavelet ECG denoiser using the median (or mean) of multiple wavelet denoising configurations.

    Each channel is denoised by wavelet shrinkage (MATLAB wden): the signal is decomposed by the
    discrete wavelet transform, the detail coefficients are thresholded (threshold rule TPTR, soft
    or hard thresholding SORH, noise level rescaling SCAL) and the signal is reconstructed. The
    result of a single configuration depends on the wavelet and on the decomposition depth, and
    each choice favors some ECG waves (sharp QRS complexes versus smooth P and T waves). The
    function therefore runs every combination of the given rules, levels and wavelets and combines
    the outputs sample by sample: the median (a robust "majority vote" that rejects outlying
    configurations) and the mean.

    Parameters
    ----------
    x : array_like
        Input ECG (channels x samples), or a vector (any amplitude unit).
    params : dict, optional
        Denoising parameters (missing keys take the defaults; a single string is accepted for a
        list):

        - 'TPTR': threshold selection rules (default ['rigrsure']).
        - 'SORH': soft ('s') or hard ('h') thresholding (default ['s']).
        - 'SCAL': threshold rescaling modes (default ['sln'], rescaling by a noise level estimated
          at the first level).
        - 'WLEVELS': wavelet decomposition levels (default [5, 7, 9]).
        - 'WNAME': wavelet names (default ['coif2', 'coif3', 'coif4', 'coif5', 'sym5', 'sym6',
          'sym7', 'sym8', 'db2']).

    Returns
    -------
    y_med : ndarray
        Denoised ECG, the sample-wise median of the wavelet denoising outputs (shape and units of ``x``).
    y_mean : ndarray
        Denoised ECG, the sample-wise mean of the wavelet denoising outputs (shape and units of ``x``).

    Notes
    -----
    The default setting runs 27 configurations (3 levels x 9 wavelets) per channel; the
    decomposition levels should be supported by the signal length.

    References
    ----------
    The default parameters were found to outperform other wavelet configurations over multiple ECG
    datasets. Read more: Sameni, R. (2017). Online filtering using piecewise smoothness priors:
    Application to normal and abnormal electrocardiogram denoising. Signal Processing, 133, 52-63.
    https://doi.org/10.1016/j.sigpro.2016.10.019

    Examples
    --------
    Default configurations, then hard thresholding with two wavelets only:

    >>> y = ecg_den_wavelet(ecg_noisy)[0]  # doctest: +SKIP
    >>> y_hard = ecg_den_wavelet(ecg_noisy, {"SORH": "h", "WNAME": ["sym8", "coif4"]})[0]  # doctest: +SKIP
    """
    p = {k: _as_list(v) for k, v in _DEFAULTS.items()}
    for k, v in (params or {}).items():
        if k in p:
            p[k] = _as_list(v)
    x = np.asarray(x, dtype=float)
    x2 = np.atleast_2d(x)
    y_med = np.zeros_like(x2)
    y_mean = np.zeros_like(x2)
    for ch in range(x2.shape[0]):
        # Every configuration, then the sample-wise median and mean
        outs = [wden(x2[ch], t, s, c, int(lev), w)
                for t in p["TPTR"] for s in p["SORH"] for c in p["SCAL"]
                for lev in p["WLEVELS"] for w in p["WNAME"]]
        stack = np.vstack(outs)
        y_med[ch] = np.nanmedian(stack, axis=0)
        y_mean[ch] = np.nanmean(stack, axis=0)
    return y_med.reshape(x.shape), y_mean.reshape(x.shape)
