"""
colored_noise_gen - Generate Gaussian noise with a 1/f^beta power spectrum.

Revision History:
    2006: First release
    2023: Documented and renamed from deprecated version ColoredNoise
    2026: Python implementation
    2026: The complex DFT is divided by f^(beta/2) (was sqrt(DFT^2 / f^beta), which folded the
        phases and made the noise non-stationary): a stationary Gaussian 1/f^beta process;
        seeded outputs change

Authors:
    Reza Sameni, 2006-2026

Reference:
    Sameni, R., Clifford, G. D., Jutten, C., & Shamsollahi, M. B. (2007). Multichannel ECG
    and noise modeling: application to maternal and fetal ECG signals. EURASIP Journal on
    Advances in Signal Processing, 2007(1), doi:10.1155/2007/43407.
    Timmer, J., & Koenig, M. (1995). On generating power law noise. Astronomy and
    Astrophysics, 300, 707-710.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import randn, std


def colored_noise_gen(sd, Len, fs, beta):
    """Generate Gaussian noise with a 1/f^beta power spectrum.

    Colored noise is obtained by shaping white Gaussian noise in the frequency domain. The DFT
    of a white noise sequence is divided by f^(beta/2) at every nonzero frequency f, so that
    the power spectral density of the result is proportional to 1/f^beta (beta = 0: white,
    beta = 1: pink or flicker noise, beta = 2: brown or random-walk-like noise); the DC bin is
    left unchanged. The complex DFT is divided by the real, positive f^(beta/2), so that each
    bin keeps the random (uniform) phase of the white noise and the Hermitian symmetry of a
    real signal: the result is a stationary Gaussian process with power spectrum proportional
    to 1/f^beta (Timmer and Koenig, 1995). The inverse DFT gives the time-domain realization;
    a central segment of the requested length is kept, so the output is not forced to be
    periodic, and it is normalized to zero mean and standard deviation ``sd``. Such noises
    model the low-frequency background activity and drifts of biosignal recordings.

    Parameters
    ----------
    sd : float
        Standard deviation of the noise, in the units of the output (e.g. mV).
    Len : int
        Number of samples.
    fs : float
        Sampling frequency (Hz). It has no effect on the output: it only scales the frequency
        axis, i.e. the spectrum by a constant, which the final normalization to ``sd``
        removes.
    beta : float
        Spectral exponent: the power spectrum is proportional to 1/f^beta (0 is white noise).

    Returns
    -------
    n : ndarray
        Colored noise vector of ``Len`` samples in the units of ``sd``, with zero mean and
        sample standard deviation ``sd`` (N-1 normalization, as MATLAB ``std``).

    Notes
    -----
    The DFT length is about 1.1 ``Len``, rounded up to the next multiple of 4 strictly above
    it; the excess samples are discarded at both ends. The random numbers come from the OSET
    generator (``oset._compat.randn``): set ``oset.generic.random.rng`` beforehand for a
    reproducible realization (the stream is NumPy's, not MATLAB's).

    The realizations are stationary: over an ensemble, the mean is zero and the variance is
    the same at every sample (before the final per-realization normalization). Up to 2026 the
    shaped DFT was computed as sqrt(DFT^2 / f^beta), which folded each bin's phase into
    (-pi/2, pi/2] and gave a non-stationary process (ensemble mean peaking at both ends, about
    0.4 ``sd`` for beta = 1 and 1.1 ``sd`` for beta = 2).

    Examples
    --------
    10 s of pink noise (beta = 1) at 500 Hz, standard deviation 0.05 mV:

    >>> n = colored_noise_gen(0.05, 10 * 500, 500, 1)
    >>> n.shape
    (5000,)
    """
    Len = int(Len)
    # DFT length: 10% longer than the output (the excess is cut at both ends), rounded up to a
    # multiple of 4
    length = Len + int(np.ceil(Len / 10))
    length = length + (4 - length % 4)
    half = int(np.ceil(length / 2))
    s = sd * randn(length)  # white noise
    # DFT of the white noise (complex: the random phases are kept)
    S = np.fft.fft(s, length).astype(complex)
    f = np.arange(length) * fs / length
    # Divide the positive- and (mirrored) negative-frequency bins by the real f^(beta/2),
    # leaving DC intact, so that the amplitude spectrum falls as f^(-beta/2) and the power
    # spectrum as f^(-beta); the phases and the Hermitian symmetry are unchanged
    S[1:half + 1] = S[1:half + 1] / f[1:half + 1] ** (beta / 2)
    S[half + 1:length] = S[half + 1:length] / f[half - 1:0:-1] ** (beta / 2)
    # Back to the time domain (the shaped spectrum is Hermitian; real part kept against round-off)
    n = np.real(np.fft.ifft(S, length))
    # Keep Len samples centered in the realization (MATLAB 1-based start minus 1)
    n = n[half - int(np.ceil(Len / 2)) - 1:half + Len // 2 - 1]
    # Zero mean and standard deviation sd (removes the effect of fs and of the DFT scaling)
    return sd * (n - np.mean(n)) / std(n)
