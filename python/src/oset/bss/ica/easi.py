"""
easi - Adaptive blind source separation with the EASI
(equivariant adaptive separation via independence) algorithm.

Revision History:
    2019: First release.
    2023: Added help and renamed from deprecated version EASI().
    2026: Python port; renamed easi (was easi_source_separation; no alias),
        the deprecated MATLAB EASI calls it.
    2026 (v5.1.0): Help: the initial matrix is drawn from the OSET random generator, seeded with
        oset.generic.random.rng (the help named np.random.seed, which has no effect on it).
    2026 (v5.1.0): Help: the address of the demo file the code was adapted from is marked as no
        longer online.

Authors:
    Reza Sameni, 2019-2026 (adapted from the EASI demo by Laheld and Cardoso)

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import randn


def easi(x, nsou, lambda_, nlintype):
    """Adaptive blind source separation with the EASI algorithm.

    Estimates a separation matrix ``B`` sample by sample, so that the outputs
    ``y[:, t] = B @ x[:, t]`` are white and as independent as possible. No
    prewhitening is needed: decorrelation and independence are enforced by a
    single serial (relative-gradient) update applied at every sample::

        G = (y y' - I) / (1 + lambda_ y'y)
            + (g(y) y' - y g(y)') / (1 + lambda_ |g(y)'y|)
        B <- B - lambda_ G B

    The symmetric term drives the output covariance toward the identity
    (whitening); the skew-symmetric term, built from a componentwise
    nonlinearity ``g``, cancels the higher-order dependence between the
    outputs. The denominators normalize the step so that large outputs (e.g.
    artifacts or QRS spikes) cannot make the update diverge. Because the update
    is multiplied by ``B`` on the right, the algorithm is equivariant: its
    behavior does not depend on the mixing matrix, only on the source
    distributions.

    The stability of each nonlinearity depends on the source distributions
    (Cardoso & Laheld, 1996): the cubic ``g`` (``nlintype = 1``) is stable for
    sub-Gaussian sources; the other options are alternatives kept from the
    original demo and should be validated on the data at hand. The algorithm
    is online, so it can track slowly varying mixtures (e.g. multichannel ECG
    with changing electrode contact) and converges after a number of samples
    that scales with ``1/lambda_``; the input can be repeated to obtain more
    iterations.

    Parameters
    ----------
    x : array_like
        Observed mixtures, shape (ncap, T): ncap channels by T samples (any amplitude unit, the
        same for all channels).
    nsou : int
        Number of sources to extract (``nsou <= ncap``).
    lambda_ : float
        Adaptation step (positive, e.g. 1e-3 to 1e-2). Larger values converge
        faster but with more misadjustment. (``lambda`` in MATLAB; renamed
        because ``lambda`` is a Python keyword.)
    nlintype : int
        Nonlinearity ``g`` applied componentwise, 1 to 8:

        1. ``y**3``
        2. ``0.1 * y**5``
        3. ``y * |y|``
        4. ``y * log(y**2)``
        5. ``-y`` for ``y**2 < 0.9``, else 0
        6. ``y / log(y**2)``
        7. ``-y / |y|`` (``-sign(y)``)
        8. ``-1 / y``

    Returns
    -------
    y : ndarray
        Separated sources, shape (nsou, T); ``y[:, t]`` is computed with the
        separation matrix available at sample t, so the first samples are not
        yet separated. Dimensionless: the algorithm drives their covariance toward the identity.
    B : ndarray
        Final separation matrix, shape (nsou, ncap; inverse units of x).
    conv : ndarray
        Spectral norm of the update matrix ``G`` at each sample, shape (T,);
        it decays toward a noise floor as the algorithm converges.

    Raises
    ------
    KeyError
        If ``nlintype`` is not in 1 to 8 (MATLAB errors with g undefined).

    Notes
    -----
    - ``B`` is initialized with normal draws from the OSET random generator (the
      MATLAB-compatible stream of ``oset.generic.random``; MATLAB uses ``randn``), not from
      NumPy's global generator, so the result depends on the state of that generator: call
      ``oset.generic.random.rng(seed)`` beforehand for reproducible runs (``np.random.seed``
      has no effect on it).
    - The sources are recovered up to permutation, sign and scale, as in any
      blind source separation method.
    - Types 4 and 6 to 8 divide by, or take the logarithm of, ``y**2`` and
      give inf or nan when an output is exactly zero (floating-point warnings
      are suppressed).

    References
    ----------
    J.-F. Cardoso and B. H. Laheld, "Equivariant adaptive source separation,"
    IEEE Transactions on Signal Processing, vol. 44, no. 12, pp. 3017-3030,
    1996, doi:10.1109/78.553476.

    B. Laheld and J.-F. Cardoso, "Adaptive source separation without
    prewhitening," Proc. EUSIPCO'94, pp. 183-186, Edinburgh, Sep. 1994.

    Adapted from the demo file
    http://bsp.teithe.gr/members/downloads/easidemo/easi_demo.m (no longer online).

    Examples
    --------
    Separate a square wave and uniform noise (both sub-Gaussian) from two
    mixtures; the data are repeated three times to let the update converge.

    >>> import numpy as np
    >>> from oset.generic.random import rng
    >>> rng(1)  # seeds the OSET generator, from which the initial matrix is drawn
    >>> t = np.arange(2000)
    >>> s = np.vstack([np.sign(np.sin(0.05 * t)), 3.4 * (np.random.default_rng(1).random(2000) - 0.5)])
    >>> x = np.array([[1, 0.6], [0.4, 1]]) @ s
    >>> y, B, conv = easi(np.tile(x, 3), 2, 0.005, 1)
    >>> y.shape
    (2, 6000)
    """
    x = np.atleast_2d(np.asarray(x, dtype=float))
    ncap, T = x.shape
    I = np.eye(nsou)
    B = randn(nsou, ncap)
    y = np.zeros((nsou, T))
    conv = np.zeros(T)
    # Types 4 and 6-8 may produce inf/nan at zero outputs, as in MATLAB.
    with np.errstate(all="ignore"):
        for t in range(T):
            yt = B @ x[:, t]  # separation with the current matrix
            y[:, t] = yt
            y2 = np.outer(yt, yt)  # instantaneous output covariance
            dy = np.diag(y2)
            # Componentwise nonlinearity g(y) that measures higher-order dependence
            g = _nonlinearity(nlintype, yt, dy)
            # Normalized relative gradient: the symmetric term whitens the outputs,
            # the skew-symmetric term (gy - gy') cancels their higher-order dependence;
            # the denominators bound the step for large outputs.
            gy = np.outer(g, yt)
            G = (y2 - I) / (1 + lambda_ * np.trace(y2)) + (gy - gy.T) / (1 + lambda_ * abs(g @ yt))
            # Equivariant (right-multiplied) update of the separation matrix
            B = B - lambda_ * G @ B
            conv[t] = np.linalg.norm(G, 2)  # spectral norm, as MATLAB norm(G)
    return y, B, conv


def _nonlinearity(nlintype, yt, dy):
    """Return the EASI nonlinearity g(y) of type ``nlintype`` (1-8).

    ``yt`` is the current output vector and ``dy = yt**2`` its squared
    entries; the cases match the MATLAB ``switch nlintype`` of ``easi.m``.
    Unknown types raise ``KeyError``.
    """
    if nlintype == 1:
        return dy * yt
    if nlintype == 2:
        return yt * (0.1 * dy) * dy
    if nlintype == 3:
        return yt * np.sqrt(dy)
    if nlintype == 4:
        return yt * np.log(dy)
    if nlintype == 5:
        return -yt * (dy < 0.9)
    if nlintype == 6:
        return yt / np.log(dy)
    if nlintype == 7:
        return -yt / np.sqrt(dy)
    if nlintype == 8:
        return -yt / dy
    raise KeyError(nlintype)
