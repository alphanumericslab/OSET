"""
vcg_gen_var_hr - Synthetic cardiac dipole/VCG with a beat-by-beat variable heart rate.

Revision History:
    2012: First release
    2023: Renamed from the deprecated version DipoleGenerator3
    2026: Python port
    2026: Phases wrapped with MATLAB's mod round-off (oset._compat.mmod: a remainder within
        round-off of 2*pi is 0) instead of np.mod

Authors:
    Reza Sameni, 2012-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import mmod, mround
from oset.ecg.modeling._common import kernel_derivative_sum, kernel_sum, wrap, xyz
from oset.ecg.modeling.vcg_gen_direct_sum import _gmm_xyz


def vcg_gen_var_hr(HR, fs, alpha, b, theta, theta0, method=None):
    """Synthetic cardiac dipole/VCG with a beat-by-beat variable heart rate.

    The cardiac dipole (the vectorcardiogram, VCG) is modelled as in Sameni et
    al. (2007), the three-dimensional extension of the dynamical ECG model of
    McSharry et al. (2003): each coordinate c = x, y, z is a sum of Gaussian
    kernels in the cardiac phase,

        c = sum_k alpha_k^c exp(-d_k^c^2 / (2 (b_k^c)^2)),
        d_k^c = mod(phi - theta_k^c + pi, 2 pi) - pi.

    Here the phase rotates at a rate that changes from beat to beat: beat k
    has the angular frequency w_k = 2 pi HR[k] / 60, so a heart rate series
    (e.g. an RR tachogram converted to BPM, with heart rate variability) is
    turned into a dipole whose beats follow it; the morphology is stretched
    with the beat length, as in Clifford et al. (2010). The first beat starts
    at theta0 and is completed up to the phase pi. Two implementations are
    provided:

    - 'MATRIX' (closed form, as in vcg_gen_direct_sum): beat k lasts
      round(60 fs / HR[k]) samples (the first beat only its remaining
      fraction (pi - theta0) / (2 pi)), the phase is the cumulative sum of the
      piecewise-constant w dt, and the Gaussian sums are evaluated directly
      at every sample.
    - 'LOOP' (state-space form, as in vcg_gen_state_space): the phase and the
      coordinates are integrated with the forward Euler method,
      c(n+1) = c(n) - dt sum_k w alpha_k / b_k^2 d_k(n) exp(-d_k(n)^2 / (2 b_k^2)),
      and HR advances to the next beat each time the phase wraps, until all
      beats are generated.

    Parameters
    ----------
    HR : array_like
        Heart rate of each beat in BPM (1-D, any orientation).
    fs : float
        Sampling frequency in Hz.
    alpha : dict
        Keys 'x', 'y', 'z': amplitudes of the Gaussian kernels of each
        dipole/VCG coordinate (signal units).
    b : dict
        Keys 'x', 'y', 'z': widths of the kernels (same lengths as alpha, STD
        in radians).
    theta : dict
        Keys 'x', 'y', 'z': centres of the kernels (same lengths as alpha,
        radians).
    theta0 : float
        Initial phase in radians, in [-pi, pi].
    method : {'MATRIX', 'LOOP'}, optional
        'MATRIX' (closed form) or 'LOOP' (Euler integration). Default 'MATRIX'.

    Returns
    -------
    vcg : dict
        Keys 'x', 'y', 'z': the dipole/VCG coordinates (1-D, the same length
        as phi; units of alpha).
    phi : ndarray
        Cardiac phase in radians, wrapped to [-pi, pi). Its length is set by
        HR: sum(round(60 fs / HR)) samples, the first beat shortened, in
        'MATRIX' mode, where phi[0] is one step after theta0; in 'LOOP' mode
        phi[0] = theta0 and the signal ends at the sample after the last
        phase wrap.

    Notes
    -----
    - In 'MATRIX' mode the beat lengths are rounded to whole samples, so the
      rate changes coincide with the phase wraps only approximately (within a
      fraction of a sample per beat).
    - 'LOOP' has the Euler integration error and no baseline restoring term;
      'MATRIX' is exact for the same phase.

    References
    ----------
    - Clifford, G. D., Nemati, S., & Sameni, R. (2010). An artificial vector
      model for generating abnormal electrocardiographic rhythms. Physiological
      Measurement, 31(5), 595-609. https://doi.org/10.1088/0967-3334/31/5/001
    - Sameni, R., Clifford, G. D., Jutten, C., & Shamsollahi, M. B. (2007).
      Multichannel ECG and noise modeling: application to maternal and
      fetal ECG signals. EURASIP Journal on Advances in Signal Processing,
      2007, 043407. https://doi.org/10.1155/2007/43407
    - McSharry, P. E., Clifford, G. D., Tarassenko, L., & Smith, L. A.
      (2003). A dynamical model for generating synthetic electrocardiogram
      signals. IEEE Transactions on Biomedical Engineering, 50(3), 289-294.
      https://doi.org/10.1109/TBME.2003.808805
    """
    method = method or "MATRIX"
    HR = np.asarray(HR, dtype=float).ravel()
    alpha, b, theta = xyz(alpha), xyz(b), xyz(theta)
    dt = 1 / fs
    if method == "LOOP":
        phi = [float(theta0)]
        out = {k: [] for k in "xyz"}
        # Forward-Euler integration, one sample per iteration; i is the current beat (0-based)
        i = 0
        while True:
            w = 2 * np.pi * HR[i] / 60  # angular frequency of beat i (rad/s)
            for k in "xyz":
                # Wrapped phase distances to the kernel centres of this coordinate
                d = wrap(phi[-1] - theta[k])
                # Initial value: the Gaussian sum at theta0
                if i == 0 and not out[k]:
                    out[k].append(kernel_sum(alpha[k], b[k], d))
                # dc/dt = -sum_k w alpha_k / b_k^2 d_k exp(-d_k^2 / (2 b_k^2))
                out[k].append(out[k][-1] - dt * kernel_derivative_sum(w, alpha[k], b[k], d))
            phi.append(wrap(phi[-1] + w * dt))
            # A phase wrap starts the next beat; stop after the last beat of HR
            if abs(phi[-1] - phi[-2]) > np.pi:
                i += 1
            if i >= len(HR):
                break
        return {k: np.asarray(v) for k, v in out.items()}, np.asarray(phi)
    if method != "MATRIX":
        raise ValueError("Undefined implementation method")
    # Closed form: beat lengths in samples; the first beat only covers the phase from theta0 to pi
    w = 2 * np.pi * HR / 60  # angular frequency of each beat (rad/s)
    spb = mround(fs / (HR / 60)).astype(int)
    spb[0] = int(mround((1 - (theta0 + np.pi) / (2 * np.pi)) * spb[0]))
    cumlen = np.cumsum(spb)
    # Piecewise-constant angular frequency, one value per sample
    N = int(np.sum(spb))
    ww = np.zeros(N)
    ww[:cumlen[0]] = w[0]
    for i in range(1, len(w)):
        ww[cumlen[i - 1]:cumlen[i]] = w[i]
    ww[cumlen[-1] - 1:] = w[-1]
    # Phase accumulated from theta0 and wrapped to [-pi, pi); the first sample is one step after theta0
    phi = np.cumsum(np.concatenate([[theta0 + np.pi], ww * dt]))
    phi = (mmod(phi, 2 * np.pi) - np.pi)[1:]
    return _gmm_xyz(phi, alpha, b, theta), phi
