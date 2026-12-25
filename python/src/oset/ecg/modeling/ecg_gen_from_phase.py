"""
ecg_gen_from_phase - Synthetic ECG from a cardiac phase signal using a Gaussian mixture model.

Revision History:
    2006: First release
    2023: Documented and renamed from deprecated version ECGModel
    2026: Python port
    2026: Phase distance fully wrapped (mod) so kernels near +-pi continue across the beat
        boundary; the legacy rem cut them at the phase wrap

Authors:
    Reza Sameni, 2006-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.ecg.modeling._common import gmm_params, wrap


def ecg_gen_from_phase(params, phase):
    """Synthetic ECG from a cardiac phase signal using a Gaussian mixture model.

    Each ECG wave (P, Q, R, S, T) is modelled as a Gaussian kernel in the
    cardiac phase domain, as in the dynamical ECG model of McSharry et al.
    (2003). Given a phase signal phase(n) in [-pi, pi] (0 at the R-peaks,
    e.g. from phase_calculator), the synthetic ECG is

        x(n) = sum_k alpha_k exp(-d_k(n)^2 / (2 b_k^2)),
        d_k(n) = mod(phase(n) - theta_k + pi, 2 pi) - pi,

    where alpha_k, b_k and theta_k are the amplitude, width (STD, radians)
    and centre (radians) of kernel k. Because the model is driven by the
    phase, every beat is stretched or compressed to the local RR interval of
    the reference ECG. Typical use: rebuild an ECG from the parameters fitted
    to a beat by ecg_beat_fitter_gmm, or generate a reference signal aligned
    with a recorded ECG.

    Parameters
    ----------
    params : dict or array_like
        Kernel parameters: a dict with keys 'alpha' (amplitudes, signal
        units), 'b' (widths, STD in radians) and 'theta' (centres in
        radians), each of length L, or the flat vector [alpha, b, theta] of
        length 3L.
    phase : array_like
        Cardiac phase in radians, in [-pi, pi] (any shape), e.g. from
        phase_calculator.

    Returns
    -------
    x : ndarray
        Synthetic ECG, the same shape as phase (units of alpha).

    Notes
    -----
    The phase distance d_k is fully wrapped to [-pi, pi) (MATLAB's mod), as in
    ecg_gen_gmm and the VCG generators: the model is 2 pi-periodic in the
    phase, so a kernel centred near +pi (e.g. a wide T-wave kernel) continues
    across the beat boundary into the start of the next beat, and the
    synthetic ECG is continuous at the phase wrap.

    References
    ----------
    - McSharry, P. E., Clifford, G. D., Tarassenko, L., & Smith, L. A. (2003).
      A dynamical model for generating synthetic electrocardiogram signals.
      IEEE Transactions on Biomedical Engineering, 50(3), 289-294.
      https://doi.org/10.1109/TBME.2003.808805
    - Sameni, R., Clifford, G. D., Jutten, C., & Shamsollahi, M. B. (2007).
      Multichannel ECG and noise modeling: application to maternal and
      fetal ECG signals. EURASIP Journal on Advances in Signal Processing,
      2007, 043407. https://doi.org/10.1155/2007/43407
    """
    alpha, b, theta = gmm_params(params)
    phase = np.asarray(phase, dtype=float)
    # Sum of the Gaussian kernels evaluated at the phase distances
    x = np.zeros_like(phase)
    for a, bj, th in zip(alpha, b, theta):
        # Phase distance to the kernel centre, wrapped to [-pi, pi) (MATLAB mod)
        dtheta = wrap(phase - th)
        x = x + a * np.exp(-dtheta ** 2 / (2 * bj ** 2))
    return x
