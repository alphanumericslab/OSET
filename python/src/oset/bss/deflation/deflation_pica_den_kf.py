"""
deflation_pica_den_kf - Cardiac (e.g. maternal ECG) signal suppression from multichannel recordings by
deflation, using periodic component analysis and extended Kalman smoothing.

Revision History:
    2019: First release (MATLAB PeriodicDeflDecompositionKF)
    2026: Python port, named deflation_pica_den_kf (oset.bss.deflation). New fitter input (None for
        'gui'): automatic fit ('auto') or non-interactive fit from ecg_beat_fitter_gmm_gui options.
        The smoother windows are required inputs in seconds (innov_wlen_s, r_adapt_wlen_s; were
        fixed at 0.5 s). Optional initial state X0 and covariance P0 (defaults unchanged). An error
        is raised when the number of Gaussian kernel parameters is not a multiple of 3. Shared
        generalized eigenvalue decomposition gevd_spd (B regularized when it is not positive
        definite; results unchanged otherwise).
    2026: Deterministic signs of the periodic components (the entry of largest magnitude of each
        row of W is positive), so that MATLAB and Python give identical results.
    2026: A and B are averages over the reference samples (they were the sums), as in pica: the
        periodic components have unit mean power whatever the record length; outputs unchanged
        with the default P0
    2026: The smoother windows innov_wlen_s and r_adapt_wlen_s are optional (default 0.5 s, the
        original values); new optional inputs gamma (observation covariance adaptation rate,
        default 1) and tau (forgetting time in s, default None, none) of the extended Kalman
        smoother, so that the adaptation window can take effect. Default outputs unchanged.
    2026 (v5.1.0): Help and comments only (code unchanged): references to internal review records
        removed; the text states each change.

Authors:
    Reza Sameni, 2019-2026

References:
    Sameni, Reza, Christian Jutten, and Mohammad B. Shamsollahi. "A deflation procedure for
    subspace decomposition." IEEE Transactions on Signal Processing 58, no. 4 (2010): 2363-2374,
    doi:10.1109/TSP.2009.2037353.
    Sameni, Reza, Christian Jutten, and Mohammad B. Shamsollahi. "Multichannel electrocardiogram
    decomposition using periodic component analysis." IEEE Transactions on Biomedical Engineering
    55, no. 8 (2008): 1935-1940, doi:10.1109/TBME.2008.919714.
    Sameni, Reza, Mohammad B. Shamsollahi, Christian Jutten, and Gari D. Clifford. "A nonlinear
    Bayesian filtering framework for ECG denoising." IEEE Transactions on Biomedical Engineering
    54, no. 12 (2007): 2172-2185, doi:10.1109/TBME.2007.897817.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import mround
from oset.ecg.beats.avg_beat_calculator_phase_domain import avg_beat_calculator_phase_domain
from oset.ecg.denoising.ecg_den_ekf_smoother import ecg_den_ekf_smoother
from oset.ecg.modeling.ecg_beat_fitter_gmm_auto_segments import ecg_beat_fitter_gmm_auto_segments
from oset.ecg.modeling.ecg_beat_fitter_gmm_gui import ecg_beat_fitter_gmm_gui
from oset.ecg.phase.phase_calculator import phase_calculator
from oset.ecg.phase.synchronous_phase_samples import synchronous_phase_samples
from oset.generic.filters.lp_filter_zero_phase import lp_filter_zero_phase
from oset.generic.linear_algebra._gevd import gevd_spd


def deflation_pica_den_kf(x, Itr, peaks, bins, f0, fs, fitter=None, innov_wlen_s=None, r_adapt_wlen_s=None,
                          X0=None, P0=None, gamma=None, tau=None):
    """Cardiac (e.g. maternal ECG) signal suppression by PiCA deflation and extended Kalman smoothing.

    Implements the deflation procedure of Sameni et al. (2010) with an extended Kalman smoother
    (EKS) as the nonlinear denoiser. The baseline wander (lowpass at f0) is removed first and added
    back at the end. Each iteration then:

    1. Periodic component analysis (PiCA): A = x[:, T0] @ x[:, T1].T / NN and
       B = x[:, T0] @ x[:, T0].T / NN are the covariances between the sample pairs (T0, T1) of
       equal cardiac phase (one beat apart) and at zero lag, averaged over the NN reference samples
       T0; the generalized eigenvectors of (A, B) in descending order
       (gevd_spd) give the components ranked by periodicity, the first one being the most periodic
       (most cardiac) component s.
    2. Beat model: the phase-domain mean beat of s is fitted by a sum of Gaussian kernels
       (amplitude, width, center per kernel), interactively (ecg_beat_fitter_gmm_gui) or
       automatically.
    3. Denoising: the EKS of the dynamical ECG model (ecg_den_ekf_smoother, state [phase,
       amplitude], observations [phase, s]) estimates the cardiac waveform of s.
    4. Deflation: the estimate is subtracted from s and the data are projected back to the channel
       space with pinv(W).

    What remains after Itr iterations is the multichannel data without the cardiac signal of the
    given R-peaks, e.g. the fetal ECG and noise after maternal ECG suppression in abdominal
    recordings.

    The noise covariances of the EKS follow the model: the process noise of each kernel amplitude
    is 10% of the amplitude, the widths and centers 0.05 rad, the angular frequency the
    beat-to-beat standard deviation of the heart rate, and the waveform 3% of the noise level; the
    phase observation noise is that of a phase quantized to one sample, (w/fs)**2/12, and the
    amplitude observation noise is the noise level. The noise level is the mean standard deviation
    of the first 10% of the phase bins of the mean beat (phases from -pi, mid-way between R-peaks:
    normally the isoelectric TP segment).

    Parameters
    ----------
    x : array_like
        Multichannel data (channels x samples; any amplitude unit).
    Itr : int
        Number of deflation iterations.
    peaks : array_like
        R-peak impulse train of the cardiac signal to remove (samples; nonzero at the R-peaks).
    bins : int
        Number of phase bins of the mean beat.
    f0 : float
        Baseline wander cutoff frequency (Hz).
    fs : float
        Sampling frequency (Hz).
    fitter : {'gui', 'auto'}, dict or None
        Gaussian kernel fit of the mean beat at each iteration: 'gui' (ecg_beat_fitter_gmm_gui,
        interactive; None selects it), 'auto' (ecg_beat_fitter_gmm_auto_segments), or a dict of
        ecg_beat_fitter_gmm_gui options, e.g. {"init_phases": [-1.2, -0.25, 0, 0.25, 1.6]}: the
        kernels start at the given phases and are fitted without interaction (unless the dict sets
        "interactive").
    innov_wlen_s : float, optional
        Innovation monitoring window length of the extended Kalman smoother (s), converted to
        ceil(innov_wlen_s*fs) samples. Default (None): 0.5 s (the value of the original
        PeriodicDeflDecompositionKF). It only sets the innovation monitoring output of
        ecg_den_ekf_smoother, which is not used here, so it does not change the outputs.
    r_adapt_wlen_s : float, optional
        Observation covariance adaptation window length of the extended Kalman smoother (s),
        converted to ceil(r_adapt_wlen_s*fs) samples. Default (None): 0.5 s (the original value).
        It changes the outputs only with observation covariance adaptation (gamma < 1).
    X0 : array_like, optional
        Initial state [phase, amplitude] of the extended Kalman smoother at every iteration (2
        elements). Default (None): [-pi, 0].
    P0 : array_like, optional
        Initial state covariance of the extended Kalman smoother at every iteration (2 x 2).
        Default (None): diag([(2*pi)**2, (10*max(abs(s)))**2]) for the component s of the
        iteration: a phase standard deviation of 2*pi and an amplitude standard deviation of 10
        times the component's peak, so the first samples set the state. The component s is
        normalized to unit mean power over the reference samples (w' B w = 1), so a given P0 is
        relative to that power (dimensionless amplitude).
    gamma : float, optional
        Observation covariance adaptation rate of the extended Kalman smoother (dimensionless,
        0 < gamma <= 1): the ECG observation noise variance is updated as R[1, 1] <-
        gamma*R[1, 1] + (1 - gamma)*(mean squared ECG innovation over the r_adapt_wlen_s window).
        Default (None): 1, no adaptation (the original value).
    tau : float, optional
        Forgetting time of the extended Kalman filter (s; > 0): the forgetting factor
        exp(-1/(fs*tau)) of ecg_den_ekf_smoother discounts old samples, to follow non-stationary
        data. Default (None): no forgetting factor (the original value).

    The process and observation noise covariances of the smoother are set from the fitted beat
    model and the heart rate (see above; not inputs).

    Returns
    -------
    output : ndarray
        Data after the deflation (channels x samples), baseline included (units of x).
    criterion : ndarray
        Periodicity criterion trace(A)/trace(B) (dimensionless) at each iteration (Itr,), computed before the
        deflation of the iteration.

    Notes
    -----
    The generalized eigenvalue decomposition regularizes B when it is not positive definite or is
    nearly singular (see gevd_spd); otherwise the result is that of the Cholesky-based
    scipy.linalg.eigh(A, B) (MATLAB eig(A, B, 'chol')).
    The signs of the periodic components are deterministic (the entry of largest magnitude of
    each row of W is positive; gevd_spd with fix_signs=True), so that MATLAB and Python denoise
    the same components.

    Examples
    --------
    Maternal ECG suppression with an automatic beat fit and the default smoother settings (no
    observation covariance adaptation):

    >>> output, _ = deflation_pica_den_kf(x, 2, peaks, 250, 0.7, fs, "auto")  # doctest: +SKIP

    The same with the ECG observation noise adapted over 3 s windows at the rate gamma = 0.9:

    >>> output, _ = deflation_pica_den_kf(x, 2, peaks, 250, 0.7, fs, "auto", 0.5, 3, gamma=0.9)  # doctest: +SKIP
    """
    # Optional smoother windows (s), adaptation rate, forgetting time (s) and initial conditions
    if innov_wlen_s is None or np.size(innov_wlen_s) == 0:
        innov_wlen_s = 0.5  # original PeriodicDeflDecompositionKF value (s)
    if r_adapt_wlen_s is None or np.size(r_adapt_wlen_s) == 0:
        r_adapt_wlen_s = 0.5  # original PeriodicDeflDecompositionKF value (s)
    if gamma is None or np.size(gamma) == 0:
        gamma = 1  # no observation covariance adaptation
    elif np.size(gamma) != 1 or not 0 < float(np.ravel(gamma)[0]) <= 1:
        raise ValueError("gamma should be a scalar in (0, 1]")
    if tau is None or np.size(tau) == 0:
        tau = None  # no forgetting factor
    elif np.size(tau) != 1 or not float(np.ravel(tau)[0]) > 0:
        raise ValueError("tau (the forgetting time, in seconds) should be a positive scalar")
    if fitter is None:
        fitter = "gui"
    X0_user = P0_user = None
    if X0 is not None and np.size(X0) > 0:
        X0_user = np.asarray(X0, dtype=float).ravel()
        if X0_user.size != 2:
            raise ValueError("X0 should be a vector of length 2")
    if P0 is not None and np.size(P0) > 0:
        P0_user = np.asarray(P0, dtype=float)
        if P0_user.shape != (2, 2):
            raise ValueError("P0 should be a 2 x 2 matrix")
    x = np.atleast_2d(np.asarray(x, dtype=float))
    peaks = np.asarray(peaks).ravel()
    # Cardiac phase in (-pi, pi] and the sample pairs one beat apart at equal phase, both from the
    # R-peaks (fixed over the iterations)
    phase = np.ravel(phase_calculator(peaks)[0])
    T0, T1 = synchronous_phase_samples(peaks)
    # Baseline wander removal (added back at the end)
    bl = lp_filter_zero_phase(x, f0 / fs)
    x = x - bl
    criterion = np.zeros(Itr)
    # Mean and standard deviation of the angular heart rate (rad/s), from the RR intervals
    JJ = np.flatnonzero(peaks)
    fm = fs / np.diff(JJ)
    w = np.mean(2 * np.pi * fm)
    wsd = np.std(2 * np.pi * fm)
    for i in range(Itr):
        # Periodic component analysis: phase-matched lagged covariance A versus zero-lag
        # covariance B; the first row of W extracts the most periodic (cardiac) component
        # (averages over the reference samples)
        A = x[:, T0] @ x[:, T1].T / max(len(T0), 1)
        B = x[:, T0] @ x[:, T0].T / max(len(T0), 1)
        A, B = (A + A.T) / 2, (B + B.T) / 2
        criterion[i] = np.trace(A) / np.trace(B)
        # B regularized if needed, descending eigenvalues, deterministic signs
        W = gevd_spd(A, B, True)[0]
        x = W @ x
        # Gaussian kernel model of the phase-domain mean beat of the component
        s = x[0].copy()
        mn, sd, mph = avg_beat_calculator_phase_domain(s, phase, bins, 1)[:3]
        if isinstance(fitter, dict):  # options of ecg_beat_fitter_gmm_gui (non-interactive by default)
            prm = ecg_beat_fitter_gmm_gui(mn, sd, mph, options={"interactive": False, **fitter})[0]
        elif fitter == "gui":
            prm = ecg_beat_fitter_gmm_gui(mn, sd, mph)[0]
        elif fitter == "auto":
            prm = ecg_beat_fitter_gmm_auto_segments(mn, mph)[0]
        else:
            raise ValueError(f"Unknown fitter '{fitter}' (use 'gui', 'auto' or an options dict).")
        # Extended Kalman smoother of the component with the fitted beat model
        if len(prm) % 3 != 0:  # (amplitude, width, center) per kernel
            raise ValueError("the Gaussian kernel parameters must come in triplets (amplitude, width, center)")
        N = len(prm) // 3
        # Process noise: 10% of the kernel amplitudes, 0.05 rad for the widths and centers, the heart
        # rate variability, 3% of the noise level for the waveform. Observation noise: phase quantized
        # to one sample, noise level of the first 10% of the phase bins (TP segment).
        sd_level = np.mean(np.ravel(sd)[:int(mround(len(np.ravel(sd)) / 10))])
        Q = np.diag(np.concatenate([(0.1 * prm[:N]) ** 2, np.full(N, 0.05 ** 2), np.full(N, 0.05 ** 2),
                                    [wsd ** 2, (0.03 * sd_level) ** 2]]))
        R = np.array([[(w / fs) ** 2 / 12, 0.0], [0.0, sd_level ** 2]])
        Y = np.vstack([phase, s])
        X0_i = np.array([-np.pi, 0.0]) if X0_user is None else X0_user
        if P0_user is None:
            P0_i = np.array([[(2 * np.pi) ** 2, 0.0], [0.0, (10 * np.max(np.abs(s))) ** 2]])
        else:
            P0_i = P0_user
        # The process noise means carry the beat model parameters and the mean angular frequency (the
        # model of ecg_den_ekf_smoother)
        Wmean = np.concatenate([prm, [w, 0.0]])
        Inits = np.concatenate([prm, [w, fs]])
        Xeks = ecg_den_ekf_smoother(Y, X0_i, P0_i, Q, R, Wmean, np.zeros(2), Inits, innov_wlen_s, tau, gamma,
                                    r_adapt_wlen_s, 0)[2]
        # Deflation: subtract the cardiac estimate and project back
        x[0] = s - Xeks[1]
        x = np.linalg.pinv(W) @ x
    return x + bl, criterion
