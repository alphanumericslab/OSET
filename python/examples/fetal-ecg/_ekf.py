"""EKF/EKS of an ECG with the Gaussian-kernel model of its mean beat (fetal ECG examples)."""
import numpy as np

from oset.ecg import avg_beat_calculator_phase_domain, ecg_beat_fitter_gmm_gui, ecg_den_ekf_smoother


def ekf_beat_model(x, peaks, beat_phase, phase, fs, bins, qscale, gamma):
    """(Xekf, Phat, Xeks, PSmoothed) of the ECG x: the EKF/EKS of its Gaussian-kernel beat model.

    The kernels start at the prominent extrema of the mean beat and are fitted without interaction
    (as the local function ekf_beat_model of the MATLAB examples)."""
    ECGmean, ECGsd, meanphase, *_ = avg_beat_calculator_phase_domain(x, beat_phase, bins, 1)
    params = ecg_beat_fitter_gmm_gui(ECGmean, ECGsd, meanphase,
                                     options={"init_phases": "extrema", "interactive": False})[0]
    N = len(params) // 3  # number of Gaussian kernels
    fm = fs / np.diff(np.flatnonzero(peaks))  # heart rate
    w, wsd = np.mean(2 * np.pi * fm), np.std(2 * np.pi * fm)
    sd0 = np.mean(ECGsd[:int(np.round(len(ECGsd) / 10))])
    y = np.vstack([phase, x])
    X0 = np.array([-np.pi, 0.0])
    P0 = np.diag([(2 * np.pi) ** 2, (10 * np.abs(x).max()) ** 2])
    Q = np.diag(np.concatenate([(qscale[0] * params[:N]) ** 2, (qscale[1] * np.ones(N)) ** 2,
                                (qscale[2] * np.ones(N)) ** 2, [wsd ** 2, (qscale[3] * sd0) ** 2]]))
    R = np.diag([(w / fs) ** 2 / 12, sd0 ** 2])
    Xekf, Phat, Xeks, PSmoothed, _ = ecg_den_ekf_smoother(
        y, X0, P0, Q, R, np.concatenate([params, [w, 0.0]]), np.zeros(2), np.concatenate([params, [w, fs]]),
        0.5, None, gamma, 3, 0)  # innovation monitoring and observation covariance adaptation windows (s)
    return Xekf[1], Phat[1, 1, :], Xeks[1], PSmoothed[1, 1, :]
