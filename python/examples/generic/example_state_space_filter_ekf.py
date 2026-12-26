r"""Tracking the frequency of a sinusoid in noise, across a gap, with the extended Kalman filter and smoother
state_space_filter_ekf.

A state-space model describes a signal by a hidden state that evolves by a known rule and is seen through a
known observation function, both with noise. When the two functions are linear the Kalman filter is the best
estimator of the state; when they are not, the extended Kalman filter (EKF) linearizes them around the current
estimate at every sample. `state_space_filter_ekf` takes the two functions and their derivatives (or two
matrices, for a linear model), the initial state with its covariance, and the noise covariances; it returns the
filtered states (from the past samples), the smoothed states (from all the samples), and their covariances.

The example is a classical nonlinear problem: a sinusoid whose frequency drifts, observed in noise with a gap.
The state is the phase $\theta$ (rad) and its step per sample $\omega$ (rad/sample):

$$\theta_{k+1} = \theta_k + \omega_k, \qquad \omega_{k+1} = \omega_k + w_k, \qquad y_k = \cos\theta_k + v_k .$$

The dynamics are linear (given as a matrix) and the observation is not (given as a function with its
derivative). The instantaneous frequency is $\omega f_s / 2\pi$.

What to look for: the filter follows the frequency with a delay and a larger error after the gap, the smoother
has neither; the model carries the phase through the gap, where the uncertainty grows; and the reported standard
deviations are of the order of the actual errors.

Python twin of matlab/examples/generic/example_state_space_filter_ekf.m.
"""
import matplotlib.pyplot as plt
import numpy as np

from oset._compat import randn
from oset.generic.filters import state_space_filter_ekf

# %% [markdown]
# ## A sinusoid of drifting frequency, in noise, with a gap
# Synthetic signal (arbitrary units, a.u.), 10 s at 200 Hz: the frequency moves slowly between 4 and 6 Hz, the
# amplitude is 1, the white noise has a standard deviation of 0.3 a.u. (signal-to-noise ratio of about 7 dB) and
# the samples between 5.0 and 5.4 s (two cycles) are missing (NaN).
# %%
fs = 200.0  # Hz
T = 2000
t = np.arange(T) / fs  # s
freq_true = 5.0 + np.sin(2 * np.pi * 0.15 * t)  # Hz
step_true = 2 * np.pi * freq_true / fs  # rad/sample
phase_true = np.cumsum(step_true)  # rad
noise_sd = 0.3  # a.u.
y = np.cos(phase_true) + noise_sd * randn(1, T).ravel()
gap = (t >= 5.0) & (t < 5.4)
y[gap] = np.nan

# %% [markdown]
# ## The model
# `f` is the matrix of the linear dynamics; `h` and `jac_h` are the observation function and its derivatives with
# respect to the state and to the observation noise. The process noise acts on both states: a small phase noise
# and the random walk of the phase step, whose standard deviation per sample (`step_sd`) sets how fast the
# frequency is allowed to change. The initial frequency is a guess of 4 Hz (the true one is 5 Hz) with a
# standard deviation of 2 Hz. The initial phase is taken as 0 rad with a standard deviation of 0.5 rad (the
# signal starts near a maximum): the linearization of the cosine holds over a fraction of a cycle only, and
# an extended Kalman filter started with an unknown phase (a standard deviation of pi rad) can lock on a
# wrong frequency.
# %%
A = np.array([[1.0, 1.0], [0.0, 1.0]])


def h(X, u, k):
    """Noise-free observation of the state X = [phase, phase step]."""
    return np.array([np.cos(X[0])])


def jac_h(X, u, k):
    """Derivatives of the observation with respect to the state and to the observation noise."""
    return np.array([[-np.sin(X[0]), 0.0]]), np.eye(1)


phase_sd = 0.001  # rad per sample: phase noise
step_sd = 5e-4  # rad/sample per sample: random walk of the phase step
Q = np.diag([phase_sd ** 2, step_sd ** 2])
R = noise_sd ** 2  # a.u.^2
X0 = np.array([0.0, 2 * np.pi * 4.0 / fs])
P0 = np.diag([0.5 ** 2, (2 * np.pi * 2.0 / fs) ** 2])

Xhat, Xsmooth, Phat, Psmooth, innovations = state_space_filter_ekf(y, A, h, None, jac_h, X0, P0, Q, R)

freq_filter = Xhat[1] * fs / (2 * np.pi)  # Hz
freq_smooth = Xsmooth[1] * fs / (2 * np.pi)
freq_filter_sd = np.sqrt(Phat[1, 1]) * fs / (2 * np.pi)
freq_smooth_sd = np.sqrt(Psmooth[1, 1]) * fs / (2 * np.pi)
settled = t >= 1.0
rmse_filter = np.sqrt(np.mean((freq_filter[settled] - freq_true[settled]) ** 2))
rmse_smooth = np.sqrt(np.mean((freq_smooth[settled] - freq_true[settled]) ** 2))
print(f"frequency error after the first second: filter {rmse_filter:.3f} Hz RMS, smoother {rmse_smooth:.3f} Hz RMS")
print(f"mean reported standard deviation:       filter {np.mean(freq_filter_sd[settled]):.3f} Hz, "
      f"smoother {np.mean(freq_smooth_sd[settled]):.3f} Hz")

# %% [markdown]
# ## Frequency: filter against smoother
# The true frequency, the filtered and the smoothed estimates, with a band of two reported standard deviations
# around each estimate; the gap is shaded. What to look for: the filter starts from the wrong guess and settles
# in about half a second; it then lags the true frequency, and its band widens during the gap, where no sample
# corrects the state. The smoother uses the samples on both sides: no lag, a narrower band, and the gap hardly
# shows.
# %%
plt.figure(figsize=(10, 4))
plt.axvspan(5.0, 5.4, color="0.9", label="missing samples")
plt.fill_between(t, freq_filter - 2 * freq_filter_sd, freq_filter + 2 * freq_filter_sd, color="tab:blue", alpha=0.2)
plt.fill_between(t, freq_smooth - 2 * freq_smooth_sd, freq_smooth + 2 * freq_smooth_sd, color="tab:red", alpha=0.25)
plt.plot(t, freq_true, "k", lw=2, label="true frequency")
plt.plot(t, freq_filter, color="tab:blue", label="filter (EKF), with 2 SD band")
plt.plot(t, freq_smooth, color="tab:red", label="smoother (EKS), with 2 SD band")
plt.ylim(2, 7.5)
plt.xlabel("time (s)")
plt.ylabel("frequency (Hz)")
plt.title("Frequency of the sinusoid tracked by the extended Kalman filter and smoother")
plt.legend(loc="lower center", ncol=4, fontsize=8)
plt.grid(True)
plt.tight_layout()

# %% [markdown]
# ## The signal across the gap
# The noisy samples, the noise-free sinusoid and its reconstruction $\cos\hat\theta$ from the smoothed phase,
# around the gap. What to look for: inside the gap there are no samples, and the reconstruction continues the
# oscillation at the frequency estimated on both sides, in step with the noise-free signal.
# %%
y_smooth = np.cos(Xsmooth[0])
y_clean = np.cos(phase_true)
rmse_gap = np.sqrt(np.mean((y_smooth[gap] - y_clean[gap]) ** 2))
print(f"reconstruction error inside the gap: {rmse_gap:.3f} a.u. RMS (amplitude of the sinusoid: 1 a.u.)")

win = (t >= 4.4) & (t <= 6.0)
plt.figure(figsize=(10, 4))
plt.axvspan(5.0, 5.4, color="0.9", label="missing samples")
plt.plot(t[win], y[win], ".", color="0.5", label="noisy samples")
plt.plot(t[win], y_clean[win], "k", lw=2, label="noise-free sinusoid")
plt.plot(t[win], y_smooth[win], color="tab:red", label="smoothed reconstruction")
plt.xlabel("time (s)")
plt.ylabel("amplitude (a.u.)")
plt.title("The model carries the phase through the gap")
plt.legend(loc="lower left", ncol=2)
plt.grid(True)
plt.tight_layout()
plt.show()
