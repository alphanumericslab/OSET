r"""Learning the mixing matrix and the sensor noise of a linear state-space model from the data, with the
expectation-maximization of state_space_identify_em.

A Kalman smoother separates sources from noisy mixtures when the model is known: the dynamics of the sources,
the matrix that mixes them onto the sensors, and the noise covariances. In practice the dynamics can often be
presumed (a slow and a fast process, a resonance at a known frequency), but the mixing matrix and the noise level
of each sensor cannot. `state_space_identify_em` estimates them by expectation-maximization (EM): it alternates a
Kalman smoother with the current parameters and a closed-form update of the parameters from the smoothed states,
and the likelihood of the data increases at every iteration.

The model is $s_{k+1} = A s_k + w_k$, $x_k = H s_k + v_k$, with $A$ and the covariance $Q$ of $w$ known, and the
observation matrix $H$ and the covariance $R$ of $v$ unknown.

The example mixes two synthetic sources of different time scales onto four sensors of unequal noise, and starts
the EM from a mixing matrix that is far from the true one.

What to look for: the log-likelihood rises quickly and then flattens; the estimated mixing matrix and noise
variances come close to the true ones; and the sources recovered with the estimated model are close to those
recovered with the true model, which is the best that can be done.

Python twin of matlab/examples/generic/example_state_space_identify_em.m.
"""
import matplotlib.pyplot as plt
import numpy as np

from oset._compat import randn
from oset.generic.filters import state_space_filter_ekf
from oset.generic.modeling import state_space_identify_em

# %% [markdown]
# ## Two sources of known dynamics on four noisy sensors
# Synthetic data, 3000 samples at 100 Hz (arbitrary units, a.u.). The sources are first-order autoregressive
# processes of unit variance: a slow one (coefficient 0.98, time constant of about 0.5 s) and a fast one
# (coefficient 0.5, about 0.014 s). `H_true` mixes them onto four sensors, whose white noises have standard
# deviations from 0.3 to 1 a.u.: the last sensor is much noisier than the first.
# %%
fs = 100.0  # Hz
T = 3000
t = np.arange(T) / fs  # s
a = np.array([0.98, 0.5])
A = np.diag(a)
Q = np.diag(1 - a ** 2)  # process noise variances giving sources of unit variance
H_true = np.array([[1.0, 0.5],
                   [0.8, -0.6],
                   [-0.3, 1.0],
                   [0.6, 0.9]])
noise_sd_true = np.array([0.3, 0.5, 0.7, 1.0])  # a.u.
w = np.sqrt(np.diag(Q))[:, None] * randn(2, T)
v = noise_sd_true[:, None] * randn(4, T)
s_true = np.zeros((2, T))
for k in range(1, T):
    s_true[:, k] = A @ s_true[:, k - 1] + w[:, k]
x = H_true @ s_true + v

# %% [markdown]
# ## Expectation-maximization
# The EM starts from a mixing matrix that only says that the first two sensors see mostly the first source and
# the last two mostly the second (this fixes the order and the signs of the sources, which the data alone cannot),
# and from equal noise variances equal to the variance of the data. The dynamics `A` and `Q` are given and kept.
# The first state has a zero mean and the stationary covariance of the sources (the identity).
# %%
H0 = np.array([[1.0, 0.0],
               [1.0, 0.0],
               [0.0, 1.0],
               [0.0, 1.0]])
R0 = np.var(x) * np.eye(4)
n_iter = 60
tol = 1e-7
H, Q_out, R, s_em, loglik = state_space_identify_em(x, A, H0, Q, R0, n_iter, False, tol, np.zeros(2), np.eye(2))
noise_sd = np.sqrt(np.diag(R))
print("iterations done:", loglik.size - 1)
print("true mixing matrix:\n", H_true)
print("estimated mixing matrix:\n", np.round(H, 2))
print("true sensor noise SD (a.u.):     ", noise_sd_true)
print("estimated sensor noise SD (a.u.):", np.round(noise_sd, 2))

# %% [markdown]
# ## The likelihood never decreases
# The log-likelihood of the data with the parameters at the start of each iteration (the last point: the returned
# parameters), per sample. What to look for: a steep rise in the first iterations, where the mixing matrix is
# found, then a plateau: more iterations bring little.
# %%
plt.figure(figsize=(7, 3.5))
plt.plot(np.arange(loglik.size), loglik / T, "o-", ms=3)
plt.xlabel("EM iteration")
plt.ylabel("log-likelihood per sample (nats)")
plt.title("Log-likelihood of the observations during the EM")
plt.grid(True)
plt.tight_layout()

# %% [markdown]
# ## Estimated against true parameters
# Left: the eight entries of the mixing matrix, estimated against true, with the starting values. Right: the noise
# standard deviation of each sensor. What to look for: the estimates are on the diagonal line, although the
# starting values were far from it; the noise levels of the four sensors, all equal at the start, are told apart.
# %%
fig, ax = plt.subplots(1, 2, figsize=(10, 4))
ax[0].plot([-1, 1.2], [-1, 1.2], "k--", lw=1, label="equality")
ax[0].plot(H_true.ravel(), H0.ravel(), "s", mfc="none", color="0.5", label="start")
ax[0].plot(H_true.ravel(), H.ravel(), "o", color="tab:red", label="EM estimate")
ax[0].set_xlabel("true entry of H (a.u.)")
ax[0].set_ylabel("estimated entry of H (a.u.)")
ax[0].set_title("Mixing matrix")
ax[0].legend()
ax[0].grid(True)
sensors = np.arange(1, 5)
ax[1].bar(sensors - 0.2, noise_sd_true, 0.4, color="k", label="true")
ax[1].bar(sensors + 0.2, noise_sd, 0.4, color="tab:red", label="EM estimate")
ax[1].axhline(np.sqrt(R0[0, 0]), color="0.5", ls="--", label="start")
ax[1].set_xticks(sensors)
ax[1].set_xlabel("sensor")
ax[1].set_ylabel("noise standard deviation (a.u.)")
ax[1].set_title("Sensor noise")
ax[1].legend()
ax[1].grid(True)
fig.tight_layout()

# %% [markdown]
# ## The recovered sources
# The states returned by the EM are the Kalman smoother estimates of the sources with the estimated model. They
# are compared with the estimates of the same smoother with the true model (`state_space_filter_ekf`, given the
# matrices), which no estimator can beat. What to look for: the two estimates of each source are almost the
# same curve, close to the true source; the fast source, which looks like the noise, is recovered with a larger
# error than the slow one.
# %%
_, s_oracle, _, _, _ = state_space_filter_ekf(x, A, H_true, None, None, np.zeros(2), np.eye(2), Q,
                                              np.diag(noise_sd_true ** 2))
rmse_em = np.sqrt(np.mean((s_em - s_true) ** 2, axis=1))
rmse_oracle = np.sqrt(np.mean((s_oracle - s_true) ** 2, axis=1))
print("source error with the estimated model (RMS, sources of unit variance):", np.round(rmse_em, 3))
print("source error with the true model:                                     ", np.round(rmse_oracle, 3))

win = t < 2.0
fig, ax = plt.subplots(2, 1, figsize=(10, 5.5), sharex=True)
for i, name in enumerate(["slow source", "fast source"]):
    ax[i].plot(t[win], s_true[i, win], "k", lw=2, label="true source")
    ax[i].plot(t[win], s_oracle[i, win], color="tab:blue", label="smoother, true model")
    ax[i].plot(t[win], s_em[i, win], "--", color="tab:red", label="smoother, model learned by EM")
    ax[i].set_ylabel("amplitude (a.u.)")
    ax[i].set_title(f"The {name}")
    ax[i].grid(True)
ax[0].legend(loc="upper right", ncol=3, fontsize=8)
ax[1].set_xlabel("time (s)")
fig.tight_layout()
plt.show()
