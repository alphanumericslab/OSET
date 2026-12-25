r"""Stability and convergence of the Kalman notch filter: why the gain converges from any start, and the notch it converges to.

The Kalman notch filter (R. Sameni, "A linear Kalman notch filter for power-line interference
cancellation", AISP 2012, pp. 604-610, https://doi.org/10.1109/AISP.2012.6313817) models the
power-line interference by the state $X_n = [x_n, x_{n-1}]^T$ with
$$X_{n+1} = A X_n + b\, w_n,\quad y_n = h^T X_n + v_n,\quad
A = \begin{bmatrix} 2\cos\omega_0 & -1 \\ 1 & 0 \end{bmatrix},\quad b = h = \begin{bmatrix}1\\0\end{bmatrix},$$
with $\omega_0 = 2\pi f_0/f_s$, model error variance q and signal (observation noise) variance r.
In this tutorial, `notch_filter_kalman_ar` implements the model, with Q = q and R = r. Its stability
rests on four facts, each checked numerically below.

1. The eigenvalues of $A$ are $e^{\pm j\omega_0}$: they lie on the unit circle, so the model itself
   is only marginally stable. A sinusoid neither grows nor decays.
2. The controllability matrix $[b,\ Ab]$ and the observability matrix $[h,\ A^T h]$ both have rank
   2. The model error reaches both states, and both states are seen in the observation.
3. For such a model, the Riccati recursion of the Kalman filter converges, from any non-negative
   initial covariance $P_0$, to the unique stabilizing solution of the discrete algebraic Riccati
   equation (DARE). The steady-state filter is stable: the eigenvalues of $(I - \bar K h^T) A$ lie
   inside the unit circle.
4. Normalized by r, the DARE reduces to one equation in $\tilde p = p_1/r$ (the a priori variance of
   the interference sample):
   $$\tilde p^4 + (4 - 4c^2 - \gamma)\tilde p^3 + (4 - 4c^2 - 5\gamma)\tilde p^2 - 8\gamma\tilde p
   - 4\gamma = 0,\qquad c = \cos\omega_0,\ \gamma = q/r.$$
   It has exactly one real non-negative root. The other elements of $\tilde P = P/r$ follow from it:
   $\tilde p_2 = 2c\,\tilde p/(\tilde p + 2)$ and $\tilde p_3 = \tilde p/(\tilde p + 1)$. Its
   determinant is $\det\tilde P = \gamma \ge 0$, so $\tilde P$ is positive definite for every
   $\gamma > 0$.

The example checks these facts on the filter itself, then shows the converged filter on an ECG
with a 50 Hz interference: its equivalent notch, and how the notch narrows to it during the first
second. The filtering itself (amplitude-modulated interference, adaptive $\gamma$, harmonics,
real recordings) is the subject of generic/example_notch_filter_kalman.

Python twin of matlab/examples/generic/example_notch_filter_kalman_stability.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample
from scipy.signal import freqz

from oset.generic.filters import lp_filter_zero_phase, notch_filter_kalman_ar

# %% [markdown]
# ## The model: eigenvalues, controllability and observability
# %%
fs, f0 = 1000.0, 50.0                        # Hz
w0 = 2 * np.pi * f0 / fs
c = np.cos(w0)
A = np.array([[2 * c, -1.0], [1.0, 0.0]])
b = np.array([1.0, 0.0])
h = np.array([1.0, 0.0])
eig_A = np.linalg.eigvals(A)
print(f"Eigenvalues of A: {eig_A[0].real:.4f} +/- {abs(eig_A[0].imag):.4f}j, modulus {abs(eig_A[0]):.12f}, "
      f"angle +/-{np.degrees(abs(np.angle(eig_A[0]))):.3f} deg (= 360 f0/fs = {360 * f0 / fs:g} deg)")
print(f"rank [b, Ab] = {np.linalg.matrix_rank(np.column_stack([b, A @ b]))}, "
      f"rank [h, A^T h] = {np.linalg.matrix_rank(np.column_stack([h, A.T @ h]))}")

# %% [markdown]
# ## The steady state from the filter and from the DARE
# For each $\gamma$, `notch_filter_kalman_ar` is run on 20000 samples of a zero signal, with
# Q = $\gamma$, R = 1, gamma = 1 (fixed R; the first argument after fs, the window of the adaptation
# of R, then has no effect), X0 = 0 and P0 = I. With a fixed R the gain and the covariances do not
# depend on the data. The last a priori covariance gives the converged $\tilde p$, compared with the
# non-negative real root of the quartic.
# %%
gammas = np.logspace(-7, 0, 8)


def run_gain(gamma, P0, n=20000, x=None):
    """Kalman gains and a priori covariances of notch_filter_kalman_ar (Q = gamma*R, R = 1 or var)."""
    x = np.zeros(n) if x is None else x
    _, _, Pbar, _, _, K = notch_filter_kalman_ar(x, f0, fs, 1.0, gamma, 1.0, 1.0, np.zeros(2), P0)
    return K, Pbar


def dare_root(gamma):
    """The real non-negative root of the normalized DARE (p~ = p1/r)."""
    r = np.roots([1.0, 4 - 4 * c ** 2 - gamma, 4 - 4 * c ** 2 - 5 * gamma, -8 * gamma, -4 * gamma])
    real = r[np.abs(r.imag) < 1e-9].real
    return real[real >= 0]


p_dare, p_kf, det_kf, closed_loop = [], [], [], {}
for g in gammas:
    roots_ok = dare_root(g)
    K, Pbar = run_gain(g, np.eye(2))
    P_end = Pbar[:, :, -1]
    p_dare.append(roots_ok[0])
    p_kf.append(P_end[0, 0])
    det_kf.append(np.linalg.det(P_end))
    closed_loop[g] = np.linalg.eigvals((np.eye(2) - np.outer(K[:, -1], h)) @ A)
    print(f"gamma = {g:.0e}: {len(roots_ok)} non-negative real root, p~ = {roots_ok[0]:.6g} (DARE), "
          f"{P_end[0, 0]:.6g} (Kalman filter); det(P~) = {np.linalg.det(P_end):.3g}; "
          f"closed-loop eigenvalue modulus {np.abs(closed_loop[g][0]):.6f}")
p_dare, p_kf, det_kf = np.array(p_dare), np.array(p_kf), np.array(det_kf)

# %% [markdown]
# ### Figure 1: open-loop and closed-loop eigenvalues
# What to look for: the eigenvalues of the model $A$ (black circles) are on the unit circle at
# $\pm$18 degrees (50 Hz at 1 kHz); the eigenvalues of the steady-state filter $(I - \bar K h^T)A$
# (crosses) are inside it for every $\gamma$, on the same radial lines, and approach the circle as
# $\gamma$ decreases (modulus 0.9995 at $\gamma$ = 1e-7, 0.49 at $\gamma$ = 1): the filter is
# stable, and the closer the eigenvalues to the circle, the narrower the notch and the slower the
# filter.
# %%
th = np.linspace(0, 2 * np.pi, 721)
colors = plt.cm.viridis(np.linspace(0, 0.9, len(gammas)))
fig, ax = plt.subplots(1, 2, figsize=(14, 6), layout="constrained")
for v in ax:
    v.plot(np.cos(th), np.sin(th), color="0.6", linewidth=1)
    for col, g in zip(colors, gammas):
        e = closed_loop[g]
        v.plot(e.real, e.imag, "x", color=col, markersize=9, mew=2, label=f"$(I - \\bar K h^T)A$, $\\gamma$ = {g:.0e}")
    v.plot(eig_A.real, eig_A.imag, "o", mfc="none", mec="k", markersize=11, mew=1.5, label="$A$ (the model)")
    v.set_aspect("equal")
    v.grid(True)
    v.set_xlabel("Real part")
ax[0].set_ylabel("Imaginary part")
ax[0].set_title("z-plane")
ax[1].set_xlim(0.5, 1.0)
ax[1].set_ylim(0.15, 0.4)
ax[1].set_title("Zoom on the upper eigenvalues")
ax[1].legend(loc="upper left", bbox_to_anchor=(1.01, 1), fontsize=8)
fig.suptitle("Figure 1. Eigenvalues of the model (on the unit circle) and of the steady-state Kalman filter (inside it)")

# %% [markdown]
# ### Figure 2: the DARE root and the converged filter
# What to look for: the converged $\tilde p$ of the Kalman filter (dots) lies on the root of the
# quartic (line) for every $\gamma$ over seven decades. For small $\gamma$, $\tilde p$ grows as
# $\sqrt{\gamma}/\sin\omega_0$ (dashed), and the notch width with it.
# %%
fig, ax = plt.subplots(figsize=(10, 6), layout="constrained")
g_fine = np.logspace(-7, 0, 71)
ax.loglog(g_fine, [dare_root(g)[0] for g in g_fine], "k", linewidth=1.5, label="DARE root (quartic)")
ax.loglog(gammas, p_kf, "o", color="C3", markersize=7, label="Kalman filter after 20000 samples")
ax.loglog(g_fine, np.sqrt(g_fine) / np.sin(w0), "k--", linewidth=1, label="$\\sqrt{\\gamma}/\\sin\\omega_0$")
ax.set_xlabel("$\\gamma$ = q/r")
ax.set_ylabel("$\\tilde p = p_1/r$")
ax.grid(True, which="both")
ax.legend(loc="upper left")
ax.set_title("Figure 2. Steady-state a priori variance from the DARE and from the Kalman filter")

# %% [markdown]
# ### Figure 3: the determinant of the steady-state covariance
# What to look for: $\det\tilde P$ of the converged filter equals $\gamma$ (the identity line) for
# every $\gamma$: the steady-state covariance is positive definite whenever $\gamma > 0$, which
# guarantees the stability and the convergence of the filter.
# %%
fig, ax = plt.subplots(figsize=(10, 6), layout="constrained")
ax.loglog(g_fine, g_fine, "k", linewidth=1.5, label="identity, det = $\\gamma$")
ax.loglog(gammas, det_kf, "o", color="C3", markersize=7, label="det of the Kalman filter's $\\tilde P$")
ax.set_xlabel("$\\gamma$ = q/r")
ax.set_ylabel("$\\det \\tilde P$")
ax.grid(True, which="both")
ax.legend(loc="upper left")
ax.set_title("Figure 3. Determinant of the steady-state a priori covariance (normalized by r) versus $\\gamma$")

# %% [markdown]
# ## An ECG with 50 Hz interference
# The single-lead ECG ecg_0001 (fs = 1 kHz, units not documented, "units" below), with its baseline
# removed (0.7 Hz lowpass), plus a 50 Hz interference of amplitude $(0.015 + 0.001\sin 2\pi 0.1 t)/
# \sigma$ units, with $\sigma$ the standard deviation of the ECG. Kalman notch with R = var(ECG)
# (the variance of the signal of interest, known in this simulation), Q = $\gamma$ R with
# $\gamma$ = 1e-4, X0 = [x(2), x(1)] and P0 = mean(x$^2$) I.
# %%
rec = load_sample("ecg_0001")
data = rec["data"][0]
data = data - lp_filter_zero_phase(data, 0.7 / fs)
t = np.arange(len(data)) / fs
x = data + (0.015 + 0.001 * np.sin(2 * np.pi * 0.1 * t)) * np.sin(2 * np.pi * f0 * t) / np.std(data, ddof=1)
R = np.var(data, ddof=1)
g_ecg = 1e-4
X0 = np.array([x[1], x[0]])
P0 = np.mean(x ** 2) * np.eye(2)
y1, y2, Pbar_ecg, _, _, K_ecg = notch_filter_kalman_ar(x, f0, fs, 1.0, g_ecg * R, R, 1.0, X0, P0)

# %% [markdown]
# ### Figure 4: the start does not matter
# The same ECG filtered with three initial covariances, P0 = $10^{-3}$, 1 and $10^{3}$ times
# r I (from overconfident to uninformative).
# What to look for: the gain $k_1$ (top) and the normalized a priori variance $p_1/r$ (bottom) start
# from very different values and reach the same steady state (dashed: the DARE root and its gain
# $\tilde p/(\tilde p + 1)$) within about 0.1 s. The filter forgets its initialization, as the
# controllability and observability guarantee.
# %%
p_ss = dare_root(g_ecg)[0]
fig, ax = plt.subplots(2, 1, sharex=True, figsize=(14, 7), layout="constrained")
first = t < 0.5
for col, s0 in zip(("C0", "C1", "C2"), (1e-3, 1.0, 1e3)):
    _, _, Pb, _, _, K = notch_filter_kalman_ar(x, f0, fs, 1.0, g_ecg * R, R, 1.0, X0, s0 * R * np.eye(2))
    ax[0].semilogy(t[first], K[0, first], color=col, linewidth=1.5, label=f"P0 = {s0:g} r I")
    ax[1].semilogy(t[first], Pb[0, 0, first] / R, color=col, linewidth=1.5, label=f"P0 = {s0:g} r I")
    print(f"P0 = {s0:g} r I: k1 at 0.5 s = {K[0, 499]:.6f}, p1/r at 0.5 s = {Pb[0, 0, 499] / R:.6f}")
ax[0].axhline(p_ss / (p_ss + 1), color="k", linestyle="--", label="steady state (DARE)")
ax[1].axhline(p_ss, color="k", linestyle="--", label="steady state (DARE)")
print(f"DARE: k1 = {p_ss / (p_ss + 1):.6f}, p~ = {p_ss:.6f}")
ax[0].set_ylabel("Kalman gain $k_1$")
ax[1].set_ylabel("$p_1/r$")
ax[1].set_xlabel("Time (s)")
for v in ax:
    v.grid(True, which="both")
    v.legend(loc="upper left", bbox_to_anchor=(1.01, 1))
fig.suptitle(f"Figure 4. Gain and a priori variance from three initial covariances ($\\gamma$ = {g_ecg:.0e})")

# %% [markdown]
# ### Figure 5: the interference removed
# What to look for: on 2 s, the 50 Hz oscillation of the noisy ECG (top) is gone after the Kalman
# smoother (middle), which lies on the original ECG (bottom). The output error, 4.8 % of the ECG
# norm, is mostly the ECG's own content within the 5.3 Hz wide notch.
# %%
seg = (t >= 2) & (t < 4)
err = 100 * np.linalg.norm((y2 - data)[t >= 1]) / np.linalg.norm(data[t >= 1])
print(f"Kalman smoother: error {err:.2f} % of the ECG norm after the first second")
fig, ax = plt.subplots(3, 1, sharex=True, sharey=True, figsize=(14, 8), layout="constrained")
for v, sig, lbl in zip(ax, (x, y2, data), ("ECG + 50 Hz", "Kalman smoother output", "original ECG")):
    v.plot(t[seg], sig[seg], linewidth=0.9)
    v.set_ylabel(f"{lbl}\n(units)")
    v.grid(True)
ax[-1].set_xlabel("Time (s)")
fig.suptitle("Figure 5. ECG with a 50 Hz interference (top), after the Kalman notch (middle) and the original (bottom)")

# %% [markdown]
# ## The equivalent notch, final and along the run
# After convergence, with $\bar K = [k_1, k_2]^T$ and $\alpha = 1 - k_1$, the filter output is the
# notch $G(z) = \alpha(1 - 2c z^{-1} + z^{-2})/(1 + (2 c k_1 - k_2 - 2c) z^{-1} + \alpha z^{-2})$
# (derived in generic/example_notch_filter_kalman). Applying the same formula to the gain at earlier
# samples gives the notch the filter applies at that moment.
# %%
def notch_response(k, f):
    alpha = 1 - k[0]
    return freqz(alpha * np.array([1.0, -2 * c, 1.0]), [1.0, 2 * c * k[0] - k[1] - 2 * c, alpha], f, fs=fs)[1]


f_r = np.linspace(0, 100, 10001)
G_end = np.abs(notch_response(K_ecg[:, -1], f_r))
band = f_r[G_end ** 2 < 0.5]
print(f"Final equivalent notch: -3 dB band {band.min():.2f}-{band.max():.2f} Hz "
      f"(width {band.max() - band.min():.2f} Hz)")
times_ms = (3, 10, 30, 100)
for tm in times_ms:
    print(f"gain at {tm} ms: k1 = {K_ecg[0, tm - 1]:.3f}, alpha = 1 - k1 = {20 * np.log10(1 - K_ecg[0, tm - 1]):.1f} dB")

# %% [markdown]
# ### Figure 6: the notch narrows as the filter converges
# What to look for: the notch applied 3 ms after the start (light) is very wide and attenuates the
# whole band by about 15 dB ($\alpha = 1 - k_1$ = 0.18): the filter still trusts the measurements
# more than its model. As the gain decreases, the notch narrows and
# deepens, and after about 100 ms it is the final notch (black). Its -3 dB band is printed above.
# %%
fig, ax = plt.subplots(figsize=(14, 6), layout="constrained")
cols = plt.cm.viridis(np.linspace(0.85, 0.15, len(times_ms)))
for col, tm in zip(cols, times_ms):
    ax.plot(f_r, 20 * np.log10(np.abs(notch_response(K_ecg[:, tm - 1], f_r)) + 1e-12), color=col,
            linewidth=1.5, label=f"gain at {tm} ms")
ax.plot(f_r, 20 * np.log10(G_end + 1e-12), "k", linewidth=2, label="final gain")
ax.set_xlabel("Frequency (Hz)")
ax.set_ylabel("Magnitude (dB)")
ax.set_ylim(-40, 2)
ax.grid(True)
ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1))
ax.set_title("Figure 6. Equivalent notch of the Kalman filter at four moments of the first second and at the end")
plt.show()
