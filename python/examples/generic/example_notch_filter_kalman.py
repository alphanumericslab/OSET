r"""The Kalman notch filter: a tutorial on power-line interference cancellation, from the state-space model to real recordings.

**The model.** Any sampled sinusoid of frequency $f_0$, whatever its amplitude and phase, obeys the
second-order recursion $x_{n+1} + x_{n-1} = 2\cos(\omega_0)\, x_n$, with $\omega_0 = 2\pi f_0/f_s$.
The Kalman notch filter (R. Sameni, "A linear Kalman notch filter for power-line interference
cancellation", AISP 2012, pp. 604-610, https://doi.org/10.1109/AISP.2012.6313817) takes this
recursion as the state model of the power-line interference (PLI), with a small model error $w_n$
that lets the amplitude and phase drift:
$$X_{n+1} = A X_n + b\, w_n, \quad y_n = h^T X_n + v_n, \quad
A = \begin{bmatrix} 2\cos\omega_0 & -1 \\ 1 & 0 \end{bmatrix}, \quad b = h = \begin{bmatrix} 1 \\ 0 \end{bmatrix},$$
where $X_n = [x_n, x_{n-1}]^T$ holds two samples of the interference and the recorded signal
$y_n$ is the interference plus the signal of interest $v_n$ (the ECG or EEG), which plays the role
of the observation noise. The filter estimates the interference and subtracts it. Because the
recursion holds for every amplitude and phase, neither needs to be known or estimated separately:
they are carried by the state, which the filter sets from the first samples (through the initial
state $X_0$ and its covariance $P_0$) and keeps updating.

**The equivalent notch.** The model has its eigenvalues $e^{\pm j\omega_0}$ on the unit circle
(marginally stable) but is controllable and observable, so the Kalman gain converges. Once it has
converged, the filter is a linear time-invariant second-order notch, whose shape depends only on
$\gamma = q/r$, the ratio of the model error variance $q$ and the signal variance $r$, and on
$f_0/f_s$. A small $\gamma$ trusts the sinusoid model: narrow notch, slow tracking. A large
$\gamma$ gives a wide notch that follows fast amplitude changes.

In OSET, `notch_filter_kalman_ar` implements this model (Q = q, R = r), with the Kalman filter
(causal) and the Rauch-Tung-Striebel smoother (non-causal) outputs; `notch_filter_kalman_adaptive`
adapts q to the innovations; `notch_filter_kalman` is the same filter with a rotation state model.
This tutorial checks the equivalent notch numerically, shows how $\gamma$ sets the notch width,
and applies the filter to an ECG with an amplitude-modulated interference, to a step change of the
interference, to harmonics and to a real EEG. All P0, X0, Q and R values are set here. The ECG
filtering pipeline (ecg/example_ecg_kalman_notch) uses the same conventions, and
generic/example_notch_kalman_filters compares the Kalman notch with other notch filters of OSET.
The stability of the filter is studied in generic/example_notch_filter_kalman_stability.

Python twin of matlab/examples/generic/example_notch_filter_kalman.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import freqz, lfilter

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset._compat import pwelch
from oset.generic.filters import (
    lp_filter_zero_phase,
    notch_filter_iir,
    notch_filter_kalman_adaptive,
    notch_filter_kalman_ar,
)

# %% [markdown]
# ## 1. The steady-state gain and the equivalent notch
# With a fixed R (gamma = 1 in the function), the Kalman gain does not depend on the data, only on
# Q/R, f0/fs and P0. It is obtained by running `notch_filter_kalman_ar` on an impulse at sample
# 15000 of a zero signal, with Q = $\gamma$, R = 1, P0 = I and X0 = 0. The zero initial state makes
# the output the impulse response of the filter, and the gain has converged long before the
# impulse. With the converged gain $K = [k_1, k_2]^T$, the filter output
# $y_n - h^T\hat X_n$ (the signal minus the a posteriori interference estimate) is
# $$G(z) = \alpha\,\frac{1 - 2\cos\omega_0\, z^{-1} + z^{-2}}{1 + (2 k_1\cos\omega_0 - k_2 -
# 2\cos\omega_0)\, z^{-1} + \alpha\, z^{-2}},\qquad \alpha = 1 - k_1 = \frac{1}{\tilde p + 1},$$
# with $\tilde p = p_1/r$ the steady-state a priori variance of the interference sample relative to
# r. The zeros are fixed at $e^{\pm j\omega_0}$; the poles, of radius $\sqrt{\alpha}$, approach
# them as $\gamma$ (and $\tilde p$) decreases.
# %%
fs, f0 = 1000.0, 50.0                        # Hz
w0 = 2 * np.pi * f0 / fs
n_conv, i_imp = 20000, 15000                 # samples of the gain run, position of the impulse
gammas = np.array([1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2])


def steady_state(gamma, f0, fs, n=n_conv):
    """Converged Kalman gain and impulse response of notch_filter_kalman_ar (Q = gamma, R = 1)."""
    d = np.zeros(n)
    d[i_imp] = 1.0
    y1, _, _, _, _, K = notch_filter_kalman_ar(d, f0, fs, 1.0, gamma, 1.0, 1.0, np.zeros(2), np.eye(2))
    return K[:, i_imp - 1], y1[i_imp:]


def notch_coefficients(K, f0, fs):
    """Closed-form equivalent notch G(z) = b(z)/a(z) from the converged gain K."""
    k1, k2 = K
    c = np.cos(2 * np.pi * f0 / fs)
    alpha = 1 - k1
    return alpha * np.array([1.0, -2 * c, 1.0]), np.array([1.0, 2 * c * k1 - k2 - 2 * c, alpha])


ss = {g: steady_state(g, f0, fs) for g in gammas}
for g, (K, g_kf) in ss.items():
    b, a = notch_coefficients(K, f0, fs)
    d = np.zeros(len(g_kf))
    d[0] = 1.0
    diff = np.max(np.abs(lfilter(b, a, d) - g_kf))
    print(f"gamma = {g:.0e}: K = [{K[0]:.5f}, {K[1]:.5f}], p~ = {K[0] / (1 - K[0]):.5f}, "
          f"pole radius {np.sqrt(1 - K[0]):.5f}; |KF impulse response - closed form| <= {diff:.1e}")

# %% [markdown]
# ### Figure 1: poles and zeros of the equivalent notch
# What to look for: the zeros (circles) sit on the unit circle at $\pm$50 Hz for every $\gamma$; the
# poles (crosses) lie on the same radial line, inside the circle, and move toward the zeros as
# $\gamma$ decreases (radius from 0.86 at $\gamma$ = 1e-2 to 0.9995 at 1e-7): the closer the
# poles, the narrower the notch.
# %%
fig, ax = plt.subplots(1, 2, figsize=(14, 6), layout="constrained")
th = np.linspace(0, 2 * np.pi, 721)
colors = plt.cm.viridis(np.linspace(0, 0.9, len(gammas)))
for v, lim in zip(ax, (1.1, None)):
    v.plot(np.cos(th), np.sin(th), color="0.6", linewidth=1)
    for c, (g, (K, _)) in zip(colors, ss.items()):
        b, a = notch_coefficients(K, f0, fs)
        p = np.roots(a)
        v.plot(p.real, p.imag, "x", color=c, markersize=9, mew=2, label=f"poles, $\\gamma$ = {g:.0e}")
    z = np.roots([1.0, -2 * np.cos(w0), 1.0])
    v.plot(z.real, z.imag, "o", mfc="none", mec="k", markersize=11, mew=1.5, label="zeros (all $\\gamma$)")
    v.set_aspect("equal")
    v.grid(True)
    v.set_xlabel("Real part")
ax[0].set_ylabel("Imaginary part")
ax[0].set_title("z-plane")
ax[1].set_xlim(np.cos(w0) - 0.12, np.cos(w0) + 0.02)
ax[1].set_ylim(np.sin(w0) - 0.08, np.sin(w0) + 0.05)
ax[1].set_title("Zoom near $e^{j\\omega_0}$ (50 Hz)")
ax[1].legend(loc="upper left", bbox_to_anchor=(1.01, 1))
fig.suptitle("Figure 1. Poles and zeros of the steady-state Kalman notch (f0 = 50 Hz, fs = 1 kHz) for six values of $\\gamma$ = q/r")

# %% [markdown]
# ### Figure 2: the steady-state magnitude responses, Kalman filter against the closed form
# What to look for: the closed-form responses (lines) and the measured response of the converged
# Kalman filter (dots: the DFT of its impulse response) coincide for every $\gamma$. The impulse
# responses agree to 1e-10 or better (printed above), so after its convergence the Kalman notch is
# exactly this second-order IIR notch. The notch widens with $\gamma$, and for large $\gamma$ the
# pass band near the notch is attenuated a little: $|G| = \alpha$ far from $f_0$ falls below 1 as
# $\tilde p$ grows.
# %%
f_plot = np.linspace(0, 100, 2001)
fig, ax = plt.subplots(figsize=(14, 6), layout="constrained")
for c, (g, (K, g_kf)) in zip(colors, ss.items()):
    b, a = notch_coefficients(K, f0, fs)
    _, G = freqz(b, a, f_plot, fs=fs)
    _, G_kf = freqz(g_kf, 1, f_plot[::50], fs=fs)
    ax.plot(f_plot, 20 * np.log10(np.abs(G) + 1e-12), color=c, linewidth=1.5, label=f"$\\gamma$ = {g:.0e}")
    ax.plot(f_plot[::50], 20 * np.log10(np.abs(G_kf) + 1e-12), "o", color=c, markersize=4)
ax.plot([], [], "ko", markersize=4, label="Kalman filter (DFT of its impulse response)")
ax.set_xlabel("Frequency (Hz)")
ax.set_ylabel("Magnitude (dB)")
ax.set_ylim(-40, 2)
ax.grid(True)
ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1))
ax.set_title("Figure 2. Steady-state magnitude response of the Kalman notch: closed form (lines) and Kalman filter (dots)")

# %% [markdown]
# ## 2. Choosing $\gamma$ for a notch width
# The -3 dB width of the notch is measured on the closed-form response (0.001 Hz grid) for
# $\gamma$ from 1e-7 to 1e-2 and three sampling frequencies (f0 = 50 Hz).
# %%
def notch_width(K, f0, fs):
    b, a = notch_coefficients(K, f0, fs)
    lo, hi = max(f0 - 40, 0.001), min(f0 + 40, fs / 2)
    f = lo + 0.001 * np.arange(round((hi - lo) / 0.001))
    _, G = freqz(b, a, f, fs=fs)
    stop = np.abs(G) ** 2 < 0.5
    return f[stop].max() - f[stop].min()


fs_list = (250.0, 500.0, 1000.0)
widths = {}
for fsv in fs_list:
    widths[fsv] = np.array([notch_width(steady_state(g, f0, fsv)[0], f0, fsv) for g in gammas])
    g_1hz = 10 ** np.interp(0.0, np.log10(widths[fsv]), np.log10(gammas))
    print(f"fs = {fsv:g} Hz: -3 dB width (Hz) per gamma:", dict(zip([f"{g:.0e}" for g in gammas],
          np.round(widths[fsv], 3).tolist())), f"-> 1 Hz for gamma = {g_1hz:.1e}")

# %% [markdown]
# ### Figure 3: the notch width versus $\gamma$
# What to look for: the width grows about as $\sqrt{\gamma}$ (a factor of 3.2 per decade of
# $\gamma$). For the same $\gamma$ it is larger at a higher sampling frequency, because $\gamma$
# is a per-sample ratio. The same width therefore needs a $\gamma$ about 10 times smaller for every
# doubling of fs. For a 1 Hz notch, $\gamma$ is 5.4e-4, 5.3e-5 and 3.7e-6 at 250, 500 and
# 1000 Hz. To choose $\gamma$ for a target width, read it from the curve of your sampling
# frequency.
# %%
fig, ax = plt.subplots(figsize=(10, 6), layout="constrained")
for fsv in fs_list:
    ax.loglog(gammas, widths[fsv], "o-", label=f"fs = {fsv:g} Hz")
ax.axhline(1.0, color="0.4", linestyle=":", label="1 Hz")
ax.set_xlabel("$\\gamma$ = q/r")
ax.set_ylabel("-3 dB notch width (Hz)")
ax.grid(True, which="both")
ax.legend(loc="upper left")
ax.set_title("Figure 3. Width of the steady-state Kalman notch versus $\\gamma$ (f0 = 50 Hz)")

# %% [markdown]
# ## 3. An ECG with an amplitude-modulated interference
# Lead II of a PTB record (20 s, 1 kHz, mV, baseline removed with a 0.5 Hz lowpass) is the clean
# ECG. A 60 Hz interference is added, with an amplitude modulated at 0.2 Hz between 0.02 and
# 0.18 mV: $(0.1 + 0.08 \sin 2\pi 0.2 t)\sin(2\pi 60 t + 0.4)$ mV. The record has a 50 Hz line of
# its own, so 60 Hz is used here, to keep the clean reference free of the added interference.
# The Kalman notch uses R = var(y), the variance of the recorded signal (dominated by the ECG),
# Q = $\gamma$ R, P0 = mean(y$^2$) I and X0 = [y(2), y(1)]. These are the conventions of
# ecg/example_ecg_kalman_notch. The comparison is OSET's zero-phase IIR notch (`notch_filter_iir`)
# with the quality factors q = 30 and 50. The SNR improvement is the power of the added interference
# divided by the power of the output error (output minus the clean ECG), in dB, after the first
# second.
# %%
rec = load_sample("ecg_0011")
fs_e = rec["fs"]
ecg = rec["data"][1, :20000]
ecg = ecg - lp_filter_zero_phase(ecg, 0.5 / fs_e)
t = np.arange(len(ecg)) / fs_e
f_pli = 60.0                                 # Hz
pli = (0.1 + 0.08 * np.sin(2 * np.pi * 0.2 * t)) * np.sin(2 * np.pi * f_pli * t + 0.4)  # mV
y = ecg + pli
after1 = t >= 1


def snr_gain(out, interference=pli):
    return 10 * np.log10(np.sum(interference[after1] ** 2) / np.sum((out - ecg)[after1] ** 2))


R = np.var(y, ddof=1)                        # mV^2
P0 = np.mean(y ** 2) * np.eye(2)
X0 = np.array([y[1], y[0]])
outputs = {}
for g in (1e-6, 1e-5, 1e-4):
    y1, y2, _, _, _, K = notch_filter_kalman_ar(y, f_pli, fs_e, 1.0, g * R, R, 1.0, X0, P0)
    outputs[g] = (y1, y2, K)
    print(f"Kalman notch, gamma = {g:.0e}: SNR improvement {snr_gain(y1):.1f} dB (filter), "
          f"{snr_gain(y2):.1f} dB (smoother)")
iir = {q: notch_filter_iir(y, fs_e, f_pli, q) for q in (30.0, 50.0)}
for q, out in iir.items():
    print(f"IIR notch (zero-phase), q = {q:g}: SNR improvement {snr_gain(out):.1f} dB")

# %% [markdown]
# ### Figure 4: the ECG, the Kalman notch and a fixed IIR notch
# What to look for: on one full beat (P, QRS and T waves) near the maximum of the modulation (top), the
# outputs fall on the clean ECG. The errors (bottom, magnified) differ. The Kalman smoother with $\gamma$ =
# 1e-4 (blue) leaves the smallest error, 31 dB below the interference. The causal Kalman filter (orange)
# lags the amplitude changes and gains only 21 dB. The IIR notch with q = 50 (red), which is narrower,
# leaves a residual interference: it gains 25 dB against 32 dB at q = 30. A notch that is too narrow cannot
# follow the sidebands of the modulation.
# %%
g_show = 1e-4
zoom = (t >= 6.4) & (t < 7.3)
fig, ax = plt.subplots(2, 1, sharex=True, figsize=(14, 8), layout="constrained")
ax[0].plot(t[zoom], y[zoom], color="0.7", linewidth=1, label="ECG + interference")
ax[0].plot(t[zoom], ecg[zoom], "k", linewidth=2, label="clean ECG")
ax[0].plot(t[zoom], outputs[g_show][1][zoom], color="C0", linewidth=1, label=f"Kalman smoother ($\\gamma$ = {g_show:.0e})")
ax[0].set_ylabel("Amplitude (mV)")
ax[0].legend(loc="upper left", bbox_to_anchor=(1.01, 1))
ax[1].plot(t[zoom], 1000 * (outputs[g_show][1] - ecg)[zoom], color="C0", linewidth=1.2, label="Kalman smoother")
ax[1].plot(t[zoom], 1000 * (outputs[g_show][0] - ecg)[zoom], color="C1", linewidth=1, label="Kalman filter (causal)")
ax[1].plot(t[zoom], 1000 * (iir[50.0] - ecg)[zoom], color="C3", linewidth=1, label="IIR notch, q = 50")
ax[1].set_ylabel("Error (uV)")
ax[1].set_xlabel("Time (s)")
ax[1].legend(loc="upper left", bbox_to_anchor=(1.01, 1))
for v in ax:
    v.grid(True)
fig.suptitle("Figure 4. ECG with an amplitude-modulated 60 Hz interference (one beat): outputs (top) and their errors (bottom)")

# %% [markdown]
# ### Figure 5: the Kalman gain converges
# What to look for: from the uninformative start (P0 = mean(y$^2$) I), the two gains fall within
# about 0.2 s to their steady state (dashed: the values of the gain run of section 1 for the same
# $\gamma$ at fs = 1 kHz). After that, the filter is the fixed notch of Figure 2.
# %%
K_ecg = outputs[g_show][2]
K_ss = steady_state(g_show, f_pli, fs_e)[0]
first = t < 1.0
fig, ax = plt.subplots(figsize=(14, 5), layout="constrained")
for i, c in ((0, "C0"), (1, "C2")):
    ax.semilogy(t[first], K_ecg[i, first], color=c, linewidth=1.5, label=f"$k_{i + 1}$")
    ax.axhline(K_ss[i], color=c, linestyle="--", linewidth=1, label=f"steady-state $k_{i + 1}$")
ax.set_xlabel("Time (s)")
ax.set_ylabel("Kalman gain (dimensionless)")
ax.grid(True, which="both")
ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1))
ax.set_title(f"Figure 5. Kalman gain during the first second ($\\gamma$ = {g_show:.0e})")

# %% [markdown]
# ## 4. Adaptive $\gamma$: a step in the interference
# `notch_filter_kalman_adaptive` sets, at every sample,
# $q_n = \bar q\, \mu_n$, where $\mu_n$ is the mean over the last L samples of the squared
# innovations normalized by their predicted variance $h^T P^- h + r$. While the model fits,
# $\mu_n \approx 1$ and the notch keeps the width set by $\bar\gamma = \bar q/r$; when the
# interference changes, the innovations grow, $\mu_n$ and $q_n$ grow and the notch widens until the
# filter has caught up. The function returns the gain, not $\mu_n$: the gain $k_1$ shows the
# adaptation. Test: the interference amplitude steps from 0.05 to 1 mV at t = 10 s (e.g. an
# electrode contact change), with $\bar\gamma$ = 1e-6, L = 0.2 s, R = the variance of the first 5 s
# of the recording (before the step), and the same P0 and X0 conventions.
# %%
pli_step = np.where(t < 10, 0.05, 1.0) * np.sin(2 * np.pi * f_pli * t + 0.4)  # mV
y_s = ecg + pli_step
R_s = np.var(y_s[t < 5], ddof=1)
P0_s = np.mean(y_s ** 2) * np.eye(2)
X0_s = np.array([y_s[1], y_s[0]])
g_bar = 1e-6
fixed = notch_filter_kalman_ar(y_s, f_pli, fs_e, 1.0, g_bar * R_s, R_s, 1.0, X0_s, P0_s)
adaptive = notch_filter_kalman_adaptive(y_s, f_pli, fs_e, 0.2, g_bar * R_s, X0_s, P0_s, R_s)


def rms_uV(e, m):
    return 1000 * np.sqrt(np.mean(e[m] ** 2))


for name, out in (("fixed gamma", fixed), ("adaptive gamma", adaptive)):
    e = out[0] - ecg
    print(f"{name}: RMS error {rms_uV(e, (t >= 1) & (t < 10)):.1f} uV before the step, "
          f"{rms_uV(e, (t >= 10) & (t < 11)):.0f} uV in the first second after it, "
          f"{rms_uV(e, (t >= 11) & (t < 12)):.0f} uV in the second, {rms_uV(e, t >= 12):.1f} uV after 12 s; "
          f"smoother: {rms_uV(out[1] - ecg, (t >= 11) & (t < 12)):.1f} uV in 11-12 s")

# %% [markdown]
# ### Figure 6: the adaptive notch after the step
# What to look for: after the step (top, the error envelope of the causal filters), the adaptive
# filter (blue) converges faster than the fixed one (orange): its error over 11-12 s is about half,
# and after 12 s it is 4 uV against 10 uV. Its gain $k_1$ (bottom) rises at the step to about
# 0.005, against 0.003, and returns to the fixed value once the model fits again. Before the step
# both filters behave the same.
# %%
win = (t >= 9) & (t < 14)
fig, ax = plt.subplots(2, 1, sharex=True, figsize=(14, 8), layout="constrained")
ax[0].semilogy(t[win], 1000 * np.abs(fixed[0] - ecg)[win] + 1e-3, color="C1", linewidth=0.6, label="fixed $\\gamma$")
ax[0].semilogy(t[win], 1000 * np.abs(adaptive[0] - ecg)[win] + 1e-3, color="C0", linewidth=0.6, label="adaptive $\\gamma$")
ax[0].set_ylabel("|Error| (uV)")
ax[0].set_ylim(0.1, 2000)
ax[0].legend(loc="upper left", bbox_to_anchor=(1.01, 1))
ax[1].plot(t[win], fixed[5][0, win], color="C1", linewidth=1.5, label="fixed $\\gamma$")
ax[1].plot(t[win], adaptive[5][0, win], color="C0", linewidth=1.5, label="adaptive $\\gamma$")
ax[1].set_ylabel("Kalman gain $k_1$")
ax[1].set_xlabel("Time (s)")
ax[1].legend(loc="upper left", bbox_to_anchor=(1.01, 1))
for v in ax:
    v.axvline(10, color="k", linestyle=":")
    v.grid(True, which="both")
fig.suptitle("Figure 6. A step of the interference amplitude at 10 s (dotted): error of the causal filters (top) and their gain (bottom)")

# %% [markdown]
# ## 5. Harmonics: cascaded notches
# The interference now has the 3rd and 5th harmonics: 0.1, 0.05 and 0.03 mV at 60, 180 and 300 Hz.
# One Kalman notch per harmonic, each the smoother of `notch_filter_kalman_ar` with $\gamma$ =
# 1e-5, is applied in cascade (the output of one is the input of the next). An augmented model with
# a block-diagonal A, one 2 x 2 block per harmonic, is the joint alternative; it is not implemented
# in the toolbox.
# %%
harmonics = {60.0: 0.1, 180.0: 0.05, 300.0: 0.03}  # Hz: mV
pli_h = sum(amp * np.sin(2 * np.pi * fh * t + 0.4) for fh, amp in harmonics.items())
y_h = ecg + pli_h
out_h = y_h
for fh in harmonics:
    R_h = np.var(out_h, ddof=1)
    out_h = notch_filter_kalman_ar(out_h, fh, fs_e, 1.0, 1e-5 * R_h, R_h, 1.0,
                                   np.array([out_h[1], out_h[0]]), np.mean(out_h ** 2) * np.eye(2))[1]
print(f"Harmonics: SNR improvement {snr_gain(out_h, pli_h):.1f} dB")
nw = 4000                                    # Welch window (samples): 0.25 Hz resolution
S = {k: pwelch(v, np.hamming(nw), nw // 2, nw, fs_e)[0] for k, v in
     (("ECG + interference", y_h), ("after the cascade", out_h), ("clean ECG", ecg))}
f_w = pwelch(ecg, np.hamming(nw), nw // 2, nw, fs_e)[1]

# %% [markdown]
# ### Figure 7: the spectra before and after the cascade
# What to look for: the three lines (gray) are removed down to the level of the clean ECG spectrum
# (black); the cascade output (blue) lies on the clean spectrum everywhere else, apart from a narrow
# dip at each harmonic where the ECG's own power is removed as well. The record's own 50, 150 and
# 250 Hz lines are kept: the notches do not target them.
# %%
fig, ax = plt.subplots(figsize=(14, 5.5), layout="constrained")
for k, c, lw in (("ECG + interference", "0.6", 2), ("clean ECG", "k", 2), ("after the cascade", "C0", 1)):
    ax.plot(f_w, 10 * np.log10(S[k]), color=c, linewidth=lw, label=k)
ax.set_xlim(0, 350)
ax.set_xlabel("Frequency (Hz)")
ax.set_ylabel("PSD (dB re 1 mV$^2$/Hz)")
ax.grid(True)
ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1))
ax.set_title("Figure 7. Spectra before and after three cascaded Kalman notches (60, 180 and 300 Hz)")

# %% [markdown]
# ## 6. Real data: the mains line in an EEG
# Channel C3 of an I-CARE EEG (fs = 256 Hz, 39 s, physical unit not documented, "units" below)
# carries a 60 Hz mains line far above the EEG. Kalman smoother with $\gamma$ = 1e-4 (a notch of
# about 0.4 Hz at this sampling frequency), R = var(y), P0 = mean(y$^2$) I, X0 = [y(2), y(1)].
# %%
rec_eeg = load_sample("eeg_ecg_0003")
fs_g = rec_eeg["fs"]
eeg = rec_eeg["data"][0].astype(float)
eeg = eeg - np.mean(eeg)
t_g = np.arange(len(eeg)) / fs_g
R_g = np.var(eeg, ddof=1)
eeg_clean = notch_filter_kalman_ar(eeg, 60.0, fs_g, 1.0, 1e-4 * R_g, R_g, 1.0,
                                   np.array([eeg[1], eeg[0]]), np.mean(eeg ** 2) * np.eye(2))[1]
nw_g = 1024                                  # Welch window (samples): 0.25 Hz resolution
S_g, f_g = pwelch(eeg, np.hamming(nw_g), nw_g // 2, nw_g, fs_g)
S_gc = pwelch(eeg_clean, np.hamming(nw_g), nw_g // 2, nw_g, fs_g)[0]
i60 = np.argmin(np.abs(f_g - 60))
neigh = (np.abs(f_g - 60) > 2) & (np.abs(f_g - 60) < 6)
for name, Sv in (("before", S_g), ("after", S_gc)):
    print(f"EEG, {name}: 60 Hz line {10 * np.log10(Sv[i60] / np.median(Sv[neigh])):.1f} dB above the "
          "neighboring spectrum (2-6 Hz away)")

# %% [markdown]
# ### Figure 8: the EEG before and after
# What to look for: in 1 s of the EEG (top), the 60 Hz oscillation that hides the EEG is gone after
# the notch; in the spectrum (bottom), the line drops to the level of the neighboring EEG spectrum
# and the rest of the spectrum is unchanged.
# %%
zoom_g = (t_g >= 10) & (t_g < 11)
fig, ax = plt.subplots(2, 1, figsize=(14, 8), layout="constrained")
ax[0].plot(t_g[zoom_g], eeg[zoom_g], color="0.6", linewidth=1, label="recorded")
ax[0].plot(t_g[zoom_g], eeg_clean[zoom_g], "C0", linewidth=1.5, label="after the Kalman notch")
ax[0].set_xlabel("Time (s)")
ax[0].set_ylabel("C3 (units)")
ax[0].legend(loc="upper left", bbox_to_anchor=(1.01, 1))
ax[1].plot(f_g, 10 * np.log10(S_g), color="0.6", linewidth=1.5, label="recorded")
ax[1].plot(f_g, 10 * np.log10(S_gc), "C0", linewidth=1, label="after the Kalman notch")
ax[1].set_xlabel("Frequency (Hz)")
ax[1].set_ylabel("PSD (dB re 1 unit$^2$/Hz)")
ax[1].legend(loc="upper left", bbox_to_anchor=(1.01, 1))
for v in ax:
    v.grid(True)
fig.suptitle("Figure 8. A real EEG (C3, fs = 256 Hz) with a 60 Hz mains line: 1 s (top) and spectra (bottom)")

# %% [markdown]
# ## 7. Filter or smoother?
# The smoother runs backward over the filter estimates (Rauch-Tung-Striebel), so it uses the future
# samples: it has no lag and a smaller error, but it needs the whole record. The results above
# compare the two. For the amplitude-modulated interference, the smoother gains 3 dB more than the
# filter at $\gamma$ = 1e-6 and 10 dB more at 1e-5 and 1e-4. After the step, its error over
# 11-12 s is about half that of the filter (51 against 102 uV with the fixed $\gamma$, 21 against
# 44 uV with the adaptive one). Use the filter for real-time processing, and the smoother offline.
# %%
plt.show()
