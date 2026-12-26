r"""Local growth and decay rates of a signal with exponential_fit_sliding: the time constants of a two-phase
recovery curve, with a causal and a centered window.

Many quantities change by a constant ratio per unit of time: a tracer that washes out, the envelope of a damped
oscillation, a physiological variable that recovers after a stimulus, a count that grows. On a logarithmic scale
such a signal is a straight line, whose slope is the rate $g$ of $x(t) = a\,e^{g t}$ (1/s); $1/|g|$ is the time
constant and $\ln 2/|g|$ the half-life or doubling time. `exponential_fit_sliding` fits this line by least
squares in a sliding window and returns the rate at every sample, so that a rate that changes with time can be
followed.

The example is a synthetic recovery curve with two phases, a fast decay (time constant 20 s) followed by a slow
one (120 s), with multiplicative noise. The values are those of a quantity above its resting level, in arbitrary
units (a.u.); the function needs a strictly positive signal, so a baseline must be subtracted first when there is
one.

What to look for: on a logarithmic axis the two phases are two straight lines; the estimated rate steps from the
first slope to the second; the causal window reports the change late, by about half its length, and the centered
window does not; a shorter window reacts faster and is noisier.

Python twin of matlab/examples/generic/example_exponential_fit_sliding.m.
"""
import matplotlib.pyplot as plt
import numpy as np

from oset._compat import randn
from oset.generic.modeling import exponential_fit_sliding

# %% [markdown]
# ## A two-phase recovery curve
# Synthetic signal, 240 s at 2 Hz: from 100 a.u. the signal decays with a time constant of 20 s until t = 60 s,
# then with a time constant of 120 s. The noise is multiplicative (log-normal, 5 % standard deviation), as for a
# quantity measured with a constant relative error.
# %%
fs = 2.0  # Hz
T = 480
t = np.arange(T) / fs  # s
t_change = 60.0  # s
tau_fast, tau_slow = 20.0, 120.0  # s
rate_true = np.where(t < t_change, -1 / tau_fast, -1 / tau_slow)  # 1/s
x_clean = 100.0 * np.exp(np.cumsum(rate_true) / fs)
x = x_clean * np.exp(0.05 * randn(1, T).ravel())

# %% [markdown]
# ## Sliding fits
# Windows of 30 s (61 samples), causal (the window ends at the sample: usable in real time) and centered (the
# window surrounds the sample), and a shorter centered window of 10 s (21 samples). `rate` is in 1/s because `fs`
# is in Hz; `fit` is the value of the fitted exponential at each sample.
# %%
wlen_long = 61  # samples (30 s)
wlen_short = 21  # samples (10 s)
rate_causal, fit_causal = exponential_fit_sliding(x, wlen_long, fs, True)
rate_centered, fit_centered = exponential_fit_sliding(x, wlen_long, fs, False)
rate_short, fit_short = exponential_fit_sliding(x, wlen_short, fs, False)

fast = (t >= 20) & (t <= 40)
slow = (t >= 120) & (t <= 200)
tau_fast_est = -1 / np.mean(rate_centered[fast])
tau_slow_est = -1 / np.mean(rate_centered[slow])
print(f"time constant of the fast phase: {tau_fast_est:.1f} s (true {tau_fast:.0f} s)")
print(f"time constant of the slow phase: {tau_slow_est:.1f} s (true {tau_slow:.0f} s)")
print(f"half-life of the slow phase: {np.log(2) * tau_slow_est:.1f} s")
print(f"scatter of the rate in the slow phase: 30 s window {np.std(rate_centered[slow]):.5f} 1/s, "
      f"10 s window {np.std(rate_short[slow]):.5f} 1/s")

# %% [markdown]
# ## The signal and its local exponential fit
# The noisy signal, the noise-free curve and the centered 30 s fit, on a logarithmic amplitude axis. What to look
# for: each phase is a straight line on this axis, and the slope changes at 60 s (dotted line); the fit follows
# the noise-free curve and is undefined (not drawn) over half a window at each end.
# %%
plt.figure(figsize=(10, 4))
plt.semilogy(t, x, ".", color="0.6", ms=4, label="noisy signal")
plt.semilogy(t, x_clean, "k", lw=2, label="noise-free signal")
plt.semilogy(t, fit_centered, color="tab:red", label="centered fit, 30 s window")
plt.axvline(t_change, color="k", ls=":")
plt.xlabel("time (s)")
plt.ylabel("amplitude (a.u., logarithmic)")
plt.title("Two-phase exponential recovery and its sliding fit")
plt.legend()
plt.grid(True, which="both")
plt.tight_layout()

# %% [markdown]
# ## The rate with a causal and a centered window
# The true rate and the two estimates with the 30 s window. What to look for: both estimates take one window
# length (30 s) to go from the first rate to the second; the centered one crosses the midpoint at the time of the
# change (60 s), the causal one 15 s later, because its window looks back only.
# %%
plt.figure(figsize=(10, 4))
plt.plot(t, rate_true, "k", lw=2, label="true rate")
plt.plot(t, rate_causal, color="tab:blue", label="causal window, 30 s")
plt.plot(t, rate_centered, color="tab:red", label="centered window, 30 s")
plt.axvline(t_change, color="k", ls=":")
plt.xlabel("time (s)")
plt.ylabel("rate (1/s)")
plt.title("A causal window reports a change of rate late by half its length")
plt.legend(loc="lower right")
plt.grid(True)
plt.tight_layout()

# %% [markdown]
# ## The window length
# The centered estimates with the 30 s and the 10 s windows. What to look for: the short window follows the change
# of rate in 10 s instead of 30 s, at the price of a much larger scatter: the scatter of a slope fitted to white
# noise decreases as the window length to the power 3/2.
# %%
plt.figure(figsize=(10, 4))
plt.plot(t, rate_short, color="tab:orange", label="centered window, 10 s")
plt.plot(t, rate_centered, color="tab:red", label="centered window, 30 s")
plt.plot(t, rate_true, "k", lw=2, label="true rate")
plt.axvline(t_change, color="k", ls=":")
plt.xlabel("time (s)")
plt.ylabel("rate (1/s)")
plt.title("A shorter window reacts faster and is noisier")
plt.legend(loc="lower right")
plt.grid(True)
plt.tight_layout()
plt.show()
