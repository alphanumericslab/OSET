r"""Common-mode noise cancellation of a multichannel recording: powerline interference on four channels.

In multichannel recordings, a noise shared by all channels (common-mode noise) appears in each
channel with its own gain: powerline (50/60 Hz) pickup by the body and the cables, a moving
reference electrode, or motion. `common_mode_noise_canceller` models the data as
$X = \alpha s + X_{den}$: a single common-mode signal $s$ seen by channel $i$ with the gain
$\alpha_i$, plus the channel-specific activity. It removes the baseline of each channel (a
zero-phase lowpass filter of cutoff `fc`), fits $\alpha$ and $s$ by alternating least squares (the
best rank-one approximation of the data, on an optional subset of the samples) and subtracts
$\alpha s$. Unlike a notch filter, it needs no model of the interference waveform, so it also
removes a modulated or non-sinusoidal interference; but it removes everything along the gain
vector $\alpha$, including the part of the channels' own activity that lies in that direction. Use
it when one interference dominates all the channels with fixed gains, and the channels are many
enough for that loss to be small.

The original example used a private recording; this one uses a synthetic recording (fs = 500 Hz,
10 s, in uV), so that every component is known: four channels of independent activity (uniform noise
lowpass filtered at 30 Hz, 10 uV RMS), a 50 Hz interference whose amplitude varies between 20 and
40 uV at 0.2 Hz (gains 1, 0.8, 1.2 and 0.6), and a different linear drift per channel.

Python counterpart of matlab/examples/generic/example_common_mode_noise_canceller.m (which used
a private recording; both use the same synthetic signal: uniform random numbers match MATLAB).
"""
import matplotlib.pyplot as plt
import numpy as np

from oset._compat import linspace, pwelch, rand
from oset.generic.filters import common_mode_noise_canceller, lp_filter_zero_phase
from oset.generic.random import rng

# %% [markdown]
# ## Synthetic recording
# The channel activity, the common-mode interference and the drifts are kept separately, to measure
# the cancellation afterwards.
# %%
rng(1)
fs = 500.0                                   # sampling frequency (Hz)
n = int(10 * fs)                             # 10 s
t = np.arange(n) / fs
L = 4                                        # number of channels
gains = np.array([[1.0], [0.8], [1.2], [0.6]])  # gains of the common-mode interference
activity = lp_filter_zero_phase(rand(L, n) - 0.5, 30 / fs)  # independent activity, below 30 Hz
activity = 10 * activity / np.std(activity, axis=1, ddof=1, keepdims=True)  # 10 uV RMS
f_pl = 50.0                                  # powerline frequency (Hz)
powerline = (30 + 10 * np.sin(2 * np.pi * 0.2 * t)) * np.sin(2 * np.pi * f_pl * t)  # 20 to 40 uV
interference = gains * powerline
drift = np.arange(1, L + 1)[:, None] * linspace(0, 20, n)  # linear drifts (uV)
x = activity + interference + drift

# %% [markdown]
# ### Figure 1: the input channels
# What to look for: the same 50 Hz interference, with a different amplitude, dominates the 10 uV
# activity of every channel (0.5 s shown, the same vertical scale in all the panels).
# %%
excerpt = (t >= 4) & (t < 4.5)               # 0.5 s, for the time plots
fig, ax = plt.subplots(L, 1, sharex=True, sharey=True, figsize=(14, 8), layout="constrained")
for i in range(L):
    ax[i].plot(t[excerpt], x[i, excerpt] - np.mean(x[i, excerpt]), "k", linewidth=0.8)
    ax[i].set_ylabel(f"Channel {i + 1}\n(uV)")
    ax[i].grid(True)
ax[-1].set_xlabel("Time (s)")
fig.suptitle("Figure 1. Input channels (mean of the excerpt removed): a common 50 Hz interference with channel gains "
             "1, 0.8, 1.2 and 0.6")

# %% [markdown]
# ## Common-mode noise cancellation
# The baseline filter (`fc` = 0.5 Hz) removes the drifts. All the samples are used to fit the gains
# (`optim_indexes` empty), in 10 iterations, and no smoothing is applied to the output (`lambda` =
# 0): the channel activity extends to 30 Hz, and a smoothing would distort it.
# %%
fc, itr, lambda_ = 0.5, 10, 0
x_den, _, s, alpha, bl = common_mode_noise_canceller(x, fs, fc, itr, lambda_, None, False)
alpha = alpha.reshape(-1, 1)
s = s.ravel()
print("estimated gains relative to channel 1:", np.round(alpha.ravel() / alpha[0, 0], 3), "(true: 1, 0.8, 1.2, 0.6)")

# %% [markdown]
# ### Figure 2: the estimated common-mode reference
# What to look for: the common-mode signal, scaled by the gain of channel 1, follows the true
# interference of channel 1, its amplitude modulation over the 10 s (top) and its waveform (bottom).
# The small deviations are the part of the channel activity that lies along the gain vector, which
# the least-squares fit cannot tell from the interference.
# %%
cm1 = alpha[0, 0] * s                        # the common-mode component of channel 1 (uV)
fig, ax = plt.subplots(2, 1, figsize=(14, 7), layout="constrained")
ax[0].plot(t, cm1, color="C1", linewidth=0.5, label=r"estimated ($\alpha_1 s$)")
ax[0].plot(t, interference[0], "k:", linewidth=0.5, label="true interference")
ax[0].set_title("The whole record")
ax[1].plot(t[excerpt], cm1[excerpt], color="C1", linewidth=1.5, label=r"estimated ($\alpha_1 s$)")
ax[1].plot(t[excerpt], interference[0, excerpt], "k:", linewidth=1.5, label="true interference")
ax[1].set_xlim(4, 4.2)
ax[1].set_title("Zoom on 0.2 s")
for a in ax:
    a.set_xlabel("Time (s)")
    a.set_ylabel("Amplitude (uV)")
    a.legend(loc="upper right")
    a.grid(True)
fig.suptitle("Figure 2. Estimated common-mode reference, in the units of channel 1")

# %% [markdown]
# ### Figure 3: before and after, on three channels
# What to look for: after the cancellation (blue), each channel follows its own activity (black
# dotted, baseline removed) instead of the input (gray); the removed component $\alpha_i s$ (orange,
# drawn 80 uV lower for clarity) is the 50 Hz interference.
# %%
activity_hp = activity - lp_filter_zero_phase(activity, fc / fs)  # the activity seen through the baseline filter
zoom = (t >= 4) & (t < 4.4)
offset = 80                                  # vertical offset of the removed component (uV), for clarity
fig, ax = plt.subplots(3, 1, sharex=True, sharey=True, figsize=(14, 9), layout="constrained")
for k, i in enumerate((0, 1, 3)):
    ax[k].plot(t[zoom], x[i, zoom] - bl[i, zoom], color="0.7", linewidth=1, label="input, baseline removed")
    ax[k].plot(t[zoom], alpha[i, 0] * s[zoom] - offset, color="C1", linewidth=1,
               label=r"removed ($\alpha_i s$), 80 uV lower")
    ax[k].plot(t[zoom], x_den[i, zoom], color="C0", linewidth=1.5, label="output")
    ax[k].plot(t[zoom], activity_hp[i, zoom], "k:", linewidth=1.5, label="true activity")
    ax[k].set_ylabel(f"Channel {i + 1}\n(uV)")
    ax[k].grid(True)
ax[0].legend(loc="upper right", ncol=4)
ax[-1].set_xlabel("Time (s)")
fig.suptitle("Figure 3. Channels 1, 2 and 4 before and after the cancellation (0.4 s)")

# %% [markdown]
# ### Figure 4: the spectrum before and after
# What to look for: the 50 Hz line (shaded band) of channel 1 drops by about 30 dB, to the level of
# the activity, while the rest of the spectrum is lowered by a few dB only (the activity lost along
# the gain vector, see Figure 5).
# %%
wlen = int(2 * fs)                           # 2-s Welch windows (0.5 Hz resolution)
fig, ax = plt.subplots(figsize=(14, 5), layout="constrained")
for v, lbl, c in ((x[0] - bl[0], "input, baseline removed", "0.5"), (x_den[0], "output", "C0"),
                  (activity_hp[0], "true activity", "k")):
    P, f = pwelch(v, wlen, wlen // 2, wlen, fs)
    ax.plot(f, 10 * np.log10(P), color=c, label=lbl)
ax.axvspan(f_pl - 2, f_pl + 2, color="C1", alpha=0.25, label="50 Hz interference band")
ax.set_xlim(0, 100)
ax.set_xlabel("Frequency (Hz)")
ax.set_ylabel("PSD (dB re 1 uV^2/Hz)")
ax.legend()
ax.grid(True)
ax.set_title("Figure 4. Power spectral density of channel 1 (Welch, 2-s windows)")

# %% [markdown]
# ### Figure 5: interference reduction and activity loss per channel
# The output is the input projected away from the gain vector, $P = I - \alpha \alpha^{+}$, so the
# remaining interference is $P$ times the true interference, and the lost activity is the part of the
# (baseline-removed) activity along $\alpha$, $(I - P)$ times the activity.
# What to look for: the interference power drops by 35 to 55 dB in every channel; the price is the loss
# of the activity along $\alpha$, 4 to 10 dB below the activity power with four channels (it
# decreases with more channels).
# %%
P_perp = np.eye(L) - alpha @ np.linalg.pinv(alpha)
residual = P_perp @ interference
lost = activity_hp - P_perp @ activity_hp
reduction_db = 10 * np.log10(np.mean(interference ** 2, axis=1) / np.mean(residual ** 2, axis=1))
loss_db = 10 * np.log10(np.mean(lost ** 2, axis=1) / np.mean(activity_hp ** 2, axis=1))
print("interference power reduction (dB):", np.round(reduction_db, 1))
print("lost activity relative to the activity (dB):", np.round(loss_db, 1))
k = np.arange(1, L + 1)
fig, ax = plt.subplots(figsize=(10, 5), layout="constrained")
ax.bar(k - 0.2, reduction_db, 0.4, label="interference power reduction")
ax.bar(k + 0.2, -loss_db, 0.4, label="activity loss, below the activity power")
ax.set_xticks(k, [f"Channel {i}" for i in k])
ax.set_ylabel("dB")
ax.legend()
ax.grid(True, axis="y")
ax.set_title("Figure 5. Interference reduction and activity loss per channel")
plt.show()
