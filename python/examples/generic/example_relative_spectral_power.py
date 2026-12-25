r"""Relative spectral power: what fraction of a signal's power lies in a band, and how to read it (mains interference in a 15-lead ECG).

**What it is.** The relative spectral power of a band is the power of the signal in that band divided
by its total power. The ratio does not depend on the gain of the amplifier or on the amplitude unit
(mV or uV), so it can be compared across channels, recordings and devices, where absolute powers
cannot. Common uses include:

- the EEG rhythms, e.g. the relative delta, theta, alpha and beta powers, with the band edges set
  by the user;
- ECG signal quality, e.g. the power of the QRS band relative to a wider band (the pSQI of Q. Li,
  R. G. Mark and G. D. Clifford, Physiol. Meas. 29:15-32, 2008,
  https://doi.org/10.1088/0967-3334/29/1/002);
- heart rate variability, where the LF (0.04-0.15 Hz) and HF (0.15-0.4 Hz) powers are reported in
  normalized units (Task Force of the ESC and NASPE, Circulation 93:1043-1065, 1996,
  https://doi.org/10.1161/01.CIR.93.5.1043);
- the power-line interference in a recording, the use this example studies.

**What `relative_spectral_power` computes.** For each channel and each frequency $f_k$ it isolates
a narrow band around $f_k$ as the residual of a zero-phase notch filter: $x$ minus
$x$ notch-filtered at $f_k$, with quality factor $Q_k$, so that the -3 dB bandwidth of a single pass
is $f_k/Q_k$. The result is the energy of that residual divided by the energy of the channel. It
measures line components (mains and its harmonics, a pacing artifact, a stimulation frequency),
and a wide band if $Q$ is small.

This example adds a 50 Hz interference and its third harmonic to a 15-lead ECG and measures them.
It shows the signal and its spectrum with the bands, compares the relative powers of the channels
before and after the interference is added, follows the relative power in sliding windows across a
change of the interference, shows that the ratio does not change with the gain, and compares the
notch-based measure with a Welch band-power ratio.

Python twin of matlab/examples/generic/example_relative_spectral_power.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset._compat import pwelch
from oset.generic.filters import lp_filter_zero_phase
from oset.generic.time_frequency import relative_spectral_power

# %% [markdown]
# ## The ECG and the added interference
# The 15 leads of a PTB record (the first 15 s, 1 kHz, mV, baseline removed with a 1 Hz lowpass). A
# mains interference common to all the leads is added: 0.05 mV at 50 Hz and 0.05 mV at 150 Hz.
# The relative powers are measured at 50, 100 and 150 Hz with Q = 35, which gives single-pass
# bandwidths of 1.4, 2.9 and 4.3 Hz. No interference is added at 100 Hz, which serves as a control.
# %%
rec = load_sample("ecg_0011")
fs = rec["fs"]                               # Hz
names = ["I", "II", "III", "aVR", "aVL", "aVF", "V1", "V2", "V3", "V4", "V5", "V6", "vx", "vy", "vz"]
data = rec["data"][:, :15000]
data = data - lp_filter_zero_phase(data, 1 / fs)
t = np.arange(data.shape[1]) / fs
f0 = 50.0                                    # Hz
mains = 0.05 * np.sin(2 * np.pi * f0 * t + np.pi / 9) + 0.05 * np.sin(2 * np.pi * 3 * f0 * t + np.pi / 6)  # mV
x = data + mains
freqs = [f0, 2 * f0, 3 * f0]                 # Hz
Q_factor = 35
harmonics_ratios_percentage = 100 * relative_spectral_power(x, fs, freqs, Q_factor)
clean_ratios_percentage = 100 * relative_spectral_power(data, fs, freqs, Q_factor)
for k in range(len(names)):
    print(f"{names[k]:>3}: RMS {1000 * np.std(data[k]):5.0f} uV; relative power (%) at 50/100/150 Hz: "
          f"recorded {clean_ratios_percentage[k, 0]:.3f}/{clean_ratios_percentage[k, 1]:.4f}/"
          f"{clean_ratios_percentage[k, 2]:.4f}, with the interference "
          f"{harmonics_ratios_percentage[k, 0]:.2f}/{harmonics_ratios_percentage[k, 1]:.4f}/"
          f"{harmonics_ratios_percentage[k, 2]:.2f}")
i_big, i_small = int(np.argmax(np.std(data, axis=1))), int(np.argmin(np.std(data, axis=1)))

# %% [markdown]
# ### Figure 1: the same interference in a large and a small lead
# What to look for: the same 0.05 mV interference is barely visible on the lead of largest amplitude
# (top) but dominates the lead of smallest amplitude (bottom, same mV scale). Its relative power
# is therefore very different in the two leads, although its absolute power is the same.
# %%
seg = (t >= 5) & (t < 6.5)
fig, ax = plt.subplots(2, 1, sharex=True, sharey=True, figsize=(14, 6), layout="constrained")
for v, k in zip(ax, (i_big, i_small)):
    v.plot(t[seg], x[k, seg], color="C0", linewidth=0.9)
    v.set_ylabel(f"{names[k]} (mV)")
    v.set_title(f"Lead {names[k]}: relative power {harmonics_ratios_percentage[k, 0]:.2f} % at 50 Hz, "
                f"{harmonics_ratios_percentage[k, 2]:.2f} % at 150 Hz", fontsize=10)
    v.grid(True)
ax[-1].set_xlabel("Time (s)")
fig.suptitle("Figure 1. ECG with a 50 and 150 Hz interference of 0.05 mV each (1.5 s, two leads, same scale)")

# %% [markdown]
# ### Figure 2: the spectrum and the measured bands
# The Welch spectrum of the smallest lead (Hamming windows of 2 s, 0.5 Hz resolution), with the
# nominal bands $f_k \pm f_k/(2Q)$ shaded and labelled with their relative powers.
# What to look for: the two added lines stand far above the ECG spectrum, and the narrow bands
# capture them. The band at 100 Hz holds only the ECG spectrum, whose power there is a tiny
# fraction of the total. The ECG power is concentrated below 40 Hz, which is why the line
# components dominate their narrow bands but stay small in the total.
# %%
nw = 2000
S, f = pwelch(x[i_small], np.hamming(nw), nw // 2, nw, fs)
fig, ax = plt.subplots(figsize=(14, 5.5), layout="constrained")
ax.plot(f, 10 * np.log10(S), color="C0", linewidth=1)
for k, fk in enumerate(freqs):
    ax.axvspan(fk - fk / (2 * Q_factor), fk + fk / (2 * Q_factor), color="C3", alpha=0.3)
    ax.annotate(f"{fk:g} Hz: {harmonics_ratios_percentage[i_small, k]:.2g} %", (fk, -30), xytext=(fk + 4, -32),
                fontsize=10, color="C3")
ax.set_xlim(0, 200)
ax.set_ylim(-95, -15)
ax.set_xlabel("Frequency (Hz)")
ax.set_ylabel("PSD (dB re 1 mV$^2$/Hz)")
ax.grid(True)
ax.set_title(f"Figure 2. Spectrum of lead {names[i_small]} with the measured bands (shaded, Q = {Q_factor})")

# %% [markdown]
# ### Figure 3: relative powers of all the leads, before and after the interference
# What to look for: the recorded ECG (top) already has a little 50 Hz power of its own, from the
# real mains of the recording: 0.01-0.4 %, most in lead III. With the added interference (bottom),
# the 50 and 150 Hz shares are nearly equal within each lead, as the two lines have the same
# amplitude. They range from 0.27 % in V5, the lead of largest amplitude, to 15-17 % in III, the
# smallest. The 100 Hz control stays below 0.015 % in every lead (log scale).
# %%
fig, ax = plt.subplots(2, 1, sharex=True, sharey=True, figsize=(14, 7), layout="constrained")
xk = np.arange(len(names))
for v, r, title in ((ax[0], clean_ratios_percentage, "recorded ECG"),
                    (ax[1], harmonics_ratios_percentage, "with the added 50 and 150 Hz interference")):
    for j, (fk, c) in enumerate(zip(freqs, ("C3", "C2", "C1"))):
        v.bar(xk + (j - 1) * 0.27, r[:, j], 0.27, color=c, label=f"{fk:g} Hz")
    v.set_yscale("log")
    v.set_ylabel("Relative power (%)")
    v.set_title(title, fontsize=10)
    v.grid(True, axis="y")
ax[0].legend(loc="upper left", bbox_to_anchor=(1.01, 1))
ax[1].set_xticks(xk)
ax[1].set_xticklabels(names)
ax[1].set_xlabel("Lead")
fig.suptitle(f"Figure 3. Relative power at 50, 100 and 150 Hz (Q = {Q_factor}) per lead, before (top) and after (bottom) adding the interference")

# %% [markdown]
# ## Relative power over time
# Lead II with a 50 Hz interference of 0.01 mV for the first 8 s, rising to 0.1 mV at t = 8 s (an
# electrode losing contact, for example). The relative power at 50 Hz is measured in sliding windows
# of 2 s, every 0.25 s.
# %%
amp = np.where(t < 8, 0.01, 0.1)             # mV
x_step = data[1] + amp * np.sin(2 * np.pi * f0 * t)
win, hop = int(2 * fs), int(0.25 * fs)
starts = np.arange(0, len(t) - win + 1, hop)
t_win = (starts + win / 2) / fs
r_win = np.array([100 * relative_spectral_power(x_step[s0:s0 + win], fs, [f0], Q_factor)[0, 0] for s0 in starts])
print(f"Lead II, sliding windows: {np.median(r_win[t_win < 6]):.3f} % before the change, "
      f"{np.median(r_win[t_win > 10]):.2f} % after it")

# %% [markdown]
# ### Figure 4: the relative power follows the interference
# What to look for: the relative power at 50 Hz (bottom) jumps by a factor of about 100 at the change
# (dotted), which multiplies the interference amplitude by 10, and it stays flat on either side. The
# transition lasts one window (2 s): each window mixes the two levels while it overlaps the change.
# %%
fig, ax = plt.subplots(2, 1, sharex=True, figsize=(14, 6.5), layout="constrained")
ax[0].plot(t, x_step, linewidth=0.5)
ax[0].set_ylabel("Lead II (mV)")
ax[1].semilogy(t_win, r_win, "o-", markersize=3)
ax[1].set_ylabel("Relative power at 50 Hz (%)")
ax[1].set_xlabel("Time (s), window centre")
for v in ax:
    v.axvline(8, color="k", linestyle=":")
    v.grid(True, which="both")
fig.suptitle("Figure 4. Lead II with a 50 Hz interference that rises at 8 s (dotted, top) and its relative power in 2-s windows (bottom)")

# %% [markdown]
# ## Robustness to the gain
# The same signal recorded with a gain 10 times larger (or in units 10 times smaller): the absolute
# power of the band is multiplied by 100, its relative power is unchanged.
# %%
lead = i_small
band_power = {}
rel_power = {}
for g in (1.0, 10.0):
    xs = g * x[lead]
    rel_power[g] = 100 * relative_spectral_power(xs, fs, [f0], Q_factor)[0, 0]
    band_power[g] = rel_power[g] / 100 * np.mean(xs ** 2)   # mean power of the 50 Hz band (mV^2)
    print(f"gain {g:g}: power of the 50 Hz band {band_power[g]:.3e} mV^2, relative power {rel_power[g]:.4f} %")

# %% [markdown]
# ### Figure 5: absolute against relative power
# What to look for: the absolute band power (left, log scale) is 100 times larger with the gain of
# 10; the relative power (right) is the same to all the printed digits.
# %%
fig, ax = plt.subplots(1, 2, figsize=(12, 4.5), layout="constrained")
labels = ["gain 1", "gain 10"]
ax[0].bar(labels, [band_power[1.0], band_power[10.0]], color=["C0", "C1"])
ax[0].set_yscale("log")
ax[0].set_ylabel("Power of the 50 Hz band (mV$^2$)")
ax[1].bar(labels, [rel_power[1.0], rel_power[10.0]], color=["C0", "C1"])
ax[1].set_ylabel("Relative power at 50 Hz (%)")
for v in ax:
    v.grid(True, axis="y", which="both")
fig.suptitle(f"Figure 5. Lead {names[lead]} at two gains: absolute (left) and relative (right) power of the 50 Hz band")

# %% [markdown]
# ## The choice of estimator and band
# The same quantity, the share of the 50 Hz line in the power of the smallest lead, measured by
# `relative_spectral_power` for Q from 5 to 200, and by a Welch band-power ratio over the same
# nominal band $50 \pm 25/Q$ Hz (the sum of the PSD bins in the band over the sum of all the bins)
# with Hamming windows of 0.5, 2 and 8 s.
# %%
Q_sweep = np.array([5, 10, 20, 35, 50, 100, 200])
r_notch = np.array([100 * relative_spectral_power(x[i_small], fs, [f0], q)[0, 0] for q in Q_sweep])
r_welch = {}
for wl in (0.5, 2.0, 8.0):
    nwl = int(wl * fs)
    Sw, fw = pwelch(x[i_small], np.hamming(nwl), nwl // 2, nwl, fs)
    r_welch[wl] = np.array([100 * np.sum(Sw[np.abs(fw - f0) <= f0 / (2 * q)]) / np.sum(Sw) for q in Q_sweep])
print("Relative power at 50 Hz (%) per Q:", dict(zip(Q_sweep.tolist(), np.round(r_notch, 3).tolist())))
for wl, v in r_welch.items():
    print(f"  Welch, {wl:g} s windows:", dict(zip(Q_sweep.tolist(), np.round(v, 3).tolist())))

# %% [markdown]
# ### Figure 6: the number depends on how it is measured
# What to look for: for a wide band (small Q), all the estimates are close (15-17 %), because the
# band holds the whole line and some of the ECG around it. As the band narrows, the notch estimate
# (black) decreases slowly toward the share of the line itself, 14.8 % at Q = 35 and 13.9 % at
# Q = 200, where its band no longer holds all of the line. The Welch estimate depends on its
# window. With 0.5 s windows (2 Hz bins) the band holds a single bin for Q of 20 and more, which
# holds only part of the line spread by the leakage of the window (10.6 %). With 2 s windows the
# same happens from Q = 100 on (11.5 %). 8 s windows follow the notch estimate. The window must
# resolve the band, and its leakage spreads a line over neighbouring bins.
# %%
fig, ax = plt.subplots(figsize=(11, 5.5), layout="constrained")
ax.semilogx(Q_sweep, r_notch, "ko-", linewidth=2, label="relative_spectral_power (notch residual)")
for wl, c in zip(r_welch, ("C0", "C1", "C2")):
    ax.semilogx(Q_sweep, r_welch[wl], "s--", color=c, label=f"Welch band ratio, {wl:g} s windows")
ax.set_xlabel("Quality factor Q (band = f0/Q)")
ax.set_ylabel(f"Relative power at 50 Hz, lead {names[i_small]} (%)")
ax.grid(True, which="both")
ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1))
ax.set_title("Figure 6. The 50 Hz relative power measured by two estimators and several bands")

# %% [markdown]
# ## How to read these numbers
# A relative power is a share: it says how much of the signal is in the band, not how strong the
# band is. A large value can mean a strong component or a weak signal elsewhere, as for the small
# leads above. For narrow line components, 0.1 % of the power is already a visible line, and a few
# percent is a line that dominates the trace of a small lead. For the wide EEG bands, the shares
# add to about 100 % only if the bands cover the analysed range without gaps or overlaps; this
# function measures each band separately, and its bands may overlap. Pitfalls:
#
# - the mains and its harmonics fall in some bands (e.g. 50 Hz in the EEG gamma band) and should be
#   removed or excluded first;
# - bins near 0 Hz (baseline wander) and near fs/2 (anti-aliasing filter) can dominate the total
#   power, so remove the baseline or restrict the total to the band of interest;
# - a narrow band needs a long record, both for the notch transients and for the frequency
#   resolution of a spectral estimate;
# - compare values only when they were computed with the same estimator, band edges and window.
plt.show()
