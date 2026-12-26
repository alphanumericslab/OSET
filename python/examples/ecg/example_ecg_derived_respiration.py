"""Respiration from the ECG: R-peak amplitude modulation, fusion of the leads and breath detection.

Breathing moves the heart relative to the electrodes and changes the impedance of the thorax, so the
amplitude of the R wave rises and falls with every breath. resp_est_ecg reads this modulation: one amplitude
per beat, interpolated on a uniform time grid and band-pass filtered in the respiratory band. Each lead sees
the modulation with its own depth and sign; resp_fusion_pca combines the estimates of the leads into their
first principal component, and resp_features finds the breaths of the result and the breath-to-breath period.

The example first checks the estimator on a synthetic ECG whose R amplitudes follow a known respiration, and
then applies the three functions to the 12 standard leads of the PTB record ecg_0009 (60 s at 1000 Hz, in mV),
which has no respiration channel: there the check is the agreement between the leads.

What to look for: on the synthetic ECG the estimate follows the true respiration; on the real record the
leads show the same wave (some upside down), their first principal component explains most of their variance,
and the breaths found on it give a steady rate of about 19 breaths/min. Try a single lead instead of the
fusion, a narrower respiratory band, or a respiration faster than half the heart rate in the synthetic ECG
(the beats then sample it too slowly and the estimate is aliased).

Reference: P. H. Charlton et al., "An assessment of algorithms to estimate respiratory rate from the
electrocardiogram and photoplethysmogram," Physiol. Meas., 37(4):610-626, 2016,
doi:10.1088/0967-3334/37/4/610.

Python twin of matlab/examples/ecg/example_ecg_derived_respiration.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset._compat import rand
from oset.ecg.peak_detection import peak_det_likelihood
from oset.generic.filters import lp_filter_zero_phase
from oset.generic.random import rng
from oset.resp import resp_est_ecg, resp_features, resp_fusion_pca

# %% [markdown]
# ## The record and its R peaks
# The 12 standard leads of ecg_0009 (mV). The baseline of every lead (a zero-phase lowpass at 0.5 Hz, below the
# heart rate) is removed, since the amplitude of a beat is read at its R peak. The R peaks are detected on lead II
# with `peak_det_likelihood` and used for all the leads (sample indexes: 0-based in Python, 1-based in MATLAB).
# %%
rec = load_sample("ecg_0009")
fs = rec["fs"]  # Hz
lead_names = rec["channel_names"][:12]
f_baseline = 0.5  # Hz, cutoff of the baseline estimate
ecg = rec["data"][:12, :]  # mV
ecg = ecg - lp_filter_zero_phase(ecg, f_baseline / fs)
lead = 1  # lead II (0-based)
_, r_idx, _, _ = peak_det_likelihood(ecg[lead, :], fs)
r_idx = np.asarray(r_idx, dtype=int)
t_ecg = np.arange(ecg.shape[1]) / fs  # s
heart_rate = 60 * fs / np.mean(np.diff(r_idx))  # beats/min
print(f"{len(r_idx)} R peaks, mean heart rate {heart_rate:.1f} beats/min")

# %% [markdown]
# ## A synthetic ECG with a known respiration
# Every R peak of the record becomes a Gaussian R wave (width 10 ms) whose amplitude is 1 + 0.2 sin(2 pi 0.25 t) mV
# at the time t of the beat: a respiration of 15 breaths/min with a modulation depth of 20%, sampled by the real,
# irregular heart beats. Uniform white noise (standard deviation 0.02 mV, rand after rng(0): the same numbers in
# MATLAB and Python) is added. `resp_est_ecg` returns the estimate at 10 Hz, with zero mean and unit variance, so
# the true respiration is scaled in the same way before the comparison.
#
# What to look for in the figure: the R peaks (red) rise and fall slowly (top); the estimate read from them
# (bottom) lies on the true respiration, except in the first and last seconds, where the band-pass filter has no
# signal on one side.
# %%
f_true = 0.25  # Hz, true respiratory rate
depth = 0.2  # modulation depth of the R amplitude
w_r = 0.010  # s, width of the synthetic R wave
noise_sd = 0.02  # mV
rng(0)
ecg_syn = noise_sd * np.sqrt(12) * (rand(1, len(t_ecg)).ravel() - 0.5)  # mV
for r in r_idx:
    seg = slice(max(r - 50, 0), min(r + 51, len(t_ecg)))
    ecg_syn[seg] += (1 + depth * np.sin(2 * np.pi * f_true * t_ecg[r])) * np.exp(
        -((t_ecg[seg] - t_ecg[r]) ** 2) / (2 * w_r ** 2))
resp_syn, t_resp = resp_est_ecg(ecg_syn, fs, r_idx)
fs_resp = 10.0  # Hz, the default output rate of resp_est_ecg
resp_true = np.sin(2 * np.pi * f_true * t_resp)
resp_true = resp_true / np.std(resp_true, ddof=1)
inner = (t_resp >= 5) & (t_resp <= t_resp[-1] - 5)  # away from the two ends
corr_syn = np.corrcoef(resp_syn[inner], resp_true[inner])[0, 1]
print(f"synthetic ECG: correlation of the estimate with the true respiration {corr_syn:.3f}")

t_view = 30.0  # s shown
fig, ax = plt.subplots(2, 1, figsize=(14, 6), sharex=True)
ax[0].plot(t_ecg, ecg_syn, "k", linewidth=0.6, label="synthetic ECG")
ax[0].plot(t_ecg[r_idx], ecg_syn[r_idx], "rv", markersize=5, label="R peaks")
ax[0].set_ylabel("amplitude (mV)")
ax[0].set_title("Synthetic ECG: the R amplitudes follow a respiration of 15 breaths/min")
ax[0].legend(loc="upper left", bbox_to_anchor=(1.01, 1), fontsize=8)
ax[1].plot(t_resp, resp_true, color="0.5", linewidth=3, label="true respiration")
ax[1].plot(t_resp, resp_syn, "C0", linewidth=1.2, label="resp_est_ecg")
ax[1].set_ylabel("respiration (unit variance)")
ax[1].set_xlabel("time (s)")
ax[1].set_title(f"The estimate follows the true respiration (correlation {corr_syn:.2f})")
ax[1].legend(loc="upper left", bbox_to_anchor=(1.01, 1), fontsize=8)
for a in ax:
    a.grid(True)
    a.set_xlim(0, t_view)
fig.tight_layout()

# %% [markdown]
# ## One estimate per lead of the real record
# `resp_est_ecg` is applied to each of the 12 leads with the same R peaks. The sign of an estimate depends on the
# lead (the R wave of aVR is negative, for example), and so does its quality: a lead in which the R amplitude
# changes little with breathing gives a noisier estimate.
#
# What to look for in the figure: four of the leads, one below the other (each has unit variance; they are
# shifted by 4 for display). The same slow wave, of a period of about 3 s, is seen in all of them; some of them
# are inverted with respect to the others.
# %%
resp_leads = np.vstack([resp_est_ecg(ecg[k, :], fs, r_idx)[0] for k in range(ecg.shape[0])])
shown = [0, 1, 6, 10]  # leads I, II, V1 and V5 (0-based)
fig, ax = plt.subplots(figsize=(14, 5))
for j, k in enumerate(shown):
    ax.plot(t_resp, resp_leads[k, :] - 4 * j, linewidth=1.2, label=f"lead {lead_names[k].upper()}")
ax.set_yticks([-4 * j for j in range(len(shown))])
ax.set_yticklabels([lead_names[k].upper() for k in shown])
ax.set_xlabel("time (s)")
ax.set_ylabel("respiration estimate of the lead (unit variance, shifted)")
ax.set_title("ecg_0009: the R amplitudes of the leads carry the same respiratory wave")
ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1), fontsize=8)
ax.grid(True)
ax.set_xlim(0, t_resp[-1])
fig.tight_layout()

# %% [markdown]
# ## Fusion of the leads
# `resp_fusion_pca` standardizes the estimates and returns their first principal component: the combination of
# the leads with the largest variance, in which the respiration (common to the leads) adds up and the errors
# (specific to each lead) do not. Lead II sets the sign. The fraction of the variance that the component explains
# measures how much the leads have in common: 1/12 for unrelated leads, 1 for identical ones.
#
# What to look for in the figure: the estimates of the 12 leads (gray, each with the sign that agrees with the
# component) scatter around the fused respiration (blue), which is smoother than any of them.
# %%
resp_pc1, explained, channels = resp_fusion_pca(resp_leads, lead)
signs = np.sign(resp_leads @ resp_pc1)  # +1 for the leads in phase with the component, -1 for the inverted ones
print(f"{len(channels)} leads used; the first principal component explains {100 * explained:.1f}% of the variance")
print("inverted leads:", ", ".join(lead_names[k].upper() for k in np.flatnonzero(signs < 0)))

fig, ax = plt.subplots(figsize=(14, 4.5))
for k in range(resp_leads.shape[0]):
    ax.plot(t_resp, signs[k] * resp_leads[k, :], color="0.7", linewidth=0.6,
            label="the 12 leads (sign aligned)" if k == 0 else None)
ax.plot(t_resp, resp_pc1, "C0", linewidth=2, label="resp_fusion_pca")
ax.set_xlabel("time (s)")
ax.set_ylabel("respiration (unit variance)")
ax.set_title(f"The first principal component of the leads explains {100 * explained:.0f}% of their variance")
ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1), fontsize=8)
ax.grid(True)
ax.set_xlim(0, t_resp[-1])
fig.tight_layout()

# %% [markdown]
# ## Breaths and respiratory rate
# `resp_features` finds the breaths (the maxima of the respiration) and the breath-to-breath period. Its inputs
# are set for this signal: the fused respiration has unit variance and no spikes, so the spike threshold (in the
# unit of the signal) is set to 3; the signal is sampled at 10 Hz, so the smoothing cutoff is 1 Hz (it must be
# below 5 Hz, half the sampling frequency). The other inputs keep their defaults (an initial rate of 15
# breaths/min, which the function refines).
#
# What to look for in the figure: one mark per breath on the fused respiration (top) and the rate of each breath
# (bottom). From 10 s on the rate is steady around its median. In the first 10 s the R amplitudes change little
# (shallow breathing, or none): the marks there are far apart and the low rates they give are not reliable, which
# is why the median, and not the mean, summarizes the record.
# %%
spike_threshold = 3.0  # in the unit of the signal (here: standard deviations)
f_resp = 0.25  # Hz, initial respiratory rate
f_trend = 0.05  # Hz
f_smooth = 1.0  # Hz
feat = resp_features(resp_pc1, fs_resp, spike_threshold, f_resp, f_trend, f_smooth)
breaths = feat["breath_indexes"]
rate = feat["rate"]  # breaths/min
rate_median = np.median(rate)
print(f"{len(breaths)} breaths, median rate {rate_median:.1f} breaths/min")

fig, ax = plt.subplots(2, 1, figsize=(14, 6), sharex=True)
ax[0].plot(t_resp, resp_pc1, "C0", linewidth=1.2, label="fused respiration")
ax[0].plot(t_resp[breaths], resp_pc1[breaths], "rv", markersize=7, label="breaths (resp_features)")
ax[0].set_ylabel("respiration (unit variance)")
ax[0].set_title(f"{len(breaths)} breaths in {t_resp[-1]:.0f} s")
ax[0].legend(loc="upper left", bbox_to_anchor=(1.01, 1), fontsize=8)
ax[1].plot(t_resp[breaths], rate, "o-", color="C1", label="rate of each breath")
ax[1].axhline(rate_median, color="k", linestyle="--", linewidth=1, label=f"median {rate_median:.1f} breaths/min")
ax[1].set_ylabel("respiratory rate (breaths/min)")
ax[1].set_xlabel("time (s)")
ax[1].set_title("Breath-to-breath respiratory rate")
ax[1].legend(loc="upper left", bbox_to_anchor=(1.01, 1), fontsize=8)
for a in ax:
    a.grid(True)
    a.set_xlim(0, t_resp[-1])
fig.tight_layout()

plt.show()
