"""Single-channel fetal ECG extraction: the maternal ECG is estimated by the EKF/EKS and subtracted.

Single-channel fetal ECG extraction: the maternal ECG of an abdominal channel is estimated by the
EKF/EKS of the Gaussian-kernel ECG model, synchronized with the maternal R-peaks of a reference
(thoracic) channel, and subtracted. The residual contains the fetal ECG and noise.

The steps are: maternal R-peaks of the reference channel, cardiac phase, baseline removal of the
abdominal channel (two median filters), the EKF/EKS estimate of the maternal ECG (the local helper
`ekf_beat_model`: average beat, Gaussian-kernel fit, EKF/EKS), its subtraction, and the fetal
R-peaks of the residual. The record comes with a fetal ECG extracted from the same channel by
another method (fetal_ecg_0007, method not documented), used here as a reference: it is not a
ground truth, but it measures the agreement of the residuals with an independent extraction.

What to look for: the fetal beats in the residual between and under the maternal beats; the
residual maternal QRS complexes, where the model does not follow the beat changes; and, against
the reference, the correlation of the EKF (causal) and EKS (smoothed) residuals and their fetal
R-peaks. In this run the EKS residual is closer to the reference (correlation about 0.92, against
0.85 for the EKF), but the fetal R-peak detector misses two fetal beats of the EKS residual that it
finds in the EKF residual and in the reference.

Python twin of matlab/examples/fetal-ecg/example_fecg_extraction_ekf.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))  # _ekf helper
from _ekf import ekf_beat_model
from oset_examples import load_sample

from oset.ecg import phase_calculator, phase_shifter
from oset.ecg.peak_detection import peak_det_likelihood
from oset.generic.filters import baseline_sliding_window_twice, lp_filter_zero_phase

# %% [markdown]
# ## Data and maternal R-peaks
# 10 s (16000 samples at 1600 Hz) of an abdominal channel and of a maternal reference ECG (units
# not documented). The maternal R-peaks of the reference, after baseline wander removal (zero-phase
# lowpass at 0.5 Hz subtracted), are detected with `peak_det_likelihood`: `filter_type` 'WAVELET'
# (the QRS-band wavelet details, the detector's filter for raw ECG) and `PEAK_SIGN` 'POS' (the
# maternal R-peaks of this reference are positive).
# %%
N = 16000  # segment length (samples)
rec = load_sample("fetal_ecg_0006")
fs = rec["fs"]
data = rec["data"][0, :N]
ref = load_sample("ecg_0013")["data"][0, :N]
ref = ref - lp_filter_zero_phase(ref, 0.5 / fs)
fref = load_sample("fetal_ecg_0007")["data"][0, :N]  # reference fetal ECG (another extraction)
t = np.arange(N) / fs
_, _, mpk, _ = peak_det_likelihood(ref, fs, {"filter_type": "WAVELET", "PEAK_SIGN": "POS"})
peaks = np.zeros(N)
peaks[mpk] = 1  # impulse train at the maternal R-peaks
print(f"{len(mpk)} maternal R-peaks, median RR {1000 * np.median(np.diff(mpk)) / fs:.0f} ms")

# %% [markdown]
# ## Maternal ECG estimation and cancellation
# The phase domain uses fs/4 bins; the baseline is the cascade of two median filters of 0.2 and
# 0.6 s (longer than the QRS complex and the T wave); the maternal ECG estimate is subtracted from
# the abdominal channel together with the baseline.
# %%
phase, phasepos = phase_calculator(peaks)
pphase = phase_shifter(phase, 0)
bins = int(fs / 4)  # number of phase bins
bsline = baseline_sliding_window_twice(data, fs * 0.2, fs * 0.6, "md")[0]
x = data - bsline
ECG_ekf, _, ECG_eks, _ = ekf_beat_model(x, peaks, pphase, phase, fs, bins, [0.1, 0.05, 0.05, 0.01], 0.7)
Denoised_ekf = data - ECG_ekf - bsline  # the maternal ECG removed, by EKF
Denoised_eks = data - ECG_eks - bsline  # the maternal ECG removed, by EKS

# %% [markdown]
# ## Fetal R-peaks and the comparison with the reference
# The fetal R-peaks of each residual and of the reference, with `peak_det_likelihood`:
# `min_peak_distance` 0.15 s (fetal RR intervals stay above 0.3 s, so two fetal beats cannot fall
# in one window; the default, 0.2 s, is set for adult heart rates) and `PEAK_SIGN` 'AUTO'. A
# detected fetal R-peak matches the reference when it is within 50 ms of a reference R-peak.
# %%
fparams = {"filter_type": "WAVELET", "PEAK_SIGN": "AUTO", "min_peak_distance": 0.15}
fpk = {name: peak_det_likelihood(sig, fs, fparams)[2]
       for name, sig in (("reference", fref), ("EKF", Denoised_ekf), ("EKS", Denoised_eks))}
corr = {}
for name, sig in (("EKF", Denoised_ekf), ("EKS", Denoised_eks)):
    corr[name] = np.corrcoef(sig, fref)[0, 1]
    matched = sum(np.min(np.abs(fpk["reference"] - p)) <= 0.05 * fs for p in fpk[name])
    print(f"{name} residual: correlation with the reference {corr[name]:.2f}; {len(fpk[name])} fetal R-peaks, "
          f"{matched} within 50 ms of the {len(fpk['reference'])} of the reference")

# %% [markdown]
# ## The extraction step by step
# **Figure: the extraction step by step, 2 to 5 s.** (1) The maternal reference and its R-peaks;
# (2) the abdominal channel and its baseline; (3) the baseline-free channel and the EKS estimate of
# its maternal ECG; (4) the EKS residual, with its fetal R-peaks, against the reference fetal ECG.
# The maternal R-peaks (dotted lines) define the phase that the EKF follows.
# %%
z = (t >= 2) & (t <= 5)
zm = mpk[(t[mpk] >= 2) & (t[mpk] <= 5)]
zf = fpk["EKS"][(t[fpk["EKS"]] >= 2) & (t[fpk["EKS"]] <= 5)]
fig, axs = plt.subplots(4, 1, figsize=(14, 11), sharex=True)
axs[0].plot(t[z], ref[z], "k", linewidth=0.8, label="maternal reference")
axs[0].plot(t[zm], ref[zm], "rv", markersize=8, label="maternal R-peaks")
axs[0].set_title("(1) Maternal R-peaks of the reference channel (peak_det_likelihood)")
axs[1].plot(t[z], data[z], color="0.4", linewidth=0.8, label="abdominal channel")
axs[1].plot(t[z], bsline[z], "tab:orange", linewidth=2, label="baseline (two median filters)")
axs[1].set_title("(2) Abdominal channel: maternal and fetal ECG on a baseline")
axs[2].plot(t[z], x[z], color="0.6", linewidth=1, label="baseline-free channel")
axs[2].plot(t[z], ECG_eks[z], "tab:red", linewidth=1.5, label="EKS maternal estimate")
axs[2].set_title("(3) The EKS estimate of the maternal ECG")
axs[3].plot(t[z], fref[z], color="tab:blue", linewidth=2, alpha=0.5, label="reference fetal ECG")
axs[3].plot(t[z], Denoised_eks[z], "k", linewidth=0.8, label="EKS residual")
axs[3].plot(t[zf], Denoised_eks[zf], "g^", markersize=7, label="fetal R-peaks")
axs[3].set_title("(4) The residual: the fetal ECG")
axs[3].set_xlabel("time (s)")
for ax in axs:
    for r in zm:
        ax.axvline(t[r], color="r", linestyle=":", linewidth=0.8)
    ax.set_ylabel("amplitude (a.u.)")
    ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
    ax.grid(True)
fig.tight_layout()
plt.show()

# %% [markdown]
# ## The EKF and EKS residuals over 10 s
# **Figure: the EKF (top) and EKS (bottom) residuals over the 10 s, with their fetal R-peaks.**
# Residual maternal QRS complexes remain at some maternal beats (dotted lines), larger in the
# causal EKF; the smoothed EKS residual is cleaner, but two of its smaller fetal beats are missed
# by the detector: they are among its candidates, and its refinement vote rejects them (with
# `REFINE_PEAKS` False all 23 are kept).
# %%
fig, axs = plt.subplots(2, 1, figsize=(14, 6.5), sharex=True, sharey=True)
for ax, (name, sig) in zip(axs, (("EKF", Denoised_ekf), ("EKS", Denoised_eks))):
    ax.plot(t, sig, "k", linewidth=0.6, label=f"{name} residual")
    ax.plot(t[fpk[name]], sig[fpk[name]], "g^", markersize=6, label="fetal R-peaks")
    for r in mpk:
        ax.axvline(t[r], color="r", linestyle=":", linewidth=0.8)
    ax.set_title(f"{name} residual ({len(fpk[name])} fetal R-peaks)")
    ax.set_ylabel("amplitude (a.u.)")
    ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
    ax.grid(True)
axs[-1].set_xlabel("time (s)")
fig.tight_layout()
plt.show()

# %% [markdown]
# ## Agreement with the reference fetal ECG
# **Figure: the fetal RR series of the two residuals and of the reference (left) and the
# correlation of each residual with the reference (right).** Both RR series follow the reference;
# each missed beat of the EKS residual shows as a doubled RR interval.
# %%
fig, axs = plt.subplots(1, 2, figsize=(14, 4.5), gridspec_kw={"width_ratios": [3, 1]})
colors = {"reference": "k", "EKF": "tab:orange", "EKS": "tab:blue"}
for name, style in (("reference", "-"), ("EKF", "s--"), ("EKS", "o--")):
    p = fpk[name]
    axs[0].plot(t[p[1:]], 1000 * np.diff(p) / fs, style, color=colors[name], label=name)
axs[0].set_xlabel("time (s)")
axs[0].set_ylabel("fetal RR interval (ms)")
axs[0].set_title("Fetal RR series")
axs[0].legend(loc="upper left")
axs[1].bar(["EKF", "EKS"], [corr["EKF"], corr["EKS"]], color=[colors["EKF"], colors["EKS"]])
axs[1].set_ylim(0, 1)
axs[1].set_ylabel("correlation with the reference")
axs[1].set_title("Residual against the reference")
for ax in axs:
    ax.grid(True)
fig.tight_layout()
plt.show()
