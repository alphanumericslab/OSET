"""Removal of the ECG artifact from an EEG channel (AF8) by the EKF/EKS of its Gaussian-kernel model.

The ECG is a common artifact of EEG recordings, in particular on electrodes close to large
vessels or with a reference near the neck. Because the ECG is quasi-periodic, its contribution to
an EEG channel can be modeled and estimated beat by beat, and then subtracted.

This example models the ECG artifact of channel AF8 with the Gaussian-kernel ECG model and
estimates it with the extended Kalman filter and smoother (EKF/EKS, `ecg_den_ekf_smoother`). The
model is driven by the cardiac phase, computed from the R-peaks of the simultaneously recorded
ECG channel:

1. baseline removal and R-peak detection on the ECG channel;
2. cardiac phase (`phase_calculator`), shifted so that the beat is centered (`phase_shifter`);
3. the average artifact beat of AF8 in the phase domain (`avg_beat_calculator_phase_domain`) and its
   Gaussian-kernel model (`ecg_beat_fitter_gmm_gui`, used non-interactively, with kernels
   initialized at the extrema of the average beat);
4. the EKF/EKS estimate of the artifact, which follows the beat-to-beat changes of the ECG.

What to look for: the 3-D plots of each channel versus the cardiac phase (the artifact appears as a
repeating pattern along the phase axis), AF8 with and without its estimated artifact, the zoom on
a few beats where the cancelled deflections follow each R-peak, and the beat-locked average of AF8,
whose reduction quantifies the removal. Try the EKF estimate (`artifact_ekf`, causal) instead of the
EKS one (`artifact_eks`, smoothed) in the zoom and the average.

The model is synchronized with the R-peaks of the ECG channel. Python twin of
matlab/examples/eeg/example_ecg_removal_from_eeg.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset.ecg import (
    avg_beat_calculator_phase_domain,
    ecg_beat_fitter_gmm_gui,
    ecg_den_ekf_smoother,
    peak_det_local_search,
    phase_calculator,
    phase_shifter,
)
from oset.generic.filters import baseline_sliding_window_twice
from oset.generic.quantization import mround

# %% [markdown]
# ## Data, baseline removal and R-peaks
# Three channels (Cz, AF8 and the ECG); the baseline of each channel is removed by two median
# filters (`baseline_sliding_window_twice`, 0.3 and 0.6 s), and the R-peaks are detected on the ECG
# channel.
# %%
rec = load_sample("eeg_ecg_0001")
dat = rec["data"][:, :25000]  # the channels Cz, AF8 and ECG
fs = rec["fs"]
t = np.arange(dat.shape[1]) / fs
dat1, dat2, dat3 = (dat[k] - baseline_sliding_window_twice(dat[k], fs * 0.3, fs * 0.6, "md")[0] for k in range(3))

# %% [markdown]
# ## Cardiac phase and the artifact model
# The cardiac phase goes from $-\pi$ to $\pi$ between consecutive R-peaks. The artifact beat of AF8
# is averaged in the phase domain and modeled by a sum of Gaussian kernels (amplitude, width and
# center in phase of each kernel).
# %%
peaks, _ = peak_det_local_search(dat3, 1.2 / fs)
phase, _ = phase_calculator(peaks)
phase1 = phase_shifter(phase, -np.pi / 2.5)

# Gaussian-kernel model of the ECG artifact of AF8
mn2, sd2, Phasemn2, *_ = avg_beat_calculator_phase_domain(dat2, phase1, int(fs), 1)
ParamsChannel2 = ecg_beat_fitter_gmm_gui(mn2, sd2, Phasemn2, options={"init_phases": "extrema", "interactive": False})[0]
N = len(ParamsChannel2) // 3  # number of Gaussian kernels

# %% [markdown]
# ## EKF/EKS of the artifact
# The state of the Kalman filter is the cardiac phase and the artifact amplitude; the process noise
# covariance `Q` allows small changes of the kernel parameters and of the heart rate, and the
# observation noise covariance `R` is set from the variance of the beats.
# %%
# EKF/EKS of the artifact
fm = fs / np.diff(np.flatnonzero(peaks))
w, wsd = np.mean(2 * np.pi * fm), np.std(2 * np.pi * fm)
sd0 = np.mean(sd2[:int(np.round(len(sd2) / 10))])
Q = np.diag(np.concatenate([(0.1 * ParamsChannel2[:N]) ** 2, (0.05 * np.ones(N)) ** 2, (0.05 * np.ones(N)) ** 2,
                            [wsd ** 2, (0.01 * sd0) ** 2]]))
R = np.diag([(w / fs) ** 2 / 12, sd0 ** 2])
Xekf, Phat, Xeks, PSmoothed, _ = ecg_den_ekf_smoother(
    np.vstack([phase1, dat2]), np.array([-np.pi, 0.0]), np.diag([(2 * np.pi) ** 2, (10 * np.abs(dat2).max()) ** 2]),
    Q, R, np.concatenate([ParamsChannel2, [w, 0.0]]), np.zeros(2), np.concatenate([ParamsChannel2, [w, fs]]),
    0.5, None, 1, 3, 1)  # innovation monitoring and observation covariance adaptation windows (s)
artifact_ekf, artifact_eks = Xekf[1], Xeks[1]

# %% [markdown]
# ## Results
# Each channel versus the cardiac phase (the angle of the horizontal plane) and its amplitude
# (vertical axis): the ECG artifact appears as a pattern that repeats at the same phase in every
# beat. It is strong on the ECG channel, visible on AF8, and much weaker on Cz.
# %%
for x, name in ((dat1, "Cz"), (dat2, "AF8"), (dat3, "the ECG")):
    ax = plt.figure(figsize=(6, 5)).add_subplot(projection="3d")
    ax.plot(np.cos(phase1), np.sin(phase1), x, linewidth=0.5)
    ax.set_xlabel("cos(cardiac phase)")
    ax.set_ylabel("sin(cardiac phase)")
    ax.set_zlabel("Amplitude (record units)")
    ax.set_title(f"{name} versus the cardiac phase")

# %% [markdown]
# AF8 before and after the removal of its ECG artifact over the 100 s, without and with the removal
# of the baseline wander (the artifact model is fitted on the baseline-removed channel).
# %%
for x, title in ((dat[1], "without"), (dat2, "with")):
    plt.figure(figsize=(14, 4.5), layout="constrained")
    plt.plot(t, x, label="Noisy")
    plt.plot(t, x - artifact_ekf, "g", label="Denoised with EKF")
    plt.plot(t, x - artifact_eks, "r", label="Denoised with EKS")
    plt.grid(True)
    plt.legend(loc="upper left", bbox_to_anchor=(1.01, 1))
    plt.xlabel("Time (s)")
    plt.ylabel("AF8 (record units)")
    plt.title(f"AF8, EKF and EKS denoising, {title} baseline wander removal")

# %% [markdown]
# ## Zoom on a few beats
# Three seconds of the record: the ECG channel with its R-peaks (dashed lines, repeated on every
# panel), AF8 before and after the removal (EKS), and the removed artifact. The artifact of AF8 is a
# slow wave about 100 to 250 ms after each R-peak (the R-peaks are the sharp negative deflections of
# this ECG lead); after the removal, these deflections are largely removed and the EEG between the
# beats is unchanged.
# %%
zoom = [60, 63]   # s
iz = (t >= zoom[0]) & (t < zoom[1])
r_times = np.flatnonzero(peaks) / fs
r_zoom = r_times[(r_times >= zoom[0]) & (r_times < zoom[1])]
fig, ax = plt.subplots(3, 1, figsize=(14, 7.5), sharex=True, layout="constrained")
ax[0].plot(t[iz], dat3[iz], "k")
ax[0].set_ylabel("ECG (record units)")
ax[0].set_title("ECG channel and its R-peaks")
ax[1].plot(t[iz], dat2[iz], color="0.6", label="AF8 before")
ax[1].plot(t[iz], dat2[iz] - artifact_eks[iz], "r", label="AF8 after (EKS)")
ax[1].set_ylabel("AF8 (record units)")
ax[1].set_title("AF8 before and after the ECG removal")
ax[1].legend(loc="upper left", bbox_to_anchor=(1.01, 1))
ax[2].plot(t[iz], artifact_eks[iz], "b")
ax[2].set_ylabel("Artifact (record units)")
ax[2].set_title("Removed ECG artifact (EKS estimate)")
ax[2].set_xlabel("Time (s)")
for a in ax:
    for r in r_zoom:
        a.axvline(r, color="k", linestyle="--", linewidth=0.7)
    a.grid(True)

# %% [markdown]
# ## Beat-locked average
# The average of AF8 over all the beats, time-locked to the R-peaks (-0.3 to 0.5 s), before and after
# the removal: the averaging keeps what is synchronous with the heart beat, i.e. the artifact and its
# residual. The ratio of their RMS values quantifies the reduction of the artifact (6.5 dB here); a
# residual remains at the largest deflection of the artifact, about 170 ms after the R-peak.
# %%
b_pre, b_post = int(mround(0.3 * fs)), int(mround(0.5 * fs))
r_idx = np.flatnonzero(peaks)
r_idx = r_idx[(r_idx - b_pre >= 0) & (r_idx + b_post <= len(dat2))]
tb_ms = np.arange(-b_pre, b_post) / fs * 1000
avg_before = np.mean([dat2[k - b_pre:k + b_post] for k in r_idx], axis=0)
avg_after = np.mean([(dat2 - artifact_eks)[k - b_pre:k + b_post] for k in r_idx], axis=0)
reduction_db = 20 * np.log10(np.std(avg_before, ddof=1) / np.std(avg_after, ddof=1))
print(f"{len(r_idx)} beats; RMS of the beat-locked average of AF8 reduced by {reduction_db:.1f} dB")
plt.figure(figsize=(14, 4.5), layout="constrained")
plt.plot(tb_ms, avg_before, color="0.5", linewidth=2, label="before")
plt.plot(tb_ms, avg_after, "r", linewidth=2, label="after (EKS)")
plt.axvline(0, color="k", linestyle="--", linewidth=0.7)
plt.xlabel("Time re R-peak (ms)")
plt.ylabel("AF8, beat average (record units)")
plt.title(f"Beat-locked average of AF8: the artifact is reduced by {reduction_db:.1f} dB")
plt.legend(loc="upper left", bbox_to_anchor=(1.01, 1))
plt.grid(True)
plt.show()
