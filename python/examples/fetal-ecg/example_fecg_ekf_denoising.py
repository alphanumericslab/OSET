"""EKF/EKS of the Gaussian-kernel ECG model: a maternal abdominal channel, a fetal ECG after maternal
cancellation, and an abdominal channel in colored noise (with error envelopes and their coverage).

The extended Kalman filter (EKF) and smoother (EKS) of the Gaussian-kernel ECG model (Sameni et
al., 2007) denoise an ECG beat by beat: each beat is modeled as a sum of Gaussian kernels in the
cardiac phase domain, and the filter tracks the deviations of the actual beats from the model. The
filter also returns the error covariance of the estimate, which gives confidence envelopes.

The example applies the method (wrapped in the local helper `ekf_beat_model`: average beat,
Gaussian-kernel fit and EKF/EKS) to three cases:

1. the maternal ECG of an abdominal channel;
2. a fetal ECG after the maternal ECG was cancelled (a low-SNR signal);
3. abdominal channel 1 (maternal and fetal ECG) with added colored noise at 15 dB SNR, where the
   noiseless channel is known, so that the output SNR and the coverage of the error envelopes can be
   measured.

What to look for: in part 1, the EKS estimate of the maternal ECG (red) covers the channel, and the
residual (blue: the channel minus the estimate) keeps the fetal ECG and the noise. In part 3,
compare the SNR of the EKF (causal) and EKS (smoothed) outputs, and the percentage of the clean
samples inside the 1, 2 and 3 sigma envelopes (about 68%, 95% and 99.7% for a well-calibrated
Gaussian error). In this run both outputs are at about 7.7 to 7.9 dB, below the 15 dB of the noisy
input, and the coverages are only about 30% to 85% (the decimals differ between MATLAB and Python,
whose noise draws agree only statistically): the reference contains the fetal ECG of the abdominal
channel, which the maternal beat model does not follow and removes with the noise, so the output is
an estimate of the maternal ECG rather than of the whole channel. Try other process noise scales
(`qscale`, the 7th argument of `ekf_beat_model`), or a thoracic channel (6 to 8), where the maternal
ECG dominates.

Python twin of matlab/examples/fetal-ecg/example_fecg_ekf_denoising.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))  # _ekf helper
from _ekf import ekf_beat_model
from oset_examples import load_sample

from oset.ecg import phase_calculator
from oset.ecg.peak_detection import peak_det_likelihood
from oset.generic import biosignal_noise_gen
from oset.generic.filters import lp_filter_zero_phase

# %% [markdown]
# ## Maternal R-peaks
# The EKF needs the R-peaks: they define the cardiac phase (0 at each R-peak, growing linearly to
# $2\pi$ until the next one, wrapped to $(-\pi, \pi]$), the first state of the model, which tells the
# filter where each Gaussian kernel of the beat must appear. The maternal R-peaks are detected with
# `peak_det_likelihood` on the thoracic channel 8, where the maternal ECG dominates, after baseline
# wander removal (zero-phase lowpass at 0.7 Hz subtracted); they are used in parts 1 and 3. The
# detector settings: `filter_type` 'WAVELET' (the QRS-band wavelet details, its filter for raw ECG)
# and `PEAK_SIGN` 'AUTO' (the R-peak polarity is taken from the data).
#
# **Figure: the maternal R-peaks and the cardiac phase they define.** Top: the thoracic channel
# with the detected R-peaks; bottom: the phase, which drives the EKF.
# %%
rec = load_sample("fetal_ecg_0001")
fs = rec["fs"]
mref = rec["data"][7] - lp_filter_zero_phase(rec["data"][7], 0.7 / fs)
_, _, mind, _ = peak_det_likelihood(mref, fs, {"filter_type": "WAVELET", "PEAK_SIGN": "AUTO"})  # consensus R-peaks
mpeaks = np.zeros(len(mref))
mpeaks[mind] = 1  # impulse train at the R-peaks
mphase, _ = phase_calculator(mpeaks)
t = np.arange(len(mref)) / fs
print(f"{len(mind)} maternal R-peaks, median RR {1000 * np.median(np.diff(mind)) / fs:.0f} ms")
fig, axs = plt.subplots(2, 1, figsize=(14, 6), sharex=True)
axs[0].plot(t, mref, "k", linewidth=0.8, label="thoracic channel 8")
axs[0].plot(t[mind], mref[mind], "rv", markersize=8, label="maternal R-peaks")
axs[0].set_ylabel("amplitude (units not documented)")
axs[0].set_title("Maternal R-peaks (peak_det_likelihood) on the thoracic channel")
axs[0].legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
axs[1].plot(t, mphase, "tab:blue")
for r in mind:
    axs[1].axvline(t[r], color="r", linewidth=0.5)
axs[1].set_ylabel("cardiac phase (rad)")
axs[1].set_xlabel("time (s)")
axs[1].set_title("Cardiac phase defined by the R-peaks (0 at each R-peak): the first state of the EKF")
for ax in axs:
    ax.grid(True)
fig.tight_layout()
plt.show()

# %% [markdown]
# ## Part 1: the maternal ECG of an abdominal channel
# The Gaussian-kernel model of the maternal beat, driven by the maternal phase, is tracked on
# abdominal channel 2.
#
# **Figure: the EKS estimate of the maternal ECG and the residual, 2 to 5 s.** Top: the channel and
# the EKS estimate, which follows each maternal beat (R-peaks marked); bottom: the residual (the
# channel minus the estimate), where the fetal beats (about every 0.45 s) and the noise remain.
# %%
data = rec["data"][1]
x1 = data - lp_filter_zero_phase(data, 0.7 / fs)
peaks = mpeaks
phase = mphase
_, _, Xeks1, _ = ekf_beat_model(x1, peaks, phase, phase, fs, 250, [0.1, 0.05, 0.05, 0.01], 1)
z = (t >= 2) & (t <= 5)
zr = mind[(t[mind] >= 2) & (t[mind] <= 5)]
fig, axs = plt.subplots(2, 1, figsize=(14, 6.5), sharex=True, sharey=True)
axs[0].plot(t[z], x1[z], color="0.6", linewidth=1.5, label="abdominal channel 2")
axs[0].plot(t[z], Xeks1[z], "r", linewidth=1.5, label="EKS estimate of the maternal ECG")
axs[0].plot(t[zr], x1[zr], "kv", label="maternal R-peaks")
axs[0].set_title("Maternal ECG estimated by the EKS")
axs[1].plot(t[z], x1[z] - Xeks1[z], "tab:blue", label="residual (channel minus EKS estimate)")
axs[1].set_title("Residual: the fetal ECG and the noise")
axs[1].set_xlabel("time (s)")
for ax in axs:
    ax.set_ylabel("amplitude (units not documented)")
    ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
    ax.grid(True)
fig.tight_layout()
plt.show()

# %% [markdown]
# ## Part 2: a fetal ECG after maternal ECG cancellation
# The fetal R-peaks are detected on the fetal ECG itself, with `peak_det_likelihood`:
# `min_peak_distance` 0.15 s (fetal RR intervals stay above 0.3 s, so two fetal beats cannot fall in
# one window; the default, 0.2 s, is set for adult heart rates) and no zero padding at the record
# ends (`left_pad_len`, `right_pad_len` 0: this signal does not start at zero, and with the padding
# its first samples were taken for a beat).
#
# **Figure: the EKS estimate of the fetal ECG with its confidence envelopes, 3 s.** The envelopes
# (shaded: 1 sigma; dashed: 3 sigma) are narrow on the QRS complexes, where the model is
# well-defined, and wide between the beats, where the noise dominates.
# %%
rec2 = load_sample("fetal_ecg_0025")
data, fs2 = rec2["data"][0], rec2["fs"]
time = np.arange(len(data)) / fs2
x2 = data - lp_filter_zero_phase(data, 0.7 / fs2)
_, _, fpk, _ = peak_det_likelihood(data, fs2, {"filter_type": "WAVELET", "min_peak_distance": 0.15,
                                                    "PEAK_SIGN": "AUTO", "left_pad_len": 0, "right_pad_len": 0})
peaks = np.zeros(len(data))
peaks[fpk] = 1
phase, _ = phase_calculator(peaks)
_, _, Xeks2, PSmoothed2 = ekf_beat_model(x2, peaks, phase, phase, fs2, int(fs2 / 2), [0.5, 0.2, 0.2, 0.2], 1)
print(f"{len(fpk)} fetal R-peaks, median RR {1000 * np.median(np.diff(fpk)) / fs2:.0f} ms")
z = (time >= 2) & (time <= 5)
zr = fpk[(time[fpk] >= 2) & (time[fpk] <= 5)]
sd = np.sqrt(PSmoothed2)
plt.figure(figsize=(14, 5))
plt.fill_between(time[z], Xeks2[z] - sd[z], Xeks2[z] + sd[z], color="tab:red", alpha=0.3, label="+/- 1 sigma envelope")
plt.plot(time[z], x2[z], color="0.6", linewidth=1.5, label="noisy fetal ECG")
plt.plot(time[z], Xeks2[z], "k", linewidth=2, label="EKS output")
plt.plot(time[z], Xeks2[z] + 3 * sd[z], "b--", linewidth=1, label="+/- 3 sigma envelope")
plt.plot(time[z], Xeks2[z] - 3 * sd[z], "b--", linewidth=1)
plt.plot(time[zr], x2[zr], "rv", label="fetal R-peaks")
plt.xlabel("time (s)")
plt.ylabel("amplitude (units not documented)")
plt.title("Fetal ECG denoised by the EKS, with confidence envelopes")
plt.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
plt.grid(True)
plt.tight_layout()
plt.show()

# %% [markdown]
# ## Part 3: an abdominal channel in colored noise
# Colored noise (`biosignal_noise_gen`) at 15 dB SNR on abdominal channel 1, with the maternal
# phase of part 1; the output SNRs and the envelope coverages are printed.
#
# **Figure: the noisy channel and the EKF and EKS outputs against the original channel, 2 to 5 s.**
# Top: the noisy input; bottom: the outputs follow the maternal beats of the original channel but
# not its fetal beats (between the maternal beats), which is why their SNR stays below the input's.
# %%
s = rec["data"][0] - lp_filter_zero_phase(rec["data"][0], 0.7 / fs)
SNR = 15
x3 = s + np.ravel(biosignal_noise_gen(1, np.mean(s ** 2), SNR, len(s), fs, 1, 0))
peaks = mpeaks
phase = mphase
Xekf3, Phat3, Xeks3, PSmoothed3 = ekf_beat_model(x3, peaks, phase, phase, fs, 250, [0.1, 0.05, 0.05, 0.05], 1)
coverage3 = np.array([[100 * np.mean(np.abs(s - X) <= k * np.sqrt(P)) for k in (1, 2, 3)]
                      for X, P in ((Xekf3, Phat3), (Xeks3, PSmoothed3))])
EKFsnr = 10 * np.log10(np.mean(s ** 2) / np.mean((s - Xekf3) ** 2))
EKSsnr = 10 * np.log10(np.mean(s ** 2) / np.mean((s - Xeks3) ** 2))
print("coverage3 =\n", coverage3, f"\nEKFsnr = {EKFsnr:.2f} dB, EKSsnr = {EKSsnr:.2f} dB")
z = (t >= 2) & (t <= 5)
fig, axs = plt.subplots(2, 1, figsize=(14, 6.5), sharex=True, sharey=True)
axs[0].plot(t[z], x3[z], color="0.6", label=f"noisy channel ({SNR} dB SNR)")
axs[0].plot(t[z], s[z], "k", linewidth=1, label="original channel")
axs[0].set_title("Abdominal channel 1 in colored noise")
axs[1].plot(t[z], s[z], "k", linewidth=1, label="original channel")
axs[1].plot(t[z], Xekf3[z], "tab:green", linewidth=1.5, label=f"EKF output ({EKFsnr:.1f} dB)")
axs[1].plot(t[z], Xeks3[z], "tab:red", linewidth=1.5, label=f"EKS output ({EKSsnr:.1f} dB)")
axs[1].set_title("EKF and EKS outputs: the maternal ECG of the channel")
axs[1].set_xlabel("time (s)")
for ax in axs:
    ax.set_ylabel("amplitude (units not documented)")
    ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
    ax.grid(True)
fig.tight_layout()
plt.show()
