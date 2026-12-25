"""Synthetic RR tachogram with LF (Mayer-wave) and HF (respiratory) heart rate variability, and an ECG that follows it.

Heart rate variability (HRV) has two main spectral components: a low-frequency (LF) peak near
0.1 Hz, related to the Mayer waves of the blood pressure, and a high-frequency (HF) peak at the
breathing rate (about 0.25 Hz), the respiratory sinus arrhythmia. `ecg_gen_rr_tachogram` generates
a series of RR intervals whose power spectrum is the sum of two Gaussian lobes at these frequencies
(the RR model of McSharry et al., 2003, used by the ECGSYN generator): the square root of the
spectrum is given random phases and inverted by an inverse DFT, and the series is scaled to the
requested mean and standard deviation of the RR intervals. The tachogram is then turned into R-peak
times, a cardiac phase (`phase_calculator`) and a synthetic ECG (`ecg_gen_from_phase`).

What to look for: the RR intervals oscillate with the LF and HF rhythms; their periodogram coincides
with the design spectrum (only the phases are random, the DFT amplitudes are those of the design),
with peaks at 0.1 Hz and 0.25 Hz and an LF/HF power ratio of 0.5; the mean and
standard deviation of the RR intervals are exactly the requested ones; the R-peaks of the synthetic
ECG are spaced by the tachogram.

Python twin of matlab/examples/modeling/example_ecg_gen_rr_tachogram.m.
"""
import matplotlib.pyplot as plt
import numpy as np

from oset.ecg import ecg_gen_from_phase, ecg_gen_rr_tachogram, phase_calculator

# %% [markdown]
# ## Parameters
# The typical values of McSharry et al. (2003): mean heart rate 60 bpm with a standard deviation of
# 1 bpm, LF lobe at 0.1 Hz and HF lobe at 0.25 Hz, both 0.01 Hz wide, LF/HF power ratio 0.5. The
# tachogram is sampled at 2 Hz for 1024 samples (512 s); the bin spacing of the DFT, 2/1024 Hz, is
# well below the 0.01 Hz width of the lobes.
# %%
N = 1024           # number of samples of the tachogram
fs_rr = 2.0        # sampling frequency of the tachogram (Hz)
hr_mean = 60.0     # mean heart rate (bpm)
hr_std = 1.0       # standard deviation of the heart rate (bpm)
f_lf, f_hf = 0.1, 0.25     # centre frequencies of the LF and HF lobes (Hz)
c_lf, c_hf = 0.01, 0.01    # widths (standard deviations) of the LF and HF lobes (Hz)
lf_hf_ratio = 0.5          # LF/HF power ratio

# %% [markdown]
# ## RR tachogram
# The random phases come from the OSET random number generator (MATLAB's `rand` stream), so the
# MATLAB and Python tachograms are identical. The requested RR mean is 60/hr_mean = 1 s and the RR
# standard deviation 60 hr_std / hr_mean^2 = 16.7 ms.
# %%
rr, S, f = ecg_gen_rr_tachogram(N, fs_rr, hr_mean, hr_std, f_lf, f_hf, c_lf, c_hf, lf_hf_ratio)
t_rr = np.arange(N) / fs_rr
print(f"RR mean = {np.mean(rr):.6f} s (requested {60 / hr_mean:.6f} s), "
      f"RR std = {1000 * np.std(rr, ddof=1):.4f} ms (requested {1000 * 60 * hr_std / hr_mean ** 2:.4f} ms)")

# %% [markdown]
# ## Periodogram and LF/HF ratio
# The one-sided periodogram of the tachogram (in s^2/Hz) is compared with the design spectrum `S`.
# The LF and HF powers are summed in the standard HRV bands, 0.04-0.15 Hz and 0.15-0.4 Hz.
# %%
P = np.abs(np.fft.fft(rr - np.mean(rr))) ** 2 / (fs_rr * N)
P = P[:N // 2 + 1]
P[1:(N + 1) // 2] = 2 * P[1:(N + 1) // 2]   # one-sided: double the bins between DC and Nyquist
lf_band = (f >= 0.04) & (f < 0.15)
hf_band = (f >= 0.15) & (f < 0.4)
lf_hf_measured = np.sum(P[lf_band]) / np.sum(P[hf_band])
print(f"LF/HF power ratio = {lf_hf_measured:.4f} (design {lf_hf_ratio})")

# %% [markdown]
# ## Synthetic ECG driven by the tachogram
# The R-peak times are obtained by walking along the tachogram: each beat lasts the RR interval read
# (linearly interpolated) at its own R-peak time. The R-peaks, placed on a 250 Hz grid, give the
# cardiac phase, and a sum of Gaussian kernels in the phase domain gives a single-lead ECG (in mV).
# %%
fs = 250.0         # sampling frequency of the ECG (Hz)
t_beats = [0.0]
while True:
    t_next = t_beats[-1] + np.interp(t_beats[-1], t_rr, rr)
    if t_next > t_rr[-1]:
        break
    t_beats.append(t_next)
t_beats = np.array(t_beats)
peak_indexes = np.round(t_beats * fs).astype(int)
peaks = np.zeros(peak_indexes[-1] + 1)
peaks[peak_indexes] = 1
phase, _ = phase_calculator(peaks)
params = {"alpha": [0.03, 0.08, -0.13, 0.85, 1.11, 0.75, 0.06, 0.1, 0.17, 0.39, 0.03],    # (mV)
          "b": [0.0906, 0.1057, 0.0453, 0.0378, 0.0332, 0.0302, 0.0378, 0.604, 0.302, 0.1812, 0.5],
          "theta": [-1.09, -0.83, -0.19, -0.07, 0, 0.06, 0.22, 1.2, 1.42, 1.68, 2.9]}
ecg = ecg_gen_from_phase(params, phase)
rr_beats = np.diff(peak_indexes) / fs
print(f"{len(t_beats)} beats; beat-to-beat RR = {np.mean(rr_beats):.4f} +- {np.std(rr_beats, ddof=1):.4f} s")

# %% [markdown]
# ## Results
# The tachogram and its periodogram, against the design spectrum.
# %%
fig, ax = plt.subplots(2, 1, figsize=(9, 6))
ax[0].plot(t_rr, rr)
ax[0].set(xlabel="time (s)", ylabel="RR interval (s)", title="Synthetic RR tachogram")
ax[0].grid(True)
ax[1].plot(f, P, label="periodogram")
ax[1].plot(f, S, linewidth=2, label="design spectrum S")
ax[1].set(xlim=(0, 0.5), xlabel="frequency (Hz)", ylabel="PSD (s^2/Hz)",
          title=f"LF/HF = {lf_hf_measured:.3f} (design {lf_hf_ratio})")
ax[1].legend(loc="upper left", bbox_to_anchor=(1.01, 1))
ax[1].grid(True)
fig.tight_layout()

# %% [markdown]
# The synthetic ECG over the first 20 s, with its R-peaks, and a zoom on three beats. The phase
# wraps from +pi to -pi halfway between two R-peaks, during the baseline that follows the T wave;
# the phase distance to each kernel is wrapped (mod), so the wide kernel at 2.9 rad (the tail of
# the T wave) continues into the next beat and the ECG is continuous at the wrap.
# %%
t = np.arange(len(ecg)) / fs
k = t < 20
r = peak_indexes[peak_indexes < np.count_nonzero(k)]
t_zoom = (t[peak_indexes[1]] - 0.4, t[peak_indexes[4]] - 0.4)   # three beats (s)
z = (t >= t_zoom[0]) & (t < t_zoom[1])
rz = peak_indexes[(t[peak_indexes] >= t_zoom[0]) & (t[peak_indexes] < t_zoom[1])]
fig, ax = plt.subplots(2, 1, figsize=(14, 7))
ax[0].plot(t[k], ecg[k], label="synthetic ECG")
ax[0].plot(t[r], ecg[r], "ro", fillstyle="none", label="R-peaks")
ax[0].axvspan(*t_zoom, color="0.9", label="zoom below")
ax[0].set(xlim=(0, 20), xlabel="time (s)", ylabel="amplitude (mV)",
          title="Synthetic ECG following the tachogram (first 20 s)")
ax[0].legend(loc="upper left", bbox_to_anchor=(1.01, 1))
ax[0].grid(True)
ax[1].plot(t[z], ecg[z], label="synthetic ECG")
ax[1].plot(t[rz], ecg[rz], "ro", fillstyle="none", label="R-peaks")
wraps = np.flatnonzero(np.diff(phase) < 0)
wraps = wraps[(t[wraps] >= t_zoom[0]) & (t[wraps] < t_zoom[1])]
for i, w in enumerate(wraps):
    ax[1].axvline(t[w], color="k", linestyle=":", label="phase wrap (+pi to -pi)" if i == 0 else None)
ax[1].set(xlim=t_zoom, xlabel="time (s)", ylabel="amplitude (mV)",
          title="Three beats: the ECG is continuous at the phase wraps")
ax[1].legend(loc="upper left", bbox_to_anchor=(1.01, 1))
ax[1].grid(True)
fig.tight_layout()
plt.show()
