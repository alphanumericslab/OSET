"""Maternal ECG cancellation by template subtraction: a tutorial.

In an abdominal recording of a pregnant woman, the fetal ECG is mixed with the maternal ECG, which
is usually ten times larger. The simplest way to reveal the fetal ECG is to cancel the maternal ECG
beat by beat: the maternal R-peaks are detected (here on a thoracic channel, where the maternal ECG
dominates), a window around every maternal R-peak is cut out of the abdominal channel, a maternal
template is built from these aligned windows, and the template is subtracted at every maternal
R-peak. What remains is the fetal ECG plus noise and whatever part of the maternal ECG the template
did not capture.

Three templates are compared:

1. a single maternal beat (the second one; the legacy script): it carries that beat's noise and
   cannot follow the beat-to-beat changes of the other beats;
2. the average of all the aligned maternal beats: the noise and the fetal beats, which are not
   synchronous with the maternal ones, average out;
3. the average beat, scaled for each beat by least squares (the scale that minimizes the energy of
   the residual of that beat): it also follows the beat-to-beat amplitude changes (respiration,
   electrode contact).

The method assumes that the maternal beats have the same shape; the adaptive alternatives, which
follow shape changes too, are in the examples fetal-ecg/example_mecg_cancellation_deflation_kf
(deflation and Kalman filtering) and fetal-ecg/example_fecg_extraction_ekf (extended Kalman filter).

What to look for: the maternal R-peaks; how closely the aligned beats follow their template; the
residual of a few beats; the fetal ECG after the subtraction, and a fetal beat that falls on a
maternal QRS complex; and the two quality measures, the maternal residual at the maternal QRS
complexes and the fetal beat SNR, of the three templates: the single beat leaves about 20% of the
maternal QRS energy (RMS), the average template about 12%, and the fetal beat SNR rises from
-8.3 dB in the channel to about 1 dB (single beat) and 3 dB (average).

Units: the DaISy recording does not document its amplitude units (a.u.).

Python twin of matlab/examples/fetal-ecg/example_mecg_template_subtraction.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset.bss import jade_r
from oset.ecg.peak_detection import peak_det_likelihood

# %% [markdown]
# ## Maternal R-peaks
# The 8 channels of the DaISy recording (channels 1-5 abdominal, 6-8 thoracic), 10 s at 250 Hz. The
# maternal R-peaks are detected with `peak_det_likelihood` on the thoracic channel 8, where the
# maternal ECG dominates: `filter_type` 'WAVELET' (the QRS-band wavelet details, the detector's
# filter for raw ECG) and `PEAK_SIGN` 'AUTO' (the R-peak polarity is taken from the data). The
# consensus R-peaks (third output) are used. The legacy local-maximum search found two of the beats
# twice (one sample apart), so that its template was subtracted twice at these beats.
# %%
rec = load_sample("fetal_ecg_0001")
data, fs = rec["data"], rec["fs"]
L, N = data.shape
t = np.arange(N) / fs
mref = data[7]
_, _, I, _ = peak_det_likelihood(mref, fs, {"filter_type": "WAVELET", "PEAK_SIGN": "AUTO"})
ch = 1  # abdominal channel 2 (MATLAB index 2)
x = data[ch]
print(f"{len(I)} maternal R-peaks, median RR {1000 * np.median(np.diff(I)) / fs:.0f} ms")

# %% [markdown]
# ## The maternal R-peaks on the abdominal channel
# **Figure: the abdominal channel with the maternal R-peaks.** The large complexes are maternal;
# the small ones between them are fetal. The template is subtracted at each marked R-peak.
# %%
plt.figure(figsize=(14, 3.5))
plt.plot(t, x, "k", linewidth=0.8, label="abdominal channel 2")
plt.plot(t[I], x[I], "rv", markersize=8, label="maternal R-peaks (thoracic channel 8)")
plt.xlabel("time (s)")
plt.ylabel("amplitude (a.u.)")
plt.title("Abdominal channel 2 and the maternal R-peaks")
plt.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
plt.grid(True)
plt.tight_layout()
plt.show()

# %% [markdown]
# ## The aligned maternal beats and the templates
# A window of 31 samples before and after each maternal R-peak (124 ms on each side: the maternal
# QRS complex and its surroundings; the legacy window) is cut out of every channel, and the three
# templates are built from these windows.
#
# **Figure: the aligned maternal beats of channel 2 and the templates.** Left, the full maternal beats (P,
# QRS and T waves) with the template window shaded; right, this window with the templates. The beats (gray)
# follow the average template (black) closely around the R-peak; their spread is the beat-to-beat
# variability that a fixed template cannot follow. The single-beat template (red, dashed) carries the noise
# of that one beat.
# %%
before_peak, after_peak = 31, 31  # samples
w = np.arange(-before_peak, after_peak + 1)
beats = np.stack([data[:, k + w] for k in I])  # beats x channels x window samples
p = I[1]  # the maternal beat used as the single-beat template (MATLAB beat 2)
mtemplates = data[:, p + w]
avg_template = beats.mean(axis=0)
wb = np.arange(-round(0.25 * fs), round(0.45 * fs) + 1)  # samples: a full maternal beat
full_beats = np.stack([x[k + wb] for k in I if k + wb[0] >= 0 and k + wb[-1] < N])
fig, axs = plt.subplots(1, 2, figsize=(14, 5), sharey=True)
axs[0].plot(1000 * wb / fs, full_beats.T, color="0.7", linewidth=1)
axs[0].plot(1000 * wb / fs, full_beats.mean(axis=0), "k", linewidth=2.5)
axs[0].axvspan(1000 * w[0] / fs, 1000 * w[-1] / fs, color="tab:blue", alpha=0.1, linewidth=0)
axs[0].set_title("Full maternal beats and their average (shaded: the template window)")
axs[1].plot(1000 * w / fs, beats[:, ch].T, color="0.7", linewidth=1)
axs[1].plot([], [], color="0.7", label=f"aligned maternal beats ({len(I)})")
axs[1].plot(1000 * w / fs, avg_template[ch], "k", linewidth=2.5, label="average template")
axs[1].plot(1000 * w / fs, mtemplates[ch], "r--", linewidth=1.5, label="single-beat template (beat 2)")
axs[1].set_title("The template window: beats and templates")
axs[1].legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
for ax in axs:
    ax.set_xlabel("time from the maternal R-peak (ms)")
    ax.set_ylabel("amplitude (a.u.)")
    ax.grid(True)
fig.suptitle("Maternal beats of channel 2, aligned on the R-peaks")
fig.tight_layout()
plt.show()

# %% [markdown]
# ## Template subtraction
# The three maternal ECG estimates: the template (scaled, for the third) placed at every maternal
# R-peak, on every channel; `mECG` and `fECG` are those of the single-beat template.
# %%
mECG = np.zeros_like(data)
mECG_avg = np.zeros_like(data)
mECG_scaled = np.zeros_like(data)
scales = np.zeros((len(I), L))
for b, k in enumerate(I):
    mECG[:, k + w] = mtemplates
    mECG_avg[:, k + w] = avg_template
    scales[b] = np.sum(beats[b] * avg_template, axis=1) / np.sum(avg_template ** 2, axis=1)  # least squares
    mECG_scaled[:, k + w] = scales[b][:, None] * avg_template
fECG = data - mECG
residuals = {"single beat": fECG[ch], "average": (data - mECG_avg)[ch], "average, scaled": (data - mECG_scaled)[ch]}
print("Least-squares scales of the average template (channel 2):", " ".join(f"{v:.2f}" for v in scales[:, ch]))

# %% [markdown]
# ## Channel, fitted template and residual
# **Figure: the channel, the fitted template and the residual, three beats.** On the same
# amplitude scale: the scaled average template (middle) reproduces the maternal complexes of the
# channel (top), and the residual (bottom) keeps the fetal beats.
# %%
z = (t >= 1.5) & (t <= 3.7)
fig, axs = plt.subplots(3, 1, figsize=(14, 7.5), sharex=True, sharey=True)
for ax, y, color, name in ((axs[0], x, "k", "abdominal channel 2"),
                           (axs[1], mECG_scaled[ch], "tab:red", "fitted template (average, scaled)"),
                           (axs[2], residuals["average, scaled"], "tab:blue", "residual (channel minus template)")):
    ax.plot(t[z], y[z], color=color)
    ax.set_title(name)
    ax.set_ylabel("amplitude (a.u.)")
    ax.grid(True)
axs[-1].set_xlabel("time (s)")
fig.tight_layout()
plt.show()

# %% [markdown]
# ## The fetal ECG and its R-peaks
# The fetal R-peaks serve as the reference of the fetal beat SNR below. They are detected with
# `peak_det_likelihood` on the fetal independent component of the recording (component 8 of
# `jade_r`), which does not depend on the cancellation: `filter_type` 'WAVELET', `PEAK_SIGN` 'AUTO'
# (the sign of an independent component is arbitrary) and `min_peak_distance` 0.15 s (the half
# window in which a candidate must be the envelope maximum; fetal RR intervals stay above 0.3 s, so
# two fetal beats cannot fall in one window, and the default, 0.2 s, is set for adult heart rates).
#
# **Figure: the fetal ECG of channel 2 after the subtraction (scaled average template), 0 to 5 s,
# with the fetal R-peaks (triangles above the trace).** A fetal beat appears under every triangle,
# including those that fell on a maternal complex (maternal R-peaks as dotted lines). The sharp
# spikes at the maternal R-peaks are the maternal residual: the steep maternal QRS complex is not
# reproduced exactly by a fixed template, sample by sample.
# %%
s0 = jade_r(data) @ data
_, _, F, _ = peak_det_likelihood(s0[7], fs, {"filter_type": "WAVELET", "min_peak_distance": 0.15,
                                             "PEAK_SIGN": "AUTO"})
print(f"{len(F)} fetal R-peaks, median RR {1000 * np.median(np.diff(F)) / fs:.0f} ms")
res = residuals["average, scaled"]
z = t <= 5
plt.figure(figsize=(14, 4))
for k in I[t[I] <= 5]:
    plt.axvline(t[k], color="tab:red", linestyle=":", linewidth=1.5)
plt.plot(t[z], res[z], "tab:blue", linewidth=1, label="fetal ECG (residual)")
Fz = F[t[F] <= 5]
plt.plot(t[Fz], np.full(len(Fz), 1.1 * np.max(np.abs(res[z]))), "kv", markersize=7, label="fetal R-peaks")
plt.plot([], [], color="tab:red", linestyle=":", label="maternal R-peaks")
plt.xlabel("time (s)")
plt.ylabel("amplitude (a.u.)")
plt.title("Fetal ECG of channel 2 after template subtraction")
plt.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
plt.grid(True)
plt.tight_layout()
plt.show()

# %% [markdown]
# ## A fetal beat under a maternal QRS complex
# **Figure: the maternal beat closest to a fetal R-peak.** Top, 2.4 s of the channel and of the residual,
# with the maternal and the fetal R-peaks; bottom, the shaded 150 ms on each side of the maternal R-peak,
# with the residuals of the three templates. In the channel (gray) the fetal beat is hidden by the maternal
# QRS complex; after the subtraction it appears at the fetal R-peak (dashed line). The single-beat template
# leaves the largest maternal residual around it; the steps at about 124 ms are the ends of the template
# window.
# %%
dist = np.array([np.min(np.abs(F - k)) for k in I])
k = I[int(np.argmin(dist))]  # the maternal R-peak with the closest fetal R-peak
f = F[int(np.argmin(np.abs(F - k)))]
print(f"Maternal R-peak at {t[k]:.2f} s, fetal R-peak {1000 * (f - k) / fs:.0f} ms from it")
h = int(np.floor(0.15 * fs + 0.5))  # 150 ms in samples (rounded half up, as MATLAB round)
zz = np.arange(k - h, k + h + 1)
wide = np.arange(max(k - round(1.2 * fs), 0), min(k + round(1.2 * fs), N - 1) + 1)  # several beats
fig, axs = plt.subplots(2, 1, figsize=(14, 9))
axs[0].plot(1000 * (wide - k) / fs, x[wide], color="0.6", linewidth=1.5, label="abdominal channel 2")
axs[0].plot(1000 * (wide - k) / fs, residuals["average, scaled"][wide], color="tab:blue", linewidth=1,
            label="residual, average, scaled template")
top = 1.15 * np.max(np.abs(x[wide]))  # the markers are above the traces
for rp, mk, name in ((I, "rv", "maternal R-peaks"), (F, "kv", "fetal R-peaks")):
    rp = rp[(rp >= wide[0]) & (rp <= wide[-1])]
    axs[0].plot(1000 * (rp - k) / fs, np.full(len(rp), top), mk, markersize=8, label=name)
axs[0].axvspan(-150, 150, color="tab:blue", alpha=0.1, linewidth=0)
axs[0].set_title("Maternal and fetal beats (shaded: the zoom)")
axs[1].plot(1000 * (zz - k) / fs, x[zz], color="0.6", linewidth=2.5, label="abdominal channel 2")
for (name, r), color in zip(residuals.items(), ("tab:orange", "tab:green", "tab:blue")):
    axs[1].plot(1000 * (zz - k) / fs, r[zz], color=color, label=f"residual, {name} template")
axs[1].axvline(1000 * (f - k) / fs, color="k", linestyle="--", label="fetal R-peak")
axs[1].set_title("The maternal QRS complex with the fetal beat")
for ax in axs:
    ax.set_xlabel("time from the maternal R-peak (ms)")
    ax.set_ylabel("amplitude (a.u.)")
    ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
    ax.grid(True)
fig.suptitle("A fetal beat on a maternal QRS complex, before and after the subtraction")
fig.tight_layout()
plt.show()

# %% [markdown]
# ## Quality of the three templates
# Two measures on channel 2:
#
# - the maternal residual: the RMS of the signal within 50 ms of the maternal R-peaks (the maternal
#   QRS complexes), as a percentage of the same RMS of the channel before the subtraction;
# - the fetal beat SNR: the signal is cut in windows of 50 ms on each side of the fetal R-peaks; the
#   SNR is the power of the average fetal beat over the power of the deviations of the beats from
#   it (dB), so a residual maternal ECG, which is not synchronous with the fetal beats, lowers it.
# %%
h = int(np.floor(0.05 * fs + 0.5))  # 50 ms in samples (rounded half up, as MATLAB round)
qw = np.arange(-h, h + 1)
Fin = F[(F + qw[0] >= 0) & (F + qw[-1] < N)]


def maternal_residual(y):
    """RMS within 50 ms of the maternal R-peaks, % of that of the channel."""
    return 100 * np.sqrt(np.mean(y[I[:, None] + qw] ** 2) / np.mean(x[I[:, None] + qw] ** 2))


def fetal_snr(y):
    """Average fetal beat power over the power of the beat deviations (dB)."""
    B = y[Fin[:, None] + qw]
    m = B.mean(axis=0)
    return 10 * np.log10(np.mean(m ** 2) / np.mean((B - m) ** 2))


names = ["channel (no subtraction)"] + [f"{n} template" for n in residuals]
signals = [x] + list(residuals.values())
mres = np.array([maternal_residual(y) for y in signals])
fsnr = np.array([fetal_snr(y) for y in signals])
for n, a, b in zip(names, mres, fsnr):
    print(f"{n:27s}: maternal residual {a:5.1f}%, fetal beat SNR {b:5.1f} dB")

# %% [markdown]
# ## Maternal residual and fetal beat SNR
# **Figure: the maternal residual and the fetal beat SNR of the three templates.** Averaging the
# beats halves the maternal residual of the single-beat template and raises the fetal beat SNR by
# about 2 dB; per-beat scaling adds almost nothing here, since the maternal amplitude hardly changes
# in these 10 s (scales 0.96 to 1.04, printed above).
# %%
fig, axs = plt.subplots(1, 2, figsize=(14, 4.5))
colors = ["0.6", "tab:orange", "tab:green", "tab:blue"]
axs[0].bar(range(4), mres, color=colors)
axs[0].set_ylabel("maternal residual (% of the channel RMS)")
axs[0].set_title("Maternal residual at the maternal QRS complexes")
axs[1].bar(range(4), fsnr, color=colors)
axs[1].set_ylabel("fetal beat SNR (dB)")
axs[1].set_title("Fetal beat SNR")
for ax in axs:
    ax.set_xticks(range(4), [n.replace(" template", "\ntemplate").replace(" (", "\n(") for n in names])
    ax.grid(True, axis="y")
fig.tight_layout()
plt.show()
