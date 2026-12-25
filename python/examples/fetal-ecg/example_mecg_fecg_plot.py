"""How the maternal and fetal ECG appear across the leads of a pregnant woman's recording.

The legacy script (testMECGFECGPlot) plotted one abdominal channel in which the fetal ECG and
residual maternal QRS complexes are both visible, to show what a fetal ECG extraction method has to
deal with. This example makes that point with the full picture. A recording from the abdomen of a
pregnant woman contains two independent hearts: the maternal ECG, large on every lead and dominant
on the thoracic leads, and the fetal ECG, several times smaller, visible only on the abdominal
leads, at a faster rate. The two rhythms are independent, so fetal beats regularly fall on top of
maternal QRS complexes, where they are hidden.

The example shows:

1. the 8 leads of the DaISy recording (5 abdominal, 3 thoracic) with the maternal and fetal R-peaks
   marked across all of them, so that the reader sees which leads carry which heart;
2. a zoom on maternal beats of one abdominal lead, with the fetal beats annotated, one of them under
   a maternal QRS;
3. the maternal and fetal beat SNR of every lead (bar chart): where the fetal ECG is strongest;
4. the maternal and fetal heart rates (bpm): two independent rhythms;
5. the legacy channel, an abdominal ECG after an incomplete maternal ECG cancellation, where the
   residual maternal complexes disturb the fetal R-peak detection.

The amplitudes are in the units of the records, which are not documented (a.u.).

Python twin of matlab/examples/fetal-ecg/example_mecg_fecg_plot.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset.bss import jade_r
from oset.ecg.peak_detection import peak_det_likelihood
from oset.generic.filters import lp_filter_zero_phase
from oset.plot import plot_multichannel_data


# %% [markdown]
# ## Helper
# The beat SNR of a heart on a lead compares its beat with everything else in the windows of its
# beats. The windows of 100 ms centered on that heart's R-peaks are stacked (beats whose window leaves
# the record are skipped); the median beat (sample by sample) is the beat of that heart, since the
# other heart's beats fall at random positions in the windows; the SNR is the power of the median
# beat (its mean removed) divided by the mean power of the deviations of the windows from it, in dB.
# A negative SNR means that the other heart and the noise dominate the windows.
# %%
def beat_snr(x, peaks, half):
    """Beat SNR (dB) of x over the windows peaks +/- half (samples), around their median beat."""
    k = np.arange(-half, half + 1)
    beats = np.array([x[p + k] for p in peaks if p - half >= 0 and p + half < len(x)])
    b = np.median(beats, axis=0)
    return 10 * np.log10(np.mean((b - np.mean(b)) ** 2) / np.mean((beats - b) ** 2))


# %% [markdown]
# ## Data and R-peaks of the two hearts
# The DaISy recording: 10 s at 250 Hz, channels 1-5 abdominal and 6-8 thoracic. Both hearts' R-peaks
# are detected with `peak_det_likelihood` (its consensus R-peaks, the third output):
#
# - maternal: on the thoracic channel 8, where the maternal ECG dominates, after baseline wander
#   removal (a zero-phase lowpass at 0.7 Hz subtracted), with `filter_type` 'WAVELET' (the QRS-band
#   wavelet details, the detector's filter for raw ECG) and `PEAK_SIGN` 'AUTO' (the R-peak polarity
#   taken from the data);
# - fetal: on the fetal independent component of the recording (JADE ICA, component 8), where the
#   maternal ECG is removed, with the same filter, `PEAK_SIGN` 'AUTO' (the sign of an independent
#   component is arbitrary) and `min_peak_distance` 0.15 s (fetal RR intervals stay above 0.3 s, so
#   two fetal beats cannot fall in one window; the default, 0.2 s, is set for adult heart rates).
# %%
rec = load_sample("fetal_ecg_0001")
data, fs = rec["data"], rec["fs"]
names = [f"abdominal {i + 1}" for i in range(5)] + [f"thoracic {i + 1}" for i in range(5, 8)]
t = np.arange(data.shape[1]) / fs
mref = data[7] - lp_filter_zero_phase(data[7], 0.7 / fs)
_, _, mpk, _ = peak_det_likelihood(mref, fs, {"filter_type": "WAVELET", "PEAK_SIGN": "AUTO"})
s = jade_r(data) @ data
_, _, fpk, _ = peak_det_likelihood(s[7], fs, {"filter_type": "WAVELET", "PEAK_SIGN": "AUTO",
                                              "min_peak_distance": 0.15})
print(f"Maternal R-peaks: {len(mpk)}, median RR {1000 * np.median(np.diff(mpk)) / fs:.0f} ms; "
      f"fetal R-peaks: {len(fpk)}, median RR {1000 * np.median(np.diff(fpk)) / fs:.0f} ms")

# %% [markdown]
# ## All leads, with both hearts marked
# **Figure: the 8 leads over 4 s, with the maternal (red, solid) and fetal (blue, dashed) R-peaks.**
# The thoracic leads show the maternal ECG only; the maternal QRS complexes are on every lead; the
# small fetal QRS complexes appear at the blue lines on some abdominal leads (clearest on channel 1),
# at a faster rate. (`plot_multichannel_data` draws the panels; the R-peaks and lead
# names are added on its axes.)
# %%
w = t < 4  # the first 4 s
fig = plot_multichannel_data(data[:, w], 8, "k", fs, "DaISy recording: maternal (red) and fetal (blue) R-peaks")[0]
fig.set_size_inches(14, 11)
for i, ax in enumerate(fig.axes):
    for r in mpk[t[mpk] < 4]:
        ax.axvline(t[r], color="tab:red", linewidth=1)
    for r in fpk[t[fpk] < 4]:
        ax.axvline(t[r], color="tab:blue", linestyle="--", linewidth=1)
    ax.set_ylabel(f"{names[i]}\n(a.u.)", rotation=0, ha="right", va="center")
    ax.set_xlim(0, 4)
    if i < 7:
        ax.set_xticklabels([])
fig.axes[-1].set_xlabel("time (s)")
plt.show()

# %% [markdown]
# ## Zoom on one abdominal lead
# Abdominal channel 1, over three maternal beats around the fetal beat that falls closest to a
# maternal R-peak.
#
# **Figure: the maternal and fetal beats of abdominal channel 1.** The fetal QRS complexes (blue
# triangles) are several times smaller than the maternal ones (red triangles); the fetal beat that
# falls on a maternal QRS (shaded) is hidden in it, which is why the maternal ECG must be cancelled
# before the fetal ECG can be measured beat by beat.
# %%
x = data[0]
d = np.abs(fpk[:, None] - mpk[None, :])  # distance of every fetal to every maternal R-peak (samples)
jf, jm = np.unravel_index(np.argmin(d), d.shape)
print(f"Fetal beat closest to a maternal R-peak: {1000 * d[jf, jm] / fs:.0f} ms apart, at {t[fpk[jf]]:.2f} s")
jm = int(np.clip(jm, 1, len(mpk) - 2))
z = (t >= t[mpk[jm - 1]] - 0.3) & (t <= t[mpk[jm + 1]] + 0.3)
fig, ax = plt.subplots(figsize=(14, 5))
ax.plot(t[z], x[z], "k", linewidth=1, label="abdominal channel 1")
mz, fz = mpk[z[mpk]], fpk[z[fpk]]
ax.plot(t[mz], x[mz], "v", color="tab:red", markersize=10, label="maternal R-peaks")
ax.plot(t[fz], x[fz], "^", color="tab:blue", markersize=9, label="fetal R-peaks")
h = 0.06  # half width of the shaded span (s)
ax.axvspan(t[fpk[jf]] - h, t[fpk[jf]] + h, color="tab:blue", alpha=0.15, label="fetal beat under a maternal QRS")
ax.set_xlabel("time (s)")
ax.set_ylabel("amplitude (a.u.)")
ax.set_title("Maternal and fetal beats on abdominal channel 1")
ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
ax.grid(True)
fig.tight_layout()
plt.show()

# %% [markdown]
# ## The maternal and fetal beat SNR of every lead
# The beat SNR (see the helper) of each heart on each lead, after baseline wander removal (a
# zero-phase lowpass at 0.7 Hz subtracted).
#
# **Figure: maternal and fetal beat SNR by lead.** The maternal beat is clear on every lead (SNR
# above 10 dB); the fetal beat is strongest on the abdominal leads, abdominal channel 1 above all,
# and is buried under the maternal ECG on the thoracic leads (about -20 dB).
# %%
half = int(np.floor(0.05 * fs))  # 50 ms on each side of the R-peak (12 samples at 250 Hz)
snr = np.array([[beat_snr(data[c] - lp_filter_zero_phase(data[c], 0.7 / fs), pk, half)
                 for c in range(8)] for pk in (mpk, fpk)])
for c in range(8):
    print(f"{names[c]:12s}: maternal beat SNR {snr[0, c]:5.1f} dB, fetal beat SNR {snr[1, c]:6.1f} dB")
fig, ax = plt.subplots(figsize=(12, 4.5))
ax.bar(np.arange(8) - 0.2, snr[0], 0.4, color="tab:red", label="maternal")
ax.bar(np.arange(8) + 0.2, snr[1], 0.4, color="tab:blue", label="fetal")
ax.axhline(0, color="k", linewidth=0.8)
ax.set_xticks(range(8), names, rotation=20)
ax.set_ylabel("beat SNR (dB)")
ax.set_title("Maternal and fetal beat SNR by lead")
ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
ax.grid(True, axis="y")
fig.tight_layout()
plt.show()

# %% [markdown]
# ## Two independent heart rates
# **Figure: the maternal and fetal heart rates (bpm), beat by beat.** The fetal heart beats about
# 1.7 times faster than the maternal heart, and each rate varies on its own: the maternal rate falls
# and recovers while the fetal rate drifts up, so the two rhythms are independent.
# %%
hr_m = 60 * fs / np.diff(mpk)
hr_f = 60 * fs / np.diff(fpk)
print(f"Median heart rate: maternal {np.median(hr_m):.0f} bpm, fetal {np.median(hr_f):.0f} bpm")
fig, axs = plt.subplots(1, 2, figsize=(14, 4.5), sharex=True)
axs[0].plot(t[mpk[1:]], hr_m, "o-", color="tab:red")
axs[0].set_title("Maternal heart rate")
axs[1].plot(t[fpk[1:]], hr_f, "^-", color="tab:blue")
axs[1].set_title("Fetal heart rate")
for ax in axs:
    ax.set_xlabel("time (s)")
    ax.set_ylabel("heart rate (bpm)")
    ax.grid(True)
fig.tight_layout()
plt.show()

# %% [markdown]
# ## The legacy channel: after an incomplete maternal ECG cancellation
# A single abdominal channel (20 s at 1000 Hz), the record of the legacy script, which describes it
# as a channel after an incomplete cancellation of the maternal ECG. Its fetal R-peaks are detected
# with `peak_det_likelihood`, with the fetal settings above.
#
# **Figure: the fetal R-peaks of the channel over 3 s (top) and the fetal heart rate over the 20 s
# (bottom).** Between the fetal beats, the residual maternal complexes (the wider deflections not
# marked) have amplitudes close to the fetal QRS; where the detector takes one for a fetal beat or
# misses a fetal beat next to one, the fetal heart rate jumps away from its baseline. These
# residuals are typical of template subtraction methods.
# %%
rec3 = load_sample("fetal_ecg_0003")
fs3 = rec3["fs"]
testdata = rec3["data"][0]
t3 = np.arange(len(testdata)) / fs3
_, _, fpk3, _ = peak_det_likelihood(testdata, fs3, {"filter_type": "WAVELET", "PEAK_SIGN": "AUTO",
                                                    "min_peak_distance": 0.15})
hr3 = 60 * fs3 / np.diff(fpk3)
print(f"Legacy channel: {len(fpk3)} fetal R-peaks, median fetal heart rate {np.median(hr3):.0f} bpm, "
      f"{int(np.sum(np.abs(hr3 - np.median(hr3)) > 20))} beats more than 20 bpm from the median")
z = (t3 >= 6) & (t3 <= 9)
fig, axs = plt.subplots(2, 1, figsize=(14, 7))
axs[0].plot(t3[z], testdata[z], "k", linewidth=0.8, label="abdominal channel")
fz = fpk3[z[fpk3]]
axs[0].plot(t3[fz], testdata[fz], "^", color="tab:blue", markersize=9, label="fetal R-peaks")
axs[0].set_xlabel("time (s)")
axs[0].set_ylabel("amplitude (a.u.)")
axs[0].set_title("Abdominal channel after an incomplete maternal ECG cancellation, 6 to 9 s")
axs[0].legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
axs[1].plot(t3[fpk3[1:]], hr3, "^-", color="tab:blue")
axs[1].set_xlabel("time (s)")
axs[1].set_ylabel("fetal heart rate (bpm)")
axs[1].set_title("Fetal heart rate from the detected R-peaks")
for ax in axs:
    ax.grid(True)
fig.tight_layout()
plt.show()
