"""ICA (JADE) of a maternal-fetal recording augmented with a fetal R-peak (phase) channel.

ICA of maternal abdominal recordings separates the maternal ECG, the fetal ECG and noise, but the
fetal components may be split or mixed with noise when the fetal ECG is weak. Prior knowledge can
help: if the fetal R-peaks are known, an artificial channel with impulses at the fetal R-peaks can
be appended to the data before ICA. This channel shares the fetal beat timing with the fetal ECG
and guides the separation towards it; it is set to zero after the separating matrix is estimated,
so it does not appear in the components.

What to look for: the impulse channel needs every fetal R-peak, so the peaks are detected with
`peak_det_likelihood` on the fetal independent component; a naive threshold detector (local maxima
above a fixed level, the legacy code) is kept for comparison. On this recording the naive detector
finds 15 of the 22 fetal beats (its RR series jumps to two and three times the fetal RR of about
450 ms), while `peak_det_likelihood` finds all 22 with a regular RR series. The augmented ICA is then
compared with the original ICA (the number of the most correlated original component is given on
each panel). Here the fetal ECG is already well separated by the ICA of the recording alone, so
the impulse channel changes little, with either detector: each of the first 8 augmented components
is the original component of the same number (correlation coefficients above 0.99 in magnitude),
and the ninth one, the extra component of the augmented data, is most correlated with component 1
(about 0.70). The prior is meant for recordings where the fetal ECG is weak; it can only help if
its impulses are at the right beats.

Compared with the ICA of the recording alone. Python twin of
matlab/examples/fetal-ecg/example_fecg_additional_phase_channel.m.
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
# ## ICA of the recording
# The 8 channels of the DaISy maternal-fetal recording (5 abdominal and 3 thoracic channels).
# %%
rec = load_sample("fetal_ecg_0001")
data, fs = rec["data"], rec["fs"]
s0 = jade_r(data) @ data
N = data.shape[1]

# %% [markdown]
# ## The fetal R-peaks
# The fetal R-peaks are detected on the fetal independent component (component 8), first with the
# naive detector of the legacy code (local maxima above a fixed threshold `th`, within 10 samples on
# each side), then with `peak_det_likelihood`, with these settings:
#
# - `filter_type` 'WAVELET': the QRS-band wavelet details, the detector's filter for raw ECG;
# - `min_peak_distance` 0.15 s: the half window in which a candidate must be the envelope maximum;
#   fetal RR intervals stay above 0.3 s (heart rates below 200 beats per minute), so two fetal beats
#   cannot fall in one window (the default, 0.2 s, is set for adult heart rates);
# - `PEAK_SIGN` 'AUTO': the sign of an independent component is arbitrary, so the polarity of the
#   R-peaks is taken from the data.
# %%
ch = s0[7]
th = 3  # threshold of the naive detector (units of the component, unit variance)
naive = np.array([i for i in range(10, N - 10)
                  if (th > 0 and ch[i] > th and ch[i - 10:i + 11].max() == ch[i])
                  or (th < 0 and ch[i] < th and ch[i - 10:i + 11].min() == ch[i])])
params = {"filter_type": "WAVELET", "min_peak_distance": 0.15, "PEAK_SIGN": "AUTO"}
_, _, fpeaks, _ = peak_det_likelihood(ch, fs, params)
print(f"Fetal R-peaks: naive detector {len(naive)}, peak_det_likelihood {len(fpeaks)}; median RR "
      f"{1000 * np.median(np.diff(fpeaks)) / fs:.0f} ms")

# %% [markdown]
# ## Fetal R-peaks of the two detectors
# **Figure: the fetal R-peaks of the two detectors on 4 s of the fetal component (top) and their RR
# series (bottom).** The naive detector misses the fetal beats whose R-peak is below its threshold,
# and each miss doubles or triples an RR interval; `peak_det_likelihood` marks every beat, and its RR
# series is flat at the fetal rhythm.
# %%
t = np.arange(N) / fs
zoom = t <= 4
fig, axs = plt.subplots(2, 1, figsize=(14, 7))
axs[0].plot(t[zoom], ch[zoom], "k", linewidth=0.8, label="fetal independent component")
nz, fz = naive[naive / fs <= 4], fpeaks[fpeaks / fs <= 4]
axs[0].plot(t[fz], ch[fz], "o", color="tab:green", markersize=10, markerfacecolor="none", label="peak_det_likelihood")
axs[0].plot(t[nz], ch[nz], "x", color="tab:red", markersize=8, markeredgewidth=2, label=f"naive (threshold {th})")
axs[0].axhline(th, color="tab:red", linestyle=":", label="naive threshold")
axs[0].set_xlabel("time (s)")
axs[0].set_ylabel("amplitude (unit variance)")
axs[0].set_title("Fetal R-peaks on the fetal independent component, 0 to 4 s")
axs[0].legend(loc="lower right", ncol=2)
axs[1].plot(t[naive[1:]], 1000 * np.diff(naive) / fs, "x-", color="tab:red", label="naive")
axs[1].plot(t[fpeaks[1:]], 1000 * np.diff(fpeaks) / fs, "o-", color="tab:green", label="peak_det_likelihood")
axs[1].set_xlabel("time (s)")
axs[1].set_ylabel("RR interval (ms)")
axs[1].set_title("Fetal RR series")
axs[1].legend(loc="upper right")
for ax in axs:
    ax.grid(True)
fig.tight_layout()
plt.show()

# %% [markdown]
# ## The fetal R-peak channel
# The channel has negative impulses at the fetal R-peaks. With the naive peaks, the augmented ICA is
# run as well, to compare the two channels.
#
# **Figure: the two impulse channels.** The channel from the naive peaks has gaps at the missed
# beats; the channel from `peak_det_likelihood` has one impulse per fetal beat.
# %%
phase = np.zeros(N)
phase[fpeaks] = -1
phase_naive = np.zeros(N)
phase_naive[naive] = -1
fig, axs = plt.subplots(2, 1, figsize=(14, 4.5), sharex=True)
for ax, ph, name, color in ((axs[0], phase_naive, "naive peaks", "tab:red"),
                            (axs[1], phase, "peak_det_likelihood peaks", "tab:green")):
    ax.plot(t, ph, color=color)
    ax.set_ylabel("impulse")
    ax.set_title(f"Impulse channel, {name} ({int(-ph.sum())} impulses)")
    ax.grid(True)
axs[1].set_xlabel("time (s)")
plt.show()

# %% [markdown]
# ## ICA of the augmented data
# %%
# ICA of the augmented data; the impulse channel is removed after separation
data2 = np.vstack([data, phase])
W1 = jade_r(data2)
data2[-1] = 0
s3 = W1 @ data2
# the same with the naive impulse channel
data2n = np.vstack([data, phase_naive])
W1n = jade_r(data2n)
data2n[-1] = 0
s3n = W1n @ data2n
for name, s in (("peak_det_likelihood", s3), ("naive", s3n)):
    c = [abs(np.corrcoef(s[i], s0[i])[0, 1]) for i in range(s0.shape[0])]
    print(f"Augmented ICA ({name} peaks): |correlation| of components 1-8 with the original ones "
          f"{min(c):.3f} or more")

# %% [markdown]
# ## Results
# The components of the augmented ICA (impulse channel from peak_det_likelihood; blue, normalized),
# each with the most correlated component of the original ICA (red); the labels give the numbers of
# the new and (in parentheses) the original components.
# %%
# the most correlated component of the original ICA for each new component (MATLAB indexes)
match = np.zeros(s3.shape[0])
fig, ax = plt.subplots(s3.shape[0], 1, sharex=True, figsize=(9, 11))
for i in range(s3.shape[0]):
    a = s3[i] / np.std(s3[i], ddof=1)
    c = [np.correlate(a, s0[j] / np.std(s0[j], ddof=1), "full").max() for j in range(s0.shape[0])]
    j = int(np.argmax(c))
    match[i] = j + 1
    ax[i].plot(t, s0[j] / np.std(s0[j], ddof=1), "r")
    ax[i].plot(t, a, "b")
    ax[i].set_ylabel(f"{i + 1} ({j + 1})")
    ax[i].grid(True)
ax[-1].set_xlabel("time(s)")
plt.show()
