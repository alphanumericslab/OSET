r"""EMG quantification: preprocessing, amplitude measures, onset detection, contraction features,
spectral measures, and the trial average synchronized on the onsets.

Surface electromyography (EMG) records the electrical activity of the muscles: the sum of the
action potentials of the active motor units, a noise-like signal whose amplitude grows with the
force of the contraction and whose spectrum lies mostly between 20 and a few hundred Hz. This
example goes through the usual quantification chain, with the functions of `oset.emg` and of the
generic filters:

1. preprocessing: drift (baseline) removal (`baseline_sliding_window_twice`), a powerline notch
   (`notch_filter_iir`) and a band-pass (`butterworth_filter_zero_phase`);
2. amplitude measures over time: the rectified signal, the linear envelope (rectified and lowpass
   filtered), the moving RMS, and the Teager-Kaiser energy, which also weights the instantaneous
   frequency and sharpens the onsets;
3. onset detection: the envelope threshold (rest mean + k SD, held for a minimum duration) and
   `emg_onset` (the trend of the windowed standard deviation);
4. features of each contraction: duration, RMS, integrated EMG and peak envelope;
5. spectral measures: the mean and median frequencies in sliding windows (their decrease during a
   sustained contraction is the classical sign of muscle fatigue);
6. the comparison of the trials, and the average of the rectified trials synchronized on their
   onsets (`emg_quantification`).

The original recordings (BioSemi BDF files of a motor task) are not public; the trials are built
from the muscle artifact record of the MIT-BIH Noise Stress Test Database (NSTDB, 360 Hz, ADC
units): each trial is a 10-s excerpt, attenuated 20 times before a known onset (rest) and kept
after it (contraction), so the detected onsets can be compared with the true ones (4.0, 4.5 and
3.6 s). The source is a muscle-artifact noise record, not a controlled contraction, so the trials
show no fatigue and no physiological difference between them: the example illustrates the
measures, not a motor effect.

What to look for: the envelope and the moving RMS follow the contraction; the Teager-Kaiser
energy rises sharply at the onset; the envelope detector finds the onsets within 0.1 s and
`emg_onset` within about 0.2 s; the median frequency fluctuates without a trend (no fatigue in this
data). Try a smaller attenuation before the
onset (e.g. 0.3 instead of 0.05), a lower threshold factor `k_sd`, or another envelope cut-off.

References: H. J. Hermens, B. Freriks, C. Disselhorst-Klug and G. Rau, "Development of
recommendations for SEMG sensors and sensor placement procedures" (SENIAM), Journal of
Electromyography and Kinesiology, vol. 10, no. 5, pp. 361-374, 2000,
doi:10.1016/s1050-6411(00)00027-4. E. A. Clancy, E. L. Morin and R. Merletti, "Sampling,
noise-reduction and amplitude estimation issues in surface electromyography," Journal of
Electromyography and Kinesiology, vol. 12, no. 1, pp. 1-16, 2002, doi:10.1016/s1050-6411(01)00033-5.
X. Li, P. Zhou and A. S. Aruin, "Teager-Kaiser energy operation of surface EMG improves muscle
activity onset detection," Annals of Biomedical Engineering, vol. 35, no. 9, pp. 1532-1538, 2007,
doi:10.1007/s10439-007-9320-z. C. J. De Luca, "Myoelectrical manifestations of localized muscular
fatigue in humans," Critical Reviews in Biomedical Engineering, vol. 11, no. 4, pp. 251-279, 1984.
E. Seraj and K. Mahalingam, "Essential Motor Cortex Signal Processing: an ERP and functional
connectivity MATLAB toolbox - User Guide, Version 1.0," arXiv:1907.02862, 2019.

Python twin of matlab/examples/emg/example_emg_quantification.m (sample record noise_0003).
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset._compat import movmean, pwelch
from oset.emg import emg_onset, emg_quantification
from oset.generic.filters import (
    baseline_sliding_window_twice,
    butterworth_filter_zero_phase,
    notch_filter_iir,
)
from oset.generic.quantization import mround

# %% [markdown]
# ## Simulated trials
# Three 10-s excerpts of the muscle noise, each with a rest period (amplitude scaled by 0.05) before
# its true onset.
# %%
ma = load_sample("noise_0003")
fs = ma["fs"]
onsets_true = [4.0, 4.5, 3.6]  # seconds
raw = []
for k, t0 in enumerate(onsets_true):
    seg = ma["data"][0, k * 3600:(k + 1) * 3600]  # 10-s excerpts of the muscle noise
    raw.append(np.where(np.arange(len(seg)) / fs < t0, 0.05, 1.0) * seg)  # rest, then contraction
t = np.arange(3600) / fs

# %% [markdown]
# ## Preprocessing
# The drift is removed by subtracting two cascaded moving averages of 200 samples (0.56 s), the
# powerline line by a zero-phase notch at `f0` (60 Hz for this American recording; 50 Hz in
# Europe/Asia), and the signal is band-pass filtered between 20 Hz (removes the movement artefacts
# and the residual drift, as recommended for surface EMG) and 150 Hz (below the Nyquist frequency of
# 180 Hz; surface EMG sampled at 1 kHz or more is usually band-limited to about 450 Hz). The
# spectra of trial 1 before and after: the power below 20 Hz and above 150 Hz is removed; this
# record has no powerline line, so the notch only cuts a narrow dip at 60 Hz.
# %%
f0 = 60.0              # powerline frequency (Hz): 60 Hz in the Americas, 50 Hz in Europe/Asia
notch_q = 30.0         # notch quality factor: -3 dB width f0 / q = 2 Hz
band = [20.0, 150.0]   # EMG band (Hz), limited by fs / 2 = 180 Hz
clean = []
for x in raw:
    d = x - np.ravel(baseline_sliding_window_twice(x, 200, 200, "mn")[0])
    clean.append(butterworth_filter_zero_phase(notch_filter_iir(d, fs, f0, q=notch_q), fs, band,
                                               btype="bandpass", order=2))

fig, ax = plt.subplots(1, 1, figsize=(14, 4.5), layout="constrained")
for sig, lbl in ((raw[0], "raw"), (clean[0], "drift removal + notch + 20-150 Hz band-pass")):
    P, f = pwelch(sig - sig.mean(), 360, 180, 360, fs)
    ax.semilogy(f, P, label=lbl)
ax.axvline(f0, color="r", linestyle=":", label=f"powerline ({f0:g} Hz)")
ax.set_xlabel("Frequency (Hz)")
ax.set_ylabel("PSD (ADC units$^2$/Hz)")
ax.set_title("Trial 1: the band-pass removes the power below 20 Hz")
ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1))
ax.grid(True)

# %% [markdown]
# ## Amplitude measures
# On the preprocessed trial 1, around its onset: the full-wave rectified EMG $|x|$; the linear
# envelope, the rectified EMG lowpass filtered at `env_fc` = 6 Hz (zero phase; the usual 3-10 Hz
# range follows the force changes of a voluntary contraction); the moving RMS over `rms_win` = 250
# ms (a common window for the RMS amplitude; centered, so it starts rising half a window before the
# onset); and the Teager-Kaiser energy $\psi[n] = x[n]^2 - x[n-1]x[n+1]$, which grows with both the
# amplitude and the frequency and marks the onset sharply.
# %%
env_fc = 6.0     # linear envelope cut-off (Hz)
rms_win = 0.25   # moving RMS window (s)
env = [butterworth_filter_zero_phase(np.abs(y), fs, env_fc, btype="lowpass", order=2) for y in clean]
mrms = [np.sqrt(movmean(y ** 2, int(mround(rms_win * fs)))) for y in clean]
tke = [np.concatenate([[0.0], y[1:-1] ** 2 - y[:-2] * y[2:], [0.0]]) for y in clean]

zoom = (t >= onsets_true[0] - 1) & (t < onsets_true[0] + 1)
fig, ax = plt.subplots(3, 1, figsize=(14, 8), sharex=True, layout="constrained")
ax[0].plot(t[zoom], clean[0][zoom], color="0.6", linewidth=0.6, label="EMG")
ax[0].plot(t[zoom], np.abs(clean[0][zoom]), "k", linewidth=0.6, label="rectified")
ax[0].set_ylabel("ADC units")
ax[0].set_title("Preprocessed and rectified EMG")
ax[1].plot(t[zoom], env[0][zoom], "b", linewidth=1.5, label=f"linear envelope ({env_fc:g} Hz)")
ax[1].plot(t[zoom], mrms[0][zoom], "m", linewidth=1.5, label=f"moving RMS ({rms_win * 1000:g} ms)")
ax[1].set_ylabel("ADC units")
ax[1].set_title("Amplitude estimates")
ax[2].plot(t[zoom], tke[0][zoom], "g", linewidth=0.8, label="Teager-Kaiser energy")
ax[2].set_ylabel("ADC units$^2$")
ax[2].set_title("Teager-Kaiser energy")
ax[2].set_xlabel("Time (s)")
for a in ax:
    a.axvline(onsets_true[0], color="k", linestyle="--", linewidth=0.8)
    a.legend(loc="upper left", bbox_to_anchor=(1.01, 1))
    a.grid(True)
fig.suptitle("Trial 1 around its true onset (dashed): every measure rises with the contraction")

# %% [markdown]
# ## Onset detection and activity windows
# The envelope detector: the threshold is the mean plus `k_sd` standard deviations of the envelope
# over a rest reference period (0.5 to 2.5 s of each trial, away from the filter edges), and the
# activity windows are the runs above the threshold that last at least `min_dur` = 0.1 s (shorter
# crossings are bursts of noise). `k_sd` = 10 because the rest period of these trials is the same
# muscle noise attenuated 20 times, with bursts; on a quiet physiological baseline, about 3 is usual.
# `emg_onset` (windows of 10 samples, threshold 0.5 times the SD of the whole trial) is shown for
# comparison. Both detectors anticipate the true onsets slightly, because the smoothing spreads the
# rise of the amplitude backwards.
# %%
k_sd = 10.0      # threshold factor (rest mean + k_sd * rest SD)
min_dur = 0.1    # minimum duration of an activity window (s)
ref = (int(mround(0.5 * fs)), int(mround(2.5 * fs)))  # rest reference period (samples)
n_min = int(mround(min_dur * fs))
onset_env = np.zeros(3)
windows = []
for k in range(3):
    e = env[k]
    th = e[ref[0]:ref[1]].mean() + k_sd * np.std(e[ref[0]:ref[1]], ddof=1)
    above = np.concatenate([[False], e > th, [False]])
    above[1:ref[1] + 1] = False  # search after the reference period
    starts = np.flatnonzero(~above[:-1] & above[1:])
    stops = np.flatnonzero(above[:-1] & ~above[1:])  # exclusive
    keep = stops - starts >= n_min
    windows.append((starts[keep], stops[keep], th))
    onset_env[k] = starts[keep][0] / fs
onset_sampl, onset_time = np.zeros(3), np.zeros(3)
for k in range(3):
    onset_sampl[k], onset_time[k] = emg_onset(clean[k], fs, 10, k + 1, 0.5)
print("true onsets (s):     ", onsets_true)
print("envelope onsets (s): ", np.round(onset_env, 2))
print("emg_onset onsets (s):", np.round(onset_time, 2))

fig, ax = plt.subplots(3, 1, figsize=(14, 8), sharex=True, layout="constrained")
for k in range(3):
    starts, stops, th = windows[k]
    for s0, s1 in zip(starts, stops):
        ax[k].axvspan(s0 / fs, s1 / fs, color="y", alpha=0.3, linewidth=0)
    ax[k].plot(t, clean[k], color="0.6", linewidth=0.4)
    ax[k].plot(t, env[k], "b", linewidth=1.2, label="envelope")
    ax[k].axhline(th, color="b", linestyle=":", label=f"threshold (rest mean + {k_sd:g} SD)")
    ax[k].axvline(onsets_true[k], color="k", linestyle="--", label="true onset")
    ax[k].axvline(onset_env[k], color="g", linewidth=1.5, label="envelope onset")
    ax[k].axvline(onset_time[k], color="r", linewidth=1.5, label="emg_onset")
    ax[k].set_ylabel(f"Trial {k + 1} (ADC units)")
    ax[k].grid(True)
ax[0].legend(loc="upper left", bbox_to_anchor=(1.01, 1))
ax[2].set_xlabel("Time (s)")
fig.suptitle("Detected onsets and activity windows (shaded) of the three trials")

# %% [markdown]
# ## Contraction features
# For each trial, the contraction spans from the start of its first activity window to the end of
# its last one (the envelope dips briefly below the threshold during the contraction): its duration,
# the RMS of the EMG, the integrated EMG (iEMG, the integral of the rectified EMG) and the peak of the
# envelope.
# %%
features = np.zeros((3, 4))  # duration (s), RMS, iEMG (ADC units * s), peak envelope
for k in range(3):
    s0, s1 = windows[k][0][0], windows[k][1][-1]
    y = clean[k][s0:s1]
    features[k] = [(s1 - s0) / fs, np.sqrt(np.mean(y ** 2)), np.sum(np.abs(y)) / fs, env[k][s0:s1].max()]
print("trial   duration (s)   RMS (ADC)   iEMG (ADC*s)   peak envelope (ADC)")
for k in range(3):
    print(f"{k + 1:5d}   {features[k, 0]:12.2f}   {features[k, 1]:9.2f}   {features[k, 2]:12.2f}   "
          f"{features[k, 3]:19.2f}")

# %% [markdown]
# ## Mean and median frequency
# In 1-s windows with 0.5-s steps over each contraction, the Welch spectrum (128-sample Hamming
# segments, 256-point DFT) gives the mean frequency $\mathrm{MNF} = \sum f P(f) / \sum P(f)$ and the
# median frequency MDF, which splits the power in two halves, both within the EMG band (the MDF is
# quantized by the 1.4-Hz bins of the DFT). During a
# sustained fatiguing contraction they decrease (slower conduction of the muscle fibres); here
# they fluctuate without a trend, as expected from this data.
# %%
win, step = int(fs), int(fs / 2)
mnf, mdf, rms_w, t_w = [], [], [], []
for k in range(3):
    s0, s1 = windows[k][0][0], windows[k][1][-1]
    m1, m2, r, tw = [], [], [], []
    for a in range(s0, s1 - win + 1, step):
        y = clean[k][a:a + win]
        P, f = pwelch(y, 128, 64, 256, fs)
        inb = (f >= band[0]) & (f <= band[1])
        P, f = P[inb], f[inb]
        m1.append(np.sum(f * P) / np.sum(P))
        m2.append(f[np.flatnonzero(np.cumsum(P) >= np.sum(P) / 2)[0]])
        r.append(np.sqrt(np.mean(y ** 2)))
        tw.append((a + win / 2) / fs)
    mnf.append(np.array(m1))
    mdf.append(np.array(m2))
    rms_w.append(np.array(r))
    t_w.append(np.array(tw))
fig, ax = plt.subplots(1, 1, figsize=(14, 4.5), layout="constrained")
for k in range(3):
    ax.plot(t_w[k] - onset_env[k], mdf[k], "o-", label=f"MDF, trial {k + 1}")
    ax.plot(t_w[k] - onset_env[k], mnf[k], "s:", color=ax.lines[-1].get_color(), label=f"MNF, trial {k + 1}")
ax.set_xlabel("Time from the contraction onset (s)")
ax.set_ylabel("Frequency (Hz)")
ax.set_title("Median (MDF) and mean (MNF) frequency in 1-s windows: no fatigue trend in this data")
ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1), ncol=1)
ax.grid(True)

# %% [markdown]
# ## Comparison of the trials
# The RMS and the median frequency of the 1-s windows of each trial (dots) and their medians
# (bars): a compact way to compare trials or conditions.
# %%
fig, ax = plt.subplots(1, 2, figsize=(14, 4.5), layout="constrained")
for a, vals, lbl in ((ax[0], rms_w, "RMS (ADC units)"), (ax[1], mdf, "Median frequency (Hz)")):
    for k in range(3):
        a.plot(np.full(len(vals[k]), k + 1) + np.linspace(-0.15, 0.15, len(vals[k])), vals[k], ".", color="0.4")
        a.plot([k + 0.7, k + 1.3], [np.median(vals[k])] * 2, "r", linewidth=2)
    a.set_xticks([1, 2, 3])
    a.set_xticklabels(["trial 1", "trial 2", "trial 3"])
    a.set_ylabel(lbl)
    a.grid(True, axis="y")
ax[0].set_title("Windowed RMS per trial (red: median)")
ax[1].set_title("Windowed median frequency per trial (red: median)")

# %% [markdown]
# ## Trial average synchronized on the onsets
# `emg_quantification` removes the ECG that may contaminate the EMG (a 1-30 Hz estimate), aligns the
# trials on their onsets (here those of `emg_onset`), and averages the rectified trials over 2 s
# after the onset; `max_slope` is the largest increase of the quantified EMG between two samples.
# %%
emg_quant, synch_emg, ecg_estimate, time_vec = emg_quantification(clean, fs, onset_sampl, 2)
max_slope = np.max(np.diff(np.ravel(emg_quant)))
print("max_slope =", max_slope)
trig = np.min(onset_sampl + 1) / fs  # the onsets on the synchronized time axis (s)
fig, ax = plt.subplots(1, 1, figsize=(14, 4.5), layout="constrained")
ax.plot(np.ravel(time_vec) - trig, np.ravel(emg_quant), linewidth=1.5)
ax.axvline(0, color="r", linestyle="--")
ax.set_xlabel("Time from the onset (s)")
ax.set_ylabel("Quantified EMG (ADC units)")
ax.set_title("emg_quantification: average rectified EMG of the three trials, aligned on their onsets")
ax.grid(True)
plt.show()
