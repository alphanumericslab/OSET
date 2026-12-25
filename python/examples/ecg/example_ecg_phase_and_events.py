"""Cardiac phase and beat events: in-phase samples, phase kernels, average beats, beat stacking, cancellation and SNR.

Once the R-peaks of an ECG are known, every sample can be given a cardiac phase (from -pi to pi,
0 at the R-peaks; `phase_calculator`), and the beats can be handled as repeated events. This
example goes through the OSET tools built on these two ideas:

* `synchronous_phase_samples` and `find_in_phase_samples`: pairs of samples (T0, T1) at the same
  cardiac phase in consecutive beats, the basis of the periodic component analysis (PiCA);
* `phase2kernel`: a soft assignment of the samples to phase bins (a circular Gaussian kernel),
  from which a phase-domain average beat is a weighted mean;
* `avg_beat_calculator`: the mean and standard deviation of the beats around the R-peaks (time
  domain), and `ecg_mean_phase_beat`: the mean beat in the phase domain as a feature vector;
* `event_stacker`, `event_canceller` and `event_snr`: the beats stacked as the rows of a matrix,
  a beat template subtracted at every R-peak, and the SNR of each beat against the template.

What to look for: the in-phase samples are one RR interval apart, and the ECG is strongly
correlated with itself one beat later; the time- and phase-domain average beats have the same
P, QRS and T waves, but the phase kernel lowers the narrow R-wave by about a quarter (a wider kernel
lowers it more); cancelling the template leaves a small residual, mostly beat-to-beat baseline steps,
and the beat SNRs are high on this clean record. Try another lead, or a record with a variable heart
rate (the phase-domain tools follow it).

Reference: R. Sameni, C. Jutten and M. B. Shamsollahi, "Multichannel electrocardiogram decomposition
using periodic component analysis," IEEE Trans. Biomed. Eng., 55(8):1935-1940, 2008,
doi:10.1109/TBME.2008.919714 (the cardiac phase and the in-phase samples of PiCA).

Python twin of matlab/examples/ecg/example_ecg_phase_and_events.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset.ecg.beats import avg_beat_calculator
from oset.ecg.features import ecg_mean_phase_beat
from oset.ecg.peak_detection import peak_det_likelihood
from oset.ecg.phase import (
      find_in_phase_samples,
      phase2kernel,
      phase_calculator,
      synchronous_phase_samples,
)
from oset.generic.events import event_canceller, event_snr, event_stacker
from oset.generic.filters import lp_filter_zero_phase

# %% [markdown]
# ## Data, R-peaks and cardiac phase
# 10 s of lead II of record ecg_0011 (PTB, 1000 Hz, mV), baseline removed by a zero-phase lowpass
# at 0.7 Hz (below the heart rate). The R-peaks are detected by `peak_det_likelihood` (default
# parameters) as an impulse train; their sample indexes are 1-based in MATLAB and 0-based in Python.
# %%
rec = load_sample("ecg_0011")
fs = rec["fs"]
duration = 10.0  # s: about ten beats, quick to run
data = rec["data"][1, :round(duration * fs)]
x = data - lp_filter_zero_phase(data, 0.7 / fs)  # 0.7 Hz: below the heart rate
t = np.arange(len(x)) / fs
peaks = peak_det_likelihood(x, fs)[0]
r = np.flatnonzero(peaks)  # R-peak sample indexes
rr = np.diff(r)  # samples
phase, _ = phase_calculator(peaks)
print(f"{len(r)} R-peaks at samples {r}; median RR {np.median(rr) / fs * 1000:.0f} ms")

# %% [markdown]
# ## Samples of equal phase in consecutive beats
# `synchronous_phase_samples(peaks)` (R-peaks-only mode) pairs each sample with the sample at the same
# position in the next beat; `find_in_phase_samples(peaks, phase)` searches, for every sample, the
# sample of the same phase within the next beat (between the shortest and the longest RR interval
# later). The correlation of x[T0] with x[T1] measures how periodic the ECG is: it is the beat-lagged
# covariance used by PiCA.
#
# The figure: (top) three samples of the second beat, on its P wave (170 ms before the R-peak), its
# R-peak and its T wave (290 ms after), joined to their in-phase samples of the next beat; (middle)
# the cardiac phase, a sawtooth from -pi to pi that restarts at every R-peak; (bottom) the lag
# T1 - T0 of every sample: it follows the RR intervals, between the shortest and the longest.
# %%
T0s, T1s = synchronous_phase_samples(peaks)
T0, T1 = find_in_phase_samples(peaks, phase)
lag = T1 - T0
print(f"synchronous_phase_samples: {len(T0s)} pairs, lags {np.min(T1s - T0s)} to {np.max(T1s - T0s)} samples")
print(f"find_in_phase_samples    : {len(T0)} pairs, lags {np.min(lag)} to {np.max(lag)} samples "
      f"(RR {np.min(rr)} to {np.max(rr)} samples)")
print(f"correlation of x(T0) and x(T1): {np.corrcoef(x[T0], x[T1])[0, 1]:.4f}")
examples = r[1] + np.round(np.array([-0.17, 0.0, 0.29]) * fs).astype(int)  # P wave, R-peak, T wave of beat 2
fig, ax = plt.subplots(3, 1, figsize=(14, 8), sharex=True)
ax[0].plot(t, x, "k", lw=0.8, label="ECG")
ax[0].plot(t[r], x[r], "ro", label="R-peaks")
for k, n0 in enumerate(examples):
    n1 = T1[n0]
    ax[0].plot([t[n0], t[n1]], [x[n0], x[n1]], "o--", color=f"C{k}", lw=1,
               label=f"T0 = {t[n0]:.3f} s -> T1 = {t[n1]:.3f} s")
ax[0].set_title("find_in_phase_samples: each sample and the sample of the same phase in the next beat")
ax[0].set_ylabel("mV")
ax[0].legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), fontsize=8)
ax[1].plot(t, phase, "b")
ax[1].set_title("phase_calculator: the cardiac phase, 0 at the R-peaks")
ax[1].set_ylabel("phase (rad)")
ax[2].plot(t[T0], lag / fs * 1000)
ax[2].set_title("The lag T1 - T0 follows the RR intervals")
ax[2].set_ylabel("T1 - T0 (ms)")
ax[2].set_xlabel("time of T0 (s)")
for a in ax:
    a.grid(True)
ax[0].set_xlim(0, 4)
plt.tight_layout()

# %% [markdown]
# ## Phase kernels and the phase-domain average beat
# `phase2kernel` gives, for every sample, the weights of 100 phase bins over [-pi, pi) (bins of
# 2 pi / 100 = 0.063 rad, 10 ms at a 1 s RR interval) as a circular Gaussian of 0.05 rad standard
# deviation (about one bin, a light smoothing, which still lowers the narrow R-wave). The
# kernel-weighted mean of the samples of each bin is the phase-domain average beat.
# %%
num_bins = 100  # phase bins over [-pi, pi)
sigma = 0.05  # rad: about one bin
K = phase2kernel(phase, num_bins, sigma)
avg_phase_beat = (K @ x) / np.sum(K, axis=1)
bin_phase = -np.pi + 2 * np.pi * np.arange(num_bins) / num_bins
print(f"phase2kernel: {K.shape[0]} bins x {K.shape[1]} samples; average beat peak {np.max(avg_phase_beat):.3f} mV "
      f"at phase {bin_phase[np.argmax(avg_phase_beat)]:.3f} rad")

# %% [markdown]
# ## Average beats in the time and phase domains
# `avg_beat_calculator` averages the windows of 400 ms on each side of the R-peaks (half window
# 400 samples, less than half the shortest RR interval) after removing the mean of each window
# ('mean': the local baseline); its second output is the beat-to-beat standard deviation.
# `ecg_mean_phase_beat` returns the phase-domain mean beat in microvolts on 100 phase bins, as a
# feature vector (with its baseline aligned to zero, flag 1).
#
# What to look for in the figure: (left) the three mean beats on one time axis, the phase bins converted to ms
# with the median RR interval (one turn of 2 pi = one median RR), and the beat-to-beat standard deviation of the
# time-domain beat as a band (narrow: the beats of this record are very similar). The P, QRS and T waves are at
# the same places, but both phase-domain beats have a lower R wave (printed: 1.11 and 1.42 mV against 1.49 mV in
# time). (Right) why: the phase-kernel beat for a range of kernel widths, on the QRS complex; each bin averages
# the samples within about one kernel width of its phase (0.05 rad is 8 ms at this RR), so the narrow R wave is
# smoothed, the more so the wider the kernel.
# %%
wlen = round(0.4 * fs)  # samples: 400 ms on each side of the R-peaks
mean_beat, sd_beat = avg_beat_calculator(x, peaks, wlen, "mean")
feat, info = ecg_mean_phase_beat(1000 * x, peaks, num_bins, 1)  # mV -> uV
print(f"avg_beat_calculator: {len(mean_beat)} samples, peak {np.max(mean_beat):.3f} mV, "
      f"median beat-to-beat SD {np.median(sd_beat):.4f} mV")
print(f"ecg_mean_phase_beat: {np.size(feat)} bins, peak {np.nanmax(feat):.1f} uV")
rr_med_ms = np.median(rr) / fs * 1000  # ms: one turn of the phase
to_ms = rr_med_ms / (2 * np.pi)  # ms per rad
tb = (np.arange(len(mean_beat)) - wlen) / fs * 1000  # ms from the R-peak
sigmas = (0.01, 0.02, 0.05, 0.1, 0.2)  # rad: kernel widths of the sweep
sweep = []
for sg in sigmas:
    Ks = phase2kernel(phase, num_bins, sg)
    sweep.append((Ks @ x) / np.sum(Ks, axis=1))
    print(f"phase kernel sigma {sg:4.2f} rad ({sg * to_ms:4.1f} ms): R-wave peak {np.max(sweep[-1]):.3f} mV")
fig, ax = plt.subplots(1, 2, figsize=(14, 4.5))
ax[0].fill_between(tb, mean_beat - sd_beat, mean_beat + sd_beat, color="0.7", alpha=0.6, label="time domain +/- SD")
ax[0].plot(tb, mean_beat, "k", lw=1.5, label="avg_beat_calculator (time)")
ax[0].plot(bin_phase * to_ms, avg_phase_beat, "o-", color="C0", ms=3, lw=1, label="phase2kernel mean (phase)")
ax[0].plot(bin_phase * to_ms, np.ravel(feat) / 1000, "s-", color="C1", ms=3, lw=1,
           label="ecg_mean_phase_beat / 1000 (phase)")
ax[0].set_xlim(-400, 400)
ax[0].set_title("Time and phase mean beats: the phase-domain R waves are lower")
ax[0].set_xlabel("time from the R-peak (ms; phase bins x median RR / 2 pi)")
ax[0].set_ylabel("lead II (mV)")
ax[0].legend(loc="upper left", fontsize=8)
ax[1].plot(tb, mean_beat, "k", lw=2, label="time domain")
for sg, y, c in zip(sigmas, sweep, plt.cm.viridis(np.linspace(0, 0.9, len(sigmas)))):
    ax[1].plot(bin_phase * to_ms, y, "o-", color=c, ms=3, lw=1, label=f"sigma = {sg:g} rad ({sg * to_ms:.0f} ms)")
ax[1].set_xlim(-100, 100)
ax[1].set_title("A wider phase kernel lowers and widens the R wave")
ax[1].set_xlabel("time from the R-peak (ms)")
ax[1].set_ylabel("lead II (mV)")
ax[1].legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), fontsize=8)
for a in ax:
    a.grid(True)
plt.tight_layout()

# %% [markdown]
# Caption: with the narrowest kernels the phase-domain R wave approaches the time-domain one, but the bins
# (2 pi / 100, 10 ms) then hold few samples each; the kernel width trades the smoothing of narrow waves against
# the noise of the average.
#
# ## Beat stacking, template cancellation and beat SNR
# `event_stacker` puts the 801-sample windows (400 ms on each side) of the inner R-peaks (the first
# and last beats may be cut by the ends of the excerpt) as the rows of a matrix; their sample-wise
# median is a beat template. `event_canceller` subtracts the template at every R-peak: the residual
# holds what differs from beat to beat (noise, beat-to-beat variability). `event_snr` gives the SNR
# of each beat against the median and mean templates (in dB).
#
# What to look for in the first figure: (left) the stacked beats and their median template; (right) the SNR of
# each beat, lowest for the beats that differ most from the template.
# %%
width = 2 * wlen + 1  # samples: odd window centred on the R-peak
inner = r[1:-1]
stacked, n_nonzero = event_stacker(x, inner, width)
template = np.median(stacked, axis=0)
residual = event_canceller(x, template, inner)
snr_median, snr_mean = event_snr(x, inner, width)[:2]
seg = slice(inner[0] - wlen, inner[-1] + wlen + 1)
print(f"event_stacker: {stacked.shape[0]} beats x {stacked.shape[1]} samples")
print(f"event_canceller: RMS {np.sqrt(np.mean(x[seg] ** 2)):.4f} mV before, "
      f"{np.sqrt(np.mean(residual[seg] ** 2)):.4f} mV after")
print(f"event_snr (median template): {np.min(snr_median):.1f} to {np.max(snr_median):.1f} dB, "
      f"median {np.median(snr_median):.1f} dB")
fig, (a0, a1) = plt.subplots(1, 2, figsize=(14, 4))
tw = (np.arange(width) - wlen) / fs * 1000
a0.plot(tw, stacked.T, color="0.7", lw=0.5)
a0.plot(tw, template, "r", lw=1.5)
a0.set_title(f"event_stacker: {stacked.shape[0]} beats (gray) and their median (red)")
a0.set_xlabel("time from the R-peak (ms)")
a0.set_ylabel("lead II (mV)")
a1.bar(np.arange(1, len(snr_median) + 1), snr_median)
a1.set_title("event_snr: SNR of each beat against the median template")
a1.set_xlabel("beat")
a1.set_ylabel("SNR (dB)")
a1.set_xlabel("inner beat")
for a in (a0, a1):
    a.grid(True)
plt.tight_layout()

# %% [markdown]
# What to look for in the second figure: (top) the ECG and the residual after cancellation over the inner beats;
# (bottom) a zoom on two beats. The residual is small; most of it is a level that changes from beat to beat: the
# template is subtracted window by window, so a baseline that differs between beats leaves a flat offset in each
# 801-sample window, with steps at the window ends. Short spikes remain at the QRS complexes whose shape or timing
# differs slightly from the template (here the last two inner beats).
# %%
zoom = (r[-3] / fs - 0.5, r[-2] / fs + 0.5)  # s: the last two inner beats
fig, ax = plt.subplots(2, 1, figsize=(14, 6))
for a in ax:
    a.plot(t, x, color="0.6", lw=0.8, label="ECG")
    a.plot(t, residual, "C3", lw=1, label="residual after event_canceller")
    for n in inner:
        a.axvspan(t[n - wlen], t[n + wlen], color="C0", alpha=0.06, lw=0)
    a.set_xlabel("time (s)")
    a.set_ylabel("lead II (mV)")
    a.grid(True)
ax[0].set_xlim(t[seg.start], t[seg.stop - 1])
ax[0].set_title("event_canceller: the median beat subtracted at every inner R-peak (shaded: the 801-sample windows)")
ax[0].legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), fontsize=8)
ax[1].set_xlim(*zoom)
ax[1].set_ylim(-0.25, 0.25)
ax[1].set_title("Zoom on two beats (amplitude zoomed too): baseline steps at the window ends, QRS spikes")
plt.tight_layout()
plt.show()
