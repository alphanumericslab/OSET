"""R-peak detection with peak_det_likelihood: single-lead, multilead and long records, against expert annotations and under noise.

`peak_det_likelihood` is the main R-peak detector of OSET. It does not threshold the ECG itself: it
builds evidence for the R peaks and lets several criteria vote on them.

1. **QRS enhancement.** A wavelet filter (maximal-overlap discrete wavelet transform, MODWT) keeps
   the detail levels of about 8 to 60 Hz, the band of the QRS complex, and rejects the baseline
   wander and most of the P and T waves. What it removes (the residual) is kept as a reference of
   the noise level.
2. **Power envelope.** The root mean square of the filtered leads, smoothed over 25 ms and 75 ms,
   gives one bump per beat.
3. **Candidates.** The envelope samples above a level set from its percentiles (and from those of
   the residual) that are also its maximum within +/- 0.2 s (`min_peak_distance`) are the R-peak
   *candidates*. A matched filter with the robust average beat of each lead then sharpens the
   envelope.
4. **Vote.** About ten criteria (low amplitude, low power, low correlation with the other beats,
   beat SNR, RR-interval regularity, beats that the QRS filter changed most, ...) each keep or
   reject every candidate. The unrefined candidates vote with weight 2, most criteria with
   weight 1. A candidate is kept when at least half of the total weight agrees
   (`CONSENSUS_WEIGHTS_THRESHOLD = 0.5`): these are the *consensus* R peaks, the recommended output.
5. **Likelihood.** The votes, smoothed by a 10 ms Gaussian, form `qrs_likelihood`, a signal between
   0 and 1: the fraction of the vote weight that agrees on a peak.
6. **Relocation.** The envelope peaks are moved to the closest ECG peak (one lead) or to the maximum
   of the multilead energy (several leads).

The thresholds are relative (percentiles and standard deviations), so the ECG may be in any
amplitude unit. `peak_det_likelihood_long_recs` runs the detector on 10 s segments padded with
1 s of the neighbouring samples, so that the thresholds follow the changes of a long record.
The algorithm is documented in the help of the function (it has no dedicated publication); its
evaluation on the MIT-BIH arrhythmia database, LUDB and the noise stress test database is in
`benchmarks/ecg-r-peak-detection/`.

Records (datasets/sample-data):

* `ecg_0006`: a 12-lead PTB-XL ECG (Wagner et al., 2020), 10 s at 500 Hz, in mV: the single-lead
  and multilead detections, the likelihood and the vote, the beats aligned on the R peaks; its lead
  aVF (QRS below 0.2 mV) shows a limit of single-lead detection.
* `ecg_0005`: a 2-lead Holter ECG of the QT database (Laguna et al., 1997), 15 min at 250 Hz, in
  mV, with the R peaks of 30 beats marked by an expert (`ann_r`): the long-record detection and the
  sensitivity (Se) and positive predictive value (PPV) within the 150 ms tolerance of the ANSI/AAMI
  EC57 standard, then the robustness to the real noises of the MIT-BIH noise stress test database
  (Moody et al., 1984) added at several signal-to-noise ratios (SNR), and the sensitivity to the
  main parameters.
* `ecg_0004` (128 Hz, T waves larger than the QRS), `ecg_0002` (noisy, low-amplitude, negative
  QRS) and `fetal_ecg_0001` (DaISy abdominal mixture of maternal and fetal ECGs, 250 Hz):
  strengths and limits.

What to look for: the rejected candidates and their likelihood below 0.5; the tight overlay of the
beats aligned on the detected peaks; the failure of the low-amplitude lead aVF alone, corrected by
the multilead detection; Se = PPV = 100 % on the annotated beats, with errors of a few ms; muscle
artifact as the hardest noise; the trade-off between Se and PPV set by the consensus threshold and
`min_peak_distance`.

This example merges the two legacy test scripts example_peak_det_likelihood (QT database, long
records) and test_peak_det_likelihood_ptbxl (custom parameters on PTB leads).

Python twin of matlab/examples/ecg/example_peak_det_likelihood.m: same text, parameters and printed
results (the sample indexes are 0-based here and 1-based in MATLAB; the printed times are equal).
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from _peak_examples import plot_scored_peaks, score_beats, se_ppv
from oset_examples import load_sample

from oset.ecg.peak_detection import peak_det_likelihood, peak_det_likelihood_long_recs
from oset.generic.noise import biosignal_noise_gen
from oset.generic.quantization import mround

# %% [markdown]
# ## A 12-lead ECG, one lead at a time
# Record ecg_0006 is stored as 16-bit ADC samples; the physical value in mV is
# (data - adc_zero) / adc_gain. The detector runs with its default parameters on lead II, the lead
# of the rhythm strip. `peak_indexes` are the candidates (before the vote) and
# `peak_indexes_consensus` the R peaks kept by the vote.
# %%
rec = load_sample("ecg_0006")
fs = rec["fs"]  # 500 Hz
ecg = (rec["data"] - rec["adc_zero"].reshape(-1, 1)) / rec["adc_gain"].reshape(-1, 1)  # mV
lead_names = rec["channel_names"]
t = np.arange(ecg.shape[1]) / fs  # s
lead = 1  # lead II (MATLAB lead 2)

_, cand, r_lead2, qrs_likelihood = peak_det_likelihood(ecg[lead], fs)
rejected = np.setdiff1d(cand, r_lead2)
rr = np.diff(r_lead2) / fs * 1000.0  # RR intervals (ms)
t_r_lead2 = t[r_lead2]
half = int(mround(0.05 * fs))  # +/- 50 ms around a candidate
lik_at_cand = np.array([np.max(qrs_likelihood[max(c - half, 0):c + half + 1]) for c in cand])
print(f"lead II: {len(cand)} candidates, {len(r_lead2)} R peaks kept, rejected at "
      + ", ".join(f"{v:.3f}" for v in t[rejected]) + " s")
print(f"RR intervals: median {np.median(rr):.0f} ms, range {np.min(rr):.0f} to {np.max(rr):.0f} ms; "
      f"heart rate {60000.0 / np.median(rr):.1f} bpm")
print("likelihood at the candidates: " + " ".join(f"{v:.2f}" for v in lik_at_cand))

# %% [markdown]
# **Figure 1. The detector at work on one lead.** Top: lead II with all the candidates (black
# crosses) and the R peaks kept by the vote (red circles). Middle: `qrs_likelihood`, the fraction
# of the vote weight that supports a peak, with the consensus threshold 0.5. Bottom: the RR
# intervals of the kept peaks. What to look for: the two rejected candidates reach a likelihood of
# only 0.47, every true beat is above 0.7; the RR series is regular (a missed or an extra beat would
# leave a jump in it).
# %%
fig, ax = plt.subplots(3, 1, figsize=(14, 10), sharex=True, gridspec_kw={"height_ratios": [3, 2, 1.5]})
ax[0].plot(t, ecg[lead], color="0.25", lw=0.8, label="lead II")
ax[0].plot(t[cand], ecg[lead, cand], "kx", ms=10, mew=1.8, label="candidates (before the vote)")
ax[0].plot(t[r_lead2], ecg[lead, r_lead2], "o", mfc="none", mec="tab:red", ms=11, mew=2,
           label="R peaks kept by the vote")
ax[0].set_ylabel("amplitude (mV)")
ax[0].set_title("ecg_0006 (PTB-XL), lead II: candidates and R peaks of peak_det_likelihood")
ax[0].legend(loc="upper right", ncol=3)
ax[1].plot(t, qrs_likelihood, color="tab:blue", lw=1.2, label="qrs_likelihood")
ax[1].axhline(0.5, color="tab:red", ls="--", lw=1.2, label="consensus threshold (0.5)")
ax[1].plot(t[cand], lik_at_cand, "kx", ms=9, mew=1.8, label="likelihood at the candidates")
ax[1].set_ylim(-0.05, 1.1)
ax[1].set_ylabel("likelihood (0 to 1)")
ax[1].legend(loc="lower right", ncol=3)
ax[2].plot(t[r_lead2[1:]], rr, "o-", color="tab:red")
ax[2].set_ylabel("RR interval (ms)")
ax[2].set_xlabel("time (s)")
ax[2].set_xlim(0, t[-1])
for a in ax:
    a.grid(True, alpha=0.4)
fig.tight_layout()

# %% [markdown]
# **Figure 2. The two rejected candidates, zoomed (2 s windows).** Top: lead II; bottom: the
# likelihood and the consensus threshold. What to look for: the first rejected candidate is the T
# wave of the beat at 3.0 s, made sharp by noise; the second is a step at the very end of the
# record, where the beat window is cut. Their envelope bumps passed the candidate level, but they
# do not look like the other beats, so the morphology, power and rhythm criteria voted against
# them.
# %%
fig, ax = plt.subplots(2, 2, figsize=(14, 6), sharex="col", gridspec_kw={"height_ratios": [2, 1]})
for col, c in enumerate(rejected):
    w = (t >= t[c] - 1.0) & (t <= t[c] + 1.0)
    r_w = r_lead2[np.abs(t[r_lead2] - t[c]) <= 1.0]
    a = ax[0, col]
    a.plot(t[w], ecg[lead, w], color="0.25", lw=1, label="lead II")
    a.plot(t[r_w], ecg[lead, r_w], "o", mfc="none", mec="tab:red", ms=11, mew=2, label="R peaks kept")
    a.plot(t[c], ecg[lead, c], "kx", ms=12, mew=2.2, label="rejected candidate")
    a.set_ylabel("lead II (mV)")
    a.set_title(f"Rejected candidate at {t[c]:.2f} s (likelihood {lik_at_cand[cand == c][0]:.2f})")
    a.legend(loc="upper left")
    a = ax[1, col]
    a.plot(t[w], qrs_likelihood[w], color="tab:blue", lw=1.2, label="qrs_likelihood")
    a.axhline(0.5, color="tab:red", ls="--", lw=1.2, label="threshold 0.5")
    a.plot(t[c], lik_at_cand[cand == c][0], "kx", ms=10, mew=2)
    a.set_ylim(-0.05, 1.1)
    a.set_ylabel("likelihood")
    a.set_xlabel("time (s)")
    a.legend(loc="upper left", ncol=2)
for a in ax.ravel():
    a.grid(True, alpha=0.4)
fig.tight_layout()

# %% [markdown]
# ## Beats aligned on the detected R peaks
# A good R-peak detector puts every beat at the same fiducial point: the beats cut around the peaks
# (from 250 ms before to 450 ms after) must then overlay.
#
# **Figure 3. The beats of leads II and V2 aligned on the R peaks of lead II.** Thin lines: the
# beats; thick line: their median. What to look for: the QRS complexes overlay within a few
# milliseconds (no jitter of the fiducial point), so the peaks can serve directly for beat averaging
# and heart-rate variability. A beat too close to the ends of the record for a full window is left
# out.
# %%
pre, post = int(mround(0.25 * fs)), int(mround(0.45 * fs))  # samples before and after the R peak
tb = np.arange(-pre, post + 1) / fs * 1000.0  # ms
inside = r_lead2[(r_lead2 - pre >= 0) & (r_lead2 + post < ecg.shape[1])]
fig, ax = plt.subplots(1, 2, figsize=(14, 4.5))
for a, k in zip(ax, (1, 7)):  # leads II and V2 (MATLAB 2 and 8)
    beats = np.array([ecg[k, r - pre:r + post + 1] for r in inside])
    a.plot(tb, beats.T, color="tab:gray", lw=0.8, alpha=0.7)
    a.plot(tb, np.median(beats, axis=0), color="tab:red", lw=2.2, label=f"median of {len(inside)} beats")
    a.axvline(0, color="k", ls=":", lw=1, label="detected R peak")
    a.set_xlabel("time from the R peak (ms)")
    a.set_ylabel(f"lead {lead_names[k]} (mV)")
    a.set_title(f"ecg_0006, lead {lead_names[k]}: beats aligned on the R peaks of lead II")
    a.legend(loc="upper right")
    a.grid(True, alpha=0.4)
fig.tight_layout()

# %% [markdown]
# ## Every lead alone, and all leads together
# Each lead sees the heart from another angle: on some leads the QRS is large, on others it is
# small, biphasic or smaller than the T wave. With a 12 x N input, the detector uses the energy of
# all the leads (`MULTILEAD_MODE = 'ENV'`, the default), and the R time of a beat is the maximum of
# the multilead energy, one fiducial point for all the leads.
# %%
n_cand, n_kept = [], []
for k in range(ecg.shape[0]):
    _, c_k, r_k, _ = peak_det_likelihood(ecg[k], fs)
    n_cand.append(len(c_k))
    n_kept.append(len(r_k))
    print(f"lead {lead_names[k]:>3s}: {len(c_k):2d} candidates, {len(r_k):2d} R peaks, "
          f"peak-to-peak amplitude {np.ptp(ecg[k]):.2f} mV")
_, cand_multi, r_multi, _ = peak_det_likelihood(ecg, fs)
t_r_multi = t[r_multi]
print(f"12 leads together: {len(cand_multi)} candidates, {len(r_multi)} R peaks")
_, _, r_avf, _ = peak_det_likelihood(ecg[5], fs)  # lead aVF alone (MATLAB lead 6)

# %% [markdown]
# **Figure 4. Single-lead and multilead detection.** Left: the number of peaks found on each lead
# alone, against the 12-lead detection. Right: lead aVF, whose QRS (about 0.15 mV) is no larger
# than its T wave and its noise: detected alone it gives false peaks (red crosses), while the 12-lead
# detection (green circles) finds one peak per beat. What to look for: on a multilead record, detect
# on all the leads together; a single low-amplitude lead is the main failure mode of a single-lead
# detector.
# %%
fig, ax = plt.subplots(1, 2, figsize=(14, 4.8), gridspec_kw={"width_ratios": [1, 2]})
pos = np.arange(len(lead_names))
ax[0].bar(pos - 0.2, n_cand, 0.4, color="0.6", label="candidates")
ax[0].bar(pos + 0.2, n_kept, 0.4, color="tab:red", label="R peaks kept")
ax[0].axhline(len(r_multi), color="tab:green", ls="--", lw=1.5, label=f"12-lead detection ({len(r_multi)})")
ax[0].set_xticks(pos)
ax[0].set_xticklabels(lead_names)
ax[0].set_yticks(np.arange(0, 25, 5))
ax[0].set_ylim(0, 24)
ax[0].set_xlabel("lead")
ax[0].set_ylabel("number of peaks")
ax[0].set_title("ecg_0006: each lead detected alone")
ax[0].legend(loc="upper left")
ax[0].grid(True, axis="y", alpha=0.4)
ax[1].plot(t, ecg[5], color="0.25", lw=0.8, label="lead aVF")
ax[1].plot(t[r_avf], ecg[5, r_avf], "x", color="tab:red", ms=10, mew=2, label=f"aVF alone ({len(r_avf)} peaks)")
ax[1].plot(t[r_multi], ecg[5, r_multi], "o", mfc="none", mec="tab:green", ms=11, mew=2,
           label=f"12 leads together ({len(r_multi)} peaks)")
ax[1].set_xlabel("time (s)")
ax[1].set_ylabel("lead aVF (mV)")
ax[1].set_xlim(0, t[-1])
ax[1].set_ylim(np.min(ecg[5]) - 0.02, np.max(ecg[5]) + 0.08)  # room for the legend
ax[1].set_title("Low-amplitude lead aVF: alone and with the 11 other leads")
ax[1].legend(loc="upper right", ncol=3)
ax[1].grid(True, alpha=0.4)
fig.tight_layout()

# %% [markdown]
# **Figure 5. The multilead R peaks on four leads (first 5 s).** The dotted lines are the R times
# of the 12-lead detection. What to look for: one R time per beat, common to all the leads,
# whatever the polarity of the QRS. Since it is the maximum of the multilead energy, it can differ by
# a few milliseconds from the peak of a single lead; for the R peaks of one lead, pass that lead
# alone.
# %%
show = [0, 5, 6, 7]  # leads I, aVF, V1, V2 (MATLAB 1, 6, 7, 8)
w5 = t <= 5.0
r_m5 = r_multi[t_r_multi <= 5.0]
fig, ax = plt.subplots(len(show), 1, figsize=(14, 9.5), sharex=True)
for a, k in zip(ax, show):
    a.plot(t[w5], ecg[k, w5], color="0.25", lw=0.9)
    for v in t[r_m5]:
        a.axvline(v, color="tab:green", ls=":", lw=1.2)
    a.plot(t[r_m5], ecg[k, r_m5], "o", mfc="none", mec="tab:green", ms=9, mew=1.8)
    a.set_ylabel(f"{lead_names[k]} (mV)")
    a.grid(True, alpha=0.4)
ax[0].set_title("ecg_0006: R peaks of the 12-lead detection (dotted lines) on leads I, aVF, V1 and V2")
ax[-1].set_xlabel("time (s)")
ax[-1].set_xlim(0, 5)
fig.tight_layout()

# %% [markdown]
# ## A 15-min Holter record, against the expert annotations
# Record ecg_0005 is 15 min long, so `peak_det_likelihood_long_recs` processes it in 10 s segments,
# each padded with 1 s of the neighbouring samples (no edge effects at the segment boundaries).
# An expert marked the R peaks of 30 consecutive beats (601.4 to 622.5 s). A detection matches an
# annotated beat when it is within 150 ms of it (ANSI/AAMI EC57); the detections between the first
# and the last annotated beat (plus the tolerance) that match no beat are false detections.
# %%
rec5 = load_sample("ecg_0005")
fs5 = rec5["fs"]  # 250 Hz
ecg5 = rec5["data"]  # mV
t5 = np.arange(ecg5.shape[1]) / fs5
ref = rec5["ann_r"].ravel().astype(int) - 1  # expert R peaks (1-based in the file)
tol = int(mround(0.150 * fs5))  # 150 ms (AAMI EC57), in samples
seg_len, pad_len = 10.0, 1.0  # s
r5 = []
scores_ref = np.zeros((2, 4))  # per lead: Se (%), PPV (%), mean and SD of the error (ms)
for ch in range(2):
    _, _, r_ch, _ = peak_det_likelihood_long_recs(ecg5[ch], fs5, seg_len, pad_len)
    r5.append(r_ch)
    matched, false, missed, err = score_beats(r_ch, ref, tol)
    se, ppv = se_ppv(r_ch, ref, tol)
    err_ms = err / fs5 * 1000.0
    scores_ref[ch] = [se, ppv, np.mean(err_ms), np.std(err_ms)]
    print(f"ecg_0005 lead {ch + 1}: {len(r_ch)} beats in 15 min, median HR "
          f"{60.0 * fs5 / np.median(np.diff(r_ch)):.1f} bpm; annotated beats: {len(matched)} matched, "
          f"{len(missed)} missed, {len(false)} false: Se {se:.1f} %, PPV {ppv:.1f} %, "
          f"error {np.mean(err_ms):+.1f} +/- {np.std(err_ms):.1f} ms")
_, _, r5_both, _ = peak_det_likelihood_long_recs(ecg5, fs5, seg_len, pad_len)  # both leads together
print(f"ecg_0005 both leads together: {len(r5_both)} beats in 15 min")

# %% [markdown]
# **Figure 6. The heart rate over the 15 min, from each lead.** The shaded band is the span of the
# expert annotations. What to look for: the two leads, detected independently, give the same
# heart-rate series almost everywhere; a few isolated spikes (a short RR interval followed by a long
# one) mark an extra detection or an irregular beat, at about 0.5, 3 and 7.9 min. Figure 7 zooms on
# them.
# %%
fig, ax = plt.subplots(figsize=(14, 4))
ax.axvspan(t5[ref[0]] / 60, t5[ref[-1]] / 60, color="tab:green", alpha=0.25, label="annotated beats")
for ch, col in zip(range(2), ("tab:blue", "tab:red")):
    ax.plot(t5[r5[ch][1:]] / 60, 60.0 * fs5 / np.diff(r5[ch]), ".-", color=col, ms=3, lw=0.6,
            label=f"lead {ch + 1}")
ax.set_xlabel("time (min)")
ax.set_ylabel("heart rate (bpm)")
ax.set_xlim(0, t5[-1] / 60)
ax.set_title("ecg_0005 (QT database, 15 min): heart rate from the R peaks of peak_det_likelihood_long_recs")
ax.legend(loc="upper right", ncol=3)
ax.grid(True, alpha=0.4)
fig.tight_layout()

# %% [markdown]
# **Figure 7. Where the leads disagree: the three spikes of Figure 6 (4 s windows).** Each panel
# shows both leads (lead 2 shifted down by 1 mV), the detections of each lead alone (circles) and of
# the two leads together (dotted lines). What to look for: at 29 s a wide deflection appears in both
# leads (an ectopic beat or an artifact; no annotation says which): lead 1 and the two-lead
# detection place a beat on it, lead 2 places one 0.25 s later; at 182 s a short spike of lead 2 is
# taken for a beat by lead 2 alone and rejected by the two-lead detection; at 473 s a large
# baseline excursion of lead 2 (electrode motion) gives an extra beat, which the two-lead detection
# keeps, since the artifact dominates the energy of both leads. These are the limits to keep in mind
# on Holter records: inspect the RR series and the signal around its outliers.
# %%
events = [29.5, 182.3, 473.3]  # s, centres of the three spikes of Figure 6
fig, ax = plt.subplots(1, len(events), figsize=(15, 5), sharey=True)
for a, tc in zip(ax, events):
    w = (t5 >= tc - 2.0) & (t5 <= tc + 2.0)
    for ch, col, off in zip(range(2), ("tab:blue", "tab:red"), (0.0, -1.0)):
        a.plot(t5[w], ecg5[ch, w] + off, color=col, lw=0.9, label=f"lead {ch + 1}")
        d = r5[ch][w[r5[ch]]]
        a.plot(t5[d], ecg5[ch, d] + off, "o", mfc="none", mec=col, ms=10, mew=2, label=f"lead {ch + 1} alone")
    for k, v in enumerate(t5[r5_both[w[r5_both]]]):
        a.axvline(v, color="k", ls=":", lw=1.2, label="both leads together" if k == 0 else None)
    a.set_xlim(tc - 2.0, tc + 2.0)
    a.set_xlabel("time (s)")
    a.set_title(f"around {tc:.1f} s")
    a.grid(True, alpha=0.4)
ax[0].set_ylabel("amplitude (mV; lead 2 shifted by -1 mV)")
ax[0].legend(loc="lower left", fontsize=8)
fig.tight_layout()

# %% [markdown]
# **Figure 8. The detections against the expert annotations.** Top two panels: 8 s of each lead,
# with the expert R peaks (green bars) and the detections (red circles). Bottom: the timing error of
# every annotated beat (detection minus annotation). What to look for: all 30 beats are found with no
# false detection, and the errors stay within 20 ms, far inside the 150 ms tolerance; the expert
# gave one R time per beat for both leads, so the small constant offset of lead 1 is the delay
# between the peaks of the two leads.
# %%
w = (t5 >= 605.0) & (t5 <= 613.0)
fig, ax = plt.subplots(3, 1, figsize=(14, 9), gridspec_kw={"height_ratios": [2, 2, 1.6]})
for ch in range(2):
    a = ax[ch]
    a.plot(t5[w], ecg5[ch, w], color="0.25", lw=0.9, label=f"lead {ch + 1}")
    rw = ref[w[ref]]
    a.vlines(t5[rw], np.min(ecg5[ch, w]), np.max(ecg5[ch, w]), color="tab:green", lw=3, alpha=0.4,
             label="expert R peaks")
    dw = r5[ch][w[r5[ch]]]
    a.plot(t5[dw], ecg5[ch, dw], "o", mfc="none", mec="tab:red", ms=10, mew=2, label="detected")
    a.set_ylabel(f"lead {ch + 1} (mV)")
    a.set_xlim(605, 613)
    a.legend(loc="upper right", ncol=3)
    a.grid(True, alpha=0.4)
ax[0].set_title("ecg_0005: detected R peaks and expert annotations (8 s of the 21 s annotated span)")
ax[1].set_xlabel("time (s)")
for ch, col, mk in zip(range(2), ("tab:blue", "tab:red"), ("o", "s")):
    err = score_beats(r5[ch], ref, tol)[3]
    ax[2].plot(np.arange(1, len(err) + 1), err / fs5 * 1000.0, mk + "-", color=col, label=f"lead {ch + 1}")
ax[2].axhline(0, color="k", lw=0.8)
ax[2].set_xlabel("annotated beat")
ax[2].set_ylabel("error (ms)")
ax[2].set_ylim(-30, 30)
ax[2].set_title("Timing error of each annotated beat (detection minus annotation; the tolerance is 150 ms)")
ax[2].legend(loc="upper right", ncol=2)
ax[2].grid(True, alpha=0.4)
fig.tight_layout()

# %% [markdown]
# ## Robustness to noise
# Real noise recordings of the MIT-BIH noise stress test database are added to a 30 s window of lead
# 1 that contains the 30 annotated beats: baseline wander (BW), muscle artifact (MA) and electrode
# motion (EM), cut from the start of the noise records and scaled by `biosignal_noise_gen` (they are
# deterministic, so both languages add the same noise), and a 50 Hz mains sinusoid (60 Hz mains is
# also inside the 8-60 Hz QRS band of the detector). The SNR is the ratio of the power of the ECG
# window (its mean removed) to the noise power, from 12 dB (mild noise) to -6 dB (the noise power four
# times that of the ECG). The detections are scored as above.
# %%
n0, n_len = int(mround(597.0 * fs5)), int(mround(30.0 * fs5))  # 597 to 627 s
x5 = ecg5[0, n0:n0 + n_len]
ref_w = ref - n0  # annotations, in samples of the window
tw = t5[n0:n0 + n_len]
sig_power = np.mean((x5 - np.mean(x5)) ** 2)  # mV^2
snrs = np.array([12.0, 6.0, 0.0, -6.0])  # dB
noise_names = ["baseline wander", "muscle artifact", "electrode motion", "mains (50 Hz)"]
f_mains = 50.0  # Hz


def make_noise(kind, snr):
    """Noise of one of the four kinds (0: BW, 1: MA, 2: EM, 3: mains) at the given SNR (dB), in mV."""
    if kind == 3:
        return np.sqrt(2.0 * sig_power / 10 ** (snr / 10)) * np.sin(2 * np.pi * f_mains * np.arange(n_len) / fs5)
    mode = (4, 2, 3)[kind]  # biosignal_noise_gen modes: 4 BW, 2 MA, 3 EM
    return biosignal_noise_gen(mode, sig_power, snr, n_len, fs5)


scores_noise = np.zeros((len(noise_names), len(snrs), 2))  # Se and PPV (%)
r_noisy = {}
for kind, name in enumerate(noise_names):
    for j, snr in enumerate(snrs):
        _, _, r_n, _ = peak_det_likelihood(x5 + make_noise(kind, snr), fs5)
        r_noisy[kind, j] = r_n
        scores_noise[kind, j] = se_ppv(r_n, ref_w, tol)
    print(f"{name:>16s}: " + " | ".join(
        f"{snr:+3.0f} dB Se {scores_noise[kind, j, 0]:5.1f} PPV {scores_noise[kind, j, 1]:5.1f}"
        for j, snr in enumerate(snrs)))

# %% [markdown]
# **Figure 9. Detections at 0 dB SNR (noise as strong as the ECG), 10 s of each noisy signal.**
# Green circles: detections matched to an expert beat; red crosses: false detections; orange
# triangles: missed beats. What to look for: the wavelet filter removes the baseline wander almost
# entirely; the electrode motion and the mains leave the beats clearly detected; the muscle
# artifact, broadband and inside the QRS band, is the noise that causes false detections.
# %%
j0 = int(np.flatnonzero(snrs == 0.0)[0])
w10 = (tw >= 605.0) & (tw <= 615.0)
fig, ax = plt.subplots(4, 1, figsize=(14, 11), sharex=True)
for kind, a in enumerate(ax):
    xn = x5 + make_noise(kind, 0.0)
    plot_scored_peaks(a, tw, xn, r_noisy[kind, j0], ref_w, tol)
    a.set_ylabel("lead 1 (mV)")
    a.set_title(f"{noise_names[kind]}, 0 dB: Se {scores_noise[kind, j0, 0]:.1f} %, "
                f"PPV {scores_noise[kind, j0, 1]:.1f} % (30 annotated beats)")
    lo, hi = np.min(xn[w10]), np.max(xn[w10])
    a.set_ylim(lo - 0.05 * (hi - lo), hi + 0.3 * (hi - lo))
    a.grid(True, alpha=0.4)
ax[0].legend(loc="upper right", ncol=4)
ax[-1].set_xlabel("time (s)")
ax[-1].set_xlim(605, 615)
fig.tight_layout()

# %% [markdown]
# **Figure 10. Se and PPV against the SNR, for each noise.** What to look for: down to 0 dB, Se stays
# at 100 % for every noise and only the muscle artifact lowers the PPV; at -6 dB the muscle artifact
# hides about half of the beats. These are 30 beats of one record: they show the trend, not a
# performance figure (for that, see the noise stress test benchmark,
# benchmarks/ecg-r-peak-detection/nstdb).
# %%
fig, ax = plt.subplots(1, 2, figsize=(14, 4.5))
markers = ["o", "s", "^", "d"]
for m, (a, lab) in enumerate(zip(ax, ("sensitivity Se (%)", "positive predictive value PPV (%)"))):
    for kind, name in enumerate(noise_names):
        a.plot(snrs, scores_noise[kind, :, m], markers[kind] + "-", ms=8, lw=1.6, label=name)
    a.set_xlabel("SNR (dB)")
    a.set_ylabel(lab)
    a.set_xticks(snrs)
    a.set_xlim(13, -7)  # from mild to strong noise
    a.set_ylim(0, 105)
    a.grid(True, alpha=0.4)
ax[0].set_title("Sensitivity against noise (lead 1 of ecg_0005)")
ax[1].set_title("Positive predictive value against noise")
ax[1].legend(loc="lower left")
fig.tight_layout()

# %% [markdown]
# ## Sensitivity to the main parameters
# The parameters are passed in a structure (a dict in Python); missing fields keep their defaults,
# as in the legacy test_peak_det_likelihood_ptbxl, which tuned `min_peak_distance` and the
# percentiles `p_residual_th` and `p_signal_th` for a database. The settings below are run on the
# hardest case above, lead 1 with muscle artifact at 0 dB, where the defaults give a few false
# detections:
#
# * `REFINE_PEAKS = false`: the candidates without the vote, to see what the vote adds;
# * `CONSENSUS_WEIGHTS_THRESHOLD` 0.3 or 0.7 (default 0.5): the weight fraction needed to keep a
#   candidate; a higher value removes doubtful peaks, at the risk of removing true ones;
# * `min_peak_distance` 0.1 or 0.4 s (default 0.2 s): a candidate must be the envelope maximum
#   within +/- this time; too short accepts noise peaks between the beats, too long drops beats
#   (here the RR interval is about 0.72 s);
# * `filter_type` 'BANDPASS_FILTER' (8-40 Hz) or 'MDMN' (median and moving-average baseline) instead
#   of the wavelet filter;
# * `p_residual_th = 95`, `p_signal_th = 90` with `min_peak_distance = 0.3` s: the custom setting
#   of the legacy PTB script.
# %%
xn_ma = x5 + make_noise(1, 0.0)
settings = [("defaults", {}),
            ("REFINE_PEAKS = false", {"REFINE_PEAKS": False}),
            ("CONSENSUS_WEIGHTS_THRESHOLD = 0.3", {"CONSENSUS_WEIGHTS_THRESHOLD": 0.3}),
            ("CONSENSUS_WEIGHTS_THRESHOLD = 0.7", {"CONSENSUS_WEIGHTS_THRESHOLD": 0.7}),
            ("min_peak_distance = 0.1 s", {"min_peak_distance": 0.1}),
            ("min_peak_distance = 0.4 s", {"min_peak_distance": 0.4}),
            ("filter_type = BANDPASS_FILTER", {"filter_type": "BANDPASS_FILTER"}),
            ("filter_type = MDMN", {"filter_type": "MDMN"}),
            ("legacy PTB setting", {"min_peak_distance": 0.3, "p_residual_th": 95.0, "p_signal_th": 90.0})]
scores_params = np.zeros((len(settings), 3))  # Se (%), PPV (%), number of peaks in the window
for k, (label, params) in enumerate(settings):
    _, _, r_p, _ = peak_det_likelihood(xn_ma, fs5, params)
    se, ppv = se_ppv(r_p, ref_w, tol)
    scores_params[k] = [se, ppv, len(r_p)]
    print(f"{label:>33s}: {len(r_p):2d} peaks, Se {se:5.1f} %, PPV {ppv:5.1f} %")

# %% [markdown]
# **Figure 11. Se and PPV of each setting (muscle artifact, 0 dB).** What to look for: the vote
# raises the PPV of the raw candidates without losing a beat; the consensus threshold trades PPV
# against Se; a `min_peak_distance` that is too short lets the noise in, one that is too long loses
# beats. One noisy record cannot rank the settings; the defaults are those evaluated in the
# benchmarks.
# %%
fig, ax = plt.subplots(figsize=(14, 5.5))
pos = np.arange(len(settings))
ax.barh(pos - 0.2, scores_params[:, 0], 0.4, color="tab:blue", label="Se (%)")
ax.barh(pos + 0.2, scores_params[:, 1], 0.4, color="tab:orange", label="PPV (%)")
for k in range(len(settings)):
    ax.text(scores_params[k, 0] + 0.5, k - 0.2, f"{scores_params[k, 0]:.1f}", va="center", fontsize=9)
    ax.text(scores_params[k, 1] + 0.5, k + 0.2, f"{scores_params[k, 1]:.1f}", va="center", fontsize=9)
ax.set_yticks(pos)
ax.set_yticklabels([s[0] for s in settings])
ax.set_ylim(len(settings) - 0.5, -0.5)  # first setting on top
ax.set_xlim(50, 108)
ax.set_xlabel("Se and PPV (%)")
ax.set_title("Parameter sensitivity of peak_det_likelihood: lead 1 of ecg_0005 with muscle artifact at 0 dB")
ax.legend(loc="lower right")
ax.grid(True, axis="x", alpha=0.4)
fig.tight_layout()

# %% [markdown]
# ## Strengths and limits on other records
# Three more records, with the default parameters, shown on 5 s windows: ecg_0004 at 128 Hz (a low
# sampling rate) with T waves larger than the QRS; ecg_0002, a noisy ECG with small negative QRS
# complexes; and fetal_ecg_0001 (DaISy, 250 Hz), an abdominal recording of a pregnant woman, where
# the fetal beats (small and fast) ride on the maternal ECG. The amplitude units of these three
# records are not documented.
# %%
others = [("ecg_0004", 1, 0.0, "ecg_0004, lead 2 (128 Hz): T waves larger than the QRS"),
          ("ecg_0002", 0, 5.0, "ecg_0002: noisy ECG, low-amplitude negative QRS"),
          ("fetal_ecg_0001", 0, 0.0, "fetal_ecg_0001, channel 1: abdominal maternal-fetal mixture (DaISy)")]
det_others = []
for name, ch, t0, title in others:
    r_o = load_sample(name)
    _, c_o, k_o, _ = peak_det_likelihood(r_o["data"][ch], r_o["fs"])
    det_others.append((r_o["data"][ch], r_o["fs"], c_o, k_o))
    print(f"{name} channel {ch + 1}: {len(c_o)} candidates, {len(k_o)} R peaks, median HR "
          f"{60.0 * r_o['fs'] / np.median(np.diff(k_o)):.1f} bpm")

# %% [markdown]
# **Figure 12. Strengths and limits.** Top: the T waves, larger than the QRS complexes, are not
# taken for beats (the QRS band of the filter rejects them), even at 128 Hz. Middle: the small
# negative QRS complexes are found in the noise, and the candidates on noise are rejected by the
# vote. Bottom: on the abdominal mixture the detector finds the maternal beats, the dominant QRS;
# the candidates on fetal beats (crosses without circles) are voted out. It follows one rhythm, so
# the fetal R peaks require the maternal ECG to be removed first (see the fetal-ecg examples).
# %%
fig, ax = plt.subplots(len(others), 1, figsize=(14, 9.5))
for a, (name, ch, t0, title), (x_o, fs_o, c_o, k_o) in zip(ax, others, det_others):
    t_o = np.arange(len(x_o)) / fs_o
    w_o = (t_o >= t0) & (t_o <= t0 + 5.0)
    c_w, k_w = c_o[w_o[c_o]], k_o[w_o[k_o]]
    a.plot(t_o[w_o], x_o[w_o], color="0.25", lw=0.9, label="ECG")
    a.plot(t_o[c_w], x_o[c_w], "kx", ms=10, mew=1.8, label="candidates")
    a.plot(t_o[k_w], x_o[k_w], "o", mfc="none", mec="tab:red", ms=11, mew=2, label="R peaks kept")
    a.set_xlim(t0, t0 + 5.0)
    lo, hi = np.min(x_o[w_o]), np.max(x_o[w_o])
    a.set_ylim(lo - 0.1 * (hi - lo), hi + 0.3 * (hi - lo))  # room for the legend
    a.set_ylabel("amplitude (a.u.)")
    a.set_title(title)
    a.legend(loc="upper right", ncol=3)
    a.grid(True, alpha=0.4)
ax[-1].set_xlabel("time (s)")
fig.tight_layout()
plt.show()

# %% [markdown]
# ## Things to try
#
# * Run the noise section on lead 2 of ecg_0005, or on both leads together (a 2 x N input).
# * Set `MULTILEAD_MODE` to 'EIG' (the first principal component of the leads) on ecg_0006.
# * Set `PLOT_DIAGNOSTIC` to true on a few seconds of signal to see every refinement step.
# * Detect on the whole 15 min of ecg_0005 with one call of `peak_det_likelihood` and compare with
#   the segment-wise detection.
