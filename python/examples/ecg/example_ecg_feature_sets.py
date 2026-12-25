"""ECG feature sets of one lead: intervals, amplitudes and areas, HRV, SNR, SVD, Hjorth and mean beats.

OSET computes ECG features in groups, each returning a feature vector and a description (names and units):

* from the fiducial points of every beat (P, QRS and T onsets, peaks and offsets): the time intervals (PR,
  QRS, QT, ... in ms), the amplitude-to-interval ratios, the wave areas and amplitudes, and the mean and
  median amplitude at each fiducial point;
* from the R peaks only: the heart rate variability (HRV) and heart rate fragmentation, the beat-to-beat
  signal-to-noise ratio (SNR) against the mean beat, and the singular values of the matrix of beats (SVD,
  how much the beats differ from one shape);
* from the signal only: the Hjorth parameters (activity, mobility, complexity);
* the mean beat of each lead, in time (a window around the R peak) and in cardiac phase (each RR interval
  warped to the same number of bins).

The record is ecg_0005, a QT Database Holter ECG (2 leads, 250 Hz, mV) with 30 beats annotated by hand
(1-based sample indexes): the segment that holds them is used, with its manual fiducial points. The leads
are preprocessed first (mains notch, band-pass, median and moving-average baseline removal).

What to look for: a PR interval near 150 ms and a QT interval near 435 ms, with narrow beat-to-beat
distributions; an SNR that compares the beats with their mean; a first singular value that dominates the others
(the beats share one shape); and, at this almost constant heart rate, time-domain and phase-domain mean beats
that coincide. Try the second lead, or the robust mean beat instead of the mean.

References: P. Laguna, R. G. Mark, A. Goldberger and G. B. Moody, "A database for evaluation of algorithms for
measurement of QT and other waveform intervals in the ECG," Computers in Cardiology 1997, 673-676,
doi:10.1109/CIC.1997.648140 (the record). Task Force of the ESC and NASPE, "Heart rate variability: standards of
measurement, physiological interpretation and clinical use," Circulation, 93(5):1043-1065, 1996,
doi:10.1161/01.CIR.93.5.1043. M. D. Costa, R. B. Davis and A. L. Goldberger, "Heart rate fragmentation: a new
approach to the analysis of cardiac interbeat interval dynamics," Front. Physiol., 8:255, 2017,
doi:10.3389/fphys.2017.00255. B. Hjorth, "EEG analysis based on time domain properties," Electroencephalogr.
Clin. Neurophysiol., 29(3):306-310, 1970, doi:10.1016/0013-4694(70)90143-4. R. Sameni, C. Jutten and M. B.
Shamsollahi, "Multichannel electrocardiogram decomposition using periodic component analysis," IEEE Trans.
Biomed. Eng., 55(8):1935-1940, 2008, doi:10.1109/TBME.2008.919714 (the cardiac phase domain).

Python twin of matlab/examples/ecg/example_ecg_feature_sets.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset.ecg.features import (
    ecg_amp_to_int_ratio_features,
    ecg_area_amp_features,
    ecg_features_phase_domain,
    ecg_features_time_domain,
    ecg_fiducials_avg_amp,
    ecg_hjorth_features,
    ecg_hrv_features,
    ecg_snr_features,
    ecg_svd_features,
    ecg_time_intervals_features,
    preprocess_ecg_leads_for_leadwise_features,
)
from oset.ecg.peak_detection import peak_det_likelihood


def show(name, vec, info, n=6):
    """The number of features and the first n with their names and units."""
    vec = np.ravel(vec)
    units = list(info.get("units", [""] * len(vec)))
    print(f"--- {name}: {len(vec)} features")
    for k in range(min(n, len(vec))):
        print(f"    {info['names'][k]!s:30s} {vec[k]:12.4g} {units[k] if k < len(units) else ''}")


# %% [markdown]
# ## Data, fiducial points and preprocessing
# The segment from 1 s before the first annotated P onset to 1 s after the last T offset. The fiducial points
# are moved into the segment (0-based in Python, 1-based in MATLAB). The preprocessing removes the 50 Hz
# mains (notch, quality factor 30), keeps 0.5 to 40 Hz (the ECG band) and removes the baseline by median and
# moving-average windows of 0.2 and 0.3 s (shorter than a beat, longer than a QRS). The record is in mV; the
# amplitude features expect uV, so lead 1 is multiplied by 1000 for them.
#
# What to look for in the figure: the manual points that the fiducial-point features read (the P, R and T
# peaks, and the QRS onsets and T offsets that bound the QT interval) on the first 5 s of the preprocessed
# lead 1. The manual R marks are not on the largest sample: they sit about 12 ms (3 samples, printed) later,
# on the falling edge of the R wave. The features use the points as given.
# %%
rec = load_sample("ecg_0005")
fs = rec["fs"]  # Hz
keys = {"Pon": "ann_p_on", "P": "ann_p", "Poff": "ann_p_off", "QRSon": "ann_qrs_on", "R": "ann_r",
        "QRSoff": "ann_qrs_off", "Ton": "ann_t_on", "T": "ann_t", "Toff": "ann_t_off"}
margin = int(fs)  # samples: 1 s before the first and after the last annotated beat
n0 = int(rec["ann_p_on"].min()) - margin
n1 = int(rec["ann_t_off"].max()) + margin
data = rec["data"][:, n0:n1]  # mV
position = {k: rec[v].ravel() - 1 - n0 for k, v in keys.items()}  # 0-based, in the segment
f_notch, q_notch, f_low, f_high, med_s, mean_s = 50.0, 30.0, 0.5, 40.0, 0.2, 0.3  # Hz, -, Hz, Hz, s, s
xx = preprocess_ecg_leads_for_leadwise_features(data, fs, f_notch, q_notch, f_low, f_high, med_s, mean_s)  # mV
x_uv = 1000.0 * xx[0]  # lead 1, uV
print(f"segment of {data.shape[1] / fs:.1f} s, {len(position['R'])} annotated beats")
w_r = round(0.05 * fs)  # samples: +-50 ms search for the largest sample around each manual R mark
r_man = position["R"].astype(int)
lag = np.array([r - (r - w_r + np.argmax(xx[0, r - w_r:r + w_r + 1])) for r in r_man]) * 1000 / fs  # ms
print(f"manual R mark after the largest sample: median {np.median(lag):.0f} ms (range {lag.min():.0f} to "
      f"{lag.max():.0f} ms)")
t_view = 5.0  # s shown: about seven beats
t = np.arange(xx.shape[1]) / fs  # s
plt.figure(figsize=(14, 4))
plt.plot(t, xx[0], "k", lw=0.8, label="lead 1 (preprocessed)")
for k, m, label in (("P", "g^", "P peak"), ("R", "rv", "R peak (manual)"), ("T", "b^", "T peak"),
                    ("QRSon", "m|", "QRS onset"), ("Toff", "c|", "T offset")):
    i = position[k].astype(int)
    plt.plot(t[i], xx[0, i], m, ms=8, mew=2, label=label)
plt.xlim(0, t_view)
plt.xlabel("time (s)")
plt.ylabel("amplitude (mV)")
plt.title("The manual fiducial points, input of the interval, amplitude and area features "
          "(R marks on the falling edge)")
plt.grid(True, alpha=0.3)
plt.legend(fontsize=8, loc="upper left", bbox_to_anchor=(1.01, 1.0))
plt.tight_layout()

# %% [markdown]
# Caption: the P, R and T marks and the QRS onset and T offset of each annotated beat; the first beat of the
# segment is before the first annotated P onset and has no marks.
#
# ## Features of the fiducial points
# Intervals (ms), amplitude-to-interval ratios, areas and amplitudes, and the mean and median amplitude (uV)
# at each fiducial point.
# %%
show("ecg_time_intervals_features", *ecg_time_intervals_features(position, fs))
show("ecg_amp_to_int_ratio_features", *ecg_amp_to_int_ratio_features(x_uv, position, fs))
show("ecg_area_amp_features", *ecg_area_amp_features(x_uv, position, fs))
mean_amp, median_amp = ecg_fiducials_avg_amp(x_uv, position, len(x_uv))
print("mean amplitude at the points (uV):", " ".join(f"{k} {float(v):.1f}" for k, v in mean_amp.items()))
print("median amplitude at the points (uV):", " ".join(f"{k} {float(v):.1f}" for k, v in median_amp.items()))

# %% [markdown]
# The amplitude features read the signal at the manual points: the R amplitude (343 uV on average) is
# below the largest sample of the R wave, since the marks sit on its falling edge.
#
# The interval features are statistics (mean, standard deviation, median) of one value per beat. What to look
# for in the figure: the PR interval (QRS onset minus P onset) and the QT interval (T offset minus QRS onset)
# of each of the 30 annotated beats, with the mean that ecg_time_intervals_features returns. At 250 Hz one
# sample is 4 ms, so the values fall on a 4 ms grid.
# %%
pr = (position["QRSon"] - position["Pon"]) * 1000 / fs  # ms, one per beat
qt = (position["Toff"] - position["QRSon"]) * 1000 / fs  # ms, one per beat
fig, ax = plt.subplots(1, 2, figsize=(14, 4))
for a, v, name in ((ax[0], pr, "PR interval"), (ax[1], qt, "QT interval")):
    edges = np.arange(v.min() - 6, v.max() + 10, 8)  # ms: bins of two samples
    a.hist(v, bins=edges, color="0.6", edgecolor="k")
    a.axvline(v.mean(), color="r", lw=2, label=f"mean {v.mean():.1f} ms (SD {v.std(ddof=1):.1f} ms)")
    a.set_xlabel(f"{name} (ms)")
    a.set_ylabel("number of beats")
    a.legend(loc="upper left", fontsize=8)
    a.grid(True, alpha=0.3)
ax[0].set_title("PR interval of the 30 annotated beats: about 150 ms")
ax[1].set_title("QT interval of the 30 annotated beats: about 435 ms")
fig.suptitle("Beat-to-beat spread of the manual PR and QT intervals: a few samples around the mean")
plt.tight_layout()

# %% [markdown]
# Caption: the means equal mean_pr_interval and mean_qt_interval above (the standard deviations, std_pr_interval
# and std_qt_interval, are a few samples): the manual points are consistent from beat to beat.
#
# ## Features of the R peaks and of the signal
# The R peaks are detected (peak_det_likelihood) on the preprocessed lead. The SNR features use beats from
# 0.4 s before to 0.6 s after the R peak (a full beat at this heart rate) with a beat-length factor of 1; the
# SVD features keep the first 5 singular values, normalized to their sum and given in percent.
# %%
_, r_idx, _, _ = peak_det_likelihood(xx[0], fs)
r_idx = np.asarray(r_idx, dtype=int)
show("ecg_hrv_features", *ecg_hrv_features(x_uv, r_idx, fs))
beat_factor, pre_s, post_s = 1.0, 0.4, 0.6  # -, s, s
vec, info, mean_beat = ecg_snr_features(x_uv, r_idx, beat_factor, pre_s, post_s)
show("ecg_snr_features", vec, info)
n_svd = 5  # singular values kept
sv, sv_info = ecg_svd_features(x_uv, r_idx, n_svd)
show("ecg_svd_features", sv, sv_info)
show("ecg_hjorth_features", *ecg_hjorth_features(x_uv, fs))

# %% [markdown]
# What to look for in the figure: the five normalized singular values of the matrix of beats (one beat per
# row). If all beats had exactly one shape, the matrix would have rank one and the first value would be 100%;
# the next values measure how the beats differ (noise, small changes of shape or position).
# %%
plt.figure(figsize=(7, 4))
plt.bar(np.arange(1, n_svd + 1), np.ravel(sv), color="tab:blue", edgecolor="k")
for k, v in enumerate(np.ravel(sv), 1):
    plt.text(k, v + 1, f"{v:.1f}%", ha="center", fontsize=9)
plt.xticks(np.arange(1, n_svd + 1), sv_info["names"])
plt.xlabel("singular value of the matrix of beats")
plt.ylabel("share of the sum of the singular values (%)")
plt.ylim(0, 100)
plt.title("ecg_svd_features: the first singular value dominates (one beat shape)")
plt.grid(True, axis="y", alpha=0.3)
plt.tight_layout()

# %% [markdown]
# Caption: the first singular value holds about two thirds of the sum and each of the next ones a few percent:
# the beats of this record share one shape.
#
# ## Mean beats in time and in phase
# The R peaks as a 0/1 train; the time-domain mean beats (one column per lead, centered on the R peak) and
# the phase-domain robust mean beats (each RR interval warped to 150 bins, enough for the P, QRS and T
# waves). The phase-domain beat spans exactly one cardiac cycle whatever the RR interval, so beats of
# different lengths are averaged wave by wave; the time-domain beat is a fixed window, as long as the
# longest RR interval. Both functions also return the stacked beats.
#
# What to look for in the figure: the individual beats of lead 1 (gray) and their average (red), in time
# (left) and in phase (right). The RR intervals of this segment vary by about 10 ms (printed), so the
# warping hardly changes the beats and the two averages coincide; they would differ on a record whose heart
# rate varies (the time average blurs the T and P waves, the phase average keeps them).
# %%
peaks = np.zeros(xx.shape[1])
peaks[r_idx] = 1
td = ecg_features_time_domain(xx, peaks, {"BEAT_AVG_METHOD": "MEAN"})
n_bins = 150  # phase bins per beat
ph = ecg_features_phase_domain(xx, peaks, {"bins": n_bins, "BEAT_AVG_METHOD": "ROBUST_MEAN"})
beats_t, beats_ph = td[0], ph[3]
rr = np.diff(r_idx) * 1000 / fs  # ms
print(f"RR intervals: mean {rr.mean():.0f} ms, SD {rr.std(ddof=1):.1f} ms, range {rr.min():.0f} to {rr.max():.0f} ms")
print("time-domain mean beats", beats_t.shape, "; phase-domain robust mean beats", beats_ph.shape)
print(f"lead 1 at the R peak (mV): {beats_t[beats_t.shape[0] // 2, 0]:.3f} (time), "
      f"{beats_ph[beats_ph.shape[0] // 2, 0]:.3f} (phase)")
t_ms = 1000 * (np.arange(beats_t.shape[0]) - beats_t.shape[0] // 2) / fs
phase = 2 * np.pi * (np.arange(beats_ph.shape[0]) - beats_ph.shape[0] // 2) / beats_ph.shape[0]
fig, ax = plt.subplots(1, 2, figsize=(14, 4.5))
ax[0].plot(t_ms, td[5][:, :, 0].T, color="0.75", lw=0.6)
ax[0].plot(t_ms, beats_t[:, 0], "r", lw=2)
ax[0].set_xlabel("time from the R peak (ms)")
ax[0].set_title(f"time domain: {td[5].shape[0]} beats and their mean (lead 1)")
ax[1].plot(phase, ph[5][:, :, 0].T, color="0.75", lw=0.6)
ax[1].plot(phase, beats_ph[:, 0], "r", lw=2)
ax[1].set_xlabel("cardiac phase (rad)")
ax[1].set_title(f"phase domain: {ph[5].shape[0]} beats and their robust mean (lead 1)")
for a in ax:
    a.set_ylabel("amplitude (mV)")
    a.grid(True)
    a.legend([a.lines[0], a.lines[-1]], ["individual beats", "average beat"], loc="upper left", fontsize=8)
fig.suptitle(f"At an almost constant RR ({rr.mean():.0f} ms, SD {rr.std(ddof=1):.0f} ms), "
             "the time and phase averages coincide")
plt.tight_layout()
plt.show()

# %% [markdown]
# Caption: the beats overlap closely around the average in both domains (the gray band is the beat-to-beat
# spread, mostly noise). The average reaches 0.49 mV at the R peak, more than the mean R amplitude of the
# fiducial-point features (343 uV): those read the manual R marks, 12 ms down the falling edge.
