r"""Beat-wise amplitude/offset curve fitting for baseline wander and gain drift correction.

A legacy method for the correction of both baseline wander and gain drifts: for each R-peak, a
beat segment is matched to a reference beat by a gain $\alpha$ and an offset $\beta$ (least squares,
with a small search over time shifts), and the beat-wise gains and offsets are interpolated
between the R-peaks (shape-preserving piecewise cubic interpolation). The corrected channel is
$\alpha(t) x(t) + \beta(t)$.

The method equalizes every beat to the reference beat: it removes the baseline wander and the
gain drifts of the electrodes, but also the physiological beat-to-beat changes of the QRS amplitude,
such as the respiratory modulation of the R-peaks. It suits records where such changes are
artefacts (or are not of interest), not the study of amplitude modulations.

What to look for: the gains change by a few percent from beat to beat and the offsets drift by up
to 0.5 mV; after the correction every R-peak has the height of the reference beat and the baseline
is flat; the norm of the multichannel
vector (last figure) no longer varies from beat to beat. The values at the two ends of the record
are a choice of the method (see the last section).

Python twin of matlab/examples/ecg/example_baseline_wander_curve_fitting.m
(MATLAB interp1 'pchip' is shape-preserving piecewise cubic, i.e. scipy's PCHIP).
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import PchipInterpolator

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset.ecg.peak_detection import peak_det_likelihood

# %% [markdown]
# ## Data and R-peaks
# Five leads (I, II, III, aVR, aVL) of a PTB record (sample record ecg_0009, 40 s at 1 kHz, in mV).
# The R-peaks of each lead are detected by `peak_det_likelihood` (single-lead mode, which takes the
# polarity of the lead: aVR and aVL have negative QRS complexes here). The offset `mn` of each lead is
# its mean over 0.4-0.6 s, subtracted after the correction.
# %%
rec = load_sample("ecg_0009")
fs = rec["fs"]
data = rec["data"][:5, :40000]
lead_names = ["I", "II", "III", "aVR", "aVL"]
n_ch, datalen = data.shape
t = np.arange(datalen) / fs
mn = data[:, 399:600].mean(axis=1)
data2 = np.zeros_like(data)
AA, BB = np.ones_like(data), np.zeros_like(data)  # gain and offset curves
r_peaks = [np.asarray(peak_det_likelihood(data[ch], fs)[2], dtype=int) for ch in range(n_ch)]
print("R-peaks per lead:", [len(p) for p in r_peaks])

# %% [markdown]
# ## Beat-wise gain and offset fitting
# For each lead, the gain and offset of each beat (a segment of $\pm 20$ samples, $\pm 20$ ms, around
# the R-peak, with the best of the shifts of -3 to 3 samples) relative to the second beat, and their
# interpolation over the whole record. At the two ends of the record (before the first and after the
# last R-peak), the gain and offset of the nearest beat are kept (`end_rule` = "nearest"); the legacy
# example forced a gain of 1 and an offset of 0 there (`end_rule` = "legacy"), compared in the last
# section.
# %%
def curve_fit_baseline(x, peaks, winlen, shift, end_rule):
    """Beat-wise gain and offset curves of one lead x (see the text): returns AA, BB, the refined peaks."""
    I = peaks.copy()
    I = I[(I - winlen + shift[0] >= 0) & (I + winlen + shift[-1] < len(x))]  # whole segments only
    Alpha, Beta = np.ones(len(I)), np.zeros(len(I))
    xref = x[I[1] - winlen:I[1] + winlen + 1]
    for i in range(len(I)):
        er, al, be = [], [], []
        for s in shift:
            seg = x[I[i] - winlen + s:I[i] + winlen + s + 1]
            a = (np.mean(xref * seg) - xref.mean() * seg.mean()) / (np.mean(seg ** 2) - seg.mean() ** 2)
            al.append(a)
            be.append(np.mean(xref - a * seg))
            er.append(np.sum((xref - a * seg - be[-1]) ** 2))
        k = int(np.argmin(er))
        Alpha[i], Beta[i] = al[k], be[k]
        I[i] += shift[k]
    ends_a, ends_b = ((1.0, 1.0), (0.0, 0.0)) if end_rule == "legacy" else ((Alpha[0], Alpha[-1]), (Beta[0], Beta[-1]))
    knots = np.concatenate([[0], I, [len(x) - 1]])
    n = np.arange(len(x))
    A = PchipInterpolator(knots, np.concatenate([[ends_a[0]], Alpha, [ends_a[1]]]))(n)
    B = PchipInterpolator(knots, np.concatenate([[ends_b[0]], Beta, [ends_b[1]]]))(n)
    return A, B, I


winlen = 20  # half-length of the beat segments (samples)
shift = np.arange(-3, 4)  # time shifts searched (samples)
refined = []
for ch in range(n_ch):
    AA[ch], BB[ch], I = curve_fit_baseline(data[ch], r_peaks[ch], winlen, shift, "nearest")
    refined.append(I)
    data2[ch] = AA[ch] * data[ch] + BB[ch] - mn[ch]

# %% [markdown]
# ## The gain and offset curves
# (a) The gain $\alpha(t)$ and (b) the offset $\beta(t)$ of each lead, interpolated between the
# beats (dots).
#
# What to look for: the gains change by a few percent from beat to beat (up to about 8 % in lead I),
# partly together in all the leads (e.g. near 10, 16 and 34 s), as a respiratory or postural change
# of the QRS amplitude would; the offsets drift slowly, by up to 0.5 mV in leads II and III. The
# correction removes both.
# %%
fig, ax = plt.subplots(2, 1, figsize=(14, 7), sharex=True, layout="constrained")
for ch in range(n_ch):
    I = refined[ch]
    ax[0].plot(t, AA[ch], color=f"C{ch}", lw=1.5, label=f"lead {lead_names[ch]}")
    ax[0].plot(t[I], AA[ch, I], ".", color=f"C{ch}", ms=6)
    ax[1].plot(t, BB[ch], color=f"C{ch}", lw=1)
    ax[1].plot(t[I], BB[ch, I], ".", color=f"C{ch}", ms=6)
ax[0].set_ylabel("gain $\\alpha$ (dimensionless)")
ax[0].set_title("(a) Beat-wise gain relative to the second beat")
ax[0].legend(loc="lower left", bbox_to_anchor=(0, 1.08), ncol=5, frameon=False)
ax[1].set_ylabel("offset $\\beta$ (mV)")
ax[1].set_title("(b) Beat-wise offset")
ax[1].set_xlabel("time (s)")
for a in ax:
    a.grid(True)
    a.margins(x=0)
fig.suptitle("Beat-wise gains change by a few percent, offsets drift by up to 0.5 mV", fontsize=13)

# %% [markdown]
# ## Before and after, two leads
# Leads II and aVR over the first 20 s, original and corrected, with the R-peaks.
#
# What to look for: the original baseline wanders and the R-peaks change slightly from beat to beat;
# after the correction the baseline is flat and every R-peak has the same height.
# %%
first = t <= 20
fig, ax = plt.subplots(2, 1, figsize=(14, 7), sharex=True, layout="constrained")
for a, ch in zip(ax, (1, 3)):
    I = refined[ch][t[refined[ch]] <= 20]
    a.plot(t[first], data[ch, first], color="0.55", lw=0.8, label="original")
    a.plot(t[first], data2[ch, first], "r", lw=0.8, label="corrected")
    a.plot(t[I], data[ch, I], "ko", ms=4, mfc="none", label="R-peaks (peak_det_likelihood)")
    a.plot(t[I], data2[ch, I], "ro", ms=4, mfc="none")
    a.set_ylabel("amplitude (mV)")
    a.set_title(f"Lead {lead_names[ch]}")
    a.grid(True)
    a.margins(x=0)
leg = ax[0].legend(loc="lower left", bbox_to_anchor=(0, 1.1), ncol=3, frameon=False)
for h in leg.get_lines():
    h.set_linewidth(2)  # readable legend keys for the thin traces
ax[1].set_xlabel("time (s)")
fig.suptitle("Baseline and gain correction: flat baseline, equal R-peaks", fontsize=13)

# %% [markdown]
# ## Zoom on three beats
# Lead II between 6 and 9 s.
#
# What to look for: the corrected beats are the original ones scaled and shifted: the waves keep
# their shape, but the R-peak and the baseline of each beat take the values of the reference beat.
# %%
zoom = (t >= 6) & (t <= 9)
fig, ax = plt.subplots(figsize=(14, 4.5), layout="constrained")
ax.plot(t[zoom], data[1, zoom], color="0.55", lw=1.2, label="original")
ax.plot(t[zoom], data2[1, zoom], "r", lw=1.2, label="corrected")
ax.grid(True)
ax.set_xlabel("time (s)")
ax.set_ylabel("amplitude (mV)")
ax.set_title("Lead II, three beats: the corrected beats are scaled and shifted copies of the original ones")
ax.legend(loc="upper right", ncol=2)

# %% [markdown]
# ## The norm of the five leads
# The norm of the vector of the five leads, before and after the correction.
#
# What to look for: the beat-to-beat changes of the peak norm disappear: whatever their cause
# (electrode gain drift or a physiological, e.g. respiratory, amplitude modulation), the method
# removes them.
# %%
fig, ax = plt.subplots(figsize=(14, 4.5), layout="constrained")
ax.plot(t, np.sqrt(np.sum(data ** 2, axis=0)), color="0.55", lw=0.8, label="original")
ax.plot(t, np.sqrt(np.sum(data2 ** 2, axis=0)), "r", lw=0.8, label="corrected")
ax.grid(True)
ax.margins(x=0)
ax.set_xlabel("time (s)")
ax.set_ylabel("norm of the five leads (mV)")
ax.set_title("Norm of the five leads: the beat-to-beat amplitude changes are removed")
for h in ax.legend(loc="upper right", ncol=2).get_lines():
    h.set_linewidth(2)

# %% [markdown]
# ## The ends of the record
# Lead III over the last 1.5 s with the two end rules (the lead with the largest last-beat offset,
# -0.24 mV). The legacy rule pins the gain to 1 and the
# offset to 0 at the last sample, whereas the gain and offset of the last beat are those needed to
# match the reference beat; the interpolation then bends from the last beat's values to (1, 0) in
# the few hundred milliseconds after the last R-peak.
#
# What to look for: after the last R-peak (39.1 s) the legacy correction drifts away from the level of
# the corrected beats, by up to the last-beat offset at the last sample (printed); with the
# nearest-beat rule it stays at that level. The record ends in a QRS complex (40 s), whose segment is
# incomplete, so it is not one of the fitted beats.
# %%
ch = 2  # lead III
A_leg, B_leg, I_leg = curve_fit_baseline(data[ch], r_peaks[ch], winlen, shift, "legacy")
data2_leg = A_leg * data[ch] + B_leg - mn[ch]
print(f"lead III, last sample: corrected {data2[ch, -1]:.3f} mV (nearest-beat ends), {data2_leg[-1]:.3f} mV "
      f"(legacy ends); last-beat gain {AA[ch, I_leg[-1]]:.3f}, offset {BB[ch, I_leg[-1]]:.3f} mV")
end = t >= t[-1] - 1.5
fig, ax = plt.subplots(figsize=(14, 4.5), layout="constrained")
ax.plot(t[end], data[ch, end], color="0.55", lw=1.2, label="original")
ax.plot(t[end], data2_leg[end], "b", lw=1.2, label="corrected, legacy ends (gain 1, offset 0)")
ax.plot(t[end], data2[ch, end], "r", lw=1.2, label="corrected, nearest-beat ends")
ax.axvline(t[I_leg[-1]], color="k", ls=":", lw=1, label="last R-peak")
ax.grid(True)
ax.set_xlabel("time (s)")
ax.set_ylabel("amplitude (mV)")
ax.set_title("Lead III, the end of the record: the legacy end rule bends the correction after the last beat")
ax.legend(loc="upper left", ncol=2)
plt.show()

# %% [markdown]
# Any extrapolation beyond the first and last beats is a guess; keeping the nearest beat's gain and
# offset avoids inventing a change that the data do not show.
