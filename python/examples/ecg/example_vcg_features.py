"""Vectorcardiographic (VCG) features of a 12-lead ECG, and the T-wave alternans index.

The vectorcardiogram is the heart's electrical activity seen as one vector in 3-D (the Frank leads X: left,
Y: inferior, Z: posterior), reconstructed here from the 12 leads by the Kors regression matrix (Kors et al.,
"Reconstruction of the Frank vectorcardiogram from standard electrocardiographic leads: diagnostic comparison of
different methods", Eur Heart J 1990;11:1083-1092, doi:10.1093/oxfordjournals.eurheartj.a059647). During the
QRS complex and the T wave, the tip of the vector draws a loop; its features are the largest vector (its
magnitude in uV and its angle in a plane), the mean vector, the speed of the tip (spatial velocity, uV/s),
the vector at any time (interpolated between samples) and the sense of rotation of the loop in a plane
(the rotation index, -100 to 100 %: +-100 when the whole loop turns one way, positive counterclockwise).

T-wave alternans is a beat-to-beat ABAB alternation of the T-wave amplitude, a marker of arrhythmic risk;
t_wave_alternans_index measures it per lead from the per-beat points of a delineation: half the difference
(uV) between the mean T-wave amplitudes (over the T window) of the even and the odd beats, and the share of
successive differences whose sign alternates. It is the time-domain, even/odd-beat view of microvolt T-wave
alternans of the consensus guideline (Verrier et al., J Am Coll Cardiol 2011;58:1309-1324,
doi:10.1016/j.jacc.2011.06.029).

The record is the PTB-XL 12-lead ECG ecg_0006 (10 s, 500 Hz; ADC counts at 1000 per mV, that is uV); its median
beat and fiducial points come from ecg_delineate_12lead. A synthetic ECG with an imposed alternans of +-40 uV
checks the alternans index.

What to look for: the QRS loop is larger and faster than the T loop, the direction arrows of each loop agree with
its rotation index, and the alternans of the record is far below that of the synthetic ECG. Try another plane in
vcg_rotation_index, or another alternans amplitude in the synthetic signal.

Python twin of matlab/examples/ecg/example_vcg_features.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset.ecg.delineation import ecg_delineate_12lead
from oset.ecg.features import (
    t_wave_alternans_index,
    vcg_at,
    vcg_magnitude,
    vcg_max_vector,
    vcg_mean_spatial_velocity,
    vcg_mean_vector,
    vcg_plane_angle,
    vcg_rotation_index,
    vcg_spatial_velocity,
)
from oset.ecg.modeling import vcg_construction

# %% [markdown]
# ## Median beat and VCG
# The 12-lead delineation gives the median beat of every lead and its points (sample indexes in the beat,
# 0-based in Python, 1-based in MATLAB); the Kors matrix turns the median beat into the X, Y, Z leads (uV). The
# vector is measured against the isoelectric level: the mean of each lead over the PR segment (P offset to QRS
# onset) is subtracted, so that the vector is zero when the heart is electrically at rest. Without it the loops
# would start away from the origin and the magnitude would carry an offset of about 50 uV outside the waves.
# %%
LEADS = ["I", "II", "III", "aVR", "aVL", "aVF", "V1", "V2", "V3", "V4", "V5", "V6"]
rec = load_sample("ecg_0006")
fs = rec["fs"]  # Hz
d = ecg_delineate_12lead(rec["data"], fs, LEADS)  # data in uV
avg, center, g = d["avg_beat"], d["avg_center"], d["own_points"]
vcg_raw = vcg_construction(avg, LEADS, method="kors")  # 3 x samples: X, Y, Z (uV)
qon, qoff, ton, toff = g["QRSon"], g["QRSoff"], g["Ton"], g["Toff"]
pr_level = vcg_raw[:, int(g["Poff"]):int(qon) + 1].mean(axis=1)  # uV: isoelectric level of X, Y, Z (PR segment)
vcg = vcg_raw - pr_level[:, None]
print(f"QRS {qon:g}-{qoff:g}, T {ton:g}-{toff:g} (samples of the median beat); PR level (X, Y, Z):",
      " ".join(f"{v:.0f}" for v in pr_level), "uV")

# %% [markdown]
# ## Loop features
# For the QRS and T loops: the largest vector (magnitude in uV, sample index, frontal angle in degrees), the
# frontal angle of the mean vector and the mean spatial velocity (mV/s); then the vector 30 % of the way
# through the QRS (a fractional sample, interpolated) and the rotation index (%) of the QRS loop in each plane.
#
# The first figure draws the QRS and T loops in the three planes, with their largest vectors as thick arrows from
# the origin. A dot marks every 4 ms of the loop, a small arrow every 8 ms its direction, and a square its first
# sample: far-apart dots mean a fast tip. The Y and Z axes point down (inferior, posterior), as in the usual VCG
# displays. The rotation index is computed in the plane's own axes (first axis to the right, second axis up), so
# on these flipped panels a positive (counterclockwise) index is drawn clockwise. What to look for: the QRS loop
# is more than twice as large as the T loop (715 and 316 uV); in the frontal plane both point to the left and down
# (inferior), their largest vectors within 20 deg of each other (29 and 46 deg, a normal ECG); in the horizontal and sagittal planes the QRS loop is a wide loop traced in one
# direction (index about +-100 %), while the frontal QRS loop is narrow and crosses itself (a smaller index).
# %%
for wave, (a, b) in (("QRS", (qon, qoff)), ("T", (ton, toff))):
    k, v = vcg_max_vector(vcg, a, b)
    m = vcg_mean_vector(vcg, a, b)
    print(f"{wave}: max vector {vcg_magnitude(v):.0f} uV at sample {k:g}, frontal angle {vcg_plane_angle(v):.0f} deg; "
          f"mean vector angle {vcg_plane_angle(m):.0f} deg; mean spatial velocity "
          f"{vcg_mean_spatial_velocity(vcg, fs, a, b) / 1000:.1f} mV/s")
frac = 0.3  # fraction of the QRS duration
t30 = qon + frac * (qoff - qon)
print(f"vector 30% into the QRS (sample {t30:.1f}):", " ".join(f"{v:.0f}" for v in vcg_at(vcg, t30)), "uV (X, Y, Z)")
for plane in ("frontal", "horizontal", "sagittal"):
    print(f"QRS loop rotation index, {plane}: {vcg_rotation_index(vcg, qon, qoff, plane=plane):.2f} %")

loops = (("QRS", qon, qoff, "tab:blue"), ("T", ton, toff, "tab:orange"))
axis_name = ("X, left", "Y, inferior", "Z, posterior")
fig, axs = plt.subplots(1, 3, figsize=(15, 5.4))
for ax, (i, j, plane) in zip(axs, ((0, 1, "frontal"), (0, 2, "horizontal"), (2, 1, "sagittal"))):
    for wave, a, b, col in loops:
        k, v = vcg_max_vector(vcg, a, b)
        seg = vcg[:, int(a):int(b) + 1]
        ax.plot(seg[i], seg[j], color=col, lw=1.2, label=f"{wave} loop")
        ax.plot(seg[i, ::2], seg[j, ::2], ".", color=col, ms=4)  # every 4 ms (2 samples at 500 Hz)
        ax.plot(seg[i, 0], seg[j, 0], "s", color=col, ms=6, mfc="none")  # first sample
        for m in range(0, seg.shape[1] - 1, 4):  # direction every 8 ms
            ax.quiver(seg[i, m], seg[j, m], seg[i, m + 1] - seg[i, m], seg[j, m + 1] - seg[j, m], color=col,
                      angles="xy", scale_units="xy", scale=1, width=0.006, headwidth=6, headlength=7)
        ax.annotate("", xy=(v[i], v[j]), xytext=(0, 0), arrowprops={"arrowstyle": "->", "color": col, "lw": 2.5})
    ax.plot(0, 0, "k+", ms=10)
    ri = vcg_rotation_index(vcg, qon, qoff, plane=plane)
    ax.set_title(f"{plane} plane: QRS rotation index {ri:+.0f} %", fontsize=11)
    ax.set_xlabel(axis_name[i] + " (uV)")
    ax.set_ylabel(axis_name[j] + " (uV)")
    ax.axis("equal")
    ax.invert_yaxis()
    ax.grid(True, alpha=0.3)
axs[0].legend(loc="upper left", fontsize=9)
fig.suptitle("QRS and T loops (dots every 4 ms, arrows: direction; thick arrows: largest vectors; "
             "squares: first sample)")
fig.tight_layout()
plt.show()

# %% [markdown]
# The QRS loop starts near the origin (square), leaves it slowly (close dots: the initial forces are small), sweeps
# fast around its largest vector (far-apart dots) and comes back slowly; the T loop is small, slow (dense dots) and
# narrow, and points in nearly the same direction as the QRS loop in the frontal plane.
#
# The second figure follows the vector in time: its magnitude (uV, against the PR level, which is shaded) and the
# speed of its tip (mV/s). What to look for: both are large during the QRS and small during the slow T wave; the
# magnitude is near zero in the PR segment, shows the P wave (about 140 uV) before it, and stays at 20 to 60 uV in
# the ST segment and after the T wave: the residual noise of the three leads and small ST and baseline offsets (a
# vector length is never negative, so noise does not average to zero in it).
# %%

speed = vcg_spatial_velocity(vcg, fs)  # uV/s
tb = (np.arange(avg.shape[1]) - center) / fs * 1000.0  # ms from the R peak
fig, axs = plt.subplots(2, 1, figsize=(14, 5.5), sharex=True)
axs[0].plot(tb, vcg_magnitude(vcg), "k")
axs[0].set_ylabel("magnitude (uV)")
axs[0].set_title("The heart vector in time: large and fast during the QRS, smaller and slow during the T wave")
axs[1].plot(tb, speed / 1000.0, "k")
axs[1].set_ylabel("spatial velocity (mV/s)")
axs[1].set_xlabel("ms from the R peak")
for ax in axs:
    for wave, a, b, col in loops:
        ax.axvspan((a - center) / fs * 1000.0, (b - center) / fs * 1000.0, color=col, alpha=0.2, label=wave)
    ax.axvspan((g["Poff"] - center) / fs * 1000.0, (qon - center) / fs * 1000.0, color="0.6", alpha=0.3,
               label="PR segment (reference)")
    ax.grid(True, alpha=0.3)
axs[0].legend(loc="upper right")
axs[1].set_xlim(-300, 500)
plt.tight_layout()
plt.show()

# %% [markdown]
# ## T-wave alternans
# On the record, from the per-beat QRS onsets, T onsets and offsets of the delineation (at least 4 dominant
# beats, enough for two A and two B beats); then on a synthetic ECG of 12 beats (Gaussian R waves of
# 1000 uV and T waves of 300 +- 40 uV alternating, 400 samples per beat at 500 Hz). The index averages the
# T window, so the +-40 uV alternation of the T peaks gives a smaller amplitude (about 16 uV), with a share of
# 1 (every successive difference alternates); on the record, the amplitudes per lead are a few uV.
#
# The figure shows, left, the A (even) and B (odd) beats of the synthetic ECG overlaid on their R peaks (R and T
# waves only: no P wave is simulated), with the T window of the index shaded; middle, the zoom on their T waves; and,
# right, the alternans amplitude of every lead of the record against that of
# the synthetic ECG. What to look for: the A and B T waves differ by 80 uV at their peak but by much less on
# average over the window; every lead of the record stays well below the synthetic value (no alternans).
# %%
bp = d["beat_points"]
min_beats = 4  # two ABAB pairs
amp, share, n_beats = t_wave_alternans_index(d["ecg_filtered"], fs, bp["QRSon"], bp["Ton"], bp["Toff"],
                                             usable=d["dominant"], min_beats=min_beats)
print("record: alternans amplitude (uV)", " ".join(f"{a:.1f}" for a in np.ravel(amp)), "; beats", n_beats)
n_b, rr, fs_s = 12, 400, 500.0  # beats, samples per beat, Hz
n = np.arange(n_b * rr + 200)
xs = np.zeros((1, n.size))
for k in range(n_b):
    r0 = 100 + k * rr
    xs[0] += 1000.0 * np.exp(-0.5 * ((n - r0) / 4.0) ** 2) + (300.0 + (40.0 if k % 2 else -40.0)) * np.exp(
        -0.5 * ((n - r0 - 150) / 25.0) ** 2)
starts = 100 + np.arange(n_b) * rr  # R peaks (0-based)
amp_s, share_s, _ = t_wave_alternans_index(xs, fs_s, starts - 20.0, starts + 80.0, starts + 230.0)
print(f"synthetic ABAB T waves (300 +- 40 uV): amplitude {np.ravel(amp_s)[0]:.1f} uV, share {np.ravel(share_s)[0]:.2f}")
fig, (ax_beat, *axs) = plt.subplots(1, 3, figsize=(17, 4.8), gridspec_kw={"width_ratios": [1, 1, 1.3]})
lag = np.arange(-50, 300)  # samples from the R peak
for ax in (ax_beat, axs[0]):
    for k in range(n_b):
        ax.plot(1000 * lag / fs_s, xs[0, starts[k] + lag], color="tab:red" if k % 2 else "tab:blue", lw=1,
                label=("B beats (odd)" if k % 2 else "A beats (even)") if k < 2 else None)
    ax.axvspan(1000 * 80 / fs_s, 1000 * 230 / fs_s, color="0.85", zorder=0, label="T window of the index")
    ax.set_xlabel("ms from the R peak")
    ax.grid(True, alpha=0.3)
ax_beat.set_ylabel("synthetic ECG (uV)")
ax_beat.set_title("Synthetic ABAB beats (R and T waves)")
ax_beat.legend(loc="upper right", fontsize=9)
axs[0].set_xlim(100, 500)
axs[0].set_ylim(-20, 400)
axs[0].set_title("Zoom: the T peaks alternate by +-40 uV")
axs[1].bar(np.arange(len(LEADS)), np.ravel(amp), color="0.4", label="record, per lead")
axs[1].axhline(np.ravel(amp_s)[0], color="tab:red", ls="--", label=f"synthetic ABAB ({np.ravel(amp_s)[0]:.1f} uV)")
axs[1].set_xticks(np.arange(len(LEADS)), LEADS)
axs[1].set_ylabel("alternans amplitude (uV)")
axs[1].set_title(f"Record ecg_0006 ({n_beats} beats): every lead far below the synthetic")
axs[1].legend(loc="upper left", fontsize=9)
axs[1].grid(True, axis="y", alpha=0.3)
fig.tight_layout()
plt.show()

# %% [markdown]
# The record's amplitudes (0.2 to 7.6 uV) are those of noise and beat-to-beat variability over ten beats; the index
# gives only the amplitudes and the alternation shares, and the decision (limits, number of beats) is the
# caller's.
