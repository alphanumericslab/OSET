"""ECG polarity, electrical axes and the feature tables of a 12-lead record.

The electrical axis of a wave is the direction of the heart's electrical vector during that wave, in the
frontal plane, from two leads (degrees). ecg_angles gives the angle of the vector whose components are the
values of two leads at one instant; ecg_angle_features delineates a multilead record and returns the axes
of the P, QRS and T waves (preprocessing it first with preprocess_for_ecg_angle_features: band-pass and
baseline removal). ecg_polarity tells whether a lead is upright (true) or inverted (false), from the sign of its
largest deflections.

For a whole record, load_and_preprocess_ecg reads an ECG file (an OSET MAT-file record or a WFDB record) with
its lead names in a given order, and two drivers write the features to CSV files:
extract_ecg_features_leadwise (the lead-wise features: intervals, amplitudes, HRV, SNR, SVD, Hjorth, ...) and
extract_ecg_features_multileads (the axes). The CSV files go to a temporary folder here.

The records are ecg_0005 (QT Database Holter ECG, 2 leads, 250 Hz, mV) for the angles of two leads and
ecg_0006 (PTB-XL, 12 leads, 10 s, 500 Hz, uV) for the 12-lead features.

What to look for: the angle between the two leads of ecg_0005 at the R peaks, which swings between two
groups of beats; the P, QRS and T axes of ecg_0006 on the hexaxial reference system, with the QRS axis
inside the normal adult range of -30 to +90 degrees (Surawicz et al. 2009); and the size of the lead-wise feature table. Try
another set of leads in the lead-wise table.

References: P. Kligfield et al., Circulation 2007;115:1306-1324, doi:10.1161/CIRCULATIONAHA.106.180200
(hexaxial reference system); B. Surawicz et al., J Am Coll Cardiol 2009;53:976-981,
doi:10.1016/j.jacc.2008.12.013 (left axis deviation below -30, right axis deviation beyond +90 degrees);
D. Novosel, G. Noll and T. F. Luescher, Croat Med J 1999;40:77-79 (the corrected axis formula, Form 2).

Python twin of matlab/examples/ecg/example_ecg_axis_features.m.
"""
import sys
import tempfile
import warnings
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import data_path, load_sample

from oset.ecg.features import (
    ecg_angle_features,
    ecg_angles,
    ecg_polarity,
    extract_ecg_features_leadwise,
    extract_ecg_features_multileads,
    load_and_preprocess_ecg,
    preprocess_for_ecg_angle_features,
)
from oset.generic.random import rng

# The LSIM delineation inside ecg_angle_features (em_lsim) divides by state probabilities that are zero on
# some beats (0/0); numpy's RuntimeWarnings of these divisions are not shown here.
warnings.filterwarnings("ignore", "invalid value encountered in divide", RuntimeWarning,
                        r"oset\.generic\.machine_learning\.em_lsim")


def hexaxial_figure(angles, colors, title, labels):
    """The six limb-lead axes (clockwise positive, lead I at 0 degrees), the normal QRS axis range (-30 to +90
    degrees) and one arrow per axis angle (degrees), with a legend."""
    lead_deg = {"I": 0, "II": 60, "aVF": 90, "III": 120, "aVR": -150, "aVL": -30}  # deg, hexaxial system
    fig = plt.figure(figsize=(6.5, 7))
    ax = fig.add_subplot(projection="polar")
    ax.set_theta_zero_location("E")  # 0 degrees (lead I) to the right
    ax.set_theta_direction(-1)  # clockwise positive: aVF (+90) points down
    th = np.radians(np.linspace(-30, 90, 61))
    ax.fill_between(th, 0, 1, color="tab:green", alpha=0.12, label="normal axis (-30 to +90 deg)")
    for name, d in lead_deg.items():
        ax.plot([np.radians(d), np.radians(d + 180)], [1, 1], color="0.6", lw=0.8)
        ax.text(np.radians(d), 1.1, name, ha="center", va="center", fontsize=10, fontweight="bold")
    for a, c, lab in zip(angles, colors, labels):
        ax.annotate("", xy=(np.radians(a), 0.9), xytext=(0, 0), arrowprops={"arrowstyle": "-|>", "color": c, "lw": 2.5})
        ax.plot([], [], color=c, lw=2.5, label=lab)
    grid_deg = np.arange(0, 360, 30)
    ax.set_thetagrids(grid_deg, [f"{d if d <= 180 else d - 360:d}" for d in grid_deg], fontsize=8)
    ax.set_rticks([])
    ax.set_ylim(0, 1.2)
    ax.set_title(title, pad=28)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.06), fontsize=9)
    fig.subplots_adjust(top=0.86, bottom=0.24)
    plt.show()

# %% [markdown]
# ## Polarity and angles of two leads
# The segment of ecg_0005 that holds its 30 annotated beats (1 s before the first to 1 s after the last):
# the polarity of each lead, then the angle of the (lead 1, lead 2) vector at the annotated R peaks (1-based
# in the record; 0-based in Python). The preprocessing keeps 0.5 to 40 Hz (the ECG band) and
# removes the baseline by median and moving-average windows of 0.2 and 0.3 s (shorter than a beat, longer
# than a QRS). ecg_angles(lead 1, lead 2) is the angle of the vector whose components are the two leads
# (lead 2 horizontal, lead 1 vertical) from the horizontal axis. The two Holter leads are not limb leads,
# so this angle is not the frontal axis; it shows how the direction of the heart vector projected on two
# leads moves from beat to beat.
#
# What to look for in the figure: (left) the vector at every R peak, coloured by time: all point up and to
# the left (lead 1 positive, lead 2 negative); (right) the angle of every beat against time: it is not
# constant but swings between two groups, near 130 degrees (beats 5 to 10, 17 and 30) and near
# 150-158 degrees (the others), a slow change of the QRS direction (as with breathing) rather than noise.
# %%
rec = load_sample("ecg_0005")
fs = rec["fs"]  # Hz
margin = int(fs)  # samples: 1 s before the first and after the last annotated beat
n0 = int(rec["ann_p_on"].min()) - margin
n1 = int(rec["ann_t_off"].max()) + margin
data = rec["data"][:, n0:n1]  # mV
print("polarity (1 upright, 0 inverted):", " ".join(str(int(p)) for p in np.ravel(ecg_polarity(data, fs))))
f_low, f_high, med_s, mean_s = 0.5, 40.0, 0.2, 0.3  # Hz, Hz, s, s
ya = preprocess_for_ecg_angle_features(data, fs, f_low, f_high, med_s, mean_s)
r = rec["ann_r"].ravel().astype(int) - 1 - n0  # 0-based R peaks, in the segment
angles = np.array([ecg_angles(ya[0, i], ya[1, i]) for i in r])
print(f"angle at the {len(r)} R peaks: median {np.median(angles):.1f} deg, range {angles.min():.1f} to {angles.max():.1f} deg")
split_deg = 140.0  # deg, between the two groups of beats
low = angles < split_deg
print(f"{int(low.sum())} beats below {split_deg:g} deg (median {np.median(angles[low]):.1f} deg), "
      f"{int((~low).sum())} above (median {np.median(angles[~low]):.1f} deg)")
t_r = r / fs  # s, in the segment
fig, axs = plt.subplots(1, 2, figsize=(13, 5.5), gridspec_kw={"width_ratios": [1, 1.4]})
cmap = plt.get_cmap("viridis")
colors = cmap((t_r - t_r[0]) / (t_r[-1] - t_r[0]))
for i, c in zip(r, colors):
    axs[0].plot([0, ya[1, i]], [0, ya[0, i]], color=c, lw=0.8)
sc = axs[0].scatter(ya[1, r], ya[0, r], c=t_r, cmap=cmap, s=25, zorder=3)
fig.colorbar(sc, ax=axs[0], label="time of the R peak (s)")
axs[0].axhline(0, color="0.5", lw=0.8)
axs[0].axvline(0, color="0.5", lw=0.8)
axs[0].set_aspect("equal")
axs[0].set_xlabel("lead 2 (mV)")
axs[0].set_ylabel("lead 1 (mV)")
axs[0].set_title("The two-lead vector at every R peak")
axs[0].grid(True, alpha=0.3)
axs[1].plot(t_r, angles, "o-", color="tab:blue", label="angle of each beat")
axs[1].axhline(np.median(angles), color="tab:red", ls="--", label=f"median {np.median(angles):.1f} deg")
axs[1].axhline(split_deg, color="0.5", ls=":", label=f"{split_deg:g} deg (between the two groups)")
axs[1].set_xlabel("time of the R peak (s)")
axs[1].set_ylabel("angle (deg)")
axs[1].set_title("The angle swings between two groups of beats")
axs[1].grid(True, alpha=0.3)
axs[1].legend(loc="lower right", fontsize=9)
fig.tight_layout()
plt.show()
print(f"The angle spans {angles.max() - angles.min():.0f} deg over the 30 beats: the direction is not fixed.")

# %% [markdown]
# ## Electrical axes of a 12-lead record
# load_and_preprocess_ecg reads ecg_0006 with its leads in the standard order (uV). The axes use the same
# band and baseline windows as above, except a mean window of 0.15 s (half the QRS-free stretch of a beat at
# this rate); the post-processing flag 1 regularizes the fiducial points across beats. The delineation
# behind the axes starts from random fuzzy c-means memberships: the random state is set (seed 0) so that both
# languages give the same axes.
#
# Each axis is the angle of a vector built from the mean or median amplitude of the wave in leads I, II and
# aVF over the beats, by three formulas: Form 1, atan2(aVF, I), treats I and aVF as an orthogonal pair of
# equal gain; Form 2, atan2(2 aVF, sqrt(3) I), corrects the smaller gain of the augmented lead aVF (sqrt(3)/2
# of a limb lead in the Einthoven model; Novosel et al. 1999); Form 3, atan2(2 II - I, sqrt(3) I), gives the
# same angle from the limb leads I and II only. Forms 2 and 3 agree when the Einthoven model holds; Form 1
# is pulled towards lead I. The amplitudes are those of the wave peaks (the R peak for the QRS axis), so
# the QRS axis here can differ by tens of degrees from the axis of the net QRS area (as in
# example_ecg_wave_measurements).
#
# What to look for in the hexaxial figure: the six limb-lead axes (clockwise positive, lead I at 0, aVF at
# +90 degrees), the normal adult QRS axis range of -30 to +90 degrees (green) and the P, QRS and T axes
# (Form 2, median amplitudes) of this record. The QRS axis lies inside the normal range; the P axis is
# near 0 degrees and its three forms disagree most (a small P wave read at its peak is the most sensitive
# to noise and to the lead gains); the T axis points between the QRS axis and aVF.
# %%
rng(0)
LEADS = ["I", "II", "III", "aVR", "aVL", "aVF", "V1", "V2", "V3", "V4", "V5", "V6"]
record = data_path("ecg_0006.mat")
data12, fs12, name = load_and_preprocess_ecg(str(record), LEADS)
print(name, data12.shape, fs12, "Hz")
mean12_s, post_processing = 0.15, 1  # s, regularized fiducial points
axes, axes_info = ecg_angle_features(data12, fs12, f_low, f_high, med_s, mean12_s, LEADS, post_processing)
feat = dict(zip(axes_info["names"], np.ravel(axes)))
print(f"{'median amplitudes':18s} {'Form 1':>7s} {'Form 2':>7s} {'Form 3':>7s}   (deg)")
for wave, label in (("P", "P axis"), ("R", "QRS (R) axis"), ("T", "T axis")):
    print(f"{label:18s} " + " ".join(f"{feat[f'{wave}axis_median.Form_{k}']:7.0f}" for k in (1, 2, 3)))
wave_axes = [feat[f"{w}axis_median.Form_2"] for w in ("P", "R", "T")]  # deg
wave_labels = [f"{n} axis {a:.0f} deg" for n, a in zip(("P", "QRS", "T"), wave_axes)]
hexaxial_figure(wave_axes, ["tab:orange", "tab:red", "tab:blue"],
                "Hexaxial reference system: the P, QRS and T axes of ecg_0006", wave_labels)
print(f"P, QRS and T axes (Form 2): {', '.join(f'{a:.0f}' for a in wave_axes)} deg; QRS axis inside -30 to "
      f"+90 deg: {str(bool(-30 <= wave_axes[1] <= 90)).lower()}; QRS-T angle {abs(wave_axes[2] - wave_axes[1]):.0f} deg")

# %% [markdown]
# ## Feature tables
# The lead-wise features of leads I, II and III (in mV; beats from 0.3 s before to 0.7 s after the R peak,
# a beat-length factor of 1.2, 50 beats per mean beat, no baseline alignment, 5 singular values) and the
# multilead axes, written to CSV files in a temporary folder.
# %%
out = Path(tempfile.mkdtemp())
beat_factor, pre_s, post_s, n_mean, align, n_svd = 1.2, 0.3, 0.7, 50, 0, 5
table = extract_ecg_features_leadwise(name, data12[:3] / 1000, fs12, beat_factor, post_processing, pre_s, post_s,
                                      n_mean, align, n_svd, LEADS[:3], str(out))
n_leads, n_feat = table["values"].shape
print(f"lead-wise table: {n_leads} leads x {n_feat} features, first features:", ", ".join(table["names"][:4]))
extract_ecg_features_multileads(name, data12, fs12, f_low, f_high, med_s, mean12_s, LEADS, post_processing, str(out))
print("CSV files:", ", ".join(sorted(p.relative_to(out).as_posix() for p in out.rglob("*.csv"))))
plt.show()
