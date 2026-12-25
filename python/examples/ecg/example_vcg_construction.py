"""Vectorcardiogram (VCG) reconstruction from the 12 standard ECG leads, compared with the measured
Frank leads.

The vectorcardiogram (VCG) is the trajectory of the heart's electrical vector in three dimensions,
usually recorded with the Frank lead system (X toward the subject's left, Y toward the feet, Z
toward the back). Most clinical recordings only have the 12 standard leads, so the VCG is often
derived from them. Each lead is the projection of the heart vector on its lead vector, and
`vcg_construction` offers four derivations:

* "lead_vectors" (default): the least-squares estimate of the heart vector through the lead
  vectors of Dower et al. (1980); for the 12 leads it equals the inverse Dower matrix;
* "inverse_dower": the published inverse Dower matrix (Edenbrandt and Pahlm, 1988);
* "kors": the Kors regression matrix (Kors et al., 1990), fitted to Frank VCGs;
* "quasi_orthogonal": three single leads, X = V6, Y = II, Z = -0.5 V2 (Kors et al., 1990).

The PTB records contain both the 12 leads and the Frank leads, so every derivation can be compared
with the measured VCG.

What to look for: the 12-lead input; the measured and derived X, Y and Z on two beats, with the
correlation and RMS error of each method and lead; the measured loops of one beat in the three
planes and in 3-D, with the P, QRS and T loops in colour; and the derived loops against the
measured ones. All derivations reproduce the timing of the waves and X closely, but on this record
their Y and Z are too large, so their loops point more inferiorly and posteriorly than the measured
ones. The Kors matrix is the closest; a derived VCG is an estimate, and amplitude- and
direction-based VCG features should be read with that in mind.

Python counterpart of matlab/examples/ecg/example_vcg_construction.m (sample record
ecg_0008, PTB Diagnostic ECG Database: 12 leads + the Frank X, Y, Z leads).
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset.ecg.modeling import vcg_construction
from oset.ecg.peak_detection import peak_det_amp_threshold
from oset.generic.filters import lp_filter_zero_phase

# %% [markdown]
# ## Data
# A PTB record (1 kHz), converted to mV with the ADC gains of the record and bandpass filtered
# between 0.25 Hz (baseline wander) and 80 Hz (high-frequency noise); the R-peaks are detected on
# lead II, with an expected heart rate of 70 beats per minute.
# %%
rec = load_sample("ecg_0008")
fs, fl, fh = rec["fs"], 0.25, 80.0
data = (rec["data"] - rec["adc_zero"].T) / rec["adc_gain"].T  # mV
lead_names = [n.upper().replace("AV", "aV") for n in rec["channel_names"]]  # I, II, ..., aVR, ..., V6, VX, ...
data = data - lp_filter_zero_phase(data, fl / fs)
data = lp_filter_zero_phase(data, fh / fs)
ecg, vcg = data[:12], data[12:15]
t = np.arange(data.shape[1]) / fs
_, rpeaks = peak_det_amp_threshold(ecg[1], 70 / 60 / fs, 0.6, 2, "MEDIAN")
print(f"{data.shape[1] / fs:.1f} s, {len(rpeaks)} beats, median RR {1000 * np.median(np.diff(rpeaks)) / fs:.0f} ms")

# %% [markdown]
# ## The 12-lead input
# **Figure: the 12-lead input, 2.5 s.** The standard layout (columns: limb leads, augmented limb
# leads, chest leads V1-V3 and V4-V6): these are the only inputs of the derivations.
# %%
w0 = rpeaks[4] - int(0.4 * fs)  # the window starts 0.4 s before the fifth R-peak
win = np.arange(w0, w0 + int(2.5 * fs))
fig, axs = plt.subplots(3, 4, figsize=(16, 7), sharex=True, sharey=True)
for k, ax in enumerate(axs.T.ravel()):
    ax.plot(t[win], ecg[k, win], "k", linewidth=0.8)
    ax.text(0.01, 0.85, lead_names[k], transform=ax.transAxes, fontweight="bold")
    ax.grid(True)
for ax in axs[:, 0]:
    ax.set_ylabel("mV")
for ax in axs[-1]:
    ax.set_xlabel("time (s)")
fig.suptitle("12-lead ECG (input of the VCG derivations)")
plt.show()

# %% [markdown]
# ## The four derivations
# The correlation and the RMS error of each derived lead against the measured Frank lead, over the
# whole record.
# %%
methods = ["lead_vectors", "inverse_dower", "kors", "quasi_orthogonal"]
vcg_rec = vcg_construction(ecg, lead_names[:12], None, False)  # default method: Dower lead vectors
derived = {m: vcg_construction(ecg, lead_names[:12], None, False, m) for m in methods}
corr = np.array([[np.corrcoef(vcg[i], derived[m][i])[0, 1] for i in range(3)] for m in methods])
rmse = np.array([[np.sqrt(np.mean((vcg[i] - derived[m][i]) ** 2)) for i in range(3)] for m in methods])
for k, m in enumerate(methods):
    print(f"{m:17s}: correlation X {corr[k, 0]:.2f}, Y {corr[k, 1]:.2f}, Z {corr[k, 2]:.2f}; "
          f"RMS error X {rmse[k, 0]:.3f}, Y {rmse[k, 1]:.3f}, Z {rmse[k, 2]:.3f} mV")

# %% [markdown]
# ## Measured and derived leads on two beats
# **Figure: measured and derived X, Y and Z on two beats.** All four derivations follow the timing
# of the measured leads and match X closely; in Y and Z the R waves of the derived leads are larger
# than the measured ones (the lead-vector and inverse Dower curves coincide: the same lead vectors).
# %%
z = np.arange(rpeaks[4] - int(0.4 * fs), rpeaks[6] - int(0.4 * fs))  # two beats
fig, axs = plt.subplots(3, 1, figsize=(14, 9), sharex=True)
for i, ax in enumerate(axs):
    ax.plot(t[z], vcg[i, z], "k", linewidth=2.5, label="measured Frank lead")
    for m in methods:
        ax.plot(t[z], derived[m][i, z], label=m)
    ax.set_ylabel(f"{'XYZ'[i]} (mV)")
    ax.grid(True)
axs[0].legend(loc="upper right", ncol=5)
axs[0].set_title("Measured and derived VCG leads")
axs[-1].set_xlabel("time (s)")
plt.show()

# %% [markdown]
# ## Correlation and RMS error by lead
# **Figure: correlation and RMS error of each derivation, by lead.** X is derived well by every
# method; Y and Z separate them, and on this record the Kors regression matrix has the highest
# correlations and the lowest errors.
# %%
fig, axs = plt.subplots(1, 2, figsize=(14, 4.5))
for k, m in enumerate(methods):
    axs[0].bar(np.arange(3) + 0.2 * (k - 1.5), corr[k], 0.2, label=m)
    axs[1].bar(np.arange(3) + 0.2 * (k - 1.5), rmse[k], 0.2, label=m)
for ax, lbl in zip(axs, ("correlation with the measured lead", "RMS error (mV)")):
    ax.set_xticks(range(3), ["X", "Y", "Z"])
    ax.set_xlabel("Frank lead")
    ax.set_ylabel(lbl)
    ax.grid(True, axis="y")
axs[0].set_ylim(0, 1)
axs[0].legend(loc="lower left")
plt.show()

# %% [markdown]
# ## The loops of one beat
# The fifth beat, split into the P loop (250 to 80 ms before the R-peak), the QRS loop (60 ms
# before to 60 ms after it) and the T loop (60 to 450 ms after it); the windows were checked on this
# beat. Each plane uses equal axis scaling, so that the loop shapes are not distorted, and Y
# (inferior) points down, as in the clinical display; the arrows mark the direction of rotation of
# the QRS loop.
#
# **Figure: the measured VCG loops of one beat.** The QRS loop is the large loop, the T loop the
# smaller one pointing in the same general direction (to the left), and the P loop is the small loop
# near the origin. The direction of rotation of the QRS loop in each plane, as displayed, is printed
# below (from the sign of the area the loop encloses).
# %%
r = rpeaks[4]
waves = {"P": (-0.25, -0.08, "tab:green"), "QRS": (-0.06, 0.06, "tab:red"), "T": (0.06, 0.45, "tab:blue")}
planes = [("frontal", 0, 1), ("transverse", 0, 2), ("sagittal", 2, 1)]
beat = np.arange(r - int(0.25 * fs), r + int(0.45 * fs) + 1)
q = np.arange(r - int(0.06 * fs), r + int(0.06 * fs) + 1)


def plane_axes(ax, a, b, lim):
    """Equal scaling, common limits, Y (inferior) downward, axis labels."""
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_aspect("equal")
    if b == 1:
        ax.invert_yaxis()
    ax.set_xlabel(f"{'XYZ'[a]} (mV)")
    ax.set_ylabel(f"{'XYZ'[b]} (mV)")
    ax.grid(True)


def rotation_arrows(ax, v, a, b, q, color):
    """Arrows along the QRS loop, in the direction of rotation."""
    for k in range(2, len(q) - 4, len(q) // 6):
        ax.annotate("", xy=(v[a, q[k + 3]], v[b, q[k + 3]]), xytext=(v[a, q[k]], v[b, q[k]]),
                    arrowprops={"arrowstyle": "-|>", "color": color, "lw": 1.5})


for pname, a, b in planes:
    u, v = vcg[a, q], (-vcg[b, q] if b == 1 else vcg[b, q])  # display coordinates (Y downward)
    area = 0.5 * np.sum(u[:-1] * v[1:] - u[1:] * v[:-1])
    print(f"QRS loop, {pname} plane: {'counterclockwise' if area > 0 else 'clockwise'} as displayed")
lim = 1.1 * np.max(np.abs(vcg[:, beat]))
fig = plt.figure(figsize=(18, 5))
for col, (pname, a, b) in enumerate(planes):
    ax = fig.add_subplot(1, 4, col + 1)
    for wname, (s0, s1, color) in waves.items():
        seg = np.arange(r + int(s0 * fs), r + int(s1 * fs) + 1)
        ax.plot(vcg[a, seg], vcg[b, seg], color=color, linewidth=2, label=f"{wname} loop")
    rotation_arrows(ax, vcg, a, b, q, "tab:red")
    plane_axes(ax, a, b, lim)
    ax.set_title(f"measured VCG, {pname} plane")
fig.axes[0].legend(loc="lower left")
ax = fig.add_subplot(1, 4, 4, projection="3d")
for wname, (s0, s1, color) in waves.items():
    seg = np.arange(r + int(s0 * fs), r + int(s1 * fs) + 1)
    ax.plot(vcg[0, seg], vcg[2, seg], vcg[1, seg], color=color, linewidth=2)
ax.set_xlim(-lim, lim)
ax.set_ylim(-lim, lim)
ax.set_zlim(lim, -lim)  # Y (inferior) downward
ax.set_box_aspect((1, 1, 1))
ax.set_xlabel("X (mV)")
ax.set_ylabel("Z (mV)")
ax.set_zlabel("Y (mV)")
ax.set_title("measured VCG, 3-D")
fig.tight_layout()
plt.show()

# %% [markdown]
# ## Derived loops against the measured loops
# **Figure: the QRS (solid) and T (dashed) loops of each derivation against the measured loops
# (black), plane by plane.** The derived loops agree with each other and with the measured loop in
# X, but they are elongated in Y and Z: on this record the least-squares and inverse Dower loops
# (identical) reach two to three times the measured Y and Z, so the derived QRS loops point more
# inferiorly and posteriorly. The Kors loops are the closest, as their errors above.
# %%
seg_t = np.arange(r + int(0.06 * fs), r + int(0.45 * fs) + 1)
lim = 1.1 * max(np.max(np.abs(derived[m][:, beat])) for m in methods)
lim = max(lim, 1.1 * np.max(np.abs(vcg[:, beat])))
fig, axs = plt.subplots(1, 3, figsize=(18, 6))
for ax, (pname, a, b) in zip(axs, planes):
    ax.plot(vcg[a, q], vcg[b, q], "k", linewidth=3, label="measured")
    ax.plot(vcg[a, seg_t], vcg[b, seg_t], "k--", linewidth=2)
    for m in methods:
        line, = ax.plot(derived[m][a, q], derived[m][b, q], label=m)
        ax.plot(derived[m][a, seg_t], derived[m][b, seg_t], "--", color=line.get_color())
    plane_axes(ax, a, b, lim)
    ax.set_title(f"{pname} plane")
axs[0].legend(loc="lower left")
plt.show()
