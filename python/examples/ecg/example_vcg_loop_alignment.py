r"""Beat-to-beat VCG loop alignment: time shift, rotation and scaling per beat, and the per-beat
parameters as markers of beat-to-beat variability.

The QRS loops of successive beats of a vectorcardiogram (VCG) are never identical. Part of the
variability is morphologic, and part is a change of position: according to the abstract of [1],
respiration-induced movements of the heart complicate the measurement of beat-to-beat morphologic
variations, and the method of [1] accounts for them by scaling, rotation and time synchronization
of the loops. Each observed segment $Y$ (3 leads by $N$ samples) is modeled as
$Y = \alpha Q \tilde Y_R J_\tau + W$ ([1], eq. 2), where $\tilde Y_R$ is a reference loop
augmented by $\Delta$ samples on each side, $J_\tau$ selects $N$ samples of it shifted by $\tau$
samples ($\tau = -\Delta, \dots, \Delta$), $Q$ is a 3-by-3 orthonormal matrix, $\alpha$ a scale
and $W$ noise. For each $\tau$, $Q = U V^T$ from the SVD $U \Sigma V^T$ of $Y (\tilde Y_R
J_\tau)^T$ (the orthogonal Procrustes solution, [1], eqs. 12-15) and $\alpha = \mathrm{tr}((\tilde
Y_R J_\tau)^T Q^T Y) / \|\tilde Y_R J_\tau\|_F^2$ ([1], eq. 16); the $\tau$ with the smallest
residual $\|Y - \alpha Q \tilde Y_R J_\tau\|_F$ is kept ([1], eq. 17). The toolbox function
`vcg_loop_alignment` implements this estimator: it cuts the windows around given centers (here,
the R-peaks), aligns every window with the reference and returns, per beat, the aligned loop,
$\hat\tau$, $\hat\alpha$, $\hat Q$, the residual, the rotation angle $\theta$ of $\hat Q$ and its
angles about the X, Y and Z axes. The noise performance of the estimator is studied in [2] and [3].

The aligned loops are only half of the result: the per-beat parameters $\hat\theta$, $\hat\alpha$
and $\hat\tau$ form time series sampled once per beat. They are markers of beat-to-beat
variability that can serve as features for classification, next to the residual morphologic
variability that remains after the alignment ([1]). The rotation angles of the loop alignment also
follow respiration: [4] estimates the respiratory frequency from them.

Reflections: as in [1], $Q$ is only constrained to be orthonormal ($Q^T Q = I$), so it can include
a reflection ($\det Q = -1$); [1] (Sec. V) notes that this may give erroneous 180-degree rotations
in serial analysis. A reflection has no rotation angles, so for the angle features the example also
fits the proper rotation ($\det Q = +1$, the correction of Kabsch [5]: the sign of the last
singular vector is flipped when $\det(U V^T) < 0$). The alignment itself keeps the unconstrained
estimate of [1].

What to look for: the R-peaks and the cut segments on an excerpt; the loops before and after the
alignment, side by side with the same axes, and a close-up of their far end; the standard
deviation across beats of each lead, before and after; the per-beat parameters over the whole
record; their spectra, with a common peak near 0.36 Hz; and an excerpt of the series with their
respiratory-band component.

References:
[1] L. Sörnmo, "Vectorcardiographic loop alignment and morphologic beat-to-beat variability", IEEE
Trans. Biomed. Eng., 45(12):1401-1413, 1998, doi:10.1109/10.730434.
[2] M. Åström, E. Carro Santos, L. Sörnmo, P. Laguna, B. Wohlfart, "Vectorcardiographic loop
alignment and the measurement of morphologic beat-to-beat variability in noisy signals", IEEE
Trans. Biomed. Eng., 47(4):497-506, 2000, doi:10.1109/10.828149.
[3] E. Carro, M. Åström, L. Sörnmo, B. Wohlfart, "VCG loop alignment, morphologic beat-to-beat
variability and the presence of noise", Proc. 19th Int. Conf. IEEE/EMBS, Chicago, 1997,
pp. 278-279.
[4] R. Bailón, L. Sörnmo, P. Laguna, "A robust method for ECG-based estimation of the respiratory
frequency during stress testing", IEEE Trans. Biomed. Eng., 53(7):1273-1285, 2006,
doi:10.1109/TBME.2006.871888.
[5] W. Kabsch, "A solution for the best rotation to relate two sets of vectors", Acta Cryst. A,
32(5):922-923, 1976, doi:10.1107/S0567739476001873.

Python twin of matlab/examples/ecg/example_vcg_loop_alignment.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset.ecg import peak_det_local_search, vcg_loop_alignment
from oset.generic import baseline_sliding_window

# %% [markdown]
# ## Data and preprocessing
# Channels 13 to 15 of sample record ecg_0008 (PTB Diagnostic ECG Database) are the Frank leads vx,
# vy, vz (X toward the subject's left, Y toward the feet, Z toward the back); $f_s$ = 1000 Hz. The
# whole record (115.2 s) is used, converted from ADC units to mV with the gain and offset of the
# sample file. The baseline is removed with a sliding median of 0.75 s followed by a moving average
# of 0.9 s (`baseline_sliding_window`). In the DFT domain, narrow bands of roughly +/-0.3 Hz around
# 50 Hz and its multiples up to 450 Hz are set to zero, with their mirror bins, to remove the
# powerline frequency and its harmonics. (The legacy version of this example also set the bins below
# 0.5 Hz to zero. On this record, whose two ends do not match, that created transients at both ends,
# and the first and last beats then showed large residuals and rotations.)
# %%
rec = load_sample("ecg_0008")
fs = float(rec["fs"])  # Hz
leads = np.arange(12, 15)  # vx, vy, vz
gain = rec["adc_gain"].ravel()[leads, None]  # ADC units per mV
vcg = (rec["data"][leads].astype(float) - rec["adc_zero"].ravel()[leads, None]) / gain  # mV
baseline_median_win, baseline_mean_win = 0.75, 0.9  # s
vcg = vcg - baseline_sliding_window(baseline_sliding_window(vcg, round(baseline_median_win * fs), "md"),
                                    round(baseline_mean_win * fs), "mn")
powerline, half_band = 50.0, 0.3  # Hz
T = vcg.shape[1]
S = np.fft.fft(vcg, axis=1)
for i in range(1, 10):  # 50 Hz and its harmonics up to 450 Hz
    k = np.arange(int(np.floor((i * powerline - half_band) * T / fs)),
                  int(np.ceil((i * powerline + half_band) * T / fs)) + 1)
    S[:, k - 1] = 0
    S[:, T - k + 1] = 0
vcg = np.real(np.fft.ifft(S, axis=1))
t = np.arange(T) / fs  # s
lead_names = ["vx", "vy", "vz"]

# %% [markdown]
# ## R-peaks and segments
# The R-peaks are the local maxima of the vector magnitude $\|v(t)\|$ found by
# `peak_det_local_search`, started from an expected heart rate of 1 Hz and refined in a second round
# from the median RR interval. Around each R-peak, the segment $Y$ is the QRS complex: $N$ = 100
# samples (100 ms, from 50 ms before to 49 ms after the R-peak). The shifts are searched up to
# $\Delta$ = 10 samples (10 ms) on each side, so each window spans $N + 2\Delta$ = 120 samples.
#
# **Figure: R-peaks and segments.** Five seconds of the three leads and of the vector magnitude, with
# the detected R-peaks (dots), the segments $Y$ (dark bands) and the margins of the shift search
# (light bands). Every beat is detected once, on the R wave.
# %%
hr_guess = 1.0  # Hz, expected heart rate for the first detection round
mag = np.sqrt(np.sum(vcg ** 2, axis=0))  # mV
_, rpeaks = peak_det_local_search(mag, hr_guess / fs, 1, 2)
seg_len = round(0.100 * fs)  # samples (100 ms, the QRS complex)
max_shift = round(0.010 * fs)  # samples (10 ms)
num_beats = len(rpeaks)
rr = np.diff(rpeaks) / fs  # s
print(f"{num_beats} R-peaks in {T / fs:.1f} s; RR from {rr.min():.3f} to {rr.max():.3f} s "
      f"(mean heart rate {1 / rr.mean():.3f} Hz)")
excerpt = (10.0, 15.0)  # s
z = (t >= excerpt[0]) & (t < excerpt[1])
fig, axs = plt.subplots(4, 1, figsize=(14, 8), sharex=True)
for i, ax in enumerate(axs):
    y = vcg[i] if i < 3 else mag
    ax.plot(t[z], y[z], "k", linewidth=0.8)
    for r in rpeaks[(t[rpeaks] >= excerpt[0]) & (t[rpeaks] < excerpt[1])]:
        s0 = r - seg_len // 2
        ax.axvspan(t[s0 - max_shift], t[s0 + seg_len + max_shift - 1], color="tab:orange", alpha=0.15, lw=0)
        ax.axvspan(t[s0], t[s0 + seg_len - 1], color="tab:orange", alpha=0.4, lw=0)
        ax.plot(t[r], y[r], "o", color="tab:red", markersize=4)
    ax.set_ylabel(f"{(lead_names + ['|v|'])[i]} (mV)")
    ax.grid(True)
axs[-1].set_xlabel("time (s)")
axs[0].set_title("Frank leads and vector magnitude: R-peaks (dots), segments (dark), shift margins (light)")
fig.tight_layout()
plt.show()

# %% [markdown]
# ## Alignment
# `vcg_loop_alignment` aligns every segment with the reference, here its default: the mean of all
# the windows. The first fit is the unconstrained estimator of [1], whose aligned loops are shown
# below. The second constrains $Q$ to a proper rotation ($\det Q = +1$, [5]) and gives the rotation
# angles. The alignment is a single pass against this fixed reference; the multipass alignment of
# [1] (the reference recomputed from the aligned loops) is not used.
#
# On this record no unconstrained $\hat Q$ is a reflection, so the two fits coincide. In the legacy
# version of this example, the segments were centered on small local maxima of vx rather than on the
# R-peaks, and 77 of its 104 unconstrained $\hat Q$ had $\det Q = -1$: the best orthonormal fit
# between dissimilar segments was a reflection. The shift is quantized to the sampling period: at
# 1 kHz, $\hat\tau$ takes only a few values, and [1] notes in its abstract that 1 kHz is too low a
# sampling rate for an accurate time synchronization.
# %%
aligned, tau, alpha, Q, residual, _, _ = vcg_loop_alignment(vcg, rpeaks, seg_len, max_shift)
_, tau_p, alpha_p, Q_p, residual_p, theta, euler = vcg_loop_alignment(vcg, rpeaks, seg_len, max_shift,
                                                                      None, True)
valid = np.isfinite(tau)
reflections = int(np.sum(np.linalg.det(np.moveaxis(Q[:, :, valid], 2, 0)) < 0))
reflections_proper = int(np.sum(np.linalg.det(np.moveaxis(Q_p[:, :, valid], 2, 0)) < 0))
print(f"det Q = -1: {reflections} of {int(valid.sum())} beats (unconstrained, [1]); "
      f"{reflections_proper} (proper rotation, [5])")
print(f"tau from {np.nanmin(tau_p) / fs * 1e3:.0f} to {np.nanmax(tau_p) / fs * 1e3:.0f} ms; "
      f"alpha from {np.nanmin(alpha_p):.3f} to {np.nanmax(alpha_p):.3f}; "
      f"theta median {np.degrees(np.nanmedian(theta)):.2f} deg "
      f"(from {np.degrees(np.nanmin(theta)):.2f} to {np.degrees(np.nanmax(theta)):.2f} deg)")

# %% [markdown]
# ## The loops before and after the alignment
# The segments before the alignment are the central $N$ samples of the cut windows. The aligned
# segments are each window mapped onto the reference with the inverse of its estimated
# transformation, $(1/\hat\alpha) \hat Q^T \tilde Y J_{-\hat\tau}$ (the dual form of [1], eqs. 18
# and 22). The planar projections use the frontal, transverse and sagittal planes, with Y (inferior)
# pointing down as in the clinical display. The 3-D view looks along the normal of the principal
# plane of the mean aligned loop (its third principal direction), so that the loops are seen
# face-on.
#
# **Figure: the QRS loops of all the beats, before (top) and after (bottom) the alignment.** Same
# axis limits and equal scaling in every panel (every axis spans the same range, centered on the
# loops). At this scale the bundle of loops is thin, before and after; the next figure zooms in.
# %%
before = np.stack([vcg[:, r - seg_len // 2:r - seg_len // 2 + seg_len] for r in rpeaks[valid]], axis=2)
after = aligned[:, :, valid]
mean_loop = after.mean(axis=2)
normal = np.linalg.svd(mean_loop)[0][:, 2]
normal = normal * np.sign(normal[np.argmax(np.abs(normal))])  # sign convention: largest component > 0
both = np.concatenate([before, after], axis=2).reshape(3, -1)
centre = (both.max(axis=1) + both.min(axis=1)) / 2  # mV, per axis
half = 0.55 * np.max(both.max(axis=1) - both.min(axis=1))  # mV, common half-range of every axis
planes = [("frontal", 0, 1), ("transverse", 0, 2), ("sagittal", 2, 1)]
fig = plt.figure(figsize=(18, 9))
for row, (name, loops) in enumerate([("before alignment", before), ("after alignment", after)]):
    for col, (pname, a, b) in enumerate(planes):
        ax = fig.add_subplot(2, 4, 4 * row + col + 1)
        ax.plot(loops[a], loops[b], linewidth=0.4, color="tab:blue", alpha=0.5)
        ax.set_xlim(centre[a] - half, centre[a] + half)
        ax.set_ylim(centre[b] - half, centre[b] + half)
        ax.set_aspect("equal")
        if b == 1:
            ax.invert_yaxis()
        ax.set_xlabel(f"{'XYZ'[a]} (mV)")
        ax.set_ylabel(f"{'XYZ'[b]} (mV)")
        ax.grid(True)
        ax.set_title(f"{name}, {pname} plane")
    ax = fig.add_subplot(2, 4, 4 * row + 4, projection="3d")
    ax.plot(loops[0].ravel("F"), loops[1].ravel("F"), loops[2].ravel("F"), linewidth=0.4, color="tab:blue",
            alpha=0.5)
    ax.set_xlim(centre[0] - half, centre[0] + half)
    ax.set_ylim(centre[1] - half, centre[1] + half)
    ax.set_zlim(centre[2] - half, centre[2] + half)
    ax.set_box_aspect((1, 1, 1))
    ax.set_proj_type("ortho")
    ax.view_init(elev=np.degrees(np.arcsin(normal[2])), azim=np.degrees(np.arctan2(normal[1], normal[0])))
    ax.set_xlabel("X (mV)")
    ax.set_ylabel("Y (mV)")
    ax.set_zlabel("Z (mV)")
    ax.set_title(f"{name}, 3-D, face-on")
fig.tight_layout()
plt.show()

# %% [markdown]
# **Figure: close-up of the far end of the QRS loops, in the plane of the loop.** The loops are
# projected on the first two principal directions $u_1$, $u_2$ of the mean aligned loop (the face-on
# view of the previous figure), and only the 20 ms around the R-peak are shown, where the loop is
# the farthest from the origin. Same axis limits and equal scaling in both panels. Before the
# alignment the loops fan out, and after it they form a narrower bundle.
# %%
apex_half = round(0.010 * fs)  # samples (10 ms on each side of the R-peak)
apex = np.arange(seg_len // 2 - apex_half, seg_len // 2 + apex_half + 1)  # samples of the segment
basis = np.linalg.svd(mean_loop)[0][:, :2]
basis = basis * np.sign(basis[np.argmax(np.abs(basis), axis=0), [0, 1]])  # largest component > 0
proj = [np.einsum("lc,lnk->cnk", basis, loops[:, apex, :]) for loops in (before, after)]
pts = np.concatenate([p.reshape(2, -1) for p in proj], axis=1)
pc = (pts.max(axis=1) + pts.min(axis=1)) / 2  # mV
ph = 0.55 * np.max(pts.max(axis=1) - pts.min(axis=1))  # mV
fig, axs = plt.subplots(1, 2, figsize=(14, 6.5))
for ax, p, name in zip(axs, proj, ["before alignment", "after alignment"]):
    ax.plot(p[0], p[1], linewidth=0.6, color="tab:blue", alpha=0.5)
    ax.set_xlim(pc[0] - ph, pc[0] + ph)
    ax.set_ylim(pc[1] - ph, pc[1] + ph)
    ax.set_aspect("equal")
    ax.set_xlabel("$u_1$ (mV)")
    ax.set_ylabel("$u_2$ (mV)")
    ax.grid(True)
    ax.set_title(f"{name}: the 20 ms around the R-peak, in the plane of the loop")
fig.tight_layout()
plt.show()

# %% [markdown]
# ## Variability across beats, per lead
# The standard deviation across beats of each sample of the segment, before and after the alignment,
# as in Fig. 1(c) of [1]. The ratio of the mean standard deviations (after / before) is printed per
# lead; on its data, [1] reports in its abstract a reduction of the morphologic variability by a
# factor of 0.53.
#
# **Figure: standard deviation across beats, per lead.** Top, the average beat of each lead, with the QRS
# segment shaded; middle, the average QRS complex (after the alignment) in this segment; bottom, on the same
# time axis, the standard deviation across beats. The alignment lowers the spread most where the loop is
# large, from about 20 ms before to 25 ms after the R-peak, and most of all in vx. At both ends of the
# segment the spread is the noise floor of each lead (about 20 uV in vy), which no alignment can remove, and
# in places it rises slightly after the alignment.
# %%
sd_before = np.std(before, axis=2, ddof=1)  # mV
sd_after = np.std(after, axis=2, ddof=1)  # mV
seg_ms = (np.arange(seg_len) - seg_len // 2) / fs * 1e3  # ms from the R-peak
beat_off = np.arange(-round(0.300 * fs), round(0.500 * fs) + 1)  # samples, a full beat
full_beats = [r for r in rpeaks[valid] if r + beat_off[0] >= 0 and r + beat_off[-1] < T]
avg_beat = np.mean([vcg[:, r + beat_off] for r in full_beats], axis=0)  # mV
fig, axs = plt.subplots(3, 3, figsize=(16, 10.5), sharey="row")
for i, ax in enumerate(axs[2]):
    axs[0, i].plot(beat_off / fs * 1e3, avg_beat[i], "k", linewidth=1)
    axs[0, i].axvspan(seg_ms[0], seg_ms[-1], color="tab:orange", alpha=0.3, lw=0)
    axs[0, i].set_title(f"{lead_names[i]}: average beat (shaded: the QRS segment)")
    axs[1, i].plot(seg_ms, mean_loop[i], "k", linewidth=1.5)
    axs[1, i].set_title(f"{lead_names[i]}: average QRS complex")
    axs[1, i].sharex(ax)
    ax.plot(seg_ms, sd_before[i], "tab:red", label="before alignment")
    ax.plot(seg_ms, sd_after[i], "tab:blue", label="after alignment")
    ax.set_title(f"{lead_names[i]}: standard deviation across beats")
    for a in axs[:, i]:
        a.set_xlabel("time from the R-peak (ms)")
        a.grid(True)
    print(f"{lead_names[i]}: mean SD {sd_before[i].mean() * 1e3:.1f} uV before, {sd_after[i].mean() * 1e3:.1f} uV "
          f"after (ratio {sd_after[i].mean() / sd_before[i].mean():.2f})")
axs[0, 0].set_ylabel("amplitude (mV)")
axs[1, 0].set_ylabel("amplitude (mV)")
axs[2, 0].set_ylabel("SD across beats (mV)")
axs[2, 1].legend()
fig.tight_layout()
plt.show()

# %% [markdown]
# ## The per-beat parameters
# The proper-rotation fit gives, per beat, the rotation angle $\theta = \arccos((\mathrm{tr}\,Q - 1)
# / 2)$ of $\hat Q$ and its angles $\varphi_x$, $\varphi_y$, $\varphi_z$ about the X, Y and Z axes
# ($Q = R_x(\varphi_x) R_y(\varphi_y) R_z(\varphi_z)$, see the help of `vcg_loop_alignment`). It also
# gives the scale $\hat\alpha$ (unitless), the shift $\hat\tau$ (samples; here 1 sample = 1 ms) and
# the residual (mV).
#
# **Figure: the per-beat parameters over the whole record, against the beat index.** The rotation is
# small (a few degrees) and the scale stays within a few percent of 1, but neither is constant: the
# scale and the angles oscillate with a period of about three beats, and the shift is mostly 0, with
# isolated beats at +/-1 ms. These series, and their spread, are the beat-to-beat variability
# markers.
# %%
beat = np.arange(1, num_beats + 1)
euler_colors = ["tab:blue", "tab:orange", "tab:green"]
fig, axs = plt.subplots(5, 1, figsize=(14, 12), sharex=True)
axs[0].plot(beat, np.degrees(theta), ".-", color="k")
axs[0].set_ylabel(r"$\theta$ (deg)")
for i, color in enumerate(euler_colors):
    axs[1].plot(beat, np.degrees(euler[i]), ".-", color=color, label=rf"$\varphi_{'xyz'[i]}$")
axs[1].set_ylabel("angle (deg)")
axs[1].legend(ncol=3, loc="upper right")
axs[2].plot(beat, alpha_p, ".-", color="k")
axs[2].set_ylabel(r"$\alpha$ (unitless)")
axs[3].plot(beat, tau_p / fs * 1e3, ".-", color="k")
axs[3].set_ylabel(r"$\tau$ (ms)")
axs[4].plot(beat, residual_p, ".-", color="k")
axs[4].set_ylabel("residual (mV)")
axs[4].set_xlabel("beat index")
for ax in axs:
    ax.grid(True)
axs[0].set_title("per-beat parameters of the alignment (proper rotation)")
fig.tight_layout()
plt.show()

# %% [markdown]
# ## A respiratory rhythm in the per-beat parameters
# The record has no respiration signal, so the respiratory rhythm is looked for in the series
# themselves. Each series, sampled at the R-peak times, is interpolated linearly on a uniform grid of
# 4 Hz, its mean is removed, and its periodogram is computed with a Hann window. The series are
# sampled once per beat, so only frequencies below half the mean heart rate (dashed line) are
# meaningful. The frequency of the largest peak of each series in the band 0.1 to 0.5 Hz is printed.
# The respiratory frequency is taken as the peak of the mean of the normalized spectra of
# $\varphi_x$, $\varphi_y$, $\varphi_z$ and $\alpha$. It is consistent with a respiratory rate, but
# without a respiration reference it is not verified on this record. The rotation angle $\theta$ is
# left out: it is a magnitude ($\theta \ge 0$), so a rotation that swings to both sides once per
# breath makes $\theta$ oscillate twice per breath. That frequency, about 0.71 Hz, is above half the
# heart rate, and the once-per-beat sampling folds it to the heart rate minus it, about 0.26 Hz.
#
# **Figure: spectra of the per-beat parameters.** Each spectrum is normalized to its maximum. The
# angles about the X and Y axes, the scale and the shift share a peak near 0.36 Hz (about 21 breaths
# per minute). $\theta$ and $\varphi_z$ peak near 0.26 Hz, and the RR series (bottom right, for
# comparison) peaks at a lower frequency.
# %%
fs_series = 4.0  # Hz, uniform grid of the interpolated series
resp_band = (0.1, 0.5)  # Hz, band searched for the respiratory peak
t_beat = t[rpeaks]  # s
grid = t_beat[0] + np.arange(int(np.floor((t_beat[-1] - t_beat[0]) * fs_series)) + 1) / fs_series  # s
f = np.arange(len(grid) // 2 + 1) * fs_series / len(grid)  # Hz
band = (f >= resp_band[0]) & (f <= resp_band[1])
series_names = ["theta", "phi_x", "phi_y", "phi_z", "alpha", "tau", "residual", "RR"]
series = [theta, euler[0], euler[1], euler[2], alpha_p, tau_p, residual_p, np.append(rr, np.nan)]


def interpolated(x):
    """A per-beat series interpolated linearly on the uniform grid (NaN beats left out), held constant
    beyond the first and last valid beats."""
    ok = np.isfinite(x)
    return np.interp(grid, t_beat[ok], x[ok])


def spectrum(x):
    """Hann-windowed periodogram of a per-beat series interpolated on the grid, normalised to its maximum."""
    u = interpolated(x)
    u = u - u.mean()
    w = 0.5 - 0.5 * np.cos(2 * np.pi * np.arange(len(u)) / (len(u) - 1))
    p = np.abs(np.fft.rfft(u * w)) ** 2
    return p / p.max()


spectra = np.array([spectrum(x) for x in series])
f_peak = np.array([f[band][np.argmax(p[band])] for p in spectra])  # Hz
for name, fp in zip(series_names, f_peak):
    print(f"{name}: largest peak in {resp_band[0]} to {resp_band[1]} Hz at {fp:.3f} Hz")
mean_spectrum = spectra[1:5].mean(axis=0)  # phi_x, phi_y, phi_z, alpha
f_resp = f[band][np.argmax(mean_spectrum[band])]  # Hz
print(f"respiratory frequency (mean spectrum of phi_x, phi_y, phi_z and alpha): {f_resp:.3f} Hz "
      f"({60 * f_resp:.1f} per minute)")
fig, axs = plt.subplots(4, 2, figsize=(14, 10), sharex=True)
for k, ax in enumerate(axs.ravel("F")):
    ax.plot(f, spectra[k], "k", linewidth=1)
    ax.axvspan(*resp_band, color="tab:green", alpha=0.1, lw=0)
    ax.axvline(f_resp, color="tab:red", linewidth=1)
    ax.axvline(0.5 / rr.mean(), color="gray", linestyle="--", linewidth=1)
    ax.set_xlim(0, 0.7)
    ax.set_ylabel(f"{series_names[k]} (normalized)")
    ax.grid(True)
axs[-1, 0].set_xlabel("frequency (Hz)")
axs[-1, 1].set_xlabel("frequency (Hz)")
axs[0, 0].set_title("band searched (green), respiratory peak (red), half the mean heart rate (dashed)")
fig.tight_layout()
plt.show()

# %% [markdown]
# ## The respiratory component of the series
# On a 30 s excerpt, the series against time, with their respiratory-band component: the
# interpolated series band-passed in the DFT domain to the respiratory frequency +/- 0.05 Hz, added
# to the mean of the series.
#
# **Figure: 30 s of the per-beat parameters (dots) and their respiratory component (line).** The scale
# and the angle about the X axis follow their respiratory component closely, with about one cycle
# every three beats. The angles about the Y and Z axes follow it less, and the shift, quantized to
# 1 ms, only loosely.
# %%
resp_half_band = 0.05  # Hz
zoom = (0.0, 30.0)  # s


def resp_component(x):
    """The interpolated series band-passed to f_resp +/- resp_half_band, plus its mean."""
    u = interpolated(x)
    U = np.fft.fft(u - u.mean())
    fk = np.abs(np.fft.fftfreq(len(u), 1 / fs_series))
    U[np.abs(fk - f_resp) > resp_half_band] = 0
    return np.real(np.fft.ifft(U)) + u.mean()


zb = (t_beat >= zoom[0]) & (t_beat <= zoom[1])
zg = (grid >= zoom[0]) & (grid <= zoom[1])
panels = [("angle (deg)", [np.degrees(euler[i]) for i in range(3)], euler_colors),
          (r"$\alpha$ (unitless)", [alpha_p], ["k"]),
          (r"$\tau$ (ms)", [tau_p / fs * 1e3], ["k"])]
fig, axs = plt.subplots(3, 1, figsize=(14, 8), sharex=True)
for ax, (label, xs, colors) in zip(axs, panels):
    for i, (x, color) in enumerate(zip(xs, colors)):
        ax.plot(t_beat[zb], x[zb], "o", color=color, markersize=4,
                label=rf"$\varphi_{'xyz'[i]}$" if len(xs) == 3 else None)
        ax.plot(grid[zg], resp_component(x)[zg], color=color, linewidth=1.2)
    ax.set_ylabel(label)
    ax.grid(True)
axs[0].legend(ncol=3, loc="upper right")
axs[-1].set_xlabel("time (s)")
axs[0].set_title(f"per-beat parameters (dots) and their component at {f_resp:.3f} +/- {resp_half_band} Hz (line)")
fig.tight_layout()
plt.show()

# %% [markdown]
# ## Things to try
# A single beat as the reference instead of the average, or the multipass alignment of [1]
# (Sec. II-B); the legacy segmentation (peaks of vx above 1 ADC unit, 70-sample segments), to see
# the reflections of the unconstrained fit appear and the proper-rotation fit avoid them; the P or T
# loops instead of the QRS loop (another `seg_len` and other centers); a record upsampled before the
# alignment, to refine the quantized shift; the per-beat series of another record (ecg_0009 is
# another record of the same subject), as features to compare.
