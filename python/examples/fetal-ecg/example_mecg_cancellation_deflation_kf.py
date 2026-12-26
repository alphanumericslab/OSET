r"""Maternal ECG cancellation by deflation (PiCA + extended Kalman smoothing), fetal components and
their mean beats, and fetal ECG extraction by a second deflation.

**The problem.** On the abdomen of a pregnant woman, the fetal ECG is mixed with a maternal ECG
that is ten or more times larger, on every channel and with overlapping spectra, so neither
filtering nor a single projection separates them cleanly.

**Deflation** (Sameni, Jutten and Shamsollahi, 2010) removes the maternal ECG one dimension at a
time. The maternal ECG of a multichannel recording spans a few dimensions (about three for a dipole
heart model), and each iteration of `deflation_pica_den_kf` removes one of them:

1. *Find* the most maternal component: periodic component analysis (PiCA; Sameni, Jutten and
   Shamsollahi, 2008) with the maternal R-peaks gives the linear combination of the channels that
   is most periodic at the maternal rhythm.
2. *Estimate* the maternal ECG in that component only: an extended Kalman smoother (EKS) of the
   Gaussian-kernel ECG model (Sameni et al., 2007), whose state is driven by the maternal cardiac
   phase, tracks the maternal beats of the component.
3. *Remove* it: the estimate is subtracted from the component and the data are projected back to
   the channels.

Unlike discarding the component (as a plain subspace projection would), step 3 keeps the fetal ECG
and the noise of the component, which the maternal beat model does not follow. The next iteration
then finds the next most maternal component of what remains. After the maternal cancellation, the
fetal ECG is analyzed with JADE and PiCA (with the fetal R-peaks), and extracted by a second
deflation on the fetal R-peaks.

**What to look for.** On an abdominal channel, the maternal QRS complexes shrink with each
iteration while the fetal beats stay, including a fetal beat hidden under a maternal QRS. The
convergence figure measures what remains of the maternal ECG on each channel: the RMS of its
maternal-synchronous average beat, relative to its value before the cancellation (about 0.1 to 0.5
after two iterations, printed below). Two iterations remove most, but not all, of the maternal ECG:
a maternal residual remains, largest on channel 4. A third iteration removes a little more. Both
decompositions of the canceled data concentrate the fetal beat in two components: PiCA, which
ranks the components by their periodicity with the fetal R-peaks, puts them among its first, whereas in JADE
they have to be found by inspection.

References:

- R. Sameni, C. Jutten and M. B. Shamsollahi, "A deflation procedure for subspace decomposition,"
  IEEE Transactions on Signal Processing 58(4): 2363-2374, 2010, doi:10.1109/TSP.2009.2037353.
- R. Sameni, C. Jutten and M. B. Shamsollahi, "Multichannel electrocardiogram decomposition using
  periodic component analysis," IEEE Transactions on Biomedical Engineering 55(8): 1935-1940, 2008,
  doi:10.1109/TBME.2008.919714.
- R. Sameni, M. B. Shamsollahi, C. Jutten and G. D. Clifford, "A nonlinear Bayesian filtering
  framework for ECG denoising," IEEE Transactions on Biomedical Engineering 54(12): 2172-2185, 2007,
  doi:10.1109/TBME.2007.897817.

Python twin of matlab/examples/fetal-ecg/example_mecg_cancellation_deflation_kf.m.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset.bss import deflation_pica_den_kf, jade_r, pica
from oset.ecg import avg_beat_calculator_phase_domain, phase_calculator
from oset.ecg.peak_detection import peak_det_likelihood
from oset.generic.filters import lp_filter_zero_phase

# %% [markdown]
# ## Data and maternal R-peaks
# The 8 channels of the DaISy recording (channels 1-5 abdominal, 6-8 thoracic; 250 Hz; the
# amplitude units are not documented). The maternal R-peaks drive both PiCA and the EKS phase, so
# they are detected where the maternal ECG dominates: on the thoracic channel 8, after baseline
# wander removal (zero-phase lowpass at 0.7 Hz subtracted), with `peak_det_likelihood` and these
# settings: `filter_type` 'WAVELET' (the QRS-band wavelet details, its filter for raw ECG) and
# `PEAK_SIGN` 'AUTO' (the R-peak polarity is taken from the data). On an abdominal channel the same
# detector also takes a fetal beat for a maternal one. The beat models of the deflation start their
# Gaussian kernels at the prominent extrema of the mean beat (non-interactive fit).
# %%
rec = load_sample("fetal_ecg_0001")
data, fs = rec["data"], rec["fs"]
nch = data.shape[0]
time = np.arange(data.shape[1]) / fs
fitter = {"init_phases": "extrema"}  # kernels at the prominent extrema of the mean beats
mref = data[7] - lp_filter_zero_phase(data[7], 0.7 / fs)
_, _, mind, _ = peak_det_likelihood(
    mref, fs, {"filter_type": "WAVELET", "PEAK_SIGN": "AUTO"}
)  # consensus R-peaks
mpeaks = np.zeros(data.shape[1])
mpeaks[mind] = 1  # impulse train at the maternal R-peaks
mphase, _ = phase_calculator(mpeaks)
print(f"{len(mind)} maternal R-peaks, median RR {1000 * np.median(np.diff(mind)) / fs:.0f} ms")
zoom = time <= 4  # the excerpt of the figures (s)
ab = 0  # abdominal channel 1, the channel of the figures

# %% [markdown]
# ## The abdominal mixture
# **Figure: the abdominal mixture with the maternal R-peaks, 0 to 4 s.** The large deflections are
# the maternal QRS complexes (marked); the small regular ones between them are the fetal beats.
# %%
x0 = data[ab] - lp_filter_zero_phase(data[ab], 0.7 / fs)  # baseline removed for display
zm = mind[time[mind] <= 4]
plt.figure(figsize=(14, 4))
plt.plot(time[zoom], x0[zoom], "k", linewidth=0.8, label="abdominal channel 1")
plt.plot(time[zm], x0[zm], "rv", markersize=8, label="maternal R-peaks (channel 8)")
plt.xlabel("time (s)")
plt.ylabel("amplitude (units not documented)")
plt.title("Abdominal mixture: maternal ECG (large) and fetal ECG (small)")
plt.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
plt.grid(True)
plt.tight_layout()
plt.show()

# %% [markdown]
# ## Maternal ECG cancellation, iteration by iteration
# One, two and three deflation iterations on the maternal R-peaks (the example keeps two, `data2`,
# for the rest). The mean beat has `fs` phase bins (one per sample at 60 beats per minute, finer
# than the 250 Hz sampling at the maternal rate); the baseline below 0.7 Hz is removed before the
# deflation and added back after it; the EKS windows are 0.5 s (innovation monitoring) and 3 s
# (observation covariance adaptation, inactive here: no adaptation rate is given).
# %%
outs = [data]
crit = None
for itr in (1, 2, 3):
    out, crit = deflation_pica_den_kf(data, itr, mpeaks, int(fs), 0.7, fs, fitter, 0.5, 3)
    outs.append(out)
data2 = outs[2]
print("Periodicity criterion of the component removed at each iteration:", np.round(crit, 3))

# %% [markdown]
# ## Iterations on one channel
# **Figure: abdominal channel 1 after 0 to 3 iterations, on the same amplitude scale.** Each
# iteration removes part of the maternal QRS complexes; the fetal beats keep their amplitude.
# %%
fig, axs = plt.subplots(4, 1, figsize=(14, 10), sharex=True, sharey=True)
for k, ax in enumerate(axs):
    y = outs[k][ab] - lp_filter_zero_phase(outs[k][ab], 0.7 / fs)
    ax.plot(time[zoom], y[zoom], "k" if k == 0 else "tab:blue", linewidth=0.8)
    for r in zm:
        ax.axvline(time[r], color="r", linewidth=0.6, linestyle=":")
    ax.set_title(
        [
            "mixture (before the cancellation)",
            "after 1 iteration",
            "after 2 iterations",
            "after 3 iterations",
        ][k]
    )
    ax.set_ylabel("amplitude (a.u.)")
    ax.grid(True)
axs[-1].set_xlabel("time (s); dotted lines: maternal R-peaks")
fig.tight_layout()
plt.show()


# %% [markdown]
# ## Convergence
# What remains of the maternal ECG on each channel: the RMS of its maternal-synchronous average beat
# (`avg_beat_calculator_phase_domain` with the maternal phase and 100 phase bins, fewer than the
# about 185 samples of a maternal beat, so that no bin is empty), relative to the mixture.
#
# **Figure: the maternal residual of each channel after 0 to 3 iterations.** Most of the maternal
# ECG goes in the first two iterations; the third removes little more, and some maternal residual
# remains, most on channel 4.
# %%
def maternal_rms(x):
    """RMS of the maternal-synchronous average beat of each channel."""
    return np.array(
        [np.sqrt(np.mean(avg_beat_calculator_phase_domain(c, mphase, 100, 1)[0] ** 2)) for c in x]
    )


rel = np.array([maternal_rms(o) for o in outs]) / maternal_rms(data)
for k in range(1, 4):
    print(
        f"After {k} iteration(s), maternal average-beat RMS relative to the mixture:",
        np.round(rel[k], 2),
    )
plt.figure(figsize=(14, 5))
for c in range(nch):
    plt.plot(
        range(4),
        rel[:, c],
        "o-" if c < 5 else "s--",
        label=f"channel {c + 1} ({'abdominal' if c < 5 else 'thoracic'})",
    )
plt.xticks(range(4))
plt.ylim(0, 1.05)
plt.xlabel("deflation iterations")
plt.ylabel("maternal average-beat RMS (relative to the mixture)")
plt.title("Convergence of the maternal ECG cancellation")
plt.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
plt.grid(True)
plt.tight_layout()
plt.show()

# %% [markdown]
# ## All channels before and after
# **Figure: all channels before and after two iterations, 0 to 4 s.** The maternal ECG is removed on
# the abdominal channels, where the fetal beats appear; on the thoracic channels 6 to 8, which carry
# little fetal ECG, a small maternal residual and noise remain.
# %%
fig, axs = plt.subplots(nch, 1, figsize=(14, 18), sharex=True)
for c, ax in enumerate(axs):
    b = data[c] - lp_filter_zero_phase(data[c], 0.7 / fs)
    a = data2[c] - lp_filter_zero_phase(data2[c], 0.7 / fs)
    ax.plot(time[zoom], b[zoom], color="0.7", linewidth=0.8, label="mixture")
    ax.plot(time[zoom], a[zoom], "tab:blue", linewidth=0.8, label="after 2 iterations")
    ax.set_ylabel(f"ch {c + 1}")
    ax.grid(True)
axs[0].legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
axs[0].set_title("All channels before and after the maternal ECG cancellation (amplitudes in a.u.)")
axs[-1].set_xlabel("time (s)")
fig.tight_layout()
plt.show()

# %% [markdown]
# ## Fetal R-peaks on the residual
# The fetal R-peaks are detected on channel 1 after the cancellation (baseline removed, zero-phase
# lowpass at 1.5 Hz subtracted), with `peak_det_likelihood`: `min_peak_distance` 0.15 s (fetal RR
# intervals stay above 0.3 s, so two fetal beats cannot fall in one window; the default, 0.2 s, is
# set for adult heart rates) and the settings of the maternal detection.
#
# **Figure: the fetal R-peaks on the canceled abdominal channel, 0 to 4 s.** The maternal QRS
# complexes (dotted lines) are gone and every fetal beat is detected.
# %%
fref = data2[ab] - lp_filter_zero_phase(data2[ab], 1.5 / fs)
_, _, find_, _ = peak_det_likelihood(
    fref, fs, {"filter_type": "WAVELET", "PEAK_SIGN": "AUTO", "min_peak_distance": 0.15}
)
fpeaks = np.zeros(data.shape[1])
fpeaks[find_] = 1
fphase, _ = phase_calculator(fpeaks)
print(f"{len(find_)} fetal R-peaks, median RR {1000 * np.median(np.diff(find_)) / fs:.0f} ms")
zf = find_[time[find_] <= 4]
plt.figure(figsize=(14, 4))
plt.plot(
    time[zoom], fref[zoom], "tab:blue", linewidth=0.8, label="channel 1 after the cancellation"
)
plt.plot(time[zf], fref[zf], "g^", markersize=8, label="fetal R-peaks")
for r in zm:
    plt.axvline(time[r], color="r", linewidth=0.6, linestyle=":")
plt.xlabel("time (s); dotted lines: maternal R-peaks")
plt.ylabel("amplitude (units not documented)")
plt.title("Fetal ECG on the abdominal channel after the maternal ECG cancellation")
plt.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
plt.grid(True)
plt.tight_layout()
plt.show()

# %% [markdown]
# ## A fetal beat under a maternal QRS
# **Figure: the maternal beat whose QRS overlaps a fetal beat, before and after.** Top, about 3 s of the
# channel with the maternal (red) and fetal (green) R-peaks; bottom, the shaded 0.5 s around the maternal
# QRS. In the mixture (gray) the fetal QRS (green line) sits on the onset of the maternal QRS (red line);
# after the cancellation (blue) the maternal QRS is gone, apart from a small residual, and the fetal beat
# keeps its amplitude: the maternal beat model removed the maternal waveform, not the fetal one.
# %%
pairs = [
    (f, m) for f in find_ for m in mind if abs(f - m) < 0.04 * fs
]  # fetal R-peaks within 40 ms of a maternal one
f_ov, m_ov = pairs[0]
print(
    f"Fetal R-peak at {time[f_ov]:.3f} s, {1000 * (f_ov - m_ov) / fs:.0f} ms from the maternal R-peak"
)
w = np.arange(m_ov - int(0.25 * fs), m_ov + int(0.25 * fs) + 1)
wide = np.arange(m_ov - int(1.5 * fs), m_ov + int(1.5 * fs) + 1)  # 3 s: several beats
fig, axs = plt.subplots(2, 1, figsize=(14, 8.5))
for ax, ww, lw in ((axs[0], wide, 1.0), (axs[1], w, 1.5)):
    ax.plot(time[ww], x0[ww], color="0.6", linewidth=lw, label="mixture")
    ax.plot(time[ww], fref[ww], "tab:blue", linewidth=lw, label="after 2 iterations")
    ax.set_xlim(time[ww[0]], time[ww[-1]])
    ax.set_xlabel("time (s)")
    ax.set_ylabel("amplitude (a.u.)")
    ax.grid(True)
top = 1.15 * np.max(np.abs(x0[wide]))  # the markers are above the traces
for rp, mk, name in ((mind, "rv", "maternal R-peaks"), (find_, "g^", "fetal R-peaks")):
    rp = rp[(rp >= wide[0]) & (rp <= wide[-1])]
    axs[0].plot(time[rp], np.full(len(rp), top), mk, markersize=8, label=name)
axs[0].axvspan(time[w[0]], time[w[-1]], color="tab:blue", alpha=0.1, linewidth=0)
axs[0].set_title("Maternal and fetal beats (shaded: the zoom)")
axs[1].axvline(time[m_ov], color="r", linestyle=":", label="maternal R-peak")
axs[1].axvline(time[f_ov], color="g", linestyle="--", label="fetal R-peak")
axs[1].set_title("The fetal beat under the maternal QRS")
for ax in axs:
    ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
fig.suptitle("A fetal beat hidden under a maternal QRS survives the cancellation")
fig.tight_layout()
plt.show()

# %% [markdown]
# ## Fetal components and their mean beats
# JADE and PiCA (on the fetal R-peaks) of the canceled data, and the fetal-synchronous mean beat of
# each component (fs/2 phase bins). The share of the component power that is fetal-synchronous (the
# power of its mean fetal beat over its power) tells which components carry the fetal ECG.
# %%
s1 = jade_r(data2) @ data2
s2 = pica(data2, fpeaks)[0]
bins = int(fs / 2)
fECGmean1 = np.array([avg_beat_calculator_phase_domain(c, fphase, bins, 1)[0] for c in s1])
fECGmean2 = np.array([avg_beat_calculator_phase_domain(c, fphase, bins, 1)[0] for c in s2])
share1 = np.mean(fECGmean1**2, axis=1) / np.var(s1, axis=1)
share2 = np.mean(fECGmean2**2, axis=1) / np.var(s2, axis=1)
print("Fetal-synchronous power share, JADE components:", np.round(share1, 2))
print("Fetal-synchronous power share, PiCA components:", np.round(share2, 2))

# %% [markdown]
# ## Mean fetal beats
# **Figure: the mean fetal beat of each component, JADE (left) and PiCA (right).** In both, two
# components carry a clear fetal beat (the largest shares printed above); PiCA ranks them among its
# first three.
# %%
fig, axs = plt.subplots(1, 2, figsize=(14, 5), sharey=True)
ph = np.linspace(-np.pi, np.pi, bins, endpoint=False)
for ax, m, title in ((axs[0], fECGmean1, "JADE"), (axs[1], fECGmean2, "PiCA")):
    for i in range(nch):
        ax.plot(ph, m[i] / np.abs(m).max(), linewidth=2, label=f"component {i + 1}")
    ax.set_xlabel("fetal cardiac phase (rad; 0 at the fetal R-peak)")
    ax.set_title(f"Mean fetal beats of the {title} components")
    ax.grid(True)
axs[0].set_ylabel("normalized amplitude")
axs[1].legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
fig.tight_layout()
plt.show()

# %% [markdown]
# ## Fetal ECG extraction
# One deflation iteration on the fetal R-peaks estimates the fetal ECG subspace, with the same
# settings as the maternal iterations.
#
# **Figure: the canceled data and the extracted fetal ECG on the abdominal channels, 0 to 4 s.**
# The second deflation keeps the fetal beats and removes most of the noise between them.
# %%
fetal_ecg = data2 - deflation_pica_den_kf(data2, 1, fpeaks, int(fs), 0.7, fs, fitter, 0.5, 3)[0]
fig, axs = plt.subplots(5, 1, figsize=(14, 11.5), sharex=True)
for c, ax in enumerate(axs):
    a = data2[c] - lp_filter_zero_phase(data2[c], 0.7 / fs)
    ax.plot(
        time[zoom], a[zoom], color="0.6", linewidth=0.8, label="after the maternal cancellation"
    )
    ax.plot(
        time[zoom], fetal_ecg[c, zoom], "tab:red", linewidth=1, label="fetal ECG (second deflation)"
    )
    ax.set_ylabel(f"ch {c + 1}")
    ax.grid(True)
axs[0].legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
axs[0].set_title("Fetal ECG extracted by a second deflation (amplitudes in a.u.)")
axs[-1].set_xlabel("time (s)")
fig.tight_layout()
plt.show()

# %% [markdown]
# ## Things to try
# Maternal R-peaks of an abdominal channel instead of the thoracic one (the detector then takes a
# fetal beat for a maternal one), a different number of phase bins, or an observation covariance
# adaptation rate (`gamma`, with the 3 s window above).
