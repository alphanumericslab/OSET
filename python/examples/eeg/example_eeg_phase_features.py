r"""Robust EEG phase: low-amplitude analytic signal epochs, zero-pole perturbed filters, and phase
features (instantaneous frequency, phase shift and locking events, phase locking value).

Phase-based EEG features (the instantaneous frequency, phase differences between channels, phase
shift and phase locking events, the phase locking value) all start from the analytic signal of a
narrowband EEG component. Seraj and Sameni [1] showed that many of the phase jumps reported in
EEG studies have no cerebral origin: they occur where the instantaneous envelope of the band is
low, the low-amplitude analytic signal (LAAS) epochs, where the analytic signal passes close to
the origin and its angle is dominated by the background activity and by the details of the
filter. The statistical framework of [2] explains why: at a low envelope, the phase of a rhythm
in background noise tends to a uniform distribution.

The remedy proposed in [1] is a Monte Carlo estimate, the zero-pole perturbation method (Z-PPP,
`phase_est_zppp`): the band is extracted with a zero-phase elliptic IIR lowpass prototype applied
to the frequency-shifted EEG, the zeros and poles of the prototype are moved slightly and at
random to build an ensemble of filters that are all acceptable designs, and the phase is averaged
over the ensemble. A phase value that changes from one acceptable filter to another is not a
property of the EEG; the spread of the ensemble measures this uncertainty.

This example reproduces the main steps of that analysis with OSET on a Bonn EEG segment:

1. the EEG, its envelope and its instantaneous frequency around the alpha peak, with the LAAS
   epochs (Figure 1), and the analytic signal in the complex plane (Figure 2);
2. the perturbed prototype filters (Figure 3) and the ensemble of instantaneous frequencies that
   they give (Figure 4);
3. conventional versus Z-PPP frequencies for three filter widths (Figure 5), over all the bands
   from 1 to 30 Hz (Figure 6) and with added nonstationary EEG-like noise (Figure 7);
4. the phase locking value of two EEG channels (Fz and Pz of another recording) in sliding
   windows, from the conventional and the Z-PPP phase differences (Figure 8).

The functions shown are `phase_est_trad` (conventional), `phase_est_zppp` (Z-PPP),
`phase_features` (features of a phase sequence), `phase_features_single_ch` (estimation and
features of one signal) and `phase_features_multi_ch` (of two signals), with `eeg_gen_ar` for the
noise.

What to look for: the frequency jumps of the conventional estimate coincide with the LAAS epochs;
the members of the Z-PPP ensemble disagree there and agree elsewhere; the Z-PPP frequency is far
less sensitive to the filter width and to additive noise; the conventional phase locking value
drops at the envelope dips of the channels. Try another threshold `Th`, band `f0` or
number of perturbed filters.

References:

1. E. Seraj and R. Sameni, "Robust electroencephalogram phase estimation with applications in
   brain-computer interface systems," Physiological Measurement, vol. 38, no. 3, pp. 501-523, 2017.
   https://doi.org/10.1088/1361-6579/aa5bba
2. R. Sameni and E. Seraj, "A robust statistical framework for instantaneous electroencephalogram
   phase and frequency estimation and analysis," Physiological Measurement, vol. 38, no. 12,
   pp. 2141-2163, 2017. https://doi.org/10.1088/1361-6579/aa93a1
3. R. G. Andrzejak et al., "Indications of nonlinear deterministic and finite-dimensional
   structures in time series of brain electrical activity: dependence on recording region and
   brain state," Physical Review E, vol. 64, 061907, 2001 (the Bonn EEG database).
   https://doi.org/10.1103/PhysRevE.64.061907

Python twin of matlab/examples/eeg/example_eeg_phase_features.m (Bonn EEG database, set Z, and
the sample record eeg_ecg_0002).
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import ellip, ellipord, sosfreqz, zpk2sos

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset._compat import cplxpair, filtfilt_sos, movmean, prctile, rand
from oset.eeg import (
    eeg_gen_ar,
    phase_est_trad,
    phase_est_zppp,
    phase_features,
    phase_features_multi_ch,
    phase_features_single_ch,
)
from oset.generic.random import rng

# %% [markdown]
# ## Data and parameters
# Segment Z001 of the Bonn database [3] (set Z: surface EEG of a healthy volunteer, eyes open,
# 23.6 s at 173.61 Hz, in µV). The band of interest is the alpha peak of its spectrum, at 11 Hz (see
# example_eeg_phase_estimation). The conventional and the Z-PPP estimators use `WS` = 1 Hz: the band
# 11 $\pm$ 0.5 Hz is kept and the stopband starts at 11 $\pm$ 1 Hz. A phase shift event is a sample
# where the second difference of the phase exceeds `Th` = 0.02 rad per sample (a jump of the
# instantaneous frequency of 0.55 Hz from one sample to the next at this sampling rate). The LAAS
# epochs are where the envelope of the band is below its 20th percentile. The first and last 3 s
# (filter transients) are shaded in the plots and left out of the statistics.
# %%
rec = load_sample("eeg_0002")         # Bonn EEG database, set Z, segment Z001 (uV)
x, fs = rec["data"][0], rec["fs"]
N = len(x)
t = np.arange(N) / fs
f0 = 11              # band of interest (Hz): the alpha peak
WS = 1.0             # stopband edge of the band filters (Hz): passband f0 +/- WS/2
Th = 0.02            # phase shift event threshold (rad per sample)
laas_prctile = 20    # LAAS epochs: envelope below this percentile
guard = 3.0          # filter transients at each end (s)
keep = (t >= guard) & (t <= t[-1] - guard)


def runs(mask):
    """Start and end indexes of the runs of True of a boolean vector."""
    d = np.diff(np.concatenate([[0], mask.astype(int), [0]]))
    return np.flatnonzero(d == 1), np.flatnonzero(d == -1) - 1


def shade(a, mask, tt, color="r"):
    """Shade the runs of mask on the time axis tt (s) of the axes a."""
    for s0, s1 in zip(*runs(mask)):
        a.axvspan(tt[s0], tt[s1], color=color, alpha=0.15, linewidth=0)


def shade_edges(a, tt):
    """Shade the filter transients at both ends of the time axis tt (s)."""
    a.axvspan(tt[0], guard, color="0.85", linewidth=0)
    a.axvspan(tt[-1] - guard, tt[-1], color="0.85", linewidth=0)


# %% [markdown]
# ## Figure 1: the instantaneous frequency jumps in the LAAS epochs
# The conventional estimate of the 11 Hz band (`phase_est_trad`): the EEG (top), the envelope of the
# band with the LAAS epochs shaded in red (second), the instantaneous frequency computed from the
# phase by `phase_features` (third) and its phase shift events (bottom). The large frequency jumps
# and most of the phase shift events fall in the LAAS epochs.
# %%
ph_trad, _, amp_trad = phase_est_trad(x, fs, WS, f0, None)
phase_conv, env_conv = ph_trad[f0 - 1], amp_trad[f0 - 1]   # the band at f0 Hz
IF_conv, PR_conv, PS_conv, PL_conv = phase_features(phase_conv, fs, Th)
laas = keep & (env_conv <= prctile(env_conv[keep], laas_prctile))
events = keep & (PS_conv > 0)
print(f"LAAS epochs: envelope below {prctile(env_conv[keep], laas_prctile):.1f} uV, "
      f"{100 * laas.sum() / keep.sum():.0f}% of the time; they hold "
      f"{100 * (events & laas).sum() / events.sum():.0f}% of the {events.sum()} phase shift events")
print(f"instantaneous frequency: SD {np.std(IF_conv[keep & ~laas], ddof=1):.2f} Hz outside the LAAS epochs, "
      f"{np.std(IF_conv[laas], ddof=1):.2f} Hz in them")
fig, ax = plt.subplots(4, 1, sharex=True, figsize=(14, 10), constrained_layout=True)
ax[0].plot(t, x, "k", linewidth=0.6)
ax[0].set_ylabel("EEG (µV)")
ax[0].set_title("Bonn EEG Z001 (set Z, eyes open)")
ax[1].plot(t, env_conv, "k", label="envelope")
ax[1].axhline(prctile(env_conv[keep], laas_prctile), color="r", linestyle="--", label=f"{laas_prctile}th percentile")
ax[1].set_ylabel("Envelope (µV)")
ax[1].set_title(f"Envelope of the {f0} Hz band (conventional estimate); LAAS epochs shaded in red")
ax[1].legend(loc="upper left", bbox_to_anchor=(1.005, 1), fontsize=8)
ax[2].plot(t, IF_conv, "k")
ax[2].set_ylim(f0 - 6, f0 + 6)
ax[2].set_ylabel("Frequency (Hz)")
ax[2].set_title("Instantaneous frequency (clipped)")
ax[3].plot(t, PS_conv, "k")
ax[3].set_ylabel("Event (0/1)")
ax[3].set_title(f"Phase shift events (|second difference of the phase| ≥ {Th} rad per sample)")
ax[3].set_xlabel("Time (s)")
for a in ax:
    shade_edges(a, t)
    shade(a, laas, t)
    a.grid(True)
plt.show()

# %% [markdown]
# ## Figure 2: the analytic signal at a high and at a low envelope
# The analytic signal of the 11 Hz band in the complex plane (polar coordinates: the angle is the
# instantaneous phase, the radius the envelope in µV), over 0.4 s around the largest envelope
# (left) and around the smallest envelope (right) of the steady state; one marker per sample. At a
# high envelope the analytic signal turns regularly around the origin, by about 23 degrees per
# sample (360 x 11 / 173.61); at a low envelope it passes close to the origin, where a small change
# of the signal makes a large change of the angle: this is where the phase jumps.
# %%
half = round(0.2 * fs)
fig = plt.figure(figsize=(11, 5.2), constrained_layout=True)
for k, (idx, name) in enumerate(((np.argmax(np.where(keep, env_conv, -np.inf)), "largest"),
                                 (np.argmin(np.where(keep, env_conv, np.inf)), "smallest")), 1):
    seg = np.arange(idx - half, idx + half + 1)
    a = fig.add_subplot(1, 2, k, projection="polar")
    a.plot(phase_conv[seg], env_conv[seg], "-o", markersize=3)
    a.set_title(f"Around the {name} envelope (t = {t[idx]:.2f} s)\nradius: envelope (µV)")
plt.show()


# %% [markdown]
# ## Figure 3: the zero-pole perturbation of the prototype filter
# `phase_est_zppp` designs one elliptic lowpass prototype (passband edge WS/2 = 0.5 Hz with
# 0.1 dB ripple, stopband from WS = 1 Hz with 70 dB attenuation) and applies it, forward and
# backward, to the EEG shifted from 11 Hz to 0 Hz. The function `zppp_filters` below rebuilds its
# ensemble with the rule documented in its help: every pair of complex poles moves by a quarter of
# its distance to the unit circle in a random direction (the filters stay stable), every pair of
# zeros rotates on the unit circle by a quarter of its angular distance to the passband edge, and
# the gain keeps the DC gain of the design. The magnitude (left) and phase (middle) responses of
# 100 perturbed prototypes (gray) and of the design (black) differ by little, mostly in the
# transition band; the zero-pole plot (right) zooms on z = 1, where the poles cluster (the band is
# narrow: 0.5 Hz is 0.006 of the sampling rate). Filtering forward and backward squares the
# magnitude response and cancels the phase response.
# %%
def zppp_filters(WS, fs, pertnum, pert_size=0.25):
    """The zero-pole-gain triplets of the designed prototype and of pertnum perturbed ones (the
    rule and the order of the random draws of phase_est_zppp)."""
    order, cutoff = ellipord(WS / 2 / (fs / 2), WS / (fs / 2), 0.1, 70)
    z, p, k = ellip(order, 0.1, 70, cutoff, output="zpk")
    z, p = cplxpair(z), cplxpair(p)
    dc_gain = np.real(k * np.prod(1 - z) / np.prod(1 - p))
    theta_pass = np.pi * cutoff
    filters = [(z, p, k)]
    for _ in range(pertnum):
        new_p, ii = p.copy(), 0
        while ii < len(p):
            r = pert_size * (1 - abs(p[ii]))
            if np.imag(p[ii]) != 0:
                new_p[ii] = p[ii] + r * np.exp(1j * 2 * np.pi * rand())
                new_p[ii + 1] = np.conj(new_p[ii])
                ii += 2
            else:
                new_p[ii] = p[ii] + r * np.sign(rand() - 0.5)
                ii += 1
        new_z, ii = z.copy(), 0
        while ii < len(z):
            if np.imag(z[ii]) != 0:
                theta = abs(np.angle(z[ii]))
                theta = theta + pert_size * (theta - theta_pass) * np.sign(rand() - 0.5)
                new_z[ii] = abs(z[ii]) * np.exp(-1j * theta)
                new_z[ii + 1] = np.conj(new_z[ii])
                ii += 2
            else:
                ii += 1
        filters.append((new_z, new_p, dc_gain * np.real(np.prod(1 - new_p) / np.prod(1 - new_z))))
    return filters


pertnum = 100
rng(1)
filters = zppp_filters(WS, fs, pertnum)
f_resp = np.linspace(0, 2 * WS, 801)    # frequencies (Hz) of the prototype responses
fig, ax = plt.subplots(1, 3, figsize=(14, 4.4), constrained_layout=True)
for j, (zj, pj, kj) in enumerate(filters[::-1]):     # the design (j = 0 of filters) last, on top
    _, h = sosfreqz(zpk2sos(zj, pj, kj), worN=f_resp, fs=fs)
    c, lw = ("k", 2) if j == pertnum else ("0.7", 0.6)
    ax[0].plot(f_resp, 20 * np.log10(np.maximum(np.abs(h), 1e-12)), color=c, linewidth=lw)
    ax[1].plot(f_resp, np.unwrap(np.angle(h)), color=c, linewidth=lw)
    ax[2].plot(pj.real, pj.imag, "x", color=c, markersize=5 if j == pertnum else 3)
    ax[2].plot(zj.real, zj.imag, "o", color=c, markersize=5 if j == pertnum else 3, fillstyle="none")
ax[0].set_ylim(-100, 5)
ax[0].set_xlabel("Frequency (Hz)")
ax[0].set_ylabel("Magnitude (dB)")
ax[0].set_title("Prototype magnitude responses")
ax[1].set_xlabel("Frequency (Hz)")
ax[1].set_ylabel("Phase (rad)")
ax[1].set_title("Prototype phase responses (one pass)")
theta_c = np.linspace(-0.08, 0.08, 200)
ax[2].plot(np.cos(theta_c), np.sin(theta_c), "b:", linewidth=1, label="unit circle")
ax[2].legend(loc="upper left", bbox_to_anchor=(1.005, 1), fontsize=8)
ax[2].set_xlim(0.985, 1.002)
ax[2].set_ylim(-0.04, 0.04)
ax[2].set_xlabel("Real part")
ax[2].set_ylabel("Imaginary part")
ax[2].set_title("Zeros (o), poles (x) near z = 1")
for a in ax:
    a.grid(True)
plt.show()

# %% [markdown]
# ## Figure 4: the ensemble of instantaneous frequencies
# Each of the 101 filters gives an analytic signal of the 11 Hz band (shift to 0 Hz, zero-phase
# filtering, shift back) and an instantaneous frequency (gray, top). The Z-PPP estimate is the
# frequency of the ensemble average of the unwrapped phases (black); the standard deviation of the
# ensemble at each sample (bottom) is close to zero where the envelope is large and peaks in the LAAS
# epochs (shaded): there, filters that are equally valid give different frequencies. The ensemble
# average is the output of `phase_est_zppp` with the same random draws (the difference is printed).
# %%
n = np.arange(N)
phases = np.zeros((pertnum + 1, N))
for j, (zj, pj, kj) in enumerate(filters):
    sos = zpk2sos(zj, pj, kj)
    xs = np.exp(-1j * 2 * np.pi * f0 / fs * n) * x                        # the band shifted to 0 Hz
    y = filtfilt_sos(sos, 1, xs.real) + 1j * filtfilt_sos(sos, 1, xs.imag)  # zero-phase lowpass
    xa = 2 * np.exp(1j * 2 * np.pi * f0 / fs * n) * y                      # analytic signal of the band
    phases[j] = np.unwrap(np.arctan2(xa.imag, xa.real))
IF_ens = np.diff(phases, axis=1) * fs / (2 * np.pi)                        # Hz, N - 1 samples
IF_mean = np.diff(phases.mean(axis=0)) * fs / (2 * np.pi)
IF_sd = np.std(IF_ens, axis=0, ddof=1)
rng(1)
ph_check = phase_est_zppp(x, fs, WS, f0, None, pertnum)[0][f0 - 1]
print(f"max |ensemble average - phase_est_zppp| = {np.max(np.abs(phases.mean(axis=0) - ph_check)):.1e} rad")
k1, l1 = keep[1:], laas[1:]
print(f"SD of the ensemble frequencies: median {np.median(IF_sd[k1 & ~l1]):.3f} Hz outside the LAAS epochs, "
      f"{np.median(IF_sd[l1]):.3f} Hz in them")
fig, ax = plt.subplots(2, 1, sharex=True, figsize=(14, 5.6), constrained_layout=True)
ax[0].plot(t[1:], IF_ens.T, color="0.75", linewidth=0.5)
ax[0].plot(t[1:], IF_mean, "k", linewidth=1.5)
ax[0].set_ylim(f0 - 4, f0 + 4)
ax[0].set_ylabel("Frequency (Hz)")
ax[0].set_title(f"Instantaneous frequency of the {pertnum + 1} filters (gray) and of the ensemble average phase (black)")
ax[1].plot(t[1:], IF_sd, "k")
ax[1].set_yscale("log")
ax[1].set_ylabel("SD (Hz)")
ax[1].set_xlabel("Time (s)")
ax[1].set_title("Standard deviation of the ensemble frequencies at each sample; LAAS epochs shaded")
for a in ax:
    shade_edges(a, t)
    shade(a, laas, t)
    a.grid(True)
plt.show()

# %% [markdown]
# ## Figure 5: the sensitivity to the filter width
# The instantaneous frequency of the 11 Hz band by the conventional estimator (gray) and by Z-PPP
# with 20 perturbed filters (black), from `phase_features_single_ch`, for three filter widths: `WS`
# = 1, 0.5 and 2 Hz (passbands of $\pm$0.5, $\pm$0.25 and $\pm$1 Hz). The conventional frequency
# changes with the filter: its spikes appear at different times and with different sizes for each
# width, and they are fewer for the narrowest band, whose envelope varies more slowly (at the cost
# of 5.4 s of FIR transients at each end). For every width, Z-PPP divides the spread of the
# frequency by about 1.5 to 3 (printed below). The paper [1] used 0.5, 0.2 and 1 Hz bandwidths on a
# longer EEG; a 0.2 Hz band needs more than the 23.6 s of this segment to settle.
# %%
WS_set = [1.0, 0.5, 2.0]
IF_trad_ws, IF_zppp_ws = np.zeros((3, N)), np.zeros((3, N))
for i, w in enumerate(WS_set):
    IF_trad_ws[i] = phase_features_single_ch("Trad", x, fs, f0, w, None, None, Th)[0]
    rng(2)
    IF_zppp_ws[i] = phase_features_single_ch("ZPPP", x, fs, f0, w, None, 20, Th)[0]
fig, ax = plt.subplots(3, 1, sharex=True, sharey=True, figsize=(14, 7.8), constrained_layout=True)
for i, w in enumerate(WS_set):
    g = (t >= 2.7 / w) & (t <= t[-1] - 2.7 / w)   # outside the FIR transients
    print(f"WS = {w:g} Hz: SD of the instantaneous frequency {np.std(IF_trad_ws[i, g], ddof=1):.2f} Hz "
          f"(conventional), {np.std(IF_zppp_ws[i, g], ddof=1):.2f} Hz (Z-PPP), from {2.7 / w:.1f} to "
          f"{t[-1] - 2.7 / w:.1f} s")
    ax[i].plot(t, IF_trad_ws[i], color="0.6", label="conventional")
    ax[i].plot(t, IF_zppp_ws[i], "k", linewidth=1.5, label="Z-PPP")
    ax[i].set_ylim(f0 - 6, f0 + 6)
    ax[i].set_ylabel("Frequency (Hz)")
    ax[i].set_title(f"WS = {w:g} Hz (passband {f0} ± {w / 2:g} Hz)")
    ax[i].legend(loc="upper left", bbox_to_anchor=(1.005, 1), fontsize=8)
    ax[i].grid(True)
ax[-1].set_xlabel("Time (s)")
plt.show()

# %% [markdown]
# ## Figure 6: all the bands from 1 to 30 Hz
# The deviation of the instantaneous frequency from the center of each 1-Hz band, $f(t) - k$ (Hz,
# left), and the envelope (µV, right), for the conventional estimator (top) and for Z-PPP with 20
# perturbed filters (bottom), `WS` = 1 Hz; the dashed lines mark the 3-s filter transients at both
# ends (where the Z-PPP envelope has a large start-up transient). Between them, the conventional
# deviations are speckled with jumps wherever the envelope of a band is low (most often in the weak
# bands above the alpha peak), and Z-PPP removes most of them. The envelope maps are nearly the
# same: the perturbations change the phase estimate, not the energy of the bands.
# %%
max_f = 30
bands = np.arange(1, max_f + 1)
_, fr_trad, am_trad = phase_est_trad(x, fs, WS, max_f, None)
rng(3)
_, fr_zppp, am_zppp = phase_est_zppp(x, fs, WS, max_f, None, 20)
dev_trad, dev_zppp = fr_trad - bands[:, None], fr_zppp - bands[:, None]


def big(d, keep):
    """Percentage of the band-samples (in keep) with |frequency deviation| > 1 Hz."""
    return 100 * np.mean(np.abs(d[:, keep]) > 1)


print(f"|f(t) - k| > 1 Hz: {big(dev_trad, keep):.1f}% of the band-samples (conventional), "
      f"{big(dev_zppp, keep):.1f}% (Z-PPP)")
fig, ax = plt.subplots(2, 2, sharex=True, sharey=True, figsize=(14, 7.2), constrained_layout=True)
vmax = prctile(am_trad[:, keep].ravel(), 99)
for r, (dev, am, name) in enumerate(((dev_trad, am_trad, "conventional"), (dev_zppp, am_zppp, "Z-PPP"))):
    im0 = ax[r, 0].pcolormesh(t, bands, dev, cmap="RdBu_r", vmin=-3, vmax=3, shading="nearest")
    ax[r, 0].set_title(f"{name}: instantaneous frequency - band center")
    im1 = ax[r, 1].pcolormesh(t, bands, am, cmap="viridis", vmin=0, vmax=vmax, shading="nearest")
    ax[r, 1].set_title(f"{name}: envelope")
    fig.colorbar(im0, ax=ax[r, 0], label="Deviation (Hz)")
    fig.colorbar(im1, ax=ax[r, 1], label="Envelope (µV)")
    ax[r, 0].set_ylabel("Band (Hz)")
for a in ax.ravel():
    a.axvline(guard, color="k", linestyle="--")
    a.axvline(t[-1] - guard, color="k", linestyle="--")
for a in ax[1]:
    a.set_xlabel("Time (s)")
plt.show()

# %% [markdown]
# ## Figure 7: robustness to additive nonstationary noise
# A surrogate EEG is synthesized from segment Z002 with `eeg_gen_ar` (AR models of order 20 fitted on
# consecutive 2-s windows, driven by white noise, with the power of Z002 tracked window by window:
# a nonstationary noise with an EEG-like spectrum, independent of Z001). It is added to the first
# 22 s of Z001 at SNRs of 10 and 0 dB (power of Z001 over power of the noise). The maps show how much
# the noise changes the instantaneous frequency of every band, $f_{noisy}(t) - f(t)$ (Hz), for each
# estimator with respect to its own noise-free estimate. The conventional estimate changes by more
# than 1 Hz in several times more band-samples than Z-PPP (printed in the titles). The surrogate
# draws from `randn`, so its realization differs between MATLAB and Python (the statistics are the
# same).
# %%
rng(4)
surrogate = eeg_gen_ar(rec["data"][1], fs, 22, 2, 20, "track-power")   # 11 windows of 2 s (uV)
Ns = len(surrogate)
xs22, ts = x[:Ns], t[:Ns]
keep_s = (ts >= guard) & (ts <= ts[-1] - guard)
fr_c_trad = phase_est_trad(xs22, fs, WS, max_f, None)[1]               # noise-free references
rng(5)
fr_c_zppp = phase_est_zppp(xs22, fs, WS, max_f, None, 20)[1]
snr_set = [10.0, 0.0]
fig, ax = plt.subplots(2, 2, sharex=True, sharey=True, figsize=(14, 7.2), constrained_layout=True)
noisy_big = np.zeros((2, 2))   # % of band-samples changed by more than 1 Hz (rows: conventional, Z-PPP)
for c, snr in enumerate(snr_set):
    xn = xs22 + surrogate * np.sqrt(np.mean(xs22 ** 2) / np.mean(surrogate ** 2)) / 10 ** (snr / 20)
    d_trad = phase_est_trad(xn, fs, WS, max_f, None)[1] - fr_c_trad
    rng(5)
    d_zppp = phase_est_zppp(xn, fs, WS, max_f, None, 20)[1] - fr_c_zppp
    for r, (dev, name) in enumerate(((d_trad, "conventional"), (d_zppp, "Z-PPP"))):
        noisy_big[r, c] = big(dev, keep_s)
        im = ax[r, c].pcolormesh(ts, bands, dev, cmap="RdBu_r", vmin=-3, vmax=3, shading="nearest")
        ax[r, c].set_title(f"{name}, SNR {snr:g} dB: {noisy_big[r, c]:.1f}% changed by > 1 Hz")
        fig.colorbar(im, ax=ax[r, c], label="Change of the frequency (Hz)")
        ax[r, c].axvline(guard, color="k", linestyle="--")
        ax[r, c].axvline(ts[-1] - guard, color="k", linestyle="--")
    ax[1, c].set_xlabel("Time (s)")
for r in range(2):
    ax[r, 0].set_ylabel("Band (Hz)")
print("instantaneous frequencies changed by the noise by more than 1 Hz (% of the band-samples), SNR 10 and 0 dB:")
print(f"  conventional: {noisy_big[0, 0]:.1f}%, {noisy_big[0, 1]:.1f}%; Z-PPP: {noisy_big[1, 0]:.1f}%, {noisy_big[1, 1]:.1f}%")
plt.show()

# %% [markdown]
# ## Figure 8: phase features of two channels and their phase locking value
# Channels Fz and Pz of the sample record eeg_ecg_0002 (a 22-channel EEG, 60 s at 250 Hz; its
# amplitude unit is not documented, so the envelopes are in arbitrary units), in the 12 Hz band (the
# alpha/mu peak of the central channels), with `WS` = 1 Hz. `phase_features_multi_ch` returns the
# phase difference of the two channels (and its phase shift events); the phase locking value (PLV) is
# the modulus of the average of $e^{j \Delta\phi}$ over sliding windows of 250 ms. Two signals
# filtered in the same 1-Hz band are nearly locked over 250 ms whatever their origin, so the PLV is
# close to 1 most of the time and what matters are its drops. The plot shows 10 s: the envelopes of
# the two channels with the dips of either channel shaded (top) and the PLV from the conventional
# and from the Z-PPP phases (bottom). The conventional PLV drops at the envelope dips, where the
# phase difference jumps; the Z-PPP PLV stays close to 1 through most of them. As in [1], these
# drops of the conventional PLV would be read as desynchronizations, although they only follow the
# envelope.
# %%
rec2 = load_sample("eeg_ecg_0002")
fs2 = rec2["fs"]
ch_a = rec2["data"][rec2["channel_names"].index("Fz")]
ch_b = rec2["data"][rec2["channel_names"].index("Pz")]
f_mu = 12                                      # the alpha/mu band (Hz)
t2 = np.arange(len(ch_a)) / fs2
w_plv = 2 * round(0.125 * fs2) + 1             # 250-ms PLV windows, centered (odd number of samples)
env_a = phase_est_trad(ch_a, fs2, WS, f_mu, None)[2][f_mu - 1]
env_b = phase_est_trad(ch_b, fs2, WS, f_mu, None)[2][f_mu - 1]
PD_trad = phase_features_multi_ch("Trad", ch_a, ch_b, fs2, f_mu, WS, None, None, Th)[4]
rng(6)
PD_zppp = phase_features_multi_ch("ZPPP", ch_a, ch_b, fs2, f_mu, WS, None, 20, Th)[4]


def plv(pd, w):
    """Phase locking value of the phase difference pd (rad) in sliding windows of w samples."""
    return np.abs(movmean(np.cos(pd), w) + 1j * movmean(np.sin(pd), w))


plv_trad, plv_zppp = plv(PD_trad, w_plv), plv(PD_zppp, w_plv)
seg2 = (t2 >= 30) & (t2 < 40)                  # the 10 s shown
env_min = np.minimum(env_a, env_b)            # the lower envelope of the two channels
low2 = seg2 & (env_min <= prctile(env_min[seg2], laas_prctile))
print(f"Fz-Pz, {f_mu} Hz, 30-40 s: median PLV {np.median(plv_trad[seg2]):.2f} (conventional), "
      f"{np.median(plv_zppp[seg2]):.2f} (Z-PPP); at the envelope dips {np.median(plv_trad[low2]):.2f} and "
      f"{np.median(plv_zppp[low2]):.2f}")
fig, ax = plt.subplots(2, 1, sharex=True, figsize=(14, 5.6), constrained_layout=True)
ax[0].plot(t2[seg2], env_a[seg2], label="Fz")
ax[0].plot(t2[seg2], env_b[seg2], label="Pz")
ax[0].set_ylabel("Envelope (a.u.)")
ax[0].set_title(f"Envelopes of the {f_mu} Hz band (conventional); dips of either channel shaded")
ax[1].plot(t2[seg2], plv_trad[seg2], color="tab:purple", label="conventional")
ax[1].plot(t2[seg2], plv_zppp[seg2], color="tab:blue", linewidth=2, label="Z-PPP")
ax[1].set_ylim(0, 1.05)
ax[1].set_ylabel("PLV")
ax[1].set_title("Phase locking value of Fz and Pz in 250-ms sliding windows")
ax[1].set_xlabel("Time (s)")
for a in ax:
    shade(a, low2[seg2], t2[seg2])
    a.grid(True)
    a.legend(loc="upper left", bbox_to_anchor=(1.005, 1), fontsize=8)
plt.show()
