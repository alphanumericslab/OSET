r"""How accurate are the three EEG phase estimators of OSET? A synthetic alpha rhythm with a known
phase, the error versus the SNR, and the agreement of the estimators on a real EEG.

The instantaneous phase of an EEG rhythm is the angle of the analytic signal
$x_a(t) = x(t) + j\mathcal{H}\{x(t)\}$ ($\mathcal{H}$: Hilbert transform) of the rhythm after a
narrowband filter. The angle is well defined only where the instantaneous envelope $|x_a(t)|$ is
large compared with the background activity that passes the filter: in the low-amplitude analytic
signal (LAAS) epochs, a small perturbation moves $x_a(t)$ around the origin and the phase jumps
[1, 2]. OSET provides three estimators (the EEG phase analysis toolbox of Seraj and Sameni):

* `phase_est_trad`, the conventional estimator: one linear-phase FIR filter per 1-Hz band and the
  analytic signal of each band;
* `phase_est_zppp`, zero-pole perturbation (Z-PPP) [1]: the phase is averaged over an ensemble of
  zero-phase elliptic IIR filters whose zeros and poles are slightly and randomly perturbed;
* `phase_est_tfp`, transfer function perturbation (TFP) [2]: the phase is averaged over band-pass
  filters with randomly perturbed center frequency and bandwidth, with a tiny narrowband dither.

The perturbation methods treat the phase as a Monte Carlo estimate: a phase value that changes
with an imperceptible change of the filter is not a property of the EEG.

This example measures the accuracy of the three estimators on a synthetic alpha rhythm whose
phase is known (the error at every sample, its distribution and its dependence on the SNR), then
compares them on a real EEG, where the true phase is unknown.

What to look for: all three estimators follow the true phase where the envelope is large, and
their errors concentrate in the LAAS epochs. Z-PPP gives the most accurate instantaneous
frequency at every SNR, but its averaged phase can keep an offset of a fraction of a cycle after a
LAAS epoch (Figure 2); with its default (very small) perturbations, TFP is close to the
conventional estimator. On the real EEG, the frequencies of the three estimators agree where the
envelope is large. Try fewer perturbed filters (`pertnum`) or a narrower band (`WS`, `bw`).

References:

1. E. Seraj and R. Sameni, "Robust electroencephalogram phase estimation with applications in
   brain-computer interface systems," Physiological Measurement, vol. 38, no. 3, pp. 501-523, 2017.
   https://doi.org/10.1088/1361-6579/aa5bba
2. R. Sameni and E. Seraj, "A robust statistical framework for instantaneous electroencephalogram
   phase and frequency estimation and analysis," Physiological Measurement, vol. 38, no. 12,
   pp. 2141-2163, 2017. https://doi.org/10.1088/1361-6579/aa93a1

Python twin of matlab/examples/eeg/example_eeg_phase_estimation.m (Bonn EEG database, set Z).
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset._compat import prctile, pwelch, rand
from oset.eeg import phase_est_tfp, phase_est_trad, phase_est_zppp
from oset.generic.random import rng

# %% [markdown]
# ## A synthetic alpha rhythm with a known phase
# 40 s at 173.61 Hz (the sampling rate of the Bonn EEG used below). The rhythm has a frequency
# that drifts slowly around 10 Hz ($\pm$0.3 Hz, inside the passband of the filters) and an envelope
# between 2 and 20 µV with a period of about 8.3 s, so that it has a LAAS epoch every 8.3 s. The
# true phase is the integral of the frequency. The background is white noise (uniform, `rand`, identical in
# MATLAB and Python), scaled to a given SNR: the power of the rhythm over the power of the noise in
# the whole band 0-86.8 Hz. The narrowband filters keep about 2 Hz of the noise band, so the SNR
# inside the band is about 16 dB higher.
# %%
fs = 173.61                          # sampling frequency (Hz), as the Bonn EEG
T = 40.0                             # duration (s)
t = np.arange(round(T * fs)) / fs
f_true = 10 + 0.3 * np.sin(2 * np.pi * 0.05 * t)           # instantaneous frequency (Hz)
phi_true = 2 * np.pi * np.cumsum(f_true) / fs              # true phase (rad)
env_true = 11 + 9 * np.cos(2 * np.pi * 0.12 * t)           # envelope (uV): 2 to 20 uV
alpha = env_true * np.cos(phi_true)                        # the rhythm (uV)
rng(0)
noise = rand(1, len(t)).ravel() - 0.5
noise = noise / np.std(noise, ddof=1)                      # unit-variance white noise


def noisy(alpha, noise, snr_db):
    """The rhythm alpha (uV) in the unit-variance noise scaled to the SNR snr_db (dB)."""
    return alpha + np.std(alpha, ddof=1) / 10 ** (snr_db / 20) * noise


# %% [markdown]
# ## The three estimators at 10 Hz
# The three estimators keep about the same band, 10 $\pm$ 1 to 1.3 Hz at -3 dB:
# `phase_est_trad` and `phase_est_zppp` with a stopband edge `WS` = 2 Hz (passband edge 10 $\pm$ 1 Hz,
# stopband beyond 10 $\pm$ 2 Hz; row 10 of their outputs is the 10 Hz band), and `phase_est_tfp`
# with `bw` = 12 Hz. The bandwidth of `phase_est_tfp` is the null-to-null width of its cascade of
# six moving averages (`bp_filter_complex_ma`), whose -3 dB band is only about a tenth of it: a
# 2 Hz bandwidth would keep 10 $\pm$ 0.2 Hz and attenuate the frequency drift of the rhythm. Z-PPP
# and TFP average 20 perturbed filters (more filters give smoother averages and take longer). The
# phase error is wrapped to $(-\pi, \pi]$; the first and last 5 s, affected by the filter
# transients and edge effects (the FIR filter of `phase_est_trad` is about 470 taps, 2.7 s, long),
# are excluded from the statistics. The circular mean of an error $\epsilon$ is
# $\arg \overline{e^{j\epsilon}}$, and its circular standard deviation
# $\sqrt{-2 \ln |\overline{e^{j\epsilon}}|}$ (rad).
# %%
f0, WS, bw, pertnum = 10, 2.0, 12.0, 20   # band, stopband edge, TFP null-to-null bandwidth (Hz); filters
guard = 5.0                               # filter transients excluded at each end (s)
keep = (t >= guard) & (t <= T - guard)    # steady state
methods = ["Trad", "Z-PPP", "TFP"]
colors = ["tab:orange", "tab:blue", "tab:green"]


def estimate(x, fs, f0, WS, bw, pertnum, seed):
    """Unwrapped phases (rad, rows: Trad, Z-PPP, TFP) and the Z-PPP envelope of x at f0 Hz."""
    rng(seed)  # the perturbed filters of Z-PPP and TFP draw random numbers
    ph_trad = phase_est_trad(x, fs, WS, f0, None)[0][f0 - 1]
    ph_zppp, _, amp_zppp = phase_est_zppp(x, fs, WS, f0, None, pertnum)
    ph_tfp = phase_est_tfp(x, fs, f0, bw, None, None, None, pertnum)[0]
    return np.vstack([ph_trad, ph_zppp[f0 - 1], ph_tfp]), amp_zppp[f0 - 1]


def wrap(p):
    """Phase wrapped to (-pi, pi] (rad)."""
    return np.angle(np.exp(1j * p))


def circ_mean_sd(e):
    """Circular mean and standard deviation (rad) of the angles e."""
    m = np.mean(np.exp(1j * e))
    return np.angle(m), np.sqrt(-2 * np.log(np.abs(m)))


snr0 = 0.0                                 # SNR of the detailed analysis (dB)
x = noisy(alpha, noise, snr0)
ph = estimate(x, fs, f0, WS, bw, pertnum, 1)[0]
err = wrap(ph - phi_true)                  # phase errors (rad), rows: methods
err_trad, err_zppp, err_tfp = err
print(f"SNR = {snr0:g} dB (whole band); circular mean and SD of the phase error over {T - 2 * guard:g} s:")
for name, e in zip(methods, err):
    m, sd = circ_mean_sd(e[keep])
    print(f"  {name:5s}: mean {m:+.3f} rad, SD {sd:.3f} rad")

# %% [markdown]
# ## Figure 1: the estimated phases and frequencies around a LAAS epoch
# Four seconds around the envelope minimum at t = 12.5 s: the noisy signal with the rhythm and its
# envelope (top); the phase relative to the 10 Hz carrier, $\phi(t) - 2\pi f_0 t$ wrapped, which
# shows the slow phase variations that the 40 cycles of the raw phase would hide (middle); and the
# instantaneous frequency, the derivative of the phase (bottom). Where the envelope is large the
# estimates follow the truth. Around the envelope minimum the conventional estimate slips by a
# fraction of a cycle and its frequency has a large spike; the averaged estimates have a smaller
# frequency excursion, but their phase can keep an offset after the epoch (Figure 2).
# %%
win = (t >= 10.5) & (t <= 14.5)
carrier = 2 * np.pi * f0 * t
IF = np.diff(ph, axis=1) * fs / (2 * np.pi)       # instantaneous frequency (Hz) of each estimate
t_if = t[1:]
fig, ax = plt.subplots(3, 1, sharex=True, figsize=(14, 7.8), constrained_layout=True)
ax[0].plot(t[win], x[win], color="0.7", label="EEG = rhythm + noise")
ax[0].plot(t[win], alpha[win], "k", label="rhythm")
ax[0].plot(t[win], env_true[win], "r--", label="envelope")
ax[0].set_ylabel("Amplitude (µV)")
ax[0].set_title(f"Synthetic 10 Hz rhythm in white noise (SNR {snr0:g} dB): the envelope minimum is a LAAS epoch")
ax[1].plot(t[win], wrap(phi_true[win] - carrier[win]), "k", linewidth=3, label="true")
for k in range(3):
    ax[1].plot(t[win], wrap(ph[k, win] - carrier[win]), ".", color=colors[k], markersize=3, label=methods[k])
ax[1].set_ylim(-np.pi, np.pi)
ax[1].set_ylabel("Phase - 2π f0 t (rad)")
ax[1].set_title("Instantaneous phase relative to the 10 Hz carrier (wrapped)")
w1 = win[1:]
ax[2].plot(t_if[w1], f_true[1:][w1], "k", linewidth=3, label="true")
for k in range(3):
    ax[2].plot(t_if[w1], IF[k, w1], color=colors[k], label=methods[k])
ax[2].set_ylim(f0 - 5, f0 + 5)
ax[2].set_ylabel("Frequency (Hz)")
ax[2].set_xlabel("Time (s)")
ax[2].set_title("Instantaneous frequency (clipped to 5-15 Hz)")
for a in ax:
    a.grid(True)
    a.legend(loc="upper left", bbox_to_anchor=(1.005, 1), fontsize=8)
plt.show()

# %% [markdown]
# ## Figure 2: the phase error over the whole signal
# The phase error of each estimator (wrapped) over the 40 s, with the LAAS epochs shaded (the 10% of
# the steady-state samples of lowest true envelope). The conventional error grows only inside the
# LAAS epochs and returns to about 0 rad after them. The Z-PPP and TFP phases are averages of the
# unwrapped phases of their ensembles: when some of the N filters slip by $2\pi$ in a LAAS epoch,
# the average keeps an offset of $2\pi k/N$ after it, visible as steps of the error. The
# instantaneous frequency is not affected by these offsets (Figure 4).
# %%
laas = keep & (env_true <= prctile(env_true[keep], 10))


def shade(a, mask, tt):
    """Shade the runs of the boolean mask on the time axis tt (s) of the axes a."""
    d = np.diff(np.concatenate([[0], mask.astype(int), [0]]))
    for s0, s1 in zip(np.flatnonzero(d == 1), np.flatnonzero(d == -1) - 1):
        a.axvspan(tt[s0], tt[s1], color="r", alpha=0.15, linewidth=0)


fig, ax = plt.subplots(3, 1, sharex=True, sharey=True, figsize=(14, 7.8), constrained_layout=True)
for k in range(3):
    ax[k].plot(t, err[k], color=colors[k])
    shade(ax[k], laas, t)
    ax[k].set_ylim(-np.pi, np.pi)
    ax[k].set_ylabel("Error (rad)")
    ax[k].set_title(f"{methods[k]}: phase error (estimated - true, wrapped); LAAS epochs shaded")
    ax[k].grid(True)
ax[-1].set_xlabel("Time (s)")
plt.show()

# %% [markdown]
# ## Figure 3: the distribution of the phase errors
# Histograms of the phase errors of the steady state (30 s, log scale), with their circular mean
# and standard deviation. The conventional errors are centered on 0 rad, with tails from the LAAS
# epochs; the offsets of the averaged phases shift and widen their distributions.
# %%
edges = np.linspace(-np.pi, np.pi, 73)   # 5-degree bins
fig, ax = plt.subplots(1, 3, sharey=True, figsize=(14, 3.8), constrained_layout=True)
for k in range(3):
    m, sd = circ_mean_sd(err[k, keep])
    ax[k].hist(err[k, keep], edges, color=colors[k])
    ax[k].set_yscale("log")
    ax[k].set_xlim(-np.pi, np.pi)
    ax[k].set_xlabel("Phase error (rad)")
    ax[k].set_title(f"{methods[k]}: mean {m:+.3f}, SD {sd:.3f} rad")
    ax[k].grid(True)
ax[0].set_ylabel("Number of samples")
fig.suptitle(f"Phase error distributions at SNR = {snr0:g} dB")
plt.show()

# %% [markdown]
# ## Figure 4: the phase and frequency errors versus the SNR
# The same rhythm and noise realization at SNRs from -10 to 20 dB, over the steady state: the
# circular SD of the phase error (left), and the RMS error of the instantaneous frequency over all
# samples (middle) and over the LAAS samples only (right: the 10% of samples of lowest true
# envelope). All errors decrease with the SNR, and in the LAAS epochs the frequency errors are
# several times larger than elsewhere: phase values there need a statistical test before they are
# interpreted [2]. Z-PPP has the smallest frequency errors at every SNR, by up to a factor of two at
# low SNR, but the largest phase errors, because of the offsets of Figure 2. TFP, with
# its default perturbations (1e-6 Hz on the center frequency, 0.1 Hz on a 12 Hz bandwidth), is only
# slightly more accurate than the conventional estimator.
# %%
snrs = np.array([-10, -5, 0, 5, 10, 20], dtype=float)  # SNRs (dB)
csd_all = np.zeros((3, len(snrs)))       # circular SD of the phase error (rad), rows: methods
rms_if = np.zeros((3, len(snrs)))        # RMS error of the instantaneous frequency (Hz)
rms_if_laas = np.zeros((3, len(snrs)))
k_if, l_if = keep[1:], laas[1:]
for i, snr in enumerate(snrs):
    p = estimate(noisy(alpha, noise, snr), fs, f0, WS, bw, pertnum, 1)[0]
    e = wrap(p - phi_true)
    e_if = np.diff(p, axis=1) * fs / (2 * np.pi) - f_true[1:]
    for k in range(3):
        csd_all[k, i] = circ_mean_sd(e[k, keep])[1]
        rms_if[k, i] = np.sqrt(np.mean(e_if[k, k_if] ** 2))
        rms_if_laas[k, i] = np.sqrt(np.mean(e_if[k, l_if] ** 2))
print(f"LAAS samples: true envelope below {prctile(env_true[keep], 10):.1f} uV")
print("  SNR (dB):              " + "".join(f" {s:6g}" for s in snrs))
for name, c in (("phase error SD (rad)", csd_all), ("IF RMS error (Hz)", rms_if), ("IF RMS error, LAAS", rms_if_laas)):
    for k in range(3):
        print(f"  {name:20s} {methods[k]:5s} " + " ".join(f"{v:6.3f}" for v in c[k]))
fig, ax = plt.subplots(1, 3, figsize=(14, 4), constrained_layout=True)
for a, c, title, ylabel in zip(ax, (csd_all, rms_if, rms_if_laas),
                               ("Phase error, all samples", "Frequency error, all samples",
                                "Frequency error, LAAS samples"),
                               ("Circular SD (rad)", "RMS error (Hz)", "RMS error (Hz)")):
    for k in range(3):
        a.semilogy(snrs, c[k], "o-", color=colors[k], label=methods[k])
    a.set_xlabel("SNR (dB, whole band)")
    a.set_ylabel(ylabel)
    a.set_title(title)
    a.grid(True, which="both")
    a.legend(loc="upper left", bbox_to_anchor=(1.005, 1), fontsize=8)
plt.show()

# %% [markdown]
# ## Figure 5: a real EEG and its alpha peak
# Segment Z001 of the Bonn database (set Z: surface EEG of a healthy volunteer, eyes open, 23.6 s at
# 173.61 Hz, in µV). Its power spectral density (Welch, 2.9-s windows) has an alpha peak around
# 11 Hz, the band analyzed below with the same three estimators (the 11 Hz band is the strongest of
# the 1-Hz bands between 8 and 13 Hz).
# %%
rec = load_sample("eeg_0002")  # Bonn EEG database, set Z, segment Z001
sig, fs_eeg = rec["data"][0], rec["fs"]
t_eeg = np.arange(len(sig)) / fs_eeg
f_eeg = 11                     # the alpha peak (Hz)
P, ff = pwelch(sig, 512, 256, 1024, fs_eeg)
plt.figure(figsize=(8, 4), constrained_layout=True)
plt.plot(ff, 10 * np.log10(P), "k")
plt.axvspan(f_eeg - 1, f_eeg + 1, color="tab:blue", alpha=0.2, label=f"analyzed band ({f_eeg} ± 1 Hz)")
plt.xlim(0, 40)
plt.xlabel("Frequency (Hz)")
plt.ylabel("PSD (dB re 1 µV²/Hz)")
plt.title("Bonn EEG Z001: power spectral density and its alpha peak")
plt.grid(True)
plt.legend(loc="upper left", bbox_to_anchor=(1.005, 1), fontsize=8)
plt.show()

# %% [markdown]
# ## Figure 6: the agreement of the estimators on the real EEG
# There is no true phase here, so the estimators are compared with each other, in the 11 Hz band:
# the envelope (Z-PPP, top), the instantaneous frequencies of the three estimators (middle) and the
# phase differences Trad - Z-PPP and TFP - Z-PPP (wrapped, bottom). The LAAS epochs (envelope below
# its 25th percentile over the steady state: this EEG has many envelope dips) are shaded. The three
# frequencies agree where the envelope is large; at the envelope dips the conventional and TFP
# frequencies have spikes of several Hz, which Z-PPP smooths out. The phase differences change by
# steps at these dips and stay nearly constant between them: on a real EEG, a phase value right
# after a LAAS epoch depends on the estimator.
# %%
ph_r, env_r = estimate(sig, fs_eeg, f_eeg, WS, bw, pertnum, 2)  # phases (rad) and envelope (uV) of the 11 Hz band
IF_r = np.diff(ph_r, axis=1) * fs_eeg / (2 * np.pi)
dph_trad, dph_tfp = wrap(ph_r[0] - ph_r[1]), wrap(ph_r[2] - ph_r[1])
keep_r = (t_eeg >= guard) & (t_eeg <= t_eeg[-1] - guard)
laas_r = keep_r & (env_r <= prctile(env_r[keep_r], 25))
high_r = keep_r & ~laas_r
print(f"Bonn Z001, {f_eeg} Hz band; LAAS: envelope below {prctile(env_r[keep_r], 25):.1f} uV")
for k in (0, 2):
    d = IF_r[k] - IF_r[1]
    print(f"  IF {methods[k]:5s} - Z-PPP: RMS {np.sqrt(np.mean(d[high_r[1:]] ** 2)):.3f} Hz outside the LAAS epochs, "
          f"{np.sqrt(np.mean(d[laas_r[1:]] ** 2)):.3f} Hz in them")
fig, ax = plt.subplots(3, 1, sharex=True, figsize=(14, 7.8), constrained_layout=True)
ax[0].plot(t_eeg, env_r, "k")
ax[0].set_ylabel("Envelope (µV)")
ax[0].set_title(f"Bonn EEG Z001, {f_eeg} Hz band: envelope (Z-PPP); LAAS epochs shaded")
for k in range(3):
    ax[1].plot(t_eeg[1:], IF_r[k], color=colors[k], label=methods[k])
ax[1].set_ylim(f_eeg - 5, f_eeg + 5)
ax[1].set_ylabel("Frequency (Hz)")
ax[1].set_title("Instantaneous frequency of the three estimators (clipped)")
ax[2].plot(t_eeg, dph_trad, color=colors[0], label="Trad - Z-PPP")
ax[2].plot(t_eeg, dph_tfp, color=colors[2], label="TFP - Z-PPP")
ax[2].set_ylim(-np.pi, np.pi)
ax[2].set_ylabel("Phase difference (rad)")
ax[2].set_xlabel("Time (s)")
ax[2].set_title("Differences between the estimated phases (wrapped)")
for a in ax:
    shade(a, laas_r, t_eeg)
    a.grid(True)
ax[1].legend(loc="upper left", bbox_to_anchor=(1.005, 1), fontsize=8)
ax[2].legend(loc="upper left", bbox_to_anchor=(1.005, 1), fontsize=8)
plt.show()
