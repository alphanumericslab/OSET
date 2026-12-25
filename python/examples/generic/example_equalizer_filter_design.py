r"""Device signatures and their equalization: mapping the spectrum of one ECG front end onto another with an FIR equalizer.

ECG devices from different manufacturers (e.g. GE or Philips) apply different analog and digital
front-end filters and sampling rates. The same heart recorded by two devices therefore gives
recordings with different spectra: a spectral fingerprint of the device. Machine-learning models
trained on one device can learn this fingerprint along with the physiology, and lose accuracy on
another (a domain shift). The diagnostic bandwidth of the AHA/ACCF/HRS recommendations
(P. Kligfield et al., Circulation 115:1306-1324, 2007, https://doi.org/10.1161/CIRCULATIONAHA.106.180200)
is 0.05-150 Hz for adults, but monitoring and some recording modes use narrower bands.

An equalizer is a filter that gives the recordings of one device the spectrum of another. A signal
of power spectral density (PSD) Sx filtered by h has the PSD $|H|^2 S_x$, so the equalizer has the
squared magnitude response $H^2 = S_y/S_x$, where Sy is the target PSD. `equalizer_filter_design`
builds it from the two spectra and returns an FIR filter (linear-phase or minimum-phase).

This example simulates two devices. The front ends are synthetic and do not reproduce the settings
of any manufacturer. Device A is diagnostic: a first-order 0.05 Hz highpass and a fourth-order
150 Hz lowpass (Butterworth). Device B is narrower and has a gentler roll-off: a first-order 0.5 Hz
highpass and a second-order 40 Hz lowpass. Both are causal, as analog front ends are. Each device
adds its own white noise of 5 uV RMS (the amplifier and ADC noise), and both sample at 1 kHz (a
record at another rate is resampled first). The 12 standard leads of a PTB record (60 s, mV) are
passed through both devices. The example then designs an equalizer from device B to device A,
applies it to all leads and checks three things: whether the spectra match; whether the ECG is
preserved (beats, R-peaks, QRS amplitude, ST level); and whether a simple spectral feature can
still tell the devices apart.

Python twin of matlab/examples/generic/example_equalizer_filter_design.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import butter, fftconvolve, freqz, lfilter

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset._compat import pwelch, rand
from oset.ecg import peak_det_likelihood
from oset.generic.filters import equalizer_filter_design
from oset.generic.random import rng

# %% [markdown]
# ## The record and the two synthetic devices
# %%
rec = load_sample("ecg_0011")
fs = rec["fs"]                               # 1000 Hz
ecg = rec["data"][:12]                       # 12 standard leads (mV)
names = ["I", "II", "III", "aVR", "aVL", "aVF", "V1", "V2", "V3", "V4", "V5", "V6"]
L, n = ecg.shape
t = np.arange(n) / fs
rng(1)
noise_rms = 0.005                            # device noise (mV RMS): 5 uV
noise = (rand(2 * L, n) - 0.5) * np.sqrt(12) * noise_rms


def device(x, f_hp, f_lp, order_lp, v):
    """Causal front end: 1st-order Butterworth highpass at f_hp (Hz), lowpass of order order_lp at
    f_lp (Hz), plus the device noise v."""
    b, a = butter(1, f_hp / (fs / 2), "high")
    y = lfilter(b, a, x, axis=1)
    b, a = butter(order_lp, f_lp / (fs / 2))
    return lfilter(b, a, y, axis=1) + v


A = device(ecg, 0.05, 150, 4, noise[:L])     # device A: 0.05-150 Hz
B = device(ecg, 0.5, 40, 2, noise[L:])       # device B: 0.5-40 Hz, gentler roll-off
show = [0, 1, 7, 10]                         # leads shown: I, II, V2, V5

# %% [markdown]
# ### Figure 1: the same heart through two devices
# What to look for: on 3 s of four leads, device B gives smoother QRS complexes with smaller peaks
# (its 40 Hz lowpass) and a slightly shifted baseline after each beat (its 0.5 Hz highpass); the
# differences are small to the eye, but systematic.
# %%
seg = (t >= 10) & (t < 13)
fig, ax = plt.subplots(len(show), 1, sharex=True, sharey=True, figsize=(14, 9), layout="constrained")
for v, k in zip(ax, show):
    v.plot(t[seg], A[k, seg], color="C0", linewidth=1, label="device A (0.05-150 Hz)")
    v.plot(t[seg], B[k, seg], color="C3", linewidth=1, label="device B (0.5-40 Hz)")
    v.set_ylabel(f"{names[k]} (mV)")
    v.grid(True)
ax[0].legend(loc="upper left", bbox_to_anchor=(1.01, 1))
ax[-1].set_xlabel("Time (s)")
fig.suptitle("Figure 1. The same ECG recorded by two synthetic devices (3 s, four leads)")

# %% [markdown]
# ## Spectra of the two devices
# Two-sided Welch spectra of each lead (Hamming windows of 8 s with 50 % overlap, 8000 bins of
# 0.125 Hz; the long window resolves the 0.05 and 0.5 Hz highpass cut-offs).
# %%
nfft = 8000
window = np.hamming(nfft)
ff = fs * np.arange(nfft) / nfft             # bin frequencies (Hz), DFT order
half = (ff > 0) & (ff <= fs / 2)


def spectra(X):
    return np.array([pwelch(x, window, nfft // 2, nfft, fs, "twosided")[0] for x in X])


SA, SB = spectra(A), spectra(B)

# %% [markdown]
# ### Figure 2: the device fingerprint
# What to look for: the average spectra of the 12 leads (top) differ below 0.5 Hz and above 40 Hz.
# The ratio B/A (bottom) is almost the same for every lead (grey). It is the device responses, not
# the ECG, and it flattens at about 150 Hz, where both spectra reach their noise floors.
# %%
fig, ax = plt.subplots(2, 1, sharex=True, figsize=(14, 8), layout="constrained")
ax[0].semilogx(ff[half], 10 * np.log10(SA.mean(0)[half]), color="C0", label="device A")
ax[0].semilogx(ff[half], 10 * np.log10(SB.mean(0)[half]), color="C3", label="device B")
ax[0].set_ylabel("PSD (dB re 1 mV$^2$/Hz)")
ax[0].legend(loc="upper left", bbox_to_anchor=(1.01, 1))
ax[1].semilogx(ff[half], 10 * np.log10(SB[:, half] / SA[:, half]).T, color="0.7", linewidth=0.6)
ax[1].semilogx(ff[half], 10 * np.log10(SB.mean(0)[half] / SA.mean(0)[half]), "k", linewidth=1.5,
               label="mean of the leads")
ax[1].set_ylabel("Ratio B/A (dB)")
ax[1].set_xlabel("Frequency (Hz)")
ax[1].set_ylim(-25, 10)
ax[1].legend(loc="upper left", bbox_to_anchor=(1.01, 1))
for v in ax:
    v.grid(True, which="both")
fig.suptitle("Figure 2. Average spectra of the two devices (top) and their ratio per lead (bottom, grey)")

# %% [markdown]
# ## The equalizer from device B to device A
# One equalizer for the device, designed from the spectra averaged over the 12 leads: Sx is the
# spectrum of B and Sy that of A. Its length is 4001 taps (4 s), which is needed to shape the
# response down to 0.25 Hz (about fs/filter_len). It is linear-phase, so its delay is a constant
# 2000 samples (2 s), which is removed after the filtering. The equalized ECG is then aligned in
# time with the input, and every frequency is delayed equally, so the waveform keeps its shape.
# A minimum-phase equalizer ('MIN_PHASE') has a shorter delay, but it delays each frequency
# differently, which distorts the waveform. The equalizer corrects the magnitude only. The phase of
# device B (the delay and dispersion of its causal filters) is kept.
# %%
filter_len = 4001
h, H2 = equalizer_filter_design(SB.mean(0), SA.mean(0),
                                {"filter_len": filter_len, "smooth_spectrum": False,
                                 "innovation_filter_type": "LINEAR_PHASE"})
delay = (filter_len - 1) // 2
w_h, Hh = freqz(h, 1, ff[half], fs=fs)
print(f"Equalizer: {filter_len} taps, delay {delay / fs:g} s, maximum gain "
      f"{10 * np.log10(H2.max()):.1f} dB")

# %% [markdown]
# ### Figure 3: the equalizer
# What to look for: the magnitude response (top) follows the target $S_y/S_x$ (the gain in dB is
# the same for both). It boosts 40-150 Hz by up to about 12 dB, where B rolls off, and the band
# below 0.5 Hz by up to 17 dB, where B's highpass acts. Above about 200 Hz the gain is 0 dB,
# because both devices give only noise there. Between 0.3 and 3 Hz the 4-s filter ripples by
# +/-2 dB about the target: it cannot follow the target more finely than about fs/filter_len =
# 0.25 Hz. After the 2-s delay is removed, the phase (bottom) is zero at all frequencies: the
# filter is zero-phase.
# %%
fig, ax = plt.subplots(2, 1, sharex=True, figsize=(14, 7), layout="constrained")
ax[0].semilogx(ff[half], 10 * np.log10(H2[half]), color="0.6", linewidth=3, label="target $S_y/S_x$")
ax[0].semilogx(w_h, 20 * np.log10(np.abs(Hh)), "k", linewidth=1, label="equalizer |H|")
ax[0].set_ylabel("Gain (dB)")
ax[0].legend(loc="upper left", bbox_to_anchor=(1.01, 1))
phase = np.angle(Hh * np.exp(2j * np.pi * w_h / fs * delay), deg=True)
ax[1].semilogx(w_h, phase, "k.", markersize=2)
ax[1].set_ylabel("Phase, delay removed (deg)")
ax[1].set_xlabel("Frequency (Hz)")
ax[1].set_yticks([-180, -90, 0, 90, 180])
for v in ax:
    v.grid(True, which="both")
fig.suptitle(f"Figure 3. Equalizer from device B to device A ({filter_len} taps, linear phase)")

# %% [markdown]
# ## Equalization of all the leads
# The log-spectral distance between two spectra is the RMS difference of their logarithms (dB) over
# 0.5-150 Hz, the band where the devices differ and the ECG is above the noise.
# %%
E = fftconvolve(B, h[None, :], axes=1)[:, delay:delay + n]  # equalized B, delay removed
SE = spectra(E)
band = (ff >= 0.5) & (ff <= 150)


def lsd(P, Q):
    return np.sqrt(np.mean((10 * np.log10(P[:, band] / Q[:, band])) ** 2, axis=1))


lsd_before, lsd_after = lsd(SB, SA), lsd(SE, SA)
print("Log-spectral distance to device A (dB), before -> after:")
print("  " + ", ".join(f"{names[k]} {lsd_before[k]:.1f} -> {lsd_after[k]:.1f}" for k in range(L)))

# %% [markdown]
# ### Figure 4: spectra before and after, per lead
# What to look for: in each lead, the spectrum of the equalized B (black) lies on the target, the
# spectrum of A (blue), and no longer on the spectrum of B (red). The equalizer was designed once
# for all the leads.
# %%
fig, ax = plt.subplots(2, 2, sharex=True, sharey=True, figsize=(14, 8), layout="constrained")
for v, k in zip(ax.ravel(), show):
    v.semilogx(ff[half], 10 * np.log10(SB[k, half]), color="C3", linewidth=1, label="device B")
    v.semilogx(ff[half], 10 * np.log10(SA[k, half]), color="C0", linewidth=2.5, label="device A (target)")
    v.semilogx(ff[half], 10 * np.log10(SE[k, half]), "k", linewidth=0.8, label="B equalized")
    v.set_title(f"Lead {names[k]}")
    v.grid(True, which="both")
for v in ax[:, 0]:
    v.set_ylabel("PSD (dB re 1 mV$^2$/Hz)")
for v in ax[1]:
    v.set_xlabel("Frequency (Hz)")
ax[0, 1].legend(loc="upper left", bbox_to_anchor=(1.01, 1))
fig.suptitle("Figure 4. Spectra of four leads: device B, equalized B and the target device A")

# %% [markdown]
# ### Figure 5: the spectral distance per lead
# What to look for: the log-spectral distance to device A falls from 6-9 dB to 1.5-3 dB in every
# lead. The rest is mostly the estimation noise of the spectra and the noise of the two devices.
# %%
fig, ax = plt.subplots(figsize=(14, 4.5), layout="constrained")
xk = np.arange(L)
ax.bar(xk - 0.2, lsd_before, 0.4, color="C3", label="device B")
ax.bar(xk + 0.2, lsd_after, 0.4, color="k", label="B equalized")
ax.set_xticks(xk)
ax.set_xticklabels(names)
ax.set_ylabel("Log-spectral distance to A (dB)")
ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1))
ax.grid(True, axis="y")
ax.set_title("Figure 5. Log-spectral distance to device A over 0.5-150 Hz, per lead")

# %% [markdown]
# ## Is the equalization harmful to the ECG?
# R-peaks are detected by `peak_det_likelihood` in lead II of each version. The beats are averaged
# (median) around the R-peaks of device A, from 250 ms before to 450 ms after. Two measures are
# taken on the median beats. The QRS amplitude is the maximum minus the minimum within R +/- 60 ms.
# The ST level is the value at R + 80 ms minus the PR baseline, which is the median over R - 100 to
# R - 60 ms. These fixed offsets suit this record's heart rate of 60 beats/min.
# %%
peaks = {}
for key, X in (("A", A), ("B", B), ("B equalized", E)):
    _, _, pk, _ = peak_det_likelihood(X[1:2], fs)
    peaks[key] = np.asarray(pk, dtype=int).ravel()
r_ref = peaks["A"]
for key in ("B", "B equalized"):
    d = np.array([np.min(np.abs(peaks[key] - r)) for r in r_ref])
    print(f"R-peaks of {key}: {len(peaks[key])} (A: {len(r_ref)}); all within "
          f"{d.max():.0f} ms of those of A (median offset {np.median(peaks[key][:len(r_ref)] - r_ref):+.0f} ms)")
pre, post = int(0.25 * fs), int(0.45 * fs)
r_ok = r_ref[(r_ref >= pre) & (r_ref < n - post)]
t_beat = np.arange(-pre, post) / fs * 1000   # ms from the R-peak


def median_beat(X):
    return np.median(np.array([X[:, r - pre:r + post] for r in r_ok]), axis=0)


beats = {"A": median_beat(A), "B": median_beat(B), "B equalized": median_beat(E)}
i_r = pre
qrs = slice(i_r - 60, i_r + 61)
pr = slice(i_r - 100, i_r - 59)
print(f"{'lead':>5} | {'QRS amplitude (mV)':^26} | {'ST level at R + 80 ms (uV)':^26}")
print(f"{'':>5} | {'A':>8}{'B':>8}{'B eq':>8}   | {'A':>8}{'B':>8}{'B eq':>8}")
for k in show:
    q = [np.ptp(beats[key][k, qrs]) for key in beats]
    st = [1000 * (beats[key][k, i_r + 80] - np.median(beats[key][k, pr])) for key in beats]
    print(f"{names[k]:>5} | {q[0]:8.3f}{q[1]:8.3f}{q[2]:8.3f}   | {st[0]:8.1f}{st[1]:8.1f}{st[2]:8.1f}")

# %% [markdown]
# ### Figure 6: the median beats
# What to look for: the QRS complexes of the three versions nearly coincide (the QRS amplitudes in
# the table differ by less than 0.15 mV), and the equalizer finds the same 59 R-peaks. The beat of
# device B differs from that of A after the QRS. Its ST segment and T wave are lowered in I, II and
# V5 and raised in V2, by 40 to 190 uV, and the equalized beat keeps this error. This is the
# limit of a magnitude equalizer. The equalizer restores the overall level of the beat, lost by
# B's highpass, but not the ST level relative to the PR baseline (table). The ST distortion of B
# comes from the phase of its causal 0.5 Hz
# highpass: the filter delays the low frequencies unequally, which is why the recommendations above
# require 0.05 Hz for such filters and allow a higher cut-off only for zero-phase digital filters.
# The equalizer restores the power spectrum, but not this phase. It also keeps B's timing (R-peaks
# 2 to 3 ms after those of A). A band that a device removes entirely cannot be restored either, and any
# boost amplifies the noise of the device in that band (see the next section). An equalized
# recording is therefore suited to spectral features and to models trained on another device, not to
# ST measurements.
# %%
fig, ax = plt.subplots(1, len(show), sharex=True, figsize=(14, 4.5), layout="constrained")
for v, k in zip(ax, show):
    v.plot(t_beat, beats["B"][k], color="C3", linewidth=1.2, label="device B")
    v.plot(t_beat, beats["A"][k], color="C0", linewidth=2.5, label="device A")
    v.plot(t_beat, beats["B equalized"][k], "k", linewidth=1, label="B equalized")
    v.set_title(f"Lead {names[k]}")
    v.set_xlabel("Time from R (ms)")
    v.grid(True)
ax[0].set_ylabel("Amplitude (mV)")
ax[-1].legend(loc="upper left", bbox_to_anchor=(1.01, 1))
fig.suptitle("Figure 6. Median beats of four leads: device A, device B and B equalized")

# %% [markdown]
# ## The limit: boosting the noise
# The equalizer above was designed from spectra measured on the recordings. Above about 150 Hz
# these spectra contain the noise of each device, so the gain falls back to about 0 dB there. A
# design from the device responses alone, $|H_A|^2/|H_B|^2$, ignores the noise. It boosts B by up
# to 21 dB around 150 Hz, where B has mostly noise. The `epsilon` parameter floors Sx at
# epsilon*max(Sx), which caps the gain at $\sqrt{\max S_y/(\epsilon \max S_x)}$; here
# epsilon = 0.01 caps it at 20 dB.
# %%
def response(f_hp, f_lp, order_lp):
    b, a = butter(1, f_hp / (fs / 2), "high")
    _, H1 = freqz(b, a, nfft, whole=True)
    b, a = butter(order_lp, f_lp / (fs / 2))
    _, H2_ = freqz(b, a, nfft, whole=True)
    return np.abs(H1 * H2_) ** 2


RA, RB = response(0.05, 150, 4), response(0.5, 40, 2)
hf = (ff > 150) & (ff < 500)


def hf_noise_uV(S):
    """RMS (uV) over 150-500 Hz, from a two-sided PSD (mV^2/Hz)."""
    return 1000 * np.sqrt(2 * np.sum(S[hf]) * fs / nfft)


designs = {"measured spectra": (h, H2)}
for eps in (np.finfo(float).eps, 0.01):
    designs[f"device responses, epsilon = {eps:.2g}"] = equalizer_filter_design(
        RB, RA, {"filter_len": filter_len, "smooth_spectrum": False, "epsilon": eps})
print(f"Noise of lead II over 150-500 Hz: device A {hf_noise_uV(SA[1]):.1f} uV, device B {hf_noise_uV(SB[1]):.1f} uV")
E_designs = {}
for key, (hd, _) in designs.items():
    E_designs[key] = fftconvolve(B[1:2], hd[None, :], axes=1)[:, delay:delay + n]
    print(f"  B equalized from the {key}: {hf_noise_uV(spectra(E_designs[key])[0]):.1f} uV")

# %% [markdown]
# ### Figure 7: a noise-unaware equalizer amplifies the device noise
# What to look for: the equalizer designed from the device responses (red) boosts 100-300 Hz, where
# B holds little ECG. The equalized lead II (bottom, on the T wave) then carries 19.3 uV of noise
# over 150-500 Hz, against 4.4 uV for device A. The epsilon floor (orange) caps the boost (7.7 uV),
# and the design from the measured spectra (black, 4.5 uV) avoids it altogether.
# %%
colors = {"measured spectra": "k", list(designs)[1]: "C3", list(designs)[2]: "C1"}
fig, ax = plt.subplots(2, 1, figsize=(14, 8), layout="constrained")
for key, (hd, _) in designs.items():
    wd, Hd = freqz(hd, 1, ff[half], fs=fs)
    ax[0].semilogx(wd, 20 * np.log10(np.abs(Hd) + 1e-12), color=colors[key], linewidth=1.2, label=key)
ax[0].set_xlabel("Frequency (Hz)")
ax[0].set_ylabel("Equalizer gain (dB)")
ax[0].set_ylim(-40, 25)
ax[0].grid(True, which="both")
ax[0].legend(loc="upper left", bbox_to_anchor=(1.01, 1))
zoom = (t >= 10.75) & (t < 11.05)
ax[1].plot(t[zoom], A[1, zoom], color="C0", linewidth=2.5, label="device A")
for key in designs:
    ax[1].plot(t[zoom], E_designs[key][0, zoom], color=colors[key], linewidth=0.8, label=f"B equalized ({key})")
ax[1].set_xlabel("Time (s)")
ax[1].set_ylabel("Lead II (mV)")
ax[1].grid(True)
ax[1].legend(loc="upper left", bbox_to_anchor=(1.01, 1))
fig.suptitle("Figure 7. Equalizers from the measured spectra and from the device responses (top), "
             "and lead II equalized (bottom, 0.3 s of the T wave)")

# %% [markdown]
# ## Can a feature still tell the devices apart?
# A simple spectral feature is the power over 40-100 Hz relative to the power over 0.5-100 Hz, in
# dB, per lead. A classifier could use it to recognise the device instead of the physiology.
# %%
def hf_ratio_db(S):
    p_hf = S[:, (ff >= 40) & (ff <= 100)].sum(1)
    p_all = S[:, (ff >= 0.5) & (ff <= 100)].sum(1)
    return 10 * np.log10(p_hf / p_all)


feat = {"A": hf_ratio_db(SA), "B": hf_ratio_db(SB), "B equalized": hf_ratio_db(SE)}
for key, v in feat.items():
    print(f"40-100 Hz relative power, {key}: {v.min():.1f} to {v.max():.1f} dB")
for key in ("B", "B equalized"):
    d = feat[key] - feat["A"]
    print(f"Difference {key} - A, per lead: {d.min():+.1f} to {d.max():+.1f} dB")

# %% [markdown]
# ### Figure 8: the device feature before and after the equalization
# What to look for: the feature varies from lead to lead by more than 10 dB, but in every lead
# device B lies 3.9 to 5.3 dB below device A. A model that compares the leads with each other, or
# that is given the lead, separates the two devices perfectly. After the equalization, B lies
# within -0.1 to +0.7 dB of A in every lead, and the device is no longer visible in the feature.
# %%
fig, ax = plt.subplots(figsize=(14, 4.5), layout="constrained")
for j, (key, c) in enumerate((("A", "C0"), ("B", "C3"), ("B equalized", "k"))):
    ax.plot(xk + (j - 1) * 0.2, feat[key], "o", color=c, label=key)
ax.set_xticks(xk)
ax.set_xticklabels(names)
ax.set_ylabel("40-100 Hz / 0.5-100 Hz power (dB)")
ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1))
ax.grid(True)
ax.set_title("Figure 8. A spectral feature that identifies the device, before and after the equalization")
plt.show()
