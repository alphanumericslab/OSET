r"""The ECG in time, time-scale, time-frequency and frequency: a tutorial on ECG spectral analysis.

An ECG can be looked at in several domains, each showing something the others hide:

* in time, the shape of every beat (P wave, QRS complex, T wave);
* in frequency, the power spectral density (PSD), which shows where the energy of the whole record
  lies: the line structure at multiples of the heart rate, the P and T waves at the low end, the QRS
  complex up to about 40 Hz, and possibly the powerline interference (50 or 60 Hz);
* in time-frequency (the spectrogram, a short-time Fourier transform), how that spectrum changes from
  beat to beat, at a resolution set by the window length;
* in time-scale (the continuous wavelet transform, CWT), the same with a resolution that adapts to the
  frequency: short windows at high frequencies (the QRS), long windows at low frequencies (P and T).

This example goes through the four views on one lead of a PTB record, and shows how the choices of a
spectral estimate (periodogram or Welch, window, segment length, overlap) change the PSD: the
trade-offs between bias (leakage), variance and frequency resolution.

What to look for: the heart-rate harmonics in the PSD and how the segment length resolves them; the
leakage of the rectangular window; the variance reduction of Welch's averaging; the vertical QRS
stripes of the spectrogram and the scalogram, and their time-frequency trade-off.

All the estimates are computed in the example by explicit formulas (the windows, Welch's method, the
short-time Fourier transform and a Morlet CWT computed through the FFT), so that the MATLAB twin gives
the same numbers without any toolbox.

References: P. Welch, "The use of fast Fourier transform for the estimation of power spectra," IEEE
Trans. Audio Electroacoust., 15(2):70-73, 1967, doi:10.1109/TAU.1967.1161901. F. J. Harris, "On the use
of windows for harmonic analysis with the discrete Fourier transform," Proc. IEEE, 66(1):51-83, 1978,
doi:10.1109/PROC.1978.10837. C. Torrence and G. P. Compo, "A practical guide to wavelet analysis,"
Bull. Amer. Meteor. Soc., 79(1):61-78, 1998, doi:10.1175/1520-0477(1998)079<0061:APGTWA>2.0.CO;2.
S. Mallat, A Wavelet Tour of Signal Processing, 3rd ed., Academic Press, 2009. P. S. Addison, "Wavelet
transforms and the ECG: a review," Physiol. Meas., 26(5):R155-R199, 2005,
doi:10.1088/0967-3334/26/5/R01. N. V. Thakor, J. G. Webster and W. J. Tompkins, "Estimation of QRS
complex power spectra for design of a QRS filter," IEEE Trans. Biomed. Eng., 31(11):702-706, 1984,
doi:10.1109/TBME.1984.325393. G. D. Clifford, F. Azuaje and P. E. McSharry (eds.), Advanced Methods and
Tools for ECG Data Analysis, Artech House, 2006.

Python twin of matlab/examples/ecg/example_ecg_spectrum.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset.ecg import peak_det_local_search
from oset.generic.filters import lp_filter_zero_phase


# %% [markdown]
# ## Spectral estimators, written out
# The windows (symmetric, $n = 0, \dots, L-1$; Harris, 1978), Welch's PSD (Welch, 1967: the
# periodograms of the windowed segments, averaged; a single segment with the rectangular window is the
# periodogram), the short-time Fourier transform (the PSD of each windowed frame) and a Morlet CWT. The
# PSDs are one-sided, in (units of x)$^2$/Hz: $|X(f)|^2 / (f_s \sum_n w[n]^2)$, doubled except at 0 Hz
# and Nyquist, so that their integral over frequency is the power of the signal.
#
# The CWT uses the analytic Morlet wavelet in the frequency domain, $\hat\psi(s\omega) =
# 2 e^{-(s\omega - \omega_0)^2/2}$ for $\omega > 0$ (Torrence and Compo, 1998, without their
# normalization constant): a Gaussian band-pass filter centered on $\omega_0 / s$ whose relative
# bandwidth is the same at every scale $s$. The scale of the pseudo-frequency $f$ (Hz) is
# $s = \omega_0 / (2 \pi f)$, and the peak gain 2 makes $|W|$ the amplitude of a sinusoid of frequency $f$
# (the analytic filter keeps the positive half of its spectrum). It is computed for every scale by one
# FFT product, which is the convolution of the signal with the wavelet (circular: the edges of the record
# are affected, the cone of influence, so the plots show the middle of the record).
# %%
def window(name, L):
    """Symmetric window of L samples: rectangular, hann, hamming or blackman (Harris, 1978)."""
    n = np.arange(L)
    c = np.cos(2 * np.pi * n / (L - 1))
    if name == "rectangular":
        return np.ones(L)
    if name == "hann":
        return 0.5 - 0.5 * c
    if name == "hamming":
        return 0.54 - 0.46 * c
    if name == "blackman":
        return 0.42 - 0.5 * c + 0.08 * np.cos(4 * np.pi * n / (L - 1))
    raise ValueError(name)


def one_sided(P, nfft):
    """One-sided spectrum (the first axis of P holds the nfft DFT bins): bins 0 ... floor(nfft/2),
    doubled except at 0 Hz and (for an even nfft) Nyquist."""
    P = P[: nfft // 2 + 1].copy()
    P[1:(nfft + 1) // 2] *= 2
    return P


def welch_psd(x, w, noverlap, nfft, fs):
    """Welch PSD of x with the window w (segments of len(w) samples overlapping by noverlap), nfft-point
    DFT: (pxx in (units of x)^2/Hz, f in Hz, number of segments)."""
    L = len(w)
    hop = L - noverlap
    K = (len(x) - noverlap) // hop  # number of full segments
    P = np.zeros(nfft)
    for k in range(K):
        P += np.abs(np.fft.fft(x[k * hop:k * hop + L] * w, nfft)) ** 2
    pxx = one_sided(P / (K * fs * np.sum(w ** 2)), nfft)
    return pxx, np.arange(len(pxx)) * fs / nfft, K


def stft_psd(x, w, hop, nfft, fs):
    """Spectrogram of x: the PSD of the frames x[k*hop : k*hop + len(w)] * w ((units of x)^2/Hz,
    frequencies x frames), the frequencies (Hz) and the frame centers (s from the start of x)."""
    L = len(w)
    K = (len(x) - L) // hop + 1
    S = np.zeros((nfft // 2 + 1, K))
    for k in range(K):
        S[:, k] = one_sided(np.abs(np.fft.fft(x[k * hop:k * hop + L] * w, nfft)) ** 2, nfft)
    S /= fs * np.sum(w ** 2)
    return S, np.arange(nfft // 2 + 1) * fs / nfft, (np.arange(K) * hop + (L - 1) / 2) / fs


def cwt_morlet(x, freqs, fs, w0):
    """CWT of x with the analytic Morlet wavelet (central angular frequency w0, rad) at the
    pseudo-frequencies freqs (Hz): complex array, len(freqs) x len(x), in the units of x."""
    N = len(x)
    X = np.fft.fft(x)
    omega = 2 * np.pi * np.arange(N) * fs / N  # angular frequencies of the DFT bins (rad/s)
    positive = (np.arange(N) > 0) & (np.arange(N) < N / 2)
    W = np.zeros((len(freqs), N), dtype=complex)
    for i, f in enumerate(freqs):
        s = w0 / (2 * np.pi * f)  # scale (s) of the pseudo-frequency f
        W[i] = np.fft.ifft(X * 2 * np.exp(-((s * omega - w0) ** 2) / 2) * positive)
    return W


def psd_figure(curves, title, zoom_hz, markers):
    """Two panels of PSDs (dB re 1 mV^2/Hz): (a) 0 to fs/2, (b) zoom 0 to zoom_hz with the heart-rate
    harmonics; curves: [(f, pxx, style, label)]."""
    fig, ax = plt.subplots(1, 2, figsize=(15, 5.5), layout="constrained")
    for f, pxx, style, label in curves:
        for a in ax:
            a.plot(f, 10 * np.log10(pxx), color=style, lw=1, label=label)
    ax[0].axvspan(*markers["qrs_band"], color="0.85", zorder=0, label="QRS band (5-15 Hz)")
    ax[0].axvline(markers["mains"], color="k", ls=":", lw=1, label=f"{markers['mains']} Hz (mains)")
    ax[0].set_xlim(0, markers["fs"] / 2)
    ax[0].set_title("(a) 0 to fs/2")
    for k in range(1, int(zoom_hz / markers["hr"]) + 1):
        ax[1].axvline(k * markers["hr"], color="r", ls=":", lw=1,
                      label="multiples of the heart rate" if k == 1 else None)
    ax[1].set_xlim(0, zoom_hz)
    inside = np.concatenate([10 * np.log10(pxx[f <= zoom_hz]) for f, pxx, _, _ in curves])
    ax[1].set_ylim(inside.min() - 3, inside.max() + 12)  # the curves of the zoom, with room for the legend
    ax[1].set_title(f"(b) Zoom on 0-{zoom_hz} Hz")
    for a in ax:
        a.grid(True)
        a.set_xlabel("frequency (Hz)")
        a.set_ylabel("PSD (dB re 1 mV$^2$/Hz)")
        a.legend(loc="upper right", fontsize=9)
    fig.suptitle(title, fontsize=14)
    return fig, ax


# %% [markdown]
# ## Data
# Lead V3 (lead 9) of sample record ecg_0011 (PTB, 15 leads, 60 s at 1 kHz, in mV). The baseline wander
# is removed by subtracting a zero-phase lowpass at 0.7 Hz (below the heart rate, so that the P and T
# waves are kept). The heart rate, from the R-peaks (`peak_det_local_search`, given an approximate rate
# of 1 Hz), sets the markers of its multiples in the spectra; PTB was recorded in Germany, so a mains
# line would be at 50 Hz.
# %%
rec = load_sample("ecg_0011")
fs = rec["fs"]
data = rec["data"][8]
x = data - lp_filter_zero_phase(data, 0.7 / fs)  # baseline wander removal
t = np.arange(len(x)) / fs
peaks, _ = peak_det_local_search(x, 1 / fs)  # approximate heart rate: 1 Hz
hr = 1 / np.median(np.diff(np.flatnonzero(peaks)) / fs)  # heart rate (Hz)
markers = {"hr": hr, "qrs_band": (5, 15), "mains": 50, "fs": fs}
print(f"{len(x) / fs:.0f} s at {fs:.0f} Hz; heart rate {hr:.3f} Hz ({60 * hr:.1f} beats per minute)")

# %% [markdown]
# ## 1. The ECG in time
# A 4 s segment (20-24 s, about four beats): long enough to show the rhythm, short enough to see the
# shape of each beat. What to look for: the P wave, the QRS complex (the fast, large deflection, which
# carries the high frequencies) and the T wave (slow, low frequencies) of every beat.
# %%
seg = (t >= 20) & (t < 24)
plt.figure(figsize=(15, 4), layout="constrained")
plt.plot(t[seg], x[seg], "b", lw=1, label="ECG, lead V3")
plt.grid(True)
plt.xlabel("time (s)")
plt.ylabel("amplitude (mV)")
plt.legend(loc="upper right")
plt.title("1. The ECG in time (ecg_0011, lead V3, 20-24 s)")

# %% [markdown]
# ## 2. Periodogram and Welch's method
# The periodogram (the squared magnitude of the DFT of the whole 60 s, rectangular window) has the finest
# resolution ($1/60$ Hz) but its variance does not decrease with the record length: each bin fluctuates
# by about its own mean (a chi-square variable with two degrees of freedom). Welch's method (1967) cuts the
# record into segments (here Hann windows of 4 s with 50% overlap), and averages their periodograms: the
# variance drops roughly with the number of segments, at the cost of a coarser resolution
# (about $1/4$ Hz, the reciprocal of the segment length, widened by the window).
#
# What to look for: the periodogram (gray) scatters over about 20 dB; the Welch estimate (blue) is a
# smooth curve through it. In the zoom (b), the peaks at multiples of the heart rate (dotted lines), the
# line structure of a quasi-periodic signal. Most of the energy lies below 40 Hz; the QRS band (gray,
# 5-15 Hz, where the QRS energy peaks: Thakor et al., 1984) holds the QRS complexes.
# %%
N = len(x)
p_per, f_per, _ = welch_psd(x, window("rectangular", N), 0, N, fs)  # the periodogram
L4 = int(4 * fs)  # 4 s segments: 0.25 Hz bins, a quarter of the heart rate
p_welch, f_welch, K = welch_psd(x, window("hann", L4), L4 // 2, L4, fs)
print(f"Welch: {K} segments of {L4 / fs:.0f} s")
psd_figure([(f_per, p_per, "0.6", "periodogram (60 s, rectangular)"),
            (f_welch, p_welch, "b", f"Welch (Hann, 4 s, 50% overlap, {K} segments)")],
           "2. The periodogram and Welch's method", 10, markers)

# %% [markdown]
# ## 3. Windows: leakage
# Every segment is a product of the signal with the window, so the spectrum is convolved with the
# spectrum of the window: its main lobe blurs the peaks, and its side lobes leak power from the strong
# low frequencies to the whole band (Harris, 1978). The rectangular window has the narrowest main lobe
# but high side lobes (-13 dB, decaying slowly); Hann (-31 dB), Hamming (-43 dB, but decaying slowly) and
# Blackman (-58 dB) trade a wider main lobe for lower side lobes. All here with 4 s segments and 50%
# overlap.
#
# What to look for: above about 100 Hz the rectangular window's estimate stays tens of dB above the
# others: that floor is the leakage of the low-frequency power, not the ECG; Hann and Blackman reach the
# lowest floor. In the zoom, the harmonics are sharper with the rectangular window and wider with
# Blackman (the main-lobe width).
# %%
curves = []
for name, style in (("rectangular", "C0"), ("hamming", "C1"), ("hann", "C2"), ("blackman", "C3")):
    pxx, f, _ = welch_psd(x, window(name, L4), L4 // 2, L4, fs)
    curves.append((f, pxx, style, f"{name} (4 s, 50% overlap)"))
psd_figure(curves, "3. The window: leakage and main-lobe width (Welch, 4 s segments)", 10, markers)

# %% [markdown]
# ## 4. Segment length: resolution versus variance
# Hann windows with 50% overlap, of 16 s, 4 s and 1 s. A longer segment gives a finer resolution (bins of
# 0.0625, 0.25 and 1 Hz) but fewer segments to average, hence more variance.
#
# What to look for: with 1 s segments the harmonics of the heart rate are merged into a smooth envelope
# (the resolution is the heart rate itself); with 4 s they are resolved; with 16 s they are sharp but the
# estimate is noisier between them.
# %%
curves = []
for Ls, style in ((16, "C3"), (4, "C0"), (1, "C1")):  # the noisiest first, under the others
    L = int(Ls * fs)
    pxx, f, K = welch_psd(x, window("hann", L), L // 2, L, fs)
    curves.append((f, pxx, style, f"Hann, {Ls} s segments ({K} segments)"))
psd_figure(curves, "4. The segment length: frequency resolution versus variance (Welch, Hann, 50% overlap)",
           10, markers)

# %% [markdown]
# ## 5. Overlap
# Hann windows of 2 s with 0%, 50% and 75% overlap. Overlap gives more segments from the same record; with
# a tapered window it recovers the data that the window attenuates at the segment edges, so up to about
# 50% overlap the variance decreases, beyond it the segments are too correlated to help much (Welch,
# 1967). The table gives the number of segments and an empirical measure of the variance: the
# bin-to-bin fluctuation of the estimate over 150-450 Hz (the standard deviation of the differences of
# adjacent bins in dB, divided by $\sqrt{2}$; the true PSD changes little from one 0.5 Hz bin to the next
# there, so the differences are mostly estimation noise).
#
# What to look for: the curves have the same shape and resolution; the fluctuation drops from 0% to 50%
# overlap and not further at 75%, although the number of segments doubles again.
# %%
L2 = int(2 * fs)
curves = []
print(f"{'overlap':>8s} {'segments':>9s} {'fluctuation over 150-450 Hz (dB)':>33s}")
for ov, style in ((0, "C1"), (0.5, "C0"), (0.75, "C3")):
    pxx, f, K = welch_psd(x, window("hann", L2), int(ov * L2), L2, fs)
    band = (f >= 150) & (f <= 450)
    fluctuation = np.std(np.diff(10 * np.log10(pxx[band])), ddof=1) / np.sqrt(2)
    print(f"{100 * ov:7.0f}% {K:9d} {fluctuation:33.2f}")
    curves.append((f, pxx, style, f"Hann, 2 s, {100 * ov:.0f}% overlap ({K} segments)"))
psd_figure(curves, "5. The overlap (Welch, Hann, 2 s segments)", 10, markers)

# %% [markdown]
# ## 6. Time-frequency: the spectrogram
# The short-time Fourier transform: the PSD of Hann-windowed frames every 20 ms (`hop`), with a 4096-point
# DFT (zero padding, for a smooth display), computed on the whole record and shown over 15-25 s and
# 0-40 Hz in dB re 1 mV$^2$/Hz (60 dB of dynamic range below the maximum). The
# window length sets the trade-off: (a) 0.25 s frames resolve each beat in time but blur frequency (about
# 4 Hz); (b) 2 s frames resolve the harmonics of the heart rate (0.5 Hz) but smear the beats over 2 s
# (the uncertainty principle: the product of the time and frequency resolutions is bounded below).
#
# What to look for: in (a), a vertical stripe for each QRS complex, reaching 40 Hz and above, between
# beats only the low frequencies; in (b), horizontal lines at the multiples of the heart rate, nearly
# constant in time.
# %%
hop = int(0.02 * fs)  # 20 ms between frames
nfft = 4096  # DFT length (zero padding of the frames)
view = (t >= 15) & (t < 25)  # 10 s shown
fig, ax = plt.subplots(1, 2, figsize=(15, 5.5), layout="constrained")
for a, Ls, label in zip(ax, (0.25, 2), ("(a) 0.25 s frames: fine time, coarse frequency",
                                        "(b) 2 s frames: fine frequency, coarse time")):
    S, f, tc = stft_psd(x, window("hann", int(Ls * fs)), hop, nfft, fs)
    keep = f <= 40
    shown = (tc >= 15) & (tc <= 25)
    SdB = 10 * np.log10(S[np.ix_(keep, shown)])
    im = a.pcolormesh(tc[shown], f[keep], SdB, shading="auto", cmap="viridis")
    im.set_clim(SdB.max() - 60, SdB.max())  # 60 dB of dynamic range
    a.set_xlim(15, 25)
    a.set_xlabel("time (s)")
    a.set_ylabel("frequency (Hz)")
    a.set_title(label)
    fig.colorbar(im, ax=a, label="PSD (dB re 1 mV$^2$/Hz)")
fig.suptitle("6. Time-frequency: the spectrogram (Hann frames every 20 ms)", fontsize=14)

# %% [markdown]
# ## 7. Time-scale: the continuous wavelet transform
# The Morlet CWT ($\omega_0 = 6$ rad, a common choice that keeps the wavelet nearly analytic: Torrence and
# Compo, 1998) at 64 pseudo-frequencies log-spaced from 0.5 to 80 Hz, computed on the whole record and
# shown over 15-25 s (away from the edges), as the scalogram $|W|$ in dB re 1 mV, with the ECG above it on
# the same time axis. The time resolution of the wavelet at frequency $f$ is about $\omega_0 / (2\pi f)$
# (1 s at 1 Hz, 0.1 s at 10 Hz) and its frequency resolution about $f / \omega_0$: unlike the
# spectrogram, the trade-off changes with the frequency (Mallat, 2009; Addison, 2005).
#
# What to look for: each QRS complex is a narrow vertical ridge reaching high frequencies, sharply located
# in time; the T waves show as blobs at a few Hz after each QRS; below about 2 Hz the beats merge into
# bands at the heart rate (the long wavelets span several beats).
# %%
freqs = np.geomspace(0.5, 80, 64)  # pseudo-frequencies (Hz)
W = cwt_morlet(x, freqs, fs, 6)
fig, ax = plt.subplots(2, 1, figsize=(15, 8), sharex=True, height_ratios=(1, 2.5), layout="constrained")
ax[0].plot(t[view], x[view], "b", lw=1, label="ECG, lead V3")
ax[0].set_ylabel("amplitude (mV)")
ax[0].grid(True)
ax[0].legend(loc="upper right")
ax[0].set_title("(a) The ECG")
scal = 20 * np.log10(np.abs(W[:, view]))
im = ax[1].pcolormesh(t[view][::5], freqs, scal[:, ::5], shading="auto", cmap="viridis")  # every 5 ms
im.set_clim(scal.max() - 50, scal.max())  # 50 dB of dynamic range
ax[1].set_yscale("log")
ax[1].set_xlabel("time (s)")
ax[1].set_ylabel("pseudo-frequency (Hz)")
ax[1].set_xlim(15, 25)
ax[1].set_title("(b) Scalogram |W| (Morlet, $\\omega_0$ = 6 rad)")
fig.colorbar(im, ax=ax, shrink=0.6, anchor=(0, 0), label="|W| (dB re 1 mV)")  # both panels keep one width
fig.suptitle("7. Time-scale: the continuous wavelet transform", fontsize=14)
plt.show()
