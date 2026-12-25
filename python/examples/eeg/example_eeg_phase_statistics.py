r"""The statistical framework of the EEG phase analysis toolbox: envelope (Rayleigh, Rician) and phase
distributions, the phasor of a low/high-amplitude narrowband signal, and the detector ROC curves.

This example illustrates the statistical framework of Sameni and Seraj [1], the basis of the EEG
phase analysis toolbox. A narrowband EEG component is modeled as a rhythm, a sinusoid of amplitude
$X$, plus the background activity that falls in the same band, modeled as a narrowband Gaussian
noise of variance $\sigma^2$ (its analytic signal is a circular complex Gaussian noise). Then:

* the envelope of the noise alone follows a Rayleigh distribution, with its mode at $\sigma$;
* the envelope of the rhythm in noise follows a Rician distribution, centered near $X$ when $X$ is
  large compared with $\sigma$;
* the deviation of the instantaneous phase from the phase of the rhythm has a distribution set by
  the single parameter $X/\sqrt{2\sigma^2}$, an SNR of the analytic signal: it concentrates around
  zero as this SNR increases and tends to the uniform distribution on $[-\pi, \pi)$ as it
  decreases.

The last point is why the instantaneous phase, and its derivative the instantaneous frequency, are
unreliable in the low-amplitude epochs of the EEG (the low-amplitude analytic signal, LAAS, epochs
of [2]): where the envelope is small compared with the background, the phase is close to random.
The same distributions give the performance of an envelope detector, which decides whether the
rhythm is present (and therefore whether its phase is meaningful) by comparing the envelope with a
threshold: its receiver operating characteristic (ROC) curves, the probability of detection
versus the SNR for a given probability of false alarm.

What to look for: the areas under the densities are close to 1 (a numerical check); the phase
densities flatten as the noise variance grows; the phasor of a low-amplitude segment wanders around
the origin while that of a high-amplitude segment stays at a large radius with a slowly changing
angle; detection requires a higher SNR for a lower false alarm probability. The robust estimators
of the toolbox (`phase_est_zppp`, `phase_est_tfp`) and the SNR of the analytic signal are shown in
example_eeg_phase_estimation, example_eeg_phase_features and example_eeg_phase_snr.

References:

1. R. Sameni and E. Seraj, "A robust statistical framework for instantaneous electroencephalogram
   phase and frequency estimation and analysis," Physiological Measurement, vol. 38, no. 12,
   pp. 2141-2163, 2017. https://doi.org/10.1088/1361-6579/aa93a1
2. E. Seraj and R. Sameni, "Robust electroencephalogram phase estimation with applications in
   brain-computer interface systems," Physiological Measurement, vol. 38, no. 3, pp. 501-523, 2017.
   https://doi.org/10.1088/1361-6579/aa5bba

Python twin of matlab/examples/eeg/example_eeg_phase_statistics.m.
"""
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import trapezoid
from scipy.signal import hilbert
from scipy.special import erfc, i0, i0e

from oset._compat import colon, randn
from oset.generic.quantization import mround

# %% [markdown]
# ## Envelope and phase distributions
# The first figure shows the Rayleigh densities of the envelope $r$ of the noise alone and the Rician
# densities of the envelope of the rhythm in noise, for the noise variances $\sigma^2$ = 0.2, 1 and 2.5
# and the rhythm amplitude $X = 4.5$ (arbitrary amplitude units): as $\sigma^2$ grows, the Rayleigh
# densities widen and the Rician densities, centered near $X$, widen and shift towards larger values.
# The second figure shows the densities of the phase deviation $\Delta\phi$ (rad) for $\sigma^2$ = 1, 2,
# 5, 10, 20 and 100, that is $X/\sqrt{2\sigma^2}$ from 3.2 down to 0.32: the narrow peak at zero of the
# high SNRs flattens towards the uniform density $1/(2\pi)$. The printed areas (Rayleigh, Rician) are
# a numerical check.
# %%
# Envelope and phase distributions
nvar = np.array([0.2, 1, 2.5])
nvar2 = np.array([1, 2, 5, 10, 20, 100])
X = 4.5
r = colon(0, 0.001, 10)
phi = colon(-np.pi, 0.001, np.pi)
RayleighD = np.array([r / v * np.exp(-r ** 2 / (2 * v)) for v in nvar])
RicianD = np.array([r / v * np.exp(-(r ** 2 + X ** 2) / (2 * v)) * i0(X * r / v) for v in nvar])
PhaseD = np.zeros((len(nvar2), len(phi)))
for k, v in enumerate(nvar2):
    a = X / np.sqrt(2 * v)
    PhaseD[k] = (np.exp(-a ** 2) + a * np.sqrt(np.pi) * np.cos(phi) * np.exp(-a ** 2 * np.sin(phi) ** 2)
                 * erfc(-a * np.cos(phi))) / 2 / np.pi
areas = np.column_stack([RayleighD.sum(axis=1), RicianD.sum(axis=1)]) * (r[1] - r[0])  # close to 1
print("areas =\n", areas)
plt.figure()
plt.plot(r, RayleighD.T, linewidth=2)
plt.plot(r, RicianD.T, linewidth=2)
plt.axis([r.min(), r.max(), 0, 1.5])
plt.grid(True)
plt.xlabel("r_n")
plt.ylabel("Rayleigh and Rician densities")
plt.figure()
plt.plot(phi, PhaseD.T, linewidth=2)
plt.xlim(-3, 3)
plt.grid(True)
plt.xlabel("delta phi_n")

# %% [markdown]
# ## A narrowband signal in noise
# A 20 Hz carrier with a slowly varying frequency (19 to 21 Hz) and an amplitude that changes sign, in
# white noise (SNR 25 dB, sampled at 400 Hz); its analytic signal by the Hilbert transform. The figure
# shows the signal and its envelope (top), the instantaneous phase relative to the 20 Hz carrier (rad,
# middle) and the instantaneous frequency against the true one (Hz, bottom). Even at 25 dB, where the
# envelope passes close to zero, the phase jumps (by $\pi$ at a sign change of the amplitude) and the
# instantaneous frequency spikes far outside the 19 to 21 Hz range: the local SNR of the analytic
# signal is low there, although the SNR of the whole signal is high.
# %%
# A narrowband signal with a time-varying amplitude and frequency in noise
fs, snr = 400, 25
N = int(mround(2.0 * fs))
f0 = 20
t = np.arange(N) / fs
f = np.sin(2 * np.pi * 0.8 * t) + f0
A = np.sin(2 * np.pi * 1.1 * t) + 0.7 * np.sin(2 * np.pi * 3.3 * t + np.pi / 3)
s = A * np.sin(2 * np.pi * np.cumsum(f) / fs)
x = s + np.sqrt(np.var(s, ddof=1) / 10 ** (snr / 10)) * randn(1, N).ravel()
xa = hilbert(x)
ph = np.unwrap(np.arctan2(xa.imag, xa.real))
theta = ph - 2 * np.pi * f0 * t
fhat = fs * np.diff(np.concatenate([[ph[0]], ph])) / 2 / np.pi
fig, ax = plt.subplots(3, 1, sharex=True, figsize=(14, 7.2), constrained_layout=True)
ax[0].plot(t, x)
ax[0].plot(t, np.abs(xa), "r--", linewidth=2)
ax[0].set_ylabel("Amplitude")
ax[1].plot(t, theta, linewidth=2)
ax[1].set_ylabel("IP (rad)")
ax[2].plot(t, fhat, "r")
ax[2].plot(t, f, "b--", linewidth=2)
ax[2].set_ylim(-20, 75)
ax[2].set_ylabel("IF (Hz)")
ax[2].set_xlabel("time(s)")
for a in ax:
    a.grid(True)

# %% [markdown]
# ## The phasor at low and high amplitudes
# Polar plots of the analytic signal relative to the carrier (angle: the phase of the middle panel
# above; radius: the envelope), over 20 ms where the envelope is close to zero (0.41 to 0.43 s, left)
# and over 80 ms where it is large (0.28 to 0.36 s, right). At a high amplitude the phasor stays in a
# small cluster at a large radius: its angle, the phase relative to the carrier, changes slowly and
# little. At a low amplitude it wanders around the origin and its angle changes erratically: the
# regime of the flat phase densities of the first section.
# %%
I1 = np.arange(int(mround(0.41 * fs)), int(mround(0.43 * fs)) + 1) - 1  # low amplitude
I2 = np.arange(int(mround(0.28 * fs)), int(mround(0.36 * fs)) + 1) - 1  # high amplitude
fig = plt.figure(figsize=(10, 5))
for k, (I, title) in enumerate(((I1, "Low-amplitude"), (I2, "High-amplitude")), 1):
    a = fig.add_subplot(1, 2, k, projection="polar")
    a.plot(theta[I], np.abs(xa[I]), "b-o")
    a.set_title(f"Phasor Representation in {title}")

# %% [markdown]
# ## ROC curves of the envelope detector
# The envelope detector declares the rhythm present when the envelope exceeds a threshold. For a
# unit-variance noise, the probability of false alarm $P_{fa}$ (the Rayleigh tail above the
# threshold $T$) gives $T = \sqrt{-2 \ln P_{fa}}$, and the probability of detection is the Rician tail
# above $T$; the SNR is $X^2/(2\sigma^2)$ in dB. The curves show that a lower false alarm probability
# requires a higher SNR for the same detection probability: about 12 dB for a 90% detection at
# $P_{fa} = 10^{-4}$ (read from the plot).
# %%
# ROC curves of the envelope (nonfluctuating noncoherent) detector
pfa = np.array([1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-8])  # false alarm probabilities
snr_db = colon(-5, 0.25, 20)
rr = colon(0, 0.001, 40)
pd = np.zeros((len(pfa), len(snr_db)))
for i, p in enumerate(pfa):
    T = np.sqrt(-2 * np.log(p))  # threshold of the unit-variance Rayleigh envelope
    m = rr >= T
    for j, sdb in enumerate(snr_db):
        a = np.sqrt(2 * 10 ** (sdb / 10))
        rician = rr * np.exp(-(rr - a) ** 2 / 2) * i0e(a * rr)  # with the scaled Bessel function
        pd[i, j] = trapezoid(rician[m], rr[m])
plt.figure()
plt.plot(snr_db, pd.T, linewidth=2)
plt.grid(True)
plt.xlabel("Signal-to-Noise Ratio (dB)")
plt.ylabel("Probability of Detection (p_d)")
plt.legend([f"P_fa = {p:g}" for p in pfa], loc="lower right")
plt.show()
