"""ECG denoising with beat models: Gaussian processes in the time and phase domains, and wavelets.

The ECG is quasi-periodic: its beats resemble each other. The Gaussian process (GP) denoisers use
this: the beats, aligned on their R-peaks, give an average beat (the prior mean) and the
beat-to-beat variance around it (the prior variance); the noise variance is estimated from the
spread of the aligned beats (or given). Each sample is then estimated by the Gaussian
posterior mean, a weighted mix of the noisy sample and the average beat:

* `ecg_den_time_domain_gp`: the beats are aligned in time (samples after the R-peak);
* `ecg_den_phase_domain_gp`: the beats are aligned in cardiac phase (the RR interval mapped to
  [-pi, pi)), which follows the changes of the heart rate.

`ecg_den_wavelet` is a model-free reference: wavelet shrinkage (wden) with several wavelets and
decomposition levels, combined sample by sample by their median (a majority vote) and mean.

What to look for: the GP denoisers improve the SNR by a few dB, and their noise variance estimate is
close to the true one; with only ten beats the average beat is itself noisy, which limits their gain,
and the gain of the time-domain GP grows with the number of beats averaged. The phase-domain GP
places the T wave at a fixed fraction of the RR interval, which is not where it is when the RR interval
changes: its gain saturates. The wavelet denoiser does not need the R-peaks and does best on this
white noise. Try the median beat (BEAT_AVG_METHOD 'MEDIAN'), the noise variance estimate 'MIN' (the
smallest STD, which underestimates the noise here) or a lower SNR.

References: M. Dumitru, Q. Li, E. A. Perez Alday, A. Bahrami Rad, G. D. Clifford and R. Sameni, "A
data-driven Gaussian process filter for electrocardiogram denoising," arXiv:2301.02607, 2023,
doi:10.48550/arXiv.2301.02607 (the GP denoisers); R. Sameni, C. Jutten and M. B. Shamsollahi,
"Multichannel electrocardiogram decomposition using periodic component analysis," IEEE Trans. Biomed.
Eng., 55(8):1935-1940, 2008, doi:10.1109/TBME.2008.919714 (the cardiac phase); D. L. Donoho and I. M.
Johnstone, "Adapting to unknown smoothness via wavelet shrinkage," J. Amer. Stat. Assoc.,
90(432):1200-1224, 1995, doi:10.1080/01621459.1995.10476626 (the SURE threshold of the wavelet denoiser).

Python twin of matlab/examples/ecg/example_ecg_beat_model_denoising.m.
"""
import sys
import warnings
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset._compat import rand
from oset.ecg.denoising import ecg_den_phase_domain_gp, ecg_den_time_domain_gp, ecg_den_wavelet
from oset.ecg.peak_detection import peak_det_likelihood
from oset.generic.filters import lp_filter_zero_phase
from oset.generic.random import rng

# pywt warns that the deepest level of ecg_den_wavelet (9) leaves every coefficient with boundary effects on
# 10 s at 1000 Hz; the level is one of the default configurations combined by their median, so the warning is
# not shown here.
warnings.filterwarnings("ignore", "Level value of 9 is too high", UserWarning)

# %% [markdown]
# ## Data: 10 s of lead II of a 15-lead ECG with white noise at 10 dB SNR
# Record ecg_0011 (PTB, 1000 Hz, mV), lead II: a regular rhythm, as the beat models assume. The
# baseline is removed by a zero-phase lowpass at 0.7 Hz (below the heart rate), and uniform white
# noise (rand after rng(0), the same numbers in MATLAB and Python) is scaled to an SNR of 10 dB.
# The R-peaks are detected on the noisy ECG by `peak_det_likelihood` (its default parameters).
# %%
rec = load_sample("ecg_0011")
fs = rec["fs"]
duration = 10.0  # s: about ten beats, quick to run
s = rec["data"][1, :round(duration * fs)]
s = s - lp_filter_zero_phase(s, 0.7 / fs)  # 0.7 Hz: below the heart rate
snr_in = 10.0  # dB
rng(0)
noise = rand(1, len(s)).ravel() - 0.5
noise = noise * np.std(s) / np.std(noise) * 10 ** (-snr_in / 20)
noise_var = np.var(noise)  # mV^2, the true noise variance
x = s + noise
t = np.arange(len(x)) / fs
peaks = peak_det_likelihood(x, fs)[0]


def snr(y):
    return 10 * np.log10(np.sum(s ** 2) / np.sum((np.ravel(y) - s) ** 2))


print(f"{int(np.sum(peaks))} R-peaks; input SNR {snr(x):.2f} dB; noise variance {noise_var:.4g} mV^2")

# %% [markdown]
# ## Gaussian process denoisers
# The average beat is the mean of the aligned beats (BEAT_AVG_METHOD 'MEAN'). The noise variance
# is estimated from the standard deviations (STD) of the aligned beats over the samples (or phase
# bins) of the beat: NOISE_VAR_EST_METHOD 'PERCENTILE' with p = 50 takes their median, a robust
# estimate because the beat-to-beat variability is small over most of the beat and only adds to
# the noise near the QRS complex. The third output is the estimated noise variance (mV^2).
#
# The figure shows the intermediate step, the prior: the second output of each denoiser is the
# average beat placed at every beat (stretched to the RR interval in the phase domain). The
# posterior estimate (the output) lies between this prior and the noisy samples. The prior is
# itself slightly noisy: an average of about ten beats reduces the noise by sqrt(10) only. What to
# look for: the two priors agree on the QRS complex, but the phase-domain T wave (dashed) ends later
# than the time-domain one: averaging in phase places the T wave at a fixed fraction of the RR interval,
# while its true position follows the QRS complex more closely than the RR interval.
# %%
gp_params = {"BEAT_AVG_METHOD": "MEAN", "NOISE_VAR_EST_METHOD": "PERCENTILE", "p": 50}  # p in percent: the median STD
y_time, prior_time, nvar_time = ecg_den_time_domain_gp(x, peaks, gp_params)
y_phase, prior_phase, nvar_phase = ecg_den_phase_domain_gp(x, peaks, gp_params)
print(f"ecg_den_time_domain_gp : output SNR {snr(y_time):6.2f} dB, estimated noise variance "
      f"{np.ravel(nvar_time)[0]:.4g} mV^2")
print(f"ecg_den_phase_domain_gp: output SNR {snr(y_phase):6.2f} dB, estimated noise variance "
      f"{np.ravel(nvar_phase)[0]:.4g} mV^2")
zoom = (1.5, 3.5)  # s: two beats
plt.figure(figsize=(14, 4))
plt.plot(t, x, color="0.75", lw=0.6, label="noisy ECG")
plt.plot(t, np.ravel(prior_time), "b", lw=1.2, label="prior mean, time domain (average beat at every beat)")
plt.plot(t, np.ravel(prior_phase), "g--", lw=1.2, label="prior mean, phase domain")
plt.xlim(*zoom)
plt.xlabel("time (s)")
plt.ylabel("mV")
plt.title("The GP prior: the average beat repeated at every R-peak (the phase-domain T wave is late)")
plt.legend(loc="upper left", bbox_to_anchor=(1.01, 1), fontsize=8)
plt.grid(True)
plt.tight_layout()

# %% [markdown]
# ## Wavelet denoiser
# The default configurations of `ecg_den_wavelet`: soft thresholding with Stein's unbiased risk
# rule ('rigrsure'), the noise level estimated at the first level ('sln'), decomposition levels 5,
# 7 and 9, and nine wavelets (27 configurations). The outputs are their sample-wise median and mean.
#
# The figure compares the three denoised ECGs with the original recording on the same two beats:
# the residual noise of the GP outputs is visible between the waves, where the prior variance (the
# beat-to-beat variability plus the noise) lets the noisy samples through; the wavelet output
# follows the original closely. The second figure shows what each output gets wrong: its error
# (output minus original recording) on the same axes for the three denoisers.
# %%
y_wmed, y_wmean = ecg_den_wavelet(x)
print(f"ecg_den_wavelet (median): output SNR {snr(y_wmed):6.2f} dB")
print(f"ecg_den_wavelet (mean)  : output SNR {snr(y_wmean):6.2f} dB")

results = {"time-domain GP": y_time, "phase-domain GP": y_phase, "wavelet (median)": y_wmed}
fig, ax = plt.subplots(len(results), 1, figsize=(14, 8), sharex=True)
for a, (name, y) in zip(ax, results.items()):
    a.plot(t, x, color="0.75", lw=0.6, label=f"noisy ({snr(x):.1f} dB)")
    a.plot(t, s, "k", lw=1, label="original recording")
    a.plot(t, np.ravel(y), "r", lw=1, label=f"{name} ({snr(y):.1f} dB)")
    a.set_title(f"{name}: output SNR {snr(y):.1f} dB")
    a.set_xlim(*zoom)
    a.set_ylabel("mV")
    a.legend(loc="upper left", bbox_to_anchor=(1.01, 1), fontsize=8)
    a.grid(True)
ax[-1].set_xlabel("time (s)")
plt.tight_layout()

fig, ax = plt.subplots(len(results), 1, figsize=(14, 7), sharex=True, sharey=True)
for a, (name, y) in zip(ax, results.items()):
    a.plot(t, x - s, color="0.75", lw=0.6, label="input noise")
    a.plot(t, np.ravel(y) - s, "r", lw=0.8, label=f"{name} error")
    a.set_title(f"{name}: error (output - original recording), RMS {1000 * np.sqrt(np.mean((np.ravel(y) - s) ** 2)):.0f} uV")
    a.set_xlim(*zoom)
    a.set_ylim(-0.25, 0.25)  # mV
    a.set_ylabel("error (mV)")
    a.legend(loc="upper left", bbox_to_anchor=(1.01, 1), fontsize=8)
    a.grid(True)
ax[-1].set_xlabel("time (s)")
plt.tight_layout()

# %% [markdown]
# The GP errors are largest on the QRS complexes and, for the phase-domain GP, on the T waves (the
# misplaced T wave of its prior); the wavelet error is smallest between the waves and on the T waves,
# and peaks only at the sharpest turns of the QRS complexes.

# %% [markdown]
# ## More beats in the average
# The prior of a GP denoiser is an average of the beats: the more beats, the less noise in it. The two
# GP denoisers are run on the first 5 to 60 s of lead II (a new noise draw, rand after rng(0), over
# the 60 s, scaled to 10 dB on each excerpt; the R-peaks detected again on each noisy excerpt). What to
# look for: the output SNR of the time-domain GP keeps growing with the number of beats, while that of
# the phase-domain GP levels off: its error on the misplaced T waves does not average out.
# %%
durations = [5.0, 10.0, 20.0, 30.0, 45.0, 60.0]  # s: excerpts of increasing length
s_all = rec["data"][1, :round(durations[-1] * fs)]
s_all = s_all - lp_filter_zero_phase(s_all, 0.7 / fs)
rng(0)
noise_all = rand(1, len(s_all)).ravel() - 0.5
n_beats, snr_time, snr_phase = [], [], []
for dur in durations:
    n = round(dur * fs)
    s_k = s_all[:n]
    x_k = s_k + noise_all[:n] * np.std(s_k) / np.std(noise_all[:n]) * 10 ** (-snr_in / 20)
    pk = peak_det_likelihood(x_k, fs)[0]
    n_beats.append(int(np.sum(pk)))
    for y, out in ((ecg_den_time_domain_gp(x_k, pk, gp_params)[0], snr_time),
                   (ecg_den_phase_domain_gp(x_k, pk, gp_params)[0], snr_phase)):
        out.append(10 * np.log10(np.sum(s_k ** 2) / np.sum((np.ravel(y) - s_k) ** 2)))
for nb, a, b in zip(n_beats, snr_time, snr_phase):
    print(f"{nb:3d} beats: output SNR time-domain GP {a:5.2f} dB, phase-domain GP {b:5.2f} dB")
plt.figure(figsize=(8, 4.5))
plt.plot(n_beats, snr_time, "bo-", label="ecg_den_time_domain_gp")
plt.plot(n_beats, snr_phase, "gs--", label="ecg_den_phase_domain_gp")
plt.axhline(snr_in, color="0.5", ls=":", label="input SNR")
plt.xlabel("number of beats in the excerpt")
plt.ylabel("output SNR (dB)")
plt.title("The time-domain GP gains with more beats; the phase-domain GP levels off")
plt.legend(loc="lower right")
plt.grid(True)
plt.tight_layout()
plt.show()
