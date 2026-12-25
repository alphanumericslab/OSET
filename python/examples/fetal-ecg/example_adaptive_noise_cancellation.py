r"""Adaptive noise cancellation (LMS) of 50 Hz and 60 Hz hum with sine/cosine references.

Powerline interference (50 or 60 Hz "hum") is a common noise of ECG recordings. When its
frequency is known, it can be removed by an adaptive noise canceller: a reference signal at the
hum frequency (a cosine and a sine, so that any phase can be represented) is weighted by an
adaptive filter and subtracted from the noisy signal. The weights are updated by the least mean
squares (LMS) rule $w \leftarrow w + \mu\, e(n)\, r(n)$, where $e(n)$ is the output (the error) and
$r(n)$ the reference vector; the step size $\mu$ trades the convergence speed against the
steady-state error.

What to look for: the hum is removed after a short convergence period; the power spectral
densities show the hum peak in the noisy signals and its removal. Try a larger step size `mu1`
(faster convergence, but more distortion of the ECG) or a hum frequency that differs slightly
from the reference frequency.

Python twin of matlab/examples/fetal-ecg/example_adaptive_noise_cancellation.m (the random hum phases use the
MATLAB-compatible uniform generator, so both versions give the same signals).
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset._compat import pwelch, rand

# %% [markdown]
# ## Signals
# The first channel of a maternal-fetal recording (DaISy database, 250 Hz), normalized to a peak
# absolute value of 1, with a 50 Hz hum (amplitude 0.9) or a 60 Hz hum (amplitude 0.8), of random
# phases. The two noisy signals ("50 Hz hum" and "60 Hz hum" below) are two copies of the same channel.
# %%
rec = load_sample("fetal_ecg_0001")
data = rec["data"]
fs = rec["fs"]
s1 = data[0] / np.max(np.abs(data[0]))
s2 = data[0] / np.max(np.abs(data[0]))
A1, A2, f1, f2, mu1, mu2 = 0.9, 0.8, 50, 60, 0.01, 0.01
n = np.arange(len(s1))
noise1 = A1 * np.cos(2 * np.pi * f1 * n / fs + rand() * 2 * np.pi)
noise2 = A2 * np.cos(2 * np.pi * f2 * n / fs + rand() * 2 * np.pi)
x1, x2 = s1 + noise1, s2 + noise2


# %% [markdown]
# ## LMS noise cancellation
# Each canceller uses quadrature references (cosine and sine) at the hum frequency and two adaptive
# weights.
# %%
def anc(x, f, mu, w):
    """LMS canceller with quadrature references at frequency f."""
    r1, r2 = np.cos(2 * np.pi * f * n / fs), np.sin(2 * np.pi * f * n / fs)
    out = np.zeros(len(x))
    w = np.array(w, dtype=float)
    for k in range(len(x)):
        out[k] = x[k] - (w[0] * r1[k] + w[1] * r2[k])
        w = w + mu * out[k] * np.array([r1[k], r2[k]])
    return out


out1 = anc(x1, f1, mu1, [1, 1])
out2 = anc(x2, f2, mu2, [1, 0])

# %% [markdown]
# ## Results
# The noisy and denoised signals, and the power spectral densities of the original, noisy and
# denoised signals (second half of the record, after convergence).
# %%
t = n / fs
for x, out, s, title in ((x1, out1, s1, "50 Hz hum"), (x2, out2, s2, "60 Hz hum")):
    plt.figure()
    plt.plot(t, x, label="Noisy")
    plt.plot(t, out, "r", label="ANC Output")
    plt.plot(t, s, "g", label="Original")
    plt.grid(True)
    plt.legend()
    plt.xlabel("time (s)")
    plt.ylabel("Amplitude (normalized)")
    plt.title(title)
for sig, title in ((s1, "original signal spectrum (50 Hz hum)"), (x1, "noisy signal spectrum (50 Hz hum)"),
                   (out1, "denoised signal spectrum (50 Hz hum)"), (s2, "original signal spectrum (60 Hz hum)"),
                   (x2, "noisy signal spectrum (60 Hz hum)"), (out2, "denoised signal spectrum (60 Hz hum)")):
    half = sig[len(sig) // 2 - 1:]  # MATLAB end/2:end
    P, f = pwelch(half, np.hanning(1026)[1:-1], 0, 1024, fs)  # MATLAB hanning(1024), as psd
    plt.figure()
    plt.plot(f, 10 * np.log10(P))
    plt.grid(True)
    plt.xlabel("Frequency (Hz)")
    plt.ylabel("PSD (dB/Hz)")
    plt.title(f"The {title}")
plt.show()
