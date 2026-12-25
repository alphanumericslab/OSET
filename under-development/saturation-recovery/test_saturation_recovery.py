"""Recovery of a saturated (clipped) band-limited signal.

Amplifier saturation (clipping) is common in biomedical recordings with large artifacts or
baseline drifts. If the clean signal is band-limited and only a small fraction of its samples is
clipped, the clipped samples can be recovered: the unclipped samples are a nonuniform sampling of
the band-limited signal, which determines it uniquely. `saturation_recovery` recovers them
iteratively: the signal is lowpass filtered (projection on the band-limited signals), the
unclipped samples are restored to their measured values, and the clipped samples are kept beyond
the saturation levels; the iterations converge to a band-limited signal consistent with the data.

What to look for: the recovered signal exceeds the saturation levels where the original signal
was clipped, and reproduces the peaks of the original waveform. Try fewer iterations or a lower
cut-off frequency.

Python counterpart of under-development/saturation-recovery/test_saturation_recovery.m (which used a
private PPG record; both use the same synthetic clipped PPG-like signal).
"""
import matplotlib.pyplot as plt
import numpy as np

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # under-development/saturation-recovery
from saturation_recovery import saturation_recovery  # noqa: E402

# %% [markdown]
# ## A clipped signal
# A PPG-like signal (two harmonics of 1.2 Hz) clipped at $\pm 9.95$.
# %%
fs = 250
tt = np.arange(20 * fs) / fs
x = 12 * np.sin(2 * np.pi * 1.2 * tt) + 4 * np.sin(2 * np.pi * 2.4 * tt + 0.5)
x = np.clip(x, -9.95, 9.95)

# %% [markdown]
# ## Recovery
# 25 iterations with a lowpass cut-off at 8 Hz (normalized by the sampling frequency); `verbose`
# prints the progress.
# %%
n_itr = 25        # number of iterations
th = 9.95         # saturation threshold
fu = 8.0 / fs     # upper cutoff frequency (normalized)
y = saturation_recovery(x, -th, th, n_itr, None, fu, None, None, True)

# %% [markdown]
# ## Results
# %%
t = np.arange(len(x)) / fs
plt.figure()
plt.plot(t, y, label="Filtered signal")
plt.plot(t, x, label="Input signal")
plt.grid(True)
plt.legend()
plt.xlabel("Time (s)")
plt.ylabel("Amplitude")
plt.show()
