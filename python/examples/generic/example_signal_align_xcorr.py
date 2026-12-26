r"""Putting two recordings that were started at different instants on a common time axis with signal_align_xcorr.

Two devices that record the same activity are rarely started together, and their files have different lengths.
Before the signals can be compared sample by sample, the delay between them has to be found and removed.
`signal_align_xcorr` computes, for every lag up to `max_lag`, the correlation coefficient of the samples that
overlap at that lag, takes the lag of the largest coefficient, and pads the two signals (with NaN by default) so
that samples of equal index are simultaneous. The coefficient is normalized over the overlap, so the gains and
the offsets of the two devices do not matter.

The example uses the two leads of a Holter ECG. First a case with a known answer: the same lead "recorded" by a
second device that starts 0.42 s later, stops earlier, and has another gain, an offset and its own noise. Then a
case closer to practice: the two different leads, cut at different instants.

What to look for: the known delay is found to the sample, whatever the gain and the offset; after alignment the
beats of the two signals coincide and the padded parts are NaN; with two different leads the polarity matters,
because the function looks for the largest (positive) correlation.

Python twin of matlab/examples/generic/example_signal_align_xcorr.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset._compat import randn
from oset.generic.resampling import signal_align_xcorr

# %% [markdown]
# ## Two devices, one signal
# From the sample record ecg_0005 (QT Database, 2-lead Holter ECG at 250 Hz, in mV): device A records 30 s of the
# first lead. Device B starts 105 samples (0.42 s) later and records 24 s of the same lead, with half the gain, an
# offset of 0.3 mV and white noise of 0.02 mV standard deviation.
# %%
rec = load_sample("ecg_0005")
fs = rec["fs"]  # Hz
lead_1, lead_2 = rec["data"][0], rec["data"][1]  # mV
start_a = 2000  # first sample of device A (0-based)
late = 105  # samples by which device B starts after device A
x = lead_1[start_a:start_a + 7500]
y = 0.5 * lead_1[start_a + late:start_a + late + 6000] + 0.3 + 0.02 * randn(1, 6000).ravel()

# %% [markdown]
# ## Alignment
# `max_lag` is the largest delay searched, here 1 s. `lag` is the delay of `y` relative to `x`: `x[n]` matches
# `y[n + lag]`, so a device B that starts 105 samples late gives a lag of -105. The fourth input, the smallest
# overlap accepted, keeps its default (half the shorter signal), and the padding value is NaN.
# %%
max_lag = int(1.0 * fs)  # samples
x_aligned, y_aligned, lag, corr = signal_align_xcorr(x, y, max_lag)
print(f"lag: {lag} samples ({1000 * lag / fs:.0f} ms); expected {-late} samples")
print(f"correlation coefficient at this lag: {corr:.3f}")
print(f"lengths: x {x.size}, y {y.size} -> aligned {x_aligned.size} and {y_aligned.size} samples")
print(f"NaN padding of y: {np.sum(np.isnan(y_aligned[:x.size // 2]))} samples at the start, "
      f"{np.sum(np.isnan(y_aligned[x.size // 2:]))} at the end")

# %% [markdown]
# ## Before and after
# The first 3 s of the two signals, on their own sample axes (top) and on the common axis (bottom); device B is
# drawn with its gain and offset undone, for the comparison only. What to look for: at the top the beats of
# device B come 0.42 s too early, since its file starts later; at the bottom they coincide, and device B has no
# samples (NaN, not drawn) during the 0.42 s before it started.
# %%
n_show = int(3 * fs)
t_show = np.arange(n_show) / fs  # s
fig, ax = plt.subplots(2, 1, figsize=(10, 5.5), sharex=True)
ax[0].plot(t_show, x[:n_show], "k", label="device A")
ax[0].plot(t_show, (y[:n_show] - 0.3) / 0.5, color="tab:red", label="device B (gain and offset undone)")
ax[0].set_title("As recorded: each file starts at its own time zero")
ax[1].plot(t_show, x_aligned[:n_show], "k", label="device A")
ax[1].plot(t_show, (y_aligned[:n_show] - 0.3) / 0.5, color="tab:red", label="device B (gain and offset undone)")
ax[1].set_title("After signal_align_xcorr: common time axis")
ax[1].set_xlabel("time from the start of the file (s)")
for a in ax:
    a.set_ylabel("ECG (mV)")
    a.legend(loc="upper right", fontsize=8)
    a.grid(True)
fig.tight_layout()

# %% [markdown]
# ## Two different leads: mind the polarity
# Now device B records the second lead, in which the QRS complex has the opposite polarity. The function selects
# the largest correlation coefficient, not the largest magnitude: given the lead as it is, it locks on a weaker
# resemblance at a wrong lag. Given the inverted lead, it finds the delay again, within 3 samples (12 ms): the
# dominant waves of two leads are not exactly simultaneous, so the lag between different leads is that of
# their waveforms, not only that of the clocks.
# %%
y_lead = lead_2[start_a + late:start_a + late + 6000]
_, _, lag_as_is, corr_as_is = signal_align_xcorr(x, y_lead, max_lag)
x_al2, y_al2, lag_inverted, corr_inverted = signal_align_xcorr(x, -y_lead, max_lag)
print(f"second lead as it is: lag {lag_as_is} samples, correlation {corr_as_is:.2f}")
print(f"second lead inverted: lag {lag_inverted} samples, correlation {corr_inverted:.2f} (expected about {-late})")

plt.figure(figsize=(10, 3.5))
plt.plot(t_show, x_al2[:n_show], "k", label="lead 1 (device A)")
plt.plot(t_show, y_al2[:n_show], color="tab:blue", label="lead 2, inverted (device B), aligned")
plt.xlabel("time from the start of the file (s)")
plt.ylabel("ECG (mV)")
plt.title("Two different leads aligned after inverting the second")
plt.legend(loc="upper right", fontsize=8)
plt.grid(True)
plt.tight_layout()
plt.show()
