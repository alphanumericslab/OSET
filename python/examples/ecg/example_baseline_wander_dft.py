r"""Baseline wander and powerline removal by zeroing DFT bins (PTB record, 1 kHz).

A simple frequency-domain filter: the DFT of the whole record is computed, the bins of the baseline
wander (below 0.4 Hz) and of the powerline and its odd harmonics (50, 150, 250 and 350 Hz, $\pm$0.5
Hz) are set to zero together with their mirror bins, and the signal is reconstructed by the inverse
DFT. Such a filter has an ideal (brick-wall) response but is non-causal and requires the whole
record; it also causes ringing near abrupt changes.

What to look for: the zeroed bands in the spectrum (the baseline wander below 0.4 Hz holds most of
the power of this record, while its powerline bins are barely above their neighbours); the flat
baseline after the filter; and the transients at both ends of the record: the DFT treats the record
as periodic, so the jump between its last and first samples is filtered as if it were part of the
signal.

Python twin of matlab/examples/ecg/example_baseline_wander_dft.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

# %% [markdown]
# ## A PTB record and its DFT
# The sample record ecg_0008 (15 leads of the PTB Diagnostic ECG Database, 115.2 s at 1 kHz) is
# stored as 16-bit ADC samples; it is converted to mV with the record's ADC zero and gain (2000 ADC
# units per mV). The DFT of the whole record (115200 points, a resolution of about 0.009 Hz) is
# computed for every lead; lead II, which has a large baseline wander, is shown.
# %%
rec = load_sample("ecg_0008")
fs = rec["fs"]
d = ((rec["data"] - rec["adc_zero"].reshape(-1, 1)) / rec["adc_gain"].reshape(-1, 1)).T  # samples x leads (mV)
N = d.shape[0]
lead = rec["channel_names"].index("ii")
S = np.fft.fft(d, N, axis=0)
f = np.arange(N) * fs / N
with np.errstate(divide="ignore"):
    SS = 10 * np.log10(np.abs(S ** 2))


# %% [markdown]
# ## Zeroing the baseline and powerline bins
# The DC bin, the bins from 0.009 to 0.4 Hz and the bins within $\pm$0.5 Hz of 50, 150, 250 and 350 Hz
# are set to zero, with their mirror bins (negative frequencies), and the inverse DFT gives the
# filtered leads (real part).
# %%
def zero(k):
    """Zero the MATLAB 1-based bins k and their mirror bins N - k + 2."""
    S[k - 1] = 0
    S[N - k + 1] = 0


bands = [(0, 0.4)] + [(fc - 0.5, fc + 0.5) for fc in (50, 150, 250, 350)]  # zeroed bands (Hz)
S[0] = 0
zero(np.arange(2, int(np.ceil(0.4 * N / fs)) + 1))
for fc in (50, 150, 250, 350):  # powerline and its odd harmonics
    zero(np.arange(int(np.floor((fc - 0.5) * N / fs)), int(np.ceil((fc + 0.5) * N / fs)) + 1))
with np.errstate(divide="ignore"):
    SS1 = 10 * np.log10(np.abs(S ** 2))
dd = np.real(np.fft.ifft(S, N, axis=0))
t = np.arange(N) / fs

# %% [markdown]
# ## The spectrum before and after
# The squared magnitude of the DFT of lead II (dB re 1 mV$^2$), before and after zeroing the bins
# (shaded): (a) 0 to $f_s/2$; (b) zoom on 0-2 Hz; (c) zoom on 45-55 Hz.
#
# What to look for: the baseline wander is the large peak below 0.4 Hz, 30 to 40 dB above the ECG
# spectrum at 1-2 Hz; after the filter the bins below 0.4 Hz are gone (minus infinity in dB, not
# drawn) and the spectrum above is unchanged. Around 50 Hz the zeroed band is a 1 Hz gap, but this
# record has little powerline interference: the 50 Hz bins are not above their neighbours.
# %%
fig = plt.figure(figsize=(14, 8), layout="constrained")
gs = fig.add_gridspec(2, 2)
ax = [fig.add_subplot(gs[0, :]), fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])]
for a, lim, title in zip(ax, ((0, fs / 2), (0, 2), (45, 55)),
                         ("(a) 0 to fs/2", "(b) Zoom on 0-2 Hz (baseline wander)", "(c) Zoom on 45-55 Hz (powerline)")):
    sel = (f >= lim[0]) & (f <= lim[1])
    a.plot(f[sel], SS[sel, lead], color="0.6", lw=0.6, label="before")
    a.plot(f[sel], SS1[sel, lead], "b", lw=0.6, label="after zeroing the bins")
    for lo, hi in bands:
        a.axvspan(max(lo, 0), hi, color="r", alpha=0.2, lw=0)
    a.set_xlim(lim)
    a.set_xlabel("frequency (Hz)")
    a.set_ylabel("|DFT|$^2$ (dB re 1 mV$^2$)")
    a.set_title(title)
    a.grid(True)
ax[0].axvspan(0, 0, color="r", alpha=0.2, label="zeroed bands")
for h in ax[0].legend(loc="upper right", ncol=3).get_lines():
    h.set_linewidth(2)
fig.suptitle("Lead II: the DFT bins of the baseline wander and of the powerline are set to zero", fontsize=13)

# %% [markdown]
# Zeroing bins is an ideal filter on the DFT grid: the rest of the spectrum is untouched.
#
# ## The leads before and after, 10 s
# Lead II between 50 and 60 s, original and filtered.
#
# What to look for: the original baseline wanders by about 1 mV within these 10 s; the filtered lead
# has a flat baseline, with the beats unchanged.
# %%
w10 = (t >= 50) & (t <= 60)
fig, ax = plt.subplots(2, 1, figsize=(14, 6), sharex=True, layout="constrained")
ax[0].plot(t[w10], d[w10, lead], color="0.4", lw=0.8)
ax[0].set_title("(a) Original lead II")
ax[1].plot(t[w10], dd[w10, lead], "b", lw=0.8)
ax[1].set_title("(b) Filtered lead II (bins zeroed)")
ax[1].set_xlabel("time (s)")
for a in ax:
    a.set_ylabel("amplitude (mV)")
    a.grid(True)

# %% [markdown]
# ## The ends of the record: the circular edge transient
# The first and the last 3 s of lead II, original (minus its median, to share the axis) and filtered. The DFT sees the record as one period
# of a periodic signal, so the last sample (about 3.2 mV here) is followed by the first one (about
# -2.9 mV): a 6 mV step, which the filter cannot remove with the baseline (a step has power at all
# frequencies) and which it spreads over both ends of the record.
#
# What to look for: the filtered lead starts and ends near the original levels (about -3.1 and
# 2.9 mV, printed): the sharp edge of the step is kept; it returns towards zero within about 1 s and
# then oscillates slowly (the ringing of the brick-wall cut-off at 0.4 Hz, a period of about 2.5 s),
# so the beats of the first and last seconds sit on a false baseline. In practice the record is padded
# or tapered before the DFT, or the first and last seconds are discarded.
# %%
print(f"lead II: first sample {d[0, lead]:.2f} mV, last sample {d[-1, lead]:.2f} mV; "
      f"filtered: first {dd[0, lead]:.2f} mV, last {dd[-1, lead]:.2f} mV")
fig, ax = plt.subplots(1, 2, figsize=(14, 4.5), sharey=True, layout="constrained")
for a, sel, title in ((ax[0], t <= 3, "(a) The first 3 s"), (ax[1], t >= t[-1] - 3, "(b) The last 3 s")):
    a.plot(t[sel], d[sel, lead] - np.median(d[:, lead]), color="0.5", lw=1, label="original (minus its median)")
    a.plot(t[sel], dd[sel, lead], "b", lw=1.2, label="filtered")
    a.axhline(0, color="k", lw=0.8, ls=":")
    a.set_xlabel("time (s)")
    a.set_title(title)
    a.grid(True)
ax[0].set_ylabel("amplitude (mV)")
ax[0].legend(loc="lower right")
fig.suptitle("The DFT filter treats the record as periodic: transients at both ends", fontsize=13)
plt.show()
