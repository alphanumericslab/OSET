"""Signal-level quality checks of a 12-lead ECG: baseline slope, flat segments, stroke count and beat SNR.

Before any interpretation, a 12-lead ECG is checked for recording problems, lead by lead:

- `sqi_baseline_slope`: the slope (uV/s) of the baseline (cascaded sliding medians) in each window: a
  strong baseline wander (breathing, movement) gives large slopes;
- `sqi_flat_segments`: windows whose peak-to-peak range is below a few uV: a lead off, or a disconnected
  electrode;
- `sqi_stroke_count`: the number of up-and-down strokes higher than a minimum height per window: muscle noise
  and electrode artifacts add many strokes to the few of the P, QRS and T waves;
- `sqi_beat_snr`: the beat signal-to-noise ratio (dB): the power of the average beat over that of the
  beat-to-beat residuals, at given R-peaks.

The data are a PTB-XL record (ecg_0006, 12 leads, 10 s at 500 Hz), converted to uV, and a degraded copy with
three typical problems: a strong baseline wander on lead I (a 0.4 Hz sinusoid of 800 uV), lead V1 off for 2 s
(set to zero) and a muscle-like noise on V4 (uniform random noise of standard deviation 150 uV). A second
part follows the checks over time on one lead of a 60-s PTB record (ecg_0009), degraded at known times by
noise of growing power, a baseline jump and a lead off.

What to look for: each check flags its problem on the degraded lead only: the baseline slope on I, the flat
windows on V1, the strokes on V4; the beat SNR falls on all three. Over time, each check dips and recovers
where its problem was injected, and the strokes and the beat SNR change monotonically with the injected SNR.
Try smaller noise or wander amplitudes to see where each check stops seeing them.

Python twin of matlab/examples/sqi/example_sqi_signal_level.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset._compat import rand
from oset.ecg.peak_detection import peak_det_likelihood
from oset.generic.random import rng
from oset.sqi import sqi_baseline_slope, sqi_beat_snr, sqi_flat_segments, sqi_stroke_count

# %% [markdown]
# ## Data
# The 12 leads in uV (the record stores ADC units: physical value = (data - adc_zero) / adc_gain in mV), and
# the degraded copy. The noise is drawn from OSET's MATLAB-compatible uniform generator, seeded as MATLAB's
# rng(0), so that both languages use the same noise.
# %%
LEADS = ["I", "II", "III", "aVR", "aVL", "aVF", "V1", "V2", "V3", "V4", "V5", "V6"]
rec = load_sample("ecg_0006")
fs = rec["fs"]
x = 1000.0 * (rec["data"] - rec["adc_zero"].reshape(-1, 1)) / rec["adc_gain"].reshape(-1, 1)  # mV -> uV
n = x.shape[1]
t = np.arange(n) / fs
print(f"{x.shape[0]} leads, {n} samples, fs = {fs:g} Hz")

wander_uv, wander_hz = 800.0, 0.4      # baseline wander of lead I: amplitude (uV), frequency (Hz)
off_start, off_end = 4.0, 6.0          # lead V1 off between these times (s)
noise_std_uv = 150.0                   # standard deviation of the muscle-like noise of V4 (uV)
rng(0)
bad = x.copy()
bad[0] += wander_uv * np.sin(2 * np.pi * wander_hz * t)
bad[6, round(off_start * fs):round(off_end * fs)] = 0.0
bad[9] += noise_std_uv * np.sqrt(12.0) * (rand(1, n).ravel() - 0.5)  # uniform noise with that std

# %% [markdown]
# ## Recording checks
# The checks run with explicit settings: 1-s windows and cascaded medians of 200 and 600 ms for the baseline
# (they remove the QRS complexes, then the P and T waves); 300-ms windows with a peak-to-peak range below
# 10 uV for a flat segment; strokes of at least 100 uV (1 mm at the standard 10 mm/mV) counted in 1-s windows.
# %%
checks = {}  # record name -> (max |slope| of I, flat windows of V1, strokes per s of V4), for the figure
for name, y in (("original", x), ("degraded", bad)):
    slope = sqi_baseline_slope(y, fs, window_s=1.0, median_ms=[200, 600])[0]
    flat = sqi_flat_segments(y, fs, window_ms=300, flat_range=10.0)[0]
    strokes = sqi_stroke_count(y, fs, min_stroke=100.0, window_s=1.0)[0]
    checks[name] = (np.abs(slope[0]).max(), int(np.sum(flat[6])), np.mean(strokes[9]))
    print(f"{name}: max |baseline slope| (uV/s) I {np.abs(slope[0]).max():.0f}; "
          f"flat windows V1 {int(np.sum(flat[6]))}; strokes per s V4 {np.mean(strokes[9]):.1f}")

# %% [markdown]
# ## Beat SNR
# The R-peaks are detected once on the original record (`peak_det_likelihood`, all leads), and the beat SNR
# is measured on both records at the same beats, with windows of 250 ms before and 450 ms after each R peak.
# The baseline of the beat SNR input is not removed here, so that the wander of lead I shows.
# %%
r = np.asarray(peak_det_likelihood(x, fs)[2], dtype=int)  # consensus R-peaks (0-based)
snr_x, n_beats = sqi_beat_snr(x, r, fs, pre_ms=250, post_ms=450)
snr_bad, _ = sqi_beat_snr(bad, r, fs, pre_ms=250, post_ms=450)
print(f"{len(r)} R-peaks, first at sample {r[0] + 1} (1-based); beats used: {int(np.ravel(n_beats)[0])}")
print(f"{'lead':23s} " + " ".join(f"{name:>5s}" for name in LEADS))
print("beat SNR (dB), original " + " ".join(f"{v:5.1f}" for v in np.ravel(snr_x)))
print("beat SNR (dB), degraded " + " ".join(f"{v:5.1f}" for v in np.ravel(snr_bad)))

# %% [markdown]
# ## The degraded leads
# Each panel shows one degraded lead (colour) drawn over the original (black), with the value of the check that
# flags it before and after the degradation, and its beat SNR: the point is that each recording problem is
# caught by the check made for it.
# %%
o, d = checks["original"], checks["degraded"]
titles = {0: f"Lead I, baseline wander: largest |baseline slope| {o[0]:.0f} -> {d[0]:.0f} uV/s; "
             f"beat SNR {snr_x[0]:.1f} -> {snr_bad[0]:.1f} dB",
          6: f"Lead V1, off from 4 to 6 s: flat 300-ms windows {o[1]} -> {d[1]}; "
             f"beat SNR {snr_x[6]:.1f} -> {snr_bad[6]:.1f} dB",
          9: f"Lead V4, muscle-like noise: strokes per second {o[2]:.1f} -> {d[2]:.1f}; "
             f"beat SNR {snr_x[9]:.1f} -> {snr_bad[9]:.1f} dB"}
fig, ax = plt.subplots(3, 1, figsize=(14, 9), sharex=True)
for a, k, color in zip(ax, (0, 6, 9), ("tab:blue", "tab:orange", "tab:red")):
    a.plot(t, x[k], lw=0.7, color="k", label="original")
    a.plot(t, bad[k], lw=1.0, color=color, alpha=0.8, label="degraded")
    a.set_ylabel(f"{LEADS[k]} (uV)")
    a.set_title(titles[k], fontsize=10)
    a.legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), fontsize=9)
    a.set_xlim(0, t[-1])
ax[-1].set_xlabel("time (s)")
fig.tight_layout()
plt.show()

# %% [markdown]
# ## Quality over time: a record with known degradations
# The checks work window by window, so each one is also a time series that follows the quality of the
# recording. To see it, one lead of a longer record (lead II of the PTB record ecg_0009, 60 s at 1000 Hz,
# converted from mV to uV) is degraded at known times, so that the ground truth is known:
#
# - 0 to 8 s: clean;
# - 8 to 32 s: uniform white noise of growing power, in four 6-s steps at signal-to-noise ratios (SNR) of
#   30, 20, 10 and 0 dB (noise power relative to the power of the clean lead);
# - 32 to 38 s: clean;
# - 38 to 44 s: a baseline jump of 3000 uV at 38 s that relaxes back with a time constant of 1 s
#   (an electrode pop, or a movement);
# - 47 to 51 s: lead off (set to zero);
# - 51 to 60 s: clean again (recovery).
#
# The noise is drawn from the same MATLAB-compatible uniform generator, seeded as rng(0).
# %%
rec2 = load_sample("ecg_0009")
fs2 = rec2["fs"]
clean = 1000.0 * rec2["data"][1]  # lead II, mV -> uV
n2 = clean.size
t2 = np.arange(n2) / fs2
p_signal = np.var(clean)  # power of the clean lead (uV^2): the reference of the injected SNR
noise_steps = [(8.0, 14.0, 30.0), (14.0, 20.0, 20.0), (20.0, 26.0, 10.0), (26.0, 32.0, 0.0)]  # start, end (s), SNR (dB)
jump_at, jump_uv, jump_tau = 38.0, 3000.0, 1.0  # baseline jump: time (s), height (uV), relaxation time constant (s)
jump_end = 44.0                                 # end of the shaded jump segment (s): six time constants
off2_start, off2_end = 47.0, 51.0               # lead off (s)
rng(0)
unit_noise = np.sqrt(12.0) * (rand(1, n2).ravel() - 0.5)  # uniform noise of unit standard deviation
snr_true = np.full(n2, np.inf)                          # injected SNR per sample (dB; inf where no noise)
y2 = clean.copy()
for s0, s1, snr in noise_steps:
    seg = (t2 >= s0) & (t2 < s1)
    y2[seg] += np.sqrt(p_signal / 10 ** (snr / 10)) * unit_noise[seg]
    snr_true[seg] = snr
after = t2 >= jump_at
y2[after] += jump_uv * np.exp(-(t2[after] - jump_at) / jump_tau)
y2[(t2 >= off2_start) & (t2 < off2_end)] = 0.0
print(f"lead II: {n2} samples, fs = {fs2:g} Hz, clean power {p_signal:.0f} uV^2 (rms {np.sqrt(p_signal):.0f} uV)")

# The degraded segments, for the shading of the figures
# start, end (s), label, colour (RGB), opacity: the noise steps darker as the SNR falls
segments = [(s0, s1, f"noise {snr:g} dB", (0.839, 0.153, 0.157), 0.08 + 0.08 * k)
            for k, (s0, s1, snr) in enumerate(noise_steps)]
segments += [(jump_at, jump_end, "baseline jump", (1.000, 0.498, 0.055), 0.2),
             (off2_start, off2_end, "lead off", (0.498, 0.498, 0.498), 0.25)]


def shade(a, label=False):
    """Shade the degraded segments on an axis; label them at the top when asked."""
    for s0, s1, name, color, alpha in segments:
        a.axvspan(s0, s1, color=color, alpha=alpha, lw=0)
        if label:
            a.text((s0 + s1) / 2, 1.0, name, transform=a.get_xaxis_transform(), ha="center", va="bottom", fontsize=8)


fig, a = plt.subplots(figsize=(14, 4))
shade(a, label=True)
a.plot(t2, y2, color="k", lw=0.5)
a.set_xlim(0, t2[-1])
a.set_xlabel("time (s)")
a.set_ylabel("lead II (uV)")
a.set_title("Lead II with injected degradations (shaded): growing noise, a baseline jump, a lead off", pad=16)
fig.tight_layout()
plt.show()

# %% [markdown]
# *Figure: the degraded lead over 60 s; the shaded segments are where the degradations were injected (red:
# noise, darker as the SNR falls; orange: the baseline jump; grey: the lead off). What to look for: at 30 dB
# the noise is hardly visible, at 0 dB the beats are buried.*
#
# ## The checks as time series
# Each check is computed on the degraded lead with the settings of the 12-lead checks above, and drawn under
# the signal on the same time axis, with its threshold (dashed): the largest |baseline slope| allowed,
# 1000 uV/s (Philips' 10 mm/s at 10 mm/mV); at most 16 strokes per second (the Philips muscle-artifact
# criterion); a 300-ms window is flat when its range is at most 10 uV. The beat SNR needs several beats: it
# is measured in sliding 4-s windows (about four beats) stepped by 1 s, at the R-peaks of the clean lead
# (`peak_det_likelihood`), and drawn at the window centres; its dashed line at 10 dB (beat power ten times the
# beat-to-beat residual power) is a reading aid, not a standard. The strokes are drawn on a log scale (a
# count of 0 drawn at 1), and the beat SNR down to -10 dB.
# %%
slope_th, stroke_th, snr_th = 1000.0, 16, 10.0  # thresholds: uV/s, strokes per s, dB
win_snr, step_snr = 4.0, 1.0                    # beat SNR windows: length, step (s)
slope2, slope_starts, _ = sqi_baseline_slope(y2, fs2, window_s=1.0, median_ms=[200, 600])
flat2, flat_starts = sqi_flat_segments(y2, fs2, window_ms=300, flat_range=10.0)
strokes2, stroke_starts = sqi_stroke_count(y2, fs2, min_stroke=100.0, window_s=1.0)
slope2, flat2, strokes2 = np.abs(np.ravel(slope2)), np.ravel(flat2), np.ravel(strokes2)
r2 = np.asarray(peak_det_likelihood(clean, fs2)[2], dtype=int)  # R-peaks of the clean lead (0-based)
snr_starts = np.arange(0.0, t2[-1] - win_snr + step_snr / 2, step_snr)  # window starts (s)
snr_win = np.zeros(snr_starts.size)
for k, s0 in enumerate(snr_starts):
    i0, i1 = round(s0 * fs2), round((s0 + win_snr) * fs2)
    snr_win[k] = np.ravel(sqi_beat_snr(y2[i0:i1], r2[(r2 >= i0) & (r2 < i1)] - i0, fs2, pre_ms=250, post_ms=450)[0])[0]
print(f"{r2.size} R-peaks on the clean lead")
print(f"windows over the thresholds: |baseline slope| {int(np.sum(slope2 > slope_th))} of {slope2.size} (1 s); "
      f"strokes {int(np.sum(strokes2 > stroke_th))} of {strokes2.size} (1 s); flat {int(np.sum(flat2))} of "
      f"{flat2.size} (300 ms); beat SNR below {snr_th:g} dB {int(np.sum(snr_win < snr_th))} of {snr_win.size} (4 s)")

snr_floor = -10.0  # the beat SNR is drawn down to -10 dB: lower values are drawn at it
rows = [("|baseline slope|\n(uV/s)", slope_starts / fs2, slope2, slope_th),
        ("strokes per s\n(log scale)", stroke_starts / fs2, np.maximum(strokes2, 1.0), stroke_th),
        ("flat 300-ms\nwindows", flat_starts / fs2, flat2.astype(float), None),
        ("beat SNR (dB)\n4-s windows", snr_starts + win_snr / 2 - step_snr / 2, np.maximum(snr_win, snr_floor),
         snr_th)]
fig, ax = plt.subplots(5, 1, figsize=(14, 14), sharex=True, gridspec_kw={"height_ratios": [1.4, 1, 1, 1, 1]})
shade(ax[0], label=True)
ax[0].plot(t2, y2, color="k", lw=0.5)
ax[0].set_ylabel("lead II (uV)")
ax[0].set_title("The checks follow the injected degradations (shaded) and recover after them", pad=16)
for a, (name, ts, v, th) in zip(ax[1:], rows):
    shade(a)
    a.step(np.append(ts, t2[-1]), np.append(v, v[-1]), where="post", color=(0.122, 0.467, 0.706), lw=1.2)
    if th is not None:
        a.plot([0, t2[-1]], [th, th], "--", color=(0.839, 0.153, 0.157), lw=1.0, label=f"threshold {th:g}")
        a.legend(loc="upper left", bbox_to_anchor=(1.005, 1.0), fontsize=8)
    a.set_ylabel(name, fontsize=9)
ax[2].set_yscale("log")
ax[3].set_yticks([0, 1])
ax[3].set_yticklabels(["no", "flat"])
ax[-1].set_xlim(0, t2[-1])
ax[-1].set_xlabel("time (s)")
fig.tight_layout()
plt.show()

# %% [markdown]
# *Figure: the degraded lead (top) and the four checks under it, on the same time axis. What to look for:
# the strokes stay near the clean count at 30 dB, cross their threshold from 20 dB on and drop back at 32 s;
# the baseline slope crosses its threshold in the first second after the jump and decays with the baseline;
# the flat windows mark exactly the lead off (47 to 51 s); the beat SNR falls step by step with the noise,
# dips at the jump and over the lead off (where the windows hold flat beats, it falls far below -10 dB or has
# no value), and recovers on the clean stretches; being measured over 4 s, it starts to fall up to 2 s before
# a degradation and recovers up to 2 s after it. Each check sees its own problem and mostly ignores the
# others.*
#
# ## Checks against the injected SNR
# Over the noise steps and the clean stretches (windows wholly inside one of them, away from the jump and the
# lead off), each window's stroke count and beat SNR are drawn against the SNR that was injected there, with
# the median per level (line): the relation is monotonic, so these checks measure the noise level.
# %%
levels = [np.inf] + [snr for _, _, snr in noise_steps]  # inf: clean (no noise)
x_pos = {np.inf: 40.0}                                   # where the clean windows are drawn (dB axis)
x_pos.update({snr: snr for snr in levels[1:]})
bad_parts = [(jump_at, jump_end), (off2_start, off2_end)]


def level_of(s0, s1):
    """The injected SNR of the window [s0, s1) (s) if it lies wholly in one level and away from the jump and
    the lead off; None otherwise."""
    if any(s0 < b1 and s1 > b0 for b0, b1 in bad_parts):
        return None
    v = np.unique(snr_true[round(s0 * fs2):round(s1 * fs2)])
    return float(v[0]) if v.size == 1 else None


fig, ax = plt.subplots(1, 2, figsize=(14, 5))
for a, (name, starts_s, win_s, v) in zip(ax, (("strokes per s (1-s windows)", stroke_starts / fs2, 1.0, strokes2),
                                               ("beat SNR (dB, 4-s windows)", snr_starts, win_snr, snr_win))):
    per_level = {lv: [] for lv in levels}
    for s0, val in zip(starts_s, v):
        lv = level_of(s0, s0 + win_s)
        if lv is not None:
            per_level[lv].append(val)
    for lv in levels:
        a.plot(np.full(len(per_level[lv]), x_pos[lv]), per_level[lv], "o", color=(0.122, 0.467, 0.706),
               alpha=0.6, ms=5)
    med = [np.median(per_level[lv]) for lv in levels]
    a.plot([x_pos[lv] for lv in levels], med, "-", color=(0.839, 0.153, 0.157), lw=1.5, label="median per level")
    print(f"{name}: median per level (clean, 30, 20, 10, 0 dB): " + " ".join(f"{m:.1f}" for m in med)
          + f"; windows per level: {' '.join(str(len(per_level[lv])) for lv in levels)}")
    a.set_xticks([x_pos[lv] for lv in levels])
    a.set_xticklabels(["clean"] + [f"{lv:g}" for lv in levels[1:]])
    a.set_xlim(44, -4)  # decreasing SNR from left to right: quality worsens to the right
    a.set_xlabel("injected SNR (dB)")
    a.set_ylabel(name)
    a.legend(loc="lower right" if a is ax[0] else "upper right", fontsize=8)
ax[0].set_yscale("log")
ax[0].set_title("Strokes rise as the injected SNR falls (log scale)")
ax[1].set_title("The beat SNR follows the injected SNR")
fig.tight_layout()
plt.show()

# %% [markdown]
# *Figure: each dot is one window inside a noise step or a clean stretch; the line joins the medians. What to
# look for: both checks change monotonically with the injected SNR. The strokes stay at the few of the P, QRS
# and T waves at 30 dB, where the noise (rms about 10 uV) is far below the 100-uV stroke height, then rise by
# a factor of ten per 10-dB step down to 10 dB and saturate at 0 dB; the beat SNR follows the injected SNR
# nearly dB for dB below 30 dB, so it grades the noise level more evenly.*
