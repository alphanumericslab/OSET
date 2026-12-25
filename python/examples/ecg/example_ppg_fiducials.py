"""PPG fiducial points and pulse timing features, guided by the R peaks of a simultaneous ECG.

The photoplethysmogram (PPG) is the optical pulse wave of the blood volume at a finger or an ear. Each beat
has an onset (foot), a systolic peak, a dicrotic notch (the closure of the aortic valve) and a diastolic
peak. With a simultaneous ECG, every PPG beat is searched for after its R peak: fiducial_det_ppg finds the
four points of every beat, and ppg_interval_features summarizes their timing (onset to systolic peak,
systole, diastole and pulse interval: mean, RMSSD and SD, all in ms).

OSET has no PPG recording, so the PPG here is synthetic, built on real heart beats: the R peaks of lead II of
the PTB record ecg_0008 are moved to a 250 Hz PPG time base and every beat adds a systolic and a smaller
diastolic Gaussian wave after its R peak. Unlike a fixed pulse, the synthetic beats vary: the pulse arrival
time (R peak to systolic peak) and the delay of the diastolic wave change from beat to beat, as with blood
pressure and respiration, and a respiratory baseline and white noise are added. Since every wave is known,
the true fiducial points of every beat are known too, and the detector can be checked against them.

What to look for: the detected points (coloured) against the true ones (black crosses). The dicrotic notch and
the diastolic peak are within a few ms; the onset is about 35 ms later than the true foot, by the definition of
the detector; the systolic peak is exact without noise, but with a little noise (1% of the pulse) it is moved
onto the upstroke in many beats. The pulse arrival time follows the beat-to-beat changes of the synthetic
pulse. Try a larger noise, a stronger baseline, or a diastolic wave closer to the systolic one.

Reference: M. Elgendi, "On the analysis of fingertip photoplethysmogram signals," Curr. Cardiol. Rev.,
8(1):14-25, 2012, doi:10.2174/157340312801215782 (the PPG waveform and its fiducial points).

Python twin of matlab/examples/ecg/example_ppg_fiducials.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset._compat import rand
from oset.ecg.peak_detection import peak_det_likelihood
from oset.generic.filters import lp_filter_zero_phase
from oset.generic.random import rng
from oset.ppg import fiducial_det_ppg, ppg_interval_features

# %% [markdown]
# ## R peaks of the ECG
# The first 30 s of lead II of ecg_0008 (1000 Hz), converted to mV with the ADC gain and zero of the record; its
# baseline (a zero-phase lowpass at 0.5 Hz, below the heart rate) is removed so that the detector finds no false
# peaks at the edges. The R peaks of `peak_det_likelihood` are sample indexes (0-based in Python, 1-based in MATLAB).
# %%
rec = load_sample("ecg_0008")
fs = rec["fs"]  # Hz
dur_s = 30.0  # s of record used
lead = 1  # lead II (0-based)
ecg = (rec["data"][lead, :int(dur_s * fs)] - rec["adc_zero"][0, lead]) / rec["adc_gain"][0, lead]  # mV
f_baseline = 0.5  # Hz, cutoff of the baseline estimate
ecg = ecg - lp_filter_zero_phase(ecg, f_baseline / fs)
_, r_idx, _, _ = peak_det_likelihood(ecg, fs)
r_idx = np.asarray(r_idx, dtype=int)
print(len(r_idx), "R peaks, mean RR", f"{np.mean(np.diff(r_idx)) / fs * 1000:.1f} ms")

# %% [markdown]
# ## A synthetic PPG with known fiducial points
# 250 Hz, a common PPG rate, in arbitrary units (a.u.). Beat k adds a systolic Gaussian (amplitude 1, width 60 ms)
# at a pulse arrival time of 300 + 30 sin(2 pi k / 7) ms after its R peak, and a diastolic Gaussian (amplitude
# 0.4 + 0.05 cos(2 pi k / 5), width 80 ms) 250 + 20 cos(2 pi k / 5) ms after the systolic one. A respiratory
# baseline (0.25 Hz, amplitude 0.2 a.u.) and uniform white noise (standard deviation 0.01 a.u., rand after rng(0):
# the same numbers in MATLAB and Python) are added.
#
# The true points of every beat are read on its noiseless pulse: the systolic peak (maximum), the dicrotic notch
# (minimum between the two waves), the diastolic peak (maximum after the notch) and the onset (foot), defined as
# the last sample before the steepest upstroke where the slope is below 10% of that steepest slope. The detector
# uses the same 10% rule, but on a slope weighted by a ramp that rises from 0.05 (just after the R peak) to 1 (at
# the steepest upstroke): the early samples count less, so its onset is later than this definition.
# %%
fs_ppg = 250.0  # Hz
r_ppg = np.floor(r_idx * fs_ppg / fs).astype(int)  # R peaks in the PPG time base (0-based)
tt = np.arange(int(dur_s * fs_ppg)) / fs_ppg  # s
k_beat = np.arange(len(r_ppg))
pat = 0.30 + 0.03 * np.sin(2 * np.pi * k_beat / 7)  # s: R peak to systolic peak
dias_delay = 0.25 + 0.02 * np.cos(2 * np.pi * k_beat / 5)  # s: systolic to diastolic wave
dias_amp = 0.4 + 0.05 * np.cos(2 * np.pi * k_beat / 5)  # a.u.
w_sys, w_dias = 0.06, 0.08  # s: widths of the two waves
pulses = np.zeros((len(r_ppg), tt.size))  # one row per beat: its noiseless pulse
for k, r in enumerate(r_ppg / fs_ppg):
    pulses[k] = (np.exp(-((tt - r - pat[k]) ** 2) / (2 * w_sys ** 2))
                 + dias_amp[k] * np.exp(-((tt - r - pat[k] - dias_delay[k]) ** 2) / (2 * w_dias ** 2)))
f_resp, a_resp, noise_sd = 0.25, 0.2, 0.01  # Hz, a.u., a.u.
rng(0)
ppg_no_noise = pulses.sum(axis=0) + a_resp * np.sin(2 * np.pi * f_resp * tt)  # a.u.: the baseline, no noise
ppg = ppg_no_noise + noise_sd * np.sqrt(12) * (rand(1, tt.size).ravel() - 0.5)  # a.u.: the PPG analysed below

true = {key: np.full(len(r_ppg), np.nan) for key in ("onset", "sys_peak", "d_notch", "dias_peak")}
for k, r in enumerate(r_ppg):
    p = pulses[k]
    i_sys = r + int(np.argmax(p[r:r + int(0.6 * fs_ppg)]))
    i_dias_wave = round((r / fs_ppg + pat[k] + dias_delay[k]) * fs_ppg)
    i_n = i_sys + int(np.argmin(p[i_sys:i_dias_wave]))
    i_d = i_n + int(np.argmax(p[i_n:i_dias_wave + int(0.1 * fs_ppg)]))
    dp = np.diff(p[r:i_sys + 1])
    i_u = int(np.argmax(dp))
    i_on = r + int(np.flatnonzero(dp[:i_u] < 0.1 * dp[i_u])[-1]) + 1
    true["onset"][k], true["sys_peak"][k], true["d_notch"][k], true["dias_peak"][k] = i_on, i_sys, i_n, i_d

# %% [markdown]
# ## Fiducial points
# The onset, systolic peak, dicrotic notch and diastolic peak of every beat (NaN where not found; the last beat,
# whose search window ends at the next R peak, has none). What to look for in the figure (the first 5 s): each R
# peak (dotted line) opens the search window of its pulse wave; the four detected points of every beat sit on the
# true points (black crosses), although the PPG rides on a respiratory baseline, except the onset (later, as
# explained above) and, in many beats, the systolic peak (on the upstroke, see the errors below).
# %%
positions, exitflag = fiducial_det_ppg(ppg, r_ppg, fs_ppg)
print("exit flag:", exitflag["status"])
t_view = 5.0  # s shown: about five beats
t_ecg = np.arange(ecg.size) / fs  # s
marks = (("onset", "go", "onset (foot)"), ("sys_peak", "ro", "systolic peak"), ("d_notch", "bs", "dicrotic notch"),
         ("dias_peak", "m^", "diastolic peak"))
fig, axs = plt.subplots(2, 1, figsize=(14, 6), sharex=True)
axs[0].plot(t_ecg, ecg, "k", lw=0.8)
axs[0].plot(t_ecg[r_idx], ecg[r_idx], "rv", label="R peak (peak_det_likelihood)")
axs[0].set_ylabel("ECG lead II (mV)")
axs[0].set_title("The R peaks of the ECG (top) guide the search of the PPG points of each beat (bottom)")
axs[1].plot(tt, ppg, "k", lw=0.8, label="synthetic PPG")
for k, m, label in marks:
    i = np.asarray(positions[k], dtype=float)
    i = i[np.isfinite(i)].astype(int)
    axs[1].plot(tt[i], ppg[i], m, ms=7, label=label)
it = np.concatenate([true[k] for k, _, _ in marks]).astype(int)
axs[1].plot(tt[it], ppg[it], "kx", ms=9, mew=1.5, label="true points")
axs[1].set_ylabel("PPG (a.u.)")
axs[1].set_xlabel("time (s)")
for ax in axs:
    for r in r_ppg / fs_ppg:
        ax.axvline(r, color="r", lw=0.6, ls=":")
    ax.grid(True, alpha=0.3)
    ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), fontsize=8)
axs[1].set_xlim(0, t_view)
plt.tight_layout()

# %% [markdown]
# Caption: the notch and the diastolic peak lie on their true points; the onset is later than the true foot; in
# many beats (here four of the five shown) the systolic peak is placed on the upstroke, before the maximum.
#
# ## Detection errors
# The error of every point (detected minus true, in ms) over all the beats, for the PPG without and with the
# noise: its mean (bias), its standard deviation, and the largest absolute error. Without noise every point but
# the onset is within two samples (8 ms). The noise (1% of the pulse) moves the systolic peak by up to tens of ms:
# the detector looks for a local minimum of the slope between the steepest upstroke and the maximum (the
# inflection of a systolic shoulder) and, on a pulse without a shoulder, the noise on the slope creates such
# minima. What to look for in the figure (the noisy PPG): the notch and diastolic-peak errors stay within a few
# samples; the onset errors sit at their bias; the systolic-peak errors are scattered below zero.
# %%
to_ms = 1000.0 / fs_ppg
positions_no_noise, _ = fiducial_det_ppg(ppg_no_noise, r_ppg, fs_ppg)
err = {}
for case, pos in (("without noise", positions_no_noise), ("with noise", positions)):
    print(f"{case}: {'point':10s} {'beats':>5s} {'mean':>7s} {'SD':>6s} {'max |e|':>8s}  (ms, detected - true)")
    for k, _, label in marks:
        e = (np.asarray(pos[k], dtype=float) - true[k]) * to_ms
        err[k] = e  # the last case (with noise) is drawn
        ok = np.isfinite(e)
        print(f"{'':{len(case) + 1}s} {k:10s} {ok.sum():5d} {np.mean(e[ok]):7.1f} {np.std(e[ok]):6.1f} "
              f"{np.max(np.abs(e[ok])):8.1f}")
plt.figure(figsize=(14, 3.5))
for j, (k, m, label) in enumerate(marks):
    plt.plot(k_beat + (j - 1.5) * 0.12, err[k], m, ms=6, label=label)
plt.axhline(0, color="k", lw=0.8)
plt.xlabel("beat number")
plt.ylabel("detected - true (ms)")
plt.title("Detection errors with noise: notch and diastolic peak within a few samples; systolic peak scattered")
plt.legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), fontsize=8)
plt.grid(True, alpha=0.3)
plt.tight_layout()

# %% [markdown]
# ## Pulse arrival time and systole, beat by beat
# The pulse arrival time (PAT) is measured here from the R peak to the PPG onset (the foot, less affected by the
# shape of the pulse than the systolic peak), and the systole from the onset to the dicrotic notch. What to look
# for: the detected PAT (markers) follows the true one (line), which varies with the synthetic pulse arrival time
# (period of 7 beats), shifted up by the onset bias of about 35 ms; the detected systole is shorter than the true
# one by the same bias, and the true systole hardly varies (the notch moves little with the diastolic wave).
# %%
pat_true = (true["onset"] - r_ppg) * to_ms
pat_det = (positions["onset"] - r_ppg) * to_ms
sys_true = (true["d_notch"] - true["onset"]) * to_ms
sys_det = (positions["d_notch"] - positions["onset"]) * to_ms
fig, axs = plt.subplots(2, 1, figsize=(14, 5.5), sharex=True)
axs[0].plot(k_beat, pat_true, "k-", label="true")
axs[0].plot(k_beat, pat_det, "go", label="fiducial_det_ppg")
axs[0].set_ylabel("R to PPG onset (ms)")
axs[0].set_title("Pulse arrival time (R peak to PPG onset): the detector follows the changes, about 35 ms late")
axs[1].plot(k_beat, sys_true, "k-", label="true")
axs[1].plot(k_beat, sys_det, "bs", label="fiducial_det_ppg")
axs[1].set_ylabel("onset to notch (ms)")
axs[1].set_title("Systole (PPG onset to dicrotic notch): shorter by the onset bias")
axs[1].set_xlabel("beat number")
for ax in axs:
    ax.grid(True, alpha=0.3)
    ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), fontsize=8)
plt.tight_layout()

# %% [markdown]
# ## Pulse timing features
# The 12 features (ms) of ppg_interval_features, computed from the same points of the noisy PPG: unlike a pulse
# of fixed shape, the systole now has a non-zero spread (SD and RMSSD), from the varying diastolic wave; the
# spread of the onset-to-systolic-peak time comes mostly from the misplaced systolic peaks.
# %%
features, info, _ = ppg_interval_features(ppg, r_ppg, fs_ppg)
for name, value, unit in zip(info["names"], features, info["units"]):
    print(f"{name:22s} {value:8.1f} {unit}")
plt.show()
