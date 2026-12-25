"""Rhythm measures from beat and P-wave times: intervals, rates, pairing, regularity, runs and AV conduction.

The rhythm functions of `ecg/rhythm` work on event times (R-peaks, QRS onsets, P-wave onsets), whatever
detector gave them. On a short synthetic rhythm with a stretch of atrial bigeminy (a premature, conducted P
wave after every normal beat) and one non-conducted premature P wave, on two synthetic AV blocks, and on a
rhythm with a premature and an escape ventricular beat, the example shows:

* `rr_interval_series`: RR, PP and PR interval series (ms) and the RR ratios (each interval against the
  median of all intervals), each value with the beat it belongs to;
* `ecg_rate`: heart rates (bpm) from intervals, or from the number of beats over a span;
* `p_qrs_pairing`: the P waves of each RR interval and the P wave of each beat (within a PR range);
* `rhythm_regularity`: the means, deviations and ranges of the PP and RR intervals, and the atrial and
  ventricular rates;
* `rhythm_runs`: runs of flagged beats (here premature beats), repeating patterns (bigeminy), monotone
  runs and the runs followed by a flagged beat;
* `rhythm_repeat_period`: the period of a repeating series;
* `av_conduction_pattern`: the AV conduction ratio and pattern (2:1 block, Wenckebach / Mobitz I);
* `beat_class_rhythm`: the class of each beat from its timing and its QRS and PR (dominant, premature,
  escape).

The rhythms are drawn as ladder diagrams, the classic way of reading AV conduction: one row of atrial
events (P waves), one row of ventricular events (QRS complexes), and a line from each P wave to the QRS it
conducts, labelled with its PR interval. A P wave with no line is not conducted. Beat numbers are printed
1-based in both languages.

What to look for: every premature beat of the bigeminy has its own early P wave (an atrial, not a
ventricular, premature beat); the RR ratios below 0.8 mark the premature beats, which form one bigeminy
stretch of 3 cycles; the 2:1 block is recognised by its conduction ratio and the Wenckebach periods by the
PR that lengthens before each blocked P wave. Try other event times.

Python twin of matlab/examples/ecg/example_rhythm_measures.m.
"""
import matplotlib.pyplot as plt
import numpy as np

from oset.ecg.rhythm import (
    av_conduction_pattern,
    beat_class_rhythm,
    ecg_rate,
    p_qrs_pairing,
    rhythm_regularity,
    rhythm_repeat_period,
    rhythm_runs,
    rr_interval_series,
)


def ints(v):
    """Integers as text."""
    return " ".join(str(int(k)) for k in v)


def num(v, fmt="{:.0f}"):
    """Numbers as text."""
    return " ".join(fmt.format(k) for k in v)


def ladder(ax, p, q, p_of_beat, fs, beat_color=None, title=""):
    """Ladder diagram: P waves on the atrial row (y = 1), QRS complexes on the ventricular row (y = 0), a line
    from each conducting P wave to its QRS labelled with the PR (ms); non-conducted P waves are crossed."""
    beat_color = ["k"] * len(q) if beat_color is None else beat_color
    conducted = {int(j) for j in p_of_beat if np.isfinite(j)}
    for i, j in enumerate(p_of_beat):
        if np.isfinite(j):
            j = int(j)
            ax.plot([p[j] / fs, q[i] / fs], [1, 0], color="0.5", lw=1)
            ax.text((p[j] + q[i]) / (2 * fs) + 0.02, 0.5, f"{1000 * (q[i] - p[j]) / fs:.0f} ms", fontsize=8,
                    va="center")
    for j in range(len(p)):
        ax.plot(p[j] / fs, 1, "o" if j in conducted else "x", color="tab:blue", ms=8, mew=2)
    for i in range(len(q)):
        ax.plot(q[i] / fs, 0, "s", color=beat_color[i], ms=8)
        ax.text(q[i] / fs, -0.22, str(i + 1), ha="center", fontsize=8)
    ax.set_yticks([0, 1], ["V (QRS)", "A (P waves)"])
    ax.set_ylim(-0.4, 1.3)
    ax.set_xlabel("time (s)")
    ax.set_title(title)
    ax.grid(True, axis="x")


# %% [markdown]
# ## A synthetic rhythm
# Twelve R-peaks and thirteen P-wave onsets (samples at 500 Hz, given as 0-based sample positions in
# Python and as the same positions plus one in MATLAB). The normal beats come every 800 ms (75 bpm); beats
# 4, 6 and 8 come 560 ms after the previous beat and are followed by a 1040 ms pause: a stretch of
# bigeminy. Every beat, premature or not, has a P wave 160 ms before its R-peak, so each premature beat is
# started by a premature P wave: an atrial (not a ventricular) premature beat. One more premature P wave
# (sample 1300, 240 ms after beat 4, where it would hide in the T wave of a real ECG) is not conducted: no
# QRS follows it, a blocked atrial premature beat.
# %%
fs = 500.0  # Hz
r = np.array([100, 500, 900, 1180, 1700, 1980, 2500, 2780, 3300, 3700, 4100, 4500], dtype=float)
p = np.array([20, 420, 820, 1100, 1300, 1620, 1900, 2420, 2700, 3220, 3620, 4020, 4420], dtype=float)
rr, beat = rr_interval_series(r, fs)
pp, _ = rr_interval_series(p, fs, kind="events")
ratio, rbeat = rr_interval_series(r, fs, kind="rr_ratio", reference="median_all")
print("RR (ms):", num(rr), " ending beats", ints(beat + 1))
print("PP (ms):", num(pp))
print("RR ratio (to the median RR):", num(ratio, "{:.2f}"))

# %% [markdown]
# ## Rates, P-QRS pairing and regularity
# A P wave belongs to a beat when it precedes its R-peak by 120 to 220 ms (a PR range around the 160 ms
# of this rhythm). The pairing gives the PR of every paired beat, the P waves of every RR interval (two in
# the interval that holds the blocked P wave) and the unpaired P waves (the blocked one, P wave 5). The
# atrial rate is higher than the ventricular rate because of that extra P wave.
#
# What to look for in the ladder diagram: every QRS (square) has a line from its own P wave (circle) with
# the same PR of 160 ms, the premature beats (red) included, and the crossed P wave after beat 4 has no
# line: it did not reach the ventricles.
# %%
print("rates (bpm):", num(ecg_rate(rr), "{:.1f}"), f"; by count {ecg_rate(r, fs, kind='count'):.1f} bpm")
pr_min, pr_max = 120.0, 220.0  # ms
pq = p_qrs_pairing(p, r, fs, pr_min, pr_max)
print("PR (ms):", num(pq["pr"]), "of beats", ints(np.asarray(pq["pr_beat"]) + 1))
print("P waves per RR interval:", ints(pq["p_per_rr"]), "; unpaired P waves:", ints(pq["unpaired_p"] + 1),
      "; beats without a P wave:", len(pq["beats_without_p"]))
reg = rhythm_regularity(r, p, fs)
print(f"RR mean {reg['rr_mean']:.1f} ms, SD {reg['rr_sd']:.1f} ms, range {reg['rr_range']:.0f} ms; "
      f"atrial rate {reg['atrial_rate']:.1f} bpm, ventricular rate {reg['ventricular_rate']:.1f} bpm")
premature_ratio = 0.8  # RR ratio below which a beat is premature
premature = np.zeros(len(r), dtype=bool)
premature[rbeat[ratio < premature_ratio]] = True
fig, ax = plt.subplots(figsize=(14, 3.2))
ladder(ax, p, r, pq["p_of_beat"], fs, ["tab:red" if f else "k" for f in premature],
       "Ladder diagram: each premature beat (red) is conducted from its own early P wave; the crossed P "
       "wave is blocked")
fig.tight_layout()
plt.show()

# %% [markdown]
# The ladder diagram: P waves (circles: conducted, cross: not conducted) on the atrial row, QRS complexes
# (squares, numbered; red: premature) on the ventricular row, the PR (ms) on each conduction line.
#
# ## Runs of premature beats
# A beat is premature when its RR ratio is below 0.8: its RR interval is 20 % shorter than the median RR
# of the record (800 ms here). The median of all intervals is a robust reference for a short record with
# one dominant rhythm; a running reference (`reference="median_before"` with a `window` of a few intervals)
# follows rate changes but is pulled by the bigeminy itself: after the 1040 ms pauses the normal 800 ms
# intervals would look premature. `rhythm_runs` gives the runs of premature beats, the bigeminy stretches
# (every second beat premature, period 2), the lengthening runs of a series (here a series of five
# intervals, in ms) and those followed by a flagged beat. A bigeminy cycle is a normal beat followed by a
# premature one, so the stretch starts at the normal beat 3. `rhythm_repeat_period` finds the period of the
# RR intervals of the bigeminy stretch (phases within 20 ms; periods up to 3 beats).
#
# What to look for in the RR tachogram (each RR interval at the beat that ends it): the premature beats
# (red) are the 560 ms intervals, each followed by a 1040 ms pause; over the shaded stretch the intervals
# alternate short-long, which is what period 2 means.
# %%
starts, lengths = rhythm_runs(premature)
print("premature beats:", ints(starts + 1), "(runs of", ints(lengths), "beats)")
b_start, b_cycles = rhythm_runs(premature, kind="repeating", period=2)
print(f"bigeminy from beat {b_start[0] + 1}, {b_cycles[0]} cycles")
series = np.array([150.0, 160.0, 175.0, 190.0, 150.0])  # ms
m_start, m_len = rhythm_runs(series, kind="monotone")
f_start, _ = rhythm_runs([False, False, False, False, True], kind="followed_by", runs=(m_start, m_len))
print(f"lengthening run from value {m_start[0] + 1} ({m_len[0]} values), followed by a flagged beat: "
      f"{str(len(f_start) == 1).lower()}")
tol, max_period = 20.0, 3  # ms, beats
end = b_start[0] + 2 * b_cycles[0] - 1  # last beat of the bigeminy stretch (0-based)
fig, ax = plt.subplots(figsize=(12, 4))
ax.axvspan(b_start[0] + 1 - 0.5, end + 1 + 0.5, color="0.9", label="bigeminy stretch (rhythm_runs)")
ax.plot(beat + 1, rr, "o-", color="tab:blue", label="RR interval")
ax.plot(beat[premature[beat]] + 1, rr[premature[beat]], "ro", ms=10, label="premature beats (RR ratio < 0.8)")
ax.axhline(np.median(rr), color="k", ls="--", lw=1, label="median RR (reference)")
ax.set_xlim(0.5, beat[-1] + 1 + 0.5)
ax.set_xticks(np.arange(1, len(r) + 1))
ax.set_ylim(0.9 * rr.min(), 1.1 * rr.max())
ax.set_xlabel("beat number")
ax.set_ylabel("RR interval (ms)")
ax.set_title("RR tachogram: three premature beats, each followed by a pause, form a bigeminy stretch")
ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), fontsize=9)
ax.grid(True)
fig.tight_layout()
plt.show()
print(f"repeat period of the bigeminy RR intervals: {rhythm_repeat_period(rr[2:8], tol, max_period):.0f} beats")

# %% [markdown]
# The bigeminy stretch (shaded) covers beats 3 to 8: three normal-premature cycles.
#
# ## AV conduction
# Two synthetic AV blocks at 500 Hz: P waves every 0.4 s with every second one conducted at a PR of 160 ms
# (2:1 block), and P waves every 0.8 s whose PR lengthens (160, 220, 260 ms) until one is blocked
# (Wenckebach, or Mobitz I).
#
# `av_conduction_pattern` reports the 2:1 block through its conduction ratio ("2:1": two P waves in every
# RR interval). Its pattern is "other" by design: with only one conducted beat between two blocked P waves
# no PR can lengthen, so a 2:1 block cannot be told Mobitz I from Mobitz II (the guideline definition of
# Mobitz II excludes 2:1 block, Kusumoto et al. 2019, doi:10.1161/CIR.0000000000000628). In the
# Wenckebach rhythm the PR before each drop is longer than the first PR after it: Mobitz I.
#
# What to look for in the ladder diagrams: in the 2:1 block every second P wave is crossed and the PR of
# the conducted ones is constant; in the Wenckebach rhythm the PR labels grow 160, 220, 260 ms, then a P
# wave is crossed and the cycle restarts at 160 ms.
# %%
p1 = np.arange(0.5, 9.5, 0.4) * fs
q1 = p1[::2] + 0.16 * fs
out1 = av_conduction_pattern(p1, q1, fs)
print(f"2:1 block : ratio {out1['ratio']}, pattern {out1['pattern']}, blocked P waves "
      f"{ints(np.asarray(out1['blocked_p']) + 1)}")
p2 = np.arange(0.4, 9.6, 0.8) * fs
pr2 = np.tile([0.16, 0.22, 0.26, np.nan], 4)[:p2.size] * fs  # samples; NaN: blocked
q2 = (p2 + pr2)[np.isfinite(pr2)]
out2 = av_conduction_pattern(p2, q2, fs)
print(f"Wenckebach: ratio {out2['ratio']}, pattern {out2['pattern']}, PR before a drop {out2['pr_before_drop']}, "
      f"blocked P waves {ints(np.asarray(out2['blocked_p']) + 1)}")
print("Wenckebach PR (ms):", num(out2["pr_ms"]))
fig, axs = plt.subplots(2, 1, figsize=(14, 5.6), sharex=True)
ladder(axs[0], p1, q1, out1["p_of_beat"], fs, title="2:1 AV block: every second P wave is blocked, the PR of "
       "the conducted ones is constant")
ladder(axs[1], p2, q2, out2["p_of_beat"], fs, title="Wenckebach (Mobitz I): the PR lengthens until a P wave "
       "is blocked")
axs[0].set_xlabel("")
fig.tight_layout()
plt.show()

# %% [markdown]
# Both rhythms on the same time axis: the atrial rate is regular in both; only the conduction differs. The
# last P wave of the Wenckebach rhythm comes after the last QRS: whether it would have been conducted cannot
# be told, and `av_conduction_pattern` does not count it as blocked.
#
# ## Beat classes
# Eleven beats with RR intervals of 0.8 s, a premature wide beat (beat 5: after 0.5 s, QRS 150 ms, no P
# wave) and a late wide beat (beat 9, after 1.3 s); the dominant beats have a QRS of 90 ms and a PR of
# 160 ms. `beat_class_rhythm` classes each non-dominant beat from its timing (premature or late against the
# dominant RR) and its QRS and P wave (a wide QRS without a P wave is ventricular): beat 5 is a ventricular
# premature beat, beat 9 a ventricular escape beat. Unlike the atrial premature beats of the first rhythm,
# these have no P wave of their own.
#
# What to look for in the beat-class timeline: the RR interval of each beat, coloured by its class; the
# premature beat ends a short interval, the escape beat a long one.
# %%
rr_s = np.array([0.8, 0.8, 0.8, 0.5, 1.1, 0.8, 0.8, 1.3, 0.8, 0.8])  # s
rs = np.round(np.cumsum(np.r_[150, rr_s * fs]))
dom = np.ones(rs.size, dtype=bool)
dom[[4, 8]] = False  # beats 5 and 9
qrs = np.where(dom, 90.0, 150.0)  # ms
prs = np.where(dom, 160.0, np.nan)  # ms
classes, _ = beat_class_rhythm(rs, fs, dom, qrs_ms=qrs, pr_ms=prs)
for k in np.flatnonzero(~dom):
    print(f"beat {k + 1}: {classes[k]}")
colors = {"dominant": "k", "ventricular_premature": "tab:red", "ventricular_escape": "tab:orange"}
rr_ms = 1000 * np.diff(rs) / fs
fig, ax = plt.subplots(figsize=(12, 3.6))
for name, col in colors.items():
    sel = [i for i in range(1, rs.size) if classes[i] == name]
    ax.plot(np.asarray(sel) + 1, rr_ms[np.asarray(sel, dtype=int) - 1], "s", color=col, ms=9,
            label=name.replace("_", " "), ls="none")
ax.plot(np.arange(2, rs.size + 1), rr_ms, "-", color="0.6", lw=1, zorder=0)
ax.set_xticks(np.arange(1, rs.size + 1))
ax.set_xlim(0.5, rs.size + 0.5)
ax.set_xlabel("beat number")
ax.set_ylabel("RR interval ending at the beat (ms)")
ax.set_title("Beat classes from timing and QRS width: a ventricular premature beat (5) and an escape beat (9)")
ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), fontsize=9)
ax.grid(True)
fig.tight_layout()
plt.show()

# %% [markdown]
# Beat 5 ends a 500 ms interval and is followed by a compensatory pause; beat 9 comes 1300 ms after the
# previous beat, when the next sinus beat failed to appear in time.
