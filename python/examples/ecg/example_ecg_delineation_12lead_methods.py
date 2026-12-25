r"""The five delineators of a 12-lead ECG in OSET, side by side on a PTB-XL record.

ECG delineation finds the fiducial points of each beat: the onset, peak and end of the P wave, the onset
and end of the QRS complex, and the peak and end of the T wave. From them come the global intervals of
a clinical ECG report: the PR interval, the P-wave and QRS durations and the QT interval.
`oset.ecg.delineation.ecg_delineate_12lead` runs a whole 12-lead chain (filtering, R peaks, beat
grouping, the average beat of the dominant beats) and then one of five delineators, chosen by
`fiducial_source`:

* `"average"`: OSET's average-beat delineator (`ecg_delineate_avg_beat`) on the median beat of the
  dominant beats, with global (multilead) points;
* `"per_beat_median"`: the same delineator on every dominant beat alone, each point the median over the
  beats (it removes the smearing of an averaged beat and the noise of a single beat);
* `"wavedet"`: the wavelet delineator of Martinez et al. (2004), in `ecg_delineate_wavedet`, a
  reimplementation for OSET inspired by the ecg-kit code and the authors' published papers, run on the
  record with the R peaks of the chain, its per-beat marks merged as medians;
* `"lsim"`: LSIM-Deli (`ecg_delineate_lsim`; Karimi and Sameni), a latent structure influence model
  (coupled hidden Markov models) run on each lead, the global point of a beat being the median over the
  leads; its initialisation is random, so the random state of OSET is set before it;
* `"bayes"` (the default): a Bayesian fusion of the per-beat median, wavedet and a third configuration,
  each corrected by its bias and weighted by the minimum-variance (BLUE) weights of its errors against
  a reference, here the default: the global points of GE's 12SL program on 400 PTB-XL records.

This example runs the five on the same record and shows where each puts the fiducial points: on three
beats of lead II, and on the average beats of a few leads, then prints the global intervals of each.

What to look for: the methods agree on the R peak (it is given: the chain's R peaks) and closely on the
P peak and the T peak; they differ most on the boundaries, the onsets and ends of the waves, whose
definition is a convention (where a slow wave leaves the baseline) rather than a sharp feature: the QRS
onset and end and the T end (wavedet puts the QRS onset earlier and its end later, LSIM ends the T wave
earlier), and the P onset (the fusion puts it later, the convention of 12SL). The differences of a few ms
to a few tens of ms change the intervals by the same amounts.

How good each is, against expert and device annotations on public databases (LUDB, QTDB, PTB-XL with the
12SL points), with confidence intervals and paired comparisons, is the subject of the benchmarks of OSET:
see the benchmark suite ([benchmarks/README.md](../../../benchmarks/README.md)) and the ECG delineation
leaderboard ([benchmarks/ecg-fiducial-points/LEADERBOARD.md](../../../benchmarks/ecg-fiducial-points/LEADERBOARD.md)).
The benchmarks also compare OSET's delineators with external tools (ecg-kit, NeuroKit2, ECGDeli); these are
used by the benchmarks only, never by OSET's functions or examples.

Requirements: the wavedet reimplementation is an optional package with its own terms, in
third_party/wavedet (Python: the extra `oset[wavedet]`, or third_party/wavedet/python/src on the Python
path; MATLAB: third_party/wavedet/matlab on the path, which setup_oset adds in a clone of the
repository). `"wavedet"` and the default fusion `"bayes"` need it; the other three methods do not.

References: J. P. Martinez, R. Almeida, S. Olmos, A. P. Rocha and P. Laguna, "A wavelet-based ECG
delineator: evaluation on standard databases," IEEE Trans. Biomed. Eng., 51(4):570-581, 2004,
doi:10.1109/TBME.2003.821031. P. Wagner et al., "PTB-XL, a large publicly available electrocardiography
dataset," Sci. Data, 7:154, 2020, doi:10.1038/s41597-020-0495-6. N. Strodthoff et al., "PTB-XL+, a
comprehensive electrocardiographic feature dataset," Sci. Data, 10:279, 2023,
doi:10.1038/s41597-023-02153-8.

Python twin of matlab/examples/ecg/example_ecg_delineation_12lead_methods.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset.ecg.delineation import ecg_delineate_12lead
from oset.generic.random import rng

# %% [markdown]
# ## Data
# Sample record ecg_0006: a PTB-XL record (12 standard leads, 10 s at 500 Hz) stored as 16-bit ADC
# samples; the physical value in mV is (data - adc_zero) / adc_gain. `ecg_delineate_12lead` takes the
# ECG in uV.
# %%
rec = load_sample("ecg_0006")
fs = rec["fs"]
leads = rec["channel_names"]
ecg_mv = (rec["data"].astype(float) - rec["adc_zero"].reshape(-1, 1)) / rec["adc_gain"].reshape(-1, 1)  # mV
ecg_uv = 1000 * ecg_mv  # uV, the unit of ecg_delineate_12lead
print(f"{len(leads)} leads ({', '.join(leads)}), {ecg_mv.shape[1] / fs:.0f} s at {fs:.0f} Hz")

# %% [markdown]
# ## The five delineators
# The same chain is run five times, changing only `fiducial_source`; every other parameter keeps its
# default. LSIM draws its initialisation from OSET's random stream, which is seeded (`rng(0)`, MATLAB's
# start-up state) before each run, so that the MATLAB twin gives the same marks. LSIM is much slower than
# the others (it fits a model to every lead).
# %%
methods = ("bayes", "per_beat_median", "average", "wavedet", "lsim")
results = {}
for m in methods:
    rng(0)  # the random state of LSIM's initialisation (no effect on the other methods)
    results[m] = ecg_delineate_12lead(ecg_uv, fs, leads, fiducial_source=m)
ref = results["bayes"]  # the chain (filtering, R peaks, average beat) is the same for all the methods
print(f"{len(ref['r_peaks'])} beats, all of the dominant shape: {bool(np.all(ref['dominant']))}")

# %% [markdown]
# ## The global intervals
# From each method's global points (ms): PR = QRS onset - P onset, P duration = P end - P onset,
# QRS duration = QRS end - QRS onset, QT = T end - QRS onset.
#
# What to look for: the spread over the methods, which is the size of the convention differences
# described above: a few ms for the P duration (104-108 ms), 16 ms for the QRS duration (wavedet's wider
# QRS, 110 ms against 92-96 ms), and about 20 ms for the PR interval (132-152 ms, LSIM the longest, with
# its earlier P onset) and for the QT interval (392-412 ms, LSIM the shortest, with its earlier T end).
# %%
names = {"bayes": "bayes (default)", "per_beat_median": "per_beat_median", "average": "average",
         "wavedet": "wavedet", "lsim": "lsim"}
print(f"{'method':18s} {'PR (ms)':>8s} {'P dur (ms)':>11s} {'QRS (ms)':>9s} {'QT (ms)':>8s}")
for m in methods:
    g = results[m]["global_points"]
    pr, pd, qrs, qt = (1000 * (g[b] - g[a]) / fs for a, b in
                       (("Pon", "QRSon"), ("Pon", "Poff"), ("QRSon", "QRSoff"), ("QRSon", "Toff")))
    print(f"{names[m]:18s} {pr:8.0f} {pd:11.0f} {qrs:9.0f} {qt:8.0f}")

# %% [markdown]
# ## (a) The fiducial points of every method on two beats of lead V5
# The filtered lead V5 (the chain's filtered signal, in mV) over beats 4 and 5, once per method, with the
# method's points of each beat: P wave (green), QRS complex (red) and T wave (blue); onsets as
# right-pointing triangles, peaks as circles, ends as left-pointing triangles; the dotted vertical lines
# are the QRS onset and the T end, the boundaries of the QT interval. V5 is shown because the limb leads
# of this record carry muscle noise, while V5 shows the P, QRS and T waves cleanly. The points of a beat
# are the method's global (multilead) points carried to the beat by template matching of its waves
# (`ecg_beat_points_template`): the same points as those of the table, beat by beat, and the same for
# every lead (a global onset may thus precede the visible onset in V5, since another lead starts
# earlier).
#
# What to look for: the peaks (circles) agree from panel to panel; the onsets and ends move: the QRS
# onset of wavedet earlier and its QRS end later, the T end of LSIM earlier, the P onset of LSIM earlier
# and that of the fusion later.
# %%
FIDS = (("Pon", "g", ">"), ("P", "g", "o"), ("Poff", "g", "<"), ("QRSon", "r", ">"), ("QRSoff", "r", "<"),
        ("T", "b", "o"), ("Toff", "b", "<"))
FID_NAMES = ("P onset", "P peak", "P end", "QRS onset", "QRS end", "T peak", "T end")
lead_shown = leads.index("V5")
x_lead = ref["ecg_filtered"][lead_shown] / 1000  # mV
beats = (3, 4)  # beats 4 and 5 (0-based indexes), inside the record
b0 = min(results[m]["beat_points"]["Pon"][beats[0]] for m in methods)
b1 = max(results[m]["beat_points"]["Toff"][beats[-1]] for m in methods)
span = np.arange(int(b0 - 0.1 * fs), int(b1 + 0.1 * fs))  # 100 ms of margin
fig, ax = plt.subplots(len(methods), 1, figsize=(15, 13), sharex=True, layout="constrained")
for a, m in zip(ax, methods):
    bp = results[m]["beat_points"]
    a.plot(span / fs, x_lead[span], color="0.3", lw=1.2)
    for i in beats:
        for k in ("QRSon", "Toff"):
            if np.isfinite(bp[k][i]):
                a.axvline(bp[k][i] / fs, color="0.5", ls=":", lw=1.2)
        for k, c, mk in FIDS:
            v = bp[k][i]
            if np.isfinite(v):
                a.plot(v / fs, x_lead[int(v)], mk, color=c, ms=10, mfc="none" if mk == "o" else c, mew=2)
    a.set_title(f"fiducial_source = \"{m}\"", loc="left", fontsize=11)
    a.set_ylabel("V5 (mV)")
    a.grid(True, alpha=0.4)
ax[-1].set_xlabel("time (s)")
handles = [Line2D([], [], color="0.3", lw=1.2, label="lead V5 (filtered)")]
handles += [Line2D([], [], ls="", marker=mk, color=c, mfc="none" if mk == "o" else c, ms=10, mew=2, label=lbl)
            for (_, c, mk), lbl in zip(FIDS, FID_NAMES)]
handles.append(Line2D([], [], color="0.5", ls=":", lw=1.2, label="QRS onset and T end (QT)"))
fig.legend(handles=handles, loc="outside lower center", ncol=9, fontsize=10)
fig.suptitle("(a) The fiducial points of the five delineators on beats 4 and 5 of lead V5 (ecg_0006, PTB-XL)",
             fontsize=14)

# %% [markdown]
# ## (b) The global points of every method on the average beats
# Top: the average beat of the dominant beats (the chain's median beat, the same for every method) of
# leads II, V2 and V5, in mV against the time from the R peak (ms). Bottom, on the same time axis: one
# row per method with its global points as ticks (P onset, peak and end in green, QRS onset and end in
# red, T peak and end in blue). The global points are multilead, one set of points for all the leads, so
# the rows are the same under the three leads, while the leads show that each wave starts and ends at a
# different time in each lead (a global onset is close to the earliest lead onset, a global end to the
# latest lead end).
#
# What to look for: the rows line up at the peaks and part at the boundaries; the QRS end and the T end
# are where the methods differ most.
# %%
avg = ref["avg_beat"] / 1000  # mV
c0 = ref["avg_center"]
t_ms = 1000 * (np.arange(avg.shape[1]) - c0) / fs
show = ("II", "V2", "V5")
fig, ax = plt.subplots(2, len(show), figsize=(15, 8), sharex=True, height_ratios=(2, 1.3), layout="constrained")
for col, name in enumerate(show):
    ax[0, col].plot(t_ms, avg[leads.index(name)], "k", lw=1.5)
    ax[0, col].set_title(f"lead {name}")
    ax[0, col].grid(True, alpha=0.4)
    for j, m in enumerate(methods):
        g = results[m]["global_points"]
        for k, c, _ in FIDS:
            if np.isfinite(g[k]):
                tk = 1000 * (g[k] - c0) / fs
                ax[1, col].plot([tk, tk], [j - 0.35, j + 0.35], color=c, lw=2.5)
    ax[1, col].set_yticks(range(len(methods)), methods if col == 0 else [])
    ax[1, col].set_ylim(len(methods) - 0.5, -0.5)
    ax[1, col].grid(True, axis="x", alpha=0.4)
    ax[1, col].set_xlabel("time from the R peak (ms)")
    ax[1, col].set_xlim(-250, 400)
ax[0, 0].set_ylabel("amplitude (mV)")
ax[1, 0].set_ylabel("global points")
handles = [Line2D([], [], color="k", lw=1.5, label="average beat"),
           Line2D([], [], color="g", lw=2.5, label="P onset, peak, end"),
           Line2D([], [], color="r", lw=2.5, label="QRS onset, end"),
           Line2D([], [], color="b", lw=2.5, label="T peak, end")]
fig.legend(handles=handles, loc="outside lower center", ncol=4, fontsize=10)
fig.suptitle("(b) The global points of the five delineators on the average beats (ecg_0006, PTB-XL)", fontsize=14)
plt.show()
