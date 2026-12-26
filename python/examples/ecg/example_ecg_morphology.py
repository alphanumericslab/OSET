"""ECG wave morphology: QRS waves, notches and slurs, delta and epsilon waves, ST and T shapes, 12-lead summaries.

The morphology of an ECG beat is described by the shape of its waves rather than by their timing: the
sequence of QRS waves (Q, R, S, R', ...) of each lead, the notches (a dip between two maxima) and slurs (a
change of slope on a limb) of a wave, a slow initial QRS upstroke (the delta wave of ventricular
pre-excitation), small terminal deflections after the QRS (the epsilon wave), the slope and curvature of
the ST segment and the amplitude and polarity of the T wave. Across the six chest leads, the lead where R
becomes as large as S is the precordial transition.

Every function works on one lead of a beat (here the median beat of each lead) and the fiducial points of
that beat. The 12-lead functions (ecg_morphology_p_12lead, ecg_morphology_qrs_12lead,
ecg_morphology_st_t_12lead) run them on every lead of a 12-lead delineation (ecg_delineate_12lead) and
summarize the results in the terms of the ECG criteria (notched P waves, monophasic R, broad S, J waves,
ST shapes, ...).

The record is the PTB-XL 12-lead ECG ecg_0006 (10 s, 500 Hz; ADC counts at 1000 per mV, that is uV), a normal
ECG: it has no notch, slur, delta or epsilon wave to show, so a set of synthetic beats (one abnormality each) shows
what each detector looks for and what it returns. The few flags raised on the record are small candidates (20 to
77 uV) that the narration examines one by one.

The definitions follow the AHA/ACCF/HRS recommendations on intraventricular conduction disturbances (Surawicz et
al., Circulation 2009;119:e235-e240, doi:10.1161/CIRCULATIONAHA.108.191095: notched or slurred R waves, the delta
wave of pre-excitation) and the early-repolarization consensus (Macfarlane et al., J Am Coll Cardiol
2015;66:470-477, doi:10.1016/j.jacc.2015.05.033: the end-QRS notch or slur and its peak Jp).

What to look for: the QRS wave sequence of V1 (small r, deep S) against V5 (tall R), the R/S balance that moves from
S-dominant to R-dominant across V1 to V6 (the precordial transition), and in the synthetic beats where each
detector marks its finding. Try the synthetic R and S amplitudes of the transition section, or the size of a
synthetic notch, with other values.

Python twin of matlab/examples/ecg/example_ecg_morphology.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset.ecg.delineation import ecg_delineate_12lead
from oset.ecg.morphology import (
    ecg_morphology_p_12lead,
    ecg_morphology_qrs_12lead,
    ecg_morphology_st_t_12lead,
    epsilon_wave_detect,
    p_wave_notches,
    precordial_transition,
    qrs_delta_wave,
    qrs_wave_segments,
    rs_interval,
    st_segment_shape,
    t_wave_morphology,
    terminal_qrs_notch_slur,
    wave_notches,
)

# %% [markdown]
# ## Data and 12-lead delineation
# ecg_delineate_12lead filters the record, detects the beats, builds the median beat of every lead and
# delineates it; own_points are the fiducial points of the median beat (sample indexes in the beat,
# 0-based in Python, 1-based in MATLAB). The samples of the record are ADC counts at 1000 counts per mV (the
# description of the sample file), so one count is one uV.
# %%
LEADS = ["I", "II", "III", "aVR", "aVL", "aVF", "V1", "V2", "V3", "V4", "V5", "V6"]
rec = load_sample("ecg_0006")
fs = rec["fs"]  # Hz
d = ecg_delineate_12lead(rec["data"], fs, LEADS)  # data in uV
avg = d["avg_beat"]  # leads x samples, uV
g = d["own_points"]
print(len(d["r_peaks"]), "beats; median-beat points:", {k: g[k] for k in ("Pon", "QRSon", "QRSoff", "Ton", "Toff")})

# %% [markdown]
# ## QRS waves of every lead
# qrs_wave_segments splits the QRS complex of each lead into waves (named by sign and order, amplitude in uV
# against the level at the QRS onset); rs_interval is the RS interval of Brugada et al. 1991
# (doi:10.1161/01.CIR.83.5.1649): the time from the onset of the R wave to the nadir of the S wave (ms), of a
# complex that begins with an R wave followed by an S wave only. A complex with a Q wave before the R wave (qRS),
# a QS complex, a monophasic R or an rSR' complex is not an RS complex and has no RS interval (NaN).
# %%
waves = {}
for i, name in enumerate(LEADS):
    waves[name] = qrs_wave_segments(avg[i], fs, g["QRSon"], g["QRSoff"])
    rs = rs_interval(waves[name]["waves"], g["QRSon"], fs)
    print(f"{name:4s}", " ".join(f"{w['name']}({w['amp_uV']:.0f})" for w in waves[name]["waves"]),
          f" RS interval {rs['interval_ms']:.0f} ms")

# %% [markdown]
# The figure shows the whole median beat of V1, V2 and V5 (top, the zoomed span shaded) and the zoom on its QRS
# complex (bottom), with every wave found by qrs_wave_segments labeled by its
# name and its amplitude against the QRS-onset level (the dotted line). What to look for: V1 is a small r followed
# by a deep S (rS), V2 a larger r and the deepest S of the record, V5 a single tall R: the R wave grows and the S
# wave shrinks from V1 to V5.
# %%
c = d["avg_center"]  # sample of the R peak in the median beat
ms = lambda k: (np.asarray(k, dtype=float) - c) * 1000.0 / fs  # sample of the median beat -> ms from the R peak
k_beat = np.arange(max(int(g["Pon"]) - 40, 0), min(int(g["Toff"]) + 40, avg.shape[1]))  # P onset to T offset, +/- 80 ms
fig, axs = plt.subplots(2, 3, figsize=(14, 7.5), sharey=True)
for ax_beat, ax, name in zip(axs[0], axs[1], ("V1", "V2", "V5")):
    y = avg[LEADS.index(name)] / 1000.0  # mV
    k = np.arange(int(g["QRSon"]) - 25, int(g["QRSoff"]) + 26)  # 50 ms around the QRS
    ax_beat.plot(ms(k_beat), y[k_beat], "k", lw=1.2)
    ax_beat.axvspan(ms(k[0]), ms(k[-1]), color="tab:blue", alpha=0.12, lw=0)
    ax_beat.set_title(f"{name}: the median beat (shaded: the zoom)")
    ax_beat.set_xlabel("ms from the R peak")
    ax_beat.grid(True, alpha=0.3)
    ax.plot(ms(k), y[k], "k", lw=1.2)
    ax.axhline(waves[name]["level"] / 1000.0, color="0.5", ls=":", lw=1)
    ax.axvline(ms(g["QRSon"]), color="tab:blue", ls="--", lw=1)
    ax.axvline(ms(g["QRSoff"]), color="tab:blue", ls="--", lw=1)
    for w in waves[name]["waves"]:
        ax.plot(ms(w["peak"]), y[w["peak"]], "o", color="tab:red", ms=5)
        ax.annotate(f"{w['name']} {w['amp_uV']:.0f} uV", (ms(w["peak"]), y[w["peak"]]),
                    xytext=(6, 6 if w["sign"] > 0 else -14), textcoords="offset points", fontsize=9)
    for a in (ax_beat, ax):  # the shared amplitude axis: room for the labels
        a.margins(y=0.15)
    ax.set_title(f"{name}: " + " ".join(w["name"] for w in waves[name]["waves"]))
    ax.set_xlabel("ms from the R peak")
    ax.grid(True, alpha=0.3)
for ax in axs[:, 0]:
    ax.set_ylabel("median beat (mV)")
fig.suptitle("QRS waves of V1, V2 and V5: the R wave grows and the S wave shrinks across the chest leads "
             "(dashed: QRS onset and offset)")
fig.tight_layout()
plt.show()

# %% [markdown]
# The S wave of V1 and V2 is the deepest deflection of the beat (-659 and -1357 uV), the R of V5 the tallest of the
# chest leads (583 uV); no wave of these leads has a notch.

# %% [markdown]
# ## Notches, slurs, delta, epsilon and P-wave notches
# For leads II, V2 and V5: the notches and slurs of the largest QRS wave, the delta wave, the terminal QRS
# notch or slur (a J wave), the epsilon wave (between the QRS offset and the T onset) and the notches of
# the P wave. On this normal record every flag is false except the epsilon wave of lead II: a 20 uV deflection,
# exactly the smallest height the detector accepts (min_uV), in a lead where an epsilon wave is not expected (it
# is a sign of arrhythmogenic right ventricular cardiomyopathy, seen in V1 to V3); it is shown in the last
# figure.
# %%
for name in ("II", "V2", "V5"):
    y = avg[LEADS.index(name)]
    w = max(waves[name]["waves"], key=lambda v: abs(v["amp_uV"]))
    n = wave_notches(y, fs, w["start"], w["end"], w["sign"], waves[name]["level"])
    print(f"{name}: largest wave {w['name']}, notches {len(n['notches'])}, slurs {len(n['slurs'])}; "
          f"delta wave {qrs_delta_wave(y, fs, g['QRSon'], g['QRSoff'])['present']}; "
          f"terminal {terminal_qrs_notch_slur(y, fs, g['QRSon'], g['QRSoff'])['kind']}; "
          f"epsilon wave {epsilon_wave_detect(y, fs, g['QRSoff'], st_end=g['Ton'])['present']}; "
          f"notched P {p_wave_notches(y, fs, g['Pon'], g['Poff'])['any_notch']}")

# %% [markdown]
# ## What each detector finds: synthetic beats
# A synthetic beat at 500 Hz, in uV, is a sum of Gaussian waves (amplitude a, center c in s from the R peak, width
# w in s): P (120 uV), q (-60 uV), R (1000 uV), S (-200 uV) and T (300 uV), with its QRS from -44 to +44 ms. Four
# variants add one abnormality each:
#
# * notched R: the R wave split into two peaks 20 ms apart by a dip (wave_notches);
# * delta wave: a slow ramp of 250 uV from 80 ms before the R peak (a short PR and a slurred upstroke; the QRS onset
#   moves to -80 ms), tested by qrs_delta_wave at Start + 16 ms and Start + 28 ms;
# * J wave: a terminal R without S, with a 120 uV bump on its downslope, 40 ms after the R peak
#   (terminal_qrs_notch_slur: Jo the start, Jp the peak of the end-QRS notch);
# * epsilon wave: an 80 uV bump 75 ms after the R peak, after the QRS offset and before the T wave
#   (epsilon_wave_detect).
#
# The top row shows the whole beats (P, QRS and T waves; the zoomed span shaded), the bottom row the zoom around the
# QRS. What to look for: each detector returns False on the normal beat and True on its own abnormality, and the
# points it reports (red) sit on the abnormality.
# %%
tb = np.arange(-150, 250) / fs  # s from the R peak (sample 150, 0-based, is the R peak)
gw = lambda a, c0, w: a * np.exp(-(tb - c0) ** 2 / (2 * w ** 2))  # one Gaussian wave (uV)
base = gw(120, -0.17, 0.02) + gw(-60, -0.025, 0.006) + gw(1000, 0, 0.009) + gw(-200, 0.025, 0.007) \
    + gw(300, 0.25, 0.045)
i0 = 150  # sample of the R peak (0-based)
qrs_on_s, qrs_off_s, t_on_s = i0 - round(0.044 * fs), i0 + round(0.044 * fs), i0 + round(0.15 * fs)
synthetic = {
    "normal": (base, qrs_on_s),
    "notched R": (base - gw(1000, 0, 0.009) + gw(1000, -0.008, 0.008) + gw(500, 0.012, 0.008)
                  - gw(250, 0.002, 0.004), qrs_on_s),
    "delta wave": (base + gw(60, -0.025, 0.006) + np.where(tb <= 0, 250 * np.clip((tb + 0.08) / 0.06, 0, 1),
                                                           250 * np.exp(-tb / 0.01)), qrs_on_s - round(0.036 * fs)),
    "J wave": (base + gw(200, 0.025, 0.007) + gw(120, 0.04, 0.006), qrs_on_s),
    "epsilon wave": (base + gw(80, 0.075, 0.005), qrs_on_s),
}
fig, axs = plt.subplots(2, 5, figsize=(15, 7), sharey=True)
for ax_beat, ax, (name, (y, qo)) in zip(axs[0], axs[1], synthetic.items()):
    ws = qrs_wave_segments(y, fs, qo, qrs_off_s)
    w = max(ws["waves"], key=lambda v: abs(v["amp_uV"]))
    nt = wave_notches(y, fs, w["start"], w["end"], w["sign"], ws["level"])
    dw = qrs_delta_wave(y, fs, qo, qrs_off_s)
    jw = terminal_qrs_notch_slur(y, fs, qo, qrs_off_s)
    ew = epsilon_wave_detect(y, fs, qrs_off_s, st_end=t_on_s)
    print(f"{name:12s}: notches {len(nt['notches'])}, delta {dw['present']}, terminal {jw['kind']}, "
          f"epsilon {ew['present']}")
    k = np.arange(i0 - round(0.1 * fs), i0 + round(0.15 * fs))
    ax_beat.plot(1000 * tb, y / 1000, "k", lw=1.2)
    ax_beat.axvspan(1000 * tb[k[0]], 1000 * tb[k[-1]], color="0.5", alpha=0.18, lw=0)
    ax_beat.set_title(f"{name}: the beat\n(shaded: the zoom)", fontsize=10)
    ax_beat.set_xlabel("ms from the R peak")
    ax_beat.grid(True, alpha=0.3)
    ax.plot(1000 * tb[k], y[k] / 1000, "k", lw=1.2)
    ax.axvspan(1000 * tb[qo], 1000 * tb[qrs_off_s], color="tab:blue", alpha=0.12, lw=0)
    found = []
    for n_ in nt["notches"]:
        ax.plot(1000 * tb[n_["index"]], y[n_["index"]] / 1000, "rv", ms=8)
        found.append("notch")
    if dw["present"]:
        for dt in (0.0, 0.016, 0.028):  # Start, Start + 16 ms, Start + 28 ms
            j = dw["start"] + round(dt * fs)
            ax.plot(1000 * tb[j], y[j] / 1000, "ro", ms=5)
        found.append("delta (Start, +16, +28 ms)")
    if jw["kind"] in ("notch", "slur"):
        ax.plot(1000 * tb[[jw["jo"], jw["jp"]]], y[[jw["jo"], jw["jp"]]] / 1000, "rs", ms=6)
        found.append(f"J {jw['kind']} (Jo, Jp)")
    if ew["present"]:
        ax.plot(1000 * tb[ew["index"]], y[ew["index"]] / 1000, "r^", ms=8)
        found.append("epsilon")
    ax.set_title(f"zoom, found:\n{', '.join(found) or 'nothing'}", fontsize=10)
    ax.set_xlabel("ms from the R peak")
    ax.grid(True, alpha=0.3)
for ax in axs[:, 0]:
    ax.set_ylabel("synthetic beat (mV)")
fig.suptitle("Each detector fires on its own abnormality only (red: the points it reports; blue: the QRS)")
fig.tight_layout()
plt.show()

# %% [markdown]
# The normal beat raises no flag. The notched R gives one notch (its dip); the delta wave passes the 12SL test (the
# upstroke is still below 1/8 and 1/4 of the R peak 16 and 28 ms after Start); the J wave is an end-QRS notch, and
# wave_notches also counts it as a notch of the R wave, as it is inscribed on the R downslope; the epsilon wave is
# the bump after the QRS offset. The limits of the detectors (depths, slopes, heights) are parameters: the
# literature describes these waves qualitatively.

# %% [markdown]
# ## ST segment and T wave
# The ST segment from the J point (QRS offset) to the T onset, and the T wave, both against the level at
# the QRS onset: the J-point level (uV), the ST slope and curvature labels, the T amplitude (uV) and its
# upright, flat and biphasic flags.
# %%
for name in ("II", "V2", "V5"):
    y = avg[LEADS.index(name)]
    lvl = float(y[int(g["QRSon"])])
    st = st_segment_shape(y, fs, g["QRSoff"], st_end=g["Ton"], t_peak=g["T"], level=lvl)
    tw = t_wave_morphology(y, fs, g["QRSoff"], g["T"], g["Toff"], level=lvl)
    print(f"{name:3s} ST: J {st['j_uV']:.0f} uV, {st['slope']}, {st['curvature']};  "
          f"T: {tw['amp_uV']:.0f} uV, upright {tw['upright']}, flat {tw['flat']}, biphasic {tw['biphasic']}")

# %% [markdown]
# ## Precordial transition
# The largest R and the deepest S of V1 to V6 (uV) give the transition lead; two synthetic sets of amplitudes
# (uV) show an early and a late transition.
# %%
r_uv = [max([w["amp_uV"] for w in waves[v]["waves"] if w["sign"] > 0], default=0.0) for v in LEADS[6:]]
s_uv = [min([w["amp_uV"] for w in waves[v]["waves"] if w["sign"] < 0], default=0.0) for v in LEADS[6:]]
print("R (uV):", " ".join(f"{v:.0f}" for v in r_uv), " S (uV):", " ".join(f"{v:.0f}" for v in s_uv))
print("this record:", precordial_transition(r_uv, s_uv))
print("early:", precordial_transition([800, 900, 1000, 1100, 1200, 1300], [-100, -100, -100, -80, -50, -50]))
print("late :", precordial_transition([50, 60, 80, 100, 400, 900], [-900, -900, -900, -800, -300, -100]))

# %% [markdown]
# The figure shows the R amplitude and the S depth of V1 to V6. What to look for: |S| is larger than R in V1 and V2,
# the two are about equal in V3 (509 and 554 uV: equiphasic within the tolerance of precordial_transition), and R
# dominates from V4 on: the transition is at V3, a normal position.
# %%
xv = np.arange(6)
plt.figure(figsize=(9, 4))
plt.bar(xv - 0.2, np.array(r_uv) / 1000, 0.4, color="tab:blue", label="R amplitude")
plt.bar(xv + 0.2, -np.array(s_uv) / 1000, 0.4, color="tab:orange", label="|S| depth")
it = LEADS[6:].index(precordial_transition(r_uv, s_uv).split()[-1])
plt.axvspan(it - 0.5, it + 0.5, color="0.85", zorder=0, label="transition lead")
plt.xticks(xv, LEADS[6:])
plt.ylabel("amplitude (mV)")
plt.title("Precordial transition: S dominates in V1-V2, R from V4 on; R equals S in V3")
plt.legend(loc="upper right")
plt.grid(True, axis="y", alpha=0.3)
plt.tight_layout()
plt.show()

# %% [markdown]
# ## 12-lead summaries
# The P, QRS and ST-T morphology of the whole delineation, in the terms of the ECG criteria. The figure shows
# the median beat of every lead with the windows that the morphology functions read (P wave, QRS, ST segment,
# T wave, from the points of the delineation) and, in each title, the ST shape of that lead: horizontal in
# the limb leads, upsloping in V2 to V5 (the normal rise of the ST segment into the T wave); none (-) in V1, where it
# is not classified.
#
# The QRS summary reports J waves in aVF (a notch) and V6 (a slur). They are not an early-repolarization pattern:
# that needs a Jp of at least 0.1 mV (Macfarlane et al., 2015), and these are 59 and 77 uV (the last figure).
# %%
mp = ecg_morphology_p_12lead(d, fs)
notched = [ld for ld, f in zip(mp["leads"], mp["P_notch"]) if f]
print(f"P: notched in [{' '.join(notched)}]; terminal P axis {mp['P_terminal_axis_deg']:.0f} deg; "
      f"low amplitude {mp['P_low_amplitude']}")
mq = ecg_morphology_qrs_12lead(d, fs)
mono = [ld for ld, f in zip(mq["leads"], mq["monophasic_R"]) if f]
jw = [ld for ld, k in zip(mq["leads"], mq["J_wave_kind"]) if k not in (None, "none")]
print(f"QRS: monophasic R in [{' '.join(mono)}]; J waves in [{' '.join(jw)}]; transition {mq['qrs_transition']}; "
      f"terminal QRS axis {mq['QRS_terminal_axis_deg']:.0f} deg")
mst = ecg_morphology_st_t_12lead(d, fs)
print("ST shape:", " ".join(f"{ld}:{sh or '-'}" for ld, sh in zip(mst["leads"], mst["ST_shape"])))

t = (np.arange(avg.shape[1]) - c) * 1000.0 / fs  # ms from the R peak
spans = (("P wave", "Pon", "Poff", "tab:green"), ("QRS", "QRSon", "QRSoff", "tab:blue"),
         ("ST segment", "QRSoff", "Ton", "gold"), ("T wave", "Ton", "Toff", "tab:red"))
t_view = (-250.0, 450.0)  # ms: from before the P onset to after the T offset
fig, axs = plt.subplots(3, 4, figsize=(13, 8), sharex=True)
for i, ax in enumerate(axs.ravel()):
    for label, a, b, col in spans:
        ax.axvspan((g[a] - c) * 1000.0 / fs, (g[b] - c) * 1000.0 / fs, color=col, alpha=0.18, lw=0, label=label)
    ax.plot(t, avg[i] / 1000.0, "k", lw=1, label="median beat")
    ax.set_title(f"{LEADS[i]}: ST {mst['ST_shape'][i] or '-'}", fontsize=10)
    ax.grid(True, alpha=0.3)
    ax.set_xlim(t_view)
for ax in axs[:, 0]:
    ax.set_ylabel("mV")
for ax in axs[-1]:
    ax.set_xlabel("ms from the R peak")
handles, labels = axs[0, 0].get_legend_handles_labels()
fig.legend(handles, labels, loc="lower center", ncol=5)
fig.suptitle("Median beat of every lead: the windows the morphology functions read, and the ST shape found")
fig.tight_layout(rect=(0, 0.05, 1, 1))
plt.show()

# %% [markdown]
# ## The candidates of the record
# The last figure shows the median beat of three leads (top, the zoomed span shaded) and zooms on the three small
# findings of the record (bottom): the end-QRS notch of aVF and the slur of V6
# (Jo and Jp of terminal_qrs_notch_slur, levels against the QRS onset) and the epsilon-wave candidate of lead II
# (epsilon_wave_detect). What to look for: the Jp of aVF and V6 are 59 and 77 uV, below the 0.1 mV of early
# repolarization; the notch of aVF sits on the ragged R wave of the smallest QRS of the record (133 uV), and the
# lead II bump is 20 uV, the size of the ripples of the median beat around it.
# %%
fig, axs = plt.subplots(2, 3, figsize=(14, 7.2))
for ax_beat, ax, name in zip(axs[0], axs[1], ("aVF", "V6", "II")):
    y = avg[LEADS.index(name)]
    k = np.arange(int(g["QRSon"]) - 10, int(g["Ton"]) + 10)
    ax_beat.plot(ms(k_beat), y[k_beat], "k", lw=1.2)
    ax_beat.axvspan(ms(k[0]), ms(k[-1]), color="0.5", alpha=0.18, lw=0)
    ax_beat.set_title(f"{name}: the median beat (shaded: the zoom)", fontsize=10)
    ax_beat.set_xlabel("ms from the R peak")
    ax_beat.grid(True, alpha=0.3)
    ax.plot(ms(k), y[k], "k", lw=1.2)
    ax.axvspan(ms(g["QRSon"]), ms(g["QRSoff"]), color="tab:blue", alpha=0.12, lw=0)
    jt = terminal_qrs_notch_slur(y, fs, g["QRSon"], g["QRSoff"])
    ep = epsilon_wave_detect(y, fs, g["QRSoff"], st_end=g["Ton"])
    if jt["kind"] in ("notch", "slur"):
        ax.plot(ms([jt["jo"], jt["jp"]]), y[[jt["jo"], jt["jp"]]], "rs", ms=6)
        what = f"end-QRS {jt['kind']}, Jp {jt['jp_uV']:.0f} uV (Jo, Jp: squares)"
    else:
        ax.plot(ms(ep["index"]), y[ep["index"]], "r^", ms=8)
        what = f"epsilon candidate, {ep['height_uV']:.0f} uV (triangle)"
    ax.set_title(f"{name}: {what}", fontsize=10)
    ax.set_xlabel("ms from the R peak")
    ax.grid(True, alpha=0.3)
for ax in axs[:, 0]:
    ax.set_ylabel("median beat (uV)")
fig.suptitle("Small candidates of a normal ECG: J waves below the 0.1 mV of early repolarization, and a 20 uV "
             "bump (blue: QRS)")
fig.tight_layout()
plt.show()

# %% [markdown]
# None of the three is a finding: the J waves are below 0.1 mV and the epsilon candidate is at the detection limit
# in a lead where an epsilon wave is not expected. The flags of the 12-lead summaries are measurements; their
# clinical reading (thresholds, lead groups, QRS duration) is the caller's.
