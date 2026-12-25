"""The diagnostic measurement set of a 12-lead ECG (ecg_features_12lead).

`ecg_features_12lead` delineates a 12-lead ECG with `ecg_delineate_12lead` (the default fusion of the
delineators), runs the 12-lead detectors (pacing, signal quality, atrial activity, beat classes,
rhythm, P, QRS and ST-T morphology) and measures a flat dict of named features on the average beat
of every lead: rate and rhythm, the global intervals and QTc, the frontal axes, the QRS waves, the P
wave, the ST segment, the T and U waves, the QRS loop of the vectorcardiogram, and the measurements
of the GE 12SL measurement matrix (ST at J + RR/16 and J + RR/8, the areas of the P, P', QRS and T
waves, the P' and T' components, the per-lead QRS duration, the level at P onset). The unit of every
feature is in its name (_ms, _uV, _uVms, _deg, _bpm, _pct, _s); a per-lead feature is named
"<name>[<lead>]".

What to look for: the global intervals of the sample record (a sinus rhythm, RR about 0.94 s), the
per-lead ST levels at the J point, J + RR/16 and J + RR/8 and the QRS and T areas; and the plot of
the average beat of V2 with the QRS onset (the reference level of the amplitudes), the J point and
the two ST measurement points.

Python counterpart of matlab/examples/ecg/example_ecg_features_12lead.m (sample record ecg_0006,
PTB-XL: 12 leads, 10 s, 500 Hz).

Reza Sameni, 2026
The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset.ecg.features import ecg_features_12lead

# %% [markdown]
# ## Data
# The PTB-XL sample record ecg_0006: 12 leads, 10 s at 500 Hz; its integer samples are 1000 per mV,
# that is, microvolts, the unit `ecg_features_12lead` takes.
# %%
leads = ["I", "II", "III", "aVR", "aVL", "aVF", "V1", "V2", "V3", "V4", "V5", "V6"]
rec = load_sample("ecg_0006")
ecg, fs = rec["data"], rec["fs"]                # uV (1000 per mV), 500 Hz

# %% [markdown]
# ## The measurement set
# The default call delineates the record and runs every detector; `return_info=True` also returns the
# delineation and the detector outputs.
# %%
f, info = ecg_features_12lead(ecg, fs, leads, return_info=True)
print(f"{len(f)} features")
for k in ("ventricular_rate_bpm", "RR_mean_ms", "PR_interval_ms", "P_dur_ms", "QRS_dur_ms", "QT_interval_ms",
          "QTc_bazett_ms", "P_axis_deg", "QRS_axis_deg", "T_axis_deg"):
    print(f"{k:22s} {f[k]:8.1f}")
print("rhythm:", f["rhythm"], "| P waves:", f["P_waves"])

# %% [markdown]
# ## The 12SL measurement-matrix keys of every lead
# ST at the J point, J + RR/16 and J + RR/8 (uV, against the level at QRS onset), the lead's QRS
# duration (ms), and the QRS and T areas (uV x ms). NaN is a value not measured: a wave not delineated
# in that lead.
# %%
print(f"{'lead':5s} {'STJ':>7s} {'ST_RR16':>8s} {'ST_RR8':>7s} {'QRS_ms':>7s} {'QRS_area':>9s} {'T_area':>8s}")
for ld in leads:
    print(f"{ld:5s} {f[f'STJ_uV[{ld}]']:7.1f} {f[f'ST_RR16_uV[{ld}]']:8.1f} {f[f'ST_RR8_uV[{ld}]']:7.1f} "
          f"{f[f'QRS_lead_dur_ms[{ld}]']:7.1f} {f[f'QRS_area_uVms[{ld}]']:9.0f} {f[f'T_area_uVms[{ld}]']:8.0f}")

# %% [markdown]
# ## The ST measurement points on the average beat of V2
# The amplitudes and ST levels are read against the level of the lead at its QRS onset; the ST levels
# at the J point (QRS end) and RR/16 and RR/8 after it, RR being the mean RR interval.
#
# What to look for in the figure: (left) the whole average beat of V2, with the window of the zoom shaded;
# (right) the zoom from 350 to 800 ms, with the QRS-onset level (dashed), the J point and the three ST
# measurement points, each with its level against the QRS-onset level (STJ_uV, ST_RR16_uV, ST_RR8_uV). In
# V2 the ST segment rises from the J point into the T wave: an upsloping ST, so the three levels differ.
# %%
d = info["delineation"]
k = list(d["leads"]).index("V2")
x = np.asarray(d["avg_beat"][k], dtype=float)  # uV
p = d["named_points"]["leads"][k]
t = np.arange(x.size) / fs * 1000.0             # ms
q_on, j = p["qrs_onset"], p["qrs_offset"]       # samples of the average beat (0-based)
rr = f["RR_mean_ms"]
zoom = (350.0, 800.0)  # ms: QRS onset to the T peak
st_pts = (("STJ_uV", 0.0, "tab:red"), ("ST_RR16_uV", 1 / 16, "tab:orange"), ("ST_RR8_uV", 1 / 8, "tab:green"))
fig, ax = plt.subplots(1, 2, figsize=(14, 4.5), gridspec_kw={"width_ratios": [1, 1.3]})
ax[0].plot(t, x, "k", lw=1)
ax[0].axvspan(*zoom, color="tab:blue", alpha=0.1, lw=0)
ax[0].set_title("Average beat of V2 (shaded: the zoom)")
ax[1].plot(t, x, "k", lw=1.2, label="average beat, V2")
ax[1].axhline(x[q_on], color="gray", ls="--", label=f"QRS-onset level ({x[q_on]:.0f} uV)")
for s_, name in ((q_on, "QRS onset"), (j, "J point")):
    ax[1].axvline(s_ / fs * 1000.0, color="k", ls=":", lw=1)
    ax[1].text(s_ / fs * 1000.0 + 4, 0.04, name, rotation=90, va="bottom", fontsize=8,
               transform=ax[1].get_xaxis_transform())
for name, frac, c in st_pts:
    tm = j / fs * 1000.0 + rr * frac  # ms
    lev = f[f"{name}[V2]"]  # uV against the QRS-onset level
    ax[1].vlines(tm, x[q_on], x[q_on] + lev, color=c, lw=2)
    ax[1].plot(tm, x[q_on] + lev, "o", color=c, ms=7, label=f"{name}: {lev:.0f} uV")
ax[1].set_xlim(*zoom)
ylo, yhi = np.min(x[(t >= zoom[0]) & (t <= zoom[1]) & (t > j / fs * 1000)]), np.max(x[(t >= zoom[0]) & (t <= zoom[1])])
ax[1].set_ylim(min(ylo, x[q_on]) - 60, yhi + 60)
ax[1].set_title(f"ST levels against the QRS-onset level: {f['STJ_uV[V2]']:.0f} uV at J, "
                f"{f['ST_RR8_uV[V2]']:.0f} uV at J + RR/8")
ax[1].legend(fontsize=8, loc="upper left", bbox_to_anchor=(1.01, 1.0))
for a in ax:
    a.set_xlabel("time in the average beat (ms)")
    a.set_ylabel("amplitude (uV)")
    a.grid(True, alpha=0.3)
fig.suptitle("ecg_0006, lead V2: an upsloping ST segment, measured at J, J + RR/16 and J + RR/8")
plt.tight_layout()
plt.show()

# %% [markdown]
# Caption: the vertical bars are the ST levels of V2 (the per-lead keys of the table above); the QRS (its
# deep S wave) is cut off by the zoom, whose amplitude axis starts just below the ST segment.
