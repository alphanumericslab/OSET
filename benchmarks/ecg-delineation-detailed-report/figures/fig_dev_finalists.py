"""Fig. of the development-study finalists, redrawn from Table 18b of the development report (validation halves and
the 500-record PTB-XL validation set); method names as in the tech report's naming table."""
import math, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
OUT = sys.argv[1]
FLOOR_500HZ_POINT_MS = 0.82     # ms, Ts/sqrt(6) at 500 Hz
FLOOR_250HZ_POINT_MS = 1.63     # ms, Ts/sqrt(6) at 250 Hz
FLOOR_500HZ_INTERVAL_MS = 1.15  # ms, Ts/sqrt(3) at 500 Hz
QTDB_Q2C_RMS_T_END_MS = 40.0    # ms, second annotator vs first, RMS (development report, Section 4.18)
names = ["OSET per-beat median", "OSET wavedet", "hybrid (development only)", "OSET fusion (12SL)",
         "OSET fusion (human annotations)"]
colors = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd"]
def rms(m, s): return math.sqrt(m * m + s * s)
panels = [
    ("LUDB, lead by lead (validation half)", ["P on", "P end", "QRS on", "QRS end", "T end"],
     [[16.5, 16.4, 12.7, 11.9, 24.5], [28.7, 18.9, 13.0, 14.9, 27.4], [16.5, 16.4, 12.7, 11.9, 24.5],
      [16.5, 16.4, 12.7, 11.8, 24.4], [16.5, 16.4, 12.7, 11.9, 24.5]], FLOOR_500HZ_POINT_MS),
    ("LUDB, across leads (validation half)", ["QRS on", "QRS end", "T end"],
     [[15.3, 16.7, 27.2], [12.1, 13.9, 30.1], [15.3, 15.0, 27.2], [18.6, 15.5, 25.4], [11.0, 10.9, 24.8]],
     FLOOR_500HZ_POINT_MS),
    ("QTDB (validation half)", ["P on", "QRS on", "QRS end", "T end"],
     [[17.4, 10.7, 14.7, 34.5], [38.0, 15.6, 15.1, 38.6], [17.4, 10.7, 14.0, 33.2], [20.1, 13.5, 15.1, 32.3],
      [18.7, 12.2, 17.2, 34.4]], FLOOR_250HZ_POINT_MS),
    ("against 12SL, PTB-XL (500-record validation set)", ["PR", "P dur", "QRS dur", "QT"],
     [[rms(1.7, 13.8), rms(-1.1, 19.2), rms(0.8, 7.6), rms(3.0, 17.3)],
      [rms(2.6, 14.4), rms(7.4, 19.7), rms(16.5, 9.2), rms(13.6, 21.1)],
      [rms(1.7, 13.8), rms(-1.1, 19.2), rms(4.8, 7.3), rms(4.9, 17.6)],
      [rms(0.1, 13.3), rms(0.5, 18.8), rms(0.0, 7.1), rms(2.4, 14.7)],
      [rms(1.9, 13.8), rms(22.0, 19.2), rms(22.6, 8.8), rms(20.6, 18.8)]], FLOOR_500HZ_INTERVAL_MS),
]
fig, axes = plt.subplots(1, 4, figsize=(16, 4.2), gridspec_kw={"width_ratios": [5, 3, 4, 4]})
w = 0.16
for ax, (title, labels, vals, floor) in zip(axes, panels):
    for k, (nm, c) in enumerate(zip(names, colors)):
        ax.bar([i + (k - 2) * w for i in range(len(labels))], vals[k], w, color=c, label=nm)
    ax.axhline(floor, ls=":", c="k", lw=0.8)
    ax.set_xticks(range(len(labels))); ax.set_xticklabels(labels, fontsize=9)
    ax.set_title(title, fontsize=10)
    if title.startswith("QTDB"):
        ax.plot([3 - 2.5 * w, 3 + 2.5 * w], [QTDB_Q2C_RMS_T_END_MS] * 2, c="k", lw=2)
axes[0].set_ylabel("RMS error (ms)")
h, l = axes[0].get_legend_handles_labels()
h += [plt.Line2D([], [], ls=":", c="k"), plt.Line2D([], [], c="k", lw=2)]
l += ["sampling floor", "second annotator (QTDB T end)"]
fig.legend(h, l, loc="lower center", ncol=7, fontsize=8.5, frameon=False)
fig.tight_layout(rect=(0, 0.08, 1, 1))
fig.savefig(OUT, dpi=130)
