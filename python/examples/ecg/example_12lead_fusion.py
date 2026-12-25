"""12-lead delineation by stages: the per-beat median and the Bayesian fusion of delineators, and its calibration.

`ecg_delineate_12lead` delineates a 12-lead ECG from the raw signal. Its last stages are shown here one by one:

1. the median beat of the dominant beats is delineated (`ecg_delineate_avg_beat`), then every dominant beat is
   delineated on its own with the points of the median beat as the starting point, and each point takes the
   median over the beats (`ecg_delineate_per_beat_median`): OSET's own points;
2. by default, the global P onset and end, QRS onset and end and T end are then replaced by the Bayesian fusion
   (`ecg_delineate_fusion_bayes`) of OSET's delineator, the wavedet port (from ecg-kit) and a third configuration
   per wave: each method is corrected for its bias and weighted by the inverse of its error covariance, as learned
   against a reference (GE's 12SL program on 400 PTB-XL records, the default, or the cardiologists of LUDB);
3. such a calibration is fitted from training errors by `ecg_delineate_fusion_bayes_fit`: the robust bias and SD of
   each method, their error covariance and the minimum-variance weights (the best linear unbiased estimator).

Data: sample record ecg_0006, a PTB-XL 12-lead ECG (10 s, 500 Hz), in uV.

What to look for: the intervals of OSET's own points and of the fused points, a few ms apart; the weights of the
methods; the fused value of a toy estimate (every method at -40 ms), shifted by the methods' biases; the weights of a
fitted calibration, which favor the less noisy method. What to try: `bayes_reference="cardiologists"`; a third,
noisier method in the calibration; a larger common error of the methods (their errors are then correlated and the
fused SD improves less).

The simulated training errors are uniform draws after rng(0), the same in MATLAB and Python. The method names of the
fusion are field names in MATLAB, where "third:C_pon_none" becomes third_C_pon_none.

Python twin of matlab/examples/ecg/example_12lead_fusion.m.
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset._compat import rand
from oset.ecg.delineation import (
    ecg_delineate_12lead,
    ecg_delineate_avg_beat,
    ecg_delineate_fusion_bayes,
    ecg_delineate_fusion_bayes_fit,
    ecg_delineate_per_beat_median,
)
from oset.generic.random import rng

# %% [markdown]
# ## The full chain: own points and fused points
# The default chain (fusion against the 12SL reference). `own_points` are OSET's points (the per-beat median),
# `global_points` the points after the fusion; the intervals are in ms. The figure shows the median beat of lead II
# with both sets of points: the fusion moves each point by a few ms at most (here the P onset by 6 ms, the QRS points
# hardly), towards the conventions of the 12SL reference.
# %%
rec = load_sample("ecg_0006")
fs = rec["fs"]
ecg = 1000 * (rec["data"] - rec["adc_zero"].T) / rec["adc_gain"].T  # uV
leads = rec["channel_names"]
out = ecg_delineate_12lead(ecg, fs, leads)
to_ms = 1000.0 / fs
print(f"method {out['info']['method']}, {out['r_peaks'].size} beats, {int(out['dominant'].sum())} dominant")
for name in ("own_points", "global_points"):
    g = out[name]
    print(f"{name:14s} PR {(g['QRSon'] - g['Pon']) * to_ms:5.0f}  P {(g['Poff'] - g['Pon']) * to_ms:4.0f}  "
          f"QRS {(g['QRSoff'] - g['QRSon']) * to_ms:4.0f}  QT {(g['Toff'] - g['QRSon']) * to_ms:4.0f} ms")
for point, w in out["info"]["fusion"]["weights"].items():
    print(f"weights {point:10s}", ", ".join(f"{m} {v:.2f}" for m, v in w.items()))
avg, center = out["avg_beat"], out["avg_center"]
tb = (np.arange(avg.shape[1]) - center) * to_ms  # ms from the R peak
plt.figure(figsize=(14, 4))
plt.plot(tb, avg[leads.index("II")], "k", lw=1, label="lead II, median beat")
for k, col in (("Pon", "g"), ("Poff", "g"), ("QRSon", "b"), ("QRSoff", "b"), ("Toff", "r")):
    plt.axvline((out["own_points"][k] - center) * to_ms, color=col, ls="--", lw=1)
    plt.axvline((out["global_points"][k] - center) * to_ms, color=col, lw=1.5)
plt.plot([], [], "k--", lw=1, label="OSET's points (own_points)")  # legend entries of the line styles
plt.plot([], [], "k-", lw=1.5, label="fused points (global_points)")
plt.xlim(-300, 500)
plt.xlabel("ms from the R peak")
plt.ylabel("lead II (uV)")
plt.legend(loc="upper left", bbox_to_anchor=(1.01, 1))
plt.title("Bayesian fusion: OSET's points (dashed) and the fused points (solid); P green, QRS blue, T red")
plt.tight_layout()

# %% [markdown]
# ## The weights of the fusion
# The fusion combines, per point, three delineators: OSET's own (the per-beat median), the wavedet port and a third
# configuration of OSET's delineator chosen per wave in the 12SL calibration (its name follows "third"). Their
# weights are those printed above. What to look for: the weights differ from point to point, following each
# method's error covariance in the calibration; a weight can be near zero when a method adds nothing to the others
# (the third method of the P wave), and no single method dominates every point.
# %%
fw = out["info"]["fusion"]["weights"]
point_names = list(fw)
methods_short = ("ours", "wavedet", "third")
wmat = np.array([[next(v for m, v in fw[k].items() if m.startswith(ms)) for ms in methods_short]
                 for k in point_names])
plt.figure(figsize=(9, 4))
xk = np.arange(len(point_names))
for j, ms in enumerate(methods_short):
    plt.bar(xk + (j - 1) * 0.27, wmat[:, j], 0.27, color=f"C{j}", label=ms)
plt.xticks(xk, point_names)
plt.xlabel("fiducial point")
plt.ylabel("fusion weight (dimensionless)")
plt.legend(loc="upper left", bbox_to_anchor=(1.01, 1))
plt.title("The weights of the 12SL calibration: a different mix for every point")
plt.grid(True, axis="y", alpha=0.4)
plt.tight_layout()

# %% [markdown]
# Caption: the weights of each point sum to one; they are fixed by the calibration, not computed from this record.
#
# ## The per-beat median, on its own
# From the chain's average beat and dominant beats (R peaks plus their alignment lags), with the eight independent
# leads (I, II, V1-V6) and the median RR interval as the limit of the T search: the points of the average beat and
# the medians of the points of every beat, in ms from the R peak.
# %%
pos = (out["r_peaks"] + out["beat_lags"])[out["dominant"]]
sv = [leads.index(name) for name in ("I", "II", "V1", "V2", "V3", "V4", "V5", "V6")]
rr, nxt = out["info"]["rr_ms"], out["info"]["rr_next_ms"]
dl = ecg_delineate_avg_beat(avg, fs, center, rr, None, sv, nxt)
pb = ecg_delineate_per_beat_median(avg, fs, center, ecg=out["ecg_filtered"], positions=pos, rr_ms=rr, sv_leads=sv,
                                   next_ms=nxt, avg_delineation=dl)
print(f"{'point':11s} {'average beat':>13s} {'per-beat median':>16s}   (ms from the R peak; {pb['n_beats']} beats)")
for k in ("p_onset", "p_offset", "qrs_onset", "qrs_offset", "t_offset"):
    print(f"{k:11s} {(dl['global'][k] - center) * to_ms:13.0f} {(pb['global'][k] - center) * to_ms:16.0f}")

# %% [markdown]
# ## The fusion of given estimates
# The fusion takes each method's estimate of a point (ms from the R peak). With OSET's delineator and wavedet both
# at -40 ms for the QRS onset, the fused value is -40 ms minus the weighted biases of the two methods (their
# errors against 12SL).
# %%
est = {"ours": {"qrs_onset": -40.0}, "wavedet": {"qrs_onset": -40.0}}
fused, w = ecg_delineate_fusion_bayes(est)
print(f"fused QRS onset: {fused['qrs_onset']:.1f} ms; weights",
      ", ".join(f"{m} {v:.2f}" for m, v in w["qrs_onset"].items()))

# %% [markdown]
# ## Fitting a calibration
# Two simulated methods over 300 training records (errors in ms against a reference): a shared error common to both
# (uniform, +/-6 ms, as when both methods are misled by the same noisy beat) plus a bias and an own error; method b
# has the larger bias (-5 ms against +2 ms) and own error (+/-12 ms against +/-4 ms). The fit returns the robust bias
# and SD of each method, the covariance mode (enough records for the full covariance) and the minimum-variance
# weights. The figure shows the training errors of both methods, record by record: they are correlated (the common
# error spreads them along the diagonal) and b is more scattered, so the fit gives most of the weight to a. The
# second figure shows why the fusion helps: the histograms of the bias-corrected errors of a, of b and of their
# weighted sum (the fused estimate); the fused errors are the narrowest, a little narrower than those of a.
# %%
rng(0)  # MATLAB's default random state: the same draws in MATLAB and Python
n_records = 300
common = 12 * (rand(1, n_records).ravel() - 0.5)  # ms, +/-6
errors = {"a": 2 + common + 8 * (rand(1, n_records).ravel() - 0.5),  # ms: bias 2, own error +/-4
          "b": -5 + common + 24 * (rand(1, n_records).ravel() - 0.5)}  # ms: bias -5, own error +/-12
cal = ecg_delineate_fusion_bayes_fit(errors, ["a", "b"])
print("mode:", cal["mode"])
for m in ("a", "b"):
    print(f"method {m}: bias {cal['bias_ms'][m]:.3f} ms, SD {cal['sd_ms'][m]:.3f} ms, weight {cal['weights'][m]:.3f}")
print(f"fused SD: {cal['fused_sd_ms']:.3f} ms")
plt.figure(figsize=(6, 5))
plt.plot(errors["a"], errors["b"], ".", alpha=0.5, label="training records")
plt.plot(cal["bias_ms"]["a"], cal["bias_ms"]["b"], "rx", ms=12, mew=2, label="robust biases")
plt.xlabel("error of method a (ms)")
plt.ylabel("error of method b (ms)")
plt.axis("equal")
plt.legend(loc="lower right")
plt.title(f"Correlated training errors; weights a {cal['weights']['a']:.2f}, b {cal['weights']['b']:.2f}")
plt.tight_layout()

centered = {m: errors[m] - cal["bias_ms"][m] for m in ("a", "b")}  # ms: the bias-corrected errors
centered["fused"] = cal["weights"]["a"] * centered["a"] + cal["weights"]["b"] * centered["b"]
bins = np.arange(-25, 26, 2.0)  # ms
fig, ax = plt.subplots(1, 3, figsize=(14, 3.8), sharex=True, sharey=True)
for a, (m, col) in zip(ax, (("a", "C0"), ("b", "C1"), ("fused", "k"))):
    a.hist(centered[m], bins=bins, color=col, alpha=0.7)
    a.set_title(f"{m}: SD {np.std(centered[m]):.2f} ms")
    a.set_xlabel("bias-corrected error (ms)")
    a.grid(True, alpha=0.3)
ax[0].set_ylabel("training records")
fig.suptitle("The fused estimate has the narrowest errors (minimum-variance weights)")
fig.tight_layout()
plt.show()
