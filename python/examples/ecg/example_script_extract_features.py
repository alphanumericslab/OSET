"""Feature extraction from ECG records: extract_ecg_features runs the lead-wise and multi-lead
feature extraction on an ECG record, or on every record of a folder (WFDB records or OSET MAT-file
records; here the PTB-XL sample record datasets/sample-data/ecg_0006.mat), and saves the features as
CSV files (in a temporary folder).

`extract_ecg_features` computes a large set of ECG features for an ECG record, or for every record of
a folder, and writes them to CSV files:

* lead-wise features: heart rate variability and fragmentation, beat SNR, the mean beat in the
  phase domain, the time intervals (QRS, QT, PR, ...), wave amplitudes and areas,
  amplitude-to-interval ratios, Hjorth parameters and singular values of the beats;
* multilead features: the electrical axes of the QRS complex, P and T waves.

Internally, each record is preprocessed, the R-peaks of every lead are detected (`peak_det_likelihood`;
`peak_det_likelihood_long_recs` in 10-s segments for records longer than 10 s) and its beats are delineated
(`ecg_delineate_lsim`). The records may be WFDB records (read with
WFDB-x) or records in the OSET MAT-file format of the sample records (`data`, `fs`, `channel_names`,
`units`, and `adc_gain`/`adc_zero` for integer samples; the leads are converted to microvolts). This
example runs it on the PTB-XL sample record `ecg_0006` (12 leads, 10 s at 500 Hz) and reads the features
back. The record holds int16 ADC samples with adc_gain = 1000 per mV and adc_zero = 0 (its description): one
sample unit is 1 uV, and the amplitude features are in uV.

What to look for: the number of features per lead and the QRS axis; a table of a few named features of three
leads; the heart rate of every lead, which shows that the R-peaks of the low-amplitude leads III and aVF are
not reliable (their HRV features are then wrong); and the mean beat of lead I with the QRS and T bounds that
the interval features measure.

Reference (the record): P. Wagner et al., "PTB-XL, a large publicly available electrocardiography dataset,"
Sci. Data, 7:154, 2020, doi:10.1038/s41597-020-0495-6.

Python counterpart of matlab/examples/ecg/example_script_extract_features.m.
"""
import csv
import sys
import tempfile
import warnings
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import data_path

from oset.ecg.features import extract_ecg_features

# The LSIM training (em_lsim) divides by the filtered probabilities of the states, some of which are
# zero on some beats (0/0); numpy's RuntimeWarnings of these divisions are not shown here.
warnings.filterwarnings("ignore", "invalid value encountered in divide", RuntimeWarning,
                        r"oset\.generic\.machine_learning\.em_lsim")

# %% [markdown]
# ## Feature extraction
# %%
input_path = str(data_path("ecg_0006.mat"))  # one record file
output_path = Path(tempfile.gettempdir()) / "oset_features" / "ecg_0006"

print("Run the feature extraction script.")
extract_ecg_features(input_path, str(output_path))
print("Running script finished successfully.")


# %% [markdown]
# ## Reading the features back
# Each CSV file has a row of feature names, a row of descriptions, a row of units, then one row per lead
# (lead-wise) or one row of values (multilead), the first column holding the row label.
# %%
def read_csv(path):
    with open(path) as f:
        rows = list(csv.reader(f))
    names, units = rows[0][1:], rows[2][1:]
    labels = [r[0] for r in rows[3:]]
    values = np.array([[float(v) for v in r[1:]] for r in rows[3:]])
    return names, units, labels, values


names, units, leads, leadwise = read_csv(output_path / "leadwise_features" / "ecg_0006_features_leadwise.csv")
m_names, _, _, multileads = read_csv(output_path / "multileads_features" / "ecg_0006_features_multileads.csv")
print(f"{leadwise.shape[1]} lead-wise features of {leadwise.shape[0]} leads; R-axis (mean amplitudes, "
      f"formula 1): {multileads[0, m_names.index('Raxis_mean.Form_1')]:g} degrees")

# %% [markdown]
# ## A few named features of three leads
# Leads I and V5 (large R waves) and lead III (small QRS complexes in this record): the median heart rate,
# the RMSSD of the RR intervals, the median beat SNR, the mean QRS duration and QT interval, Fridericia's QTc,
# and the mean R and T amplitudes (uV). The rhythm is the same in all leads, but each lead has its own
# R-peaks: lead III finds two extra beats, so its heart rate and RMSSD differ from those of leads I and V5.
# %%
table_feats = ["n_beats", "hr_median", "rmssd", "snr_median", "mean_qrs_complex_interval", "mean_qt_interval",
               "qtc_f", "mean_qrs_amp", "mean_t_amp"]
table_leads = ["I", "III", "V5"]
print(f"{'feature':28s} {'unit':7s}" + "".join(f"{ld:>10s}" for ld in table_leads))
for f in table_feats:
    k = names.index(f)
    print(f"{f:28s} {units[k]:7s}" + "".join(f"{leadwise[leads.index(ld), k]:10.1f}" for ld in table_leads))

# %% [markdown]
# What to look for in the figure: the number of beats and the median heart rate found in each lead. A
# 10-s record at about 64 bpm holds 11 beats; leads III and aVF, whose QRS complexes are small, count 13
# and give a higher heart rate. When features are compared across leads or records, the beat count (n_beats)
# is a quick check of the R-peaks.
# %%
k_n, k_hr = names.index("n_beats"), names.index("hr_median")
fig, ax = plt.subplots(1, 2, figsize=(14, 4))
ax[0].bar(range(len(leads)), leadwise[:, k_n], color="tab:blue", edgecolor="k")
ax[0].set_ylabel("number of beats")
ax[0].set_title("n_beats: 11 beats in most leads, 13 in III and aVF")
ax[1].bar(range(len(leads)), leadwise[:, k_hr], color="tab:orange", edgecolor="k")
ax[1].set_ylabel("median heart rate (bpm)")
ax[1].set_title("hr_median: about 64 bpm, except III and aVF")
for a in ax:
    a.set_xticks(range(len(leads)), leads)
    a.set_xlabel("lead")
    a.grid(True, axis="y", alpha=0.3)
fig.suptitle("Lead-wise R-peaks: the low-amplitude leads III and aVF have extra beats")
plt.tight_layout()

# %% [markdown]
# Caption: the HRV and fragmentation features of leads III and aVF (and of II and aVR, whose 11 beats include
# a misplaced one: RMSSD about 100 ms against 20 ms) are not those of the rhythm; use the leads with large
# QRS complexes, or multilead R-peaks, for the HRV.
#
# ## The mean beat of lead I and its QRS and T bounds
# The mean beat (mean_ecg_beat_sample_1 to _100) is averaged in the cardiac phase domain: 100 bins of one RR
# interval, from -pi to pi with the R peak at phase 0 (bin 51 in MATLAB, 50 in Python). With the median RR
# interval (60000 / hr_median ms) a bin is about 9.4 ms, and the interval features place the waves around the
# R peak: QRS onset at R - mean_qr_peaks_interval, QRS offset at R + mean_rs_peaks_interval, T offset at QRS
# onset + mean_qt_interval and P onset at QRS onset - mean_pr_interval.
#
# What to look for in the figure: the bounds fall at the start and end of the QRS complex and at the end of the
# T wave of the mean beat (the delineation is done beat by beat on the signal, not on this average).
# %%
ld = leads.index("I")
beat_cols = [k for k, n in enumerate(names) if n.startswith("mean_ecg_beat_sample_")]
beat = leadwise[ld, beat_cols]  # uV
n_bins = len(beat_cols)
rr_ms = 60000.0 / leadwise[ld, k_hr]  # ms: median RR interval
t_beat = (np.arange(n_bins) - n_bins // 2) * rr_ms / n_bins  # ms from the R peak
f = {n: leadwise[ld, names.index(n)] for n in ("mean_qr_peaks_interval", "mean_rs_peaks_interval",
                                               "mean_qt_interval", "mean_pr_interval")}
qrs_on = -f["mean_qr_peaks_interval"]  # ms from the R peak
bounds = {"P onset": qrs_on - f["mean_pr_interval"], "QRS onset": qrs_on,
          "QRS offset": f["mean_rs_peaks_interval"], "T offset": qrs_on + f["mean_qt_interval"]}
print(f"lead I: median RR {rr_ms:.0f} ms, {rr_ms / n_bins:.1f} ms per bin; bounds (ms from R): "
      + ", ".join(f"{k} {v:.0f}" for k, v in bounds.items()))
plt.figure(figsize=(14, 4.5))
plt.plot(t_beat, beat, "k", lw=1.5, label="mean beat of lead I (phase domain)")
colors = {"P onset": "tab:green", "QRS onset": "tab:red", "QRS offset": "tab:red", "T offset": "tab:blue"}
for k, v in bounds.items():
    plt.axvline(v, color=colors[k], ls="--", lw=2, label=f"{k} ({v:.0f} ms)")
plt.axvspan(bounds["QRS onset"], bounds["QRS offset"], color="tab:red", alpha=0.08, lw=0)
plt.axvspan(bounds["QRS onset"], bounds["T offset"], color="tab:blue", alpha=0.05, lw=0)
plt.xlabel("time from the R peak (ms; phase bins times the median RR interval)")
plt.ylabel("amplitude (uV)")
plt.title(f"Mean beat of lead I with the mean QRS ({bounds['QRS offset'] - bounds['QRS onset']:.0f} ms) "
          f"and QT ({f['mean_qt_interval']:.0f} ms) bounds of the interval features")
plt.grid(True, alpha=0.3)
plt.legend(fontsize=8, loc="upper left", bbox_to_anchor=(1.01, 1.0))
plt.tight_layout()
plt.show()

# %% [markdown]
# Caption: the QRS span (red) and the QT span (light blue) on the phase-domain mean beat; the QRS duration
# here, QRSon-R plus R-QRSoff, is close to mean_qrs_complex_interval (both are means over the beats).
