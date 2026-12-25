"""Multi-lead ECG strip viewers: the multichannel strip, the standard 12-lead grid, the waterfall overview and a panel plot.

OSET provides two viewers of multilead ECGs in the format of clinical ECG printouts:

* `ecg_strip_viewer_multichannel`: all leads stacked, over a short and a long time window;
* `ecg_strip_viewer_standard_grid`: a page on the standard ECG paper grid (major ticks of 0.2 s and
  0.5 mV): short strips of all leads, a long strip of a reference lead with its R-peaks, and a 1 mV /
  0.2 s calibration pulse (the MATLAB version also prints the page to a PDF file).

A third viewer, `ecg_strip_viewer_waterfall`, is a quality-check page for a preprocessing chain:
it removes the baseline wander and the mains interference, optionally denoises the leads, finds
the lead with the best beat signal-to-noise ratio and shows its average beat and all its beats as
a 3-D waterfall.

What to look for: the leads in the layout clinicians are used to; the calibration pulse gives the
amplitude and time scales; in the waterfall, beats that differ from their neighbours (ectopic
beats, artefacts, missed or false R-peaks).

sample record ecg_0008 (PTB Diagnostic ECG Database). Python twin of matlab/examples/ecg/example_multi_lead_ecg_viewers.m
(the standard grid page is not saved to PDF here: pdf_path=None).
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

from oset.ecg.peak_detection import peak_det_likelihood
from oset.generic.filters import lp_filter_zero_phase
from oset.generic.quantization import mround
from oset.plot import (
    ecg_strip_viewer_multichannel,
    ecg_strip_viewer_standard_grid,
    ecg_strip_viewer_waterfall,
    plot_multichannel_data,
)

# %% [markdown]
# ## Data
# A PTB record (12 leads + Frank leads, 1 kHz), converted to mV with the ADC gains, 25 s, bandpass
# filtered between 0.25 and 80 Hz.
# %%
rec = load_sample("ecg_0008")
fs = rec["fs"]
data = (rec["data"] - rec["adc_zero"].T) / rec["adc_gain"].T  # in mV
ch_names = rec["channel_names"]
data = data[:, :int(mround(25.0 * fs))]
data = data - lp_filter_zero_phase(data, 0.25 / fs)
data = lp_filter_zero_phase(data, 80.0 / fs)

# %% [markdown]
# ## The viewers
# %%
ref_ch = 0
t1_small, t2_small, t1_long, t2_long = 0.0, 2.5, 0.0, 12.0
ecg_strip_viewer_multichannel(data[:12], fs, ch_names, ref_ch, t1_small, t2_small, t1_long, t2_long, "Sample Record")
ecg_strip_viewer_standard_grid(data[:12, :int(mround(t2_long * fs))], fs, ch_names, ref_ch, t1_small, t2_small,
                               "Sample Record", pdf_path=None)

# %% [markdown]
# ## Preprocessing overview and beat waterfall of lead I
# `ecg_strip_viewer_waterfall` runs a preprocessing chain and summarizes it on one page. With the
# default options the chain is: the baseline wander is estimated by moving medians and a moving
# average (windows of about 0.2 to 0.35 s, shorter than a beat, so that the median skips the QRS
# complexes), the mains interference is removed by a zero-phase IIR notch at f_mains, and no
# further denoising is applied. The R-peaks of the result are detected, the beats are stacked
# around their R-peaks, and the beat signal-to-noise ratio (SNR) of each lead compares the
# energy of its average beat with the energy of the beat-to-beat differences.
#
# The page shows, from top to bottom: the raw lead with its estimated baseline (the baseline
# should follow the slow drifts but not the waves), the preprocessed lead with its R-peaks, the
# heart rate, and at the bottom the average beats over all beats (left) and the beat waterfall
# (right). On this record, at about 57 beats per minute, the default windows (kept from the
# original function) are short enough for the baseline to rise a little under the T waves; try
# longer windows (the options w1 to w4, in seconds). The PTB records were made in Germany,
# where the mains frequency is 50 Hz.
#
# The R-peaks are detected by `peak_det_likelihood` on the preprocessed lead. On lead I of this
# record, whose T waves are nearly as large as its QRS complexes, its default parameters take two
# T waves for R-peaks (about 265 ms after the preceding R-peak), and these two "beats" corrupt the
# robust median beat and the waterfall. Its `min_peak_distance` (the half width, in s, of the window
# over which a candidate must be the maximum of the QRS envelope; default 0.2 s) is therefore set to
# 0.3 s: a T wave 0.2 to 0.3 s after its R-peak can no longer be a candidate, while beats down to 0.3 s
# apart (heart rates up to 200 beats per minute, far above the 57 beats per minute of this record) are
# still detected. The printed counts compare the default with this setting on the same preprocessed
# lead.
# %%
f_mains = 50.0  # Hz
wf_params = {"peak_det_params": {"min_peak_distance": 0.3}}  # s: no T wave taken for an R-peak (see the text)
x_denoised, baseline_reference, x_mains_cancelled, results_I = ecg_strip_viewer_waterfall(data[0], fs, f_mains,
                                                                                          "Sample Record", wf_params)
n_default = len(peak_det_likelihood(results_I["x_denoised"][0], fs)[1])
print(f"R-peaks of lead I: {n_default} with the default min_peak_distance (0.2 s), "
      f"{len(results_I['peak_indexes'])} with 0.3 s")

# %% [markdown]
# The same viewer on leads I and II, with options: lead III is built as II - I (the polarity of
# lead I is checked against lead II first), the leads are denoised by wavelet shrinkage, and the
# beats are averaged in the cardiac phase domain (each beat stretched to one cycle, -pi to pi, so
# beats of different lengths line up). The title gives the lead of highest SNR and the next line
# the SNR of every lead. Try other options: 'TIKHONOV' or 'GP_FILTER' denoising, or the source
# separation option apply_source_separation. The Kalman notches ('KFNOTCH', 'KFNOTCH2') track
# slow changes of the amplitude and phase of the mains interference. By default they use the
# tuning of notch_filter_kalman and notch_filter_kalman_adaptive; the original 2006 tuning
# (kf_tuning = 'legacy-2006') makes a much wider notch that also removes part of the ECG (compare
# the R-peaks and the SNRs); the variances kf_q and kf_r set the notch width directly.
# %%
params = {"build_lead_III": 1, "correct_lead_I_polarity": 1, "denoising_method": "WAVELET",
          "beat_avg_method": "PHASE"}
x_denoised_2, _, _, results = ecg_strip_viewer_waterfall(data[:2], fs, f_mains, "Sample Record, leads I and II",
                                                         params)
snr_leads = results["snr"]  # beat SNR of leads I, II and III (dB)

# %% [markdown]
# ## Panel plot of all channels
# %%
plot_multichannel_data(data, 4, "b", fs, "Sample Record")
plt.show()
