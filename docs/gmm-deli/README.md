# GMM-Deli: ECG delineation and QT intervals with sums of Gaussians

GMM-Deli models the Q and T waves of every beat with Gaussian kernels (a Gaussian mixture
model, GMM, of the wave shapes) and derives the wave boundaries and the QT interval from the
fitted kernels. Each kernel has an amplitude `a`, a width `b` and a center `c` (seconds,
relative to the R-peak). A wave with one kernel starts at `c - beta * b` and ends at
`c + beta * b`, so the QT interval of a beat is

    QT = (c_T + beta_T * b_T) - (c_Q - beta_Q * b_Q)

The kernels are fitted by maximum likelihood (ML, least squares) or by Bayesian maximum a
posteriori estimation (BYS), with a Gaussian prior on the kernel parameters, which is usually
built from the ML estimates of all beats. It is the model-based alternative to the LSIM
delineator (`ecg/delineation`, [docs/lsim-deli](../lsim-deli/README.md)), and the model
analyzed in the reference below.

## Location

GMM-Deli is part of OSET in both languages:

- MATLAB: [`matlab/tools/ecg/delineation/`](../../matlab/tools/ecg/delineation/) (on the path after
  `setup_oset`). The fits use `lsqnonlin` (Optimization Toolbox).
- Python: `oset.ecg.delineation` ([`python/src/oset/ecg/delineation/`](../../python/src/oset/ecg/delineation/)).
  The fits use SciPy's `least_squares`.

```python
import oset.ecg.delineation as gmm
fiducials = gmm.qt_estimator_sum_of_gaussians(ecg, fs)       # ecg: channels x samples
qt_ml, qt_bys = gmm.qt_analysis_gaussian_fit(ecg, fs)
```

The two solvers converge to the same solution on well-posed fits (bounded, Bayesian, or
level-corrected fits of beats that a kernel describes well; parity tests: within 0.5 ms). An
unbounded fit of a segment that one kernel does not describe (a biphasic or flat wave, a
segment that includes the R upstroke) is ill-posed: the two solvers can return different,
non-physiological kernels ([docs/language_gaps.csv](../language_gaps.csv)). Bounds (`lb`, `ub`) or a prior
avoid this.

## Functions

| Function | Purpose |
|---|---|
| `qt_estimator_sum_of_gaussians` | **Main QT estimator**: baseline removal, R-peaks, ML and Bayesian fits, outlier cleaning; Q/T onsets and offsets and QT of every beat and channel |
| `qt_analysis_gaussian_fit` | ML and Bayesian QT of every beat and channel (the earlier, simpler version of the estimator) |
| `qt_params_gaus_fit_cl` | Kernel fits of the Q and T segments of every beat, after referring them to the isoelectric and ST levels ("corrected levels"); initial values, bounds and priors are optional |
| `qt_params_gaus_fit` | The same fits on the raw segments (the kernels absorb the baseline; suits signals with a flat baseline) |
| `qt_int_gaus_fit` | QT intervals of a single-channel ECG with fixed (`soi_method` `'fixed'`), RR-based (`'rr'`, `ecg_waves_soi_rr`) or knot-based (`'knots'`, `ecg_waves_soi_k`) segments of interest |
| `ecg_waves_soi_rr`, `ecg_waves_soi_rrt`, `ecg_waves_soi_crr`, `ecg_waves_soi_k` | Approximate P, Q, R, S, T segments of every beat (onset, peak, offset), used as segments of interest for the fits |
| `gaus_fit`, `gaus_val`, `gaus_grad` | Fitting, value and gradient of a sum of Gaussian kernels |
| `findknots` | Knots of an ECG segment (used by `ecg_waves_soi_k`) |

The four segment finders: `_rr` uses fractions of the RR interval, `_rrt` fractions and fixed
durations (Q: 80-20 ms before the R-peak), `_crr` bounds the Q wave by its zero crossings and
`_k` takes the peak of each segment from its knots. With `r_referenced = true` they return
sample offsets from the R-peak (divide by `fs` for a segment of interest in seconds), else
sample indexes (0-based in Python).

## The QT estimator

```matlab
fiducials = qt_estimator_sum_of_gaussians(ecg, fs, params);   % ecg: channels x samples
```

The optional structure (Python: dict) `params` has the fields:

- `w1`: window length (s) of the median filter of the baseline removal. Default: 0.75
- `w2`: window length (s) of the moving-average filter of the baseline removal. Default: 0.9
- `f_hr`: expected heart rate of the R-peak detector, in Hz (= BPM/60). Default: 1.2
- `amp_th`: amplitude threshold of the R-peak detector. Default: 0.6
- `polarity_detection_mode`: polarity detection mode of the R-peak detector. Default: 2
- `initial_q`, `initial_t`: Q and T segments of interest (s, relative to the R-peak).
  Default: [-0.080, -0.020] and [0.1, 0.5]
- `BayesianEstimation`: run the Bayesian fits after the ML fits. Default: true
- `snr`: signal-to-noise ratio (dB) that sets the noise variance of the Bayesian fits.
  Default: 100
- `beta`: wave boundary factor, a scalar or a structure with fields `q` and `t` (to be tuned
  per application). Default: 3
- `widest_qt`: QT intervals longer than this (s) are set to NaN. Default: 0.6
- `shortest_qt`: QT intervals shorter than this (s) are set to NaN. Default: 0.2
- `earliest_q_onset`: Q onsets and offsets earlier than this (s before the R-peak) are set to
  NaN. Default: 0.15
- `latest_t_offset`: T onsets and offsets later than this (s after the R-peak) are set to NaN.
  Default: 0.4
- `plot_results`: plot the fitted kernels. Default: false
- `legacy`: true reproduces the behavior before 2026 (no lower QT limit; `shortest_qt` is
  ignored). Default: false

`fiducials` has, for every channel, the R-peaks (`R_peaks`) and the per-beat QT intervals and
Q/T onsets and offsets (s, relative to the R-peak) of the ML fits (`QT_ML`, `Q_onsets_ML`,
`Q_offsets_ML`, `T_onsets_ML`, `T_offsets_ML`) and, with Bayesian estimation, of the Bayesian
fits (`QT_BYS`, `Q_onsets_BYS`, ...).

```matlab
rec = load('ecg_0011.mat');                 % 15-lead ECG, channels x samples
params = struct('snr', 10, 'plot_results', true);
params.beta = struct('q', 3.1, 't', 2.9);
fiducials = qt_estimator_sum_of_gaussians(rec.data, rec.fs, params);
disp(median(fiducials.QT_BYS{2}, 'omitnan'))     % lead II
```

## Examples

- `{matlab,python}/examples/ecg/example_qt_interval_gaussian_fit`: segments of interest, the
  three QT shortcuts, ML and Bayesian fits of a PTB record (`ecg_0010`) and the
  multilead analysis (paired, same results in both languages).
- `python/notebooks/ecg/tutorial_qt_interval.ipynb`: every function of `oset.ecg.delineation`,
  compared with the expert annotations of a QT Database record.

## Backward compatibility

The legacy names (`qtParamsGausFit_cl`, `qtParamsGausFit`, `qtIntGausFit_v1/v2/v3`,
`ecgWavesSoI_RR/RRT/cRR/k`, `QT_analysis_GaussianFit`, `GausFit`, `GausVal`, `GausGrad`) are
deprecated MATLAB wrappers in `matlab/tools/deprecated/`. The legacy fitting functions took the
ECG as samples x channels; the new ones take channels x samples, and the wrappers transpose.
The fixes made in v5.0.0 (per-channel initial values and bounds, default segments
of `qt_params_gaus_fit`, the Bayesian output of `qt_analysis_gaussian_fit`, segments at the
record ends) are listed in the revision history of each function.

## Reference

Davood Fattahi and Reza Sameni. "Cramér-Rao Lower Bounds of Model-Based Electrocardiogram
Parameter Estimation." IEEE Transactions on Signal Processing 70 (2022): 3181-3192.

## Authors

Davood Fattahi and Reza Sameni, 2021-2023.
Part of [OSET, the Open-Source Electrophysiological Toolbox](https://github.com/alphanumericslab/OSET).
