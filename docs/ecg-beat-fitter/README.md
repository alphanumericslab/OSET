# ECG beat fitter: Gaussian kernel models of ECG beats

An ECG beat is modeled in the cardiac phase domain by a sum of Gaussian kernels (a Gaussian mixture
model of the wave shapes):

    x(phase) = sum_i alpha_i * exp(-dtheta_i^2 / (2*b_i^2)),   dtheta_i = phase - theta_i (wrapped)

with amplitudes `alpha_i`, widths `b_i` (rad) and centers `theta_i` (rad). The parameters are the
vector `[alpha_1..L, b_1..L, theta_1..L]` used by `ecg_gen_from_phase` (synthetic ECG), by the
extended Kalman filter and smoother `ecg_den_ekf_smoother` (ECG denoising) and by
`deflation_pica_den_kf` (maternal ECG removal).

## Functions (`ecg/modeling`, `oset.ecg.modeling`)

| Function | Fit |
|---|---|
| `ecg_beat_fitter_gmm_gui` | **Interactive**: place, drag, resize and delete kernels on the beat, fit, export |
| `ecg_beat_fitter_gmm` | From given initial parameters (Levenberg-Marquardt with the analytic Jacobian, optional bounds) |
| `ecg_beat_fitter_gmm_optimize` | From kernels at given samples (each parameter bounded around its start: the amplitudes within +/-2 times the peak absolute amplitude of the beat, the widths and centers within +/-2 rad; optional inputs) |
| `ecg_beat_fitter_gmm_auto_segments` | Automatic: six placement rules on the segments between zero crossings; the best is kept |
| `ecg_beat_fitter_gmm_auto` | Automatic: peaks, zero crossings, uniform points and random trials until a target error |

All of them use the same fit (`ecg_beat_fitter_gmm`), implemented identically in MATLAB and Python
(no toolbox needed), so both languages give the same parameters (parity-tested).

## The interactive beat fitter

```matlab
[ecg_mean, ecg_sd, mean_phase] = avg_beat_calculator_phase_domain(ecg, phase_calculator(peaks), 250, 1);
params = ecg_beat_fitter_gmm_gui(ecg_mean, ecg_sd, mean_phase);
```

```python
from oset.ecg.modeling import ecg_beat_fitter_gmm_gui
params, model, error_pct = ecg_beat_fitter_gmm_gui(ecg_mean, ecg_sd, mean_phase)
```

| Action | Mouse / key |
|---|---|
| add a kernel | left click on the beat |
| move a kernel (center and amplitude) | drag its marker |
| narrower / wider | scroll over its marker |
| delete a kernel | right click on its marker |
| automatic placement and fit | Auto |
| fit all kernels | Optimize, key O |
| undo, reset | Undo (U, Backspace), Reset (R) |
| return the parameters | Export (Enter) |
| close without parameters | Cancel (Esc), closing the window |

The window shows the beat with its +/-SD band, each kernel, the model, the residual, the number of
kernels, the model error and the parameter table, updated after every action.

**Options** (`options` structure/dict, 6th input): `init_phases` (initial kernel centers),
`init_params` (initial parameters), `interactive` (`false`: fit the initial kernels without user
interaction, e.g. in scripts and tests), `optimize`, `show`. In MATLAB, the exported parameters are
also assigned to the base workspace (variable `OptimumParams`, or the 4th input), as the legacy
`ECGBeatFitter` did.

**Python.** The window needs an interactive matplotlib backend; with a non-interactive backend
(e.g. Agg) the function fits the initial kernels instead. In Jupyter, use `%matplotlib widget`
(package `ipympl`) with `options={"return_gui": True}`: the function returns the GUI object, and
`gui.result()` gives the parameters after Export. Every GUI action is also a method of that object
(`add_kernel`, `move_kernel`, `scale_width`, `remove_kernel`, `auto`, `optimize`, `undo`, `reset`,
`export`), so a session can be scripted.

## Examples

- `{matlab,python}/examples/ecg/example_ecg_beat_fitter_gmm`: automatic and interactive fits of a
  mean beat and the synthetic ECG of the fitted kernels (paired, same results).
- `python/notebooks/ecg/tutorial_ecg_beat_fitting.ipynb`: every fitter, the scripted GUI and ECG
  denoising with the extended Kalman smoother.

## History

The GUI was a GUIDE figure (`ECGBeatFitter`, 2006); it was rewritten in 2026 without GUIDE, in
MATLAB and Python, and the fits of `ECGBeatFitter`, `ECGBeatFitterAuto`, `ECGBeatFitterAuto0` and
`ECGOptimizeModel` (`nlinfit`, `lsqnonlin`) were replaced by `ecg_beat_fitter_gmm` (see its
revision history).

## Reference

R. Sameni, M. B. Shamsollahi, C. Jutten and G. D. Clifford, "A nonlinear Bayesian filtering
framework for ECG denoising," IEEE Transactions on Biomedical Engineering 54(12), 2172-2185, 2007.

Reza Sameni, 2006-2026.
Part of [OSET, the Open-Source Electrophysiological Toolbox](https://github.com/alphanumericslab/OSET).
