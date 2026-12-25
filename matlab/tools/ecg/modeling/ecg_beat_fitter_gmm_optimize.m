function [params, model, error_pct] = ecg_beat_fitter_gmm_optimize(x, indexes, phase)
% ecg_beat_fitter_gmm_optimize - Fit Gaussian kernels in the phase domain to an ECG beat, starting
%   from kernels centered at given samples.
%
%   Turns a set of candidate samples (e.g. wave peaks or zero crossings of
%   the beat) into an initial phase-domain Gaussian mixture model and fits
%   it. One kernel is initialized at each sample index: amplitude x(index),
%   width 0.01 rad (a narrow kernel that the fit widens as needed) and center
%   phase(index). The kernels are fitted by ecg_beat_fitter_gmm
%   (Levenberg-Marquardt), with every parameter bounded within +/-2 of its
%   initial value (amplitude units for alpha, rad for b and theta), which
%   keeps each kernel near the wave it was placed on. This is the inner fit
%   of ecg_beat_fitter_gmm_auto.
%
% Syntax:
%   [params, model, error_pct] = ecg_beat_fitter_gmm_optimize(x, indexes, phase)
%
% Inputs:
%   x: ECG beat (vector, any orientation; any amplitude unit).
%   indexes: 1-based sample indexes of the initial kernel centers (vector).
%   phase: Cardiac phase (rad) of each sample of x (same length).
%
% Outputs:
%   params: Fitted parameters [alpha_1..L, b_1..L, theta_1..L] (row vector,
%       L = length(indexes)): amplitudes (units of x), widths (rad) and
%       centers (rad).
%   model: The fitted model (row vector; units of x).
%   error_pct: Model error percentage (%), 100*mean((x - model).^2)/mean(x.^2).
%
% Notes:
%   - The bounds allow negative widths; only b^2 enters the model.
%   - Repeated indexes give identical kernels, whose parameters are then not
%     unique.
%
% Example:
%   % Kernels started at the P, R and T peaks of a synthetic beat
%   phase = linspace(-pi, pi, 500);
%   x = ecg_gen_from_phase([0.1 1 0.3, 0.2 0.1 0.4, -1.2 0 1.6], phase);
%   idx = [find(phase >= -1.2, 1), find(phase >= 0, 1), find(phase >= 1.6, 1)];
%   [params, model, error_pct] = ecg_beat_fitter_gmm_optimize(x, idx, phase);
%
% References:
%   P. E. McSharry, G. D. Clifford, L. Tarassenko and L. A. Smith, "A
%   dynamical model for generating synthetic electrocardiogram signals,"
%   IEEE Transactions on Biomedical Engineering, vol. 50, no. 3,
%   pp. 289-294, 2003, doi:10.1109/TBME.2003.808805.
%
% Revision History:
%   2010: First release.
%   2026: Renamed from ECGOptimizeModel (snake_case); ECGOptimizeModel
%       remains as a deprecated wrapper. The fit (lsqnonlin, Optimization
%       Toolbox) is computed by ecg_beat_fitter_gmm.
%
% Authors:
%   Reza Sameni, 2010-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

x = x(:)';
phase = phase(:)';
indexes = indexes(:)';
% One narrow kernel per index, at the beat amplitude and phase of that sample
init_params = [x(indexes), 0.01 * ones(1, length(indexes)), phase(indexes)];
% Box of +/-2 around the initial values keeps each kernel near its wave
options = struct('lb', init_params - 2, 'ub', init_params + 2);
[params, model, error_pct] = ecg_beat_fitter_gmm(x, phase, init_params, options);
end
