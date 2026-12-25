function [ecg, phi] = ecg_gen_warping(N, fs, params, phase_bins, warping_order)
% ecg_gen_warping - Stochastic synthetic ECG by warping randomized phase-domain beat templates.
%
%   Generates a single-channel synthetic ECG beat by beat. Each beat is a
%   Gaussian mixture template in the cardiac phase domain (one kernel per
%   ECG wave, as in the dynamical ECG model of McSharry et al., 2003) with
%   random beat-wise deviations of its parameters, and is then time-warped
%   to a random beat length. Unlike the ODE-based generators
%   (ecg_gen_stochastic), each beat is built independently, so the RR
%   interval and the morphology vary from beat to beat without baseline
%   drift. Typical use: test signals for R-peak detection, beat averaging
%   and ECG denoising with controlled beat-to-beat variability.
%
%   Beat-by-beat construction, for each beat:
%     1. The beat length is round(fs / (f * u)) samples, with u uniform in
%        1 +/- f_deviations/2.
%     2. The kernel parameters alpha_k, b_k and theta_k are multiplied by
%        independent factors uniform in 1 +/- delta/2, and the Gaussian
%        mixture (gaussian_mixture_model) is evaluated on phase_bins equally
%        spaced phases over [-pi, pi]: a phase-domain template of the beat.
%     3. The line joining the first and last template samples is
%        subtracted, so that every beat starts and ends at zero and
%        consecutive beats join without steps.
%     4. The template and the phase grid are resampled to the beat length
%        with warping_transform (polynomial interpolation of order
%        warping_order) and appended to the signal.
%   Beats are generated until N plus one average beat is reached, and N
%   samples are kept from a random or the first sample.
%
% Syntax:
%   [ecg, phi] = ecg_gen_warping(N, fs, params, phase_bins, warping_order)
%
% Inputs:
%   N: Number of output samples.
%   fs: Sampling frequency in Hz.
%   params: Structure of model parameters:
%       f: Mean heart rate in Hz (BPM/60).
%       f_deviations: Beat-wise heart rate deviation, as a fraction of f
%           (the rate of each beat is f times a factor uniform in
%           1 +/- f_deviations/2, clipped at 0).
%       alpha: Amplitudes of the L Gaussian kernels (vector, any
%           orientation, signal units).
%       delta_alpha: Beat-wise amplitude deviation, as a fraction (factor
%           uniform in 1 +/- delta_alpha/2).
%       b: Widths of the Gaussian kernels (vector of length L, STD in
%           radians).
%       delta_b: Beat-wise width deviation, as a fraction (factor uniform in
%           1 +/- delta_b/2, clipped at 0).
%       theta: Centres of the Gaussian kernels (vector of length L,
%           radians; the R-wave at 0).
%       delta_theta: Beat-wise centre deviation, as a fraction (factor
%           uniform in 1 +/- delta_theta/2).
%       randomize_start (optional): true to start the output at a random
%           sample of the first average beat (uniform in 1..round(fs/f)),
%           false to start at the beginning of a beat (phase -pi).
%           Default: true.
%   phase_bins: Number of samples of the phase-domain template.
%   warping_order: Interpolation order of warping_transform (integer >= 1).
%
% Outputs:
%   ecg: Synthetic ECG (1 x N; units of alpha).
%   phi: Cardiac phase of each sample in radians (1 x N): the phase grid
%       warped with the beat, from -pi to pi in every beat.
%
% Notes:
%   - The centre deviations are relative to theta_k, so a kernel at
%     theta_k = 0 (the R-wave) is never shifted.
%   - Random numbers come from rand and randi; set rng beforehand for
%     reproducible output.
%
% References:
%   - McSharry, P. E., Clifford, G. D., Tarassenko, L., & Smith, L. A.
%     (2003). A dynamical model for generating synthetic electrocardiogram
%     signals. IEEE Transactions on Biomedical Engineering, 50(3), 289-294.
%     https://doi.org/10.1109/TBME.2003.808805
%   - Sameni, R., Clifford, G. D., Jutten, C., & Shamsollahi, M. B. (2007).
%     Multichannel ECG and noise modeling: application to maternal and
%     fetal ECG signals. EURASIP Journal on Advances in Signal Processing,
%     2007, 043407. https://doi.org/10.1155/2007/43407
%
% Revision History:
%   2023: First release.
%   2026: params.alpha, b and theta are accepted in any orientation (column
%       vectors gave every kernel the same beat-wise random factor)
%
% Authors:
%   Reza Sameni, 2023
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if ~isfield(params, 'randomize_start')
    params.randomize_start = true;
end

% Kernel parameters as row vectors (any input orientation)
params.alpha = params.alpha(:)';
params.b = params.b(:)';
params.theta = params.theta(:)';

% Phase grid of the template, one full beat from -pi to pi
theta = linspace(-pi, pi, phase_bins);

signal_len = 0;
n_gmm = length(params.alpha);
ecg = [];
phi = [];

% Average beat length in samples
avg_beat_len = round(fs / params.f);

% Append beats until N samples plus one average beat (margin for the random start)
while signal_len < N + avg_beat_len
    % Beat length in samples from a randomized heart rate
    beat_len = round(fs / (params.f * max(0, (1 + (rand - 0.5) * params.f_deviations))));

    % Randomized kernel parameters (factors uniform in 1 +/- delta/2; widths clipped at 0)
    p.alpha = params.alpha .* (1 + (rand(1, n_gmm) - 0.5) * params.delta_alpha);
    p.theta = params.theta .* (1 + (rand(1, n_gmm) - 0.5) * params.delta_theta);
    p.b = params.b .* max(0, (1 + (rand(1, n_gmm) - 0.5) * params.delta_b));

    % Phase-domain template of the beat
    ecg_phase_domain_template = gaussian_mixture_model(p, theta);

    % Subtract the line joining the first and last samples: each beat starts and
    % ends at zero, so consecutive beats join without steps
    baseline = linspace(ecg_phase_domain_template(1), ecg_phase_domain_template(end), phase_bins);

    ecg_phase_domain_template = ecg_phase_domain_template - baseline;

    % Warp the template from phase_bins samples to beat_len samples
    M = warping_transform(phase_bins, beat_len, warping_order);

    % The phase grid is warped with the beat, giving the phase of each output sample
    ecg = cat(1, ecg, M * ecg_phase_domain_template(:));
    phi = cat(1, phi, M * theta(:));

    signal_len = length(ecg);
end

% Keep N samples, from a random sample of the first average beat or from the start
if params.randomize_start
    start_index = randi(avg_beat_len, 1);
    ecg = ecg(start_index : N + start_index - 1)';
    phi = phi(start_index : N + start_index - 1)';
else
    ecg = ecg(1:N)';
    phi = phi(1:N)';
end
