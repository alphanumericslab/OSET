function [ecg, phi] = ecg_gen_twa(N, fs, params, phase_bins, varargin)
% ecg_gen_twa - Stochastic synthetic ECG with T-wave alternans (TWA).
%
%   Generates a single-channel synthetic ECG beat by beat, as in
%   ecg_gen_warping, and scales the T-wave segment of each beat up or down
%   according to a two-state Markov chain, which produces the A-B-A-B
%   beat-to-beat alternation of the T-wave amplitude seen in TWA. Each beat
%   is a Gaussian mixture template in the cardiac phase domain (one kernel
%   per ECG wave, as in the dynamical ECG model of McSharry et al., 2003)
%   with random beat-wise deviations of its parameters, time-warped to a
%   random beat length. The T-wave segment is selected by the smooth window
%       w(t) = tanh(a*(t - t_on)) - tanh(a*(t - t_off)),
%   which is 2 inside [t_on, t_off] and 0 outside, with transitions of slope
%   a = TWA_shape_factor per template sample; the template is multiplied by
%       1 + s * w(t)/2 * TWA_fluct_factor,
%   with s = +1 in state 1 and s = -1 in state 2: the T-wave is scaled by
%   1 + TWA_fluct_factor or 1 - TWA_fluct_factor, and the rest of the beat
%   is unchanged. t_on and t_off are T_onset and T_offset (seconds after the
%   R-peak) converted to template samples after the R-peak sample (phase 0)
%   for the length of the current beat. The state sequence follows the
%   state transition matrix STM (markov_model_next_state_gen): STM = [0 1;
%   1 0] gives strict alternation, and diagonal entries above 0 give phase
%   reversals of the alternans. The function provides test signals for TWA
%   detection and estimation, with the twa_off option giving the signal
%   without alternans.
%
%   Beat-by-beat construction, for each beat:
%     1. The beat length is round(fs / (f * u)) samples, with u uniform in
%        1 +/- f_deviations/2.
%     2. The kernel parameters alpha_k, b_k and theta_k are multiplied by
%        independent factors uniform in 1 +/- delta/2, and the Gaussian
%        mixture (gaussian_mixture_model) is evaluated on phase_bins equally
%        spaced phases over [-pi, pi]: a phase-domain template of the beat.
%     3. The next Markov state is drawn (also with twa_off) and the T-wave
%        segment of the template is scaled by 1 +/- TWA_fluct_factor (unless
%        twa_off is true).
%     4. The line joining the first and last template samples is
%        subtracted, so that every beat starts and ends at zero and
%        consecutive beats join without steps.
%     5. The template and the phase grid are resampled to the beat length
%        with warping_transform (polynomial interpolation of order
%        warping_order) and appended to the signal.
%   Beats are generated until N plus one average beat is reached, and N
%   samples are kept from a random or the first sample.
%
% Syntax:
%   [ecg, phi] = ecg_gen_twa(N, fs, params, phase_bins)
%   [ecg, phi] = ecg_gen_twa(N, fs, params, phase_bins, warping_order, seed, twa_off)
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
%       STM: 2 x 2 state transition matrix of the alternans states, where
%           STM(i,j) is the probability of moving from state i to state j at
%           the next beat (rows sum to 1). State 1 scales the T-wave up,
%           state 2 down.
%       state0 (optional): Initial state of the Markov chain (1 or 2), the
%           state before the first beat. Default: random (1 or 2).
%       T_onset: T-wave onset in seconds after the R-peak.
%       T_offset (optional): T-wave offset in seconds after the R-peak; inf
%           scales up to the end of the beat. Default: inf.
%       TWA_fluct_factor: Relative T-wave amplitude fluctuation (required):
%           the T-wave is scaled by 1 + TWA_fluct_factor in state 1 and by
%           1 - TWA_fluct_factor in state 2.
%       TWA_shape_factor (optional): Slope of the tanh transitions of the
%           T-wave window, per template sample. Default: 2.0.
%       randomize_start (optional): true to start the output at a random
%           sample of the first average beat (uniform in 1..round(fs/f)),
%           false to start at the beginning of a beat (phase -pi).
%           Default: true.
%   phase_bins: Number of samples of the phase-domain template.
%   warping_order (optional): Interpolation order of warping_transform
%       (integer >= 1). Default: 2.
%   seed (optional): Seed passed to rng before generation. Default: none
%       (the current random state is used).
%   twa_off (optional): true to skip the alternans: the same signal (same
%       beats for the same seed) without the T-wave scaling. Default: false.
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
%   - The state is updated before each beat, so the first beat already
%     uses the state that follows state0.
%   - The Markov state is drawn on every beat (one rand per beat), also with
%     twa_off, so for the same seed the signal with twa_off has exactly the
%     same beats (lengths, kernel parameters and random start) as the signal
%     with alternans, and differs from it only by the T-wave scaling.
%
% References:
%   - Clifford, G. D., Nemati, S., & Sameni, R. (2010). An artificial vector
%     model for generating abnormal electrocardiographic rhythms. Physiological
%     Measurement, 31(5), 595-609. https://doi.org/10.1088/0967-3334/31/5/001
%   - Koscova, Z., Shah, A., Bahrami Rad, A., Li, Q., Clifford, G. D., &
%     Sameni, R. (2026). A noise-robust model-based approach to T-wave
%     amplitude measurement and alternans detection. IEEE Transactions on
%     Biomedical Engineering, 73(5), 1828-1838.
%     https://doi.org/10.1109/TBME.2025.3616055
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
%       vectors gave every kernel the same beat-wise random factor); the
%       Markov state is drawn on every beat also with twa_off, which gives
%       the same beats as with alternans for the same seed
%
% Authors:
%   Reza Sameni, 2023
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Optional inputs and default parameter fields
if nargin > 4 && ~isempty(varargin{1})
    warping_order = varargin{1};
else
    warping_order = 2;
end

if nargin > 5 && ~isempty(varargin{2})
    seed = varargin{2};
    rng(seed);
end

if nargin > 6 && ~isempty(varargin{3})
    twa_off = varargin{3};
else
    twa_off = false;
end

if ~isfield(params, 'TWA_shape_factor')
    params.TWA_shape_factor = 2.0;
end

if ~isfield(params, 'T_offset')
    params.T_offset = inf;
end

if ~isfield(params, 'state0')
    params.state0 = randi([1, 2]);
end

if ~isfield(params, 'randomize_start')
    params.randomize_start = true;
end

% Kernel parameters as row vectors (any input orientation)
params.alpha = params.alpha(:)';
params.b = params.b(:)';
params.theta = params.theta(:)';

% Phase grid of the template, one full beat from -pi to pi
theta = linspace(-pi, pi, phase_bins);
R_peak_phase_index = find(theta >= 0, 1, 'first'); % template sample of the R-peak (phase 0)

signal_len = 0;
n_gmm = length(params.alpha);
ecg = [];
phi = [];
state = params.state0;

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

    % T-wave onset and offset converted from seconds after the R-peak to template
    % samples (phase_bins template samples span beat_len output samples)
    p.T_onset = fs * params.T_onset * phase_bins / beat_len;
    p.T_offset = fs * params.T_offset * phase_bins / beat_len;

    % Alternans state of this beat: state 1 scales the T-wave up, state 2 down.
    % Drawn on every beat, also with twa_off, so that the random stream (beat
    % lengths, kernel draws, random start) is the same with and without alternans
    state = markov_model_next_state_gen(params.STM, state);

    % Window that is 2 over the T-wave segment and 0 elsewhere
    if ~twa_off
        shape_window =  tanh_function(phase_bins, ceil(R_peak_phase_index + p.T_onset), params.TWA_shape_factor)...
            - tanh_function(phase_bins, ceil(R_peak_phase_index + p.T_offset), params.TWA_shape_factor);

        if state == 1
            twa_high_low_mode = 1;
        else
            twa_high_low_mode = -1;
        end

        % Gain 1 +/- TWA_fluct_factor over the T-wave, 1 elsewhere
        shape_window = twa_high_low_mode * shape_window / 2 * params.TWA_fluct_factor + 1;

        ecg_phase_domain_template_shaped = ecg_phase_domain_template .* shape_window;
    else
        ecg_phase_domain_template_shaped = ecg_phase_domain_template;
    end

    % Subtract the line joining the first and last samples: each beat starts and
    % ends at zero, so consecutive beats join without steps
    baseline = linspace(ecg_phase_domain_template_shaped(1), ecg_phase_domain_template_shaped(end), phase_bins);

    ecg_phase_domain_template_shaped = ecg_phase_domain_template_shaped - baseline;

    % Warp the template from phase_bins samples to beat_len samples
    M = warping_transform(phase_bins, beat_len, warping_order);

    % The phase grid is warped with the beat, giving the phase of each output sample
    ecg = cat(1, ecg, M * ecg_phase_domain_template_shaped(:));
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
end

function y = tanh_function(len, center, alpha)
% tanh_function - Smooth step over the template samples 1..len: tanh(alpha*(t - center)),
% -1 before the sample index center and +1 after it, with slope alpha per sample. With
% center = inf (T_offset = inf) the step is -1 everywhere.
t = 1 : len;
y = tanh(alpha * (t - center));
end
