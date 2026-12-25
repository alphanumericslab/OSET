function [phase, inst_freq, amp] = phase_est_zppp(x1, fs, varargin)
% phase_est_zppp - Instantaneous phase, frequency and amplitude of a signal in 1-Hz-spaced narrow bands (1 to max_f Hz) by the zero-pole perturbation phase estimation method (Z-PPP).
%
%   The phase of a narrowband EEG component depends on the filter used to
%   isolate it, and phase jumps at low envelope are often artefacts of that
%   filter rather than brain responses. Z-PPP [1] makes the estimate robust
%   to the filter design by Monte Carlo averaging: the estimates are averaged
%   over pertnum + 1 filters, the designed one and pertnum versions with
%   randomly perturbed zeros and poles.
%
%   The filter bank is that of phase_est_trad with an elliptic IIR lowpass
%   prototype (passband edge WS/2 Hz with 0.1 dB ripple, stopband from WS Hz
%   with 70 dB attenuation, minimum order from ellipord) applied forward and
%   backward (filtfilt: zero phase, squared magnitude response). For each
%   k = 1, 2, ..., max_f Hz the signal is demodulated from k Hz to 0 Hz,
%   lowpass filtered (the band k +/- WS/2 Hz is kept) and modulated back;
%   the result, doubled, is the analytic signal of the band (the lowpass
%   removes the image at -2k Hz, so no Hilbert transform is needed).
%
%   The perturbations are conjugate symmetric (the filters stay real) and
%   zero mean, and their size is set by pert_size:
%   - every complex pole pair (p, conj(p)) moves by (d, conj(d)), with
%     |d| = pert_size*(1 - |p|) and a random phase; a real pole moves along
%     the real axis by +/- pert_size*(1 - |p|) (random sign). The poles stay
%     inside the unit circle (stable filters) for pert_size < 1;
%   - every complex zero pair (on the unit circle) rotates by +/- pert_size
%     times its angular distance to the passband edge (random sign); the
%     zeros stay on the unit circle and outside the passband for
%     pert_size < 1 (a zero near the stopband edge may move into the
%     transition band);
%     real zeros are not moved;
%   - the gain is adjusted so that the DC gain equals that of the designed
%     filter.
%   The filters are designed and applied in zero-pole-gain form and
%   second-order sections, which stays accurate for the very narrow bands
%   (WS/fs of the order of 1e-3) used on EEG. Typical use: robust phase of
%   EEG rhythms for phase-resetting, phase-locking and BCI features
%   (phase_features_single_ch, phase_features_multi_ch, plv_raw_sig 'ZPPP').
%
% Syntax:
%   [phase, inst_freq, amp] = phase_est_zppp(x, fs)
%   [phase, inst_freq, amp] = phase_est_zppp(x, fs, WS, max_f, ndft, pertnum)
%   [phase, inst_freq, amp] = phase_est_zppp(x, fs, WS, max_f, ndft, pertnum, pert_size)
%
% Inputs:
%   x: Single-channel signal, a vector (any orientation; used as a row), N samples
%       (any amplitude unit).
%   fs: Sampling frequency (Hz).
%   WS (optional): Stopband edge (Hz) of the lowpass prototype; its passband
%       edge is WS/2, so each band is k +/- WS/2 Hz. Default: 1.
%   max_f (optional): Highest band (Hz, integer); max_f + WS must be below
%       fs/2. Default: 30.
%   ndft (optional): Ignored, kept for compatibility (the bands were the
%       nearest of ndft frequency bins over [0, fs/2); they are exactly
%       1, 2, ..., max_f Hz). Default: 100.
%   pertnum (optional): Number of perturbed filters (0 uses the designed
%       filter only). Default: 100.
%   pert_size (optional): Normalized size of the perturbations, in [0, 1):
%       the fraction of the distance of each pole to the unit circle, and of
%       each zero to the passband edge, by which they are moved (see above).
%       Default: 0.25.
%   WS, max_f, ndft and pertnum are given together or not at all (give []
%   for a default); pert_size may be added as a seventh input.
%
% Outputs:
%   phase: Average unwrapped instantaneous phase (rad), max_f x N: row k is the band at k Hz.
%   inst_freq: Instantaneous frequency (Hz) of the average phase, max_f x N;
%       the last column is 0.
%   amp: Average instantaneous amplitude (units of x), max_f x N.
%
% Requirements:
%   Signal Processing Toolbox (ellipord, ellip, zp2sos, filtfilt)
%
% Notes:
%   - The random draws use rand (seed with rng for reproducible results; the
%     Python port uses the same stream through oset._compat).
%   - pert_size outside [0, 1) raises phase_est_zppp:pert_size; max_f + WS
%     >= fs/2 raises phase_est_zppp:max_f.
%   - The run time grows as (pertnum + 1)*max_f filtfilt passes; for a single
%     band of interest set max_f to it and read the last row.
%
% Example:
%   % Robust phase of a 10 Hz alpha rhythm in noise (fs = 250 Hz), row 10
%   fs = 250; t = (0 : 20*fs - 1)/fs;
%   x = 2*cos(2*pi*10*t + 0.4) + 0.5*randn(size(t));
%   [ph, f_inst, amp] = phase_est_zppp(x, fs, 1, 10, [], 20);
%   plot(t, f_inst(10, :)); xlabel('time (s)'); ylabel('instantaneous frequency (Hz)');
%
% Source:
%   Adapted from the Cerebral Signal Phase Analysis toolbox (Esmaeil Seraj
%      and Reza Sameni, 2012-2017; user guide: E. Seraj, arXiv:1610.02249),
%      where it was named Phase_Ex_ZPPP. Migrated into OSET in 2026 with
%      these changes: snake_case name (Phase_Ex_ZPPP remains as a deprecated
%      MATLAB wrapper), Python port; no elapsed-time printouts; the
%      perturbation size is an input (pert_size) and the perturbations are
%      conjugate-symmetric and zero-mean (they were hard-coded and
%      one-sided); the filters are designed and applied in zero-pole-gain
%      form and second-order sections, with the DC gain kept; the bands are
%      exactly 1, ..., max_f Hz (ndft is ignored) and the amplitude is that
%      of the band (it was half of it). Details under Revision History.
%
% References:
%   [1] E. Seraj and R. Sameni, "Robust electroencephalogram phase estimation
%       with applications in brain-computer interface systems," Physiological
%       Measurement, vol. 38, no. 3, pp. 501-523, 2017.
%       doi:10.1088/1361-6579/aa5bba
%   [2] R. Sameni and E. Seraj, "A robust statistical framework for
%       instantaneous electroencephalogram phase and frequency estimation and
%       analysis," Physiological Measurement, vol. 38, no. 12, pp. 2141-2163,
%       2017. doi:10.1088/1361-6579/aa93a1
%   [3] E. Seraj, "Cerebral Signal Instantaneous Parameters Estimation MATLAB
%       Toolbox - User Guide Version 2.3," arXiv:1610.02249, 2016.
%       https://arxiv.org/abs/1610.02249
%
% Revision History:
%   2012: First release (Phase_Ex_ZPPP)
%   2026: Renamed from Phase_Ex_ZPPP (snake_case); Phase_Ex_ZPPP remains as a
%       deprecated wrapper. Removed the elapsed-time printouts.
%   2026: Perturbation size as an input (pert_size, normalized; it was
%       hard-coded: real and imaginary parts of the poles shifted by up to
%       -1e-3 and -1.25e-3, zero angles by up to -3.3e-3 rad, always in the
%       same direction, which could move poles outside the unit circle);
%       conjugate-symmetric, zero-mean perturbations of the complex pairs
%       found by cplxpair (a real pole was paired with the previous pole); the
%       filter is designed and applied in zero-pole-gain form and second-order
%       sections (the transfer-function round trip put poles outside the unit
%       circle at fs = 1000 Hz); DC gain kept. Averages along the filters
%       (with pertnum = 0 mean() averaged over time).
%   2026: The bands are exactly 1, ..., max_f Hz (they were the nearest of
%       ndft bins: multiples of 5 Hz at fs = 1000 Hz with ndft = 100, so row 8
%       was the 10 Hz band); ndft is ignored; the amplitude is that of the
%       band (it was half of it).
%
% Authors:
%   Esmaeil Seraj and Reza Sameni, 2012-2017
%   Reza Sameni, 2026: OSET update
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Inputs: f holds the passband and stopband edges [WS/2, WS] (Hz); defaults WS = 1, max_f = 30,
% pertnum = 100, pert_size = 0.25
x1 = x1(:)';
if nargin<2
    error('***At Least the Sampling Frequency (Fs) Have to Be Specified***')
elseif nargin==2
    f = linspace(1/2, 1, 2);
    max_f = 30;
    pertnum = 100;
elseif nargin>2
    if nargin~=6 && nargin~=7
        error('***An Empty Bracket [] Must be Used for the Values NOT Being Specified***')
    end
    if isempty(varargin{1})
        f = linspace(1/2, 1, 2);
    else
        f = linspace(varargin{1}/2, varargin{1}, 2);
    end
    if isempty(varargin{2})
        max_f = 30;
    else
        max_f = varargin{2};
    end
    % varargin{3} (ndft) is ignored: the bands are exactly 1, ..., max_f Hz
    if isempty(varargin{4})
        pertnum = 100;
    else
        pertnum = varargin{4};
    end
end
if nargin > 6 && ~isempty(varargin{5})
    pert_size = varargin{5};
else
    pert_size = 0.25;
end
if pert_size < 0 || pert_size >= 1
    error('phase_est_zppp:pert_size', 'pert_size must be in [0, 1).');
end
if max_f + f(2) >= fs/2
    error('phase_est_zppp:max_f', 'max_f + WS (%g Hz) must be below fs/2 (%g Hz).', max_f + f(2), fs/2);
end

% Elliptic lowpass prototype in zero-pole-gain form (minimum order for 0.1 dB ripple, 70 dB attenuation)
rp = 0.1;
rs = 70;
wp = f(1)/(fs/2);
ws = f(2)/(fs/2);
[iir_ord, cutoff] = ellipord(wp, ws, rp, rs);
[z, p, k] = ellip(iir_ord, rp, rs, cutoff);
z = cplxpair(z); % conjugate pairs adjacent, real ones last
p = cplxpair(p);
dc_gain = real(k*prod(1 - z)/prod(1 - p)); % H(z = 1), restored after each perturbation
theta_pass = pi*cutoff; % passband edge (rad/sample)

% Perturbed filters: conjugate-symmetric, zero-mean moves of the zeros and poles of size pert_size
filt_zeros = repmat(z.', pertnum + 1, 1); % row 1: the designed filter
filt_poles = repmat(p.', pertnum + 1, 1);
filt_gains = repmat(k, pertnum + 1, 1);
for kk = 2 : pertnum + 1
    % Poles: a random move of pert_size times the distance to the unit circle (stays stable)
    new_p = p;
    ii = 1;
    while ii <= length(p)
        r = pert_size*(1 - abs(p(ii))); % fraction of the distance to the unit circle
        if imag(p(ii)) ~= 0 % a conjugate pair (p(ii), p(ii+1))
            new_p(ii) = p(ii) + r*exp(1j*2*pi*rand); % random phase
            new_p(ii + 1) = conj(new_p(ii));
            ii = ii + 2;
        else
            new_p(ii) = p(ii) + r*sign(rand - 0.5); % along the real axis
            ii = ii + 1;
        end
    end

    % Zeros: rotate each conjugate pair towards or away from the passband edge, staying outside the passband
    new_z = z;
    ii = 1;
    while ii <= length(z)
        if imag(z(ii)) ~= 0 % a conjugate pair on the unit circle: rotate it
            theta = abs(angle(z(ii)));
            theta = theta + pert_size*(theta - theta_pass)*sign(rand - 0.5);
            new_z(ii) = abs(z(ii))*exp(-1j*theta); % cplxpair: negative imaginary part first
            new_z(ii + 1) = conj(new_z(ii));
            ii = ii + 2;
        else
            ii = ii + 1; % real zeros (z = -1) are kept
        end
    end

    filt_poles(kk, :) = new_p.';
    filt_zeros(kk, :) = new_z.';
    filt_gains(kk) = dc_gain*real(prod(1 - new_p)/prod(1 - new_z)); % same DC gain
end

% Filter bank for each filter: the band at ll Hz (ll = 1, ..., max_f) by demodulation, zero-phase
% lowpass filtering and remodulation; amplitudes and unwrapped phases are summed over the filters
N = length(x1);
t = 0 : N-1;
amp = zeros(max_f, N);
phase = zeros(max_f, N);
for j = 1:pertnum+1
    [sos, g] = zp2sos(filt_zeros(j, :).', filt_poles(j, :).', filt_gains(j)); % second-order sections
    for ll = 1 : max_f
        xx1 = exp(-1j*2*pi*ll/fs*t).*x1; % the band at ll Hz shifted to 0 Hz

        yy1 = filtfilt(sos, g, xx1); % zero phase: no lag between bands or filters

        x1_analytic = 2*exp(1j*2*pi*ll/fs*t).*yy1; % analytic signal of the band around ll Hz (2*: the band amplitude)

        amp(ll, :) = amp(ll, :) + abs(x1_analytic);
        phase(ll, :) = phase(ll, :) + unwrap(atan2(imag(x1_analytic), real(x1_analytic)));
    end
end
amp = amp/(pertnum + 1); % averages over the filters (also for pertnum = 0)
phase = phase/(pertnum + 1);
% Instantaneous frequency (Hz) of the average phase: first difference along time, last column 0
inst_freq = diff(phase, [], 2);
inst_freq = [inst_freq, zeros(max_f, 1)];
inst_freq = fs*inst_freq/2/pi;


end
