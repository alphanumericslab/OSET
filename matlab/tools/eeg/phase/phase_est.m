function [phase_avg, freq_avg, amp_avg, analytic_sig_avg] = phase_est(sig, fs, f0, bw_base, varargin)
% phase_est - Instantaneous phase, frequency and envelope of a signal in one band by the transfer function perturbation (TFP) method.
%
%   The instantaneous phase of a narrowband signal is the angle of its
%   analytic signal (signal + j*Hilbert transform). It is sensitive to the
%   band-pass filter used to isolate the band, to background noise and, above
%   all, to low envelope segments, where the analytic signal passes near zero
%   and the phase is undefined; phase jumps there have no physiological origin.
%   The TFP method treats the phase as a Monte Carlo estimate [1, 2]: the
%   signal is filtered pertnum times with randomly perturbed band-pass filters,
%   the instantaneous parameters of each analytic signal are computed, and
%   the results are averaged over the perturbations.
%
%   Each perturbation:
%   1. filters sig with bp_filter_complex_ma (order 6) at the center frequency
%      f0 + 1e-6*U(-1, 1) Hz and the bandwidth bw_base + 0.1*U(0, 1) Hz;
%   2. adds a narrowband dither (white noise filtered at f0, bw_base) whose SD
%      is 1e-4 times the SD of that band-filtered signal (-80 dB), which keeps
%      the analytic signal away from exact zeros;
%   3. takes the Hilbert transform and computes the unwrapped phase, the
%      instantaneous frequency (first difference of the phase times
%      fs/(2*pi)) and the envelope (modulus).
%   The dither is relative, so the outputs are scale-invariant: c*sig gives
%   c*amp_avg and the same phase_avg and freq_avg (for the same random
%   stream); its amplitude bias is about 1e-4 relative. phase_est_tfp is the
%   same method with the band, the perturbation ranges and the dither level as
%   inputs. Typical use: phase and envelope of an EEG rhythm (e.g. alpha,
%   f0 = 10 Hz, bw_base = 4 Hz) or of an EMG/ERP band for phase locking
%   analyses (pw_plv, tc_plv).
%
% Syntax:
%   [phase_avg, freq_avg, amp_avg, analytic_sig_avg] = phase_est(sig, fs, f0, bw_base)
%   [phase_avg, freq_avg, amp_avg, analytic_sig_avg] = phase_est(sig, fs, f0, bw_base, pertnum)
%
% Inputs:
%   sig: Single-channel signal, a vector (1 x N or N x 1; a column is used as
%       a row). A matrix or a scalar is rejected (call phase_est once per
%       channel). Any amplitude unit.
%   fs: Sampling frequency (Hz).
%   f0: Center frequency of the pass band (Hz).
%   bw_base: Bandwidth of the pass band (Hz): the null-to-null width of the
%       bp_filter_complex_ma pass band; the -3 dB width is about bw_base/5.
%   pertnum (optional): Number of perturbations (positive integer).
%       Default: 100. Give [] for the default.
%
% Outputs:
%   phase_avg: Average unwrapped instantaneous phase (rad), 1 x N.
%   freq_avg: Average instantaneous frequency (Hz), 1 x N; the first sample
%       is 0 (the phase difference is padded at the start).
%   amp_avg: Average instantaneous envelope (units of sig), 1 x N.
%   analytic_sig_avg: Average analytic signal (complex; units of sig), 1 x N.
%
% Requirements:
%   Signal Processing Toolbox (hilbert)
%
% Notes:
%   - The random draws use randn and rand (seed with rng for reproducible
%     results; the Python port uses the same streams through oset._compat).
%   - An all-zero band signal gets no dither: its amplitude, phase and
%     frequency are zero.
%   - The phase is averaged after unwrapping; the average envelope is not the
%     envelope of the average analytic signal.
%
% Example:
%   % Alpha-band phase and envelope of a 10 Hz rhythm in noise (fs = 250 Hz)
%   fs = 250; t = (0 : 10*fs - 1)/fs;
%   x = sin(2*pi*10*t) + 0.5*randn(size(t));
%   [ph, fr, amp] = phase_est(x, fs, 10, 4, 50);
%   plot(t, amp); xlabel('time (s)'); ylabel('alpha envelope');
%
% Source:
%   Adapted from the ERP_Connectivity_EMG_Analysis toolbox (Esmaeil Seraj
%      and Karthiga Mahalingam, 2018;
%      https://github.com/EsiSeraj/ERP_Connectivity_EMG_Analysis; user
%      guide: E. Seraj and K. Mahalingam, arXiv:1907.02862). Migrated into
%      OSET in 2026 with these changes: calls bp_filter_complex_ma (it had a
%      local copy of BPFilter5); typos that made every call with pertnum
%      fail fixed; averages along the perturbations (pertnum = 1 gave
%      scalars); the dither SD is relative to the SD of the band-filtered
%      signal (it was an absolute level); Python port. Details under
%      Revision History.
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
%
% Revision History:
%   2018: First release (ERP_Connectivity_EMG_Analysis toolbox)
%   2026: Included in OSET; bp_filter_complex_ma instead of the local copy of
%       BPFilter5 (identical). Fixed typos that made every call with pertnum
%       fail (iscalar; pertnum assigned the varargin cell). Averages over the
%       perturbations along dimension 1 (pertnum = 1 gave scalars). Accepts a
%       column vector; a matrix or a scalar raises phase_est:signal.
%   2026: The dither SD is 1e-4 times the SD of the band-filtered signal (it
%       was the absolute level 1e-4, so at a signal scale of 1e-5 the
%       amplitude was about 12 times too large).
%
% Authors:
%   Esmaeil Seraj, Karthiga Mahalingam, 2018
%   Reza Sameni, 2026: OSET update
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Inputs: pertnum defaults to 100; the signal must be a single channel
if nargin < 4
    error('***wrong number of input arguments. Refer to Manual for details***')
elseif nargin == 4
    pertnum = 100;
elseif nargin > 4
    if size(varargin, 2) ~= 1
        error('***an empty bracket [] Must be assigned to not-specified values***')
    else
        if isempty(varargin{1})
            pertnum = 100;
        else
            if isscalar(varargin{1})
                pertnum = varargin{1};
            else
                error('***number of perturbations must be a positive scalar***')
            end
        end
    end
end
if isscalar(sig) || ~isvector(sig)
    error('phase_est:signal', ...
        '***input signal has to be a single-channel vector (1 x N or N x 1)***')
end
sig = sig(:)'; % a column vector is used as a row (as in phase_est_tfp)
if (~(isscalar(fs) && isscalar(f0) && isscalar(bw_base)))
    error('***fs, f0 and bw (bandwidth) values have to be scalars***')
end

% TFP settings: filter order and perturbation ranges (fixed here; inputs of phase_est_tfp)
order = 6;              % filter order
bw_base_dev = 0.1;      % bandwidth perturbation range (Hz), bw_base + U(0, 0.1)
f0_dev = 1e-6;          % center frequency perturbation range (Hz), f0 + U(-1e-6, 1e-6)
dither_std = 1e-4;      % dither SD relative to the band signal's SD (-80 dB)

% Monte Carlo over pertnum perturbed band-pass filters
analytic_sig = zeros(pertnum, length(sig));
phase = zeros(pertnum, length(sig));
freq = zeros(pertnum, length(sig));
amp = zeros(pertnum, length(sig));
for k=1:pertnum
    % Random draws of this perturbation, in this order (randn, rand, rand; the Python port matches it):
    % narrowband dither (white noise in the nominal band), bandwidth, center frequency
    dither_narrow_band = bp_filter_complex_ma(randn(1, length(sig)), f0/fs, bw_base/fs, order);
    bw = bw_base + bw_base_dev*rand;
    f = f0 + f0_dev*(2*rand - 1);

    % Analytic signal of the perturbed band; the dither, scaled to 1e-4 of the band SD, keeps it away from exact zeros
    band_sig = bp_filter_complex_ma(sig , f/fs, bw/fs, order);
    analytic_sig(k, :) = hilbert( band_sig +...
        dither_std*std(band_sig)*dither_narrow_band/std(dither_narrow_band)); % relative dither

    % Instantaneous phase (unwrapped), frequency (first difference, first sample 0) and envelope
    phase(k, :) = unwrap(atan2(imag(analytic_sig(k, :)), real(analytic_sig(k, :))));
    freq(k, :) = fs*diff([phase(k, 1) phase(k, :)])/(2*pi);
    amp(k, :) = abs(real(analytic_sig(k, :)) + 1i*imag(analytic_sig(k, :)));
end
analytic_sig_avg = mean(analytic_sig, 1); % average over the perturbations (dimension 1, also for pertnum = 1)
phase_avg = mean(phase, 1);
freq_avg = mean(freq, 1);
amp_avg = mean(amp, 1);

end
