function [phase_avg, freq_avg, amp_avg] = phase_est_tfp(x1, fs, varargin)
% phase_est_tfp - Instantaneous phase, frequency and amplitude of a signal in one band by the transfer function perturbation (TFP) method.
%
%   The instantaneous phase of a narrowband signal, the angle of its analytic
%   signal, depends on the band-pass filter used to isolate the band and on
%   the background noise, and is unreliable where the envelope is low (the
%   analytic signal passes near zero). The TFP method treats the phase as a
%   Monte Carlo estimate [2]: the signal is filtered by pertnum band-pass
%   filters (bp_filter_complex_ma, zero-phase, order 6) with randomly perturbed center
%   frequency (f0 + f0_dev*U(-1, 1)) and bandwidth (bw_base +
%   bw_base_dev*U(0, 1)), a narrowband dither (white noise filtered in the
%   nominal band, SD dither_std times the SD of the band signal) is added to
%   keep the analytic signal away from exact zeros, and the unwrapped phase,
%   instantaneous frequency (first difference of the phase times fs/(2*pi))
%   and amplitude (modulus) of the analytic signals (Hilbert transform) are
%   averaged over the perturbations. The spread over the perturbations
%   reflects how much the phase depends on the filter; averaging removes
%   phase jumps that are artefacts of a single filter. phase_est is the same
%   method with the perturbation ranges and dither level fixed.
%
% Syntax:
%   [phase, freq, amp] = phase_est_tfp(x, fs)
%   [phase, freq, amp] = phase_est_tfp(x, fs, f0, bw_base, f0_dev, bw_base_dev, dither_std, pertnum)
%
% Inputs:
%   x: Single-channel signal, a vector (any orientation; used as a row; any
%       amplitude unit).
%   fs: Sampling frequency (Hz).
%   f0 (optional): Center frequency of the band (Hz). Default: 10.
%   bw_base (optional): Bandwidth (Hz): the null-to-null width of the
%       bp_filter_complex_ma pass band (moving averages of round(2*fs/bw_base)
%       samples); the -3 dB width is about bw_base/5 (4 Hz: about f0 +/- 0.4
%       Hz). Default: 4.
%   f0_dev (optional): Center frequency perturbation range (Hz): f0 + f0_dev*U(-1, 1).
%       Default: 1e-6.
%   bw_base_dev (optional): Bandwidth perturbation range (Hz): bw_base +
%       bw_base_dev*U(0, 1). Default: 0.1.
%   dither_std (optional): Dither level relative to the band signal: the SD
%       of the narrowband dither is dither_std times the SD of the
%       band-filtered x (dimensionless). Default: 1e-4 (-80 dB: keeps the
%       analytic signal away from exact zeros, where the phase is undefined,
%       with an amplitude bias of about 1e-4 relative).
%   pertnum (optional): Number of perturbed filters. Default: 100.
%   The optional inputs are given all six or none; give [] for a default.
%
% Outputs:
%   phase: Average unwrapped instantaneous phase (rad), 1 x N.
%   freq: Average instantaneous frequency (Hz), 1 x N; the first sample is 0.
%   amp: Average instantaneous amplitude (units of x), 1 x N.
%
% Requirements:
%   Signal Processing Toolbox (hilbert)
%
% Notes:
%   - The dither is relative, so the outputs are scale-invariant: c*x gives
%     c*amp and the same phase and freq (for the same random stream). An
%     all-zero band signal gets no dither (zero amplitude, phase and
%     frequency).
%   - The random draws use randn and rand (seed with rng for reproducible
%     results; the Python port uses the same streams through oset._compat).
%
% Example:
%   % Alpha-band phase and amplitude of an EEG-like signal (fs = 173.61 Hz)
%   fs = 173.61; t = (0 : 20*fs - 1)/fs;
%   x = 30*sin(2*pi*10*t + 0.3*sin(2*pi*0.2*t)) + 20*randn(size(t));
%   [ph, fr, amp] = phase_est_tfp(x, fs, 10, 4, [], [], [], 50);
%   plot(t, fr); xlabel('time (s)'); ylabel('alpha instantaneous frequency (Hz)');
%
% Source:
%   Adapted from the Cerebral Signal Phase Analysis toolbox (Esmaeil Seraj
%      and Reza Sameni, 2012-2017; user guide: E. Seraj, arXiv:1610.02249),
%      where it was named Phase_Ex_TFP. Migrated into OSET in 2026 with
%      these changes: snake_case name (Phase_Ex_TFP remains as a deprecated
%      MATLAB wrapper), Python port; calls bp_filter_complex_ma (formerly
%      BPFilter5); averages over the perturbations along dimension 1
%      (pertnum = 1 gave scalars); dither_std is relative to the SD of the
%      band-filtered signal (it was an absolute level). Details under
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
%   [3] E. Seraj, "Cerebral Signal Instantaneous Parameters Estimation MATLAB
%       Toolbox - User Guide Version 2.3," arXiv:1610.02249, 2016.
%       https://arxiv.org/abs/1610.02249
%
% Revision History:
%   2012: First release (Phase_Ex_TFP)
%   2026: Renamed from Phase_Ex_TFP (snake_case); Phase_Ex_TFP remains as a
%       deprecated wrapper. Calls bp_filter_complex_ma (formerly BPFilter5).
%       Averages over the perturbations along dimension 1 (pertnum = 1 gave
%       scalars).
%   2026: dither_std is relative to the SD of the band-filtered signal (it was
%       an absolute level, so at a signal scale of 1e-5 the amplitude was
%       about 12 times too large).
%
% Authors:
%   Esmaeil Seraj and Reza Sameni, 2012-2017
%   Reza Sameni, 2026: OSET update
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Inputs: defaults for the band (alpha), the perturbations and the dither
x1 = x1(:)';
if nargin<2
    error('***At Least the Sampling Frequency (Fs) Have to Be Specified***')
elseif nargin==2
    f0 = 10;
    bw_base = 4;
    f0_dev = 1e-6;
    bw_base_dev = 0.1;
    dither_std = 1e-4;
    pertnum = 100;
elseif nargin>2
    if nargin~=8
        error('***Wrong Number of Input Arguments: An Empty Bracket [] Must be Used for the Values NOT Being Specified***')
    end
    if isempty(varargin{1})
        f0 = 10;
    else
        f0 = varargin{1};
    end
    if isempty(varargin{2})
        bw_base = 4;
    else
        bw_base = varargin{2};
    end
    if isempty(varargin{3})
        f0_dev = 1e-6;
    else
        f0_dev = varargin{3};
    end
    if isempty(varargin{4})
        bw_base_dev = 0.1;
    else
        bw_base_dev = varargin{4};
    end
    if isempty(varargin{5})
        dither_std = 1e-4;
    else
        dither_std = varargin{5};
    end
    if isempty(varargin{6})
        pertnum = 100;
    else
        pertnum = varargin{6};
    end
end

% Monte Carlo over pertnum perturbed band-pass filters
order = 6;              % filter order
analytic_sig = zeros(pertnum, length(x1));
phase = zeros(pertnum, length(x1));
freq = zeros(pertnum, length(x1));
amp = zeros(pertnum, length(x1));
bw = zeros(1, pertnum);
f = zeros(1, pertnum);
for k=1:pertnum
    % Random draws of this perturbation, in this order (randn, rand, rand; the Python port matches it):
    % narrowband dither (white noise in the nominal band), bandwidth, center frequency
    dither_narrow_band = bp_filter_complex_ma(randn(1, length(x1)), f0/fs, bw_base/fs, order);
    bw(k) = bw_base + bw_base_dev*rand;
    f(k) = f0 + f0_dev*(2*rand - 1);

    % Analytic signal of the perturbed band; the dither, scaled to dither_std times the band SD,
    % keeps it away from exact zeros
    band_sig = bp_filter_complex_ma(x1 , f(k)/fs, bw(k)/fs, order);
    analytic_sig(k, :) = hilbert( band_sig +...
        dither_std*std(band_sig)*dither_narrow_band/std(dither_narrow_band)); % relative dither

    % Instantaneous phase (unwrapped), frequency (first difference, first sample 0) and amplitude
    phase(k, :) = unwrap(atan2(imag(analytic_sig(k, :)), real(analytic_sig(k, :))));
    freq(k, :) = fs*diff([phase(k, 1) phase(k, :)])/(2*pi);
    amp(k, :) = abs(real(analytic_sig(k, :)) + 1i*imag(analytic_sig(k, :)));
end
% analytic_sig_avg = mean(analytic_sig);
phase_avg = mean(phase, 1); % average over the perturbations (dimension 1, also for pertnum = 1)
freq_avg = mean(freq, 1);
amp_avg = mean(amp, 1);

end
