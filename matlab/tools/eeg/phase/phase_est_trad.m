function [phase, inst_freq, amp] = phase_est_trad(x1, fs, varargin)
% phase_est_trad - Instantaneous phase, frequency and amplitude of a signal in 1-Hz-spaced narrow bands (1 to max_f Hz) by the conventional analytic-signal approach.
%
%   This is the conventional (unperturbed) estimator that the Z-PPP and TFP
%   methods are compared with [1, 2]: a bank of narrowband filters followed by
%   the analytic signal of each band. For each k = 1, 2, ..., max_f Hz:
%   1. the signal is demodulated from k Hz to 0 Hz (multiplication by
%      exp(-j*2*pi*k*t));
%   2. it is lowpass filtered by a linear-phase Parks-McClellan FIR filter
%      (passband 0 to WS/2 Hz with 0.1 dB ripple, stopband from WS Hz with
%      60 dB attenuation), i.e. the band k +/- WS/2 Hz is kept; the filter
%      delay (half its even order) is compensated, so the phase has no lag;
%   3. it is modulated back to k Hz; twice its real part is the real
%      band-limited signal around k Hz, whose Hilbert transform gives the
%      analytic signal of the band;
%   4. the amplitude is the modulus, the phase the unwrapped angle, and the
%      instantaneous frequency fs/(2*pi) times the first difference of the
%      phase.
%   With the default WS = 1 Hz adjacent bands touch, so the rows tile 0.5 to
%   max_f + 0.5 Hz. Typical use: time-frequency phase maps of EEG rhythms
%   (delta to beta) and the inputs of phase_features_single_ch,
%   phase_features_multi_ch and plv_raw_sig ('Trad').
%
% Syntax:
%   [phase, inst_freq, amp] = phase_est_trad(x, fs)
%   [phase, inst_freq, amp] = phase_est_trad(x, fs, WS, max_f, ndft)
%
% Inputs:
%   x: Single-channel signal, a vector (any orientation; used as a row), N samples
%       (any amplitude unit).
%   fs: Sampling frequency (Hz).
%   WS (optional): Stopband edge (Hz) of the lowpass filter; its passband
%       edge is WS/2, so each band is k +/- WS/2 Hz. Default: 1 (adjacent
%       1-Hz bands touch).
%   max_f (optional): Highest band (Hz, integer); max_f + WS must be below
%       fs/2. Default: 30.
%   ndft (optional): Ignored, kept for compatibility (the bands were the
%       nearest of ndft frequency bins over [0, fs/2); they are exactly
%       1, 2, ..., max_f Hz). Default: 100.
%   The optional inputs are given all three or none; give [] for a default.
%
% Outputs:
%   phase: Unwrapped instantaneous phase (rad), max_f x N: row k is the band at k Hz.
%   inst_freq: Instantaneous frequency (Hz), max_f x N; the last column is 0.
%   amp: Instantaneous amplitude (units of x), max_f x N.
%
% Requirements:
%   Signal Processing Toolbox (firpmord, firpm, hilbert)
%
% Notes:
%   - The filter is long for narrow bands: about 5.4*fs/WS taps (e.g. 1359
%     taps at fs = 250 Hz and WS = 1 Hz), so the first and last ~2.7/WS
%     seconds of the outputs are affected by the filter transients.
%   - max_f + WS >= fs/2 raises the error phase_est_trad:max_f.
%
% Example:
%   % Phase and amplitude of a 10 Hz alpha rhythm, read from row 10 (fs = 250 Hz)
%   fs = 250; t = (0 : 20*fs - 1)/fs;
%   x = 2*cos(2*pi*10*t + 0.4) + 0.2*randn(size(t));
%   [ph, f_inst, amp] = phase_est_trad(x, fs, 1, 12, []);
%   plot(t, amp(10, :)); xlabel('time (s)'); ylabel('10 Hz amplitude');
%
% Source:
%   Adapted from the Cerebral Signal Phase Analysis toolbox (Esmaeil Seraj
%      and Reza Sameni, 2012-2017; user guide: E. Seraj, arXiv:1610.02249),
%      where it was named Phase_Ex_Trad. Migrated into OSET in 2026 with
%      these changes: snake_case name (Phase_Ex_Trad remains as a deprecated
%      MATLAB wrapper), Python port; no elapsed-time printouts; the band
%      filter is a lowpass FIR filter (passband WS/2 Hz, stopband WS Hz)
%      whose delay is compensated (it was a bandpass filter from 0.2*WS to
%      0.8*WS Hz with an uncompensated delay); the bands are exactly 1, ...,
%      max_f Hz (ndft is ignored) and the amplitude is that of the band (it
%      was half of it). Details under Revision History.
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
%   2012: First release (Phase_Ex_Trad)
%   2026: Renamed from Phase_Ex_Trad (snake_case); Phase_Ex_Trad remains as a
%       deprecated wrapper. Removed the elapsed-time printouts.
%   2026: The band filter is a lowpass FIR filter (passband WS/2 Hz, stopband
%       WS Hz); the band edges linspace(0, WS, 6) made it a bandpass filter
%       from 0.2*WS to 0.8*WS Hz, so row k held about k + WS/2 Hz, and firpm
%       did not converge for WS = 1 Hz. The bands are exactly 1, ..., max_f Hz
%       (they were the nearest of ndft bins: 1.25, 2.5, ... Hz at fs = 250 Hz);
%       the filter delay (half its order) is compensated (the phase lagged by
%       it); the amplitude is that of the band (it was half of it).
%
% Authors:
%   Esmaeil Seraj and Reza Sameni, 2012-2017
%   Reza Sameni, 2026: OSET update
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Inputs: defaults WS = 1 Hz and max_f = 30 Hz; the bands must stay below fs/2
x1 = x1(:)';
if nargin<2
    error('***At Least the Sampling Frequency (Fs) Have to Be Specified***')
elseif nargin==2
    WS = 1;
    max_f = 30;
elseif nargin>2
    if nargin~=5
        error('***An Empty Bracket [] Must be Used for the Values NOT Being Specified***')
    end
    if isempty(varargin{1})
        WS = 1;
    else
        WS = varargin{1};
    end
    if isempty(varargin{2})
        max_f = 30;
    else
        max_f = varargin{2};
    end
    % varargin{3} (ndft) is ignored: the bands are exactly 1, ..., max_f Hz
end
if max_f + WS >= fs/2
    error('phase_est_trad:max_f', 'max_f + WS (%g Hz) must be below fs/2 (%g Hz).', max_f + WS, fs/2);
end

% Prototype lowpass filter (Parks-McClellan, linear phase): passband [0, WS/2] Hz, stopband [WS, fs/2] Hz;
% firpmord converts the ripple specifications to the order and weights
rp = 0.1; % passband ripple (dB)
rs = 60; % stopband attenuation (dB)
dev = [(10^(rp/20)-1)/(10^(rp/20)+1) 10^(-rs/20)];
[n, fo, ao, w] = firpmord([WS/2 WS], [1 0], dev, fs);
n = n + mod(n, 2); % even order: a delay of exactly n/2 samples
b = firpm(n, fo, ao, w);
delay = n/2;

% Filter bank: demodulate each band k Hz to 0 Hz, lowpass, modulate back, analytic signal
N = length(x1);
t = 0 : N-1;
amp = zeros(max_f, N);
phase = zeros(max_f, N);
for k = 1 : max_f
    xx1 = exp(-1j*2*pi*k/fs*t).*x1; % the band at k Hz shifted to 0 Hz

    % Causal FIR filtering, then a shift by the group delay n/2 (zero-padded tail) for a zero-lag output
    yy1 = filter(b, 1, [xx1, zeros(1, delay)]);
    yy1 = yy1(delay+1 : end); % filter delay compensated

    x1_band = 2*real(exp(1j*2*pi*k/fs*t).*yy1); % real band-limited signal around k Hz (2*: both spectral halves)
    x1_analytic = hilbert(x1_band);

    % Envelope and unwrapped phase of the band
    amp(k, :) = abs(x1_analytic);
    phase(k, :) = unwrap(atan2(imag(x1_analytic), real(x1_analytic)));
end
% Instantaneous frequency (Hz): first difference of the phase along time, last column 0
inst_freq = diff(phase, [], 2);
inst_freq = [inst_freq, zeros(max_f, 1)];
inst_freq = fs*inst_freq/2/pi;


end
