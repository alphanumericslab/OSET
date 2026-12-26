function y = lp_filter_zero_phase(x, fc, varargin)
% lp_filter_zero_phase - Second-order zero-phase Lowpass filter.
%
%   Filters each channel forward and backward (filtfilt) with the first-order
%   recursive lowpass filter
%       H(z) = (1 - alpha) / (1 - alpha z^-1),
%   which has unit gain at DC. The forward-backward pass cancels the phase and
%   squares the magnitude, giving a zero-phase second-order response
%       |H(f)|^2 = (1 - alpha)^2 / (1 - 2 alpha cos(2 pi f) + alpha^2).
%   The pole alpha is obtained in closed form from |H(fc)|^2 = 1/sqrt(2), i.e.
%   -3 dB amplitude attenuation of the overall (forward-backward) filter at
%   fc; it is the smaller root of the resulting quadratic in alpha, which lies
%   inside the unit circle. Typical uses are smoothing of slow trends and
%   baseline wander estimation (e.g. fc = 0.7 Hz / fs for the ECG baseline).
%
% Syntax:
%   y = lp_filter_zero_phase(x, fc)
%   y = lp_filter_zero_phase(x, fc, 'free-alias', true)
%
% Inputs:
%   x: Vector or matrix of input data (channels x samples). A vector in any
%       orientation is one channel, filtered along its length. Any
%       amplitude unit.
%   fc: -3dB cut-off frequency normalized by the sampling frequency (cut-off in Hz / fs),
%       smaller than 1; the valid range is 0 < fc <= 0.5 (see Notes).
%   'free-alias' (name-value, optional): true to accept fc > 0.5 without a
%       warning (default false).
%
% Outputs:
%   y: Filtered data, same size as x. Units of x.
%
% Requirements:
%   Signal Processing Toolbox (filtfilt)
%
% Notes:
%   - The response depends on fc only through cos(2*pi*fc), so a cut-off
%     0.5 < fc < 1 above the Nyquist frequency aliases: the filter is the one
%     designed for 1 - fc. Such an fc gives the warning
%     lp_filter_zero_phase:alias unless 'free-alias' is true.
%
% References:
%   Mitra SK. Digital Signal Processing (4th ed.). New York, NY: McGraw-Hill,
%   2010.
%
% Revision History:
%   2006: First release
%   2023: Renamed from deprecated version LPFilter()
%   2026: Warning for fc > 0.5 (aliased cut-off), suppressed by 'free-alias'
%   2026 (v5.1.0): Help: a vector in any orientation is one channel and the
%       output has its orientation (no change here; the Python version raised an
%       error for a column).
%
% Authors:
%   Reza Sameni, 2006-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

free_alias = false; % Default: warn when fc is above the Nyquist frequency
if mod(numel(varargin), 2) ~= 0
    error('lp_filter_zero_phase:options', 'Options must be name-value pairs');
end
for i = 1 : 2 : numel(varargin)
    if any(strcmpi(varargin{i}, {'free-alias', 'free_alias'}))
        free_alias = logical(varargin{i + 1});
    else
        error('lp_filter_zero_phase:options', 'Unknown option ''%s''', string(varargin{i}));
    end
end

if fc >= 1
    error('fc should be smaller than 1');
end
if fc > 0.5 && ~free_alias
    % cos(2*pi*fc) = cos(2*pi*(1 - fc)): the cut-off aliases to 1 - fc
    warning('lp_filter_zero_phase:alias', ...
        'fc = %g is above the Nyquist frequency 0.5: the filter equals the one for fc = %g (aliasing). Set ''free-alias'' to true to accept it.', fc, 1 - fc);
end

k = 1/sqrt(2.0); % Cut-off value of 1/sqrt(2)=0.7071 or -3dB amplitude attenuation (of the forward-backward filter)
% Pole of the first-order section from (1 - alpha)^2 = k (1 - 2 alpha cos(2 pi fc) + alpha^2)
alpha = (1 - k*cos(2*pi*fc) - sqrt(2*k*(1 - cos(2*pi*fc)) - k^2*sin(2*pi*fc)^2)) / (1 - k); % analytically derived. See ref. Mitra (2010)
y = filtfilt(1 - alpha, [1, -alpha], x')';
