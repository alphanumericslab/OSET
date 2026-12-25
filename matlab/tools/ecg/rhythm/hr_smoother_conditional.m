function y = hr_smoother_conditional(x, FilterHR, wlen, varargin)
% hr_smoother_conditional - Conditional heart rate series smoothing: replaces the samples that
%   deviate from their local median by the local median (or NaN).
%
%   A running median of the heart rate (or RR interval) series over +/-wlen
%   samples (shortened at the edges) gives a local reference that follows slow
%   heart rate changes but ignores isolated spikes from missed or false
%   R-peaks. Samples whose absolute deviation from their local median is
%   FilterHR or more are outliers: they are replaced by the local median
%   ('normal' mode), or set to NaN ('nan' mode) to be discarded or
%   interpolated later. The other samples are left unchanged. Unlike
%   hr_smoother, which compares all samples with one global reference level,
%   the test is local and suits non-stationary rhythms (e.g. exercise).
%
% Syntax:
%   y = hr_smoother_conditional(x, FilterHR, wlen)
%   y = hr_smoother_conditional(x, FilterHR, wlen, mode)
%
% Inputs:
%   x: Heart rate series (vector, row or column), e.g. beat-to-beat heart rate
%       in BPM.
%   FilterHR: Deviation from the local median at or beyond which a sample is
%       replaced (same units as x).
%   wlen: Half-length of the median window (samples of x).
%   mode (optional): 'normal' (default, or []) replaces the outliers by the
%       local median; 'nan' replaces them by NaN. Any other value leaves x
%       unchanged.
%
% Outputs:
%   y: Smoothed heart rate series (same size and units as x).
%
% Example:
%   hr = 72*ones(1, 60); hr([10 30]) = [140 35];    % two spurious beats
%   y = hr_smoother_conditional(hr, 20, 3);          % both replaced by 72
%   y = hr_smoother_conditional(hr, 20, 3, 'nan');   % both set to NaN
%
% Revision History:
%   2010: First release
%   2019: Code simplification
%   2026: Renamed from HRSmoother2 (snake_case); HRSmoother2 remains as a
%       deprecated wrapper. Column vectors are accepted (only rows were).
%
% Authors:
%   Reza Sameni, 2010-2019
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin > 3 && ~isempty(varargin{1})
    mode = varargin{1};
else
    mode = 'normal';
end

% Running median over +/-wlen samples: the local reference level
T = length(x);
x_med = zeros(size(x)); % row or column input
for j = 1 : T
    index = max(j - wlen, 1) : min(j + wlen, T);
    x_med(j) = median(x(index));
end

% Outliers: samples at least FilterHR away from their local median
y = x;
J = find(abs(x - x_med) >= FilterHR);
if strcmp(mode, 'normal')
    y(J) = x_med(J);
elseif strcmp(mode, 'nan')
    y(J) = nan;
end
end
