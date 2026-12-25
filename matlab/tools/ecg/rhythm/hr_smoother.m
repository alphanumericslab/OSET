function y = hr_smoother(x, ExcludedHR, wlen, varargin)
% hr_smoother - Heart rate series smoothing: replaces outliers by the local median.
%
%   Samples of a heart rate (or RR interval) series that deviate from a global
%   reference level, by default the median of the whole series, by ExcludedHR
%   or more are treated as outliers, typically caused by missed or false
%   R-peaks. Each outlier is replaced by the median of the original series
%   over +/-wlen samples around it (the window is shortened at the edges).
%   The other samples are left unchanged. Since the medians are taken over the
%   original series, the result does not depend on the order of replacement;
%   wlen should be large enough for the outliers to be a minority within the
%   window. hr_smoother_conditional instead compares each sample with its own
%   local median, which follows slow heart rate trends.
%
% Syntax:
%   y = hr_smoother(x, ExcludedHR, wlen)
%   y = hr_smoother(x, ExcludedHR, wlen, RefLevel)
%
% Inputs:
%   x: Heart rate series (vector, row or column), e.g. beat-to-beat heart rate
%       in BPM.
%   ExcludedHR: Deviation from the reference level at or beyond which a
%       sample is replaced (same units as x).
%   wlen: Half-length of the median window (samples of x).
%   RefLevel (optional): Reference level (same units as x). Default (or []):
%       median(x).
%
% Outputs:
%   y: Smoothed heart rate series, same size as x.
%
% Example:
%   hr = 72*ones(1, 60); hr([10 30]) = [140 35];   % two spurious beats
%   y = hr_smoother(hr, 20, 3);                      % both replaced by 72
%
% Revision History:
%   2010: First release
%   2026: Renamed from HRSmoother (snake_case); HRSmoother remains as a
%       deprecated wrapper.
%
% Authors:
%   Reza Sameni, 2010
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Reference level: user-given or the median of the whole series
if nargin > 3 && ~isempty(varargin{1})
    med = varargin{1};
else
    med = median(x);
end

% Outliers: samples at least ExcludedHR away from the reference level; each
% one is replaced by the median of the original series around it
N = length(x);
I = find(abs(x - med) >= ExcludedHR);
y = x;
for j = 1 : length(I)
    index = max(I(j) - wlen, 1) : min(I(j) + wlen, N);
    y(I(j)) = median(x(index));
end
end
