function y = TrimmedFilter(x, type, L, varargin)
% TrimmedFilter - Deprecated: use trimmed_filter instead:
%   TrimmedFilter(x, 'mean' | 'median', L)  ->  trimmed_filter(x, type, L)
%   TrimmedFilter(x, 'trmean', L, k)        ->  trimmed_filter(x, 'trmean', L, k)
%   TrimmedFilter(x, 'wmedian', L, k, h)    ->  trimmed_filter(x, 'wmedian', L, k, h)
%   TrimmedFilter(x, 'atrmean', L, k, l)    ->  trimmed_filter(x, 'trmean', L, k) when k == l
%   (the asymmetric trimmed mean, k ~= l, has no replacement). The output is a column vector.
%
% Revision History:
%   2008: First release (MEX)
%   2023: Deprecated; replaced by trimmed_filter
%   2026: Calls trimmed_filter (pure MATLAB) instead of raising an error
%
% Legacy help:
%  y = TrimmedFilter(x,type,L,k,h),
%  y = TrimmedFilter(x,type,L,k,l,h),
% 
%  A moving average, median, or trimmed mean filter.
% 
%  inputs:
% 	 x: input vector. x should be in 'double' format.
%    type:
%       'mean': a moving average
%       'median': a moving median
%       'trmean': trimmed-mean filter
%       'atrmean': asymmetric trimmed-mean filter
%       'wmedian': weighted median filter
% 	 L: moving window length (in samples)
% 	 k: for a trimmed filter, k is the number of samples excluded from
%       both sides of the probability density function in the window of
%       length L, before calculating the moving average. By default k = 0
%       which reduces to a moving average filter. For an asymmetric
%       trimmed-mean filter k is the number of samples excluded from the
%       beginning (lower side) of the probability density function.
%    l: for an asymmetric trimmed-mean filter, l is the number of samples
%       excluded from the end (upper side) of the probability density
%       function.
%    h: weighting window of length L, used for 'wmedian'. If k or l are 
%       non-zero, the probability density function of each window is
%       truncated by k and l samples from either side before calculating
%       the weighted median.
% 
%  output:
% 	 y: output column vector
% 
% 
% 	 Open Source ECG Toolbox, version 2.0, December 2008
% 	 Reza Sameni, 2008
% 	 Sharif University of Technology, Tehran, Iran -- GIPSA-Lab, INPG, Grenoble, France
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

warning('TrimmedFilter has been deprecated. Use trimmed_filter instead.');
k = 0; l = []; h = [];
if numel(varargin) >= 1 && ~isempty(varargin{1}), k = varargin{1}; end
switch lower(type)
    case {'mean', 'median'}
        y = trimmed_filter(x, lower(type), L);
    case 'trmean'
        y = trimmed_filter(x, 'trmean', L, k);
    case 'atrmean'
        if numel(varargin) >= 2, l = varargin{2}; end
        if ~isempty(l) && l ~= k
            error('TrimmedFilter:asymmetric', 'The asymmetric trimmed-mean filter (k ~= l) has no replacement in trimmed_filter.');
        end
        y = trimmed_filter(x, 'trmean', L, k);
    case 'wmedian'
        if numel(varargin) == 2
            h = varargin{2};
        elseif numel(varargin) >= 3
            l = varargin{2}; h = varargin{3};
            if l ~= k
                error('TrimmedFilter:asymmetric', 'Asymmetric truncation (k ~= l) has no replacement in trimmed_filter.');
            end
        end
        y = trimmed_filter(x, 'wmedian', L, k, h);
    otherwise
        error('TrimmedFilter:type', 'Unknown filter type %s', type);
end
y = y(:);
