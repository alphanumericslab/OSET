function [index, rank] = sqi_negentropy(x, varargin)
% sqi_negentropy - Signal quality index based on negentropy estimation.
%
%   Negentropy, the entropy of a Gaussian of the same variance minus the
%   entropy of the signal, is zero for Gaussian data and positive otherwise;
%   it measures the non-Gaussianity of the amplitude distribution. An ECG
%   channel is strongly non-Gaussian (sparse, spiky R peaks over a quiet
%   baseline), whereas broadband noise is close to Gaussian, so a larger
%   index indicates a channel richer in cardiac activity. Each channel is
%   made zero-mean and unit-variance, then one of the approximations of
%   Hyvarinen et al. (2001, Chapter 5) is evaluated with sample averages E{.}:
%     - 'J' (eq. 5.35): E{x^3}^2/12 + kurt(x)^2/48, kurt the excess kurtosis
%       (0 for Gaussian data), estimated as E{x^4}/E{x^2}^2 - 3;
%     - 'Ja' (eq. 5.47): k1*E{x*exp(-x^2/2)}^2 + k2a*(E{|x|} - sqrt(2/pi))^2,
%       k1 = 36/(8*sqrt(3) - 9), k2a = 1/(2 - 6/pi);
%     - 'Jb' (eq. 5.48, default): k1*E{x*exp(-x^2/2)}^2 +
%       k2b*(E{exp(-x^2/2)} - sqrt(1/2))^2, k2b = 24/(16*sqrt(3) - 27).
%   'Ja' and 'Jb' use non-polynomial functions that are more robust to
%   outliers than the moment-based 'J'. A channel whose index is undefined
%   (a constant channel, e.g. all zeros, or a channel containing a NaN
%   sample) gets a NaN index and is ranked last in either ranking mode.
%
% Syntax:
%   [index, rank] = sqi_negentropy(x)
%   [index, rank] = sqi_negentropy(x, ranking_mode, method)
%
% Inputs:
%   x: Multichannel signal (channels x samples; any amplitude unit: the index
%       does not depend on it).
%   ranking_mode (optional): 'ascend' or 'descend' order of rank.
%       Default: 'ascend'.
%   method (optional): Negentropy approximation 'J', 'Ja' or 'Jb'.
%       Default: 'Jb'.
%
% Outputs:
%   index: Negentropy estimate of each channel (channels x 1, unitless); NaN
%       for a constant channel or a channel with a NaN sample.
%   rank: Channel numbers sorted by index in ranking_mode (channels x 1),
%       the channels with a NaN index last.
%
% References:
%   A. Hyvarinen, J. Karhunen, and E. Oja, Independent Component Analysis.
%   Wiley-Interscience, 2001, Chapter 5.
%
% Revision History:
%   2008: First release
%   2023: Corrected negentropy definition according to the reference and
%       renamed from deprecated version ChannelIndex4 and added sorting mode
%   2026: The 'J' method uses the excess kurtosis (kurtosis - 3), as in eq.
%       (5.35) of the reference; it used the plain kurtosis (3 for Gaussian
%       data). Computed directly (no Statistics Toolbox dependency). The
%       method argument is documented.
%   2026 (v5.1.0): A channel whose index is undefined (zero variance, e.g.
%       an all-zero channel, or a NaN sample) gets NaN and is ranked last in
%       either ranking mode (it was ranked first in 'descend' mode)
%
% Authors:
%   Reza Sameni, Giulia Baldazzi, 2008-2023
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Check for sorting mode argument
if nargin > 1 && ~isempty(varargin{1})
    ranking_mode = varargin{1};
    if ~isequal(ranking_mode, 'ascend') && ~isequal(ranking_mode, 'descend')
        error('Undefined ranking mode. Please use ''ascend'' or ''descend''.');
    end
else
    ranking_mode = 'ascend';
end

% Check for method argument
if nargin > 2 && ~isempty(varargin{2})
    method = varargin{2};
    if ~isequal(method, 'J') && ~isequal(method, 'Ja') && ~isequal(method, 'Jb')
        error('Undefined method. Please use ''J'', ''Ja'' or ''Jb''.');
    end
else
    method = 'Jb';
end

L1 = size(x, 1);

index = zeros(L1, 1);

for i = 1:L1
    % Zero mean and unit variance: the approximations assume a standardized variable
    sd = std(x(i, :));
    if ~(sd > 0) % constant channel (0/0) or NaN sample: the index is undefined
        index(i) = NaN;
        continue
    end
    x(i, :) = (x(i, :) - mean(x(i, :))) / sd;

    switch method
        case 'J' % See eq. (5.35) in Hyvärinen et al. 2001
            index(i) = mean(x(i, :).^3)^2 / 12 + (mean(x(i, :).^4) / mean(x(i, :).^2)^2 - 3)^2 / 48;
        case 'Ja' % See eq. (5.47) in Hyvärinen et al. 2001
            k1 = 36 / (8 * sqrt(3) - 9);
            k2a = 1 / (2 - 6 / pi);
            index(i) = k1 * mean(x(i, :) .* exp(-x(i, :).^2 / 2))^2 + k2a * (mean(abs(x(i, :))) - sqrt(2 / pi))^2;
        case 'Jb' % See eq. (5.48) in Hyvärinen et al. 2001
            k1 = 36 / (8 * sqrt(3) - 9);
            k2b = 24 / (16 * sqrt(3) - 27);
            index(i) = k1 * mean(x(i, :) .* exp(-x(i, :).^2 / 2))^2 + k2b * (mean(exp(-x(i, :).^2 / 2)) - sqrt(1 / 2))^2;
    end
end

% Rank the channels; an undefined (NaN) index is ranked last in either order
[~, rank] = sort(index, ranking_mode, 'MissingPlacement', 'last');
