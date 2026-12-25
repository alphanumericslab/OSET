function [ratio, beat] = rr_ratio(fs, r, which, reference, window, keep)
% rr_ratio - (ratio, beat) of kind 'rr_ratio' of rr_interval_series.
%
%   rr_interval_series._rr_ratio of the Python version. The RR interval
%   that ends at the beat (which = 'preceding') or starts at it
%   ('following') is divided by a reference RR: the RR interval before it
%   ('previous'), the mean or median of the last window reference intervals
%   that end before it starts ('mean_before', 'median_before'), or of all
%   reference intervals ('mean_all', 'median_all'). The reference intervals
%   are those between two kept beats; 'previous' takes the preceding RR
%   interval only when it is one of them. A beat without a reference, or
%   with a zero one, is left out.
%
% Syntax:
%   [ratio, beat] = rr_ratio(fs, r, which, reference, window, keep)
%
% Inputs:
%   fs: Sampling frequency (Hz).
%   r: 1 x n R peaks (samples, increasing).
%   which: 'preceding' or 'following'.
%   reference: 'previous', 'mean_before', 'median_before', 'mean_all' or 'median_all'.
%   window: Number of reference intervals of a running reference, or [] (all of them).
%   keep: Flags per beat, or [] (all kept).
%
% Outputs:
%   ratio: 1 x m RR ratios.
%   beat: 1 x m 1-based beat indexes.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%   2026: Kind 'rr_ratio', reference 'previous': the previous RR interval is
%       a reference only when both of its beats are kept (else the beat is
%       left out), as documented for keep
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

MS_PER_S = 1000.0; % ms per s
REFERENCES = {'previous', 'mean_before', 'median_before', 'mean_all', 'median_all'};
fname = 'rr_interval_series';
if ~is_text(which) || ~any(strcmp(which, {'preceding', 'following'}))
    error([fname ':which'], 'which must be ''preceding'' or ''following''');
end
if ~is_text(reference) || ~any(strcmp(reference, REFERENCES))
    error([fname ':reference'], 'reference must be one of %s', strjoin(REFERENCES, ', '));
end
reference = char(reference);
if ~isempty(window) && window < 1
    error([fname ':window'], 'window must be a positive number of intervals, or None for all of them');
end
n = numel(r);
k = keep_flags(keep, n, fname);
% RR intervals (ms) keyed by the 1-based beat that ends them (2 to n); the reference intervals are those between
% two kept beats.
rr = nan(1, n);
ii = 2 : n;
rr(ii) = (r(ii) - r(ii - 1))*MS_PER_S/fs;
ref_ok = ii(k(ii) & k(ii - 1));
use_mean = startsWith(reference, 'mean');
pairs = zeros(0, 2);
for b = 1 : n
    % The interval considered ends at beat j.
    if strcmp(which, 'preceding')
        j = b;
    else
        j = b + 1;
    end
    if j < 2 || j > n
        continue % no such interval at the first (preceding) or last (following) beat
    end
    if strcmp(reference, 'previous')
        if j - 1 >= 2 && k(j - 1) && k(j - 2) % the previous interval, only between two kept beats
            ref = rr(j - 1);
        else
            ref = [];
        end
    elseif endsWith(reference, '_all')
        ref = central(rr(ref_ok), use_mean);
    else
        % Running reference: the reference intervals that end before the interval considered starts.
        before = rr(ref_ok(ref_ok < j));
        if ~isempty(window)
            before = before(max(numel(before) - window + 1, 1) : end); % Python before[-window:]
        end
        ref = central(before, use_mean);
    end
    if ~isempty(ref) && ref ~= 0 % no reference or a zero one: the beat is left out
        pairs(end + 1, :) = [b, rr(j)/ref]; %#ok<AGROW>
    end
end
[ratio, beat] = series_of(pairs);
end

function c = central(vals, use_mean)
% central - Mean or median of the reference intervals; [] when there is none.
if isempty(vals)
    c = [];
elseif use_mean
    c = py_sum(vals)/numel(vals); % left to right, as Python sum
else
    c = median_mid(vals);
end
end

function tf = is_text(s)
% is_text - True for a character row vector or a string scalar.
tf = (ischar(s) && (isrow(s) || isempty(s))) || (isstring(s) && isscalar(s));
end
