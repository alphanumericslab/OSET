function [ranking, score, details] = sqi_rank_channels(x, sqis)
% sqi_rank_channels - Channel ranking by a weighted vote between several signal quality indexes.
%
%   Each entry of the list sqis names a signal quality index (SQI) function
%   and how to read it. The function is called on the channels x samples
%   matrix x (followed by the extra arguments of the entry) and its first
%   output is the index of every channel (channels x 1). For each entry, the
%   channels get a rank from 1 (best) to the number of channels:
%     - by default, by sorting the index: decreasing order when a higher
%       index is better ('higher'), increasing order when a lower index is
%       better ('lower'). Equal indexes keep the channel order (the lower
%       channel number gets the better rank) and NaN indexes are ranked last;
%     - with a hard threshold (a pass/fail test): rank 1 for every channel
%       that passes and rank = number of channels for every channel that
%       fails, i.e. whose index is above the threshold (threshold_side
%       'above') or below it ('below'), the comparison being strict; a NaN
%       index fails. The direction 'better' is not used in this case.
%   The score of a channel is the weighted mean of its ranks minus one,
%       score = sum_k w_k (rank_k - 1) / sum_k w_k,
%   from 0 (ranked first by every index) to channels - 1, and the channels
%   are ranked by increasing score (equal scores keep the channel order).
%   The weights only matter relative to each other.
%
%   Method and origin: the weighted vote between the ranks of several
%   channel indexes (saturation, fetal-band energy, power fluctuations,
%   negentropy, zero crossings, ...) was introduced for the selection of
%   fetal ECG channels in ECGChannelRanking (Sameni, 2008), with a fixed
%   list of indexes and weights; this function takes the list and the
%   weights as inputs. ECGChannelRanking remains as a deprecated wrapper
%   that calls this function with its legacy list.
%
% Syntax:
%   [ranking, score, details] = sqi_rank_channels(x, sqis)
%
% Inputs:
%   x: Multichannel signal (channels x samples), in any amplitude unit
%       (the unit expected by the SQI functions of the list); a vector is
%       one channel (any orientation).
%   sqis: Struct array, one element per index, with the fields:
%       name: SQI function, by name (e.g. 'sqi_negentropy') or as a function
%           handle, called as name(x, args{:}); its first output is the
%           index of each channel (channels x 1, in the unit of that SQI).
%       args (optional): Cell array of the extra arguments passed after x
%           (in the units of that SQI function, e.g. a window length in
%           samples); a numeric vector is taken as a list of numeric
%           arguments. Default: none.
%       weight: Weight of the index in the vote (positive scalar).
%       better: 'higher' or 'lower', the direction of a better index (not
%           used, and may be empty or absent, for an entry with a threshold).
%       threshold (optional): Hard threshold of a pass/fail test, in the
%           unit of the index (empty: rank by sorting). Default: empty.
%       threshold_side: 'above' or 'below', the side of the threshold on
%           which a channel fails (required with a threshold).
%
% Outputs:
%   ranking: Channel numbers from best to worst (channels x 1, 1-based).
%   score: Score of each channel, in the channel order (channels x 1;
%       dimensionless, from 0 for the best possible channel to channels - 1).
%   details: Struct with the fields
%       index: Index of each channel (channels x entries, column k in the
%           unit of the SQI of entry k).
%       rank: Rank of each channel for each entry (channels x entries, 1 =
%           best).
%
% Example:
%   % The indexes and weights of ECGChannelRanking (2008), without its
%   % saturation test, for a signal x (channels x samples) sampled at fs Hz
%   sqis = struct( ...
%       'name', {'sqi_fetal_band_energy', 'sqi_power_fluctuation', 'sqi_power_fluctuation', 'sqi_negentropy', 'sqi_zero_crossing'}, ...
%       'args', {{fs}, {0.2*fs}, {3*fs}, {}, {}}, ... % fs (Hz); windows of 0.2 s and 3 s (samples)
%       'weight', {2, 1, 0.5, 0.5, 0.5}, ...
%       'better', {'higher', 'higher', 'lower', 'higher', 'lower'});
%   [ranking, score, details] = sqi_rank_channels(x, sqis);
%   % A hard threshold entry: channels with more than 30% of samples above
%   % 0.95 times their maximum get the worst rank
%   sqis(end+1) = struct('name', @(x) sqi_level_crossing(x, 0.95*max(x, [], 2), max(x, [], 2)), ...
%       'args', {{}}, 'weight', 1, 'better', '', 'threshold', 30, 'threshold_side', 'above');
%
% Revision History:
%   2026: First release (generalizes ECGChannelRanking, 2008)
%
% Authors:
%   Reza Sameni, 2008-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if isvector(x)
    x = x(:)'; % one channel
end
if ~isstruct(sqis) || isempty(sqis)
    error('sqi_rank_channels:sqis', 'sqis must be a non-empty struct array of SQI entries.');
end
for f = {'name', 'weight'}
    if ~isfield(sqis, f{1})
        error('sqi_rank_channels:sqis', 'Every SQI entry needs the field ''%s''.', f{1});
    end
end

L1 = size(x, 1);
K = numel(sqis);
index = zeros(L1, K);
rank = zeros(L1, K);
weight = zeros(1, K);
for k = 1 : K
    s = sqis(k);
    [fn, label] = resolve_function(s.name, k);
    args = field_or_empty(s, 'args');
    if isempty(args)
        args = {};
    elseif isnumeric(args) || islogical(args)
        args = num2cell(args(:)'); % a numeric vector is a list of numeric arguments
    elseif ~iscell(args)
        error('sqi_rank_channels:args', 'SQI entry %d (%s): args must be a cell array.', k, label);
    end
    w = s.weight;
    if ~(isnumeric(w) && isscalar(w) && isreal(w) && isfinite(w) && w > 0)
        error('sqi_rank_channels:weight', 'SQI entry %d (%s): weight must be a positive finite scalar.', k, label);
    end
    weight(k) = w;
    threshold = field_or_empty(s, 'threshold');
    if ~isempty(threshold)
        if ~(isnumeric(threshold) && isscalar(threshold) && isreal(threshold) && ~isnan(threshold))
            error('sqi_rank_channels:threshold', 'SQI entry %d (%s): threshold must be a real scalar.', k, label);
        end
        side = field_or_empty(s, 'threshold_side');
        if ~(ischar(side) || isstring(side)) || ~any(strcmp(side, {'above', 'below'}))
            error('sqi_rank_channels:threshold_side', ...
                'SQI entry %d (%s): threshold_side must be ''above'' or ''below''.', k, label);
        end
    else
        better = field_or_empty(s, 'better');
        if ~(ischar(better) || isstring(better)) || ~any(strcmp(better, {'higher', 'lower'}))
            error('sqi_rank_channels:better', 'SQI entry %d (%s): better must be ''higher'' or ''lower''.', k, label);
        end
    end

    % Index of each channel: first output of the SQI function
    ind = fn(x, args{:});
    if numel(ind) ~= L1
        error('sqi_rank_channels:index', ...
            'SQI entry %d (%s) returned %d values for %d channels.', k, label, numel(ind), L1);
    end
    ind = double(ind(:));
    index(:, k) = ind;

    if ~isempty(threshold)
        % Pass/fail test: rank 1, or the worst rank for the channels that fail (NaN fails)
        if strcmp(side, 'above')
            fail = ind > threshold | isnan(ind);
        else
            fail = ind < threshold | isnan(ind);
        end
        rank(:, k) = 1;
        rank(fail, k) = L1;
    else
        % Rank by sorting (stable: equal indexes keep the channel order; NaN last)
        if strcmp(better, 'higher')
            [~, I] = sort(ind, 'descend', 'MissingPlacement', 'last');
        else
            [~, I] = sort(ind, 'ascend', 'MissingPlacement', 'last');
        end
        rank(I, k) = (1 : L1)';
    end
end

% Weighted vote: weighted mean of the ranks minus one; equal scores keep the channel order
% (summed entry by entry, in the order of the list, as in the Python version)
score = zeros(L1, 1);
for k = 1 : K
    score = score + weight(k) * (rank(:, k) - 1);
end
score = score / sum(weight);
[~, ranking] = sort(score, 'ascend');
details = struct('index', index, 'rank', rank);
end

function [fn, label] = resolve_function(name, k)
% Function handle of an SQI entry, from a handle or a function name
if isa(name, 'function_handle')
    fn = name;
    label = func2str(name);
elseif (ischar(name) && isrow(name)) || (isstring(name) && isscalar(name))
    label = char(name);
    if ~any(exist(label) == [2, 3, 5, 6]) %#ok<EXIST> functions of any kind
        error('sqi_rank_channels:name', 'SQI entry %d: unknown function ''%s''.', k, label);
    end
    fn = str2func(label);
else
    error('sqi_rank_channels:name', 'SQI entry %d: name must be a function name or a function handle.', k);
end
end

function v = field_or_empty(s, f)
% Field f of the struct s, or [] when the field is absent
if isfield(s, f)
    v = s.(f);
else
    v = [];
end
end
