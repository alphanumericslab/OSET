function [pc1, explained, channels] = resp_fusion_pca(resp, reference, min_valid)
% resp_fusion_pca - Fusion of the respiration estimates of several channels by their first principal component.
%
%   Respiration is common to the channels (for example the estimates of
%   resp_est_ecg on several ECG leads), while the estimation errors are
%   mostly specific to each channel. The channels are standardized (zero
%   mean, unit variance), so that the electrode gains do not set the
%   weights, and their first principal component, the linear combination of
%   largest variance, is returned as the common respiration.
%
% Syntax:
%   [pc1, explained, channels] = resp_fusion_pca(resp)
%   [pc1, explained, channels] = resp_fusion_pca(resp, reference, min_valid)
%
% Inputs:
%   resp: Respiration estimates of the channels on a common time base,
%       channels x samples (any unit, which may differ between the
%       channels); NaN where missing.
%   reference (optional): Channel (1-based) that sets the sign of the
%       output, which the principal component analysis leaves arbitrary:
%       the output correlates positively with it. Default [], or when this
%       channel is rejected: the channel with the largest absolute loading.
%   min_valid (optional): Minimum fraction of valid (not NaN) samples for a
%       channel to be used, 0 to 1. Default 0.8. A channel without any valid
%       sample is never used. [] takes the default.
%
% Outputs:
%   pc1: Fused respiration, a 1 x samples row vector (no unit; unit
%       variance; NaN at the samples where one of the channels used is
%       missing).
%   explained: Fraction of the variance of the standardized channels
%       explained by the component (0 to 1): near 1/channels when the
%       channels have nothing in common.
%   channels: Channels used (1-based, row vector): those with enough valid
%       samples and a nonzero variance, also over the samples at which all
%       the channels used are valid.
%
% Notes:
%   - Errors (identifier resp_fusion_pca:<tag>): resp is not a matrix
%     (input), min_valid out of range (min_valid), fewer than two channels
%     can be used (channels), or fewer than three samples are valid in all
%     of them (samples).
%
% Example:
%   % Three channels with the same respiration, different gains and signs
%   t = (0 : 599)/10; r = sin(2*pi*0.25*t);
%   [pc1, explained, channels] = resp_fusion_pca([r; -2*r; 0.5*r], 1);
%   max(abs(pc1 - r/std(r)))   % 0 up to rounding; explained is 1
%
% References:
%   Jolliffe IT. Principal Component Analysis (2nd ed.). New York, NY:
%       Springer, 2002, doi:10.1007/b98835.
%
% Revision History:
%   2026 (v5.1.0): First version in OSET, in MATLAB and Python: the channel
%       with the largest loading sets the sign when no reference channel is
%       given or the reference is rejected.
%   2026 (v5.1.1): The common samples are those of the channels used only;
%       the gaps of a rejected channel no longer give NaN.
%
% Authors:
%   Masoud Nateghi, 2026
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 2
    reference = [];
end
if nargin < 3 || isempty(min_valid)
    min_valid = 0.8;
end
if ~isnumeric(resp) || ~ismatrix(resp)
    error('resp_fusion_pca:input', 'resp must be a matrix (channels x samples)');
end
if ~(isscalar(min_valid) && min_valid >= 0 && min_valid <= 1)
    error('resp_fusion_pca:min_valid', 'min_valid must be between 0 and 1');
end
resp = double(resp);
ok = isfinite(resp);

% Reject the channels that are mostly missing or constant
channels = zeros(1, 0);
for c = 1 : size(resp, 1)
    v = resp(c, ok(c, :));
    if mean(ok(c, :)) >= min_valid && ~isempty(v) && max(v) > min(v)
        channels(end + 1) = c; %#ok<AGROW>
    end
end
if numel(channels) < 2
    error('resp_fusion_pca:channels', 'at least two valid channels are required');
end

% PCA needs complete samples: keep the times at which all these channels are valid. A channel
% that is constant over them is rejected, and its gaps no longer count for the others
while true
    cols = all(ok(channels, :), 1);
    x = resp(channels, cols);
    if isempty(x)
        keep = false(1, numel(channels));
    else
        keep = (max(x, [], 2) > min(x, [], 2))';
    end
    if all(keep)
        break
    end
    channels = channels(keep);
end
if numel(channels) < 2 || size(x, 2) < 3
    error('resp_fusion_pca:samples', 'not enough jointly valid samples or channels');
end

% Unit variance per channel, so that the electrode gains do not set the weights
z = (x - mean(x, 2))./std(x, 0, 2);

% First right singular vector: the time course common to the channels
[u, s, v] = svd(z, 'econ');
s = diag(s);
pc = v(:, 1)';
load = u(:, 1);

% Fix the arbitrary sign of the component with the reference channel
k = [];
if ~isempty(reference)
    k = find(channels == reference, 1);
end
if isempty(k)
    [~, k] = max(abs(load));
end
if pc*z(k, :)' < 0
    pc = -pc;
end
pc1 = nan(1, size(resp, 2));
pc1(cols) = pc/std(pc);
explained = s(1)^2/sum(s.^2);
end
