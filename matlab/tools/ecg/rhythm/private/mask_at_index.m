function v = mask_at_index(mask, idx)
% mask_at_index - Mask values at float sample indexes, rounded to the nearest sample and clipped to the mask's range (all false without a mask).
%
%   Private helper of atrial_event_select (_in of the Python version): tells
%   whether candidate atrial events, whose onsets may be fractional, lie in
%   the samples where a QRS-T complex is (hidden). An index before the first
%   or after the last sample reads the first or the last mask value.
%
% Syntax:
%   v = mask_at_index(mask, idx)
%
% Inputs:
%   mask: logical vector, or [] for none.
%   idx: 1-based sample indexes (float).
%
% Outputs:
%   v: logical row, mask at the indexes rounded half to even (on the 0-based index, as
%      numpy) and clipped to the mask; all false when mask is empty.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project, R90),
%       kept in sync with it
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

idx = idx(:).';
if isempty(mask)
    v = false(1, numel(idx));
    return
end
% Rounded half to even on the 0-based index, as numpy, then clipped to the mask's end samples.
k = min(max(np_round(idx - 1), 0), numel(mask) - 1) + 1;
v = reshape(logical(mask(k)), 1, []);
end
