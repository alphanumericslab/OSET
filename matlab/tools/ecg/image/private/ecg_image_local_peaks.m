function [indexes, prominences] = ecg_image_local_peaks(v)
% ecg_image_local_peaks - Local maxima of a vector and their prominences.
%
%   A peak is a sample (the first of a flat top) higher than the sample
%   before it and than the first different sample after it; the first and
%   last samples are never peaks. The prominence is the height of the peak
%   above the higher of the two minima between it and the nearest higher
%   samples on its left and on its right (or the ends of the vector).
%
% Syntax:
%   [indexes, prominences] = ecg_image_local_peaks(v)
%
% Inputs:
%   v: Real vector.
%
% Outputs:
%   indexes: Peak indexes (1-based, row vector), increasing.
%   prominences: Their prominences (units of v, row vector).
%
% Revision History:
%   2026 (v5.1.0): First version (shared by the ECG image functions).
%
% Authors:
%   Reza Sameni, 2023-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

v = double(v(:)');
n = numel(v);
indexes = zeros(1, 0);
prominences = zeros(1, 0);
i = 2;
while i < n
    if v(i) > v(i - 1)
        % End of the flat top that starts at i
        j = i;
        while j < n && v(j + 1) == v(i)
            j = j + 1;
        end
        if j < n && v(j + 1) < v(i)
            % Lowest sample down to the nearest higher sample, on each side
            left = v(i);
            k = i - 1;
            while k >= 1 && v(k) <= v(i)
                left = min(left, v(k));
                k = k - 1;
            end
            right = v(i);
            k = j + 1;
            while k <= n && v(k) <= v(i)
                right = min(right, v(k));
                k = k + 1;
            end
            indexes(end + 1) = i; %#ok<AGROW>
            prominences(end + 1) = v(i) - max(left, right); %#ok<AGROW>
        end
        i = j + 1;
    else
        i = i + 1;
    end
end
end
