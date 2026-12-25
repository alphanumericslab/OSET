function mean_values = mean_percentile(data, lower_percentile, upper_percentile)
% mean_percentile - Column-wise mean of the data within a percentile range (trimmed mean).
%
%   For every column, the lower and upper percentiles of its samples are found
%   (prctile, NaN samples ignored) and the samples between them, bounds
%   included, are averaged. Discarding the tails makes the mean robust to
%   outliers and artefacts, e.g. the mean RR interval or heart rate of a record
%   with a few missed or false beat detections, or the average amplitude of a
%   feature over beats with occasional noise bursts. With the range [0, 100] it
%   is the plain mean (of the non-NaN samples).
%
% Syntax:
%   mean_values = mean_percentile(data, lower_percentile, upper_percentile)
%
% Inputs:
%   data: Data matrix (one dataset per column). A single dataset must be a column vector: a
%       row vector is taken as one single-sample dataset per column and is returned unchanged.
%   lower_percentile, upper_percentile: Percentile range (percent), 0 <= lower < upper <= 100,
%       e.g. 2.5 and 97.5.
%
% Outputs:
%   mean_values: Row vector of the column means of the samples within the
%       percentile range (units of data).
%
% Notes:
%   The trimming is always along the columns, also for vectors: a row vector x is n datasets of
%   one sample each, so mean_percentile(x, lo, hi) returns x unchanged. To trim a single vector
%   dataset of either orientation, pass it as a column: mean_percentile(x(:), lo, hi).
%   Uses prctile (part of MATLAB in recent releases, e.g. R2024b; Statistics and Machine Learning
%   Toolbox in older releases).
%
% Example:
%   % Mean RR interval (s) of a record, robust to a few missed or false R-peak detections:
%   rr = diff(peak_indexes(:)) / fs;
%   rr_mean = mean_percentile(rr, 5, 95);
%
% Revision History:
%   2024: First release
%   2026: Help: the column-wise trimming of row vectors (returned unchanged) is documented
%
% Authors:
%   Reza Sameni, 2024
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

    if isempty(data)
        error('Input data cannot be empty');
    end

    if lower_percentile < 0 || upper_percentile > 100 || lower_percentile >= upper_percentile
        error('Invalid percentile range. Ensure 0 <= lower_percentile < upper_percentile <= 100');
    end

    [~, cols] = size(data);
    mean_values = zeros(1, cols);
    
    % Each column is trimmed independently at its own percentiles.
    for i = 1:cols
        column_data = data(:, i);
        
        % Lower and upper bounds of the column (prctile ignores NaN samples).
        prc = prctile(column_data, [lower_percentile, upper_percentile]);

        lower_value = prc(1);
        upper_value = prc(2);

        % Keep the samples within the bounds, both included (NaN samples fail the test).
        selected_data = column_data(column_data >= lower_value & column_data <= upper_value);

        mean_values(i) = mean(selected_data);
    end
end
