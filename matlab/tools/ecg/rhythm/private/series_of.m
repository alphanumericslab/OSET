function [values, index] = series_of(pairs)
% series_of - (values, index) row vectors of an n x 2 list of [index, value] pairs.
%
%   Splits a list of (index, value) pairs, the internal form of the interval
%   series of rr_interval_series and p_qrs_pairing, into the two output
%   vectors. Port of _rhythm_common.series of the Python version (renamed:
%   series is a MATLAB toolbox function). An empty list gives two empty
%   1 x 0 rows.
%
% Syntax:
%   [values, index] = series_of(pairs)
%
% Inputs:
%   pairs: n x 2 matrix, one [index, value] pair per row (indexes 1-based).
%
% Outputs:
%   values: 1 x n double row vector of the values.
%   index: 1 x n double row vector of the indexes.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if isempty(pairs)
    values = zeros(1, 0);
    index = zeros(1, 0);
else
    values = pairs(:, 2).';
    index = pairs(:, 1).';
end
end
