function y = mround(x)
% mround - Round to the nearest integer, halves away from zero (C99 round(), MATLAB round()).
%
%   MATLAB's built-in round already rounds this way; mround calls it, and exists so that code
%   ported between the two languages can use the same name (Python: oset.generic.mround; the
%   default Python round and NumPy np.round round halves to even instead).
%
%   Every value is rounded to its nearest integer; a value exactly halfway between two integers
%   is rounded away from zero (0.5 -> 1, 1.5 -> 2, 2.5 -> 3, -2.5 -> -3). NaN gives NaN, +-Inf
%   and |x| >= 2^52 are unchanged, -0.4 gives -0. A 50 ms window at 250 Hz is 12.5 samples:
%   mround gives 13 (Python's round and np.round give 12).
%
% Syntax:
%   y = mround(x)
%
% Inputs:
%   x: Scalar, vector or array of any size (row or column orientation kept).
%
% Outputs:
%   y: round(x), of the size and class of x.
%
% Example:
%   n = mround(0.05 * 250)                % 13 samples (12.5 rounded away from zero)
%   mround([-2.5 -1.5 -0.5 0.5 1.5 2.5])  % [-3 -2 -1 1 2 3]
%
% Revision History:
%   2026: First release (MATLAB counterpart of the Python oset.generic.mround)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

y = round(x); % built-in round: halves away from zero
end
