function y = notch_filter_iir(x, fs, f0_hz, opts)
% notch_filter_iir - Second-order IIR notch filter (scipy.signal.iirnotch),
%   zero phase by forward-backward filtering (scipy.signal.filtfilt).
%
%   The notch has zeros on the unit circle at +-f0 and poles at the same
%   angle just inside it; the pole radius sets the -3 dB width of the single
%   pass, f0 / q (Hz). Run forward and backward, the filter has zero phase,
%   its magnitude is the square of the single pass, so the width at -3 dB is
%   somewhat narrower than f0 / q, and the gain at f0 is 0 (the line is
%   removed whatever its amplitude, for a line at exactly f0). Typical use:
%   power-line interference at 50 or 60 Hz. The design is scipy's
%   (compat/scipy_iirnotch; MATLAB's iirnotch takes other arguments) and the
%   filtering is scipy's filtfilt (compat/scipy_filtfilt, not MATLAB's
%   filtfilt, whose padding and initial conditions differ). The design is
%       b = g [1, -2 cos w0, 1],  a = [1, -2 g cos w0, 2 g - 1],
%   with w0 = 2 pi f0 / fs and g = 1 / (1 + tan(bw / 2)), bw = w0 / q. Each
%   pass starts from the steady-state initial conditions of the filter
%   scaled by its first (padded) sample, which avoids a start-up transient.
%
%   Before filtering, each end of the signal is extended by padlen samples
%   with scipy's padding of type padtype ('odd': the point reflection
%   2 x(1) - x(1 + k) about the end sample). padlen [] is
%   scipy.signal.filtfilt's default, 3 max(numel(a), numel(b)) = 9 samples
%   for this filter (MATLAB's filtfilt pads 3 (max(numel(a), numel(b)) - 1)
%   = 6 instead), capped at N - 1 samples (N the number of samples), the most
%   scipy allows: padlen = min(9, N - 1), so any record of one sample or more
%   is filtered; on records shorter than the notch's time constant (about
%   q fs / (pi f0) samples) the output is dominated by the ends.
%
% Syntax:
%   y = notch_filter_iir(x, fs, f0_hz)
%   y = notch_filter_iir(x, fs, f0_hz, Name=Value)
%
% Inputs:
%   x: Signal: a vector (row 1 x N or column N x 1) or a matrix of channels x
%       samples. Filtered along the samples; NaN propagates. Any amplitude unit.
%   fs: Sampling frequency (Hz), > 0 (any positive float).
%   f0_hz: Notch frequency (Hz), 0 < f0_hz < fs / 2.
%   Name-Value options:
%       'q': Quality factor f0_hz / bandwidth of the single pass (bandwidth
%           at -3 dB, Hz), > 0. Default 30.
%       'padlen': Padding at each end (samples), an integer, 0 <= padlen < N.
%           [] (default, Python None): scipy's default 3 max(numel(a),
%           numel(b)) = 9, at most N - 1.
%       'padtype': Type of the padding, as scipy.signal.filtfilt: 'odd'
%           (default), 'even', 'constant', or [] (Python None: filtered
%           without padding).
%       'axis': Dimension of the samples, 1 or 2 (Python axis k is MATLAB
%           dimension k + 1). [] (default, Python None): the length of a
%           vector of either orientation, and dimension 2 (the samples) of a
%           matrix with more than one row and more than one column.
%
% Outputs:
%   y: Filtered signal (double), same size as x. Units of x.
%
%   Errors (identifier notch_filter_iir:<tag>): an empty signal (empty),
%   fs <= 0 or not finite (fs), f0_hz outside (0, fs / 2) (f0_hz), q <= 0 (q),
%   an unknown padtype (padtype), a padlen outside [0, N) (padlen), an axis
%   other than 1 or 2 (axis).
%
% Example:
%   % Remove 50 Hz power-line interference from a multichannel ECG (channels x samples)
%   ecg_clean = notch_filter_iir(ecg, fs, 50);
%   % Narrower notch on a 60 Hz grid
%   ecg_clean = notch_filter_iir(ecg, fs, 60, q=60);
%
% References:
%   Orfanidis SJ. Introduction to Signal Processing. Prentice Hall, 1996 (the
%   design of scipy.signal.iirnotch).
%
% Revision History:
%   2026: First release (ecg-diagnosis project: the notch of ecg_prefilter_diagnostic);
%       MATLAB port of the Python version
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    x {mustBeNumericOrLogical}
    fs
    f0_hz
    opts.q = 30.0
    opts.padlen = []
    opts.padtype = 'odd'
    opts.axis = []
end
padtypes = {'odd', 'even', 'constant'};
x = double(x);
q = opts.q; padlen = opts.padlen; padtype = opts.padtype; axis = opts.axis;
% Validation of the design.
if ~isnumeric(fs) || ~isscalar(fs) || ~isreal(fs) || ~isfinite(fs) || fs <= 0
    error('notch_filter_iir:fs', 'fs must be a positive finite sampling frequency (Hz)');
end
fs = double(fs);
if ~isnumeric(f0_hz) || ~isscalar(f0_hz) || ~isreal(f0_hz) || ~(0 < f0_hz && f0_hz < fs / 2)
    error('notch_filter_iir:f0_hz', 'f0_hz must lie in (0, fs / 2)');
end
if ~isnumeric(q) || ~isscalar(q) || ~isreal(q) || ~(q > 0)
    error('notch_filter_iir:q', 'q must be > 0');
end
if ~(isnumeric(padtype) && isempty(padtype)) && ...
        (~((ischar(padtype) && isrow(padtype)) || (isstring(padtype) && isscalar(padtype))) ...
        || ~ismember(char(padtype), padtypes))
    error('notch_filter_iir:padtype', 'padtype must be one of (''odd'', ''even'', ''constant'', None)');
end
% Axis of the samples: a vector of either orientation along its length, a matrix along its rows.
if isempty(axis)
    sz = size(x);
    if min(sz) == 1
        [~, axis] = max(sz);                 % first of equal sizes, as numpy argmax
    else
        axis = 2;
    end
elseif ~isnumeric(axis) || ~isscalar(axis) || ~any(axis == [1, 2])
    error('notch_filter_iir:axis', 'axis must be 1, 2 or [] (MATLAB dimension = Python axis + 1)');
end
n = size(x, axis);
if n == 0
    error('notch_filter_iir:empty', 'x must have at least one sample');
end
% A non-integer padlen is refused too (Python fails on it when it slices the padding).
if ~isempty(padlen) && (~isnumeric(padlen) || ~isscalar(padlen) || ~isreal(padlen) ...
        || ~(0 <= padlen && padlen < n) || padlen ~= fix(padlen))
    error('notch_filter_iir:padlen', 'padlen must lie in [0, N), N the number of samples');
end
% Design: b = g [1, -2 cos w0, 1], a = [1, -2 g cos w0, 2 g - 1], w0 = 2 pi f0 / fs (compat/scipy_iirnotch).
% Filtering: padding of the ends, then each pass from the steady-state initial conditions (lfilter_zi) scaled
% by its first padded sample, which avoids a start-up transient (compat/scipy_filtfilt).
[b, a] = scipy_iirnotch(double(f0_hz), double(q), fs);
% Default padding: scipy's 3 max(len(a), len(b)) (as of SciPy 1.15 and 1.18; MATLAB's filtfilt differs), at
% most N - 1 samples (scipy requires padlen < N).
if isempty(padlen)
    padlen = min(3 * max(numel(a), numel(b)), n - 1);  % samples
end
padlen = double(padlen);
if isempty(padtype)
    padlen = 0;                              % scipy: no padding with padtype None, whatever padlen
end
% Filter channel by channel along the rows (samples x channels transposed first); the padding is built here,
% for every padtype, and compat/scipy_filtfilt runs the two passes on the padded record.
if axis == 1
    xr = x.';
else
    xr = x;
end
yr = zeros(size(xr));
for c = 1 : size(xr, 1)
    ext = pad_ends(xr(c, :), padlen, padtype);
    u = scipy_filtfilt(b, a, ext, 0);
    yr(c, :) = u(padlen + 1 : end - padlen);
end
if axis == 1
    y = yr.';
else
    y = yr;
end
end

function ext = pad_ends(r, e, padtype)
% pad_ends - Extends a row r by e samples at each end, as scipy.signal's
%   odd_ext ('odd': point reflection 2 r(1) - r(1 + k) about the end
%   sample, which continues the local trend), even_ext ('even': mirror
%   reflection r(1 + k)) and const_ext (otherwise: the end sample repeated).
%   e = 0 returns r unchanged; e < numel(r) is required (checked by the
%   caller).
n = numel(r);
if e == 0
    ext = r;
    return
end
switch char(padtype)
    case 'odd'
        ext = [2 * r(1) - r(e + 1 : -1 : 2), r, 2 * r(n) - r(n - 1 : -1 : n - e)];
    case 'even'
        ext = [r(e + 1 : -1 : 2), r, r(n - 1 : -1 : n - e)];
    otherwise
        ext = [repmat(r(1), 1, e), r, repmat(r(n), 1, e)];
end
end
