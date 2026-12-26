function y = butterworth_filter_zero_phase(x, fs, cutoff_hz, opts)
% butterworth_filter_zero_phase - Zero-phase Butterworth low-pass, high-pass,
%   band-pass or band-stop filter (second-order sections, forward and backward).
%
%   A digital Butterworth filter of the given order is designed by the
%   bilinear transform with frequency prewarping (scipy.signal.butter,
%   output="sos"; here compat/scipy_butter_sos) and run forward and backward
%   over the samples (scipy.signal.sosfiltfilt; here compat/scipy_sosfiltfilt,
%   bitwise identical to scipy). The phase cancels, so wave timing is kept;
%   the magnitude response is the square of the single pass: -6 dB at each
%   cutoff (where the single pass is -3 dB), twice the roll-off of the single
%   pass beyond it. A caller that wants -3 dB of the forward-backward filter
%   at a frequency fc (Hz) designs at the cutoff, with
%   k = (sqrt(2) - 1)^(1/(2 order)),
%       low-pass:  cutoff_hz = (fs/pi) atan(tan(pi fc/fs) / k),
%       high-pass: cutoff_hz = (fs/pi) atan(tan(pi fc/fs) k).
%   The relation is exact on the prewarped frequency tan(pi f/fs) of the
%   bilinear transform (gain 1/sqrt(2) at fc). For fc much smaller than
%   fs/2 it reduces to fc / k (low-pass) and fc k (high-pass), whose gain
%   at fc is off by about 0.5 to 2 % at fc = 0.08 fs and by more closer to
%   fs/2.
%
%   Before filtering, each end of the signal is extended by pad_s seconds
%   (padlen = min(N - 1, floor(pad_s fs + 1e-9)) samples, N the number of
%   samples) with scipy's padding of type padtype ('odd': the point
%   reflection 2 x(1) - x(1 + k) about the end sample), which reduces the
%   transients at both ends; the extension is removed from the output. The
%   cap N - 1 is scipy's limit, so any record of one sample or more is
%   filtered; on a record shorter than a few time constants of the filter
%   (about fs / cutoff samples) the ends are dominated by the padding.
%
% Syntax:
%   y = butterworth_filter_zero_phase(x, fs, cutoff_hz)
%   y = butterworth_filter_zero_phase(x, fs, cutoff_hz, Name=Value)
%
% Inputs:
%   x: Signal: a vector (row 1 x N or column N x 1) or a matrix of channels x
%       samples. Filtered along the samples; NaN propagates. Any amplitude unit.
%   fs: Sampling frequency (Hz), > 0 (any positive float).
%   cutoff_hz: -3 dB frequency of the single-pass design (Hz): a scalar for
%       'lowpass' and 'highpass', the increasing pair [low, high] (either
%       orientation) for 'bandpass' and 'bandstop'; 0 < cutoff_hz < fs / 2.
%   Name-Value options:
%       'btype': 'lowpass' (default), 'highpass', 'bandpass' or 'bandstop'.
%       'order': Order of the single-pass Butterworth prototype, an integer
%           >= 1 (band-pass and band-stop sections have twice this order;
%           the forward-backward filter doubles it again). Default 2.
%       'pad_s': Length of the padding at each end (s), >= 0 and finite,
%           capped at N - 1 samples. Default 3.
%       'padtype': Type of the padding, as scipy.signal.sosfiltfilt: 'odd'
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
%   Errors (identifier butterworth_filter_zero_phase:<tag>): an empty signal
%   (empty), fs <= 0 or not finite (fs), an order that is not an integer >= 1
%   (order), an unknown btype (btype) or padtype (padtype), a cutoff of the
%   wrong size (cutoff_size) or outside (0, fs / 2) (cutoff_range), a band
%   that is not increasing (cutoff_order), pad_s < 0 (pad_s), an axis other
%   than 1 or 2 (axis).
%
% Example:
%   % 0.5-40 Hz zero-phase band-pass of a 12-lead ECG (leads x samples) at fs Hz
%   y = butterworth_filter_zero_phase(ecg, fs, [0.5, 40], btype='bandpass', order=2);
%
% References:
%   Oppenheim AV, Schafer RW. Discrete-Time Signal Processing (3rd ed.).
%   Pearson, 2010 (section 7.2).
%
% Revision History:
%   2026: First release (ecg-diagnosis project: the filter of ecg_prefilter_diagnostic);
%       MATLAB port of the Python version
%   2026: order must be an integer: a logical, NaN, Inf or char is refused like a fraction
%   2026 (v5.1.0): Help: the design cutoff that puts the -3 dB point of the
%       forward-backward filter at fc is given exactly (on the prewarped
%       frequency); the former formula is its approximation for fc much smaller
%       than fs/2 (no code change).
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    x {mustBeNumericOrLogical}
    fs
    cutoff_hz
    opts.btype = 'lowpass'
    opts.order = 2
    opts.pad_s = 3.0
    opts.padtype = 'odd'
    opts.axis = []
end
btypes = {'lowpass', 'highpass', 'bandpass', 'bandstop'};
padtypes = {'odd', 'even', 'constant'};
x = double(x);
btype = opts.btype; order = opts.order; pad_s = opts.pad_s; padtype = opts.padtype; axis = opts.axis;
% Validation of the design (scipy's own messages are less specific).
if ~isnumeric(fs) || ~isscalar(fs) || ~isreal(fs) || ~isfinite(fs) || fs <= 0
    error('butterworth_filter_zero_phase:fs', 'fs must be a positive finite sampling frequency (Hz)');
end
fs = double(fs);
if ~((ischar(btype) && isrow(btype)) || (isstring(btype) && isscalar(btype))) || ~ismember(char(btype), btypes)
    error('butterworth_filter_zero_phase:btype', ...
        'btype must be one of (''lowpass'', ''highpass'', ''bandpass'', ''bandstop'')');
end
btype = char(btype);
if ~(isnumeric(padtype) && isempty(padtype)) && ...
        (~((ischar(padtype) && isrow(padtype)) || (isstring(padtype) && isscalar(padtype))) ...
        || ~ismember(char(padtype), padtypes))
    error('butterworth_filter_zero_phase:padtype', 'padtype must be one of (''odd'', ''even'', ''constant'', None)');
end
% an integer order (a whole value such as 2.0; not logical, a fraction, NaN, Inf or char)
if islogical(order) || ~isnumeric(order) || ~isscalar(order) || ~isreal(order) || ~isfinite(order) ...
        || order ~= fix(order) || order < 1
    error('butterworth_filter_zero_phase:order', 'order must be an integer >= 1, got %s', value_text(order));
end
% NaN and Inf are refused too (Python fails on them when it converts the padding to samples).
if ~isnumeric(pad_s) || ~isscalar(pad_s) || ~isreal(pad_s) || ~(pad_s >= 0) || ~isfinite(pad_s)
    error('butterworth_filter_zero_phase:pad_s', 'pad_s must be >= 0 (s)');
end
band = any(strcmp(btype, {'bandpass', 'bandstop'}));
if ~isnumeric(cutoff_hz) || ~isreal(cutoff_hz) || (band && ~(isvector(cutoff_hz) && numel(cutoff_hz) == 2)) ...
        || (~band && ~isscalar(cutoff_hz))
    if band, what = '[low, high]'; else, what = 'a scalar'; end
    error('butterworth_filter_zero_phase:cutoff_size', 'cutoff_hz must be %s for btype ''%s''', what, btype);
end
cut = double(cutoff_hz(:).');
if ~all(cut > 0 & cut < fs / 2)
    error('butterworth_filter_zero_phase:cutoff_range', 'cutoff_hz must lie in (0, fs / 2)');
end
if band && ~(cut(1) < cut(2))
    error('butterworth_filter_zero_phase:cutoff_order', 'cutoff_hz must be increasing: [low, high]');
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
    error('butterworth_filter_zero_phase:axis', 'axis must be 1, 2 or [] (MATLAB dimension = Python axis + 1)');
end
n = size(x, axis);
if n == 0
    error('butterworth_filter_zero_phase:empty', 'x must have at least one sample');
end
% Design: cutoffs normalized by the Nyquist frequency; scipy's zpk2sos "nearest" pairing orders the
% sections (compat/scipy_butter_sos reproduces it).
wn = cut / (fs / 2);
sos = scipy_butter_sos(double(order), wn, btype);
% Padding: pad_s seconds, at most N - 1 samples (scipy requires padlen < N); 1e-9 absorbs the rounding of
% pad_s * fs at integer products. Each pass starts from the steady-state initial conditions (sosfilt_zi)
% scaled by its first padded sample, as scipy (compat/scipy_sosfiltfilt).
padlen = min(n - 1, floor(pad_s * fs + 1e-9));  % samples
if isempty(padtype)
    padlen = 0;                              % scipy: no padding with padtype None, whatever padlen
end
% Filter channel by channel along the rows (samples x channels transposed first); the padding is built here,
% for every padtype, and compat/scipy_sosfiltfilt runs the two passes on the padded record.
if axis == 1
    xr = x.';
else
    xr = x;
end
yr = zeros(size(xr));
for c = 1 : size(xr, 1)
    ext = pad_ends(xr(c, :), padlen, padtype);
    u = scipy_sosfiltfilt(sos, ext, 0);
    yr(c, :) = u(padlen + 1 : end - padlen);
end
if axis == 1
    y = yr.';
else
    y = yr;
end
end

function ext = pad_ends(r, e, padtype)
% pad_ends - Extend the row r by e samples at each end, as scipy.signal's odd_ext
% ('odd': point reflection 2*r(1) - r(1 + k) about the end sample, which keeps the
% value and the slope continuous), even_ext ('even': mirror reflection r(1 + k))
% and const_ext (any other padtype: repetition of the end sample). e = 0 returns r.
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

function s = value_text(v)
% value_text - Text of the value v for an error message, as Python's repr shows
% it (quoted text, mat2str of a numeric or logical array, else the class name).
if ischar(v) || isstring(v)
    s = ['''' char(strjoin(string(v), '')) ''''];
elseif (isnumeric(v) || islogical(v)) && ismatrix(v)
    s = mat2str(v);
else
    s = ['a ' class(v)];
end
end
