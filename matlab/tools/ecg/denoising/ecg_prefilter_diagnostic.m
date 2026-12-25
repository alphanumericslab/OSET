function [y, info] = ecg_prefilter_diagnostic(x, fs, opts)
% ecg_prefilter_diagnostic - Diagnostic-grade ECG pre-filter: zero-phase
%   linear high-pass for baseline wander and an optional zero-phase mains
%   notch, designed not to distort the ST segment.
%
%   The high-pass is a Butterworth filter run forward and backward (zero
%   phase, linear; butterworth_filter_zero_phase, odd padding of 3 s at each
%   end, at most one sample less than the record). The AHA recommends a
%   0.05 Hz low-frequency cutoff, relaxed to 0.67 Hz or below for linear
%   digital filters with zero phase distortion (AHA/ACC/HRS recommendations,
%   part I, p. 4, Kligfield et al. 2007). The order is designed so that the
%   forward-backward response is -3 dB at hp_cutoff (the squared magnitude
%   of the single pass is 1/sqrt(2)). The notch is a second-order IIR notch
%   (the design of scipy.signal.iirnotch) at the mains frequency (and
%   optionally its harmonics), also run forward and backward
%   (notch_filter_iir, scipy's odd padding of 9 samples, at most one sample
%   less than the record). With mains 'auto' the mains frequency (50 or
%   60 Hz) is chosen from the spectrum: a line is filtered only when its
%   power stands out of the neighbouring bins by mains_detect_db.
%   Frequencies are in Hz; the signal keeps its units and shape. A vector (a
%   row 1 x N or a column N x 1) is one channel and comes back in its own
%   shape; any other matrix is channels x samples. An empty record is
%   returned empty, unfiltered. The forward-backward filtering follows
%   scipy's sosfiltfilt and filtfilt, not MATLAB's filtfilt, and the
%   spectrum follows scipy's welch.
%
% Syntax:
%   [y, info] = ecg_prefilter_diagnostic(x, fs)
%   [y, info] = ecg_prefilter_diagnostic(x, fs, Name=Value)
%
% Inputs:
%   x: ECG: channels x samples, or one channel as a row (1 x N) or a column
%       (N x 1); any amplitude unit.
%   fs: Sampling frequency (Hz), > 0.
%   Name-Value options:
%       'hp_cutoff': -3 dB frequency of the forward-backward high-pass (Hz),
%           0 < hp_cutoff < fs / 2; AHA: at most 0.67 Hz for zero-phase
%           linear filters (AHA/ACC/HRS recommendations, part I, p. 4). []
%           skips the high-pass. Default 0.5.
%       'hp_order': Order of the single-pass Butterworth high-pass, an
%           integer >= 1 (a whole value such as 2.0; not logical, NaN, Inf
%           or char); the zero-phase response has twice this order.
%           Default 2.
%       'mains': Mains frequency to notch: 'auto' (default) picks 50 or 60 Hz
%           when a line stands out of the spectrum; 50, 60 or another
%           frequency (Hz); [] skips the notch.
%       'notch_q': Quality factor of the notch (f0 / bandwidth), > 0 when a
%           notch is applied. Default 30.
%       'harmonics': Number of mains multiples to notch (1 = the fundamental
%           only); multiples at or above the Nyquist frequency are skipped.
%           Default 1.
%       'mains_detect_db': With mains 'auto', a line is notched when its
%           power exceeds the neighbouring bins by this many dB. Default 10.
%
% Outputs:
%   y: Filtered signal, same size and units as x.
%   info: Struct with fields hp_cutoff (Hz applied, or []), hp_order, mains
%       (the mains frequency notched in Hz, or [] when nothing was notched),
%       notch_q, line_db (struct of the measured line prominence per
%       candidate frequency (dB), fields f50 and f60; empty struct unless
%       mains is 'auto') and text (a one-line summary; a mains frequency
%       detected or given but not notched is named there, with the reason).
%
% Notes:
%   - Errors: fs <= 0 (ecg_prefilter_diagnostic:fs), hp_order not an
%     integer >= 1 (ecg_prefilter_diagnostic:hp_order), hp_cutoff outside
%     (0, fs / 2) (ecg_prefilter_diagnostic:hp_cutoff), a mains text other
%     than 'auto' (ecg_prefilter_diagnostic:mains), and, when a notch is
%     applied, a notch_q that is not > 0 (notch_filter_iir:q).
%
% Example:
%   % 12-lead ECG (12 x N) at 500 Hz: 0.5 Hz zero-phase high-pass and an
%   % automatically detected mains notch with its second harmonic:
%   [y, info] = ecg_prefilter_diagnostic(ecg, 500, harmonics=2);
%   disp(info.text)
%
% References:
%   Kligfield P, Gettes LS, Bailey JJ, et al. Recommendations for the
%   standardization and interpretation of the electrocardiogram, Part I: the
%   electrocardiogram and its technology. Circulation 2007;115:1306-1324.
%   doi:10.1161/CIRCULATIONAHA.106.180200
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project), built
%       on butterworth_filter_zero_phase and notch_filter_iir (bitwise
%       identical output). A column vector is one channel; a mains
%       frequency not notched is reported as such; notch padding at most
%       N - 1 samples; an empty record is returned empty; hp_order (an
%       integer >= 1) and hp_cutoff are checked.
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    x {mustBeNumericOrLogical}
    fs (1,1) double
    opts.hp_cutoff {mustBeNumeric} = 0.5
    opts.hp_order = 2
    opts.mains = 'auto'
    opts.notch_q (1,1) double = 30.0
    opts.harmonics (1,1) double = 1
    opts.mains_detect_db (1,1) double = 10.0
end
opt = opts;
x = double(x);
hp_cutoff = opt.hp_cutoff; hp_order = opt.hp_order; mains = opt.mains; notch_q = opt.notch_q;
if ~(fs > 0)
    error('ecg_prefilter_diagnostic:fs', 'fs must be > 0 (Hz)');
end
% an integer order (a whole value such as 2.0): a fraction would be truncated by the design
if islogical(hp_order) || ~isnumeric(hp_order) || ~isscalar(hp_order) || ~isreal(hp_order) ...
        || ~isfinite(hp_order) || hp_order ~= fix(hp_order) || hp_order < 1
    error('ecg_prefilter_diagnostic:hp_order', 'hp_order must be an integer >= 1, got %s', value_text(hp_order));
end
hp_order = double(hp_order);
if ~isempty(hp_cutoff) && ~(isscalar(hp_cutoff) && 0 < hp_cutoff && hp_cutoff < fs / 2)
    error('ecg_prefilter_diagnostic:hp_cutoff', 'hp_cutoff must lie in (0, fs / 2) (Hz)');
end
% One channel: a row or a column (filtered as a row, returned in its own shape).
col = iscolumn(x) && size(x, 1) > 1;
if col
    y = x.';
else
    y = x;
end
info = struct('hp_cutoff', hp_cutoff, 'hp_order', hp_order, 'mains', [], 'notch_q', notch_q, ...
    'line_db', struct(), 'text', '');
% An empty record: nothing to filter or detect.
if isempty(y)
    info.hp_cutoff = [];
    info.text = 'empty record (0 samples): not filtered';
    y = x;
    return
end
if ~isempty(hp_cutoff)
    % Single-pass |H|^2 = 1/sqrt(2) at hp_cutoff -> forward-backward |H|^2 = 1/2 (-3 dB).
    % Butterworth high-pass: |H(f)|^2 = 1 / (1 + (fc/f)^(2n)); solve for the design fc.
    n = hp_order;
    fc = hp_cutoff * (sqrt(2) - 1) ^ (1.0 / (2 * n));
    % Forward-backward filtering with odd padding of 3 s, at most one sample less than the signal.
    y = butterworth_filter_zero_phase(y, fs, fc, btype='highpass', order=n, pad_s=3.0, padtype='odd', axis=2);
end
% Mains frequency: detected among 50 and 60 Hz (each kept only when its 6 Hz background band lies below the
% Nyquist frequency), the more prominent line notched only when it stands out by mains_detect_db; or as given.
f0 = [];
auto = ischar(mains) || isstring(mains);
if auto
    if ~strcmp(mains, 'auto')
        error('ecg_prefilter_diagnostic:mains', 'mains must be ''auto'', a frequency or []');
    end
    cands = [50.0, 60.0];
    cands = cands(cands < fs / 2 - 6);
    vals = -inf(size(cands));
    for i = 1 : numel(cands)
        vals(i) = line_db(y, fs, cands(i));
        info.line_db.(sprintf('f%d', cands(i))) = vals(i);
    end
    if ~isempty(cands)
        [~, ib] = max(vals); % first of equal maxima, as Python's max
        if all(isnan(vals)), ib = 1; end
        if vals(ib) >= opt.mains_detect_db
            f0 = cands(ib);
        end
    end
elseif ~isempty(mains)
    f0 = double(mains);
end
% Zero-phase notch at the mains frequency and its multiples, up to the Nyquist frequency.
notched = [];  % Hz: the multiples of f0 actually notched
if ~isempty(f0)
    for h = 1 : fix(double(opt.harmonics))
        fh = h * f0;
        if fh >= fs / 2
            break
        end
        % scipy's odd padding of 9 samples, at most one sample less than the record
        y = notch_filter_iir(y, fs, fh, q=notch_q, axis=2);
        notched(end + 1) = fh; %#ok<AGROW>
    end
end
if ~isempty(notched)
    info.mains = f0;
end
% One-line summary of the filters applied, and of a mains frequency left unnotched (with the reason).
parts = {};
if ~isempty(hp_cutoff)
    parts{end + 1} = sprintf('zero-phase Butterworth high-pass %g Hz (-3 dB, forward-backward order %d)', ...
        hp_cutoff, 2 * hp_order);
end
if ~isempty(notched)
    parts{end + 1} = sprintf('zero-phase notch %g Hz (Q %g, %d harmonic(s))', f0, notch_q, numel(notched));
elseif ~isempty(f0)
    if fix(double(opt.harmonics)) < 1
        why = 'harmonics < 1';
    else
        why = sprintf('at or above the Nyquist frequency %g Hz', fs / 2);
    end
    if auto, how = 'detected'; else, how = 'given'; end
    parts{end + 1} = sprintf('mains %g Hz %s, not notched (%s)', f0, how, why);
end
if isempty(parts)
    info.text = 'none';
else
    info.text = strjoin(parts, '; ');
end
if col
    y = y.';
end
end

function s = value_text(v)
% value_text - Text of a value for an error message, as Python's repr:
% quoted text, mat2str of a numeric or logical matrix, otherwise the class.
if ischar(v) || isstring(v)
    s = ['''' char(strjoin(string(v), '')) ''''];
elseif (isnumeric(v) || islogical(v)) && ismatrix(v)
    s = mat2str(v);
else
    s = ['a ' class(v)];
end
end
