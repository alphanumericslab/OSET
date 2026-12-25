function sigInfo = wfdb_desc(headname)
% wfdb_desc - Deprecated: read WFDB headers with WFDB-x (wfdbx.read_header) instead.
%
%   OSET's own WFDB header parser was replaced in 2026 by WFDB-x
%   (https://wfdb-x.org), a conformance-tested implementation of the WFDB
%   library, and archived in matlab/tools/deprecated/obsolete/wfdb-readers-oset/.
%   This wrapper warns and reads the header with WFDB-x, returning the
%   structure array of the former wfdb_desc. The equivalent call is:
%       hdr = wfdbx.read_header(headname);   % hdr.fs, hdr.nsamples, hdr.siginfo
%
% Syntax:
%   sigInfo = wfdb_desc(headname)
%
% Inputs:
%   headname: Record name (path without the .hea extension).
%
% Outputs:
%   sigInfo: Structure array with one element per signal, with the fields
%       RecordName, channels, SamplingFrequency, LengthSamples, time, date,
%       StartTime, File, Format, Gains, AdcResolution, AdcZero, InitialValue,
%       CheckSum, BlockSize, Description, Gain, Baseline and Units. The values
%       are those of the WFDB library (WFDB-x), which follows the header
%       grammar: a missing gain is 0 (uncalibrated; it was NaN), a missing
%       baseline equals the ADC zero, a missing description is WFDB's default
%       ("record R, signal N"), a missing number of samples is NaN; Format is
%       the storage format number (without a byte offset) and Gains is
%       rebuilt as 'gain(baseline)/units'.
%
% Requirements:
%   WFDB-x for MATLAB (package wfdbx), an optional package installed
%   separately: get https://github.com/alphanumericslab/wfdb-x and add its
%   matlab folder to the path (see matlab/README.md); without it the error
%   OSET:missingDependency is raised (require_wfdbx).
%
% Revision History:
%   2026: Deprecated; delegates to WFDB-x (the former implementation is
%       archived in matlab/tools/deprecated/obsolete/wfdb-readers-oset/)
%   2026: A missing WFDB-x raises OSET:missingDependency (require_wfdbx)
%
% Authors:
%   Reza Sameni
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

warning('wfdb_desc has been deprecated. Use wfdbx.read_header of WFDB-x (https://wfdb-x.org) instead.');
require_wfdbx('wfdb_desc'); % error OSET:missingDependency without WFDB-x
hdr = wfdbx.read_header(headname);
[~, name] = fileparts(headname);
n_samples = hdr.nsamples;
if n_samples == 0
    n_samples = NaN; % the header does not give it
end
time_str = ''; date_str = '';
if ~isempty(hdr.base_time) % '[hh:mm:ss dd/mm/yyyy]' or '[hh:mm:ss]'
    parts = strsplit(strtrim(hdr.base_time(2 : end - 1)));
    time_str = parts{1};
    date_str = strjoin(parts(2 : end), ' ');
end
start_time = '';
if ~isempty(time_str) && ~isempty(date_str)
    start_time = hdr.base_time;
end
sigInfo = struct([]);
for k = 1 : hdr.nsig
    s = hdr.siginfo(k);
    units = s.units;
    if isempty(units)
        units = '';
    end
    gains = sprintf('%.15g(%d)', s.gain, s.baseline);
    if ~isempty(units)
        gains = [gains '/' units]; %#ok<AGROW>
    end
    e = struct('RecordName', name, 'channels', hdr.nsig, 'SamplingFrequency', hdr.fs, ...
        'LengthSamples', n_samples, 'time', time_str, 'date', date_str, 'StartTime', start_time, ...
        'File', s.fname, 'Format', sprintf('%d', s.fmt), 'Gains', gains, 'AdcResolution', s.adcres, ...
        'AdcZero', s.adczero, 'InitialValue', s.initval, 'CheckSum', s.cksum, 'BlockSize', s.bsize, ...
        'Description', s.desc, 'Gain', s.gain, 'Baseline', s.baseline, 'Units', units);
    sigInfo = [sigInfo; e]; %#ok<AGROW>
end
end
