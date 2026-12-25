function [data, fs] = read_samp(record)
% read_samp - Deprecated: read WFDB records with WFDB-x (wfdbx.read_record) instead.
%
%   OSET's own WFDB reader was replaced in 2026 by WFDB-x
%   (https://wfdb-x.org), a conformance-tested implementation of the WFDB
%   library, and archived in matlab/tools/deprecated/obsolete/wfdb-readers-oset/.
%   This wrapper warns and reads the record with WFDB-x, with the outputs of
%   the former read_samp. The equivalent call is:
%       rec = wfdbx.read_record(record, 'physical', true);
%       data = rec.signals'; fs = rec.fs;
%
% Syntax:
%   [data, fs] = read_samp(record)
%
% Inputs:
%   record: Record name (path without extension).
%
% Outputs:
%   data: Signals in physical units (channels x samples); invalid samples
%       are NaN. A signal without a gain (uncalibrated) is scaled with WFDB's
%       default gain of 200 ADC units per physical unit, as before.
%   fs: Sampling frequency (Hz).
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
%   Qiao Li and Reza Sameni, 2025
%   Reza Sameni, 2026: update
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

warning('read_samp has been deprecated. Use wfdbx.read_record of WFDB-x (https://wfdb-x.org) instead.');
require_wfdbx('read_samp'); % error OSET:missingDependency without WFDB-x
rec = wfdbx.read_record(record, 'checksum_warning', false);
adc = rec.signals';
gains = rec.gains(:);
gains(gains == 0) = 200; % WFDB's default gain for an uncalibrated signal
data = (adc - rec.baselines(:)) ./ gains;
data(adc == wfdbx.WFDB_INVALID_SAMPLE()) = NaN;
fs = rec.fs;
end
