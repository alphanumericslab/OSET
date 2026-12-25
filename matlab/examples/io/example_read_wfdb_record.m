% example_read_wfdb_record - Read a WFDB (PhysioNet) record with WFDB-x and
%   convert it to an OSET MAT-file record.
%
%   The sample records of OSET (datasets/sample-data) are MAT-files with
%   the variables data (channels x samples), fs (Hz) and description, plus,
%   for integer samples, adc_gain, adc_zero, units and channel_names; the
%   physical value is (data - adc_zero) ./ adc_gain, in the unit of units.
%   Many public databases (PhysioNet) distribute WFDB records instead: a
%   text header (.hea) and binary signal files (.dat). OSET reads them with
%   WFDB-x (MATLAB package wfdbx, not bundled with OSET; https://wfdb-x.org;
%   see matlab/README.md). This example writes the 12-lead PTB-XL record
%   ecg_0006 (int16 samples, 1000 ADC units per mV) as a WFDB record (format
%   16) in a temporary folder, reads its header and its signals back with
%   WFDB-x, checks that the physical values (mV) equal those of the MAT-file
%   record, and converts the WFDB record back to an OSET record. Without
%   WFDB-x the example prints a message and stops.
%
% Revision History:
%   2026: First release. Python twin:
%       python/examples/io/example_read_wfdb_record.py
%   2026: Renamed from test_read_wfdb_record (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Read a WFDB record with WFDB-x and convert it to an OSET MAT-file record
% The sample records of OSET are MAT-files; many public databases (PhysioNet) distribute WFDB
% records instead (a text header .hea and binary signal files .dat), read with WFDB-x.

clear
close all
clc

have_wfdbx = ~isempty(which('wfdbx.read_record'));
if ~have_wfdbx
    disp('WFDB-x for MATLAB (package wfdbx) is not on the path: the example is skipped (see matlab/README.md)');
end

%% The OSET record
% `ecg_0006` holds 16-bit ADC samples; `adc_gain` (ADC units per mV) and `adc_zero` give the
% physical values in mV.
rec = load('ecg_0006.mat');
data = double(rec.data); fs = rec.fs;               % ADC units; Hz
x_mat = (data - rec.adc_zero') ./ rec.adc_gain';    % mV
fprintf('%d channels, %d samples at %g Hz (%g s)\n', size(data, 1), size(data, 2), fs, size(data, 2)/fs);

%% Write it as a WFDB record
% `wfdbx.write_record` writes the header `rec.hea` and the signal file `rec.dat` (format 16:
% 16-bit samples); the gain, the ADC resolution and the units of each signal go to the header.
% It takes the signals as samples x channels.
folder = tempname; mkdir(folder);
if have_wfdbx
    wfdbx.write_record(fullfile(folder, 'rec'), data', fs, 'fmt', 16, 'gains', rec.adc_gain, ...
        'adczeros', rec.adc_zero, 'adcres', 16, 'units', strsplit(rec.units, ','), ...
        'names', strsplit(rec.channel_names, ','));
    header_lines = splitlines(fileread(fullfile(folder, 'rec.hea')));
    disp(header_lines{1})                           % record name, signals, fs, samples
end

%% Read the header and the signals with WFDB-x
% `wfdbx.read_header` reads the header only; `wfdbx.read_record` reads the signals, in ADC units
% or, with 'physical', true, in physical units ((adc - baseline) / gain), as samples x channels.
if have_wfdbx
    hdr = wfdbx.read_header(fullfile(folder, 'rec'));
    fprintf('header: %d signals, %d samples at %g Hz\n', hdr.nsig, hdr.nsamples, hdr.fs);
    wf = wfdbx.read_record(fullfile(folder, 'rec'), 'physical', true);
    x = wf.signals';                                % channels x samples, mV
    fs_header = wf.fs;                              % Hz
    same_data = isequal(x, x_mat);
    fprintf('units: %s | same values in mV as the MAT-file record: %d\n', strjoin(wf.units, ','), same_data);
end

%% Convert the WFDB record to an OSET record
% The ADC samples (the default, without 'physical') keep the record exact; the gains and
% baselines of the header become `adc_gain` and `adc_zero`. The record is saved as a MATLAB v4
% MAT-file, the format of datasets/sample-data (MATLAB's save -v4 stores the samples as doubles,
% the same whole numbers; the Python twin stores them as int16, as in datasets/sample-data).
if have_wfdbx
    adc = wfdbx.read_record(fullfile(folder, 'rec'));
    out = struct('data', adc.signals', 'fs', adc.fs, ...
        'description', 'ecg_0006 written as a WFDB record and converted back (example)', ...
        'channel_names', strjoin(adc.names, ','), 'units', strjoin(adc.units, ','), ...
        'adc_gain', double(adc.gains(:)'), 'adc_zero', double(adc.baselines(:)'));
    save(fullfile(folder, 'rec.mat'), '-struct', 'out', '-v4');
    back = load(fullfile(folder, 'rec.mat'));
    same_record = isequal(back.data, data) && back.fs == fs;
    fprintf('the converted record equals ecg_0006: %d\n', same_record);
end
rmdir(folder, 's');
