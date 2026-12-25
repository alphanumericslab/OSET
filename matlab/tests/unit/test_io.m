function tests = test_io
% Binary and MAT v4 readers/writers, the WFDB reading delegated to WFDB-x,
% and WFDB-x as an optional package (OSET:missingDependency)
tests = functiontests(localfunctions);
end

function d = wfdb_dir()
d = fullfile(fileparts(mfilename('fullpath')), '..', '..', '..', 'tests', 'reference', 'inputs', 'wfdb');
end

function test_binary_round_trip(tc)
f = [tempname '.bin'];
x = randn(3, 17);
[status, count] = write_binary_signal(x, 250, f);
tc.verifyEqual([status count], [0 3 + numel(x)]);
[y, fs, st] = read_binary_signal(f);
tc.verifyEqual(y, x); tc.verifyEqual([fs st], [250 0]);
[~, ~, st] = read_binary_signal([tempname '.bin']);
tc.verifyEqual(st, -2);
fid = fopen(f, 'w'); fwrite(fid, zeros(1, 10), 'uint8'); fclose(fid); % shorter than the header
[y, ~, st] = read_binary_signal(f);
tc.verifyEqual(st, -1); tc.verifyEmpty(y);
delete(f);
end

function test_load_mat_v4(tc)
f = [tempname '.mat'];
amat = reshape(0 : 11, 3, 4) / 7; %#ok<NASGU>
save(f, 'amat', '-v4');
[data, name, T] = load_mat_v4(f);
tc.verifyEqual(data, reshape(0 : 11, 3, 4) / 7);
tc.verifyEqual(name, 'amat'); tc.verifyEqual(T, 0);
delete(f);
end

% WFDB records are read with WFDB-x (package wfdbx), which replaced OSET's own
% readers wfdb_desc and read_samp (archived in
% matlab/tools/deprecated/obsolete/wfdb-readers-oset/; open issues 127 and 129).
% These tests are skipped when WFDB-x is not available (see wfdbx_available).

function test_wfdbx_reads_test_records_as_archived_read_samp(tc)
tc.assumeTrue(wfdbx_available(), 'WFDB-x for MATLAB (wfdbx) is not on the path');
names = {'rec16', 'rec16_nobaseline', 'rec212', 'rec24', 'rec32', 'rec8', 'rec80'};
for k = 1 : numel(names)
    ref = load(fullfile(wfdb_dir(), 'read_samp_outputs', [names{k} '.mat'])); % outputs of the archived read_samp
    rec = wfdbx.read_record(fullfile(wfdb_dir(), names{k}), 'physical', true, 'checksum_warning', false);
    tc.verifyEqual(rec.signals', ref.out_data, names{k}); % channels x samples, NaN at the same places
    tc.verifyEqual(rec.fs, ref.out_fs, names{k});
end
end

function test_wfdbx_header_fields(tc)
tc.assumeTrue(wfdbx_available(), 'WFDB-x for MATLAB (wfdbx) is not on the path');
hdr = wfdbx.read_header(fullfile(wfdb_dir(), 'rec16'));
tc.verifyEqual([hdr.fs hdr.nsamples hdr.nsig], [250 60 2]);
s = hdr.siginfo(2);
tc.verifyEqual({s.fname, s.fmt, s.desc, s.gain, s.baseline, s.units}, {'rec16.dat', 16, 'ch2', 100.5, -3, 'uV'});
tc.verifyEqual(hdr.base_time, '[10:20:30 01/02/2003]');
rec = wfdbx.read_record(fullfile(wfdb_dir(), 'rec24'), 'physical', true, 'checksum_warning', false);
tc.verifyTrue(isnan(rec.signals(2, 2))); % -2^23 marks an invalid sample
tc.verifyEqual(rec.signals(3, 2), -2^22 / 1000); % -2^22 is a valid value
tc.verifyError(@() wfdbx.read_header(fullfile(wfdb_dir(), 'no_such_record')), ?MException);
end

function test_wfdbx_gain_field_grammar(tc)
% open issue 127: the gain field is gain[(baseline)][/units]; the archived parser
% took the first two numbers anywhere in it (100/m2 gave baseline 2) and split
% exponents (1e3)
tc.assumeTrue(wfdbx_available(), 'WFDB-x for MATLAB (wfdbx) is not on the path');
d = tempname; mkdir(d); c = onCleanup(@() rmdir(d, 's'));
x = [100 300 -200; -5 40 7; 10 20 30];
write_file(fullfile(d, 'r.dat'), x, 'int16'); % column-major: interleaved channels
write_text(fullfile(d, 'g.hea'), sprintf(['g 3 250 3\nr.dat 16 100/m2 16 0 100 0 0 sig A\n' ...
    'r.dat 16 1e3(10)/uV 16 0 -5 0 0 sig B\nr.dat 16 2.5e2 16 0 10 0 0 sig C\n']));
s = wfdbx.read_header(fullfile(d, 'g')).siginfo;
tc.verifyEqual([s.gain; s.baseline], [100 1000 250; 0 10 0]);
tc.verifyEqual({s.units}, {'m2', 'uV', []});
tc.verifyEqual({s.desc}, {'sig A', 'sig B', 'sig C'});
r = wfdbx.read_record(fullfile(d, 'g'), 'physical', true, 'checksum_warning', false);
tc.verifyEqual(r.signals', (x - [0; 10; 0]) ./ [100; 1000; 250], 'RelTol', 1e-15);
write_text(fullfile(d, 'h.hea'), sprintf('h 1 250 9\nr.dat 16 200(0)/mV 16 0 100 0 0 lead II\n'));
r = wfdbx.read_record(fullfile(d, 'h'), 'physical', true, 'checksum_warning', false);
tc.verifyEqual(r.signals', x(:)' / 200);
end

function test_wfdbx_omitted_fields(tc)
% open issue 129: WFDB allows omitting the trailing fields of a signal line and the
% number of samples; the archived parser read the fields by position and read_samp
% failed without the number of samples
tc.assumeTrue(wfdbx_available(), 'WFDB-x for MATLAB (wfdbx) is not on the path');
d = tempname; mkdir(d); c = onCleanup(@() rmdir(d, 's'));
x = [100 300 -200; -5 40 7];
write_file(fullfile(d, 'r.dat'), x, 'int16');
write_text(fullfile(d, 's.hea'), sprintf('s 2 250 3\nr.dat 16 200(5)/mV\nr.dat 16\n'));
s = wfdbx.read_header(fullfile(d, 's')).siginfo;
tc.verifyEqual([s.gain; s.baseline; s.adczero], [200 0; 5 0; 0 0]);
tc.verifyEqual({s.units}, {'mV', []});
r = wfdbx.read_record(fullfile(d, 's'), 'checksum_warning', false);
tc.verifyEqual(r.signals', x); % ADC units
tc.verifyError(@() wfdbx.read_record(fullfile(d, 's'), 'physical', true, 'checksum_warning', false), ...
    ?MException); % gain 0: uncalibrated, no physical units
write_text(fullfile(d, 'n.hea'), sprintf('n 2 250\nr.dat 16 200/mV 16 0 100 0 0 A\nr.dat 16 200/mV 16 0 -5 0 0 B\n'));
tc.verifyEqual(wfdbx.read_header(fullfile(d, 'n')).nsamples, 0); % not given
r = wfdbx.read_record(fullfile(d, 'n'), 'physical', true);
tc.verifyEqual(r.signals', x / 200); % to the end of the signal file
% cases the archived readers had fixed: a multi-word description, a counter
% frequency, format 212 with an odd number of samples (the last one in two bytes)
v = [100 -5 77]; u = mod(v, 4096);
b = [bitand(u(1), 255), bitor(bitshift(u(1), -8), bitshift(bitshift(u(2), -8), 4)), bitand(u(2), 255), bitand(u(3), 255), bitshift(u(3), -8)];
write_file(fullfile(d, 'odd212.dat'), b, 'uint8');
write_text(fullfile(d, 'odd212.hea'), sprintf('odd212 1 360.5/1000(3) 3\nodd212.dat 212 1(0)/mV 12 0 100 0 0 lead II long name\n'));
r = wfdbx.read_record(fullfile(d, 'odd212'), 'physical', true, 'checksum_warning', false);
tc.verifyEqual(r.signals', v);
tc.verifyEqual(r.fs, 360.5); tc.verifyEqual(r.names, {'lead II long name'});
end

function test_deprecated_wfdb_wrappers(tc)
% the deprecated wfdb_desc and read_samp warn and read with WFDB-x, with the
% outputs of the archived functions
tc.assumeTrue(wfdbx_available(), 'WFDB-x for MATLAB (wfdbx) is not on the path');
s = warning('off', 'all'); c = onCleanup(@() warning(s));
tc.verifyTrue(issues_warning(@() read_samp(fullfile(wfdb_dir(), 'rec16'))));
names = {'rec16', 'rec16_nobaseline', 'rec212', 'rec24', 'rec32', 'rec8', 'rec80'};
for k = 1 : numel(names)
    ref = load(fullfile(wfdb_dir(), 'read_samp_outputs', [names{k} '.mat']));
    [data, fs] = read_samp(fullfile(wfdb_dir(), names{k}));
    tc.verifyEqual(data, ref.out_data, names{k}); tc.verifyEqual(fs, ref.out_fs, names{k});
end
info = wfdb_desc(fullfile(wfdb_dir(), 'rec16'));
tc.verifyNumElements(info, 2);
r = info(2);
tc.verifyEqual({r.RecordName, r.SamplingFrequency, r.LengthSamples, r.Format, r.Description}, {'rec16', 250, 60, '16', 'ch2'});
tc.verifyEqual({r.Gain, r.Baseline, r.Units, r.Gains}, {100.5, -3, 'uV', '100.5(-3)/uV'});
tc.verifyEqual({info(1).time, info(1).date, info(1).StartTime}, {'10:20:30', '01/02/2003', '[10:20:30 01/02/2003]'});
d = tempname; mkdir(d); c2 = onCleanup(@() rmdir(d, 's'));
write_file(fullfile(d, 'min.dat'), [1 2 3 4], 'int16');
write_text(fullfile(d, 'min.hea'), sprintf('min 2 250 2\nmin.dat 16\nmin.dat 16\n'));
tc.verifyEqual(read_samp(fullfile(d, 'min')), [1 3; 2 4] / 200); % uncalibrated: WFDB's default gain 200, as before
end

% WFDB-x is an optional package, installed separately: without it the
% functions that read WFDB records stop with OSET:missingDependency (and an
% install hint) instead of an "Unable to resolve the name wfdbx..." error.

function test_missing_wfdbx_raises_missing_dependency(tc)
c = without_wfdbx(); %#ok<NASGU> % WFDB-x removed from the path until c is cleared
tc.verifyEmpty(which('wfdbx.read_record'));
tc.verifyError(@() require_wfdbx('my_feature'), 'OSET:missingDependency');
try
    require_wfdbx('my_feature');
catch err
    tc.verifySubstring(err.message, 'my_feature');
    tc.verifySubstring(err.message, 'https://github.com/alphanumericslab/wfdb-x');
end
entry = dir(fullfile(wfdb_dir(), 'rec16.hea'));
tc.verifyError(@() load_and_preprocess_ecg(entry, {'I'}), 'OSET:missingDependency');
ws = warning('off', 'all'); c2 = onCleanup(@() warning(ws)); %#ok<NASGU> % deprecation warnings
tc.verifyError(@() read_samp(fullfile(wfdb_dir(), 'rec16')), 'OSET:missingDependency');
tc.verifyError(@() wfdb_desc(fullfile(wfdb_dir(), 'rec16')), 'OSET:missingDependency');
% the batch run stops at the first record instead of reporting every record as failed
% (a .mat file with a WFDB header of the same name is a WFDB record)
d = tempname; mkdir(d); c3 = onCleanup(@() rmdir(d, 's')); %#ok<NASGU>
mkdir(fullfile(d, 'in'));
for k = 1 : 3
    write_file(fullfile(d, 'in', sprintf('r%d.mat', k)), [], 'uint8');
    write_file(fullfile(d, 'in', sprintf('r%d.hea', k)), [], 'uint8');
end
run = sprintf('extract_ecg_features(''%s'', ''%s'')', fullfile(d, 'in'), fullfile(d, 'out'));
tc.verifyError(@() evalc(run), 'OSET:missingDependency'); % evalc: no console output
end

function test_oset_mat_record_without_wfdbx(tc)
% An OSET MAT-file record (no WFDB header next to it) is read without WFDB-x
c = without_wfdbx(); %#ok<NASGU> % WFDB-x removed from the path until c is cleared
leads = {'I', 'II', 'III', 'aVR', 'aVL', 'aVF', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6'};
[data, fs, name] = load_and_preprocess_ecg(which('ecg_0006.mat'), leads);
tc.verifySize(data, [12 5000]);
tc.verifyEqual(fs, 500);
tc.verifyEqual(name, 'ecg_0006');
end

function test_oset_mat_record_calibration(tc)
% OSET MAT-file records with good and bad calibration (the same cases as python/tests/unit/test_io.py): two
% channels I and II in mV, ADC counts [100 300; 200 -400] (int16) or physical values in mV (double), fs 500 Hz
counts = int16([100 300; 200 -400]);
phys = double(counts) / 1000;
valid = { ... % data, metadata (name-value), expected uV, expected fs
    counts, {'adc_gain', 200}, double(counts) / 200 * 1000, 500; ...
    counts, {'adc_gain', [200 200], 'adc_zero', [100 100]}, (double(counts) - 100) / 200 * 1000, 500; ...
    phys, {}, double(counts), 500; ...
    phys, {'fs', 360.5}, double(counts), 360.5; ...
    counts(1, :), {'adc_gain', 200, 'adc_zero', 100, 'channel_names', 'I'}, [0 1000], 500};
for k = 1 : size(valid, 1)
    file = oset_record(tc, valid{k, 1}, valid{k, 2});
    [x, fs] = load_and_preprocess_ecg(file, subsref({'I', 'II'}, substruct('()', {1 : size(valid{k, 1}, 1)})));
    tc.verifyEqual(x, valid{k, 3}, 'AbsTol', 1e-9, sprintf('valid case %d', k));
    tc.verifyEqual(fs, valid{k, 4}, sprintf('valid case %d', k));
end
bad = { ... % data, metadata, words of the error
    counts, {}, 'integer samples (ADC counts) need adc_gain'; ...
    counts, {'adc_gain', 0}, 'adc_gain must be real, finite and nonzero'; ...
    counts, {'adc_gain', [200 0]}, 'adc_gain must be real, finite and nonzero'; ...
    counts, {'adc_gain', Inf}, 'adc_gain must be real, finite and nonzero'; ...
    counts, {'adc_gain', NaN}, 'adc_gain must be real, finite and nonzero'; ...
    counts, {'adc_gain', [200 200 200]}, 'adc_gain must be real, finite and nonzero, one value or one per channel'; ...
    counts, {'adc_gain', 200, 'adc_zero', [0 0 0]}, 'adc_zero must be real, finite, one value or one per channel'; ...
    counts, {'adc_gain', 200, 'adc_zero', NaN}, 'adc_zero must be real, finite'; ...
    phys, {'adc_zero', 0}, 'adc_zero is given without adc_gain'; ...
    phys, {'fs', 0}, 'fs must be a finite positive scalar'; ...
    phys, {'fs', -500}, 'fs must be a finite positive scalar'; ...
    phys, {'fs', NaN}, 'fs must be a finite positive scalar'; ...
    phys, {'fs', [500 500]}, 'fs must be a finite positive scalar'};
for k = 1 : size(bad, 1)
    file = oset_record(tc, bad{k, 1}, bad{k, 2});
    tc.verifyError(@() load_and_preprocess_ecg(file, {'I', 'II'}), 'load_and_preprocess_ecg:record', ...
        sprintf('bad case %d', k));
    try
        load_and_preprocess_ecg(file, {'I', 'II'});
    catch err
        tc.verifySubstring(err.message, bad{k, 3}, sprintf('bad case %d', k));
    end
end
end

function file = oset_record(tc, data, meta)
% An OSET MAT-file record in a temporary folder: channels I and II in mV at 500 Hz unless meta says otherwise
rec = struct('data', data, 'fs', 500, 'channel_names', 'I,II', 'units', 'mV');
for k = 1 : 2 : numel(meta)
    rec.(meta{k}) = meta{k + 1};
end
d = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
file = fullfile(d, 'rec.mat');
save(file, '-struct', 'rec');
end

function test_require_wfdbx_with_wfdbx(tc)
tc.assumeTrue(wfdbx_available(), 'WFDB-x for MATLAB (wfdbx) is not on the path');
require_wfdbx('my_feature'); % returns without error
end

function c = without_wfdbx()
% Removes every folder that provides +wfdbx from the path; the returned
% onCleanup object puts them back.
removed = {};
w = which('wfdbx.read_record');
while ~isempty(w)
    d = fileparts(fileparts(w)); % the folder that contains +wfdbx
    rmpath(d);
    removed{end + 1} = d; %#ok<AGROW>
    w = which('wfdbx.read_record');
end
c = onCleanup(@() restore_path(removed));
end

function restore_path(folders)
for k = 1 : numel(folders)
    addpath(folders{k});
end
end

function write_file(name, values, precision)
fid = fopen(name, 'w'); fwrite(fid, values, precision); fclose(fid);
end

function write_text(name, txt)
fid = fopen(name, 'w'); fwrite(fid, txt); fclose(fid);
end
