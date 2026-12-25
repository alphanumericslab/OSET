function tests = test_sample_data
% Sample records (datasets/sample-data): every record loads with data, fs and description;
% predesigned filters (datasets/predesigned): one row of coefficients with fs and description
tests = functiontests(localfunctions);
end

function test_records_load_with_unified_variables(tc)
root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
files = dir(fullfile(root, 'datasets', 'sample-data', '*.mat'));
if isempty(files)
    tc.assumeFail('datasets/ not available');
end
for k = 1 : numel(files)
    [~, name] = fileparts(files(k).name);
    tc.verifyTrue(~isempty(regexp(name, '^(ecg|fetal_ecg|eeg|eeg_ecg|ehg|scg|speech|noise)_0\d{3}$', 'once')), ...
        [name ': <modality>_0NNN name']);
    rec = load(fullfile(files(k).folder, files(k).name));
    tc.verifyTrue(all(isfield(rec, {'data', 'fs', 'description'})), [name ': data, fs, description']);
    tc.verifyClass(rec.data, 'double');
    tc.verifyTrue(ischar(rec.description) && numel(rec.description) > 20, [name ': description']);
    tc.verifyTrue(isscalar(rec.fs), [name ': fs']);
    if isnan(rec.fs) % no time axis (model parameters, filters of undocumented designs)
        tc.verifyTrue(contains(rec.description, 'fs is NaN'), [name ': fs']);
    else
        tc.verifyGreaterThan(rec.fs, 0, [name ': fs']);
        tc.verifyGreaterThanOrEqual(size(rec.data, 2), size(rec.data, 1), [name ': channels x samples']);
    end
    if isfield(rec, 'channel_names')
        tc.verifyEqual(numel(strsplit(rec.channel_names, ',')), size(rec.data, 1), [name ': channel_names']);
    end
    if isfield(rec, 'units') % one unit for all the channels, or one per channel
        tc.verifyTrue(ismember(numel(strsplit(rec.units, ',')), [1, size(rec.data, 1)]), [name ': units']);
    end
end
end

function test_record_names_are_globally_unique(tc)
% collection 1 (Tokarev): fetal_ecg_1NNN and its _processed version; no name is in both collections
root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
files = dir(fullfile(root, 'datasets', 'sample-data', '*.mat'));
tokarev = dir(fullfile(root, 'datasets', 'tokarev-fetal-ecg-dataset', 'records', '*.mat'));
if isempty(files) || isempty(tokarev)
    tc.assumeFail('datasets/ not available');
end
names = erase({tokarev.name}, '.mat');
tc.verifyTrue(all(~cellfun(@isempty, regexp(names, '^fetal_ecg_(1\d{3})(_processed)?$', 'once'))));
tc.verifyEmpty(intersect(erase({files.name}, '.mat'), names));
end

function test_predesigned_filters_load_with_unified_variables(tc)
root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
files = dir(fullfile(root, 'datasets', 'predesigned', '*.mat'));
if isempty(files)
    tc.assumeFail('datasets/ not available');
end
for k = 1 : numel(files)
    rec = load(fullfile(files(k).folder, files(k).name));
    tc.verifyEqual(sort(fieldnames(rec))', {'data', 'description', 'fs'}, files(k).name);
    tc.verifyEqual(size(rec.data, 1), 1, [files(k).name ': one row of coefficients']);
    tc.verifyTrue(isscalar(rec.fs) && ischar(rec.description) && numel(rec.description) > 20, files(k).name);
end
end
