function [data, fs, base_name] = load_and_preprocess_ecg(file_entry, lead_list)
% load_and_preprocess_ecg - Read an ECG record (WFDB, or an OSET MAT-file record) in microvolts and order its leads for feature extraction.
%
%   Two record formats are read:
%     - a WFDB record (header and signal files in the same folder;
%       file_entry names the header or the signal file), read in physical
%       units with WFDB-x (invalid samples are NaN);
%     - an OSET MAT-file record, as the sample records of
%       datasets/sample-data (a .mat file without a WFDB header of the same
%       name next to it), with the variables data (channels x samples), fs
%       (Hz), channel_names and units (comma-separated, one entry per
%       channel, or one unit for all) and, for ADC samples, adc_gain and
%       adc_zero: physical value = (data - adc_zero) ./ adc_gain. The units
%       are required (never assumed). The stored type is checked before any
%       conversion: integer samples are ADC counts and need adc_gain (finite,
%       nonzero, one value for all channels or one per channel); adc_zero is
%       optional, 0 when absent (finite, one value or one per channel);
%       floating-point samples without adc_gain are physical values and are
%       kept as they are (an adc_zero without adc_gain is an error); fs is a
%       finite positive scalar (Hz, not necessarily an integer).
%   Each channel is converted to microvolts (from mV or uV, the only units
%   accepted); all channels must share the same unit and gain, as expected
%   for a standard 12-lead record. The channels are then reordered to the
%   order of lead_list (lead names compared case-insensitively), so the
%   feature extractors always see the leads in the same row order. Every
%   requested lead must name exactly one channel of the record, and be
%   requested once.
%
% Syntax:
%   [data, fs, base_name] = load_and_preprocess_ecg(file_entry, lead_list)
%
% Inputs:
%   file_entry: One element of a dir() listing of the record files (fields
%       name and folder; e.g. rec001.hea or rec001.mat of a WFDB record,
%       ecg_0006.mat of an OSET record), or the path of the file (char or
%       string).
%   lead_list: Expected lead names, in the output row order (cell array of
%       char vectors or strings, or a string array; case-insensitive, each
%       given once).
%
% Outputs:
%   data: ECG (leads x samples, microvolts, in the order of lead_list).
%   fs: Sampling frequency (Hz).
%   base_name: Record name (file name without extension).
%
% Requirements:
%   WFDB-x, optional (wfdbx.read_record): only for WFDB records (OSET MAT-file records are read
%     without it); MATLAB package wfdbx, not a MathWorks toolbox, an optional package installed
%     separately (see matlab/README.md): https://github.com/alphanumericslab/wfdb-x
%
% Notes:
%   Errors: OSET:missingDependency when a WFDB record is read and WFDB-x
%   (an optional package, installed separately; see matlab/README.md) is
%   not on the path; load_and_preprocess_ecg:record when a .mat file
%   without a WFDB header lacks the OSET record variables (data, fs,
%   channel_names, units), its channel_names or units do not match its
%   channels, or its data, fs, adc_gain or adc_zero are invalid (integer
%   data without adc_gain, a zero or non-finite gain, a gain or zero vector
%   whose length is neither 1 nor the number of channels, a non-positive or
%   non-finite fs); an error for an unknown unit (other than mV and uV),
%   inconsistent units or gains, or a lead of lead_list missing from the
%   record; load_and_preprocess_ecg:leads for a lead given twice in
%   lead_list or a requested lead that names more than one channel of the
%   record (e.g. 'AVR' and 'aVR', equal case-insensitively). WFDB-x refuses an uncalibrated signal (gain 0) in physical
%   units.
%
% Example:
%   % The PTB-XL sample record of OSET (12 leads, 500 Hz, in mV), leads in the standard order
%   leads = {'I', 'II', 'III', 'aVR', 'aVL', 'aVF', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6'};
%   [data, fs, name] = load_and_preprocess_ecg(which('ecg_0006.mat'), leads);
%
%   % First WFDB record of a PhysioNet challenge folder
%   files = dir(fullfile(data_folder, '*.hea'));
%   [data, fs, name] = load_and_preprocess_ecg(files(1), leads);
%
% Revision History:
%   2026: First release (ECG feature extraction)
%   2026: The record is read with WFDB-x (wfdbx.read_record) instead of rdmat of
%       the WFDB toolbox; same samples, units, gains and lead names, except that
%       an uncalibrated signal (gain 0) is refused instead of scaled with the
%       default gain 200
%   2026: Lead lists given as cells of strings or string arrays are accepted
%   2026: Also reads an OSET MAT-file record (data, fs, channel_names, units,
%       and adc_gain and adc_zero for integer samples), as the sample records
%       of datasets/sample-data; a file path is accepted as well as a dir()
%       entry; WFDB records are read as before
%   2026: A missing WFDB-x raises OSET:missingDependency (require_wfdbx)
%   2026-12-24: The stored type and calibration of an OSET MAT-file record
%       are checked before any conversion: integer samples need adc_gain
%       (finite, nonzero, one value or one per channel); adc_zero is optional
%       (0 when absent) and finite; floating-point samples without adc_gain
%       are physical values, kept as they are; fs is a finite positive
%       scalar
%   2026 (v5.1.0): A lead requested twice in lead_list, and a requested lead
%       that names more than one channel of the record (names compared
%       case-insensitively), raise an error (the first matching channel was
%       taken, and a repeated name copied one channel twice)
%
% Authors:
%   Seyedeh Somayyeh Mousavi and Reza Sameni, 2026
%   Emory University, Georgia, USA
%   Reza Sameni, 2026: update
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

    convert_mv_um = 1000; % uV per mV

    % Record path without extension (WFDB-x finds the header and signal files)
    if ischar(file_entry) || isstring(file_entry)
        [data_path, base_name, ext] = fileparts(char(file_entry));
    else
        [~, base_name, ext] = fileparts(file_entry.name);
        data_path = file_entry.folder;
    end
    full_file_path = fullfile(data_path, base_name);

    if strcmpi(ext, '.mat') && ~isfile([full_file_path '.hea'])
        % OSET MAT-file record (no WFDB header next to it)
        [data, fs, unit, gain, challenge_str] = read_oset_record([full_file_path ext], base_name);
    else
        % Read the record in physical units with WFDB-x
        require_wfdbx('load_and_preprocess_ecg'); % error OSET:missingDependency without WFDB-x
        rec = wfdbx.read_record(full_file_path, 'physical', true); % invalid samples NaN
        data = rec.signals'; % channels x samples
        fs = rec.fs;
        unit = rec.units;
        unit(cellfun(@isempty, unit)) = {''}; % no units in the header
        gain = num2cell(rec.gains);
        challenge_str = rec.names;
    end

    n_channels = size(data, 1);

    % Convert every channel to microvolts
    for h = 1:n_channels

                unit_lower = lower(unit{h});
                if strcmp(unit_lower, 'mv')
                    convert_ratio = convert_mv_um;
                elseif strcmp(unit_lower, 'uv')
                    convert_ratio = 1;
                else
                    error("Unknown unit in signal %s (channel %d): '%s'", base_name, h, unit{h});
                end
                data(h, :) = convert_ratio * data(h, :);
    end

    % All channels must share one unit and gain
    if ~all(strcmp(unit, unit{1})) || ~all(cellfun(@(x) isequal(x, gain{1}), gain))
        error("Units or gains are not consistent in file: %s", base_name); 
    end
    % Reorder the channels to lead_list (case-insensitive lead names)
    lead_names = cellstr(string(lead_list)); % cells of strings or of char vectors, or a string array
    % Every requested lead once, and naming one channel only (never the first of several)
    wanted = lower(lead_names(:)');
    available = lower(cellstr(string(challenge_str)));
    available = available(:)';
    n_wanted = cellfun(@(w) sum(strcmp(w, wanted)), wanted);
    if any(n_wanted > 1)
        error('load_and_preprocess_ecg:leads', 'A lead is given twice in lead_list (%s): %s', ...
            strjoin(unique(wanted(n_wanted > 1)), ', '), base_name);
    end
    n_available = cellfun(@(w) sum(strcmp(w, available)), wanted);
    if any(n_available > 1)
        error('load_and_preprocess_ecg:leads', 'More than one channel is named %s (case-insensitive) in: %s', ...
            strjoin(unique(wanted(n_available > 1)), ', '), base_name);
    end
    if ~isequal(lower(challenge_str), lower(lead_names))
            
        [~, new_order] = ismember(lower(lead_names), lower(challenge_str));
        if any(new_order == 0)
            error("Mismatch in channel order or missing leads in: %s", base_name);
        end
        data = data(new_order, :);  
    end

end

function [data, fs, unit, gain, names] = read_oset_record(file, base_name)
% Physical samples (channels x samples), fs (Hz), units, gains and channel
% names of an OSET MAT-file record (variables data, fs, channel_names, units
% and, for integer samples, adc_gain and the optional adc_zero). The stored
% type and the metadata are checked before any conversion.
rec = load(file);
missing = setdiff({'data', 'fs', 'channel_names', 'units'}, fieldnames(rec), 'stable');
if ~isempty(missing)
    error('load_and_preprocess_ecg:record', ['Record %s is not a WFDB record (no header) and lacks ' ...
        'the OSET record variables %s'], base_name, strjoin(missing, ', '));
end
raw = rec.data;
is_int = isinteger(raw);
if ~ismatrix(raw) || ~(is_int || isfloat(raw)) || ~isreal(raw)
    error('load_and_preprocess_ecg:record', ['Record %s: data must be a real integer or floating-point ' ...
        'matrix (channels x samples)'], base_name);
end
n = size(raw, 1);
fs = rec.fs;
if ~isnumeric(fs) || ~isreal(fs) || ~isscalar(fs) || ~isfinite(fs) || fs <= 0
    error('load_and_preprocess_ecg:record', 'Record %s: fs must be a finite positive scalar (Hz)', base_name);
end
fs = double(fs);
names = strsplit(rec.channel_names, ',');
unit = strsplit(rec.units, ',');
if isscalar(unit)
    unit = repmat(unit, 1, n); % one unit for every channel
end
if numel(names) ~= n || numel(unit) ~= n
    error('load_and_preprocess_ecg:record', 'channel_names and units of record %s must name its %d channels', ...
        base_name, n);
end
if isfield(rec, 'adc_gain') % ADC samples: physical value = (data - adc_zero) ./ adc_gain, adc_zero 0 when absent
    gains = calibration(rec.adc_gain, 'adc_gain', n, base_name, true);
    zeros_ = zeros(n, 1);
    if isfield(rec, 'adc_zero')
        zeros_ = calibration(rec.adc_zero, 'adc_zero', n, base_name, false);
    end
    data = (double(raw) - zeros_) ./ gains;
elseif is_int % integer samples are ADC counts: never taken as physical values
    error('load_and_preprocess_ecg:record', ['Record %s: integer samples (ADC counts) need adc_gain ' ...
        '(physical value = (data - adc_zero) / adc_gain)'], base_name);
elseif isfield(rec, 'adc_zero')
    error('load_and_preprocess_ecg:record', 'Record %s: adc_zero is given without adc_gain', base_name);
else % floating-point samples in physical units, kept as they are
    data = double(raw);
    gains = ones(n, 1);
end
gain = num2cell(gains');
end

function v = calibration(v, key, n, base_name, nonzero)
% The values of the calibration variable key (adc_gain or adc_zero) of an OSET
% record, one per channel (column): real, finite (and nonzero if nonzero), one
% value for every channel or one per channel.
what = 'finite';
if nonzero, what = 'finite and nonzero'; end
if ~isnumeric(v) || ~isreal(v) || ~any(numel(v) == [1, n])
    error('load_and_preprocess_ecg:record', ['Record %s: %s must be real, %s, one value or one per channel ' ...
        '(%d channels), not %d values'], base_name, key, what, n, numel(v));
end
v = double(v(:));
if ~all(isfinite(v)) || (nonzero && any(v == 0))
    error('load_and_preprocess_ecg:record', ['Record %s: %s must be real, %s, one value or one per channel ' ...
        '(%d channels)'], base_name, key, what, n);
end
if isscalar(v), v = repmat(v, n, 1); end
end
