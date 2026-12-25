function [samples, signalInfo, nsig, freq] = rdsamp_oset(varargin)
    % MATLAB version of the rdsamp utility.
    % Reads signal data from WFDB-compatible records, supporting a variety of
    % options for filtering, output formats, and physical unit conversion.

    % Parse input arguments
    p = inputParser;
    addParameter(p, 'record', '', @ischar);
    addParameter(p, 'format', 'raw', @(x) ismember(lower(x), {'raw', 'csv', 'xml'}));
    addParameter(p, 'physical', false, @islogical);
    addParameter(p, 'high_precision', false, @islogical);
    addParameter(p, 'start_time', 0, @(x) isnumeric(x) && x >= 0);
    addParameter(p, 'stop_time', Inf, @(x) isnumeric(x) && x >= 0);
    addParameter(p, 'signals', [], @isnumeric);
    addParameter(p, 'highres', false, @islogical);
    addParameter(p, 'search', '', @ischar);
    addParameter(p, 'verbose', false, @islogical);

    parse(p, varargin{:});
    opts = p.Results;

    % Validate record input
    if isempty(opts.record)
        error('You must specify a record using the "record" parameter.');
    end

    % Read the header file
    [signalInfo, nsig, freq] = readHeaderFile(opts.record);

    % Validate signals
    if isempty(opts.signals)
        opts.signals = 1:nsig; % Default to all signals
    elseif any(opts.signals < 1) || any(opts.signals > nsig)
        error('Signal indices must be between 1 and %d.', nsig);
    end

    % Calculate sample range
    startSample = max(1, round(opts.start_time * freq));
    if isinf(opts.stop_time)
        stopSample = Inf; % Read until the end
    else
        stopSample = round(opts.stop_time * freq);
    end

    % Enable high-resolution mode if requested
    if opts.highres
        fprintf('High-resolution mode enabled.\n');
        freq = freq * 2; % Example: double the frequency for high-res signals
    end

    % Read samples
    samples = readDataFile(opts.record, signalInfo, opts.signals, startSample, stopSample);

    % If search mode is enabled, find the first valid sample
    if ~isempty(opts.search)
        searchSignalIdx = find(strcmp({signalInfo(:).filename}, opts.search), 1);
        if isempty(searchSignalIdx)
            error('Signal "%s" not found in the record.', opts.search);
        end
        firstValidIdx = find(samples(:, searchSignalIdx) ~= -32768, 1);
        if isempty(firstValidIdx)
            error('No valid samples found in signal "%s".', opts.search);
        end
        startSample = startSample + firstValidIdx - 1;
        samples = samples(firstValidIdx:end, :);
    end

    % Convert to physical units if requested
    if opts.physical || opts.high_precision
        for i = 1:length(opts.signals)
            sigIdx = opts.signals(i);
            gain = signalInfo(sigIdx).gain;
            baseline = signalInfo(sigIdx).baseline;
            samples(:, i) = (samples(:, i) - baseline) / gain;
        end
    end

    % Print column headers if verbose output is requested
    if opts.verbose
        fprintf('Time (s)\t');
        for i = opts.signals
            fprintf('Signal %d (%s)\t', i, signalInfo(i).units);
        end
        fprintf('\n');
    end

    % Output format handling
    switch opts.format
        case 'raw'
            disp(samples);
        case 'csv'
            csvFileName = sprintf('%s_output.csv', opts.record);
            writematrix(samples, csvFileName);
            fprintf('Data saved to CSV file: %s\n', csvFileName);
        case 'xml'
            xmlFileName = sprintf('%s_output.xml', opts.record);
            structOutput.time = (startSample:stopSample)' / freq;
            structOutput.samples = samples;
            structOutput.signalInfo = signalInfo(opts.signals);
            xml_write(xmlFileName, structOutput);
            fprintf('Data saved to XML file: %s\n', xmlFileName);
    end
end

function [signalInfo, nsig, freq] = readHeaderFile(record)
    % Reads the header (.hea) file to extract metadata about the record.
    headerFile = [record, '.hea'];
    if ~isfile(headerFile)
        error('Header file "%s" not found.', headerFile);
    end

    fid = fopen(headerFile, 'r');
    if fid == -1
        error('Could not open header file "%s".', headerFile);
    end

    firstLine = fgetl(fid);
    tokens = strsplit(strtrim(firstLine));
    if numel(tokens) < 3
        fclose(fid);
        error('Invalid header format: insufficient metadata.');
    end

    nsig = str2double(tokens{2}); % Number of signals
    freq = str2double(tokens{3}); % Sampling frequency

    % Initialize the signalInfo structure
    signalInfo = struct('filename', {}, 'gain', {}, 'baseline', {}, ...
                        'format', {}, 'units', {}, 'description', {}, 'checksum', {});

    % Parse signal lines
    signalIndex = 1;
    while ~feof(fid)
        line = strtrim(fgetl(fid));
        if startsWith(line, '#') || isempty(line)
            continue;
        end

        tokens = strsplit(line);
        if numel(tokens) < 8
            fclose(fid);
            error('Invalid signal line: insufficient fields.');
        end

        signalInfo(signalIndex).filename = tokens{1};
        signalInfo(signalIndex).format = str2double(tokens{2});
        [gain, units] = parseGainAndUnits(tokens{3});
        signalInfo(signalIndex).gain = gain;
        signalInfo(signalIndex).units = units;
        signalInfo(signalIndex).baseline = str2double(tokens{5});
        signalInfo(signalIndex).checksum = str2double(tokens{7});
        if numel(tokens) > 8
            signalInfo(signalIndex).description = strjoin(tokens(8:end), ' ');
        else
            signalInfo(signalIndex).description = '';
        end
        signalIndex = signalIndex + 1;
    end
    fclose(fid);
end

function [gain, units] = parseGainAndUnits(gainStr)
    % Parse the gain and units from a string like "200(0)/mV".
    gainPattern = '([+-]?[0-9]*\.?[0-9]+)';
    unitsPattern = '/([a-zA-Z0-9]+)';
    gainMatch = regexp(gainStr, gainPattern, 'match');
    if ~isempty(gainMatch)
        gain = str2double(gainMatch{1});
    else
        gain = NaN;
    end
    unitsMatch = regexp(gainStr, unitsPattern, 'tokens');
    if ~isempty(unitsMatch)
        units = unitsMatch{1}{1};
    else
        units = '';
    end
end

function samples = readDataFile(record, signalInfo, signals, startSample, stopSample)
    % Read data samples from signal files, including format 212 support.
    numSignals = length(signals);

    % Determine the total number of samples to be read
    numSamplesToRead = stopSample - startSample + 1;

    % Initialize the samples matrix
    samples = zeros(numSamplesToRead, numSignals);

    % Loop over each selected signal
    for i = 1:numSignals
        signalIdx = signals(i);
        dataFile = signalInfo(signalIdx).filename;

        if ~isfile(dataFile)
            error('Data file "%s" not found.', dataFile);
        end

        fid = fopen(dataFile, 'r');
        if fid == -1
            error('Could not open data file "%s".', dataFile);
        end

        format = signalInfo(signalIdx).format;

        try
            if format == 16
                % Standard 16-bit integer format
                precision = 'int16';
                fseek(fid, (startSample - 1) * 2, 'bof');
                data = fread(fid, numSamplesToRead, precision);

            elseif format == 8
                % Standard 8-bit integer format
                precision = 'int8';
                fseek(fid, (startSample - 1), 'bof');
                data = fread(fid, numSamplesToRead, precision);

            elseif format == 212
                % Format 212: Compact 3-byte encoding for two signals
                % Seek to the correct position in the data file
                fseek(fid, floor((startSample - 1) * 1.5), 'bof');
                rawData = fread(fid, ceil(numSamplesToRead * 1.5), 'uint8');

                % Decode the 212 format data
                data = decode212(rawData, numSamplesToRead);

            else
                error('Unsupported data format: %d', format);
            end
            fclose(fid);

            % Store the data in the correct column
            samples(:, i) = data;

        catch err
            fclose(fid);
            rethrow(err);
        end
    end
end

function decodedSamples = decode212(rawData, numSamplesToRead)
    % Decodes WFDB 212 format data (2 signals packed in 3 bytes).
    numRecords = floor(length(rawData) / 3); % Number of 3-byte blocks
    decodedSamples = zeros(numSamplesToRead, 1); % Initialize output array

    % Iterate over each 3-byte block
    for i = 1:numRecords
        if i > numSamplesToRead
            break;
        end

        % Extract 3 bytes from raw data
        byte1 = rawData(3 * (i - 1) + 1);
        byte2 = rawData(3 * (i - 1) + 2);
        byte3 = rawData(3 * (i - 1) + 3);

        % Decode the two signals
        sample1 = bitshift(byte2, -4) + bitshift(byte1, 8);
        sample2 = bitshift(bitand(byte2, 15), 8) + byte3;

        % Adjust for signed 12-bit values
        if sample1 >= 2048
            sample1 = sample1 - 4096;
        end
        if sample2 >= 2048
            sample2 = sample2 - 4096;
        end

        % Store the decoded samples
        decodedSamples(2 * i - 1) = sample1;
        if 2 * i <= numSamplesToRead
            decodedSamples(2 * i) = sample2;
        end
    end
end
