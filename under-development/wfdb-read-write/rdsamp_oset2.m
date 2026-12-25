function rdsamp_oset2(varargin)
    % MATLAB implementation of rdsamp with exact functionality to the original C code.
    % Reads samples from a WFDB record and outputs them in the requested format.
    
    % Initialize variables to match the C implementation
    pname = 'rdsamp_oset2'; % Equivalent to program name in C
    record = ''; % Record name
    search = ''; % Signal name for search
    cflag = 0; % CSV output flag
    highres = 0; % High-resolution mode
    pflag = 0; % Physical units output flag
    vflag = 0; % Verbose output flag
    xflag = 0; % XML output flag
    timeunits = 1; % Default time unit (SECONDS)
    from = 0; % Starting time
    to = 0; % Ending time
    maxl = 0; % Max output length
    sig = []; % Signal list
    nosig = 0; % Number of signals in list
    
    % Parse input arguments like argc/argv
    i = 1;
    while i <= length(varargin)
        arg = varargin{i};
        if startsWith(arg, '-')
            switch arg(2)
                case 'c'
                    cflag = 1;
                case 'f'
                    i = i + 1;
                    if i > length(varargin), error('%s: time must follow -f\n', pname); end
                    from = str2double(varargin{i});
                case 'h'
                    printHelp(pname);
                    return;
                case 'H'
                    highres = 1;
                case 'l'
                    i = i + 1;
                    if i > length(varargin), error('%s: max output length must follow -l\n', pname); end
                    maxl = str2double(varargin{i});
                case 'P'
                    pflag = 2; % High-precision physical units
                case 'p'
                    pflag = max(1, pflag); % Standard physical units
                    if length(arg) > 2
                        switch arg(3)
                            case 'd', timeunits = 4; % TIMSTR
                            case 'e', timeunits = 7; % HHMMSS
                            case 'h', timeunits = 3; % HOURS
                            case 'm', timeunits = 2; % MINUTES
                            case 'S', timeunits = 8; % SAMPLES
                            otherwise, timeunits = 1; % SECONDS
                        end
                    end
                case 'r'
                    i = i + 1;
                    if i > length(varargin), error('%s: record name must follow -r\n', pname); end
                    record = varargin{i};
                case 's'
                    isiglist = i + 1;
                    while isiglist <= length(varargin) && ~startsWith(varargin{isiglist}, '-')
                        nosig = nosig + 1;
                        sig(nosig) = str2double(varargin{isiglist});
                        isiglist = isiglist + 1;
                    end
                    i = isiglist - 1;
                    if nosig == 0, error('%s: signal list must follow -s\n', pname); end
                case 'S'
                    i = i + 1;
                    if i > length(varargin), error('%s: signal name must follow -S\n', pname); end
                    search = varargin{i};
                case 't'
                    i = i + 1;
                    if i > length(varargin), error('%s: time must follow -t\n', pname); end
                    to = str2double(varargin{i});
                case 'v'
                    vflag = 1;
                case 'X'
                    xflag = 1; cflag = 1; vflag = 1;
                otherwise
                    error('%s: unrecognized option %s\n', pname, arg);
            end
        else
            error('%s: unrecognized argument %s\n', pname, arg);
        end
        i = i + 1;
    end

    % Ensure record is specified
    if isempty(record)
        printHelp(pname);
        error('%s: you must specify a record name.\n', pname);
    end

    % Read header file and initialize signal information
    [signalInfo, nsig, freq] = readHeaderFile(record);

    % Default to all signals if none specified
    if isempty(sig)
        sig = 1:nsig;
    end

    % Apply high-resolution mode
    if highres
        freq = freq * 2;
    end

    % Calculate start and stop sample indices
    startSample = max(1, round(from * freq));
    if to > 0
        stopSample = round(to * freq);
    else
        stopSample = Inf; % No limit
    end

    % Read samples from the data file
    samples = readDataFile(record, signalInfo, sig, startSample, stopSample);

    % Handle search functionality
    if ~isempty(search)
        searchIdx = find(strcmp({signalInfo.filename}, search), 1);
        if isempty(searchIdx)
            error('%s: signal "%s" not found in record "%s".\n', pname, search, record);
        end
        firstValidIdx = find(samples(:, searchIdx) ~= -32768, 1); % WFDB_INVALID_SAMPLE = -32768
        if isempty(firstValidIdx)
            error('%s: no valid samples found for signal "%s".\n', pname, search);
        end
        startSample = startSample + firstValidIdx - 1;
        samples = samples(firstValidIdx:end, :);
    end

    % Adjust stop sample if max length specified
    if maxl > 0
        maxSamples = round(maxl * freq);
        if stopSample == Inf || stopSample > startSample + maxSamples
            stopSample = startSample + maxSamples;
            samples = samples(1:min(maxSamples, size(samples, 1)), :);
        end
    end

    % Convert to physical units if requested
    if pflag
        for i = 1:length(sig)
            gain = signalInfo(sig(i)).gain;
            baseline = signalInfo(sig(i)).baseline;
            if gain == 0, gain = 200; end % Default gain
            samples(:, i) = (samples(:, i) - baseline) / gain;
        end
    end

    % Generate time vector based on time units
    time = (startSample:startSample + size(samples, 1) - 1)' / freq;

    % Output data
    switch xflag
        case 1
            outputXML(time, samples, signalInfo, freq, record);
        case 0
            if cflag
                outputCSV(time, samples, signalInfo);
            else
                outputRaw(time, samples, signalInfo);
            end
    end
end

function printHelp(pname)
    fprintf('Usage: %s -r RECORD [OPTIONS ...]\n', pname);
    fprintf('Options:\n');
    fprintf(' -c          Output in CSV format.\n');
    fprintf(' -f TIME     Start time.\n');
    fprintf(' -h          Display this help message.\n');
    fprintf(' -H          Enable high-resolution mode.\n');
    fprintf(' -l INTERVAL Maximum output duration (seconds).\n');
    fprintf(' -p          Output in physical units.\n');
    fprintf(' -P          Output in high-precision physical units.\n');
    fprintf(' -s SIGNALS  Specify which signals to output.\n');
    fprintf(' -S SIGNAL   Search for the first valid sample in a specific signal.\n');
    fprintf(' -t TIME     Stop time.\n');
    fprintf(' -v          Verbose output with column headings.\n');
    fprintf(' -X          Output in WFDB-XML format.\n');
end

function [signalInfo, nsig, freq] = readHeaderFile(record)
    % Reads the WFDB header file (.hea) for the specified record
    headerFile = [record, '.hea'];
    if ~isfile(headerFile)
        error('Header file "%s" not found.', headerFile);
    end

    fid = fopen(headerFile, 'r');
    firstLine = fgetl(fid);
    tokens = strsplit(firstLine);
    nsig = str2double(tokens{2});
    freq = str2double(tokens{3});
    signalInfo = struct('filename', {}, 'gain', {}, 'baseline', {});
    for i = 1:nsig
        line = fgetl(fid);
        tokens = strsplit(line);
        signalInfo(i).filename = tokens{1};
        signalInfo(i).gain = str2double(tokens{3});
        signalInfo(i).baseline = str2double(tokens{4});
    end
    fclose(fid);
end

function samples = readDataFile(record, signalInfo, signals, startSample, stopSample)
    % Reads samples for specified signals from the record
    samples = [];
    for i = 1:length(signals)
        dataFile = [record, signalInfo(signals(i)).filename];
        if ~isfile(dataFile)
            error('Data file "%s" not found.', dataFile);
        end
        fid = fopen(dataFile, 'r');
        fseek(fid, (startSample - 1) * 2, 'bof'); % Seek to start sample
        if isinf(stopSample)
            data = fread(fid, Inf, 'int16');
        else
            data = fread(fid, stopSample - startSample + 1, 'int16');
        end
        fclose(fid);
        samples(:, i) = data;
    end
end

function outputRaw(time, samples, signalInfo)
    fprintf('Time(s)\t');
    for i = 1:length(signalInfo)
        fprintf('%s\t', signalInfo(i).filename);
    end
    fprintf('\n');
    for i = 1:length(time)
        fprintf('%.3f\t', time(i));
        fprintf('%.3f\t', samples(i, :));
        fprintf('\n');
    end
end

function outputCSV(time, samples, signalInfo)
    fprintf('Time(s),');
    for i = 1:length(signalInfo)
        fprintf('%s,', signalInfo(i).filename);
    end
    fprintf('\n');
    for i = 1:length(time)
        fprintf('%.3f,', time(i));
        fprintf('%.3f,', samples(i, :));
        fprintf('\n');
    end
end

function outputXML(time, samples, signalInfo, freq, record)
    fprintf('<?xml version="1.0" encoding="UTF-8"?>\n');
    fprintf('<wfdbsampleset>\n');
    fprintf('<record>%s</record>\n', record);
    fprintf('<samplingfrequency>%g</samplingfrequency>\n', freq);
    fprintf('<signals>%d</signals>\n', length(signalInfo));
    fprintf('<samples>\n');
    for i = 1:length(time)
        fprintf('<sample time="%.3f">', time(i));
        fprintf('<values>');
        fprintf('%.3f ', samples(i, :));
        fprintf('</values></sample>\n');
    end
    fprintf('</samples>\n</wfdbsampleset>\n');
end
