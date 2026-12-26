function tests = test_toolbox_requirements
% test_toolbox_requirements - The toolbox table (devtools/matlab_toolboxes.csv) lists
%   every MathWorks product that the shipped functions need: MATLAB's
%   matlab.codetools.requiredFilesAndProducts is run on every public function of
%   matlab/tools, and a reported product without a row for that function fails the
%   test (v5.1.0, audit 14-07: ppg_interval_features and sqi_fetal_band_energy needed
%   the Signal Processing Toolbox without saying so). The analysis is transitive and
%   static, so it also reports products reached only on a code path that the
%   function never takes: those pairs are listed in not_needed below, with the reason
%   (the same list as NOT_NEEDED of devtools/matlab_requirements.py).
%
%   Reza Sameni, 2026
%   The Open-Source Electrophysiological Toolbox
%   https://github.com/alphanumericslab/OSET
tests = functiontests(localfunctions);
end

function list = not_needed()
% {function, product, reason}
list = {
    'peak_det_two_stage_matched_filter', 'Signal Processing Toolbox', ...
        'calls peak_det_matched_filter_pwr_env in its causal mode only, which does not reach filtfilt'
    };
end

function test_missing_rows_reports_a_product_without_a_row(tc)
% the comparison itself: a product without a row is reported, a listed or excepted one is not
rows = struct('function', {'f', 'g'}, 'toolbox', {'Signal Processing Toolbox', 'Wavelet Toolbox'});
needs = {'f', 'Signal Processing Toolbox'; 'f', 'Wavelet Toolbox'; 'g', 'Wavelet Toolbox'; 'h', 'Optimization Toolbox'};
missing = missing_rows(needs, rows, {'h', 'Optimization Toolbox', 'never reached'});
tc.verifyEqual(missing, {'f: Wavelet Toolbox'});
missing = missing_rows(needs, rows, cell(0, 3));
tc.verifyEqual(missing, {'f: Wavelet Toolbox'; 'h: Optimization Toolbox'});
end

function test_every_required_product_has_a_row(tc)
root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))); % the repository root
rows = read_rows(fullfile(root, 'devtools', 'matlab_toolboxes.csv'));
files = dir(fullfile(root, 'matlab', 'tools', '**', '*.m'));
needs = cell(0, 2);
for k = 1 : numel(files)
    rel = strrep(files(k).folder, fullfile(root, 'matlab', 'tools'), '');
    parts = strsplit(rel, filesep);
    if any(ismember({'deprecated', 'private'}, parts)) || any(strncmp(parts, '@', 1)) || any(strncmp(parts, '+', 1))
        continue
    end
    [~, name] = fileparts(files(k).name);
    try
        [~, products] = matlab.codetools.requiredFilesAndProducts(fullfile(files(k).folder, files(k).name));
    catch err
        tc.verifyFail(sprintf('%s: requiredFilesAndProducts failed: %s', name, err.message));
        continue
    end
    for i = 1 : numel(products)
        if ~strcmp(products(i).Name, 'MATLAB')
            needs(end + 1, :) = {name, products(i).Name}; %#ok<AGROW>
        end
    end
end
tc.assertNotEmpty(needs, 'no toolbox reported for any function: the analysis did not run');
missing = missing_rows(needs, rows, not_needed());
tc.verifyEmpty(missing, sprintf(['functions that need a product without a row in devtools/matlab_toolboxes.csv ' ...
    '(add the row and run python devtools/matlab_requirements.py, or the reason to not_needed here and to ' ...
    'NOT_NEEDED of that script):\n  %s'], strjoin(missing, '\n  ')));
end

function missing = missing_rows(needs, rows, excepted)
% needs: {function, product} pairs reported by MATLAB; rows: the CSV rows (function, toolbox);
% excepted: {function, product, reason}. Returns the pairs that have neither a row nor an exception.
missing = cell(0, 1);
for k = 1 : size(needs, 1)
    f = needs{k, 1}; p = needs{k, 2};
    listed = any(strcmp({rows.function}, f) & strcmp({rows.toolbox}, p));
    skip = any(strcmp(excepted(:, 1), f) & strcmp(excepted(:, 2), p));
    if ~listed && ~skip
        missing{end + 1, 1} = sprintf('%s: %s', f, p); %#ok<AGROW>
    end
end
missing = unique(missing);
end

function rows = read_rows(file)
% the function and toolbox columns of the CSV (the first two; quoted text only appears after them)
lines = strsplit(strtrim(fileread(file)), newline);
rows = struct('function', {}, 'toolbox', {});
for k = 2 : numel(lines)
    c = strsplit(strtrim(lines{k}), ',');
    if numel(c) >= 2
        rows(end + 1) = struct('function', c{1}, 'toolbox', c{2}); %#ok<AGROW>
    end
end
end
