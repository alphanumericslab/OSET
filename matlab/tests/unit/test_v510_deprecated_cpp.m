function tests = test_v510_deprecated_cpp
% Regression tests of the v5.1.0 fixes of the deprecated wrappers and of the C++ counterparts:
%   - deprecations.csv has exactly four fields in every row, and no row or wrapper help cites an
%     unshipped record;
%   - every wrapper in matlab/tools/deprecated names, in its first help line, a replacement that
%     exists and is the new_name of its deprecations.csv row;
%   - a table of legacy calls (one or more per wrapper; 165 of the wrappers): each call runs, warns
%     that the name is deprecated (the warning names the replacement), and, for the pass-through
%     wrappers, returns exactly what the replacement returns for the same arguments;
%   - the three names of OSET v4 that version 5.0.0 had dropped (easi_source_separation,
%     sca_notch_filter, sca_nsca_component_analysis) are wrappers again;
%   - help ECGBeatFitter gives the call the wrapper accepts;
%   - trimmed_filter sorts NaN samples last: the values of the C++ test
%     (cpp/trimmed-mean-filter/trimmed_filter_test.cpp) and of the Python test.
% Mirrors python/tests/unit/test_v510_deprecated_cpp.py (static checks and trimmed_filter).
tests = functiontests(localfunctions);
end

function setupOnce(tc)
tc.TestData.w = warning;
tc.TestData.vis = get(0, 'DefaultFigureVisible');
set(0, 'DefaultFigureVisible', 'off');
tc.TestData.root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
tc.TestData.dep = fullfile(tc.TestData.root, 'matlab', 'tools', 'deprecated');
end

function teardownOnce(tc)
warning(tc.TestData.w);
set(0, 'DefaultFigureVisible', tc.TestData.vis);
close all force;
end

function rows = csv_rows(tc)
% The rows of deprecations.csv as cell arrays of fields (quoted fields may hold commas)
txt = fileread(fullfile(tc.TestData.root, 'deprecations.csv'));
lines = regexp(strtrim(txt), '\r?\n', 'split');
rows = cell(numel(lines), 1);
for k = 1 : numel(lines)
    line = lines{k}; fields = {}; cur = ''; quoted = false; i = 1;
    while i <= numel(line)
        ch = line(i);
        if quoted
            if ch == '"' && i < numel(line) && line(i + 1) == '"'
                cur(end + 1) = '"'; i = i + 1; %#ok<AGROW>
            elseif ch == '"'
                quoted = false;
            else
                cur(end + 1) = ch; %#ok<AGROW>
            end
        elseif ch == '"'
            quoted = true;
        elseif ch == ','
            fields{end + 1} = cur; cur = ''; %#ok<AGROW>
        else
            cur(end + 1) = ch; %#ok<AGROW>
        end
        i = i + 1;
    end
    fields{end + 1} = cur; %#ok<AGROW>
    rows{k} = fields;
end
end

function [target, generic] = wrapper_info(file)
% target: the replacement named in the first help line ('' if none); generic: true for a pass-through
% wrapper ([varargout{1:nargout}] = target(varargin{:}) after the warning, and nothing else)
txt = fileread(file);
tok = regexp(txt, '^%\s*\w+ - Deprecated: use (\w+) instead', 'tokens', 'once', 'lineanchors');
target = '';
if ~isempty(tok), target = tok{1}; end
code = regexp(txt, '\r?\n', 'split');
code = strtrim(code(cellfun(@(l) ~isempty(strtrim(l)) && ~strncmp(strtrim(l), '%', 1), code)));
generic = numel(code) == 3 && ~isempty(regexp(code{1}, '^function varargout = \w+\(varargin\)$', 'once')) ...
    && strncmp(code{2}, 'warning(', 8) ...
    && strcmp(code{3}, ['[varargout{1:nargout}] = ' target '(varargin{:});']);
end

% 11-08: every row of deprecations.csv has four fields (two rows had an unquoted comma in the notes)

function test_deprecations_csv_has_four_fields(tc)
rows = csv_rows(tc);
tc.assertGreaterThan(numel(rows), 200);
tc.verifyEqual(rows{1}(:)', {'old_name', 'new_name', 'notes', 'decision'});
for k = 1 : numel(rows)
    tc.verifyEqual(numel(rows{k}), 4, sprintf('deprecations.csv line %d has %d fields', k, numel(rows{k})));
end
end

% 11-13: no citation of the unshipped migration record in the wrappers or the table

function test_no_citation_of_unshipped_records(tc)
files = dir(fullfile(tc.TestData.dep, '*.m'));
for k = 1 : numel(files)
    txt = fileread(fullfile(files(k).folder, files(k).name));
    tc.verifyEmpty(regexp(txt, 'matlab_issues|open issues \d', 'once'), [files(k).name ' cites an unshipped record']);
end
txt = fileread(fullfile(tc.TestData.root, 'deprecations.csv'));
tc.verifyEmpty(regexp(txt, 'matlab_issues|open issues \d', 'once'), 'deprecations.csv cites an unshipped record');
end

% 11-11 (static): the replacement named by each wrapper exists and is the one of deprecations.csv

function test_every_wrapper_names_an_existing_replacement(tc)
rows = csv_rows(tc);
table = containers.Map(cellfun(@(r) r{1}, rows(2 : end), 'UniformOutput', false), ...
    cellfun(@(r) r{2}, rows(2 : end), 'UniformOutput', false));
files = dir(fullfile(tc.TestData.dep, '*.m'));
tc.assertGreaterThan(numel(files), 200);
for k = 1 : numel(files)
    [~, name] = fileparts(files(k).name);
    tc.verifyTrue(isKey(table, name), [name ': no row in deprecations.csv']);
    if ~isKey(table, name), continue; end
    file = fullfile(files(k).folder, files(k).name);
    target = wrapper_info(file);
    if isempty(table(name))
        continue; % deprecated without a replacement: the help explains why
    end
    if ~isempty(target)
        tc.verifyEqual(target, table(name), [name ': the help names ' target ', deprecations.csv ' table(name)]);
    else
        % a help that is not in the one-line form (kept legacy helps): it must name the replacement
        tc.verifyNotEmpty(regexp(fileread(file), ['(?<![A-Za-z0-9_])' table(name) '(?![A-Za-z0-9_])'], 'once'), ...
            [name ': the file does not name its replacement ' table(name)]);
    end
    w = which(table(name));
    tc.verifyNotEmpty(w, [name ': the replacement ' table(name) ' does not exist']);
    tc.verifyTrue(~contains(w, [filesep 'deprecated' filesep]) || strcmp(name, 'heart_rate_fragmentation0') ...
        || ~isempty(dir(fullfile(tc.TestData.root, 'matlab', 'tools', '**', [table(name) '.m']))), ...
        [name ': the replacement ' table(name) ' is itself deprecated']);
end
end

% 11-09: the three v4 names dropped by 5.0.0 are wrappers again

function test_v4_names_dropped_by_5_0_0_are_wrappers(tc)
rng(1); fs = 500; n = 4000; t = (0 : n - 1)/fs;
x = [sin(2*pi*5*t) + 0.5*sin(2*pi*50*t); cos(2*pi*7*t) - 0.3*sin(2*pi*50*t); 0.1*randn(1, n) + 0.2*sin(2*pi*50*t)];
warning('off', 'all');
rng(0); [y1, B1, c1] = easi_source_separation(x, 2, 0.01, 1);
rng(0); [y2, B2, c2] = easi(x, 2, 0.01, 1);
tc.verifyEqual({y1, B1, c1}, {y2, B2, c2});
[s1, W1, A1, Bm1, C1] = sca_notch_filter(x, [50 100], [30 30], fs);
[s2, W2, A2, Bm2, C2] = notch_filter_sca(x, [50 100], [30 30], fs);
tc.verifyEqual({s1, W1, A1, Bm1, C1}, {s2, W2, A2, Bm2, C2});
for order = {'forward', 'backward'}
    [y1, W1, A1] = sca_nsca_component_analysis(x, 4/fs, 6/fs, 1 : 800, order{1});
    [y2, W2, A2] = sca_nsca(x, 4/fs, 6/fs, 1 : 800, order{1});
    tc.verifyEqual({y1, W1, A1}, {y2, W2, A2});
end
warning('on', 'all');
tc.verifyWarning(@() sca_nsca_component_analysis(x, 4/fs, 6/fs, 1 : 800, 'forward'), '');
end

% 11-12: the help of ECGBeatFitter gives the call of the wrapper (ECGmean, ECGsd, meanphase)

function test_ecg_beat_fitter_help_and_call(tc)
h = help('ECGBeatFitter');
tc.verifyNotEmpty(regexp(h, 'ECGBeatFitter - Deprecated: use ecg_beat_fitter_gmm_gui instead', 'once'));
tc.verifyNotEmpty(regexp(h, 'ECGBeatFitter\(ECGmean, ECGsd, meanphase', 'once'));
tc.verifyEmpty(regexp(h, 'ECGBeatFitter\(ECG,\s*Phase', 'once'), 'the help still gives the two-argument form');
phase = linspace(-pi, pi, 200); beat = exp(-phase.^2/(2*0.1^2)) + 0.2*exp(-(phase - 1.2).^2/(2*0.3^2));
warning('off', 'all');
opt = struct('interactive', false, 'init_phases', [0 1.2]);
p1 = ECGBeatFitter(beat, [], phase, '', 'beat', opt);
p2 = ecg_beat_fitter_gmm_gui(beat, [], phase, '', 'beat', opt);
tc.verifyEqual(p1, p2);
tc.verifyEqual(numel(p1), 6);
end

% 11-11: a wrapper that converts its arguments (window lengths in samples to seconds)

function test_ek_smoother_wrapper_converts_the_windows(tc)
fs = 250; n = 1000; th = mod(2*pi*1.2*(0 : n - 1)/fs + pi, 2*pi) - pi;
rng(2); Y = [th; exp(-th.^2/(2*0.1^2)) + 0.02*randn(1, n)];
inits = [1, 0.1, 0, 2*pi*1.2, fs];
args = {Y, [th(1); Y(2, 1)], diag([1e-2 1e-2]), diag([1e-3 1e-4 1e-4 1e-2 1e-3]), diag([1e-2 4e-4]), zeros(5, 1), zeros(2, 1), inits};
warning('off', 'all');
[a1, b1, c1, d1, e1] = EKSmoother(args{:}, 125, [], 1, 250);
[a2, b2, c2, d2, e2] = ecg_den_ekf_smoother(args{:}, 124.5/fs, [], 1, 249.5/fs);
tc.verifyEqual({a1, b1, c1, d1, e1}, {a2, b2, c2, d2, e2});
tc.verifyTrue(all(isfinite(c1(:))));
end

% 11-11 (dynamic): legacy calls of the wrappers

function test_legacy_calls_run_warn_and_match_the_replacement(tc)
C = legacy_calls();
D = legacy_data();
rows = csv_rows(tc);
table = containers.Map(cellfun(@(r) r{1}, rows(2 : end), 'UniformOutput', false), ...
    cellfun(@(r) r{2}, rows(2 : end), 'UniformOutput', false));
compared = 0;
% the plotting wrappers print a page (LandscapePage.pdf) to the current folder: run in a temporary one
work = tempname; mkdir(work); here = cd(work);
restore = onCleanup(@() leave(here, work));
for i = 1 : size(C, 1)
    name = C{i, 1}; nout = C{i, 2}; args = C{i, 3};
    tag = sprintf('%s(%s)', name, args);
    [target, generic] = wrapper_info(fullfile(tc.TestData.dep, [name '.m']));
    try
        [out, txt] = run_call(D, name, nout, args);
    catch e
        tc.verifyFail(sprintf('%s: %s', tag, e.message));
        close all force;
        continue;
    end
    close all force;
    tc.verifyNotEmpty(regexpi(txt, 'deprecated', 'once'), [tag ': no deprecation warning']);
    if ~isempty(table(name)) && ~strcmp(name, 'heart_rate_fragmentation0')
        tc.verifyTrue(contains(txt, table(name)), [tag ': the warning does not name ' table(name)]);
    end
    if generic
        ref = run_call(D, target, nout, args);
        close all force;
        tc.verifyTrue(isequaln(out, ref), [tag ': differs from ' target ' with the same arguments']);
        compared = compared + 1;
    end
end
tc.verifyGreaterThan(compared, 30);
end

function leave(here, work)
cd(here);
close all force;
if exist(work, 'dir'), rmdir(work, 's'); end
end

function [c, txt] = run_call(D, name, nout, args) %#ok<INUSD>
% Evaluates name(args) with nout outputs on the data of legacy_data (same random state for every call);
% txt is what the call printed (its warnings)
x1 = D.x1; x3 = D.x3; fs = D.fs; N = D.N; t = D.t; f = D.f; idx = D.idx; peaks = D.peaks; peaks2 = D.peaks2; %#ok<NASGU>
tmpl = D.tmpl; M1 = D.M1; M2 = D.M2; alphai = D.alphai; bi = D.bi; tetai = D.tetai; phase = D.phase; %#ok<NASGU>
mb = D.mb; mp = D.mp; T0 = D.T0; T1 = D.T1; %#ok<NASGU>
c = cell(1, nout);
warning('on', 'all'); warning('off', 'backtrace');
rng(0);
if nout == 0
    txt = evalc([name '(' args ');']);
else
    txt = evalc(['[c{:}] = ' name '(' args ');']);
end
end

function D = legacy_data()
% A synthetic ECG-like record (500 Hz, 10 s, 1.2 beats/s), three mixtures of it, its R peaks, phase and mean beat
w = warning('off', 'all'); restore = onCleanup(@() warning(w));
D.fs = 500; D.N = 5000; D.t = (0 : D.N - 1)/D.fs; rng(1); D.f = 1.2;
D.idx = round(0.3*D.fs) : round(D.fs/D.f) : D.N - 150; D.peaks = zeros(1, D.N); D.peaks(D.idx) = 1;
g = @(s) exp(-(-150 : 150).^2/(2*s^2));
D.tmpl = g(5); D.tmpl = D.tmpl(126 : 176);
clean = conv(D.peaks, g(5), 'same') + 0.3*conv(circshift(D.peaks, 100), g(25), 'same') ...
    + 0.1*conv(circshift(D.peaks, -70), g(12), 'same');
D.x1 = clean + 0.02*randn(1, D.N);
D.x3 = [D.x1; 0.5*clean + 0.05*randn(1, D.N); -0.8*clean + 0.1*randn(1, D.N)];
D.peaks2 = circshift(D.peaks, 40); D.M1 = randn(5, 2); D.M2 = randn(5, 2);
D.alphai.x = [1 .5]; D.alphai.y = [.5 .2]; D.alphai.z = [.3 .1];
D.bi.x = [.1 .2]; D.bi.y = D.bi.x; D.bi.z = D.bi.x; D.tetai.x = [0 1]; D.tetai.y = D.tetai.x; D.tetai.z = D.tetai.x;
D.phase = phase_calculator(D.peaks);
[D.mb, ~, D.mp] = avg_beat_calculator_phase_domain(D.x1, D.phase, 100, 1);
[D.T0, D.T1] = synchronous_phase_samples(D.peaks);
end

function C = legacy_calls()
% wrapper, number of outputs, arguments (variables of legacy_data). The calls that ran in OSET v4 and in v5
% in the old-versus-new comparison of the 2026-12-25 audit, and calls of wrappers without a v4 counterpart.
C = {
    'AdaptiveFilter', 2, 'x1,5,10,0.01'
    'AdaptiveFilterMultipleDelay', 2, 'x1,2,5,10,0.01'
    'adaptive_filter', 2, 'x1,5,10,0.01'
    'adaptive_filter_multi_lag', 2, 'x1,2,5,10,0.01'
    'BPFilter', 1, 'x1,0.01,0.1'
    'BPFilter3', 1, 'x1,0.05,0.02,''hamming'''
    'BPFilter4', 1, 'x1,0.05,0.02,3'
    'BPFilter5', 1, 'x1,0.05,0.02,3'
    'BPFilterComplex', 1, 'x1,0.3,20'
    'BaseLine1', 1, 'x1,101,''md'''
    'BaseLine2', 2, 'x1,101,201,''mn'''
    'drift_reject', 1, 'x1,101'
    'drift_reject', 1, 'x1,101,201,''md'''
    'CalculateTimeLags', 2, 'peaks,phase'
    'ChannelIndex1', 1, 'x3'
    'ChannelIndex2', 3, 'x3,50'
    'ChannelIndex3', 1, 'x3,50,10,5'
    'ChannelIndex4', 2, 'x3'
    'ChannelIndex5', 2, 'x3'
    'ChannelIndex7', 3, 'x3,50,0.5'
    'ChannelIndex8', 1, 'x3,f,fs,0.5'
    'ChannelIndex10', 3, 'x3,f,fs'
    'ChannelIndex11', 2, 'x3,fs,50'
    'ChannelIndex12', 6, 'x3,f,fs'
    'ChannelIndex13', 1, 'x3,f,fs,100'
    'ChannelIndex14', 2, 'x3,f,fs'
    'ChannelIndex9', 2, 'x3,f,fs'
    'ChannelIndex15', 1, 'x3,f,fs,50,2,0.5'
    'ColumnSubspaceAngle', 5, 'M1,M2'
    'SubspaceAngles', 3, 'M1,M2'
    'DipoleGenerator', 2, 'N,fs,f,alphai,bi,tetai,0'
    'DipoleGenerator2', 2, 'N,fs,f,alphai,bi,tetai,0'
    'DipoleGenerator3', 2, '72+zeros(1,8),fs,alphai,bi,tetai,0'
    'DipoleGenerator4', 2, '72+zeros(1,8),fs,alphai,bi,tetai,0'
    'SingleChannelECGGenerator', 2, 'phase,0,[1 .5],[.1 .2],[0 1]'
    'ECGModel', 1, '[1 .5 .1 .2 0 1],phase'
    'ECGModelError', 1, '[1 .5 .1 .2 0 1],x1,phase,0'
    'ECGModelTimeBased', 1, '[1 .5 .1 .2 0 1],t'
    'ECGBeatVariance', 2, 'x1,peaks,200'
    'ECGBeatVariance2', 2, 'x1,peaks,200'
    'MeanECGExtraction', 5, 'x1,phase,100,1'
    'ECGPhaseToMatrix', 2, 'phase,100'
    'ECGSmoothingPriors', 2, 'x1,2,200,50,20,20,0,0'
    'ECGSmoothingPriors', 2, 'x1,2,200,50,20,20,1,1'
    'ECGSmoothnessPriorsDenoiserLTI', 1, 'x1,50,0,2'
    'ECGSmoothnessPriorsDenoiserLTI', 1, 'x1,50,1,2'
    'ECGSmoothnessPriorsDenoiserKF', 7, 'x1,2,0.01,1e-5,1,0,100'
    'ECGSmoothnessPriorsDenoiserKF', 7, 'x1,2,0.01,1e-5,0.9,1,100'
    'EstimateDimension', 6, '[x3;randn(3,N)],0.01,0'
    'EventStacker', 2, 'x1,idx,201'
    'EventCanceller', 1, 'x1,tmpl,idx'
    'HRCalculation1', 3, 'x1,f,fs,2,''mean'''
    'HRCalculation2', 3, 'x1,f,fs,2,50,''median'''
    'HRCalculation3', 3, 'x3,f,fs,2,50,''mean'''
    'HRCalculation4', 3, 'x1,f,fs,2,50,''mean'''
    'HRSmoother', 1, '60+5*sin((1:200)/7)+10*((1:200)==50),20,11'
    'HRSmoother2', 1, '60+5*sin((1:200)/7)+10*((1:200)==50),20,11'
    'IFMCorrelator', 1, 'x1,0.05,0.02,5'
    'InstCorr', 1, 'x1,5'
    'InstParams', 7, 'x1,fs,100,hamming(100)'',0.1'
    'IntermediatePeakDetection', 2, 'x1,peaks,50,1'
    'intermediate_peak_det', 2, 'x1,peaks,50,1'
    'KFNotch', 6, 'x1,50,fs'
    'KFNotch', 6, 'x1,50,fs,1e-3,0.1,0.95'
    'KFNotch2', 6, 'x1,50,fs'
    'KFNotch2', 6, 'x1,50,fs,1e-3,40'
    'KLPFilter', 2, 'x1,0.05'
    'KLPFilter', 2, 'x1,0.05,100,200'
    'KalmanARFilter', 6, 'x1,1,[1 -1.6 0.7]'
    'arma_kalman_filter', 11, 'x1,1,[1 -1.6 0.7]'
    'arma_kalman_filter', 11, 'x1,1,[1 -1.6 0.7],0.01,0.1,0.95,50'
    'KalmanSmoother', 7, 'x1,1,[1 -1.6 0.7]'
    'KalmanSmoother', 7, 'x1,1,[1 -1.6 0.7],0.01,0.1,0.95,50'
    'KalmanSmoothingPriorsFilter', 11, 'x1,0.01'
    'KalmanSmoothingPriorsFilter', 11, 'x1,0.01,2,1e-5,0.9,1,100'
    'tvar_kalman_sys_identify', 11, 'x1,2'
    'tvar_kalman_sys_identify', 11, 'x1,2,1e-4,0.1,0.95,50'
    'time_variant_ar_kalman', 2, 'x1(:),2,[0;0],1e-4,0.1,1,1'
    'TimeVariantAR', 2, 'x1(:),2,[0;0],1e-4,0.1,1,1'
    'LPFilter', 1, 'x1,0.05'
    'LinearWarp', 1, 'x1,300'
    'LocalPeakDetection', 1, 'x1,100,5'
    'MultichannelNotchFilter', 5, 'x3,50,30,fs'
    'NSCA', 5, 'x3,1:2000,1:N'
    'OptimalSmoothnessFactor', 5, 'x1(1:300),zeros(1,300),ones(1,300),0,1,1,0.1,1e-6,50,1,50,1.2'
    'PeakDetection', 2, 'x1,f/fs'
    'PeakDetection', 2, 'x1,f/fs,1,2'
    'PeakDetection2', 2, 'x1,fs'
    'PeakDetection2', 2, 'x1,fs,0.1,8,20,0.2,1'
    'PeakDetection20', 2, 'x1,f/fs,0.5'
    'PeakDetection3', 3, 'x1,fs,tmpl,0.5,2.5'
    'PeakDetection3', 1, 'x1,fs,tmpl,0.5,2.5'
    'PeakDetection4', 2, 'x1,fs,tmpl,2.5'
    'PeakDetection5', 2, 'x1,f/fs'
    'PeakDetection5', 2, '-x1,f/fs,0'
    'PeakDetection6', 2, 'x1,f/fs,0.5'
    'PeakDetectionAdaptiveHR', 2, 'x1,f,fs'
    'PeakDetectionProbabilistic', 3, 'x1,fs'
    'PhaseCalculation', 2, 'peaks'
    'PhaseShifting', 1, 'phase,0.3'
    'PiCA', 3, 'x3,peaks'
    'PiCA', 3, 'x3,peaks,peaks2,1'
    'PiCAMatrixes', 3, 'x3,peaks,peaks2'
    'PiCAMatrixes1', 2, 'x3,peaks'
    'PolarDecomposition', 2, 'M1(1:2,:)'
    'PolyFit', 2, 'x1,fs,3'
    'RWAverage', 4, 'reshape(x1(1:4000),200,20)'''
    'RandomMatrices', 3, '0.3,5,0'
    'RelativeSpectralPower', 1, 'x1,fs,[50 60],30'
    'Rotate3D', 1, '.1,.2,.3'
    'SCA', 3, 'x3,0.01,0.1'
    'SCA2', 3, 'x3,0.05,0.02,3'
    'SCAmodified', 3, 'x3,0.01,0.1'
    'SQI3', 2, 'x3'
    'SQI4', 2, 'x3,fs'
    'SQI5', 2, 'x3,100'
    'VotingSQIs', 2, '[1 2 3;2 1 3;1 3 2;3 1 2]'
    'SynchPhaseTimes', 2, 'peaks,phase'
    'SynchPhaseTimes2', 2, 'peaks'
    'FIND_in_phase_samples', 2, 'peaks,phase'
    'TanhSaturation', 1, 'x1,2'
    'tanh_saturation', 1, 'x1,2'
    'TikhonovRegularization', 1, 'x1(1:500),2,100'
    'tikhonov_regularization', 1, 'x1(1:500),2,100'
    'ecgWavesSoI_RR', 5, 'x1,idx,0'
    'ecgWavesSoI_RRT', 5, 'x1,idx,fs,0'
    'ecgWavesSoI_cRR', 5, 'x1,idx,0'
    'ecgWavesSoI_k', 5, 'x1,idx,0'
    'qtIntGausFit_v1', 1, 'x1,fs'
    'qtIntGausFit_v2', 1, 'x1,fs'
    'qtIntGausFit_v3', 1, 'x1,fs'
    'qtParamsGausFit', 1, 'x1,fs'
    'qtParamsGausFit_cl', 1, 'x1,fs'
    'QT_analysis_GaussianFit', 2, 'x1,fs'
    'GausVal', 1, 't(1:100),[1 .1 .05]'''
    'GausGrad', 1, 't(1:100),[1 .1 .05]'''
    'rls', 3, 'x1(1:1000),circshift(x1(1:1000),3),4,0.99,10'
    'events_snr', 7, 'x1,idx,201,3'
    'mean_median_ecg_amp', 2, 'x1,idx,11'
    'em_interval_calc', 1, 'idx,2,1.5,3'
    'conditional_median_filter', 2, 'x1,11,3,0.1'
    'ECGChannelRanking', 2, 'x3,fs'
    'ECGBeatFitterAuto0', 4, 'mb,mp'
    'ECGOptimizeModel', 3, 'mb,[20 50 80],mp'
    'ColoredNoise', 1, '1,1000,500,1.5'
    'NoiseGenerator', 1, '0,1,10,1000'
    'NoiseGeneratorSimple', 1, '''WHITE'',1,fs,100'
    'TrimmedFilter', 1, 'x1(1:50),''trmean'',5,2'
    'jadeR', 1, 'x3,2'
    'EASI', 3, 'x3,2,0.01,1'
    'LaplacianEigenmap', 5, 'cov(randn(50,6)),3'
    'Synth_EEG', 1, 'x1,fs,[],[],[]'
    'NoiseGeneratorSimple', 1, '''MA'',1,360,1000'
    'EOGRemoval', 1, 'x3, x3(1,:), 50, 1.5, 1, 2, 0, 0'
    'MultiLeadECGPlotter', 0, 'x3,{''a'',''b'',''c''},fs,1,0,2,0,5,''T'''
    'MultiLeadECGPlotterStandardSize', 0, 'x3,{''a'',''b'',''c''},fs,1,0,2,''T'''
    'MFPeakDetector', 3, 'x1,idx(3)-25,idx(3)+25,''median'',10,5,1.5,f,fs,0'
    'MFPeakDetector2', 4, 'x1,tmpl,''median'',10,5,1.5,f,fs,0'
    'SMFPeakDetector', 4, 'x1,tmpl,''median'',10,5,1.5,f,fs'
    'SQI1', 2, 'x3,{peaks,peaks,peaks}'
    'SQI2', 2, 'x3,{peaks,peaks,peaks}'
    'SQI6', 2, 'x3,{peaks,peaks,peaks}'
    'HRCalculationFromPeaks', 1, 'peaks,fs,1,''median'''
    'ECGBeatFitterAuto', 5, 'mb,mp,''fixed number'',0.01,10,5'
    'PeriodicDeflDecompositionKF', 2, 'x3,1,peaks,100,f,fs,''auto'''
    'ChannelIndex0', 2, 'x3,0.5*max(x3,[],2),max(x3,[],2)'
    'PhaseCalculation2', 1, '1:3,[0 1 2],1.5'
    'RemoveChannels', 1, 'x3,2'
    'PlotECG', 0, 'x3,2,''b'',fs'
    'ECGBeatFitter', 1, 'mb,[],mp,'''',''t'',struct(''interactive'',false)'
    'fiducial_det_lsim', 1, 'x1,idx,fs'
    'SCA_NSCA', 3, 'x3,0.01,0.1,1:2000,''forward'''
    'BPFilter6', 1, 'x1,0.05,0.02,0.8'
    'calculate_ecg_angle', 1, '1.5,2'
    'CartesianSphericalTransform', 1, '[1 2 3]'',''CARTtoSPHR'''
    'BaselineEstimator', 1, 'x1,''MDMN'',struct(''wlen1'',101,''wlen2'',201)'
    'SQI4', 2, 'x3,fs'
    'SQI5', 2, 'x3,100'
    'ECGChannelRanking', 2, 'x3,fs'
    'TrimmedFilter', 1, 'x1(1:60),''wmedian'',5,1,[0.1 0.2 0.4 0.2 0.1]'
    'BPFilter2', 1, 'x1,0.01,0.1,8192'
    'Phase_Ex_Trad', 3, 'x1,fs'
    'Phase_Ex_ZPPP', 3, 'x1,fs'
    'Phase_Ex_TFP', 3, 'x1,fs'
    'DipoleGeneratorStochastic', 2, 'N,fs,f,0.01,alphai,0.01,bi,0.01,tetai,0.01,0'
    'GausFit', 1, 't(1:200)'',exp(-(t(1:200)''-0.2).^2/(2*0.02^2)),[1 0.02 0.2],[0 0 0],[2 1 1]'
    };
end

% 11-03: NaN samples sort last, as in the C++ filter (same values as cpp/trimmed-mean-filter/trimmed_filter_test.cpp)

function test_trimmed_filter_sorts_nan_last(tc)
x = [-2.4, 1.3, 5.8, -6.1, 2.9, NaN, 4.5, -0.4, -6.5, 6, -3.5, 2.4];
cases = {
    'median', 7, 0, [], [-2.4, -2.4, 1.3, 2.9, 2.9, 2.9, 2.9, 2.9, 2.4, 2.4, 2.4, 2.4]
    'median', 4, 0, [], [-2.4, -0.5499999999999999, -0.5499999999999999, 2.1, 4.35, 3.7, 3.7, 2.05, 2.05, -1.95, -0.55, 2.4]
    'trmean', 7, 1, [], [-1.6599999999999997, -0.5999999999999999, 1.0399999999999998, 2.42, 2.8200000000000003, 1.3399999999999999, 1.3800000000000001, 1.9, 1.8, 1.08, 0.6599999999999999, 1.22]
    'max', 7, 0, [], [5.8, 5.8, NaN, NaN, NaN, NaN, NaN, NaN, NaN, 6.0, 6.0, 6.0]
    'max', 3, 0, [], [1.3, 5.8, 5.8, 5.8, NaN, NaN, NaN, 4.5, 6.0, 6.0, 6.0, 2.4]
    'min', 7, 0, [], [-6.1, -6.1, -6.1, -6.1, -6.1, -6.5, -6.5, -6.5, -6.5, -6.5, -6.5, -6.5]
    'wmedian', 5, 1, [1 2 3 4 5], [-6.8, -6.8, 10.7, 34.5, 42.5, 25.9, 25.9, 36.7, 9.8, 1.4000000000000004, 9.799999999999999, 21.6]
    };
for k = 1 : size(cases, 1)
    if isempty(cases{k, 4})
        y = trimmed_filter(x, cases{k, 1}, cases{k, 2}, cases{k, 3});
    else
        y = trimmed_filter(x, cases{k, 1}, cases{k, 2}, cases{k, 3}, cases{k, 4});
    end
    e = cases{k, 5};
    name = sprintf('%s, wlen %d, alpha %d', cases{k, 1}, cases{k, 2}, cases{k, 3});
    tc.verifyEqual(isnan(y), isnan(e), [name ': NaN positions']);
    tc.verifyEqual(y(~isnan(e)), e(~isnan(e)), 'AbsTol', 1e-12, name);
end
end
