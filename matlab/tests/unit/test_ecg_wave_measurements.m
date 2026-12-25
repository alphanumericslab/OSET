function tests = test_ecg_wave_measurements
% ECG wave measurements of one lead (tools/ecg/features, step 3a of the ecg-diagnosis migration):
% reference levels, amplitudes, areas, slopes, wave peaks, wave labels, points and timing, axis angles,
% the frontal axis and the QT correction; and the replay of their stored Python reference cases
% (tests/reference/python_data_measure).
tests = functiontests(localfunctions);
end

function x = beat(fs, variant)
% noiseless synthetic average beat (uV)
t = (0 : round(0.9*fs) - 1)/fs;
c = [0.15 0.02 150; 0.27 0.007 -100; 0.29 0.010 1200; 0.312 0.009 -300; 0.55 0.05 300; 0.72 0.03 60];
switch variant
    case 'rsr'
        c(end + 1, :) = [0.33 0.006 500];
    case 'qs'
        c = [0.15 0.02 100; 0.30 0.02 -900; 0.55 0.05 200];
end
x = zeros(size(t));
for k = 1 : size(c, 1)
    x = x + c(k, 3)*exp(-0.5*((t - c(k, 1))/c(k, 2)).^2);
end
end

% ------------------------------------------------------------------------------------------------- levels
function test_reference_level_kinds(tc)
x = [0 2 4 6 8 10];                                 % a ramp: the level is known in closed form
tc.verifyEqual(ecg_reference_level(x, 1000, 2.5), 3);               % between samples 2 and 3
tc.verifyEqual(ecg_reference_level(x, 1000, 1, offset_ms=2), 4);    % 2 ms = 2 samples at 1 kHz
tc.verifyEqual(ecg_reference_level(x, 1000, 1.5, 4.5, kind='mean'), 4, 'AbsTol', 1e-12);
tc.verifyEqual(ecg_reference_level(x, 1000, 1, 4, kind='median'), 3); % median of 0 2 4 6
tc.verifyEqual(ecg_reference_level(x, 1000, 2, 5, kind='line'), [2, 2, 2]);  % [v0, t0 (1-based), slope]
tc.verifyEqual(ecg_reference_level(x(:), 1000, 2, 5, kind='line'), [2, 2, 2]); % column input
% missing, outside, reversed and coinciding points
tc.verifyTrue(isnan(ecg_reference_level(x, 1000, NaN)));
tc.verifyTrue(isnan(ecg_reference_level(x, 1000, [])));
tc.verifyTrue(isnan(ecg_reference_level(x, 1000, 0.5)));
tc.verifyTrue(isnan(ecg_reference_level(x, 1000, 4, 2, kind='mean')));
tc.verifyEqual(ecg_reference_level(x, 1000, 3, 3, kind='mean'), 4);  % a zero-length segment is its point
tc.verifyTrue(all(isnan(ecg_reference_level(x, 1000, 3, 3, kind='line'))));
tc.verifyEqual(ecg_reference_level(x, 1000, 5, 2, kind='line'), [8, 5, 2]); % a line may run backwards
tc.verifyError(@() ecg_reference_level(x, 1000, 1, kind='mode'), 'ecg_reference_level:kind');
end

% ------------------------------------------------------------------------------------------------- amplitudes
function test_wave_amplitude_kinds(tc)
x = [0 1 5 2 -3 0 0];
tc.verifyEqual(ecg_wave_amplitude(x, 1000, 3), 5);
tc.verifyEqual(ecg_wave_amplitude(x, 1000, 3, ref=1), 4);
tc.verifyEqual(ecg_wave_amplitude(x, 1000, 1, offset_ms=2.5), 3.5);
tc.verifyEqual(ecg_wave_amplitude(x, 1000, 1, rr_fraction=0.5, rr_ms=4), 5);  % 1 + 0.5 x 4 samples
tc.verifyEqual(ecg_wave_amplitude(x, 1000, 1, 5, kind='fraction', fraction=0.5), 5);
tc.verifyEqual(ecg_wave_amplitude(x, 1000, 1, 5, kind='difference'), -3);
tc.verifyEqual(ecg_wave_amplitude(x, 1000, 1, 7, kind='extreme'), 5);
tc.verifyEqual(ecg_wave_amplitude(x, 1000, 1, 7, kind='extreme', extreme='min'), -3);
tc.verifyEqual(ecg_wave_amplitude(x, 1000, 1, 7, kind='extreme', ref=3), -6);   % farthest from 3
tc.verifyEqual(ecg_wave_amplitude(x, 1000, 1, 7, kind='peak_to_peak', ref=100), 8); % no level
tc.verifyEqual(ecg_wave_amplitude([0 0 2 2 0], 1000, 1, 5, kind='mean'), 1, 'AbsTol', 1e-12);
tc.verifyEqual(ecg_wave_amplitude([0 4 0], 1000, 1, 3, kind='chord_deviation'), 4);
% line reference: v0 + slope (t - t0)
tc.verifyEqual(ecg_wave_amplitude(x, 1000, 3, ref=[1, 1, 0.5]), 5 - 2);
tc.verifyTrue(isnan(ecg_wave_amplitude(x, 1000, 3, ref=NaN)));
tc.verifyTrue(isnan(ecg_wave_amplitude(x, 1000, 8)));
tc.verifyTrue(isnan(ecg_wave_amplitude(x, 1000, 5, 2, kind='extreme')));
tc.verifyTrue(isnan(ecg_wave_amplitude(x, 1000, 1, rr_fraction=0.5, rr_ms=NaN)));
tc.verifyError(@() ecg_wave_amplitude(x, 1000, 1, kind='area'), 'ecg_wave_amplitude:kind');
tc.verifyError(@() ecg_wave_amplitude(x, 1000, 1, extreme='peak'), 'ecg_wave_amplitude:extreme');
tc.verifyError(@() ecg_wave_amplitude(x, 1000, 1, rr_fraction=0.1), 'ecg_wave_amplitude:rr_ms');
tc.verifyError(@() ecg_wave_amplitude(x, 1000, 1, ref=[1 2]), 'ecg_wave_amplitude:ref');
end

function test_wave_area_modes(tc)
x = [0 2 0 -2 0];                                   % two triangles of area 2 samples each
fs = 500;                                           % 2 ms per sample
tc.verifyEqual(ecg_wave_area(x, fs, 1, 5), 0, 'AbsTol', 1e-12);
tc.verifyEqual(ecg_wave_area(x, fs, 1, 5, mode='absolute'), 8, 'AbsTol', 1e-12);
tc.verifyEqual(ecg_wave_area(x, fs, 1, 5, mode='positive'), 4, 'AbsTol', 1e-12);
tc.verifyEqual(ecg_wave_area(x, fs, 1, 5, mode='negative'), -4, 'AbsTol', 1e-12);
% a crossing inside a step is split exactly: the line 1 -> -1 against 0
tc.verifyEqual(ecg_wave_area([1 -1], 1000, 1, 2, mode='positive'), 0.25, 'AbsTol', 1e-15);
tc.verifyEqual(ecg_wave_area(x, fs, NaN, NaN, absent=true), 0);
tc.verifyEqual(ecg_wave_area(x, fs, NaN, NaN, absent=true, absent_value=-1), -1);
tc.verifyTrue(isnan(ecg_wave_area(x, fs, NaN, 5)));
tc.verifyTrue(isnan(ecg_wave_area(x, fs, 1, 5, ref=NaN)));
tc.verifyTrue(isnan(ecg_wave_area([], fs, 1, 1)));
tc.verifyEqual(ecg_wave_area(x(:), fs, 1.5, 4.25, mode='absolute'), ecg_wave_area(x, fs, 1.5, 4.25, mode='absolute'));
tc.verifyError(@() ecg_wave_area(x, fs, 1, 5, mode='net'), 'ecg_wave_area:mode');
end

function test_wave_slope(tc)
x = [0 1 2 3 4];
tc.verifyEqual(ecg_wave_slope(x, 1000, 1, 5), 1);                   % 1 unit per sample = per ms at 1 kHz
tc.verifyEqual(ecg_wave_slope(x, 500, 1, 5), 0.5);
tc.verifyTrue(isnan(ecg_wave_slope(x, 1000, 2, 2)));
tc.verifyTrue(isnan(ecg_wave_slope(x, 1000, 0, 2)));
% angle on paper: 1 mV over 40 ms at 10 mm/mV, 25 mm/s is 10 mm over 1 mm
deg = ecg_wave_slope([], 1000, 1, 40, kind='angle', mm_per_mv=10, mm_per_s=25);
tc.verifyEqual(deg, atand(10), 'AbsTol', 1e-12);
tc.verifyEqual(ecg_wave_slope([], 1000, 1, -40, kind='angle', mm_per_mv=10, mm_per_s=25), -atand(10), 'AbsTol', 1e-12);
tc.verifyEqual(ecg_wave_slope([0 1000], 1000, 1, 2, kind='angle', mm_per_mv=10, mm_per_s=25, ...
    amplitude_per_mv=1000), atand(10/0.025), 'AbsTol', 1e-10);
tc.verifyError(@() ecg_wave_slope(x, 1000, 1, 2, kind='angle'), 'ecg_wave_slope:paper');
tc.verifyError(@() ecg_wave_slope([], 1000, 1, 2), 'ecg_wave_slope:ecg');
tc.verifyError(@() ecg_wave_slope(x, 1000, 1, 2, kind='rise'), 'ecg_wave_slope:kind');
end

% ------------------------------------------------------------------------------------------------- peaks, labels
function test_wave_peaks(tc)
x = [0 3 1 4 0];                                    % a notched wave: peaks at 2 and 4, dip of 2 between
[n, t, a] = ecg_wave_peaks(x, 500, 1, 5);
tc.verifyEqual(n, 2); tc.verifyEqual(t, [2 4]); tc.verifyEqual(a, [3 4]);
[n, t] = ecg_wave_peaks(x, 500, 1, 5, min_dip=2);   % a dip of at most min_dip merges into the higher peak
tc.verifyEqual(n, 1); tc.verifyEqual(t, 4);
[n, t, a] = ecg_wave_peaks(-x, 500, 1, 5, sign=-1);
tc.verifyEqual(n, 2); tc.verifyEqual(t, [2 4]); tc.verifyEqual(a, [-3 -4]);
[n, t, a] = ecg_wave_peaks([0 2 2 0], 500, 1, 4);   % a flat top is one peak at its first knot
tc.verifyEqual([n t a], [1 2 2]);
[n, t, a] = ecg_wave_peaks(x, 500, NaN, NaN, absent=true);
tc.verifyEqual(n, 0); tc.verifySize(t, [1 0]); tc.verifySize(a, [1 0]);
tc.verifyTrue(isnan(ecg_wave_peaks(x, 500, 1, 9)));
tc.verifyEqual(ecg_wave_peaks(x, 500, 1, 5, ref=10), 0);  % nothing above the level
tc.verifyError(@() ecg_wave_peaks(x, 500, 1, 5, sign=0), 'ecg_wave_peaks:sign');
tc.verifyError(@() ecg_wave_peaks(x, 500, 1, 5, min_dip=-1), 'ecg_wave_peaks:min_dip');
end

function test_qrs_wave_labels(tc)
p = char(8242);
fs = 500; x = beat(fs, 'normal');
on = 0.255*fs + 1; off = 0.345*fs + 1;
w = ecg_qrs_wave_labels(x, fs, on, off);
tc.verifyEqual(fieldnames(w)', {'names', 'sign', 'onset', 'peak', 'offset', 'amp', 'area', 'dur', ...
    'pattern', 'polarity_code'});
tc.verifyEqual(w.names, {'Q', 'R', 'S'});
tc.verifyEqual(w.peak(2), 0.29*fs + 1);             % 1-based index of the R peak
tc.verifyEqual(w.sign, [-1 1 -1]);
tc.verifyEqual(w.onset(1), on);                     % with join the waves tile the complex
tc.verifyEqual(w.offset(end), off);
tc.verifyEqual(w.offset(1 : end - 1), w.onset(2 : end));  % consecutive waves meet at the level crossings
tc.verifyEqual(w.dur, (w.offset - w.onset)*1000/fs, 'AbsTol', 1e-12);
tc.verifyEqual(w.polarity_code, -2);
m50 = ecg_qrs_wave_labels(x, fs, on, off, min_amp=50); % the small Q does not count and joins nothing before it
tc.verifyEqual(m50.names, {'R', 'S'}); tc.verifyEqual(m50.polarity_code, 2);
tc.verifyEqual(m50.onset(1), on);
tc.verifyEqual(ecg_qrs_wave_labels(x(:), fs, on, off), w);  % column input
r = ecg_qrs_wave_labels(beat(fs, 'rsr'), fs, on, 0.36*fs + 1, min_amp=50);
tc.verifyEqual(r.names, {'R', 'S', ['R' p]});
tc.verifyEqual(r.pattern, ['RSR' p]);
s = ecg_qrs_wave_labels(beat(fs, 'rsr'), fs, on, 0.36*fs + 1, min_amp=50, small_below=300);
tc.verifyEqual(s.pattern, ['RsR' p]);
q = ecg_qrs_wave_labels(beat(fs, 'qs'), fs, on, off, min_amp=50);
tc.verifyEqual(q.names, {'QS'}); tc.verifyEqual(q.polarity_code, -1);
q = ecg_qrs_wave_labels(beat(fs, 'qs'), fs, on, off, min_amp=50, qs_as='Q');
tc.verifyEqual(q.names, {'Q'});
t = ecg_qrs_wave_labels(x, fs, 0.45*fs + 1, 0.65*fs + 1, kind='wave', name='T');
tc.verifyEqual(t.names, {'T'}); tc.verifyEqual(t.polarity_code, 1);
a = ecg_qrs_wave_labels(x, fs, NaN, NaN, absent=true);
tc.verifyEqual(a.names, cell(1, 0)); tc.verifySize(a.amp, [1 0]); tc.verifyEqual(a.polarity_code, 0);
m = ecg_qrs_wave_labels(x, fs, NaN, off);
tc.verifyEmpty(m.names); tc.verifyTrue(isnan(m.polarity_code));
tc.verifyTrue(isnan(ecg_qrs_wave_labels(x, fs, on, 1e6).polarity_code));
tc.verifyError(@() ecg_qrs_wave_labels(x, fs, on, off, kind='p'), 'ecg_qrs_wave_labels:kind');
tc.verifyError(@() ecg_qrs_wave_labels(x, fs, on, off, qs_as='R'), 'ecg_qrs_wave_labels:qs_as');
end

function test_qrs_terminal_return(tc)
% A QRS window that ends on the upstroke into an elevated J point: the last "wave" does not turn back.
fs = 500;
x = [zeros(1, 10), 0 400 800 400 0 -100 0 100 200 300 300 300 300 300 300 300 300 300 300];
w = ecg_qrs_wave_labels(x, fs, 11, 20);
tc.verifyEqual(w.names, {'R', 'S', ['R' char(8242)]});
d = ecg_qrs_wave_labels(x, fs, 11, 20, terminal_return=50);
tc.verifyEqual(d.names, {'R', 'S'});
tc.verifyEqual(d.offset(end), 20);                  % with join the S wave takes the dropped offset
k = ecg_qrs_wave_labels(x, fs, 11, 20, terminal_return=50, join=false);
tc.verifyLessThan(k.offset(end), 20);
end

% ------------------------------------------------------------------------------------------------- points, timing
function test_wave_point_and_timing(tc)
for fs = [500 257.3 1000]
    tc.verifyEqual(ecg_wave_point(fs, 10, ms=80), 10 + 0.08*fs, 'AbsTol', 1e-12);
    tc.verifyEqual(ecg_wave_timing(fs, 10, 10 + 0.08*fs), 80, 'AbsTol', 1e-10);
end
tc.verifyEqual(ecg_wave_point(500, 10, rr_fraction=1/16, rr_ms=800), 10 + 25);
tc.verifyEqual(ecg_wave_point(500, [10; 20], [20; 40], kind='fraction'), [15 30]);  % vectors give a row
tc.verifyEqual(ecg_wave_point(500, [1 NaN], ms=2), [2 NaN]);
x = [0 1 5 2 -3 0];
tc.verifyEqual(ecg_wave_point(500, 1, 6, kind='extreme_index', ecg=x), 3);
tc.verifyEqual(ecg_wave_point(500, 1, 6, kind='extreme_index', ecg=x, extreme='min'), 5);
tc.verifyTrue(isnan(ecg_wave_point(500, 1, 9, kind='extreme_index', ecg=x)));
tc.verifyError(@() ecg_wave_point(500, 1, kind='fraction'), 'ecg_wave_point:end');
tc.verifyError(@() ecg_wave_point(500, 1, 3, kind='extreme_index'), 'ecg_wave_point:ecg');
tc.verifyError(@() ecg_wave_point(500, 1, rr_fraction=0.1), 'ecg_wave_point:rr_ms');
tc.verifyError(@() ecg_wave_point(500, 1, kind='mid'), 'ecg_wave_point:kind');
tc.verifyEqual(ecg_wave_timing(500, 11, kind='time_of'), 20);  % from the first sample (index 1)
tc.verifyEqual(ecg_wave_timing(500, 11, kind='time_of', origin=6), 10);
tc.verifyEqual(ecg_wave_timing(500, [1; 2], [3 NaN]), [4 NaN]);
tc.verifyError(@() ecg_wave_timing(500, 1), 'ecg_wave_timing:end');
tc.verifyError(@() ecg_wave_timing(500, 1, 2, kind='interval'), 'ecg_wave_timing:kind');
tc.verifyError(@() ecg_wave_timing(500, [1 2 3], [1 2]), 'ecg_wave_timing:shape');
end

% ------------------------------------------------------------------------------------------------- angles
function test_axis_angle(tc)
tc.verifyEqual(ecg_axis_angle(-180), 180);
tc.verifyEqual(ecg_axis_angle(-180, include_low=true), -180);
tc.verifyEqual(ecg_axis_angle(540, low=0), 180);
tc.verifyEqual(ecg_axis_angle(350, 10, kind='separation'), 20);
tc.verifyEqual(ecg_axis_angle(10, 350, kind='difference'), 20);
tc.verifyEqual(ecg_axis_angle([350 10], kind='circular_mean'), 0, 'AbsTol', 1e-12);
tc.verifyEqual(ecg_axis_angle([350; 10; NaN], kind='circular_mean'), 0, 'AbsTol', 1e-12);
tc.verifyTrue(isnan(ecg_axis_angle([0 180], kind='circular_mean')));       % the estimates cancel
tc.verifyTrue(isnan(ecg_axis_angle([0 60], kind='circular_mean', max_deviation_deg=20)));
tc.verifyTrue(isnan(ecg_axis_angle(NaN, 5, kind='separation')));
tc.verifyTrue(isnan(ecg_axis_angle(NaN)));
tc.verifyError(@() ecg_axis_angle(1, kind='separation'), 'ecg_axis_angle:b');
tc.verifyError(@() ecg_axis_angle(1, kind='mean'), 'ecg_axis_angle:kind');
tc.verifyError(@() ecg_axis_angle([1 2]), 'ecg_axis_angle:a');
end

function test_frontal_axis(tc)
g = 2/sqrt(3);
tc.verifyEqual(ecg_frontal_axis(1, 0), 0);
tc.verifyEqual(ecg_frontal_axis(0, 1), 90);
tc.verifyEqual(ecg_frontal_axis(-1, 0), 180);
tc.verifyEqual(ecg_frontal_axis(-1, -0), 180);       % -180 is written 180
tc.verifyEqual(ecg_frontal_axis(1, 1, augmented_gain=1), 45, 'AbsTol', 1e-12);
tc.verifyTrue(isnan(ecg_frontal_axis(0, 0)));
tc.verifyTrue(isnan(ecg_frontal_axis(Inf, 1)));
tc.verifyTrue(isnan(ecg_frontal_axis(3, -4, zero_tol=5)));
% a vector at 60 degrees: projections cos(theta - lead angle), augmented leads recording sqrt(3)/2 of it
th = 60; proj = @(lead) cosd(th - lead);
tc.verifyEqual(ecg_frontal_axis(proj(0), proj(90)/g), 60, 'AbsTol', 1e-10);
tc.verifyEqual(ecg_frontal_axis(proj(60), proj(120), lead_a='II', lead_b='III'), 60, 'AbsTol', 1e-10);
tc.verifyEqual(ecg_frontal_axis(proj(-30)/g, proj(-150)/g, lead_a='aVL', lead_b='aVR'), 60, 'AbsTol', 1e-10);
tc.verifyEqual(ecg_frontal_axis(proj(90)/g, proj(0), lead_a='aVF', lead_b='I'), 60, 'AbsTol', 1e-10);
tc.verifyEqual(ecg_frontal_axis(-1, -1, augmented_gain=1, low=0), 225, 'AbsTol', 1e-12);
tc.verifyEqual(ecg_frontal_axis(1, 0, low=0, include_low=true), 0);
tc.verifyEqual(ecg_frontal_axis(1, 0, low=0), 360);
tc.verifyError(@() ecg_frontal_axis(1, 1, lead_a='V1'), 'ecg_frontal_axis:lead');
tc.verifyError(@() ecg_frontal_axis(1, 1, lead_a='II', lead_b='II'), 'ecg_frontal_axis:collinear');
end

function test_qt_correction(tc)
tc.verifyEqual(qt_correction(400, 1000), 400);
tc.verifyEqual(qt_correction(400, 1000, method='fridericia'), 400, 'AbsTol', 1e-12);
tc.verifyEqual(qt_correction(400, 1000, method='framingham'), 400);
tc.verifyEqual(qt_correction(400, 1000, method='hodges'), 400);
tc.verifyEqual(qt_correction(400, 640), 500, 'AbsTol', 1e-12);
tc.verifyEqual(qt_correction(400, 800, method='framingham'), 400 + 154*0.2, 'AbsTol', 1e-12);
tc.verifyEqual(qt_correction(400, 750, method='hodges'), 400 + 1.75*20, 'AbsTol', 1e-12);
q = qt_correction([400; 380; NaN], [1000 0 800]);  % vectors of one length: element by element, a row
tc.verifySize(q, [1 3]); tc.verifyEqual(q(1), 400); tc.verifyTrue(all(isnan(q(2 : 3))));
tc.verifySize(qt_correction([400; 380], [800 1200 650]), [2 3]);  % a column against a row: a matrix
tc.verifyError(@() qt_correction(400, 800, method='rautaharju'), 'qt_correction:method');
end

% ------------------------------------------------------------------------------------------------- stored cases
function test_stored_python_cases(tc)
% Every stored step-3a call of these functions (tests/reference/python_data_measure), repeated on the MATLAB
% port: index arguments and outputs made 1-based (index_map.json), floats within 1e-10 of the largest
% |expected| of each array, strings, names and NaN positions exact.
funcs = {'ecg_axis_angle', 'ecg_frontal_axis', 'ecg_qrs_wave_labels', 'ecg_reference_level', ...
    'ecg_wave_amplitude', 'ecg_wave_area', 'ecg_wave_peaks', 'ecg_wave_point', 'ecg_wave_slope', ...
    'ecg_wave_timing', 'qt_correction'};
root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the repository root
data = fullfile(root, 'tests', 'reference', 'python_data_measure');
imap = jsondecode(fileread(fullfile(data, 'index_map.json')));
n_cases = 0;
for f = funcs
    func = f{1};
    files = dir(fullfile(data, func, '*.mat'));
    tc.verifyNotEmpty(files, [func ': no stored case']);
    for k = 1 : numel(files)
        id = [func '/' files(k).name];
        m = load(fullfile(files(k).folder, files(k).name));
        kw = decode(jsondecode(m.kwargs), m, root);
        expected = decode(jsondecode(m.tree), m, root);
        call = matlab_call(func, kw, imap.args.(func));
        expected = index_outputs(func, expected, imap.outputs.(func));
        if iscell(expected) && strcmp(func, 'ecg_wave_peaks')
            out = cell(1, numel(expected));
        else
            out = cell(1, 1); expected = {expected};
        end
        [out{:}] = feval(func, call{:});
        for i = 1 : numel(out)
            check(tc, out{i}, expected{i}, sprintf('%s out%d', id, i));
        end
        n_cases = n_cases + 1;
    end
end
tc.verifyEqual(n_cases, 427);
end

function v = decode(j, m, root)
% A stored JSON skeleton node as a MATLAB value: leaves from m, dicts as structs, lists of numbers as row
% vectors (lists of rows as matrices), other lists as cells, None as [], record references read from
% datasets/sample-data.
if isstruct(j) && numel(j) ~= 1                     % jsondecode merges a list of alike nodes into a struct array
    v = combine(num2cell(j(:)'), m, root);
elseif isempty(j) && isnumeric(j)
    v = [];
elseif ischar(j) || islogical(j)
    v = j;
elseif isfield(j, 'x_')
    v = double(m.(sprintf('v%d', j.x_)));
    shp = m.(sprintf('shape%d', j.x_));
    if numel(shp) >= 2
        v = reshape(v, double(shp(:)'));
    end
elseif isfield(j, 'x_dict')
    v = struct();
    for i = 1 : numel(j.x_dict)
        pair = j.x_dict{i};
        v.(pair{1}) = decode(pair{2}, m, root);
    end
elseif isfield(j, 'x_list')
    items = j.x_list;
    if isempty(items)
        v = zeros(1, 0);
    elseif iscellstr(items) %#ok<ISCLSTR>
        v = items(:)';
    elseif isstruct(items)
        v = combine(num2cell(items(:)'), m, root);
    else
        v = combine(items(:)', m, root);
    end
elseif isfield(j, 'record')
    r = load(fullfile(root, 'datasets', 'sample-data', 'ecg_0006.mat'), j.field);
    v = double(r.(j.field));
    idx = cell(1, numel(j.slice));
    for i = 1 : numel(j.slice)
        s = j.slice{i};
        if isscalar(s), idx{i} = s + 1; else, idx{i} = s(1) + 1 : s(2); end
    end
    v = reshape(v(idx{:}), 1, []);
else
    error('test:decode', 'unknown node');
end
end

function v = combine(items, m, root)
% The items of a list: scalar leaves -> a row vector; lists of one length -> the matrix of their rows;
% anything else (e.g. a tuple of arrays) -> a cell row.
scalar_leaf = cellfun(@(e) isstruct(e) && isfield(e, 'x_') && e.scalar, items);
parts = cellfun(@(e) decode(e, m, root), items, 'UniformOutput', false);
if all(scalar_leaf)
    v = [parts{:}];
elseif all(cellfun(@(e) isstruct(e) && isfield(e, 'x_list'), items)) && all(cellfun(@isnumeric, parts)) ...
        && isscalar(unique(cellfun(@numel, parts)))
    v = vertcat(parts{:});
else
    v = parts;
end
end

function call = matlab_call(func, kw, map)
% The MATLAB argument list: positional arguments of the port first, the rest as name-value pairs; index
% arguments (and the t0 of a line reference) + 1; Python end is MATLAB stop.
pos = struct('ecg_axis_angle', {{'a', 'b'}}, 'ecg_frontal_axis', {{'lead_i', 'lead_avf'}}, ...
    'ecg_qrs_wave_labels', {{'ecg', 'fs', 'onset', 'offset'}}, ...
    'ecg_reference_level', {{'ecg', 'fs', 'start', 'end'}}, 'ecg_wave_amplitude', {{'ecg', 'fs', 'start', 'end'}}, ...
    'ecg_wave_area', {{'ecg', 'fs', 'start', 'end'}}, 'ecg_wave_peaks', {{'ecg', 'fs', 'start', 'end'}}, ...
    'ecg_wave_point', {{'fs', 'start', 'end'}}, 'ecg_wave_slope', {{'ecg', 'fs', 'start', 'end'}}, ...
    'ecg_wave_timing', {{'fs', 'start', 'end'}}, 'qt_correction', {{'qt_ms', 'rr_ms'}});
names = map.kwargs;
if ischar(names), names = {names}; end
for i = 1 : numel(names)
    loc = strsplit(names{i}, '/');
    if ~isfield(kw, loc{1}), continue; end
    if strcmp(func, 'ecg_wave_slope') && (~isfield(kw, 'ecg') || isempty(kw.ecg))
        continue                                     % without a signal start and end are a rise and a run
    end
    if isscalar(loc)
        kw.(loc{1}) = kw.(loc{1}) + 1;
    elseif numel(kw.(loc{1})) == 3                   % ref/1: the t0 of a line [v0, t0, slope]
        kw.(loc{1})(2) = kw.(loc{1})(2) + 1;
    end
end
p = pos.(func);
given = find(isfield(kw, p), 1, 'last');
if isempty(given), given = 0; end
call = cell(1, given);
for i = 1 : given
    if isfield(kw, p{i}), call{i} = kw.(p{i}); else, call{i} = []; end
end
for fn = fieldnames(kw)'
    if ~any(strcmp(p, fn{1}))
        call(end + 1 : end + 2) = {fn{1}, kw.(fn{1})};
    end
end
end

function e = index_outputs(func, e, outmap)
% The 0-based index outputs (index_map.json) + 1.
if ~isstruct(outmap)
    return
end
for fn = fieldnames(outmap)'
    loc = fn{1};
    if strcmp(func, 'ecg_wave_point')                % the whole output ('')
        e = e + 1;
    elseif any(strcmp(loc, {'onset', 'peak', 'offset'}))
        e.(loc) = e.(loc) + 1;
    elseif strcmp(loc, 'x1') && iscell(e)            % the second output (ecg_wave_peaks times)
        e{2} = e{2} + 1;
    elseif strcmp(loc, 'x1') && numel(e) == 3        % the t0 of a line (ecg_reference_level kind 'line')
        e(2) = e(2) + 1;
    end
end
end

function check(tc, a, e, where)
if isstruct(e)
    tc.verifyEqual(sort(fieldnames(a)), sort(fieldnames(e)), [where ': fields']);
    for fn = fieldnames(e)'
        if isfield(a, fn{1}), check(tc, a.(fn{1}), e.(fn{1}), [where '.' fn{1}]); end
    end
elseif iscell(e) || ischar(e)
    if isempty(e)
        tc.verifyEmpty(a, where);
    else
        tc.verifyEqual(a, e, where);
    end
else
    e = double(e);
    if isempty(e)
        tc.verifyEmpty(a, where);
        return
    end
    tc.verifyEqual(size(a), size(e), [where ': size']);
    if ~isequal(size(a), size(e)), return; end
    tc.verifyEqual(isnan(a), isnan(e), [where ': NaN']);
    ok = ~isnan(e);
    scale = max([abs(reshape(e(ok), [], 1)); 0], [], 'all');
    tc.verifyLessThanOrEqual(max([abs(reshape(a(ok) - e(ok), [], 1)); 0], [], 'all'), 1e-10*max(scale, 1e-2), where);
end
end
