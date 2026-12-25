function tests = test_ecg_morphology
% ECG wave morphology of average beats (tools/ecg/morphology): QRS waves, RS interval, delta wave,
% terminal notch/slur, epsilon wave, P notches, ST shape, T shape, wave notches, precordial transition
tests = functiontests(localfunctions);
end

function x = beat(fs, variant)
% noiseless synthetic average beat (uV), the parity generator's shapes
t = (0 : round(0.9*fs) - 1)/fs;
c = [0.15 0.02 150; 0.27 0.007 -100; 0.29 0.010 1200; 0.312 0.009 -300; 0.55 0.05 300; 0.72 0.03 60];
x = zeros(size(t));
switch variant
    case 'delta'
        c([2 3 4], :) = [0 1 0; 0.30 0.01 1200; 0.322 0.009 -300];
        x = 300*min(max((t - 0.235)/0.05, 0), 1).*exp(-max(t - 0.285, 0)/0.01);
    case 'pnotch'
        c(1, :) = [0.13 0.014 140]; c(end + 1, :) = [0.18 0.014 150];
    case 'jnotch'
        c(4, :) = [0.322 0.006 160];
    case 'epsilon'
        c(end + 1, :) = [0.352 0.004 70];
    case 'coved'
        c = [0.15 0.02 100; 0.285 0.008 300; 0.30 0.008 -200; 0.50 0.05 -250; 0.315 0.06 450];
    case 'tinv'
        c(5, :) = [0.55 0.05 -350];
    case 'tbiph'
        c(5, :) = [0.52 0.035 250]; c(end + 1, :) = [0.62 0.035 -250];
    case 'qs'
        c = [0.15 0.02 100; 0.30 0.02 -900; 0.55 0.05 200];
end
for k = 1 : size(c, 1)
    x = x + c(k, 3)*exp(-0.5*((t - c(k, 1))/c(k, 2)).^2);
end
end

function test_qrs_wave_segments_labels_and_orientation(tc)
fs = 500; x = beat(fs, 'normal');
r = qrs_wave_segments(x, fs, 0.255*fs + 1, 0.335*fs + 1);
tc.verifyEqual({r.waves.name}, {'R', 'S'}); % the small Q is masked by the R wave
tc.verifySize(r.waves, [1 2]);
tc.verifyEqual(r.waves(1).peak, 0.29*fs + 1);  % 1-based index of the R peak
tc.verifyGreaterThan(r.waves(1).amp_uV, 1000); tc.verifyLessThan(r.waves(2).amp_uV, 0);
tc.verifyEqual(r.waves(1).dur_ms, 40);
k = qrs_wave_segments(x, fs, 0.255*fs + 1, 0.335*fs + 1, struct('min_amp_uV', 1500));
tc.verifyEmpty(k.waves);
tc.verifyEqual(qrs_wave_segments(x(:), fs, 0.255*fs + 1, 0.335*fs + 1), r); % column input
q = qrs_wave_segments(beat(fs, 'qs'), fs, 0.255*fs + 1, 0.345*fs + 1);
tc.verifyEqual({q.waves.name}, {'QS'});
tc.verifyError(@() qrs_wave_segments(x, fs, 100, 100), 'qrs_wave_segments:window');
end

function test_rs_interval(tc)
fs = 500; x = beat(fs, 'normal'); on = 0.255*fs + 1;
w = qrs_wave_segments(x, fs, on, 0.335*fs + 1);
r = rs_interval(w.waves, on, fs);
tc.verifyTrue(r.rs);
tc.verifyEqual(r.interval_ms, 1000*(w.waves(2).peak - on)/fs);
none = rs_interval(struct('name', {'QS'}, 'sign', {-1}, 'peak', {10}), 1, fs);
tc.verifyFalse(none.rs); tc.verifyTrue(isnan(none.interval_ms));
end

function test_qrs_delta_wave(tc)
fs = 500;
d = qrs_delta_wave(beat(fs, 'delta'), fs, 0.23*fs + 1, 0.335*fs + 1);
tc.verifyTrue(d.present); tc.verifyEqual(d.sign, 1); tc.verifyEqual(d.polarity, 1);
tc.verifyGreaterThan(d.start, 0.23*fs + 1);
n = qrs_delta_wave(beat(fs, 'normal'), fs, 0.255*fs + 1, 0.335*fs + 1);
tc.verifyFalse(n.present);
m = qrs_delta_wave(beat(fs, 'normal'), fs, [], 20);
tc.verifyEmpty(m.present); tc.verifyTrue(isnan(m.start) && isnan(m.polarity));
end

function test_terminal_qrs_notch_slur(tc)
fs = 500;
r = terminal_qrs_notch_slur(beat(fs, 'jnotch'), fs, 0.255*fs + 1, 0.335*fs + 1);
tc.verifyEqual(r.kind, 'notch'); tc.verifyLessThan(r.jo, r.jp); tc.verifyGreaterThan(r.jp_uV, r.jo_uV);
q = terminal_qrs_notch_slur(beat(fs, 'qs'), fs, 0.255*fs + 1, 0.345*fs + 1);
tc.verifyEmpty(q.kind); tc.verifyTrue(isnan(q.jo));  % no terminal R wave
e = terminal_qrs_notch_slur(beat(fs, 'normal'), fs, 500, 400);
tc.verifyEmpty(e.kind);
end

function test_epsilon_wave_detect(tc)
fs = 500;
r = epsilon_wave_detect(beat(fs, 'epsilon'), fs, 0.335*fs + 1);
tc.verifyTrue(r.present);
tc.verifyLessThan(abs(r.index - (0.352*fs + 1)), 3);
tc.verifyGreaterThanOrEqual(r.height_uV, 20);
tc.verifyFalse(epsilon_wave_detect(beat(fs, 'normal'), fs, 0.335*fs + 1).present);
x = beat(fs, 'normal');
s = epsilon_wave_detect(x, fs, numel(x) - 2);
tc.verifyEmpty(s.present); tc.verifyTrue(isnan(s.index));
% no QRS offset: not applicable, no error
for q = {[], NaN}
    u = epsilon_wave_detect(x, fs, q{1}, st_end=0.42*fs + 1);
    tc.verifyEmpty(u.present); tc.verifyTrue(isnan(u.index)); tc.verifyTrue(isnan(u.height_uV));
end
% no deflection found: height NaN
tc.verifyTrue(isnan(epsilon_wave_detect(x, fs, 0.335*fs + 1).height_uV));
end

function test_epsilon_wave_detect_signature(tc)
% params is the 4th positional input and st_end a name-value, as in Python (keyword-only)
fs = 500; off = 101; % Hz; sample of the QRS offset (1-based)
x = zeros(1, 300); % uV
x(108:120) = 60*hann_points(13); % a 60 uV deflection 14-40 ms after the QRS offset (peak: 114)
x(121:133) = -20*hann_points(13); % its reversal
x(141:200) = 300*hann_points(60); % the T wave
tc.verifyTrue(epsilon_wave_detect(x, fs, off).present);
tc.verifyFalse(epsilon_wave_detect(x, fs, off, struct('min_uV', 100)).present);
tc.verifyFalse(epsilon_wave_detect(x, fs, off, st_end=113).present); % T onset before the wave
tc.verifyEqual(epsilon_wave_detect(x, fs, off, [], st_end=136).index, 114);
tc.verifyError(@() epsilon_wave_detect(x, fs, off, [], 136), 'MATLAB:TooManyInputs');
end

function w = hann_points(n)
% numpy.hanning(n): the symmetric Hann window of n points with zero end points
w = 0.5 - 0.5*cos(2*pi*(0:n-1)/(n-1));
end

function test_p_wave_notches(tc)
fs = 500;
r = p_wave_notches(beat(fs, 'pnotch'), fs, 0.09*fs + 1, 0.21*fs + 1);
tc.verifyTrue(r.any_notch && r.positive_notch);
tc.verifyEqual(r.max_interval_ms, 50, 'AbsTol', 6);
tc.verifyEqual(r.parts(1).sign, 1);
n = p_wave_notches(beat(fs, 'normal'), fs, 0.09*fs + 1, 0.21*fs + 1);
tc.verifyFalse(n.any_notch); tc.verifyTrue(isnan(n.max_interval_ms));
tc.verifyError(@() p_wave_notches(beat(fs, 'normal'), fs, 50, 51), 'p_wave_notches:window');
end

function test_st_segment_shape(tc)
fs = 500; x = beat(fs, 'coved');
r = st_segment_shape(x, fs, 0.32*fs + 1, t_peak=0.50*fs + 1, level=0);
tc.verifyEqual(r.brugada, 'coved');
tc.verifyGreaterThan(r.j_uV, 50);
tc.verifyTrue(any(strcmp(r.slope, {'upsloping', 'horizontal', 'downsloping'})));
n = st_segment_shape(beat(fs, 'normal'), fs, 0.335*fs + 1);
tc.verifyEmpty(n.brugada);  % no T peak
tc.verifyTrue(ischar(n.after_j));
e = st_segment_shape(x, fs, numel(x) - 1);
tc.verifyTrue(isnan(e.end_uV)); tc.verifyEmpty(e.slope); tc.verifyEmpty(e.after_j);
tc.verifyError(@() st_segment_shape(x, fs, []), 'st_segment_shape:j');
end

function test_t_wave_morphology(tc)
fs = 500; at = @(s) s*fs + 1;
r = t_wave_morphology(beat(fs, 'normal'), fs, at(0.42), at(0.55), at(0.68), [], level=0, u_peak=at(0.72));
tc.verifyTrue(r.upright); tc.verifyFalse(r.flat); tc.verifyFalse(r.biphasic);
tc.verifyTrue(r.symmetric); tc.verifyFalse(r.notched);
tc.verifyFalse(r.u_taller); tc.verifyTrue(islogical(r.tu_merged));
i = t_wave_morphology(beat(fs, 'tinv'), fs, at(0.42), at(0.55), at(0.68));
tc.verifyLessThan(i.amp_uV, -300); tc.verifyFalse(i.upright); tc.verifyEmpty(i.tu_merged);
b = t_wave_morphology(beat(fs, 'tbiph'), fs, at(0.42), at(0.52), at(0.72));
tc.verifyTrue(b.biphasic);
tc.verifyError(@() t_wave_morphology(beat(fs, 'normal'), fs, 400, 401, 402), 't_wave_morphology:window');
end

function test_wave_notches(tc)
fs = 1000; t = (0 : 199)/fs;
x = 500*exp(-0.5*((t - 0.08)/0.01).^2) + 500*exp(-0.5*((t - 0.12)/0.01).^2);
r = wave_notches(x, fs, 41, 161, 1, 0);
tc.verifySize(r.notches, [1 1]);
tc.verifyEqual(r.notches.index, 101, 'AbsTol', 1);
tc.verifyEqual(r.notches.interval_ms, 40, 'AbsTol', 2);
tc.verifySize(r.notches.peaks, [1 2]);
tc.verifyEqual(wave_notches(-x, fs, 41, 161, -1, 0).notches.index, r.notches.index); % negative wave
p = wave_notches(x, fs, 41, 161, 1, 0, struct('plateau_ms', [], 'find_slurs', false));
tc.verifyEmpty(p.plateau); tc.verifyEmpty(p.slurs);
s = wave_notches(x, fs, 10, 11, 1, 0);
tc.verifyTrue(isnan(s.peak)); tc.verifyEmpty(s.notches);
tc.verifyTrue(isnan(s.peak_uV)); % too short: NaN height (fixed key set), not 0
end

function test_precordial_transition(tc)
tc.verifyEqual(precordial_transition([100 200 500 900], [900 700 500 200]), 'at V3');
tc.verifyEqual(precordial_transition([100 200 800 900], [900 700 300 200]), 'V2-V3');
tc.verifyEqual(precordial_transition([900 900 900 900], [100 100 100 100]), 'before V1');
tc.verifyEqual(precordial_transition([100 100 100 100 900], -[900 900 900 900 100]), 'after V4');
tc.verifyEqual(precordial_transition([100 200 500 900]', [900 700 400 200], struct('equiphasic_tol', 0.3)), 'at V3');
tc.verifyError(@() precordial_transition([1 2 3], [1 2 3]), 'precordial_transition:leads');
end

function test_nan_beat_raises(tc)
% a beat with a NaN sample is not measured: '<function>:nan', 'beat contains NaN'
fs = 500; x = beat(fs, 'normal'); x(301) = NaN; at = @(s) s*fs + 1;
calls = {
    'qrs_wave_segments', @() qrs_wave_segments(x, fs, at(0.255), at(0.335))
    'qrs_delta_wave', @() qrs_delta_wave(x, fs, at(0.255), at(0.335))
    'terminal_qrs_notch_slur', @() terminal_qrs_notch_slur(x, fs, at(0.255), at(0.335))
    'p_wave_notches', @() p_wave_notches(x, fs, at(0.09), at(0.21))
    'epsilon_wave_detect', @() epsilon_wave_detect(x, fs, [])
    'st_segment_shape', @() st_segment_shape(x, fs, at(0.335))
    't_wave_morphology', @() t_wave_morphology(x, fs, at(0.42), at(0.55), at(0.68))
    'wave_notches', @() wave_notches(x, fs, at(0.27), at(0.32), 1, 0)};
for k = 1 : size(calls, 1)
    tc.verifyError(calls{k, 2}, [calls{k, 1} ':nan']);
    try
        calls{k, 2}();
    catch err
        tc.verifyEqual(err.message, 'beat contains NaN');
    end
end
end

function test_fixed_key_sets(tc)
% every field is present, in the early returns too
fs = 500; x = beat(fs, 'normal'); at = @(s) s*fs + 1;
keys = @(r) sort(fieldnames(r)).';
k_eps = sort({'present', 'index', 'height_uV'});
tc.verifyEqual(keys(epsilon_wave_detect(x, fs, [])), k_eps);
tc.verifyEqual(keys(epsilon_wave_detect(x, fs, at(0.335))), k_eps);
k_dw = sort({'present', 'start', 'peak', 'peak_uV', 'level1_uV', 'level2_uV', 'amp_uV', 'polarity', 'sign'});
d = qrs_delta_wave(x, fs, [], at(0.335));
tc.verifyEqual(keys(d), k_dw);
tc.verifyTrue(all(isnan([d.peak_uV, d.level1_uV, d.level2_uV, d.amp_uV])));
tc.verifyEqual(keys(qrs_delta_wave(x, fs, at(0.255), at(0.335))), k_dw);
k_tq = sort({'kind', 'jo', 'jp', 'jo_uV', 'jp_uV'});
q = terminal_qrs_notch_slur(beat(fs, 'qs'), fs, at(0.255), at(0.345));
tc.verifyEqual(keys(q), k_tq); tc.verifyTrue(isnan(q.jo_uV) && isnan(q.jp_uV));
n = terminal_qrs_notch_slur(x, fs, at(0.255), at(0.335));
tc.verifyEqual(n.kind, 'none'); tc.verifyEqual([n.jo_uV, n.jp_uV], [0 0]); tc.verifyTrue(isnan(n.jo));
k_st = sort({'j_uV', 'end_uV', 'change_uV', 'slope', 'sagitta_uV', 'curvature', 'after_j', 'brugada'});
e = st_segment_shape(x, fs, numel(x) - 1);
tc.verifyEqual(keys(e), k_st);
tc.verifyTrue(all(isnan([e.end_uV, e.change_uV, e.sagitta_uV]))); tc.verifyEmpty(e.curvature);
k_t = sort({'pos_uV', 'neg_uV', 'amp_uV', 'flat', 'upright', 'biphasic', 'sym_ratio', 'symmetric', 'notched', ...
    'tu_merged', 'u_taller'});
tc.verifyEqual(keys(t_wave_morphology(x, fs, at(0.42), at(0.55), at(0.68))), k_t);
k_p = sort({'level', 'parts', 'positive_notch', 'any_notch', 'max_interval_ms'});
tc.verifyEqual(keys(p_wave_notches(x, fs, at(0.09), at(0.21))), k_p);
k_w = sort({'peak', 'peak_uV', 'notches', 'slurs', 'plateau'});
tc.verifyEqual(keys(wave_notches(x, fs, 10, 11, 1, 0)), k_w);
tc.verifyEqual(keys(rs_interval(struct('name', {}, 'sign', {}, 'peak', {}), 1, fs)), sort({'rs', 'interval_ms'}));
end
