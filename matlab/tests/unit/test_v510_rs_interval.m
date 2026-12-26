function tests = test_v510_rs_interval
% Regression tests of the v5.1.0 RS complex of rs_interval (ecg-diagnosis review F6): by default the definition
% of Brugada et al. 1991 (doi:10.1161/01.CIR.83.5.1649: 'Complexes with QR, QRS, QS, monophasic R, or rSR
% morphology are not considered RS complexes'; 'The interval from the onset of the R wave to the deepest part of
% the S wave'), the 5.0.0 behavior as rs_definition 'any_r_then_s', and the same two readings in QRS_bizarre of
% ecg_morphology_qrs_12lead (bizarre_rs_definition; the longest RS interval of V1-V6 against 100 ms). The
% complexes are synthetic sums of Gaussian waves split by qrs_wave_segments. Mirrors
% python/tests/unit/test_v510_rs_interval.py (samples 1-based here).
tests = functiontests(localfunctions);
end

function c = constants()
c.fs = 500;             % Hz
c.n = 300;              % samples of a beat
c.on = 101; c.off = 161;    % QRS onset and offset (1-based samples)
end

function t = complexes()
% name, Gaussian waves [amplitude uV, center (0-based sample), width samples], expected labels, RS complex by
% 'brugada', RS complex by 'any_r_then_s' (the 5.0.0 behavior)
t = {
    'RS',   [900 115 4; -700 132 4],                {'R', 'S'},        true,  true
    'rS',   [150 112 3; -900 128 5],                {'R', 'S'},        true,  true
    'qRS',  [-150 110 3; 900 122 4; -500 136 4],    {'Q', 'R', 'S'},   false, true
    'QR',   [-400 112 4; 900 128 4],                {'Q', 'R'},        false, false
    'QS',   [-900 128 8],                           {'QS'},            false, false
    'R',    [900 128 6],                            {'R'},             false, false
    'rSR''', [200 110 3; -500 122 4; 800 138 4],    {'R', 'S', 'R'''}, false, true
    };
end

function x = gauss(w)
% Sum of Gaussian waves, rows [amplitude uV, center (0-based sample), width samples]
c = constants();
k = 0 : c.n - 1;
x = zeros(1, c.n);
for i = 1 : size(w, 1)
    x = x + w(i, 1) * exp(-0.5 * ((k - w(i, 2)) / w(i, 3)) .^ 2);
end
end

function x = beat(name)
t = complexes();
x = gauss(t{strcmp(t(:, 1), name), 2});
end

function ms = s_ms(waves)
% QRS onset to the nadir of the first S wave (ms)
c = constants();
s = waves(find(strcmp({waves.name}, 'S'), 1));
ms = 1000 * (s.peak - c.on) / c.fs;
end

function check(tc, definition, col)
c = constants();
t = complexes();
for i = 1 : size(t, 1)
    waves = qrs_wave_segments(gauss(t{i, 2}), c.fs, c.on, c.off).waves;
    tc.verifyEqual({waves.name}, t{i, 3}, t{i, 1});    % the labels of the 12-lead QRS morphology
    if isempty(definition)
        res = rs_interval(waves, c.on, c.fs);
    else
        res = rs_interval(waves, c.on, c.fs, definition);
    end
    tc.verifyEqual(sort(fieldnames(res))', {'interval_ms', 'rs'}, t{i, 1});
    tc.verifyEqual(res.rs, t{i, col}, t{i, 1});
    if res.rs
        tc.verifyEqual(res.interval_ms, s_ms(waves), t{i, 1});
    else
        tc.verifyTrue(isnan(res.interval_ms), t{i, 1});
    end
end
end

function test_rs_complex_of_brugada_1991_is_the_default(tc)
check(tc, [], 4);           % R-wave onset (the QRS onset) to the S nadir
check(tc, 'brugada', 4);
check(tc, "brugada", 4);
end

function test_any_r_then_s_is_the_5_0_0_behaviour(tc)
check(tc, 'any_r_then_s', 5);   % from the QRS onset: a Q wave is part of the interval
end

function test_interval_of_a_constructed_rs_complex(tc)
% R onset at sample 101, S nadir at sample 133: 32 samples at 500 Hz = 64 ms
c = constants();
waves = struct('name', {'R', 'S'}, 'sign', {1, -1}, 'peak', {116, 133});
for definition = {'brugada', 'any_r_then_s'}
    res = rs_interval(waves, 101, c.fs, definition{1});
    tc.verifyTrue(res.rs); tc.verifyEqual(res.interval_ms, 64);
end
res = rs_interval(waves, 101, 360.5);               % fs not an integer
tc.verifyEqual(res.interval_ms, 1000 * 32 / 360.5, 'RelTol', 1e-12);
res = rs_interval(waves', 101, c.fs);               % a column of waves
tc.verifyEqual(res.interval_ms, 64);
% the split of the synthetic RS complex has its S nadir on the same sample
w = qrs_wave_segments(beat('RS'), c.fs, c.on, c.off).waves;
tc.verifyEqual(rs_interval(w, c.on, c.fs).interval_ms, 64);
end

function test_no_wave_and_unknown_definition(tc)
c = constants();
none = struct('name', {}, 'sign', {}, 'peak', {});
for definition = {'brugada', 'any_r_then_s'}
    res = rs_interval(none, c.on, c.fs, definition{1});
    tc.verifyFalse(res.rs); tc.verifyTrue(isnan(res.interval_ms));
end
w = qrs_wave_segments(beat('RS'), c.fs, c.on, c.off).waves;
tc.verifyError(@() rs_interval(w, c.on, c.fs, 'other'), 'rs_interval:rs_definition');
end

% ---- QRS_bizarre of ecg_morphology_qrs_12lead: no RS complex in V1-V6, or the longest RS interval above 100 ms

function d = delineation(beats)
% A delineation built by hand: the average beats of V1-V6 (uV) with the same QRS points (1-based)
c = constants();
leads = {'V1', 'V2', 'V3', 'V4', 'V5', 'V6'};
pts = repmat({struct('qrs_onset', c.on, 'qrs_offset', c.off)}, 1, 6);
d = struct('leads', {leads}, 'ecg_filtered', zeros(6, 2000), 'r_peaks', [501 1001 1501], ...
    'dominant', true(1, 3), 'avg_beat', beats, 'beat_labels', ones(1, 3), 'beat_lags', zeros(1, 3), ...
    'cluster_corr', ones(1, 3), 'info', struct('p_sync', NaN), ...
    'named_points', struct('beats', {{struct(), struct(), struct()}}, 'leads', {pts}, ...
    'global_points', struct(), 'own', struct()));
end

function tf = bizarre(beats, varargin)
c = constants();
q = ecg_morphology_qrs_12lead(delineation(beats), c.fs, varargin{:});
tf = q.QRS_bizarre;
end

function test_bizarre_qrs_without_an_rs_complex_in_any_precordial_lead(tc)
% qRS in every precordial lead: no RS complex by Brugada et al. 1991 (ventricular origin); with the 5.0.0
% reading every lead has an RS complex with a short interval (72 ms)
beats = repmat(beat('qRS'), 6, 1);
tc.verifyEqual(bizarre(beats), true);
tc.verifyEqual(bizarre(beats, 'bizarre_rs_definition', 'brugada'), true);
tc.verifyEqual(bizarre(beats, 'bizarre_rs_definition', 'any_r_then_s'), false);
% QR, QS, monophasic R and rSR' only: no RS complex either
tc.verifyEqual(bizarre([beat('QR'); beat('QS'); beat('R'); beat('rSR'''); beat('QS'); beat('R')]), true);
end

function test_bizarre_qrs_reads_the_longest_rs_interval(tc)
c = constants();
% short RS complexes in V1-V6: not bizarre under both definitions
tc.verifyEqual(bizarre([repmat(beat('RS'), 3, 1); repmat(beat('rS'), 3, 1)]), false);
tc.verifyEqual(bizarre(repmat(beat('RS'), 6, 1), 'bizarre_rs_definition', 'any_r_then_s'), false);
% one lead with a long RS complex (R onset 0-based 100, S nadir 155: 110 ms): the longest interval decides
long_rs = gauss([900 118 5; -600 155 4]);
res = rs_interval(qrs_wave_segments(long_rs, c.fs, c.on, c.off).waves, c.on, c.fs);
tc.verifyTrue(res.rs); tc.verifyEqual(res.interval_ms, 110);
beats = [repmat(beat('RS'), 5, 1); long_rs];
tc.verifyEqual(bizarre(beats), true);
tc.verifyEqual(bizarre(beats, 'bizarre_rs_interval_ms', 110), false);   % 'more than': 110 ms is not above 110 ms
% a wide qRS (QRS onset to the S nadir 110 ms) beside short RS complexes: its interval is not an RS interval by
% Brugada et al. 1991; the 5.0.0 reading measured it from the Q onset and found it above 100 ms
wide = gauss([-150 106 2; 900 120 4; -600 155 4]);
w = qrs_wave_segments(wide, c.fs, c.on, c.off).waves;
tc.verifyEqual({w.name}, {'Q', 'R', 'S'});
res = rs_interval(w, c.on, c.fs, 'any_r_then_s');
tc.verifyTrue(res.rs); tc.verifyEqual(res.interval_ms, 110);
beats = [repmat(beat('RS'), 5, 1); wide];
tc.verifyEqual(bizarre(beats), false);
tc.verifyEqual(bizarre(beats, 'bizarre_rs_definition', 'any_r_then_s'), true);
end

function test_bizarre_rs_definition_unknown(tc)
tc.verifyError(@() bizarre(repmat(beat('RS'), 6, 1), 'bizarre_rs_definition', 'other'), ...
    'ecg_morphology_qrs_12lead:bizarre_rs_definition');
end
