function tests = test_t1b_rhythm_beats
% Regression tests of tracker items 176, 178 and 179 (2026-12-22 review round), mirrored in
% python/tests/unit/test_t1b_rhythm_beats.py:
% - 176: rr_interval_series kind 'rr_ratio', reference 'previous': the previous RR interval is a reference only
%   when both of its beats are kept (else the beat is left out).
% - 178: beat_classify_12lead p_premature_ratio, the PP-ratio limit of a premature P wave (default
%   premature_ratio).
% - 179: atrial_rhythm_march drops candidate cycles below 2 samples (the march hung at a very low fs).
tests = functiontests(localfunctions);
end

function setupOnce(tc)
tc.TestData.L = {'I', 'II', 'III', 'aVR', 'aVL', 'aVF', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6'};
tc.TestData.fs = 500; % Hz
end

% ---------------------------------------------------------------------------------------------------------- 176
function test_rr_ratio_previous_follows_keep(tc)
fs = 100; % Hz
r = [1, 101, 201, 261, 401, 501]; % samples; beat 4 is a premature beat, not kept
keep = logical([1, 1, 1, 0, 1, 1]);
% beats 5 and 6: the previous interval has the unkept beat 4 at one end, so they have no reference
[ratio, beat] = rr_interval_series(r, fs, kind='rr_ratio', which='preceding', reference='previous', keep=keep);
tc.verifyEqual(beat, [3, 4]);
tc.verifyEqual(ratio, [1.0, 0.6], 'AbsTol', 1e-12);
[ratio, beat] = rr_interval_series(r, fs, kind='rr_ratio', which='following', reference='previous', keep=keep);
tc.verifyEqual(beat, [2, 3]);
tc.verifyEqual(ratio, [1.0, 0.6], 'AbsTol', 1e-12);
% all beats kept: every beat with a previous interval has a reference
[ratio, beat] = rr_interval_series(r, fs, kind='rr_ratio', which='preceding', reference='previous');
tc.verifyEqual(beat, [3, 4, 5, 6]);
tc.verifyEqual(ratio, [1.0, 0.6, 1400/600, 1000/1400], 'AbsTol', 1e-12);
end

% ---------------------------------------------------------------------------------------------------------- 178
function test_p_premature_ratio(tc)
tc.assumeTrue(wavedet_available(), 'wavedet (third_party/wavedet, the default fusion) is not on the path');
tc.assumeTrue(exist('atrial_activity_12lead', 'file') == 2, 'atrial_activity_12lead is not on the path');
L = tc.TestData.L;
fs = tc.TestData.fs;
x = synth_pac(fs);
w = warning('off', 'all');
c = onCleanup(@() warning(w));
d = ecg_delineate_12lead(x, fs, L);
a = atrial_activity_12lead(d, fs);
clear_beats = [4, 8, 12]; % the premature atrial beats
base = beat_classify_12lead(x, fs, d, L, atrial=a);
tc.verifyEqual(find(base.p_clear), clear_beats);
% default: the value of premature_ratio
same = beat_classify_12lead(x, fs, d, L, atrial=a, p_premature_ratio=0.9);
tc.verifyEqual(same.beat_class, base.beat_class);
tc.verifyEqual(same.p_clear, base.p_clear);
% a P-wave limit below the PP ratio of the premature P waves: no distinct premature P wave; the RR ratios of the
% ventricular test are unchanged
low = beat_classify_12lead(x, fs, d, L, atrial=a, p_premature_ratio=0.5);
tc.verifyFalse(any(low.p_clear));
tc.verifyEqual(low.info.rr_ratio, base.info.rr_ratio);
% premature_ratio alone sets both limits; p_premature_ratio decouples the atrial one
b = beat_classify_12lead(x, fs, d, L, atrial=a, premature_ratio=0.5);
tc.verifyFalse(any(b.p_clear));
b = beat_classify_12lead(x, fs, d, L, atrial=a, premature_ratio=0.5, p_premature_ratio=0.9);
tc.verifyEqual(find(b.p_clear), clear_beats);
end

% ---------------------------------------------------------------------------------------------------------- 179
function test_march_low_fs_returns(tc)
% No candidate cycle at all (the events 9996 ms apart, above 3 x 2000 ms): no rhythm (MATLAB errored). Checked
% first: on the old code it errors here instead of reaching the hang below (a MATLAB thread cannot be stopped).
out = atrial_rhythm_march([2, 5000], 500, 6000);
tc.verifyFalse(out.accepted);
tc.verifyTrue(isnan(out.cycle_ms));
tc.verifyEmpty(out.grid);
tc.verifyEqual(out.score, -inf);
% fs = 2 Hz: the 1-sample event difference gives a cycle of 0.5 samples, rounded to 0 (the march hung)
t0 = tic;
out = atrial_rhythm_march([2, 3], 2, 20);
tc.verifyLessThan(toc(t0), 5);
tc.verifyFalse(out.accepted);
tc.verifyTrue(isnan(out.cycle_ms));
tc.verifyEmpty(out.grid);
end

function x = synth_pac(fs)
% 12 x samples (uV) of sinus beats with a conducted premature atrial beat every fourth beat (the Gaussian waves of
% test_ecg_detections_12lead_rhythm_beats.m)
G = [1.0, 1.0, 0.2, 1.0; 1.2, 1.3, 0.3, 1.1; 0.3, 0.4, 0.2, 0.2; -1.0, -1.1, -0.1, -0.9; ...
    0.5, 0.4, 0.1, 0.4; 0.8, 0.9, 0.3, 0.7; 0.6, -0.5, 1.5, -0.3; 0.7, 0.3, 2.0, 0.8; ...
    0.8, 0.8, 1.5, 1.0; 0.9, 1.4, 0.8, 1.2; 0.9, 1.5, 0.4, 1.1; 0.8, 1.3, 0.2, 0.9]; % P, QRS (R), S, T gains
dur_s = 10.0;       % record length (s)
sinus_rr_s = 0.8;   % sinus cycle (s)
pac_ratio = 0.8;    % RR (and PP) of the premature atrial beats over the sinus cycle
pause_ratio = 1.15; % RR after a premature atrial beat over the sinus cycle
n = floor(dur_s * fs + 1e-9);
t = (0 : n - 1) / fs;
g = @(c, w) exp(-0.5 * ((t - c) / w) .^ 2);
x = zeros(12, n);
rr = [1.0, 1.0, pac_ratio, pause_ratio];
tb = 0.5;
i = 0;
while tb < dur_s - 0.5
    x = x + G(:, 1) * 150 .* g(tb - 0.16, 0.02); % P wave
    q = -100 * g(tb - 0.02, 0.007) + 1200 * g(tb, 0.010);
    x = x + (G(:, 2) .* q + G(:, 3) .* (-300 * g(tb + 0.022, 0.009)) + G(:, 4) * 300 .* g(tb + 0.26, 0.05));
    tb = tb + rr(mod(i, 4) + 1) * sinus_rr_s;
    i = i + 1;
end
end
