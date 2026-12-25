function tests = test_eeg_phase_toolbox
% EEG phase analysis (Cerebral Signal Phase Analysis toolbox)
tests = functiontests(localfunctions);
end

function setupOnce(tc)
tc.TestData.fs = 128; tc.TestData.t = (0 : 1023)/128;
end

function test_trad_phase_of_a_sinusoid(tc)
% each row keeps k +/- WS/2 Hz (open issue 18): with WS = 4 Hz a 6 Hz tone is in the rows of
% 5-7 Hz with its amplitude, frequency and phase (no lag), and not in the rows of 1-2 Hz (stop band)
d = tc.TestData; x = cos(2*pi*6*d.t + 0.4);
[ph, f, amp] = phase_est_trad(x, d.fs, 4, 8, 64);
m = 201 : length(x) - 200;
a = median(amp(:, m), 2);
tc.verifyEqual(a(5 : 7), ones(3, 1), 'AbsTol', 0.01);
tc.verifyLessThan(a(1 : 2), 0.01*ones(2, 1));
tc.verifyEqual(median(f(5 : 7, m), 2), 6*ones(3, 1), 'AbsTol', 0.01);
err = angle(exp(1j*(ph(6, m) - (2*pi*6*d.t(m) + 0.4))));
tc.verifyLessThan(max(abs(err)), 0.01);
tc.verifyError(@() phase_est_trad(x, d.fs, 4, 61, []), 'phase_est_trad:max_f');
end

function test_zppp_and_tfp_track_the_frequency(tc)
d = tc.TestData; x = cos(2*pi*10*d.t);
rng(1); [~, f] = phase_est_zppp(x, d.fs, 4, 12, 64, 2);
tc.verifyEqual(median(f(10, 201 : end - 200)), 10, 'AbsTol', 0.1);
rng(1); p0 = phase_est_zppp(x, d.fs, 4, 12, 64, 2, 0); % pert_size = 0: the designed filter (open issue 19)
tc.verifyEqual(p0, phase_est_zppp(x, d.fs, 4, 12, 64, 0), 'AbsTol', 1e-9);
tc.verifyError(@() phase_est_zppp(x, d.fs, 4, 12, 64, 2, 1), 'phase_est_zppp:pert_size');
rng(2); [~, f] = phase_est_tfp(x, d.fs, 10, 4, [], [], [], 3);
tc.verifyEqual(median(f(201 : end - 200)), 10, 'AbsTol', 0.1);
end

function test_zppp_rows_at_exact_frequencies(tc)
% matlab_issues item 56: row k is the band at exactly k Hz with its amplitude (an 8 Hz tone at
% fs = 1000 Hz was read from the 10 Hz bin of ndft = 100, with half its amplitude)
fs = 1000; t = (0 : 3999)/fs; x = 2*cos(2*pi*8*t + 0.4);
rng(1); [ph, f, amp] = phase_est_zppp(x, fs, 4, 10, [], 2);
m = 1001 : length(x) - 1000;
a = median(amp(:, m), 2);
tc.verifyEqual(a(8), 2, 'AbsTol', 0.1);
tc.verifyLessThan(a(1 : 4), 0.2*ones(4, 1)); % outside the band 8 +/- 4 Hz
tc.verifyEqual(median(f(8, m)), 8, 'AbsTol', 0.01);
err = angle(exp(1j*(ph(8, m) - (2*pi*8*t(m) + 0.4))));
tc.verifyLessThan(max(abs(err)), 0.15);
tc.verifyError(@() phase_est_zppp(x, 128, 4, 61, [], 0), 'phase_est_zppp:max_f');
end

function test_phase_features_and_plv(tc)
d = tc.TestData;
ph = [linspace(0, 10, 300), 10.5 + linspace(0, 10, 300)];
[~, ~, PS] = phase_features(ph, d.fs, 0.2);
tc.verifyEqual(nnz(PS), 2);
ph2 = linspace(0, 20, 600); % the 2 x N form equals the call with two sequences
two = cell(1, 5); mat = cell(1, 5);
[two{:}] = phase_features(ph, d.fs, 0.2, ph2);
[mat{:}] = phase_features([ph; ph2], d.fs, 0.2);
tc.verifyEqual(mat, two);
tc.verifySize(mat{5}, [1 600]); tc.verifyEqual(mat{5}, ph - ph2);
x = cos(2*pi*6*d.t); y = cos(2*pi*6*d.t + 0.7);
[~, ~, ~, ~, PD] = phase_features_multi_ch('Trad', x, y, d.fs, 6, 4, 64, []);
tc.verifyEqual(median(PD(201 : end - 200)), -0.7, 'AbsTol', 0.05);
tc.verifyGreaterThan(plv_raw_sig('Trad', x, d.fs, 6, 4, 64, [], y), 0.95);
IF = phase_features_single_ch('Trad', x, d.fs, 6, 4, 64, []);
tc.verifyEqual(median(IF(201 : end - 200)), 6, 'AbsTol', 0.05);
end

function test_phase_features_last_difference(tc)
% matlab_issues item 122: the first difference is padded with its last value (a 0 pad gave a
% spurious phase shift event at sample N-1 whenever 2*pi*f/fs >= Th, and IF(N) = 0)
d = tc.TestData;
[IF, ~, PS] = phase_features(0.5 * (0 : 599), d.fs, 0.2); % 0.5 rad per sample, no phase shift
tc.verifyEqual(nnz(PS), 0);
tc.verifyEqual(IF(end), IF(end - 1));
x = cos(2*pi*6*d.t); % 2*pi*6/128 = 0.29 rad per sample >= 0.2 (the Trad threshold)
[~, ~, PS] = phase_features_single_ch('Trad', x, d.fs, 6, 4, 64, []);
tc.verifyEqual(PS(end - 1), 0);
end

function test_phase_features_threshold_input(tc)
% matlab_issues item 181: the event threshold Th (rad per sample) is an optional input after
% pertnum; [] keeps the method default (0.2 rad for 'Trad')
d = tc.TestData;
x = cos(2*pi*6*d.t + pi*(d.t >= 4)); % a phase jump of pi rad at 4 s
y = cos(2*pi*6*d.t);
dflt = cell(1, 4); same = cell(1, 4);
[dflt{:}] = phase_features_single_ch('Trad', x, d.fs, 6, 4, 64, []);
[same{:}] = phase_features_single_ch('Trad', x, d.fs, 6, 4, 64, [], 0.2);
tc.verifyEqual(same, dflt);
tc.verifyGreaterThanOrEqual(nnz(dflt{3}), 1);
[~, PR, PS, PL] = phase_features_single_ch('Trad', x, d.fs, 6, 4, 64, [], 10); % above any variation
tc.verifyEqual(nnz(PS), 0);
tc.verifyTrue(all(PR == 1.1) && all(PL == 1.1));
dflt2 = cell(1, 5); same2 = cell(1, 5);
[dflt2{:}] = phase_features_multi_ch('Trad', x, y, d.fs, 6, 4, 64, []);
[same2{:}] = phase_features_multi_ch('Trad', x, y, d.fs, 6, 4, 64, [], []);
tc.verifyEqual(same2, dflt2);
tc.verifyGreaterThanOrEqual(nnz(dflt2{2}), 1);
[PR, PS, PL] = phase_features_multi_ch('Trad', x, y, d.fs, 6, 4, 64, [], 10);
tc.verifyEqual(nnz(PS), 0);
tc.verifyTrue(all(PR == 1.1) && all(PL == 1.1));
end

function test_ar_synthesis(tc)
rng(3); x = filter(1, [1 -1.5 0.7], randn(1, 1600));
y = eeg_gen_ar(x, 100, 16, 4, 2);
tc.verifySize(y, [1 1600]);
tc.verifyError(@() eeg_gen_ar(x, 100, 11, [], 2), ?MException);
tc.verifySize(eeg_gen_ar(x, 100, 4.5, 1.5, 2), [1 450]); % win*fs is an integer number of samples
% fs need not be an integer: round(win*fs) = 302 samples per window, 2 windows
tc.verifySize(eeg_gen_ar(x, 100.5, 6, 3, 2), [1 604]);
end

function test_ar_synthesis_power_modes(tc)
% eeg_gen_ar power modes: 'track-power' follows the window power of the input, 'stationary-power'
% (default) keeps the overall input level in every window, and both carry the filter state across
% the windows (no zero-state restart at the joins); 'unit-variance' is the legacy Synth_EEG
fs = 100; wl = 400; g = [1 4 0.5 2 1 4 0.5 2]; % 8 windows of 4 s, window gains of the input
rng(3); x = filter(1, [1 -1.5 0.7], randn(1, 8*wl)) .* repelem(g, wl);
P = mean(reshape(x, wl, []).^2, 1); % window powers of the input
n_runs = 10; r_track = zeros(n_runs, 8); r_stat = zeros(n_runs, 8);
j_stat = []; j_unit = [];
starts = wl+1 : wl : 8*wl; % first samples of windows 2..8
for s = 1 : n_runs
    rng(10 + s); y = eeg_gen_ar(x, fs, 32, 4, 2, 'track-power');
    r_track(s, :) = mean(reshape(y, wl, []).^2, 1);
    rng(10 + s); y = eeg_gen_ar(x, fs, 32, 4, 2); % default 'stationary-power'
    r_stat(s, :) = mean(reshape(y, wl, []).^2, 1); j_stat = [j_stat, abs(y(starts))/sqrt(mean(P))]; %#ok<AGROW>
    rng(10 + s); y = eeg_gen_ar(x, fs, 32, 4, 2, 'unit-variance');
    j_unit = [j_unit, abs(y(starts))/sqrt(mean(y.^2))]; %#ok<AGROW>
end
tc.verifyEqual(sqrt(mean(r_track, 1)./P), ones(1, 8), 'AbsTol', 0.35); % tracks the input power (the carried state smooths the level steps)
tc.verifyEqual(sqrt(mean(r_stat, 1)/mean(P)), ones(1, 8), 'AbsTol', 0.25); % stationary at the overall level
% joins: the first sample of a window has the window's level (mean |N(0,1)| = 0.8) when the state is
% carried; the zero-state restart of 'unit-variance' gives the innovation only (a much lower level)
tc.verifyGreaterThan(mean(j_stat), 0.6);
tc.verifyLessThan(mean(j_unit), 0.5);
tc.verifyError(@() eeg_gen_ar(x, fs, 32, 4, 2, 'unknown'), 'eeg_gen_ar:power');
tc.verifySize(eeg_gen_ar(x', fs, 32, 4, 2, []), [1 8*wl]); % column input, [] for the default mode
end
