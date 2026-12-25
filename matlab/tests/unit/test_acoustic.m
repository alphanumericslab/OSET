function tests = test_acoustic
% Acoustic peak detector: beats of synthetic SCG-like (5 Hz bursts) and PCG-like signals with a
% known rhythm
tests = functiontests(localfunctions);
end

function test_detects_every_beat(tc)
rng(7);
fs = 500; n = 30 * fs; t = (0 : n - 1) / fs;
beats = 0.5 : 0.9 : 29.5;
x = 0.2 * randn(1, n);
for b = beats, x = x + exp(-0.5 * ((t - b) / 0.08).^2) .* sin(2*pi*5*(t - b)); end
q = struct('verbose', false, 'plot_results', false, 'plot_inst_freq', false);
[pk, ~, hr_s] = peak_det_acoustic(x, fs, q);
tc.verifyNumElements(pk, numel(beats));
tc.verifyLessThan(max(abs((pk - 1) / fs - beats)), 0.05);
tc.verifyEqual(median(hr_s), 60 / 0.9, 'RelTol', 0.01);
tc.verifyEqual(hr_s, 60 / 0.9 * ones(size(hr_s)), 'RelTol', 0.08);
end

function test_pcg_recommended_setting(tc)
% item 202: synthetic PCG (S1 at 50 Hz and S2 at 80 Hz, 15 ms Gaussian bursts, fs = 2000 Hz). The
% default 'WAVELET' band (about 2-8 Hz, the SCG/Doppler setting) misses beats; the recommended
% 'CUSTOM' 25-150 Hz Butterworth band-pass of the help finds every beat
rng(1);
fs = 2000; n = 30 * fs; t = (0 : n - 1) / fs;
beats = 0.5 : 0.85 : 29.5;
x = 0.3 * randn(1, n);
for b = beats
    x = x + exp(-0.5 * ((t - b) / 0.015).^2) .* sin(2*pi*50*(t - b)) ...
        + 0.7 * exp(-0.5 * ((t - b - 0.32) / 0.015).^2) .* sin(2*pi*80*(t - b - 0.32));
end
q = struct('verbose', false, 'plot_results', false, 'plot_inst_freq', false);
pk = peak_det_acoustic(x, fs, q);
tc.verifyLessThan(numel(pk), numel(beats));
[b, a] = butter(4, [25 150] / (fs / 2), 'bandpass');
qc = q; qc.filter_type = 'CUSTOM'; qc.h_bp_b = b; qc.h_bp_a = a;
pk = peak_det_acoustic(x, fs, qc);
tc.verifyNumElements(pk, numel(beats));
tc.verifyLessThan(max(abs((pk - 1) / fs - beats)), 0.02);
end

function test_inputs_and_outputs_of_the_options(tc)
% column input with the plots, 12 outputs without the instantaneous analysis, spectrogram overlap
% in seconds, wavelet name used for analysis and synthesis, 'MATCHED' error
rng(7);
fs = 500; n = 30 * fs; t = (0 : n - 1) / fs;
beats = 0.5 : 0.9 : 29.5;
x = 0.2 * randn(1, n);
for b = beats, x = x + exp(-0.5 * ((t - b) / 0.08).^2) .* sin(2*pi*5*(t - b)); end
q = struct('verbose', false, 'plot_results', false, 'plot_inst_freq', false);
pk = peak_det_acoustic(x, fs, q);
vis = get(0, 'DefaultFigureVisible'); set(0, 'DefaultFigureVisible', 'off');
restore = onCleanup(@() set(0, 'DefaultFigureVisible', vis));
figs = findall(0, 'Type', 'figure');
qp = q; qp.plot_results = true; qp.plot_spectrogram = true; qp.spectrogram_win_overlap = 0.1; % seconds
pk_col = peak_det_acoustic(x', fs, qp); % column vector, with the plots
close(setdiff(findall(0, 'Type', 'figure'), figs));
tc.verifyEqual(pk_col, pk);
out = cell(1, 12);
[out{:}] = peak_det_acoustic(x, fs, q);
tc.verifyTrue(all(cellfun(@isempty, out(7 : 12)))); % amp_hilbert was unassigned
qw = q; qw.wden_type = 'db2';
[pk_db2, ~, ~, ~, bp] = peak_det_acoustic(x, fs, qw);
tc.verifyNumElements(pk_db2, numel(beats));
lev = round(log2(fs / 7)) : round(log2(fs / 3));
wt = modwt(saturation_tanh(x - mean(x), 5, 'ksigma'), 'db2', lev(end));
wt(setdiff(1 : size(wt, 1), lev), :) = 0;
tc.verifyEqual(bp, imodwt(wt, 'db2'), 'AbsTol', 1e-12); % the same wavelet for analysis and synthesis
qm = q; qm.filter_type = 'MATCHED'; % without a template
tc.verifyError(@() peak_det_acoustic(x, fs, qm), 'peak_det_acoustic:matchedFilter');
end

function test_matched_filter_aligned_with_the_events(tc)
% item 44: 'MATCHED' filters with the time-reversed template and compensates the filter delay:
% an asymmetric (chirp) template at known positions, non-integer fs, odd and even template lengths
fs = 512.3; n = round(20 * fs);
rr = 0.8 + 0.2 * abs(sin(0 : 24));
ev = round((0.7 + [0, cumsum(rr)]) * fs); % 0-based event samples (template sample floor(L/2))
ev = ev(ev < n - 60);
q = struct('verbose', false, 'plot_results', false, 'plot_inst_freq', false, 'filter_type', 'MATCHED');
for L = [51, 50]
    c = floor(L / 2);
    tt = ((0 : L - 1) - c) / fs;
    tmpl = exp(-0.5 * (tt / 0.015).^2) .* sin(2*pi*(25*tt + 600*tt.^2));
    rng(3);
    x = 0.3 * randn(1, n);
    for e = ev, x(e - c + 1 : e - c + L) = x(e - c + 1 : e - c + L) + tmpl; end
    q.matched_filter_template = tmpl';  % any orientation
    pk = peak_det_acoustic(x, fs, q);
    tc.verifyNumElements(pk, numel(ev));
    tc.verifyLessThanOrEqual(max(abs((pk - 1) - ev)), 2); % within 2 samples of the events
    q.matched_filter_template = fliplr(tmpl); % the wrong (time-reversed) template is off
    pk_wrong = peak_det_acoustic(x, fs, q);
    tc.verifyGreaterThan(max(abs((pk_wrong - 1) - ev)), 3);
end
end

function test_inst_params_without_plots_and_single_peak(tc)
% item 44: compute_inst_params gives the six instantaneous outputs without figures (the values of
% plot_inst_freq); the envelope is real and non-negative; a single peak gives hr = NaN (errored)
rng(7);
fs = 500; n = 10 * fs; t = (0 : n - 1) / fs;
x = 0.2 * randn(1, n);
for b = 0.5 : 0.9 : 9.5, x = x + exp(-0.5 * ((t - b) / 0.08).^2) .* sin(2*pi*5*(t - b)); end
q = struct('verbose', false, 'plot_results', false, 'plot_inst_freq', false, 'compute_inst_params', true);
figs = findall(0, 'Type', 'figure');
out = cell(1, 12);
[out{:}] = peak_det_acoustic(x, fs, q);
tc.verifyEmpty(setdiff(findall(0, 'Type', 'figure'), figs));
vis = get(0, 'DefaultFigureVisible'); set(0, 'DefaultFigureVisible', 'off');
restore = onCleanup(@() set(0, 'DefaultFigureVisible', vis));
qp = q; qp.compute_inst_params = false; qp.plot_inst_freq = true;
ref = cell(1, 12);
[ref{:}] = peak_det_acoustic(x, fs, qp);
close(setdiff(findall(0, 'Type', 'figure'), figs));
tc.verifyFalse(any(cellfun(@isempty, out(7 : 12))));
tc.verifyEqual(out, ref);
tc.verifyTrue(isreal(out{6}) && all(out{6} >= 0));
x1 = zeros(1, 4 * fs); t1 = (0 : 4 * fs - 1) / fs;
x1 = x1 + exp(-0.5 * ((t1 - 2) / 0.03).^2) .* sin(2*pi*30*(t1 - 2));
[pk, hr, hr_s] = peak_det_acoustic(x1, fs, struct('verbose', false, 'plot_results', false, ...
    'plot_inst_freq', false, 'filter_type', 'BYPASS'));
tc.verifyEqual(pk, 1000);
tc.verifyTrue(isnan(hr) && isnan(hr_s));
end
