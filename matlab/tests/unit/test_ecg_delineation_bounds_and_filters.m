function tests = test_ecg_delineation_bounds_and_filters
% ecg-diagnosis ports (re-synced to the reviewed Python version: fixed field sets, knot checks): half_gaussian_bounds (and envelope_poly_peak, tangent_baseline_bound,
% segment_line, model_curve), st_level_model, ecg_wave_components_nsca, ecg_prefilter_diagnostic,
% baseline_knot_lines, masked_lag_correlation
tests = functiontests(localfunctions);
end

function x = gauss_wave(n, c, sl, sr, amp, lev)
t = 1 : n;
x = lev + amp * exp(-0.5 * ((t - c) / sl).^2);
x(t > c) = lev + amp * exp(-0.5 * ((t(t > c) - c) / sr).^2);
end

function test_half_gaussian_bounds_recovers_a_gaussian(tc)
fs = 1000; g = 10 .^ linspace(log10(2), log10(200), 120);
sl = g(40); sr = g(55); % widths on the grid (ms = samples at 1 kHz)
x = gauss_wave(600, 300, sl, sr, 100, 5);
out = half_gaussian_bounds(x', fs, 300, 150, 550);
tc.verifyEqual(out.s_left, sl, 'RelTol', 1e-9);
tc.verifyEqual(out.s_right, sr, 'RelTol', 1e-9);
tc.verifyEqual(out.onset, 300 - 3 * sl, 'RelTol', 1e-9);
tc.verifyEqual(out.offset, 300 + 3 * sr, 'RelTol', 1e-9);
tc.verifyEqual([out.amp_left, out.level_right], [100, 5], 'AbsTol', 1e-8);
tc.verifyEqual(out.c_left, 300);
% negative polarity: same bounds, signed amplitude
neg = half_gaussian_bounds(-x, fs, 300, 150, 550, pol=-1);
tc.verifyEqual([neg.onset, neg.offset], [out.onset, out.offset], 'RelTol', 1e-12);
tc.verifyEqual(neg.amp_left, -100, 'AbsTol', 1e-8);
% k = 'noise', hann and sigmoid shapes and the nls fit run and give ordered bounds
rng(0); xn = x + 0.5 * randn(size(x));
for prm = {struct(), struct('shape', 'hann'), struct('shape', 'sigmoid'), struct('fit', 'nls'), ...
        struct('segment', 'to_minimum')}
    o = half_gaussian_bounds(xn, fs, 300, 150, 550, prm{1}, pol=1, k='noise');
    tc.verifyLessThan(o.onset, 300); tc.verifyGreaterThan(o.offset, 300);
end
o = half_gaussian_bounds(xn, fs, 300, 150, 550, struct('fit', 'nls'), pol=1, k=3);
tc.verifyEqual(o.onset, out.onset, 'AbsTol', 3);
% too short side and wrong polarity: NaN
o = half_gaussian_bounds(x, fs, 300, 298, 550);
tc.verifyTrue(isnan(o.onset) && isnan(o.c_left) && ~isnan(o.offset));
o = half_gaussian_bounds(x, fs, 300, 150, 550, pol=-1);
tc.verifyTrue(isnan(o.onset) && isnan(o.offset));
tc.verifyTrue(isfinite(o.amp_left) && isfinite(o.rmse_right)); % wrong polarity: the fit fields stand
end

function test_half_gaussian_bounds_fixed_fields(tc)
% every field is always present: NaN fit fields for a side not fitted, k_<side> NaN without k 'noise'
fs = 1000;
x = gauss_wave(600, 300, 20, 30, 100, 5);
keys = {'onset', 'offset', 'shape'};
for sd = {'left', 'right'}
    keys = [keys, strcat({'c_', 's_', 'amp_', 'level_', 'rmse_', 'k_'}, sd{1}), {['s_' sd{1} '_ms']}]; %#ok<AGROW>
end
for prm = {struct(), struct('shape', 'hann'), struct('shape', 'sigmoid')}
    o = half_gaussian_bounds(x, fs, 300, 298, 550, prm{1});
    tc.verifyEqual(sort(fieldnames(o)), sort(keys'));
    tc.verifyTrue(isnan(o.onset) && isnan(o.c_left) && isnan(o.s_left_ms) && isnan(o.rmse_left));
    tc.verifyTrue(isnan(o.k_left) && isnan(o.k_right) && isfinite(o.offset));
end
o = half_gaussian_bounds(x + 0.1 * sin(1 : 600), fs, 300, 150, 550, k='noise');
tc.verifyTrue(isfinite(o.k_left) && isfinite(o.k_right));
end

function test_tangent_line_poly_and_model_curve(tc)
x = gauss_wave(600, 300, 20, 30, 100, 5);
% for a Gaussian the tangent at the inflection meets the level two widths from the centre
tb = tangent_baseline_bound(x, 1000, 300, 150, 550, pol=1, side='right', level=5);
tc.verifyEqual(tb, 360, 'AbsTol', 0.5);
tl = tangent_baseline_bound(x, 1000, 300, 150, 550, pol=1, side='left', level=5);
tc.verifyEqual(tl, 260, 'AbsTol', 0.5);
tc.verifyTrue(isnan(tangent_baseline_bound(x, 1000, 300, 150, 550, pol=1, side='right', level=[])));
% a NaN (side not fitted) or infinite level is no level
tc.verifyTrue(isnan(tangent_baseline_bound(x, 1000, 300, 150, 550, pol=1, side='right', level=NaN)));
tc.verifyTrue(isnan(tangent_baseline_bound(x, 1000, 300, 150, 550, pol=1, side='right', level=Inf)));
% fs is not used
tc.verifyEqual(tangent_baseline_bound(x, [], 300, 150, 550, level=5), tb);
ln = segment_line(x, 500, 600);
tc.verifyEqual(ln, [0 5], 'AbsTol', 1e-5);
tc.verifyEqual(tangent_baseline_bound(x, 1000, 300, 150, 550, pol=1, side='right', line=ln), tb, 'AbsTol', 1e-3);
tc.verifyEqual(segment_line(1 : 10, 3, 4), [0 3.5]);
tc.verifyEqual(segment_line(2 * (1 : 10) + 1, 1, 10), [2 1], 'AbsTol', 1e-12); % value at sample 0
tc.verifyEmpty(segment_line(1 : 10, 5, 4));
hg = half_gaussian_bounds(x, 1000, 300, 150, 550);
cv = model_curve(x, 600, hg=hg, side='right');
tc.verifySize(cv, [1 600]);
tc.verifyEqual(cv(301 : end), x(301 : end), 'AbsTol', 2);
tc.verifyEqual(cv(1 : 300), cv(300) * ones(1, 300)); % flat on the other side
cp = model_curve(x, 600, poly=[300 400 3]);
tc.verifyTrue(all(isnan(cp([1 : 299, 401 : 600]))) && all(isfinite(cp(300 : 400))));
tc.verifyEmpty(model_curve(x, 600, poly=[300 304 3]));
hg.amp_right = NaN;
tc.verifyEmpty(model_curve(x, 600, hg=hg, side='right'));
% the side of a half_gaussian_bounds fit that was not fitted (NaN fit fields), a missing field, no model
hs = half_gaussian_bounds(x, 1000, 300, 298, 550);
tc.verifyEmpty(model_curve(x, 600, hg=hs, side='left'));
tc.verifySize(model_curve(x, 600, hg=hs, side='right'), [1 600]);
tc.verifyEmpty(model_curve(x, 600, hg=rmfield(hs, 'c_right'), side='right'));
tc.verifyEmpty(model_curve(x, 600));
% envelope peak of a biphasic wave: one hump between the lobes
t = 1 : 400; bi = 50 * exp(-0.5 * ((t - 190) / 15).^2) - 45 * exp(-0.5 * ((t - 215) / 15).^2);
c = envelope_poly_peak(abs(bi), 120, 290);
tc.verifyGreaterThan(c, 185); tc.verifyLessThan(c, 222);
tc.verifyTrue(isnan(envelope_poly_peak(abs(bi), 100, 104)));
end

function test_st_level_model(tc)
fs = 500; x = zeros(1, 450);
x(1 : 141) = 2; x(171 : 450) = 2 + 50 + 0.1 * (0 : 279); % ST elevated by 50 + slope
on = 141; j = 171;
v = st_level_model(x, fs, on, j);              % J + 80 ms = 40 samples
tc.verifyEqual(v, 50 + 0.1 * 40, 'AbsTol', 1e-12);
tc.verifyEqual(st_level_model(x', fs, on, j, t_onset=300, at_ms=80, model='line'), v, 'AbsTol', 1e-9);
tc.verifyEqual(st_level_model(x, fs, on, j, t_onset=300, at_ms=80, model='quad', reference='pr_line'), v + 0 * 2, 'AbsTol', 1e-9);
tc.verifyEqual(st_level_model(x, fs, on, j, t_onset=300, p_offset=100, at_ms=80, model='line', reference='pr_line'), v, 'AbsTol', 1e-9);
tc.verifyTrue(isnan(st_level_model(x, fs, [], j)));
tc.verifyTrue(isnan(st_level_model(x, fs, on, NaN)));
tc.verifyTrue(isnan(st_level_model(x, fs, on, 440)));   % reading point past the beat
% a reading point before the beat's first sample gives no reading (a negative index read the beat's end in Python)
tc.verifyTrue(isnan(st_level_model(x, fs, on, j, at_ms=-400)));
tc.verifyTrue(isnan(st_level_model(x, fs, on, 1, at_ms=-2)));    % one sample before the first
tc.verifyEqual(st_level_model(x, fs, on, 41, at_ms=-80), 0, 'AbsTol', 1e-12);   % exactly the first sample
end

function test_ecg_wave_components_nsca(tc)
rng(3); fs = 250; n = 10 * fs; t = 1 : n;
r = 100 : 200 : n - 100;
s_qrs = zeros(1, n); s_t = zeros(1, n);
for rp = r
    s_qrs = s_qrs + exp(-0.5 * ((t - rp) / 3).^2);
    s_t = s_t + 0.3 * exp(-0.5 * ((t - rp - 70) / 12).^2);
end
M = randn(4, 3);
x = M * [s_qrs; s_t; 0.05 * randn(1, n)] + 0.01 * randn(4, n);
win = struct('QRS', [-8 8], 'T', [45 95], 'none', [], 'bad', [3 2]);
o = ecg_wave_components_nsca(x, r, win, keep=2);
% every window name is a field; a skipped wave is []
tc.verifyEqual(fieldnames(o), fieldnames(win));
tc.verifyEmpty(o.none); tc.verifyEmpty(o.bad);
tc.verifySize(o.QRS.y, [1 n]); tc.verifySize(o.QRS.w, [1 4]); tc.verifySize(o.QRS.a, [1 4]);
tc.verifySize(o.T.eig, [1 4]); tc.verifySize(o.T.x, [4 n]);
tc.verifyTrue(issorted(o.T.eig, 'descend'));
tc.verifyGreaterThan(abs(corr(o.QRS.y', s_qrs')), 0.99);
tc.verifyGreaterThan(abs(corr(o.T.y', s_t')), 0.9);
% a keep that is not finite raises
tc.verifyError(@() ecg_wave_components_nsca(x, r, win, keep=NaN), 'ecg_wave_components_nsca:keep');
tc.verifyError(@() ecg_wave_components_nsca(x, r, win, keep=Inf), 'ecg_wave_components_nsca:keep');
o2 = ecg_wave_components_nsca(x, r(1), struct('P', [0 2]));
tc.verifyEqual(fieldnames(o2), {'P'}); tc.verifyEmpty(o2.P);   % too few active samples
o3 = ecg_wave_components_nsca(x, r, struct('QRS', [-8 8]), min_samples=numel(r) * 17 + 1);
tc.verifyEmpty(o3.QRS);
end

function test_ecg_prefilter_diagnostic(tc)
fs = 500; t = (0 : 10 * fs - 1) / fs; rng(1);
s = sin(2 * pi * 5 * t);
x = [s + 2 * sin(2 * pi * 0.05 * t) + 0.3 * sin(2 * pi * 50 * t); s];
[y, info] = ecg_prefilter_diagnostic(x, fs);
tc.verifySize(y, size(x));
tc.verifyEqual(info.mains, 50);
tc.verifyGreaterThan(info.line_db.f50, 10);
tc.verifyLessThan(std(y(1, fs : end - fs) - s(fs : end - fs)), 0.05);
tc.verifyEqual(info.text, ['zero-phase Butterworth high-pass 0.5 Hz (-3 dB, forward-backward order 4); ' ...
    'zero-phase notch 50 Hz (Q 30, 1 harmonic(s))']);
% -3 dB of the forward-backward high-pass at hp_cutoff
f = 0.5; v = sin(2 * pi * f * (0 : 200 * fs - 1) / fs);
yv = ecg_prefilter_diagnostic(v', fs, 'mains', []);
tc.verifySize(yv, [numel(v) 1]);                  % a column is one channel, returned as a column
mid = 50 * fs : 150 * fs;
tc.verifyEqual(std(yv(mid)) / std(v(mid)), 1 / sqrt(2), 'AbsTol', 0.01);
% nothing to do: identity
[y0, i0] = ecg_prefilter_diagnostic(x, fs, 'hp_cutoff', [], 'mains', []);
tc.verifyEqual(y0, x); tc.verifyEqual(i0.text, 'none'); tc.verifyEmpty(i0.mains);
% no line in the spectrum: no notch
[~, i1] = ecg_prefilter_diagnostic(s + 0.01 * randn(size(s)), fs);
tc.verifyEmpty(i1.mains);
tc.verifyError(@() ecg_prefilter_diagnostic(x, fs, bad=1), 'MATLAB:TooManyInputs');
end

function v = ecg_with_mains(n, fs)
% one channel: 1.2 Hz "beats", noise and a 50 Hz line
t = (0 : n - 1) / fs;
rs = RandStream('mt19937ar', 'Seed', 5);
v = 100 * sin(2 * pi * 1.2 * t) + 5 * randn(rs, 1, n) + 80 * sin(2 * pi * 50 * t);
end

function test_ecg_prefilter_diagnostic_row_and_column_agree(tc)
fs = 500; v = ecg_with_mains(3000, fs);
for mains = {[], 50, 'auto'}
    [yr, ir] = ecg_prefilter_diagnostic(v, fs, mains=mains{1});
    [yc, ic] = ecg_prefilter_diagnostic(v', fs, mains=mains{1});
    tc.verifySize(yr, [1 3000]); tc.verifySize(yc, [3000 1]);
    tc.verifyEqual(yc', yr);
    tc.verifyEqual(ic.text, ir.text); tc.verifyEqual(ic.mains, ir.mains);
end
end

function test_ecg_prefilter_diagnostic_mains_reported(tc)
fs = 500; x = ecg_with_mains(3000, fs);
[~, info] = ecg_prefilter_diagnostic(x, fs, mains='auto', harmonics=2);
tc.verifyEqual(info.mains, 50);
tc.verifySubstring(info.text, 'zero-phase notch 50 Hz (Q 30, 2 harmonic(s))');
% harmonics 0: the mains frequency is named, not notched, and the output is the high-pass alone
y_hp = ecg_prefilter_diagnostic(x, fs, mains=[]);
for c = {{50, 'given'}, {'auto', 'detected'}}
    [y, info] = ecg_prefilter_diagnostic(x, fs, mains=c{1}{1}, harmonics=0);
    tc.verifyEmpty(info.mains);
    tc.verifySubstring(info.text, sprintf('mains 50 Hz %s, not notched (harmonics < 1)', c{1}{2}));
    tc.verifyEqual(y, y_hp);
end
% at or above the Nyquist frequency
[~, info] = ecg_prefilter_diagnostic(x, fs, mains=300);
tc.verifyEmpty(info.mains);
tc.verifySubstring(info.text, 'mains 300 Hz given, not notched (at or above the Nyquist frequency 250 Hz)');
% harmonics beyond the Nyquist frequency are not counted: 50 and 100 Hz below 128.65 Hz
[~, info] = ecg_prefilter_diagnostic(ecg_with_mains(3000, 257.3), 257.3, mains=50, harmonics=4);
tc.verifyEqual(info.mains, 50); tc.verifySubstring(info.text, '2 harmonic(s)');
end

function test_ecg_prefilter_diagnostic_short_records(tc)
% the notch padding is at most N - 1 samples: records of 1, 2 and 9 samples are filtered
fs = 500;
for n = [1 2 9]
    v = ecg_with_mains(n, fs);
    inputs = {v};
    if n > 1, inputs{end + 1} = [v; -v]; end %#ok<AGROW>
    for i = 1 : numel(inputs)
        for mains = {50, 'auto'}
            y = ecg_prefilter_diagnostic(inputs{i}, fs, mains=mains{1});
            tc.verifySize(y, size(inputs{i})); tc.verifyTrue(all(isfinite(y(:))));
        end
        [~, info] = ecg_prefilter_diagnostic(inputs{i}, fs, mains=50);
        tc.verifyEqual(info.mains, 50);
    end
end
end

function test_ecg_prefilter_diagnostic_empty_and_errors(tc)
fs = 500;
for sz = {[0 0], [2 0], [1 0], [0 3]}
    [y, info] = ecg_prefilter_diagnostic(zeros(sz{1}), fs);
    tc.verifySize(y, sz{1});
    tc.verifyEmpty(info.mains); tc.verifyEmpty(info.hp_cutoff);
    tc.verifyEqual(info.text, 'empty record (0 samples): not filtered');
end
x = ecg_with_mains(3000, fs);
tc.verifyError(@() ecg_prefilter_diagnostic(x, 0), 'ecg_prefilter_diagnostic:fs');
% hp_order an integer >= 1: not a fraction, logical, NaN, Inf or char
for ho = {0, 2.5, true, NaN, Inf, '2'}
    tc.verifyError(@() ecg_prefilter_diagnostic(x, fs, hp_order=ho{1}), 'ecg_prefilter_diagnostic:hp_order');
end
% an integer-class hp_order: filtered and reported as the double order (Python: a whole float as the int)
[y1, info1] = ecg_prefilter_diagnostic(x, fs, hp_order=int32(2));
[y2, info2] = ecg_prefilter_diagnostic(x, fs, hp_order=2);
tc.verifyEqual(y1, y2);
tc.verifyEqual(info1, info2);
tc.verifyTrue(isa(info1.hp_order, 'double') && info1.hp_order == 2);
tc.verifySubstring(info1.text, 'forward-backward order 4)');
for hc = [0, -0.5, 250, 300]
    tc.verifyError(@() ecg_prefilter_diagnostic(x, fs, hp_cutoff=hc), 'ecg_prefilter_diagnostic:hp_cutoff');
end
for q = [0, -5]
    tc.verifyError(@() ecg_prefilter_diagnostic(x, fs, mains=50, notch_q=q), 'notch_filter_iir:q');
end
end

function test_baseline_knot_lines(tc)
n = 1000; t = 1 : n;
base = 0.01 * t + 3;
x = [base; 2 * base];
[y, b] = baseline_knot_lines(x, [800 200 500 200]);
tc.verifyEqual(b, x, 'AbsTol', 1e-12);            % a straight baseline is removed exactly
tc.verifyEqual(y, zeros(2, n), 'AbsTol', 1e-12);
[yv, bv] = baseline_knot_lines(base', 400);
tc.verifySize(yv, [1 n]); tc.verifyEqual(bv, base(400) * ones(1, n));
[y0, b0] = baseline_knot_lines(base, [-3 2000]);
tc.verifyEqual(y0, base); tc.verifyEqual(b0, zeros(1, n));
[~, bw] = baseline_knot_lines(base, [100 300], window=5);  % level = mean of the 5 samples ending at the knot
tc.verifyEqual(bw(100), mean(base(96 : 100)), 'AbsTol', 1e-12);
% integral non-integer-typed knots are accepted; NaN, Inf or fractional knots are an error
[~, bf] = baseline_knot_lines(base, single([100 300]));
[~, bd] = baseline_knot_lines(base, [100; 300]);
tc.verifyEqual(bf, bd);
tc.verifyError(@() baseline_knot_lines(base, [100 NaN]), 'baseline_knot_lines:knots');
tc.verifyError(@() baseline_knot_lines(base, [100 Inf]), 'baseline_knot_lines:knots');
tc.verifyError(@() baseline_knot_lines(base, [100 300.5]), 'baseline_knot_lines:knots');
ME = [];
try
    baseline_knot_lines(base, 2.5);
catch ME
end
tc.assertNotEmpty(ME);
tc.verifyEqual(ME.message, 'knots must be integer sample indexes (no NaN, no fraction)');
end

function test_masked_lag_correlation(tc)
fs = 250; n = 20 * fs; t = (0 : n - 1) / fs; rng(2);
x = [sin(2 * pi * 5 * t); cos(2 * pi * 5 * t)] + 0.05 * randn(2, n);
mask = false(1, n); mask(1 : 400 : end) = true;
[c, bl] = masked_lag_correlation(x, fs, [50, 25, NaN, 0.5, 10 * n], 'mask', mask);
tc.verifySize(c, [1 5]); tc.verifySize(bl, [1 5]);
tc.verifyGreaterThan(c(1), 0.95); tc.verifyEqual(bl(1), 50, 'AbsTol', 1);   % one period
tc.verifyLessThan(c(2), 0);                                                % half a period, best lag within 8 %
tc.verifyTrue(all(isnan(c(3 : 5))) && all(isnan(bl(3 : 5))));
[c2, bl2] = masked_lag_correlation(x(1, :)', fs, 50, 'band_hz', [], 'tol_pct', 0);
tc.verifyEqual(bl2, 50); tc.verifyGreaterThan(c2, 0.95);
end
