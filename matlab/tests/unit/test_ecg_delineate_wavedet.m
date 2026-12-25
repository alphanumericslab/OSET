function tests = test_ecg_delineate_wavedet
% ecg_delineate_wavedet and the wavedet port of ecg-kit that it calls (package oset_wavedet,
% third_party/wavedet/) with its private helpers, on synthetic records (behavioural tests; the
% Python parity check is not part of the unit tests), and the review fixes of items 25 (nsamp), 26 (one T
% extremum) and 28 (filter_bank names and rates). Skipped when oset_wavedet is not on the path (the
% error raised then is tested in test_optional_deps.m).
tests = functiontests(localfunctions);
end

function setupOnce(tc)
tc.assumeTrue(wavedet_available(), 'the wavedet port (third_party/wavedet, package oset_wavedet) is not on the path');
end

function [x, r, truth] = synthetic(fs, dur, rr, p_wave, t_wave)
% beats with compact-support (Hann) waves: QRS [-30, 30] ms, P [-220, -120] ms, T [200, 400] ms around R;
% r: 1-based R samples
if nargin < 2, dur = 10; end
if nargin < 3, rr = 0.8; end
if nargin < 4, p_wave = true; end
if nargin < 5, t_wave = true; end
n = 0 : fix(dur * fs) - 1;
x = zeros(1, numel(n));
r0 = fix(0.5 * fs) : fix(rr * fs) : numel(n) - fix(0.6 * fs) - 1;
hann = @(c, w, a) (abs((n - c) / w) < 0.5) .* (a * 0.5 * (1 + cos(2 * pi * (n - c) / w)));
for k = r0
    x = x + hann(k, 0.06 * fs, 1000);
    if p_wave, x = x + hann(k - 0.17 * fs, 0.10 * fs, 120); end
    if t_wave, x = x + hann(k + 0.30 * fs, 0.20 * fs, 250); end
end
r = r0 + 1;
truth = struct('Pon', -0.22, 'P', -0.17, 'Poff', -0.12, 'QRSon', -0.03, 'QRSoff', 0.03, ...
    'Ton', 0.20, 'T', 0.30, 'Toff', 0.40);
end

function f = private_fixture()
f = matlab.unittest.fixtures.CurrentFolderFixture(fullfile(fileparts(which('oset_wavedet.ecg_delineate_wavedet')), 'private'));
end

function test_synthetic_beat_bounds(tc)
tol_ms = struct('Pon', 10, 'P', 5, 'Poff', 15, 'QRSon', 10, 'QRSoff', 10, 'Ton', 5, 'T', 5, 'Toff', 12);
for fs = [250 360 500]
    [x, r, truth] = synthetic(fs);
    out = ecg_delineate_wavedet(x, fs, r);
    tc.verifyEqual(out.filter_bank, 'qspfilt5');
    for k = fieldnames(truth).'
        e_ms = 1000 * ((out.(k{1}) - r) / fs - truth.(k{1}));
        tc.verifyTrue(all(isfinite(e_ms)), sprintf('%s at %g Hz', k{1}, fs));
        tc.verifyLessThanOrEqual(max(abs(e_ms)), tol_ms.(k{1}), sprintf('%s at %g Hz', k{1}, fs));
    end
    pl = out.per_lead{1};
    tc.verifyTrue(all(pl.Ttipo == 2) || all(pl.Ttipo == 0)); % upright T
    tc.verifyTrue(all(pl.Ptipo == 1));                       % upright P
    tc.verifyEqual(pl.R, r);
    tc.verifySize(out.QRSon, [1 numel(r)]);
end
end

function test_other_sampling_rates(tc)
cases = {128, 'mat'; 300, 'general'; 1000, 'qspfilt5'; 437.5, 'general'};
for i = 1 : size(cases, 1)
    fs = cases{i, 1};
    [x, r, truth] = synthetic(fs);
    out = ecg_delineate_wavedet(x, fs, r);
    tc.verifyEqual(out.filter_bank, cases{i, 2});
    for k = {'QRSon', 'QRSoff', 'T'}
        e_ms = 1000 * ((out.(k{1}) - r) / fs - truth.(k{1}));
        tc.verifyLessThanOrEqual(max(abs(e_ms)), 20, sprintf('%s at %g Hz', k{1}, fs));
    end
end
end

function test_absent_waves_are_nan(tc)
[x, r] = synthetic(500, 10, 0.8, false, false);
out = ecg_delineate_wavedet(x, 500, r);
for k = {'Pon', 'P', 'Poff', 'Ton', 'T', 'Toff'}
    tc.verifyTrue(all(isnan(out.(k{1}))), k{1});
end
tc.verifyTrue(all(isfinite(out.QRSon)) && all(isfinite(out.QRSoff)));
end

function test_bradycardia_t_window(tc)
% twavef.m:126 replaces an initial RR of 1.6 s by 0.5 s: the T window ends 0.3 s after R and T is missed
fs = 500;
[x, r, truth] = synthetic(fs, 20, 1.6);
fixed = ecg_delineate_wavedet(x, fs, r);
orig = ecg_delineate_wavedet(x, fs, r, struct('fix_rrant_clamp', false));
tc.verifyTrue(all(abs((fixed.T - r) / fs - truth.T) <= 0.005));
tc.verifyTrue(all(abs((orig.T - r) / fs - truth.T) > 0.1));
end

function test_faithful_switches_every_fix_off(tc)
[x, r] = synthetic(500);
p0 = ecg_delineate_wavedet(x, 500, r).params;
p = ecg_delineate_wavedet(x, 500, r, struct('faithful', true)).params;
flags = fieldnames(p0).';
flags = flags(startsWith(flags, 'fix_') | ismember(flags, {'pad_edges', 'multilead_order_rules'}));
tc.verifyEqual(numel(flags), 20);
for k = flags
    tc.verifyTrue(p0.(k{1}), k{1});
    tc.verifyFalse(p.(k{1}), k{1});
end
% an explicit flag overrides faithful
p2 = ecg_delineate_wavedet(x, 500, r, struct('faithful', true, 'fix_tscale', true)).params;
tc.verifyTrue(p2.fix_tscale);
end

function test_flat_lead_gives_nan(tc)
[x, r] = synthetic(500);
data = [x; zeros(size(x))];
out = ecg_delineate_wavedet(data, 500, r);
tc.verifyTrue(all(isnan(out.per_lead{2}.QRSon)));
old = ecg_delineate_wavedet(data, 500, r, struct('fix_flat_beat', false));
tc.verifyEqual(old.per_lead{2}.QRSon, r - 2); % the original's QRSon = R - 2 on a flat lead
end

function test_edge_beats(tc)
first_r = 40; % samples: the first R 80 ms after the start
[x, r] = synthetic(500);
x = x(r(1) - first_r : end);
r = r - (r(1) - first_r) + 1;
fixed = ecg_delineate_wavedet(x, 500, r);
faithful = ecg_delineate_wavedet(x, 500, r, struct('faithful', true));
tc.verifyTrue(isfinite(fixed.QRSon(1)) && isfinite(fixed.T(1)));
tc.verifyTrue(isnan(faithful.QRSon(1)) && isnan(faithful.T(1))); % wavedet_3D.m:1455 skips it
tc.verifyTrue(isnan(fixed.P(1))); % its P wave is not in the record
tc.verifyEqual(fixed.QRSon(2), faithful.QRSon(2));
end

function test_output_format_and_order(tc)
[x, r] = synthetic(500);
data = [x; 0.8 * x; 1.2 * x; -x];
out = ecg_delineate_wavedet(data, 500, r, [], leads=[1 2 3]);
tc.verifyEqual(out.multilead_mode, 'SLR');
tc.verifyEmpty(out.per_lead{4});
tc.verifySize(out.per_lead, [1 4]);
keys = {'Pon', 'P', 'Poff', 'QRSon', 'R', 'QRSoff', 'Ton', 'T', 'Toff'};
seq = zeros(numel(keys), numel(r));
for k = 1 : numel(keys)
    tc.verifySize(out.(keys{k}), [1 numel(r)]);
    seq(k, :) = out.(keys{k});
end
tc.verifyTrue(all(all(diff(seq, 1, 1) > 0)));
tc.verifyEqual(out.R, r);
tc.verifyTrue(out.per_lead{1}.ok);
tc.verifyEmpty(out.per_lead{1}.error);
one = ecg_delineate_wavedet(x, 500, r);
tc.verifyEqual(one.multilead_mode, 'lead 1');
tc.verifyNumElements(one.per_lead, 1);
% column inputs give the same row outputs
col = ecg_delineate_wavedet(x.', 500, r.');
tc.verifyEqual(col.QRSon, one.QRSon);
tc.verifySize(col.T, [1 numel(r)]);
% slr_leads restricts the multilead leads (1-based); too few: the first of them is used
sl = ecg_delineate_wavedet(data, 500, r, struct('slr_leads', [2 4]));
tc.verifyEqual(sl.multilead_mode, 'lead 2');
tc.verifyEqual(sl.QRSon, sl.per_lead{2}.QRSon);
end

function test_input_validation(tc)
[x, r] = synthetic(500);
tc.verifyError(@() ecg_delineate_wavedet(x, 500), ?MException);
tc.verifyError(@() ecg_delineate_wavedet(x, 500, fliplr(r)), 'ecg_delineate_wavedet:rpeaks');
tc.verifyError(@() ecg_delineate_wavedet(x, 500, [r, numel(x) + 1]), 'ecg_delineate_wavedet:rpeaks');
tc.verifyError(@() ecg_delineate_wavedet(x, 500, [0, r]), 'ecg_delineate_wavedet:rpeaks');
tc.verifyError(@() ecg_delineate_wavedet(x, 500, r + 0.5), 'ecg_delineate_wavedet:rpeaks');
tc.verifyError(@() ecg_delineate_wavedet(x, 0, r), 'ecg_delineate_wavedet:fs');
tc.verifyError(@() ecg_delineate_wavedet([x(1 : end - 1), NaN], 500, r), 'ecg_delineate_wavedet:data');
tc.verifyError(@() ecg_delineate_wavedet(x, 500, r, struct('no_such_param', 1)), 'ecg_delineate_wavedet:params');
tc.verifyError(@() ecg_delineate_wavedet(x, 500, r, [], leads=2), 'ecg_delineate_wavedet:leads');
tc.verifyError(@() ecg_delineate_wavedet(x, 300, r, struct('filter_bank', 'mat')), 'ecg_delineate_wavedet:filter_bank');
out = ecg_delineate_wavedet(x, 500, []);
tc.verifyEmpty(out.QRSon);
out = ecg_delineate_wavedet([x; x; x], 500, []);
tc.verifyEqual(out.multilead_mode, 'SLR');
tc.verifyEmpty(out.T);
% a record too short for the WT: the beat is not delineated
out = ecg_delineate_wavedet(x(1 : 30), 500, 15);
tc.verifyTrue(isnan(out.QRSon) && isnan(out.T));
end

function test_multi_excerpt_matches_single(tc)
% a short excerpt length (several WT excerpts) gives the same marks as one excerpt on a regular record,
% except the T end of the beat overlapped by the next excerpt (wavedet_3D.m:1647-1672 drops it; the Python
% reference gives the same 3 NaN)
[x, r] = synthetic(250, 30);
one = ecg_delineate_wavedet(x, 250, r);
many = ecg_delineate_wavedet(x, 250, r, struct('nsamp', 2500));
for k = {'Pon', 'P', 'Poff', 'QRSon', 'R', 'QRSoff', 'Ton', 'T'}
    tc.verifyEqual(many.(k{1}), one.(k{1}), k{1});
end
d = find(many.Toff ~= one.Toff | isnan(many.Toff) ~= isnan(one.Toff));
tc.verifyEqual(d, [11 20 30]);
tc.verifyTrue(all(isnan(many.Toff(d))));
end

function test_helpers(tc)
tc.applyFixture(private_fixture());
tc.verifyEqual(wavedet_zerocros([3; 1; -2]), 2);
tc.verifyEqual(wavedet_zerocros([3; -1]), 2);
tc.verifyEmpty(wavedet_zerocros([1; 2]));
sig = [0; 0.5; 2; 6; 10];
tc.verifyEqual(wavedet_searchon(100, sig, 4), 98);
tc.verifyEqual(wavedet_searchoff(100, flipud(sig), 4), 102);
tc.verifyEmpty(wavedet_searchon([], sig, 4));
tc.verifyEqual(wavedet_modmax([0; 2; 1; -3; 0], 0, 0), [2; 4]);
tc.verifyEqual(wavedet_modmax([0; 2; 1; -3; 0], 0, -1), 4);
tc.verifyEmpty(wavedet_seg(ones(5, 1), 4, 3));
tc.verifyError(@() wavedet_seg(ones(5, 1), 0, 3), 'wavedet:matlab');
tc.verifyEqual(wavedet_picpost([0; 1; 3; 2; 1], 10), 12);
tc.verifyEqual(wavedet_picant([1; 2; 3; 1; 0], 10), 8);
end

function test_filters(tc)
tc.applyFixture(private_fixture());
% qspfilt5.m at 250 Hz: Q1 = G(w) = 2[1 -1], Q2 = H(w)G(2w) with h = [1 3 3 1]/8
q = wavedet_filters(250);
tc.verifyEqual(q{1}, [2 -2]);
tc.verifyEqual(q{2}, [0.25 0.75 0.5 -0.5 -0.75 -0.25], 'AbsTol', 1e-15);
tc.verifyEqual(cellfun(@numel, q), [2 6 14 30 62]);
for k = 1 : 5 % differentiators: zero DC gain, antisymmetric
    tc.verifyLessThan(abs(sum(q{k})), 1e-12);
    tc.verifyEqual(q{k}, -fliplr(q{k}), 'AbsTol', 1e-12);
end
sizes = {500, [5 13 29 61 125]; 360, [5 11 21 45 91]; 1000, [11 27 59 123 251]; 200, [2 5 11 25 50]};
for i = 1 : size(sizes, 1)
    fs = sizes{i, 1};
    qt = wavedet_filters(fs);
    qd = wavedet_filters(fs, false, true); % recomputed by the qspfilt5 port
    tc.verifyEqual(cellfun(@numel, qt), sizes{i, 2});
    for k = 1 : 5
        tc.verifyLessThan(max(abs(qd{k} - qt{k})) / max(abs(qt{k})), 1e-5, sprintf('%g Hz q%d', fs, k));
    end
end
% interp keeps the original samples: the even taps of q2 at 500 Hz are those of q2 at 250 Hz
q500 = wavedet_filters(500);
tc.verifyEqual(q500{2}(2 : 2 : end), q{2}, 'AbsTol', 1e-12);
% the WT of a ramp of slope 1 at scale 1 (q1 = 2[1 -1]) is 2 after the transient
w = wavedet_wavt5((0 : 399).', q);
tc.verifyEqual(w(101 : end, 1), 2 * ones(300, 1), 'AbsTol', 1e-12);
% general bank at a non-integer rate: antisymmetric odd-length differentiators
g = wavedet_filters(437.5);
tc.verifyTrue(all(mod(cellfun(@numel, g), 2) == 1));
tc.verifyLessThan(abs(sum(g{4})), 1e-9);
end

function test_qs_wt_cached_bank_delay(tc)
tc.applyFixture(private_fixture());
% the cached ecg-kit banks (qs_wt.m) come out one sample early; fix_qs_wt_delay re-centres them
x = zeros(2000, 1); x(1001) = 1; % unit impulse at 1-based sample 1001
filt = wavedet_qs_mat_filters(128);
tc.verifyNumElements(filt, 5);
centre = @(w) local_centre(w(:, 4), 981 : 1020, 60);
tc.verifyEqual(centre(wavedet_qs_wt(x, filt)), 1000);
tc.verifyEqual(centre(wavedet_qs_wt(x, filt, true)), 1001);
end

function c = local_centre(h, cands, tail)
cost = zeros(size(cands));
for i = 1 : numel(cands)
    cc = cands(i);
    cost(i) = sum((h(cc + 1 : cc + tail - 1) + h(cc - 1 : -1 : cc - tail + 1)).^2) + h(cc)^2;
end
[~, j] = min(cost);
c = cands(j);
end

function m = slr_marks(nb, nl, qrson, qrsoff, ton)
m = nan(nb, 10, nl);
rr = ((0 : nb - 1) * 400 + 1000).';
m(:, 5, :) = repmat(rr, 1, 1, nl);
m(:, 4, :) = m(:, 5, :) + reshape(qrson, 1, 1, []);
m(:, 6, :) = m(:, 5, :) + reshape(qrsoff, 1, 1, []);
if nargin > 4
    m(:, 7, :) = m(:, 5, :) + reshape(ton, 1, 1, []);
    m(:, 8, :) = m(:, 7, :) + 60;
end
end

function test_slr_rules(tc)
tc.applyFixture(private_fixture());
[x, r] = synthetic(500);
p = ecg_delineate_wavedet(x, 500, r).params;
% one lead 30 samples early: at 500 Hz delta(QRSon) = 12 ms = 6 samples; ends within 10 ms = 5 samples
m = slr_marks(3, 6, [-50 -20 -19 -18 -17 -16], [20 21 22 23 24 60]);
[out, kept] = wavedet_slr(m, 500, p);
tc.verifyTrue(all(kept));
tc.verifyEqual(out(:, 4) - out(:, 5), -20 * ones(3, 1));
tc.verifyEqual(out(:, 6) - out(:, 5), 24 * ones(3, 1));
% a mark found in k leads or fewer is not confirmed
m2 = slr_marks(1, 6, [-20 -19 NaN NaN NaN NaN], 20 * ones(1, 6));
o2 = wavedet_slr(m2, 500, p);
tc.verifyTrue(isnan(o2(1, 4)));
% T onset: fix_slr_ton (SLR.m:151 never computes it)
m3 = slr_marks(2, 4, -20 * ones(1, 4), 20 * ones(1, 4), [100 101 102 103]);
fixed = wavedet_slr(m3, 500, p);
p.fix_slr_ton = false;
orig = wavedet_slr(m3, 500, p);
tc.verifyEqual(fixed(:, 7) - fixed(:, 5), 100 * ones(2, 1));
tc.verifyTrue(all(isnan(orig(:, 7))));
% a beat 100 ms after the previous one (< 275 ms) is dropped
m4 = slr_marks(3, 4, -20 * ones(1, 4), 20 * ones(1, 4));
m4(3, :, :) = m4(2, :, :) + 50;
[o4, k4] = wavedet_slr(m4, 500, p);
tc.verifyEqual(k4.', [true true false]);
tc.verifyTrue(all(isnan(o4(3, :))));
end

function test_nsamp_below_overlap(tc)
% an nsamp shorter than the excerpt overlap is an error naming the minimum (the Python reference's message)
fs = 360;                                   % Hz
n = 4000; r = [1001 2001 3001]; amp_uV = 1000; % samples, 1-based samples, uV
x = zeros(1, n);
x(r) = amp_uV;
tc.verifyError(@() ecg_delineate_wavedet(x, fs, r, struct('nsamp', 367)), 'ecg_delineate_wavedet:nsamp');
try
    ecg_delineate_wavedet(x, fs, r, struct('nsamp', 591.5));
catch ME
    tc.verifyEqual(ME.message, ['nsamp = 591.5 samples is shorter than the excerpt overlap: at least 856 ' ...
        'samples at 360 Hz (begoverlap + endoverlap)']);
end
% the minimum itself passes the check (the lead then raises the original's overlap error at this record, which
% skips it, as in the Python reference); a longer excerpt delineates; with no beats nothing is checked
out = ecg_delineate_wavedet(x, fs, r, struct('nsamp', 856));
tc.verifyEqual(out.multilead_mode, 'none');
tc.verifyEqual(out.per_lead{1}.error, 'Index in position 1 is invalid.');
out = ecg_delineate_wavedet(x, fs, r, struct('nsamp', 2000));
tc.verifyEqual(out.multilead_mode, 'lead 1');
tc.verifyEqual(out.QRSon, [996 1996 2996]);
tc.verifyEmpty(ecg_delineate_wavedet(x, fs, [], struct('nsamp', 367)).QRSon);
end

function test_filter_bank_names_and_rates(tc)
[x, r] = synthetic(500);
tc.verifyError(@() ecg_delineate_wavedet(x, 500, r, struct('filter_bank', 'spline')), ...
    'ecg_delineate_wavedet:filter_bank');
msg = @(f) local_message(f);
tc.verifyEqual(msg(@() ecg_delineate_wavedet(x, 500, r, struct('filter_bank', 'spline'))), ...
    'unknown filter_bank ''spline'' (one of auto, qspfilt5, mat, general)');
tc.verifyEqual(msg(@() ecg_delineate_wavedet(x, 300, r, struct('filter_bank', 'qspfilt5'))), ...
    'filter_bank ''qspfilt5'' supports fs = 200/250/360/500/1000 Hz only, not 300 Hz');
tc.verifyEqual(msg(@() ecg_delineate_wavedet(x, 250.5, r, struct('filter_bank', 'qspfilt5'))), ...
    'filter_bank ''qspfilt5'' supports fs = 200/250/360/500/1000 Hz only, not 250.5 Hz');
tc.verifyEqual(msg(@() ecg_delineate_wavedet(x, 300, r, struct('filter_bank', 'mat'))), ...
    'no cached ecg-kit filter bank for fs = 300 Hz');
% 'auto' unchanged; a named bank at a rate it supports is used as given
tc.verifyEqual(ecg_delineate_wavedet(x, 300, r).filter_bank, 'general');
tc.verifyEqual(ecg_delineate_wavedet(x, 500, r).filter_bank, 'qspfilt5');
tc.verifyEqual(ecg_delineate_wavedet(x, 500, r, struct('filter_bank', 'general')).filter_bank, 'general');
end

function m = local_message(f)
m = '';
try
    f();
catch ME
    m = ME.message;
end
end

function test_t_wave_with_one_extremum(tc)
% twavef.m:252 with only one T extremum: the branch of the existing extremum (an explicit isempty test, not
% MATLAB's empty-comparison semantics). The local function classify of wavedet_twavef is copied into a
% temporary function file so that it can be called directly.
tc.applyFixture(private_fixture());
tmp = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
tc.applyFixture(matlab.unittest.fixtures.PathFixture(tmp.Folder));
src = fileread(fullfile(fileparts(which('oset_wavedet.ecg_delineate_wavedet')), 'private', 'wavedet_twavef.m'));
k = strfind(src, 'function [T, Tprima, picon, picoff, tipoT] = classify(');
tc.assertNumElements(k, 1);
fid = fopen(fullfile(tmp.Folder, 'twavef_classify_probe.m'), 'w');
fprintf(fid, '%s\n', 'function varargout = twavef_classify_probe(varargin)', ...
    '[varargout{1 : nargout}] = classify(varargin{:});', 'end', '');
fwrite(fid, src(k : end));
fclose(fid);
[x, r] = synthetic(500);
p = ecg_delineate_wavedet(x, 500, r).params;
n = 120; t = (0 : n - 1).';                 % samples
n_scales = 5; scale = 4;                    % count; the WT scale of the T search
beg = 11; fin = 91; at = 51; sd = 6;        % 1-based samples: the T window, the extremum, its width
w = zeros(n, n_scales);
w(:, scale) = exp(-0.5 * ((t + 1 - at) / sd).^2);
fs = 250;                                   % Hz
% only a positive extremum: the positive branch, upwards only (2); the WT rises monotonically to the maximum,
% so there is no peak before it and no T (the Python reference gives the same: T, T', picon, picoff all [])
[T, Tp, picon, picoff, tipo] = twavef_classify_probe(w, beg, fin, at, [], 1, [], scale, scale, scale, fs, p, false);
tc.verifyEqual(tipo, 2);
tc.verifyTrue(isempty(T) && isempty(Tp) && isempty(picon) && isempty(picoff));
% only a negative extremum: the negative branch, downwards only (3); MATLAB's literal semantics ([] >= x is
% false) would also take the negative branch here, but take it for a missing minimum as well
[T, Tp, picon, picoff, tipo] = twavef_classify_probe(-w, beg, fin, [], at, [], 1, scale, scale, scale, fs, p, false);
tc.verifyEqual(tipo, 3);
tc.verifyTrue(isempty(T) && isempty(Tp) && isempty(picon) && isempty(picoff));
end
