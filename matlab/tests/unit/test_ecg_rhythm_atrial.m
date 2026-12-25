function tests = test_ecg_rhythm_atrial
% QRS-T cancellation, atrial peak detection, atrial activity spectrum and atrial event selection (ecg/rhythm)
tests = functiontests(localfunctions);
end

function [x, rpk, ppk, fs] = synthetic_ecg(fs, nch, dur, with_p)
% beats of fixed shape (QRS, T and optionally P), small noise, 0-based-free 1-based R peaks
rng(3);
n = round(dur*fs); t = (0 : n - 1)/fs;
rr = 0.8; tr = 0.6 : rr : dur - 0.6;
g = @(c, w, a) a*exp(-0.5*((t - c)/w).^2);
x = zeros(nch, n);
for c = 1 : nch
    for k = 1 : numel(tr)
        x(c, :) = x(c, :) + g(tr(k), 0.01, 1000*c) + g(tr(k) + 0.28, 0.045, 250) - g(tr(k) + 0.02, 0.008, 150);
        if with_p
            x(c, :) = x(c, :) + g(tr(k) - 0.16, 0.022, 120);
        end
    end
end
x = x + 2*randn(nch, n);
rpk = round(tr*fs) + 1;
ppk = round((tr - 0.16)*fs) + 1;
end

function test_qrst_cancel_template_removes_the_beats(tc)
[x, rpk, ppk, fs] = synthetic_ecg(500, 2, 8, true);
[res, mask, win] = qrst_cancel_template(x, fs, rpk);
tc.verifySize(res, size(x)); tc.verifyClass(mask, 'logical'); tc.verifySize(mask, [1 size(x, 2)]);
tc.verifySize(win, [numel(rpk) 2]);
tc.verifyTrue(all(mask(rpk(2 : end - 1))));                 % the QRS complexes are masked
tc.verifyFalse(any(mask(ppk)));                              % the P waves are not
% identical beats: the R and T waves are cancelled, the P waves survive
tc.verifyLessThan(max(abs(res(:, rpk)), [], 'all'), 0.05*max(abs(x(:, rpk)), [], 'all'));
tt = rpk(1 : end - 1) + round(0.28*fs);
tc.verifyLessThan(max(abs(res(:, tt)), [], 'all'), 0.2*min(abs(x(1, tt))));
tc.verifyGreaterThan(min(res(1, ppk(2 : end - 1))), 60);
tc.verifyTrue(all(win(:, 1) >= 1 & win(:, 2) <= size(x, 2)));
% the windows of interior beats start before their QRS and end before the next beat's
tc.verifyTrue(all(win(2 : end - 1, 1) < rpk(2 : end - 1)'));
tc.verifyTrue(all(win(1 : end - 1, 2) < rpk(2 : end)'));
end

function test_qrst_cancel_template_edge_cases(tc)
[x, rpk, ~, fs] = synthetic_ecg(250.5, 1, 6, true);
% a vector in column orientation gives row outputs, as the row input
[r1, m1] = qrst_cancel_template(x(:), fs, rpk(:));
[r2, m2] = qrst_cancel_template(x, fs, rpk);
tc.verifyEqual(r1, r2); tc.verifyEqual(m1, m2); tc.verifySize(r1, [1 numel(x)]);
% no beats: the signal unchanged, empty mask and windows
[r0, m0, w0] = qrst_cancel_template(x, fs, []);
tc.verifyEqual(r0, x); tc.verifyFalse(any(m0)); tc.verifySize(w0, [0 2]);
% delineation given with NaN gaps, two clusters, no T lag search
on = rpk - round(0.045*fs); on(2) = NaN;
[r3, m3, w3] = qrst_cancel_template(x, fs, rpk, 'labels', mod(1 : numel(rpk), 2), 'qrs_onsets', on, ...
    't_lag_ms', 0);
tc.verifyTrue(all(isfinite(r3))); tc.verifyTrue(any(m3)); tc.verifySize(w3, [numel(rpk) 2]);
end

function test_atrial_peak_detect_finds_the_p_waves(tc)
[x, rpk, ppk, fs] = synthetic_ecg(500, 2, 8, true);
[res, mask] = qrst_cancel_template(x, fs, rpk);
[pk, info] = atrial_peak_detect(res, fs, 'mask', mask, 'ref_peaks', ppk);
tc.verifyEqual(size(pk, 1), 1);
inner = ppk(ppk > 0.2*fs & ppk < size(x, 2) - 0.2*fs);
for p = inner
    tc.verifyLessThan(min(abs(pk - p)), 0.02*fs);
end
tc.verifyTrue(all(info.onset <= pk & pk <= info.offset));
tc.verifySize(info.filtered, size(res)); tc.verifySize(info.envelope, [1 size(res, 2)]);
tc.verifyTrue(all(isnan(info.corr)));                       % no template
tc.verifyGreaterThan(info.threshold, 0);
% with a P template (1-based points), correlations are high
hw = round(0.06*fs);
tpl = mean(cat(3, x(:, inner(1) - hw : inner(1) + hw), x(:, inner(2) - hw : inner(2) + hw)), 3);
tp = [hw + 1 - round(0.04*fs), hw + 1, hw + 1 + round(0.04*fs)];
[pk2, info2] = atrial_peak_detect(res, fs, 'mask', mask, 'p_template', tpl, 'template_points', tp);
tc.verifyEqual(pk2, pk);
tc.verifyGreaterThan(min(info2.corr), 0.7);
end

function test_atrial_peak_detect_edge_cases(tc)
fs = 360; n = 3*fs;
% almost everything masked: no peaks, NaN levels, the envelope still returned
mask = true(1, n); mask(1 : 20) = false;
[pk, info] = atrial_peak_detect(randn(2, n), fs, 'mask', mask);
tc.verifyEmpty(pk); tc.verifyTrue(isnan(info.threshold) && isnan(info.noise) && isnan(info.reference));
tc.verifySize(info.envelope, [1 n]);
% a single bump in a column vector, below and above the absolute threshold
t = (0 : n - 1)'/fs;
v = 100*exp(-0.5*((t - 1.5)/0.02).^2);
pk1 = atrial_peak_detect(v, fs);
tc.verifyEqual(numel(pk1), 1); tc.verifyLessThan(abs(pk1 - round(1.5*fs) - 1), 3);
tc.verifyEmpty(atrial_peak_detect(v/100, fs));
end

function test_atrial_activity_spectrum(tc)
fs = 250.5; n = round(8*fs); t = (0 : n - 1)/fs;
rng(1);
flutter = sin(2*pi*5*t) + 0.4*sin(2*pi*10*t);
noise = filter(1, [1 -0.5], randn(1, n));
[df, oi, rel] = atrial_activity_spectrum([flutter; noise; zeros(1, n)], fs);
tc.verifySize(df, [1 3]);
tc.verifyEqual(df(1), 5, 'AbsTol', 0.05);
tc.verifyGreaterThan(oi(1), 0.9); tc.verifyLessThan(oi(2), 0.5);
tc.verifyTrue(isnan(df(3)) && isnan(oi(3)));               % empty channel
tc.verifyTrue(all(isnan(rel)));                             % no original
% relative power against the original, masked samples interpolated
mask = false(1, n); mask(500 : 520) = true;
[df2, ~, rel2] = atrial_activity_spectrum(flutter(:), fs, 'mask', mask, 'original', 2*flutter);
tc.verifyEqual(df2, df(1), 'AbsTol', 0.05);
tc.verifyEqual(rel2, 0.25, 'RelTol', 0.02);
end

function test_atrial_event_select(tc)
fs = 250; n = 3000;
q = [200 450 700 NaN 1200 1450 1700] + 1;
qo = [225 NaN 725 NaN 1225 1475 1725] + 1;
to = [300 530 NaN NaN 1300 1550 1800] + 1;
on = [150 160.5 300.5 400 520 650 900 1150 1400 1500 1650 2900 2950 1199.5] + 1;
cc = [0.9 0.5 0.85 0.95 0.4 NaN 0.82 0.7 0.99 0.6 0.81 0.9 0.3 0.95];
bo = zeros(1, numel(on)); bo(9) = 6;                       % candidate 9 is the P wave of beat 6
[keep, reason, bp] = atrial_event_select(on, cc, bo, q, qo, to, fs, n);
tc.verifySize(keep, [1 numel(on)]); tc.verifyClass(reason, 'cell');
tc.verifyEqual(bp, [2 4 6 NaN 8 9 11]);                      % NaN: beat 4 is not delineated
tc.verifyTrue(all(strcmp(reason(bp(~isnan(bp))), 'beat')));
tc.verifyEqual(reason{5}, 'residue'); tc.verifyFalse(keep(5));
tc.verifyEqual(reason{1}, 'morphology');
% with a QRS-T mask and a rhythm: hidden and incomplete events
hid = false(1, n); hid(481 : 560) = true; hid(1191 : 1260) = true;
rh = false(1, numel(on)); rh([5 10 13]) = true;
[keep2, reason2] = atrial_event_select(on, cc, bo, q, qo, to, fs, n, 'hidden', hid, 'on_rhythm', rh, ...
    'hidden_corr_min', 0.9, 'edge_ms', 40);
tc.verifyEqual(reason2{5}, 'rhythm'); tc.verifyEqual(reason2{13}, 'incomplete'); tc.verifyFalse(keep2(13));
% no candidates, no beats
[k0, r0, b0] = atrial_event_select([], [], [], [], [], [], fs, n);
tc.verifyEmpty(k0); tc.verifyEmpty(r0); tc.verifyEmpty(b0);
end

function test_atrial_event_select_hidden_corr_min_only_inside_hidden(tc)
% hidden_corr_min keeps a candidate only when its onset lies inside hidden; outside, corr_min applies
fs = 500; n = 3000;
hid = false(1, n); hid(1401 : 1600) = true;
[keep, reason] = atrial_event_select([501 1501], [0.6 0.6], [0 0], 2901, 2951, NaN, fs, n, ...
    hidden=hid, corr_min=0.8, hidden_corr_min=0.5, drop_incomplete=false);
tc.verifyEqual(keep, [false true]); tc.verifyEqual(reason, {'residue', 'morphology'});
% without hidden no candidate is inside it: hidden_corr_min keeps none
[keep, reason] = atrial_event_select([501 1501], [0.6 0.6], [0 0], 2901, 2951, NaN, fs, n, ...
    corr_min=0.8, hidden_corr_min=0.5, drop_incomplete=false);
tc.verifyEqual(keep, [false false]); tc.verifyEqual(reason, {'residue', 'residue'});
end

function test_atrial_peaks_none_found_after_the_noise_level(tc)
% a flat residual passes the unmasked-length check (a finite threshold) and keeps no peak: an empty double
% amplitude
n = 2000; fs = 500.0;                         % samples, Hz
ws = warning('off', 'all'); c = onCleanup(@() warning(ws));
[peaks, info] = atrial_peak_detect(zeros(2, n), fs);
tc.verifyTrue(isfinite(info.threshold)); tc.verifyEmpty(peaks);
tc.verifyClass(info.amplitude, 'double'); tc.verifySize(info.amplitude, [1 0]);
end
