function tests = test_signal_align_xcorr
% Unit tests of signal_align_xcorr (mirroring python/tests/unit/test_signal_align_xcorr.py): known delays of both
% signs between signals of different lengths, gains and offsets, the aligned outputs, the minimum overlap, the fill
% value, equal correlations, orientation and input validation.
tests = functiontests(localfunctions);
end

function z = chirp_signal(n)
% Aperiodic test signal: a sinusoid of increasing frequency on a slow trend
k = 0 : n - 1;
z = sin(k.^1.5 / 300) + 0.3 * sin(k / 170);
end

function test_known_delay(tc)
z = chirp_signal(3000);
for delay = [-25 0 1 40]
    x = z(501 : 2500);
    y = 5 + 2 * z(501 - delay : 2300 - delay); % another gain, offset and length
    [xa, ya, lag, corr] = signal_align_xcorr(x, y, 60);
    tc.verifyEqual(lag, delay); tc.verifyEqual(corr, 1, 'AbsTol', 1e-12);
    tc.verifySize(xa, size(ya)); tc.verifyTrue(isrow(xa));
    both = isfinite(xa) & isfinite(ya);
    tc.verifyEqual(ya(both), 5 + 2 * xa(both), 'RelTol', 1e-12);
    % the padding: at the beginning of the signal that starts later, at the end of the shorter one
    tc.verifyEqual(nnz(isnan(xa(1 : max(delay, 0)))), max(delay, 0));
    tc.verifyEqual(nnz(isnan(ya(1 : max(-delay, 0)))), max(-delay, 0));
    tc.verifyEqual(xa(~isnan(xa)), x); tc.verifyEqual(ya(~isnan(ya)), y);
    tc.verifyEqual(numel(xa), max(numel(x) + max(delay, 0), numel(y) + max(-delay, 0)));
end
end

function test_noise_and_polarity(tc)
rs = RandStream('mt19937ar', 'Seed', 8);
z = chirp_signal(4000);
x = z(101 : 3900) + 0.3 * randn(rs, 1, 3800);
y = z(131 : 3930) + 0.3 * randn(rs, 1, 3800);
[~, ~, lag, corr] = signal_align_xcorr(x, y, 100);
tc.verifyEqual(lag, -30); tc.verifyTrue(corr > 0.7 && corr < 0.95);
% the correlation is signed: an inverted copy is aligned after a sign change
[~, ~, ~, corr_inv] = signal_align_xcorr(x, -y, 100);
tc.verifyLessThan(corr_inv, corr);
[~, ~, lag_both, corr_both] = signal_align_xcorr(-x, -y, 100);
tc.verifyEqual(lag_both, -30); tc.verifyEqual(corr_both, corr, 'AbsTol', 1e-12);
end

function test_min_overlap_and_fill_value(tc)
z = chirp_signal(400);
x = z(1 : 200); y = z(151 : 350); % 50 common samples: x(n + 150) = y(n)
[xa, ya, lag, corr] = signal_align_xcorr(x, y, 180, 20, 0);
tc.verifyEqual(lag, -150); tc.verifyEqual(corr, 1, 'AbsTol', 1e-9);
tc.verifyEqual(numel(xa), 350); tc.verifyTrue(all(xa(201 : end) == 0) && all(ya(1 : 150) == 0));
% by default half of the shorter signal must overlap: the lag -150 is not searched
[~, ~, lag] = signal_align_xcorr(x, y, 180);
tc.verifyLessThanOrEqual(abs(lag), 100);
% max_lag = 0: no shift, the shorter signal is padded at its end
[xa, ya, lag] = signal_align_xcorr(z(1 : 100), z(1 : 60), 0);
tc.verifyEqual(lag, 0); tc.verifyEqual(numel(xa), 100);
tc.verifyTrue(all(isnan(ya(61 : end)))); tc.verifyEqual(ya(1 : 60), z(1 : 60));
end

function test_equal_correlations_and_orientation(tc)
x = sin(2 * pi * (0 : 199) / 20); % periodic: the lags -20, 0 and 20 fit equally
[~, ~, lag] = signal_align_xcorr(x, x, 25, 150);
tc.verifyTrue(ismember(lag, [-20 0 20]));
z = chirp_signal(500);
[a1, a2, a3] = signal_align_xcorr(z(1 : 400), z(31 : 480), 50);
[b1, b2, b3] = signal_align_xcorr(z(1 : 400)', z(31 : 480), 50);
tc.verifyEqual(a3, -30); tc.verifyEqual(b3, -30);
tc.verifyTrue(isequaln(a1, b1) && isequaln(a2, b2));
end

function test_bad_input(tc)
z = chirp_signal(100);
tc.verifyError(@() signal_align_xcorr(z, [], 5), 'signal_align_xcorr:input');
tc.verifyError(@() signal_align_xcorr([], z, 5), 'signal_align_xcorr:input');
tc.verifyError(@() signal_align_xcorr([z NaN], z, 5), 'signal_align_xcorr:input');
tc.verifyError(@() signal_align_xcorr(z, z, -1), 'signal_align_xcorr:max_lag');
tc.verifyError(@() signal_align_xcorr(z, z, 2.5), 'signal_align_xcorr:max_lag');
tc.verifyError(@() signal_align_xcorr(z, z, 5, 1), 'signal_align_xcorr:min_overlap');
tc.verifyError(@() signal_align_xcorr(z, z, 5, 3.5), 'signal_align_xcorr:min_overlap');
tc.verifyError(@() signal_align_xcorr(z, z, 5, 200), 'signal_align_xcorr:overlap'); % no lag has 200 overlapping samples
tc.verifyError(@() signal_align_xcorr(z, ones(1, 100), 5), 'signal_align_xcorr:overlap'); % a constant signal
end
