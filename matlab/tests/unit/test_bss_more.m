function tests = test_bss_more
% Spectral/periodic component analysis variants, EASI and MICA
tests = functiontests(localfunctions);
end

function setupOnce(tc)
rng(0);
N = 2000; t = 0 : N-1;
tone = sin(2*pi*0.05*t);
S = [tone; randn(2, N)];
tc.TestData = struct('N', N, 't', t, 'tone', tone, 'X', randn(3) * S);
end

function test_sca_ranks_in_band_source_first(tc)
d = tc.TestData;
outs = {@() sca_dft(d.X, 0.04, 0.06), ...
    @() sca_bp(d.X, 0.04, 0.06), ...
    @() sca_ma(d.X, 0.05, 0.02, 2)};
for k = 1 : numel(outs)
    [y, W, A] = outs{k}();
    c = corrcoef(y(1, :), d.tone);
    tc.verifyGreaterThan(abs(c(1, 2)), 0.95);
    tc.verifyEqual(W * A, eye(3), 'AbsTol', 1e-8);
end
end

function test_sca_options(tc)
d = tc.TestData;
y = sca_nsca(d.X, 0.04, 0.06, 101 : 400, 'forward');
tc.verifySize(y, size(d.X));
tc.verifyError(@() sca_bp(d.X, 0.04, 0.06, 'BOGUS'), ?MException);
end

function test_sca_notch_filter_isolates_mains(tc)
d = tc.TestData;
mains = sin(2*pi*50*d.t/500);
x = randn(3, 1) * mains + 0.1 * randn(3, d.N);
s = notch_filter_sca(x, 50, 30, 500);
c = corrcoef(s(end, :), mains);
tc.verifyGreaterThan(abs(c(1, 2)), 0.95);
end

function test_pica_helpers(tc)
d = tc.TestData;
peaks = zeros(1, d.N); peaks(51 : 100 : end) = 1;
phase = phase_calculator(peaks);
[T0, T1] = calculate_time_lags(peaks, phase);
tc.verifyEqual(T1(:)' - T0, 100 * ones(size(T0)));
[A, B] = pica_matrices(d.X, peaks); %#ok<ASGLU>
tc.verifyEqual(A, A', 'AbsTol', 1e-12);
[A2, AA] = pica_matrices_double_peaks(d.X, peaks, peaks);
tc.verifyEqual(A2, AA, 'AbsTol', 1e-12);
end

function test_mica_projectors_sum_to_identity(tc)
A = randn(4);
[Pt, P] = mica_projectors(A);
S = zeros(4); for k = 1 : 4, S = S + Pt{k}; end
tc.verifyEqual(S, eye(4), 'AbsTol', 1e-10); tc.verifyNumElements(P, 4);
end

function test_easi_separates(tc)
d = tc.TestData;
rng(1);
s = [sign(sin(0.05 * d.t)); 3.4 * (rand(1, d.N) - 0.5)];
x = [1 0.6; 0.4 1] * s;
[y, ~, cv] = easi(repmat(x, 1, 3), 2, 0.005, 1);
c = abs(corrcoef([y(:, end-d.N+1 : end); s]'));
tc.verifyTrue(all(max(c(1:2, 3:4), [], 2) > 0.9)); tc.verifySize(cv, [1 3*d.N]);
end

function test_spectral_component_analysis_dft_band_bins(tc)
% matlab_issues item 135: the band fl = fu = k/L is DFT bin k (it was bin k - 1)
L = 1000; k = 50; s1 = sin(2*pi*k*(0 : L-1)/L);
rng(1); x = [randn(1, L); s1];
y = sca_dft(x, k/L, k/L);
c = corrcoef(y(1, :), s1);
tc.verifyGreaterThan(abs(c(1, 2)), 0.999);
end
