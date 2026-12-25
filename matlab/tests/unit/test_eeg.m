function tests = test_eeg
% EEG: EOG cancellation and ERP extraction on synthetic data with known components
tests = functiontests(localfunctions);
end

function test_eog_removal_reduces_artifact(tc)
rng(5);
n = 5000; t = 0 : n - 1;
blinks = zeros(1, n);
for c = 401 : 900 : n, blinks = blinks + 40 * exp(-0.5 * ((t - c) / 25).^2); end
clean = randn(6, n);
noisy = clean + [1; 0.8; 0.6; 0.4; 0.2; 0.1] * blinks;
eog = blinks + 0.5 * randn(1, n);
wd = struct('num_noise_gevds', 1, 'TPTR', 'rigrsure', 'SORH', 's', 'SCAL', 'mln', 'NUM', 5, 'WNAME', 'db4');
cfg = {{'remove', 1, struct('num_noise_gevds', 1)}, {'wden', 3, wd}};
for k = 1 : 2
    [den, Delta, delta] = eog_canceller_nsca(noisy, eog, 250, 0.25, cfg{k}{2}, ...
        'envelope-mean-fraction', 2, 'fixed', cfg{k}{1}, cfg{k}{3}, 'no', 0);
    tc.verifyLessThan(mean((den(:) - clean(:)).^2), 0.2 * mean((noisy(:) - clean(:)).^2));
    tc.verifySize(delta, [numel(Delta) 6]); tc.verifyTrue(all(Delta < 1));
end
tc.verifyError(@() eog_canceller_nsca(noisy, eog, 250, 0.25, 2, 'absolute', 1, 'fixed', ...
    'remove', struct(), 'no', 0), ?MException);
try % an unknown num_comp_est_method is named in the error (it said "shrinkage method")
    eog_canceller_nsca(noisy, eog, 250, 0.25, 1, 'envelope-mean-fraction', 2, 'bad', 'wden', wd, 'no', 0);
    msg = '';
catch err
    msg = err.message;
end
tc.verifySubstring(msg, 'num_comp_est_method');
end

function test_eog_absolute_threshold_needs_fixed_reference(tc)
% th_method 'absolute' (units of eog) with an adapted, dimensionless reference and more than one
% iteration is an error; with adapt_reference 'no', or a single iteration, it runs
rng(5);
n = 5000; t = 0 : n - 1;
blinks = zeros(1, n);
for c = 401 : 900 : n, blinks = blinks + 40 * exp(-0.5 * ((t - c) / 25).^2); end
noisy = randn(6, n) + [1; 0.8; 0.6; 0.4; 0.2; 0.1] * blinks;
eog = blinks + 0.5 * randn(1, n);
wd = struct('num_noise_gevds', 1, 'TPTR', 'rigrsure', 'SORH', 's', 'SCAL', 'mln', 'NUM', 5, 'WNAME', 'db4');
for ar = {'top-gevd', 'top-few-gevd'}
    tc.verifyError(@() eog_canceller_nsca(noisy, eog, 250, 0.25, 2, 'absolute', 8, 'fixed', 'wden', wd, ar{1}, 0), ...
        'eog_canceller_nsca:absoluteAdapted');
end
[~, Delta] = eog_canceller_nsca(noisy, eog, 250, 0.25, 2, 'absolute', 8, 'fixed', 'wden', wd, 'no', 0);
tc.verifyNumElements(Delta, 2);
[d1, D1] = eog_canceller_nsca(noisy, eog, 250, 0.25, 1, 'absolute', 8, 'fixed', 'wden', wd, 'top-gevd', 0);
[d0, D0] = eog_canceller_nsca(noisy, eog, 250, 0.25, 1, 'absolute', 8, 'fixed', 'wden', wd, 'no', 0);
tc.verifyEqual(d1, d0); % one iteration: the adapted reference is never used
tc.verifyEqual(D1, D0);
end

function test_eog_envelope_and_zero_components(tc)
% matlab_issues item 126
rng(5);
n = 5000; t = 0 : n - 1;
blinks = zeros(1, n);
for c = 401 : 900 : n, blinks = blinks + 40 * exp(-0.5 * ((t - c) / 25).^2); end
noisy = randn(6, n) + [1; 0.8; 0.6; 0.4; 0.2; 0.1] * blinks;
% a reference that starts at 0 below an early burst: the smoothed power (filtfilt, 25 samples) is
% -1e-17 at the first sample; its square root was complex and prctile rejected it
eog = blinks; eog(1:3) = 0; eog(4:40) = 5;
[~, Delta] = eog_canceller_nsca(noisy, eog, 250, 0.1, 1, 'envelope-prctile', 90, 'fixed', 'remove', ...
    struct('num_noise_gevds', 1), 'no', 0);
tc.verifyNumElements(Delta, 1);
% 'top-few-gevd' with zero estimated components: the reference is kept, with a warning (it became
% NaN, and the next iteration found no EOG segment)
wd = struct('num_noise_gevds', 0, 'TPTR', 'rigrsure', 'SORH', 's', 'SCAL', 'mln', 'NUM', 5, 'WNAME', 'db4');
args = {noisy, blinks + 0.5 * randn(1, n), 250, 0.25, 2, 'envelope-mean-fraction', 2, 'fixed', 'wden', wd, 'top-few-gevd', 0};
tc.verifyWarning(@() eog_canceller_nsca(args{:}), 'eog_canceller_nsca:noComponents');
w = warning('off', 'eog_canceller_nsca:noComponents');
[den, Delta] = eog_canceller_nsca(args{:});
warning(w);
tc.verifyNumElements(Delta, 2);
tc.verifyEqual(den, noisy, 'AbsTol', 1e-9); % no component: nothing removed
end

function test_erp_extraction_recovers_template(tc)
rng(6);
n = 6000; targets = 101 : 250 : n - 200;
erp = 5 * exp(-0.5 * (((0 : 149) - 75) / 12).^2);
x = randn(2, n);
for k = targets, x(:, k : k + 149) = x(:, k : k + 149) + [1; 0.5] * erp; end
[rwa, mn, rwmd, md, vr, stacked] = erp_extractor_rwa(x, 250, targets, 150, struct('verbose', false));
tc.verifySize(stacked, [2 numel(targets) 150]);
for e = {rwa, mn, rwmd, md}
    c = corrcoef(e{1}(1, :), erp);
    tc.verifyGreaterThan(c(1, 2), 0.95);
end
tc.verifyTrue(all(vr(:) > 0));
tc.verifyError(@() erp_extractor_rwa(x, 250, targets, 150, struct('verbose', false, 'enhancer_filter', true)), ?MException);
end

function test_erp_extraction_defaults_single_trigger_and_baseline_error(tc)
rng(8);
x = randn(3, 1000);
% the default (verbose) call displayed logical defaults by concatenation: an error in R2024b
[txt, rwa] = evalc('erp_extractor_rwa(x, 250, [100 300], 50)');
tc.verifySize(rwa, [3 50]);
tc.verifySubstring(txt, 'params.plot_results = 0');
tc.verifySubstring(txt, 'params.enhancer_nsca = 0');
% a single trigger: every estimate is that trial (its samples were taken as trials of one sample)
[rwa, mn, rwmd, md, vr, stacked] = erp_extractor_rwa(x, 250, 100, 50, struct('verbose', false));
seg = x(:, 100 : 149) - mean(x, 2);
tc.verifySize(stacked, [3 1 50]);
for e = {rwa, mn, rwmd, md}
    tc.verifyEqual(e{1}, seg, 'AbsTol', 1e-12);
end
tc.verifyEqual(vr, zeros(3, 50));
try
    erp_extractor_rwa(x, 250, [100 300], 50, struct('verbose', false, 'baseline_filter', 'XX'));
    msg = '';
catch err
    msg = err.message;
end
tc.verifySubstring(msg, 'Undefined baseline filter XX');
end
