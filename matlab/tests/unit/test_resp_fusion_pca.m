function tests = test_resp_fusion_pca
% Unit tests of resp_fusion_pca (mirroring python/tests/unit/test_resp_fusion_pca.py): channels with a common
% respiration and different gains, noisy channels (the fusion is better than a channel), the sign reference,
% rejected and missing channels, and input validation.
tests = functiontests(localfunctions);
end

function r = respiration()
r = sin(2*pi*0.25*(0 : 599)/10);  % 0.25 Hz at 10 Hz
end

function y = noisy()
% Four channels with gains 1, 2, -1, 1 and uniform noise of standard deviation 1; the last is missing
rng(5);
y = [1; 2; -1; 1]*respiration() + sqrt(12)*(rand(4, 600) - 0.5);
y(4, :) = NaN;
end

function test_common_component_exact(tc)
r = respiration();
[pc1, explained, channels] = resp_fusion_pca([r; -2*r + 3; 0.5*r], 1);
tc.verifySize(pc1, [1 600]);
tc.verifyEqual(pc1, r/std(r), 'AbsTol', 1e-12);
tc.verifyEqual(explained, 1, 'AbsTol', 1e-12);
tc.verifyEqual(channels, [1 2 3]);
% the reference sets the sign
tc.verifyEqual(resp_fusion_pca([r; -2*r + 3; 0.5*r], 2), -pc1, 'AbsTol', 1e-12);
end

function test_noisy_channels(tc)
r = respiration();
y = noisy();
[pc1, explained, channels] = resp_fusion_pca(y, 1);
tc.verifyEqual(channels, [1 2 3]);
tc.verifyTrue(explained > 1/3 && explained < 1);
tc.verifyEqual(std(pc1), 1, 'AbsTol', 1e-12);
c = corrcoef(pc1, r); c0 = corrcoef(y(1, :), r);
tc.verifyGreaterThan(c(1, 2), 0.8);
tc.verifyGreaterThan(c(1, 2), c0(1, 2));
% without a reference, or with a rejected one, the channel of largest loading sets the sign
for reference = {[], 4}
    other = resp_fusion_pca(y, reference{1});
    tc.verifyEqual(abs(other), abs(pc1), 'AbsTol', 1e-12);
    c = corrcoef(other, y(2, :));
    tc.verifyGreaterThan(c(1, 2), 0);
end
end

function test_missing_samples_and_rejected_channels(tc)
y = noisy();
y(2, 101 : 130) = NaN;
y = [y; 2*ones(1, 600)];  % a constant channel
[pc1, ~, channels] = resp_fusion_pca(y, 1);
tc.verifyEqual(channels, [1 2 3]);
tc.verifyEqual(isnan(pc1), isnan(y(2, :)));
tc.verifyEqual(std(pc1, 'omitnan'), 1, 'AbsTol', 1e-12);
% a stricter fraction of valid samples rejects the channel with the gap
[pc2, ~, channels] = resp_fusion_pca(y, 1, 0.99);
tc.verifyEqual(channels, [1 3]);
tc.verifyTrue(all(isfinite(pc2)));
end

function test_gaps_of_rejected_channels_do_not_count(tc)
% the last two channels are constant where all are valid: rejected, their gaps are not in the output
y = [1 2 4 3 5; 2 1 3 5 4; 1 1 1 2 NaN; 1 1 1 NaN 2];
[expected, explained0] = resp_fusion_pca(y(1 : 2, :));
[pc1, explained, channels] = resp_fusion_pca(y);
tc.verifyEqual(channels, [1 2]);
tc.verifyTrue(all(isfinite(pc1)));
tc.verifyEqual(pc1, expected);
tc.verifyEqual(explained, explained0);
% a channel without any sample is rejected for every min_valid
[pc1, ~, channels] = resp_fusion_pca([y(1 : 2, :); nan(1, 5)], [], 0);
tc.verifyEqual(channels, [1 2]);
tc.verifyEqual(pc1, expected);
end

function test_bad_inputs(tc)
r = respiration();
tc.verifyError(@() resp_fusion_pca(ones(2, 3, 2)), 'resp_fusion_pca:input');
tc.verifyError(@() resp_fusion_pca([r; ones(1, 600)]), 'resp_fusion_pca:channels');
tc.verifyError(@() resp_fusion_pca([r; 2*r], [], 1.5), 'resp_fusion_pca:min_valid');
y = [r; 2*r];
y(1, 3 : end) = NaN;
tc.verifyError(@() resp_fusion_pca(y, [], 0), 'resp_fusion_pca:samples');
end
