function tests = test_t1b_sqi_rank
% sqi_rank_*: NaN channels ranked last; fewer than two R peaks give NaN (tracker items 203, 204)
tests = functiontests(localfunctions);
end

function [x, pk] = channels()
% Three channels (randn, fixed); channel 1 is dead (all zeros), giving a 0/0 index
rng(0); x = randn(3, 4000); x(1, :) = 0;
p = zeros(1, 4000); p(201 : 400 : end) = 1; % R peaks every 400 samples
pk = {p, p, p};
end

function test_periodicity_ranks_a_dead_channel_last(tc)
[x, pk] = channels();
[values, ranking] = sqi_rank_periodicity(x, pk);
tc.verifyEqual(ranking(end), 1); tc.verifyTrue(isnan(values(end)));
tc.verifyFalse(any(isnan(values(1 : 2))));
end

function test_spectral_energy_ranks_a_dead_channel_last(tc)
[x, ~] = channels();
[values, ranking] = sqi_rank_spectral_energy(x, 500);
tc.verifyEqual(ranking(end), 1); tc.verifyTrue(isnan(values(end)));
tc.verifyFalse(any(isnan(values(1 : 2))));
end

function test_rpeak_amplitude_fewer_than_two_peaks_is_nan(tc)
x = [1 0 2 0 1.5 0; 3 0 0 0 0 0; 0.5 0 0 0 0 0];
pk = {[1 0 1 0 1 0], [1 0 0 0 0 0], zeros(1, 6)};
[values, ranking] = sqi_rank_rpeak_amplitude(x, pk);
tc.verifyEqual(ranking, [1 2 3]);
tc.verifyEqual(values(1), var([1 2 1.5]), 'AbsTol', 1e-15);
tc.verifyTrue(all(isnan(values(2 : 3))));
end
