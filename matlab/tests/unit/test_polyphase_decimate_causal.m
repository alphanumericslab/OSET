function tests = test_polyphase_decimate_causal
% test_polyphase_decimate_causal - unit tests of polyphase_decimate_causal: the output equals filtering followed by
%   downsampling, block-wise processing with the returned state is seamless, and invalid
%   inputs are rejected.
tests = functiontests(localfunctions);
end

function test_equals_filter_then_downsample(tc)
x = randn(1, 400); h = randn(1, 13); M = 4;
y = polyphase_decimate_causal(x, h, M);
ref = filter(h, 1, [zeros(1, 12), x]);
ref = ref(13 : M : end);
tc.verifyEqual(y, ref(1 : length(y)), 'AbsTol', 1e-12);
end

function test_block_processing_is_seamless(tc)
x = randn(1, 480); h = randn(1, 9); M = 3;
y_full = polyphase_decimate_causal(x, h, M);
[y1, zf] = polyphase_decimate_causal(x(1 : 240), h, M);
y2 = polyphase_decimate_causal(x(241 : end), h, M, zf);
tc.verifyEqual([y1, y2], y_full, 'AbsTol', 1e-12);
end

function test_invalid_inputs(tc)
tc.verifyError(@() polyphase_decimate_causal(ones(1, 10), [1 2], 0), ?MException);
tc.verifyError(@() polyphase_decimate_causal(ones(1, 10), [1 2 3], 2, 0), ?MException);
end
