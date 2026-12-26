function [a, b, peaks, order] = similarity_test_components()
% similarity_test_components - Synthetic components of the similarity tests: three event-locked waveforms (a), and a
%   permuted, inverted, scaled and noisier copy of them (b = -3 a(order, :) + noise), with the event indexes
%   (1-based). Counterpart of python/tests/unit/_similarity_inputs.py (same construction, MATLAB random stream).
%
%   The Open-Source Electrophysiological Toolbox (OSET)
%   https://github.com/alphanumericslab/OSET
rs = RandStream('mt19937ar', 'Seed', 2);
n = 15000;
order = [3 1 2];
peaks = 201 : 220 : n - 200;
train = zeros(1, n); train(peaks) = 1;
hann = @(m) 0.5 - 0.5 * cos(2 * pi * (0 : m - 1) / (m - 1));
shapes = {hann(15), diff(hann(30)), sin((0 : 59) / 5) .* hann(60)};
clean = zeros(3, n);
for i = 1 : 3
    clean(i, :) = conv(train .* (1 + 0.3 * randn(rs, 1, n)), shapes{i}, 'same');
end
clean = clean ./ std(clean, 1, 2);
a = clean + 0.05 * randn(rs, 3, n);
b = -3 * clean(order, :) + 0.15 * randn(rs, 3, n);
end
