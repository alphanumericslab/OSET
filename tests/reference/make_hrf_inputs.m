function make_hrf_inputs(out)
% make_hrf_inputs - Create the heart rate fragmentation test inputs: a
%   synthetic beat series (deterministic, no random draws) on a 4 ms grid
%   (250 Hz), with equal successive intervals (soft inflection points and
%   flat segments), a slow modulation, a premature beat with its
%   compensatory pause, an NN interval of 1.6 s (an outlier for nn_max =
%   1.5 s, kept with 1.8 s) and one of exactly 0.3 s (on the bound).
%   inputs/hrf_synthetic_times.mat: beat times (s);
%   inputs/hrf_synthetic_sinus.mat: sinus-beat flags (0/1; the premature
%   beat is 0).
%
%   The test series of the PhysioNet HRF software are not
%   distributed with OSET; the unit tests read them from
%   datasets/test-data/physionet-hrf when they are there.
%
%   Called by make_inputs; out is the inputs folder.
%
%   Reza Sameni, 2026
%   The Open-Source Electrophysiological Toolbox
%   https://github.com/alphanumericslab/OSET

if nargin < 1
    out = fullfile(fileparts(mfilename('fullpath')), 'inputs');
end

k = 0 : 199;
% NN intervals in samples at 250 Hz: about 0.8 s, with ties and a slow modulation
nn = 200 + floor(mod(7 * k, 11) / 2) - 2 + round(8 * sin(2 * pi * k / 23));
nn(61) = 120; % premature beat (0.48 s) ...
nn(62) = 280; % ... and its compensatory pause (1.12 s)
nn(121) = 400; % 1.6 s
nn(151) = 75; % exactly 0.3 s
times = 3 + [0, cumsum(nn)] * 0.004;
sinus = ones(1, numel(times));
sinus(62) = 0; % the beat that ends the premature interval
save_input(out, 'hrf_synthetic_times', times);
save_input(out, 'hrf_synthetic_sinus', sinus);
end

function save_input(folder, name, data) %#ok<INUSD>
save(fullfile(folder, [name '.mat']), 'data', '-v7');
end
