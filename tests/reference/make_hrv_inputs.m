function make_hrv_inputs(out)
% make_hrv_inputs - Create the heart rate variability test inputs: synthetic
%   beat series (deterministic, no random draws) on a 4 ms grid (250 Hz),
%   with slow, 0.1 Hz and respiratory (0.25 Hz) modulations and a
%   pseudo-random part.
%   inputs/hrv_synthetic_times.mat: beat times (s) of 900 NN intervals with
%   six premature beats and their compensatory pauses, and one artifact;
%   inputs/hrv_synthetic_sinus.mat, inputs/hrv_synthetic_pvc.mat: sinus-beat
%   and PVC flags (0/1) of these beats;
%   inputs/hrv_synthetic_long_times.mat: beat times (s) of 1500 NN intervals
%   without any premature beat (an uninterrupted series, long enough for the
%   FFT-based computation of the Lomb periodogram);
%   inputs/hrv_synthetic_narrow_peak_times.mat: beat times (s, not on the
%   grid) of 500 NN intervals with one oscillation per 5 beats (0.25 Hz) and
%   1 ms of irregularity: a very narrow peak of the autoregressive spectrum.
%
%   Called by make_inputs; out is the inputs folder.
%
%   Reza Sameni, 2026
%   The Open-Source Electrophysiological Toolbox
%   https://github.com/alphanumericslab/OSET

if nargin < 1
    out = fullfile(fileparts(mfilename('fullpath')), 'inputs');
end

save_input(out, 'hrv_synthetic_long_times', 2 + [0, cumsum(nn_samples(1500))] * 0.004);

k = 0 : 499;
save_input(out, 'hrv_synthetic_narrow_peak_times', [0, cumsum(0.8 + 0.04 * sin(2 * pi * 0.2 * k) ...
    + 0.001 * (mod(37 * k .^ 2, 11) - 5) / 5)]);

nn = nn_samples(900);
n_beats = numel(nn) + 1;
sinus = ones(1, n_beats);
pvc = zeros(1, n_beats);
for k = 100 : 120 : 700 % interval ending at the premature beat
    base = round(mean(nn(k - 5 : k - 1)));
    nn(k) = round(0.65 * base); % coupling interval ...
    nn(k + 1) = round(1.35 * base); % ... and compensatory pause
    nn(k + 2 : k + 9) = nn(k + 2 : k + 9) + round(2.5 * ((0 : 7) - 4)); % turbulence
    sinus(k + 1) = 0;
    pvc(k + 1) = 1;
end
sinus(781) = 0; % an artifact
save_input(out, 'hrv_synthetic_times', 2 + [0, cumsum(nn)] * 0.004);
save_input(out, 'hrv_synthetic_sinus', sinus);
save_input(out, 'hrv_synthetic_pvc', pvc);
end

function nn = nn_samples(n)
% NN intervals in samples at 250 Hz: about 0.8 s
k = 0 : n - 1;
t = 0.8 * k; % s: approximate time of each interval
nn = round(200 + 4 * sin(2 * pi * 0.002 * t) + 4 * sin(2 * pi * 0.1 * t) + 3 * sin(2 * pi * 0.25 * t) ...
    + (mod(37 * k .^ 2, 11) - 5) / 2);
end

function save_input(folder, name, data) %#ok<INUSD>
save(fullfile(folder, [name '.mat']), 'data', '-v7');
end
