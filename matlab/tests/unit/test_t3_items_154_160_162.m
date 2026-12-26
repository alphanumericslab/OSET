function tests = test_t3_items_154_160_162
% test_t3_items_154_160_162 - Items 154, 160 and 162 of the 2026-12-22 review round (Python twin:
% python/tests/unit/test_t3_items_154_160_162.py).
%
%   - 154: the VCG window measures read any vector (row or column) as one lead; a matrix stays
%     leads x samples (never transposed). MATLAB already did; Python read a k x 1 array as k leads.
%   - 160: st_segment_shape's coved needs a J elevation of at least coved_min_elev_uV (200 uV is
%     Brugada type 1; since 5.1.0 the default is the 50 uV of brugada_min_elev_uV and 200 is an
%     option); the saddle-back keeps brugada_min_elev_uV (50 uV).
%   - 162: ecg_morphology_qrs_12lead's R_notched_or_slurred is a notched or slurred R of any
%     width; it was the same as R_broad_notched_slurred.
%
% Revision History:
%   2026: First version
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
tests = functiontests(localfunctions);
end

% ---- item 154 ----

function test_154_any_vector_is_one_lead(tc)
fs = 250;                                   % Hz
loop = [1, 2, 3];                           % one lead of three samples
for v = {loop, loop.'}
    x = v{1};
    tc.verifyEqual(vcg_mean_vector(x, 1, 3), 2, 'AbsTol', 1e-12);
    tc.verifyEqual(vcg_mean_vector(x, 1, 1), 1, 'AbsTol', 1e-12);
    tc.verifyEqual(vcg_at(x, 2.5), 2.5, 'AbsTol', 1e-12);
    [k, m] = vcg_max_vector(x, 1, 3);
    tc.verifyEqual(k, 3);
    tc.verifyEqual(m, 3, 'AbsTol', 1e-12);
    tc.verifyEqual(vcg_mean_spatial_velocity(x, fs, 1, 3), 250, 'AbsTol', 1e-9);
    tc.verifyEqual(vcg_spatial_velocity(x, fs), [250, 250, 250], 'AbsTol', 1e-9);
end
end

function test_154_matrix_untouched(tc)
vcg = [0, 2, 4, 6; 1, 1, 3, 3; 0, -1, -2, -3];
tc.verifyEqual(vcg_at(vcg, 2.25), [2.5; 1.5; -1.25], 'AbsTol', 1e-12);
tc.verifyEqual(vcg_mean_vector(vcg, 1, 4), [3; 2; -1.5], 'AbsTol', 1e-12);
sq = reshape(0 : 8, 3, 3).';
tc.verifyEqual(vcg_at(sq, 2), sq(:, 2));
tc.verifyEqual(vcg_at(vcg.', 2), vcg(2, :).');    % 4 x 3: four leads of three samples
end

% ---- item 160 ----

function x = coved_beat(j_uv)
% A beat whose ST falls from j_uv at J (held before J) to -300 uV at the T peak along a convex dome.
n = 400; j = 101; tp = 201;                 % samples (1-based J and T peak)
t_uv = -300;                                % uV
u = min(max(((1 : n) - j) / (tp - j), 0), 1);
x = t_uv + (j_uv - t_uv) * (1 - u.^3);
end

function b = brugada(x, params)
fs = 500;                                   % Hz
if nargin < 2, params = []; end
r = st_segment_shape(x, fs, 101, params, t_peak=201);
b = r.brugada;
end

function test_160_coved_needs_200_uv(tc)
% Item 160 with the 5.1.0 decision: the 200 uV type 1 floor is an option of the shape (coved_min_elev_uV = 200,
% the 5.0.0 default); by default the coved shape takes the 50 uV floor of brugada_min_elev_uV
type1 = struct('coved_min_elev_uV', 200);
tc.verifyEqual(brugada(coved_beat(120), type1), 'other');
tc.verifyEqual(brugada(coved_beat(250), type1), 'coved');
tc.verifyEqual(brugada(coved_beat(120)), 'coved');
tc.verifyEqual(brugada(coved_beat(120), struct('coved_min_elev_uV', 50)), 'coved');
end

function test_160_saddleback_keeps_its_floor(tc)
m = (1 : 400) - 101;
x = interp1([0, 40, 100], [120, 70, 300], min(max(m, 0), 100));
% the Python twin's np.interp holds the end values outside [0, 100]: the clipping above does the same
tc.verifyEqual(brugada(x), 'saddleback');
end

% ---- item 162 ----

function test_162_r_notched_or_slurred_any_width(tc)
tc.assumeTrue(wavedet_available(), 'wavedet (third_party/wavedet, the default fusion) is not on the path');
root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));     % the repository root
d = load(fullfile(root, 'datasets', 'sample-data', 'ecg_0007.mat'));
fs = double(d.fs);
x = double(d.data(1 : 12, 1 : round(10 * fs))) * 1000;                        % mV -> uV, 10 s
leads = {'I', 'II', 'III', 'aVR', 'aVL', 'aVF', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6'};
w = warning('off', 'ecg_delineate_12lead:calibration_fs');
c = onCleanup(@() warning(w));
q = ecg_morphology_qrs_12lead(ecg_delineate_12lead(x, fs, leads), fs);
ns = [q.R_notched_or_slurred{:}];
bns = [q.R_broad_notched_slurred{:}];
br = [q.broad_r{:}];
tc.verifyEqual(leads(ns), {'I', 'III', 'aVR', 'aVL'});
tc.verifyEqual(leads(bns), {'aVR'});
tc.verifyEqual(bns, br & ns);
end
