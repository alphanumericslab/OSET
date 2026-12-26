function [info, dl] = delineate_12lead_bayes_points(dl, ecg, fs, leads, p, center, width, ours)
% delineate_12lead_bayes_points - The final global points of an average beat's
%   delineation replaced, point by point, by the Bayesian fusion of the methods of
%   the calibration of bayes_reference (ecg_delineate_fusion_bayes).
%
%   Each method other than ours runs on the same record with the params it was
%   calibrated with, and gives its global points in ms from its own aligned R peak.
%   ours: our points as the fusion's input, taken as in the calibration (after the
%   P-synchrony check and the paced-onset clamp). Only the P onset and end, the QRS
%   onset and end and the T end are fused, and only where our delineator gives
%   them: the wave's presence and every lead point stay ours (fusing lead points
%   scatters the 12-lead extremes). A fused point outside the average beat's window
%   is not used, and a fused wave that would be out of order with the points around
%   it keeps ours.
%
%   A method that raises on this record is kept in "failed" with its reason, and the
%   fusion weights the methods left, point by point; only an
%   ecg_delineate_12lead:param error is re-raised. When a point ours gives has no
%   calibrated method left, the record keeps our points and the reason is
%   "fallback". A point at which the outlier gate leaves out every method is not
%   delineated, and neither is its wave: the wave's fields are left out of the
%   global points (a field left out is "not delineated", [] is "absent"), and every
%   such point is listed in "gated_out". The calibration holds only for the params
%   it was fitted with: a change to ours' params raises ecg_delineate_12lead:param
%   here (ecg_delineate_12lead falls back before).
%
%   The components whose calibrated fiducial_source is 'wavedet' need the
%   optional package oset_wavedet (third_party/wavedet). With p.wavedet
%   'required' a missing package raises OSET:missingDependency before any
%   component runs (its message names the package and the option below). With
%   'exclude' they are not run, even when present (the result does not depend
%   on the install), the warning OSET:wavedetExcluded is issued, and they are
%   listed in "excluded": the fusion weights the methods left, point by point,
%   as for a failed component.
%
%   Each method's estimate of a point, in ms from its R peak, is
%   corrected by its training bias and the corrected estimates are combined
%   with the non-negative minimum-variance (BLUE) weights of their training
%   error covariance; when at least 3 methods give the point, a method more
%   than bayes_gate_ms from the median of the corrected estimates is left
%   out (fuse_point, ecg_delineate_fusion_bayes).
%
% Syntax:
%   [info, dl] = delineate_12lead_bayes_points(dl, ecg, fs, leads, p, center, width, ours)
%
% Inputs:
%   dl: The average beat's delineation (chain convention: [] = absent)
%   ecg: The unfiltered ECG, leads x samples (uV), as given to the chain
%   fs: Sampling frequency (Hz)
%   leads: Cell array of the lead names
%   p: Struct of the full chain params
%   center: Alignment sample of the average beat (1-based)
%   width: Number of samples of the average beat
%   ours: Our global points as the fusion's input ([]: those of dl)
%
% Outputs:
%   info: Struct reference, weights ({point: {method: weight}}), failed ({method:
%       error text}), gated_out (cell array of points), excluded (cell array of
%       the wavedet-based methods left out), calibration_fs_mismatch,
%       plus fallback (text) when our points were kept. Method fields are
%       matlab.lang.makeValidName of the method names
%   dl: dl with the fused global points (the global points before the fusion kept
%       as own_global_points or own_global_extremes)
%
% Revision History:
%   2026: MATLAB port of the Python version (_delineate_12lead.bayes_points,
%       ecg-diagnosis project), moved to OSET
%   2026: a missing install (OSET:missingDependency, e.g. wavedet not on the
%       path) is raised rather than recorded as a failed fusion component
%   2026: p.wavedet 'exclude' leaves the wavedet-based components out (warning
%       OSET:wavedetExcluded); 'required' checks for the package first
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% The calibration of the chosen reference (a ground-truth convention); c holds the chain's constants.
[~, c] = delineate_12lead_defaults();
cal_all = load_calibration(p.bayes_calibration, p.bayes_reference);
ref = char(p.bayes_reference);
vref = matlab.lang.makeValidName(ref);
if ~isfield(cal_all.references, vref)
    error('ecg_delineate_12lead:param', 'bayes_reference: ''%s'' is not one of %s', ref, ...
        py_list(sort(fieldnames(cal_all.references))));
end
cal = cal_all.references.(vref);
% The biases and covariances hold only for ours as calibrated.
diff = delineate_12lead_bayes_diff(p, cal.methods.ours);
if ~isempty(diff)
    error('ecg_delineate_12lead:param', ['fiducial_source ''bayes'': these params differ from the calibrated ' ...
        '''ours'' (refit the calibration or leave them at their defaults): %s'], py_list(diff));
end
% Our estimates, in ms from the aligned R peak of the average beat.
if strcmp(p.global_points, 'multilead'), gkey = 'global_points'; else, gkey = 'global_extremes'; end
g = dl.(gkey);
if isempty(ours), o = g; else, o = ours; end
ms = 1000.0 / fs;
rel = containers.Map();
rel('ours') = relative(o, center, ms, c.bayes_points);
% The calibration was fitted at fs_hz: at another rate its biases and covariances may not hold.
fs_cal = [];
if isfield(cal_all, 'fs_hz'), fs_cal = cal_all.fs_hz; end
fs_mismatch = ~isempty(fs_cal) && double(fs) ~= double(fs_cal);
if fs_mismatch
    warning('ecg_delineate_12lead:calibration_fs', ['the fusion''s calibration was fitted at %s Hz, the ECG is ' ...
        'at %s Hz: its biases and covariances may not hold'], num2str(fs_cal), num2str(fs));
end
% The other methods, each run with its calibrated params; a data failure leaves the method out.
points = fieldnames(cal.points);
need = {};
for i = 1 : numel(points)
    m = cellstr(cal.points.(points{i}).methods);
    need = [need, m(:).']; %#ok<AGROW>
end
need = setdiff(unique(need), {'ours'});     % sorted
% A malformed component spec is a configuration error, raised before any method runs.
for i = 1 : numel(need)
    check_component_spec(need{i}, cal.methods.(matlab.lang.makeValidName(need{i})));
end
% The wavedet-based components (optional package): left out with 'exclude', required otherwise.
wd = {};
for i = 1 : numel(need)
    spec = cal.methods.(matlab.lang.makeValidName(need{i}));
    if isfield(spec, 'fiducial_source') && strcmp(spec.fiducial_source, 'wavedet')
        wd{end + 1} = need{i}; %#ok<AGROW>
    end
end
excluded = {};
if ~isempty(wd) && strcmp(p.wavedet, 'exclude')
    excluded = wd;
    need = setdiff(need, wd);   % sorted
    warning('OSET:wavedetExcluded', ['wavedet="exclude": the fusion ran without its wavedet-based methods %s ' ...
        '(reference ''%s''); its results differ from those of the full fusion'], py_list(wd), ref);
elseif ~isempty(wd)
    require_wavedet('ecg_delineate_12lead (fiducial_source ''bayes'', the default)', ['Or pass ' ...
        'wavedet=''exclude'' to run the fusion without its wavedet-based methods (an install without the optional wavedet package; a warning ' ...
        'is issued and the results differ from the full fusion).']);
end
failed = struct(); failed_names = {};
for i = 1 : numel(need)
    m = need{i};
    try
        q2 = delineate_12lead_bayes_method_params(cal.methods.(matlab.lang.makeValidName(m)));
        q2.cluster_exclude_incomplete = p.cluster_exclude_incomplete;   % not calibrated: the caller's value
        c2 = delineate_12lead_run(ecg, fs, leads, q2);
    catch err
        if any(strcmp(err.identifier, {'ecg_delineate_12lead:param', 'OSET:missingDependency'}))
            rethrow(err)            % a configuration error or a missing install is not a missing point
        end
        % a method that fails on this record gives no points; recorded
        t = sprintf('%s: %s', err.identifier, err.message);
        failed.(matlab.lang.makeValidName(m)) = t(1 : min(end, c.error_text_chars));
        failed_names{end + 1} = m; %#ok<AGROW>
        rel(m) = struct();
        continue
    end
    if isfield(c2, 'global_points') && isfield(c2, 'avg_center')
        rel(m) = relative(c2.global_points, c2.avg_center, ms, c.bayes_points);
    else
        rel(m) = relative(struct(), [], ms, c.bayes_points);
    end
end
% Every point ours gives needs a calibrated method among those that ran; otherwise our points stand.
short = {};
for i = 1 : numel(points)
    k = points{i};
    if ~isempty(delineate_12lead_get(o, k)) && isempty(calibrated_methods(values_of(rel, cal.points.(k), k), ...
            cal.points.(k)))
        short{end + 1} = k; %#ok<AGROW>
    end
end
if ~isempty(short)
    info = struct('reference', ref, 'weights', struct(), 'failed', failed, 'gated_out', {{}}, ...
        'excluded', {excluded}, 'fallback', sprintf('no calibrated method gives %s (failed: %s): per_beat_median', ...
        py_list(short), py_list(sort(failed_names))), 'calibration_fs_mismatch', fs_mismatch);
    return
end
% Fuse each point ours gives, back to samples on the average-beat axis.
new = struct(); used = struct(); gated = {};
for i = 1 : numel(points)
    k = points{i};
    if isempty(delineate_12lead_get(o, k))
        continue
    end
    [v, w, all_gated] = fuse_point(values_of(rel, cal.points.(k), k), cal.points.(k), p.bayes_gate_ms, 3);
    if isempty(v)
        if all_gated        % every method gated out: the point is not delineated (its wave is left out below)
            gated{end + 1} = k; %#ok<AGROW>
        end
        continue
    end
    % Back to the average-beat axis; a fused point outside the window is not used.
    q = center + np_round(v / ms);
    if q >= 1 && q <= width
        new.(k) = q;
        used.(k) = w;
    end
end
% Our points before the fusion are kept as the "own" points.
dl.(['own_' gkey]) = g;
% A wave's fused points are applied only when they keep the order of all points (a P or QRS of zero length is
% out of order too); the waves are tried in time order, each against the points already applied.
applied = struct(); dropped = {};
waves = {{'p_onset', 'p_offset'}, {'qrs_onset', 'qrs_offset'}, {'t_offset'}};
for i = 1 : numel(waves)
    wave = waves{i};
    if any(ismember(wave, gated))
        dropped{end + 1} = wave; %#ok<AGROW>
        continue
    end
    ch = struct();
    for j = 1 : numel(wave)
        if isfield(new, wave{j}), ch.(wave{j}) = new.(wave{j}); end
    end
    if ~isempty(fieldnames(ch)) && fits(update(update(g, applied), ch), fieldnames(ch), c.point_order)
        applied = update(applied, ch);
    end
end
g = update(g, applied);
% A wave with a gated-out point is not delineated: its fields are left out (as a wave the template match rejects).
for i = 1 : numel(dropped)
    parts = strsplit(dropped{i}{1}, '_');
    names = c.wave_points.(parts{1});
    g = rmfield(g, names(isfield(g, names)));
end
dl.(gkey) = g;
weights = struct();
f = fieldnames(applied);
for i = 1 : numel(f)
    weights.(f{i}) = used.(f{i});
end
info = struct('reference', ref, 'weights', weights, 'failed', failed, 'gated_out', {gated}, ...
    'excluded', {excluded}, 'calibration_fs_mismatch', fs_mismatch);
end

function r = relative(pts, center, ms, names)
% The points names of pts in ms from the aligned R peak at center ([] when missing).
r = struct();
for i = 1 : numel(names)
    v = delineate_12lead_get(pts, names{i});
    if isempty(v) || isempty(center)
        r.(names{i}) = [];
    else
        r.(names{i}) = (v - center) * ms;
    end
end
end

function values = values_of(rel, cal_point, k)
% {method (valid field name): estimate of point k (ms) or []} of the methods of a point's calibration.
values = struct();
methods = cellstr(cal_point.methods);
for i = 1 : numel(methods)
    v = [];
    if isKey(rel, methods{i})
        r = rel(methods{i});
        if isfield(r, k), v = r.(k); end
    end
    values.(matlab.lang.makeValidName(methods{i})) = v;
end
end

function ok = fits(pts, changed, order)
% True when the points are in time order around the changed ones (a P or QRS of zero length is out of order).
inside = {'p_onset', 'p_offset'; 'qrs_onset', 'qrs_offset'};
names = {}; v = [];
for i = 1 : numel(order)
    e = delineate_12lead_get(pts, order{i});
    if ~isempty(e)
        names{end + 1} = order{i}; %#ok<AGROW>
        v(end + 1) = e; %#ok<AGROW>
    end
end
ok = true;
for i = 1 : numel(v) - 1
    ka = names{i}; kb = names{i + 1};
    zero_len = any(strcmp(inside(:, 1), ka) & strcmp(inside(:, 2), kb)) && v(i + 1) == v(i);
    if (any(strcmp(changed, ka)) || any(strcmp(changed, kb))) && (v(i + 1) < v(i) || zero_len)
        ok = false;
        return
    end
end
end

function check_component_spec(m, spec)
% The trained params of fusion component m (from the calibration) must be known params, with known delineator
% settings, and must not be the fusion itself (no recursion). ecg_delineate_12lead:param otherwise.
if isfield(spec, 'fiducial_source') && strcmp(spec.fiducial_source, 'bayes')
    error('ecg_delineate_12lead:param', ['bayes calibration: method ''%s'' has fiducial_source ''bayes'' (the ' ...
        'fusion cannot be its own component)'], m);
end
bad = sort(setdiff(fieldnames(spec), fieldnames(delineate_12lead_defaults())));
bad_d = {};
if isfield(spec, 'delineator') && isstruct(spec.delineator)
    bad_d = sort(setdiff(fieldnames(spec.delineator), fieldnames(avg_beat_defaults())));
end
if ~isempty(bad) || ~isempty(bad_d)
    error('ecg_delineate_12lead:param', 'bayes calibration: method ''%s'' has unknown params %s / delineator settings %s', ...
        m, py_list(bad), py_list(bad_d));
end
end

function s = update(s, t)
% The fields of t written into s (Python dict.update): the points of t replace those of s.
f = fieldnames(t);
for i = 1 : numel(f)
    s.(f{i}) = t.(f{i});
end
end

function s = py_list(c)
% A cell array of names written as a Python list.
s = ['[' strjoin(cellfun(@(x) ['''' x ''''], c(:).', 'UniformOutput', false), ', ') ']'];
end
