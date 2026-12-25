function vcg = vcg_construction(ecg, lead_names, lead_vectors, plot_flag, opts)
% vcg_construction - Vectorcardiogram (VCG): the Frank X, Y, Z leads from a set of ECG leads, by least squares through their lead vectors or by a published 12-lead transform.
%
%   Each ECG lead is modeled by a lead vector L (Burger and van Milaan 1948): its voltage is
%   the projection of the heart vector H on L, v = L . H. For the k leads used, v = L * H with
%   L the k x 3 matrix of their lead vectors, and the VCG is the least-squares estimate of the
%   heart vector, vcg = pinv(L) * ecg. The lead vectors are expressed in the Frank frame
%   (Frank 1956): X toward the subject's left, Y toward the feet, Z toward the back. The
%   default lead vectors are those of Dower et al. (1980, Table I) for the 12 standard leads,
%   and the orthogonal unit vectors [1 0 0], [0 1 0], [0 0 1] for the Frank leads Vx, Vy, Vz;
%   custom lead vectors replace them lead by lead.
%
%   Edenbrandt and Pahlm (1988) derived the inverse Dower matrix as the least-squares inverse
%   (A'*A)^-1*A' of the same Dower lead vectors A of I, II, V1-V6. With these leads (or all 12,
%   see Notes) the default method therefore equals the 'inverse_dower' method up to the
%   three-decimal rounding of the published matrix (largest coefficient difference 4.9e-4), and
%   it extends that reconstruction to any lead set whose lead vectors span three dimensions
%   (e.g. V1-V6 with II and aVF, or Vx, Vy, Vz).
%
% Syntax:
%   vcg = vcg_construction(ecg, lead_names)
%   vcg = vcg_construction(ecg, lead_names, lead_vectors)
%   vcg = vcg_construction(ecg, lead_names, lead_vectors, plot_flag)
%   vcg = vcg_construction(..., method=method)
%   vcg = vcg_construction(..., method='matrix', matrix=matrix, matrix_leads=matrix_leads)
%   vcg = vcg_construction(..., legacy=true)
%
% Inputs:
%   - ecg: ECG, leads x samples (see Notes for vector input).
%   - lead_names: Cell array of the lead names, one per lead of ecg. Method 'lead_vectors':
%     I, II, III, aVR, aVL, aVF, V1-V6, Vx, Vy, Vz, case-insensitive, '_' ignored, each at most
%     once. The matrix methods find the leads they read by name (I, II, V1-V6, or
%     matrix_leads; case-insensitive, '_' ignored) and ignore the others.
%   - lead_vectors (optional): struct of custom lead vectors: field = lead name as written
%     above (case-sensitive), value = 3-element [X Y Z] in the Frank frame, used as given, e.g.
%     struct('V1', [-0.5 0.2 -0.9]). Leads not given (or given as []) keep their default
%     vectors (see Notes). Default []. Method 'lead_vectors' only.
%   - plot_flag (optional): true plots the lead vectors (method 'lead_vectors') and the VCG
%     loop. Default false ([] also gives false).
%   Name-Value options (after the positional inputs):
%   - method: 'lead_vectors' (default), 'inverse_dower', 'kors', 'quasi_orthogonal' or
%     'matrix' (see Methods).
%   - matrix: Custom 3 x k transform (unitless weights), method 'matrix'.
%   - matrix_leads: Cell array of the k lead names of the columns of matrix (required with
%     method 'matrix').
%   - legacy: true runs the original (2023) 'lead_vectors' method (see Notes). Default false.
%     No effect on the matrix methods.
%
% Outputs:
%   - vcg: 3 x samples: Frank X (left +), Y (inferior +), Z (posterior +), in the unit of ecg
%     (the legacy method uses its own frame).
%
% Methods:
%   'lead_vectors'      (default) least-squares estimate of the heart vector through the lead
%                       vectors of the leads given (see above).
%   'inverse_dower'     inverse Dower matrix (Edenbrandt and Pahlm 1988).
%   'kors'              Kors regression matrix (Kors et al. 1990; Kors 1992, Table 1C).
%   'quasi_orthogonal'  Kors quasi-orthogonal leads: X = V6, Y = II, Z = -0.5 V2 (Kors et al.
%                       1990; Kors 1992, Table 1A).
%   'matrix'            a custom 3 x k transform with the names of its k leads.
%   The published matrices give each Frank lead as a weighted sum of the eight independent
%   leads I, II, V1-V6, vcg = M * ecg(leads, :), and need all eight ('quasi_orthogonal'
%   included; use 'matrix' for fewer leads). Their coefficients follow the same Frank frame:
%   X positive to the left (+0.54 V6, +0.38 I in Kors), Y positive inferior (+0.93 II), Z
%   positive posterior (-0.43 V1: the anterior forces that make V1 positive give a negative Z).
%
% Notes:
%   Lead selection ('lead_vectors'). III, aVR, aVL and aVF are linear combinations of I and II
%   (Einthoven's law, Goldberger's equations), so the six limb leads carry two independent
%   signals. At most two limb leads are used: the first two with linearly independent lead
%   vectors in the order I, II, III, aVF, aVL, aVR; the other limb leads are ignored. Fitting
%   all six would add no information and would weight the frontal plane more than the chest
%   leads in the least-squares fit; with this rule the 12 leads give the same VCG as I, II,
%   V1-V6. The chest leads and Vx, Vy, Vz are always used.
%
%   Custom lead vectors are used as given, not normalized: since v = L . H, their scale sets
%   the unit of the VCG relative to the leads. When a custom I or II is given, the default
%   vectors of III, aVR, aVL and aVF are derived from the I and II in use (III = II - I,
%   aVR = -(I + II)/2, aVL = (I - III)/2, aVF = (II + III)/2); otherwise they are the Table I
%   values, which equal these derivations to three decimals.
%
%   Legacy option. legacy=true runs the original (2023) 'lead_vectors' method unchanged, with
%   its plots: approximate unit lead vectors in its own frame (x anterior, y to the left, z up),
%   and the sum of the leads weighted by their lead vectors divided by the sum of these lead
%   vectors. This is not a projection: an axis that no lead vector touches gives NaN, and the
%   result changes with the lead set. It is kept to reproduce earlier results and has no
%   effect on the matrix methods.
%
%   Input orientation. ecg is leads x samples. A row vector is one lead; a column vector is
%   one lead when one lead name is given (k names make it k leads of one sample).
%
%   Errors: an unknown method ('vcg_construction:method') or lead name (':lead'), a lead name
%   given twice (':duplicate'), a number of lead names that differs from the number of leads
%   (':names'), a malformed custom lead vector (':lead_vectors'), lead vectors of the leads
%   used that span fewer than three dimensions (':rank'), a matrix of the wrong size
%   (':matrix'), or a lead the transform reads that is not given (':missing').
%
% References:
%   H.C. Burger, J.B. van Milaan, Heart-vector and leads. Part III: geometrical
%   representation, Br Heart J 1948;10:229-233, doi:10.1136/hrt.10.4.229.
%   E. Frank, An accurate, clinically practical system for spatial vectorcardiography,
%   Circulation 1956;13:737-749, doi:10.1161/01.cir.13.5.737.
%   G.E. Dower, H.B. Machado, J.A. Osborne, On deriving the electrocardiogram from
%   vectorcardiographic leads, Clin Cardiol 1980;3:87-95, doi:10.1002/clc.1980.3.2.87 (Table I).
%   L. Edenbrandt, O. Pahlm, Vectorcardiogram synthesized from a 12-lead ECG: superiority of
%   the inverse Dower matrix, J Electrocardiol 1988;21:361-367,
%   doi:10.1016/0022-0736(88)90113-6.
%   J.A. Kors, G. van Herpen, A.C. Sittig, J.H. van Bemmel, Reconstruction of the Frank
%   vectorcardiogram from standard electrocardiographic leads: diagnostic comparison of
%   different methods, Eur Heart J 1990;11:1083-1092,
%   doi:10.1093/oxfordjournals.eurheartj.a059647.
%   J.A. Kors, PhD thesis, Erasmus University Rotterdam, 1992, Table 1.
%   J. Vondrak, M. Penhaker, Statistical evaluation of transformation methods accuracy on
%   derived pathological vectorcardiographic leads, IEEE J Transl Eng Health Med
%   2022;10:1900309, doi:10.1109/JTEHM.2022.3167009 (secondary source of the Kors and inverse
%   Dower coefficients, Tables 1 and 2).
%
% Revision History:
%   2023: First release.
%   2026: Custom lead vectors are used when given; methods 'inverse_dower', 'kors',
%       'quasi_orthogonal' and 'matrix'.
%   2026: 'lead_vectors' is the least-squares reconstruction through the Dower lead vectors in
%       the Frank frame; the 2023 method is kept under legacy=true.
%   2026: The matrix methods find their leads by name with case and '_' ignored, as
%       'lead_vectors' does (they required the exact name).
%
% Authors:
%   Reza Sameni, 2023
%   Reza Sameni, 2026 (update)
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    ecg {mustBeNumeric}
    lead_names
    lead_vectors = []
    plot_flag = []
    opts.method {mustBeTextScalar} = 'lead_vectors'
    opts.matrix = []
    opts.matrix_leads = []
    opts.legacy (1, 1) logical = false
end
if isempty(plot_flag)
    plot_flag = false;
end
method = char(opts.method);
valid_methods = {'lead_vectors', 'inverse_dower', 'kors', 'quasi_orthogonal', 'matrix'};
if ~any(strcmp(method, valid_methods))
    error('vcg_construction:method', 'unknown VCG method ''%s'' (%s)', method, strjoin(valid_methods, ', '));
end
if strcmp(method, 'lead_vectors') && opts.legacy
    vcg = vcg_lead_vectors_legacy(ecg, lead_names, lead_vectors, plot_flag);
    return
end

[x, names] = leads_by_samples(ecg, lead_names);
if strcmp(method, 'lead_vectors')
    [leads, lv] = lead_vector_table(lead_vectors);
    vcg = vcg_lead_vectors(x, names, leads, lv);
else
    vcg = vcg_matrix(x, names, method, opts.matrix, opts.matrix_leads);
end

if plot_flag
    if strcmp(method, 'lead_vectors')
        plot_lead_vectors(leads, lv);
    end
    plot_vcg_loop(vcg);
end
end

function [x, names] = leads_by_samples(ecg, lead_names)
% The ECG as a leads x samples double matrix and the lead names as a cell array, one name per
% lead. A row vector is one lead; a column vector is one lead when one name is given, as the
% samples of that lead.
x = double(ecg);
names = cellstr(lead_names);
if iscolumn(x) && isscalar(names)
    x = x.';
end
if numel(names) ~= size(x, 1)
    error('vcg_construction:names', '%d lead names for %d rows', numel(names), size(x, 1));
end
end

function [leads, lv] = lead_vector_table(lead_vectors)
% The 15 supported leads and their lead vectors (rows [X Y Z], Frank frame): the defaults,
% replaced by the custom vectors given. A custom I or II also replaces the defaults of III,
% aVR, aVL and aVF that are not given, by their Einthoven and Goldberger combinations of the I
% and II in use, so that the limb leads stay consistent.
leads = {'I', 'II', 'III', 'aVR', 'aVL', 'aVF', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6', 'Vx', 'Vy', 'Vz'};
% Dower, Machado and Osborne 1980, Table I: the coefficients of the Frank X, Y, Z leads in each derived lead
% (electrodes at the level of the fourth interspace at the sternum, subject supine).
lv = [0.632, -0.235, 0.059; ...    % I
    0.235, 1.066, -0.132; ...      % II
    -0.397, 1.301, -0.191; ...     % III
    -0.434, -0.415, 0.037; ...     % aVR
    0.515, -0.768, 0.125; ...      % aVL
    -0.081, 1.184, -0.162; ...     % aVF
    -0.515, 0.157, -0.917; ...     % V1
    0.044, 0.164, -1.387; ...      % V2
    0.882, 0.098, -1.277; ...      % V3
    1.213, 0.127, -0.601; ...      % V4
    1.125, 0.127, -0.086; ...      % V5
    0.831, 0.076, 0.230; ...       % V6
    eye(3)];                       % Vx, Vy, Vz: Frank 1956, orthogonal lead vectors of equal length
if isempty(lead_vectors)
    return
end
if ~isstruct(lead_vectors) || ~isscalar(lead_vectors)
    error('vcg_construction:lead_vectors', 'lead_vectors must be a struct of 3-element lead vectors');
end
given = false(1, numel(leads));
fields = fieldnames(lead_vectors);
for f = 1 : numel(fields)
    k = find(strcmp(leads, fields{f}), 1);
    if isempty(k)
        error('vcg_construction:lead_vectors', 'unknown lead in lead_vectors: %s', fields{f});
    end
    v = lead_vectors.(fields{f});
    if isempty(v)
        continue
    end
    if ~isnumeric(v) || numel(v) ~= 3
        error('vcg_construction:lead_vectors', 'the lead vector of %s must have 3 elements', fields{f});
    end
    lv(k, :) = double(v(:).');
    given(k) = true;
end
% III = II - I (Einthoven); aVR, aVL, aVF from I, II, III (Goldberger).
if given(1) || given(2)
    I = lv(1, :);
    II = lv(2, :);
    III = II - I;
    derived = [III; -(I + II) / 2; (I - III) / 2; (II + III) / 2]; % III, aVR, aVL, aVF
    for j = 1 : 4
        if ~given(2 + j)
            lv(2 + j, :) = derived(j, :);
        end
    end
end
end

function vcg = vcg_lead_vectors(x, names, leads, lv)
% Least-squares heart vector of the leads x (rows named by names) through their lead vectors
% lv (rows of the table leads), after the selection of at most two limb leads.
lead_of_row = lead_indices(names, leads);
used = select_limb_leads(lv, lead_of_row, leads);
vcg = least_squares(lv(lead_of_row(used), :), x(used, :), leads(lead_of_row(used)));
end

function lead_of_row = lead_indices(names, leads)
% The index in leads of the lead of each row (case and '_' ignored); an unknown or repeated lead
% is an error.
lead_of_row = zeros(1, numel(names));
for ch = 1 : numel(names)
    k = find(strcmpi(erase(names{ch}, '_'), leads), 1);
    if isempty(k)
        error('vcg_construction:lead', 'undefined lead name: %s', names{ch});
    end
    if any(lead_of_row(1 : ch - 1) == k)
        error('vcg_construction:duplicate', 'lead %s is given more than once', leads{k});
    end
    lead_of_row(ch) = k;
end
end

function used = select_limb_leads(lv, lead_of_row, leads)
% Which rows enter the fit: every chest and Frank lead, and at most two limb leads, the first
% ones in the order I, II, III, aVF, aVL, aVR whose lead vectors are linearly independent. The
% six limb leads carry two independent signals, so further limb leads add no information and
% would only weight the frontal plane more in the fit.
n_limb_used = 2; % independent signals in the six limb leads
used = true(1, numel(lead_of_row));
limb_rows = [];
for lead = {'I', 'II', 'III', 'aVF', 'aVL', 'aVR'}
    ch = find(lead_of_row == find(strcmp(leads, lead{1})));
    if isempty(ch)
        continue
    end
    % A limb lead is kept while fewer than two are kept and its lead vector raises their rank.
    if numel(limb_rows) < n_limb_used && matrix_rank(lv(lead_of_row([limb_rows, ch]), :)) > numel(limb_rows)
        limb_rows(end + 1) = ch; %#ok<AGROW>
    else
        used(ch) = false;
    end
end
end

function h = least_squares(L, x, leads)
% The heart vector H that best explains the leads, x = L * H in the least-squares sense:
% H = pinv(L) * x. It is unique only when the lead vectors L span three dimensions; leads names
% the rows of L for the error message. With the Dower lead vectors of I, II, V1-V6, pinv(L) is
% the inverse Dower matrix (Edenbrandt and Pahlm 1988).
r = matrix_rank(L);
if r < 3
    error('vcg_construction:rank', ['the lead vectors of the leads used (%s) span %d dimension(s); ' ...
        'three independent lead vectors are needed'], strjoin(leads, ', '), r);
end
h = pinv(L) * x;
end

function r = matrix_rank(a)
% Numerical rank, as MATLAB rank: the number of singular values above max(size) * eps(largest
% one); 0 for an empty matrix.
if isempty(a)
    r = 0;
    return
end
s = svd(a);
r = sum(s > max(size(a)) * eps(max(s)));
end

function vcg = vcg_matrix(x, names, method, matrix, matrix_leads)
% Frank X, Y, Z as a linear transform of named leads: a published matrix reads I, II, V1-V6, a
% custom matrix the leads of matrix_leads. Each Frank lead is the weighted sum of the leads in
% its row of the matrix.
independent_leads = {'I', 'II', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6'};
switch method
    case 'kors'
        m = [0.38, -0.07, -0.13, 0.05, -0.01, 0.14, 0.06, 0.54; ...
            -0.07, 0.93, 0.06, -0.02, -0.05, 0.06, -0.17, 0.13; ...
            0.11, -0.23, -0.43, -0.06, -0.14, -0.20, -0.11, 0.31];
        leads = independent_leads;
    case 'inverse_dower'
        % Edenbrandt and Pahlm 1988. Their appendix prints the X weight of II as 0.010; their text and pinv of the
        % Dower lead vectors give -0.010.
        m = [0.156, -0.010, -0.172, -0.074, 0.122, 0.231, 0.239, 0.194; ...
            -0.227, 0.887, 0.057, -0.019, -0.106, -0.022, 0.041, 0.048; ...
            0.022, 0.102, -0.229, -0.310, -0.246, -0.063, 0.055, 0.108];
        leads = independent_leads;
    case 'quasi_orthogonal'
        % X = V6, Y = II, Z = -0.5 V2 as a matrix.
        m = [0, 0, 0, 0, 0, 0, 0, 1; ...
            0, 1, 0, 0, 0, 0, 0, 0; ...
            0, 0, 0, -0.5, 0, 0, 0, 0];
        leads = independent_leads;
    otherwise % 'matrix'
        if isempty(matrix) || isempty(matrix_leads)
            error('vcg_construction:matrix', 'method ''matrix'' needs matrix and matrix_leads');
        end
        m = double(matrix);
        leads = cellstr(matrix_leads);
        if ~isequal(size(m), [3, numel(leads)])
            error('vcg_construction:matrix', 'the matrix must be 3 x %d, got %d x %d', numel(leads), size(m, 1), size(m, 2));
        end
end
% Leads are found by name (case and '_' ignored), in the column order of the matrix.
keys = lower(erase(cellstr(names), '_'));
missing = leads(~ismember(lower(erase(leads, '_')), keys));
if ~isempty(missing)
    error('vcg_construction:missing', 'the transform reads lead(s) %s, which are not given', strjoin(missing, ', '));
end
rows = zeros(numel(leads), size(x, 2));
for j = 1 : numel(leads)
    rows(j, :) = x(find(strcmp(keys, lower(erase(leads{j}, '_'))), 1), :);
end
vcg = m * rows;
end

function plot_lead_vectors(leads, lv)
% The lead vectors as arrows from the origin, in the Frank frame.
figure
hold on
% Limb leads solid and thin, chest leads dashed, Frank leads dotted.
styles = [repmat({'-'}, 1, 6), repmat({'--'}, 1, 6), repmat({':'}, 1, 3)];
widths = [ones(1, 6), 2 * ones(1, 6), 2 * ones(1, 3)];
h = gobjects(1, numel(leads));
for k = 1 : numel(leads)
    h(k) = quiver3(0, 0, 0, lv(k, 1), lv(k, 2), lv(k, 3), 0, styles{k}, 'linewidth', widths(k));
end
legend(h, leads);
xlabel('X (left)');
ylabel('Y (foot)');
zlabel('Z (back)');
grid
axis equal
set(gca, 'fontsize', 16)
title('ECG lead vectors (Frank frame)');
end

function plot_vcg_loop(vcg)
% The VCG loop in the Frank frame.
figure
plot3(vcg(1, :), vcg(2, :), vcg(3, :))
xlabel('X (left)');
ylabel('Y (foot)');
zlabel('Z (back)');
grid
set(gca, 'fontsize', 16)
title('Reconstructed VCG');
end

function v = legacy_unit(lead_vectors, name, default)
% Legacy method: the custom lead vector of name if given (non-empty), else the default, as a
% column scaled to unit length.
if isfield(lead_vectors, name) && ~isempty(lead_vectors.(name))
    v = lead_vectors.(name);
else
    v = default;
end
v = v(:) / norm(v);
end

function vcg = vcg_lead_vectors_legacy(ecg, lead_names, lead_vectors, plot_flag)
% The original (2023) 'lead_vectors' method (legacy=true), unchanged: approximate unit lead
% vectors in its own frame (x anterior, y to the left, z up), and the sum of the leads weighted
% by their lead vectors divided, axis by axis, by the sum of these lead vectors (NaN on an axis
% no lead vector touches).
% Approximate electrode directions (https://www.3decgleads.com/ecg-leads; Eldridge et al. 2014, SCST ECG
% recording guidelines; https://ecgwaves.com/topic/ekg-ecg-leads-electrodes-systems-limb-chest-precordial/).
V1 = legacy_unit(lead_vectors, 'V1', [10, -10, 60]');
V2 = legacy_unit(lead_vectors, 'V2', [10, 10, 60]');
V3 = legacy_unit(lead_vectors, 'V3', [15, 15, 60]');
V4 = legacy_unit(lead_vectors, 'V4', [20, 25, 60]');
V5 = legacy_unit(lead_vectors, 'V5', [20, 35, 60]');
V6 = legacy_unit(lead_vectors, 'V6', [20, 45, 60]');
% Frontal plane: I along y, II at 60 degrees below it; III, aVL, aVR, aVF by Einthoven and Goldberger.
I = legacy_unit(lead_vectors, 'I', [0, 1, 0]');
II = legacy_unit(lead_vectors, 'II', [0, cos(pi/3), -sin(pi/3)]');
III = legacy_unit(lead_vectors, 'III', II - I);
aVL = legacy_unit(lead_vectors, 'aVL', (I - III) / 2);
aVR = legacy_unit(lead_vectors, 'aVR', -(I + II) / 2);
aVF = legacy_unit(lead_vectors, 'aVF', (II + III) / 2);
Vx = legacy_unit(lead_vectors, 'Vx', [1, 0, 0]');
Vy = legacy_unit(lead_vectors, 'Vy', [0, 1, 0]');
Vz = legacy_unit(lead_vectors, 'Vz', [0, 0, 1]');
keys = {'v1', 'v2', 'v3', 'v4', 'v5', 'v6', 'i', 'ii', 'iii', 'avl', 'avr', 'avf', 'vx', 'vy', 'vz'};
U = [V1, V2, V3, V4, V5, V6, I, II, III, aVL, aVR, aVF, Vx, Vy, Vz];

% Sum of the leads weighted by their lead vectors, divided axis by axis by the sum of these lead vectors.
vcg = zeros(3, size(ecg, 2));
mean_lead = zeros(3, 1);
for ch = 1 : size(ecg, 1)
    k = find(strcmpi(erase(lead_names{ch}, '_'), keys), 1);
    if isempty(k)
        error('vcg_construction:lead', 'undefined lead name: %s', lead_names{ch});
    end
    vcg = vcg + U(:, k) * ecg(ch, :);
    mean_lead = mean_lead + U(:, k);
end
vcg = vcg ./ mean_lead;

if plot_flag
    figure
    hold on
    styles = [repmat({'-'}, 1, 9), repmat({'--'}, 1, 3), repmat({':'}, 1, 3)];
    widths = [2 * ones(1, 6), 0.5 * ones(1, 6), 2 * ones(1, 3)];
    h = gobjects(1, numel(keys));
    for k = 1 : numel(keys)
        h(k) = quiver3(0, 0, 0, U(1, k), U(2, k), U(3, k), styles{k}, 'linewidth', widths(k));
    end
    legend(h, {'V1', 'V2', 'V3', 'V4', 'V5', 'V6', 'I', 'II', 'III', 'aVL', 'aVR', 'aVF', 'Vx', 'Vy', 'Vz'});
    xlabel('x');
    ylabel('y');
    zlabel('z');
    grid
    set(gca, 'fontsize', 16)
    title('ECG lead vectors');
    xlim([0, 2])
    ylim([-1, 1])
    zlim([-1, 1])

    figure
    plot3(vcg(1, :), vcg(2, :), vcg(3, :))
    xlabel('x');
    ylabel('y');
    zlabel('z');
    grid
    set(gca, 'fontsize', 16)
    title('Reconstructed VCG');
end
end
