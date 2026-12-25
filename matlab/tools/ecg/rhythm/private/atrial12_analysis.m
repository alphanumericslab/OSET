function a = atrial12_analysis(v, p)
% atrial12_analysis - The atrial analysis of a record (stages 1-3 of atrial_activity_12lead): QRS-T cancellation on the atrial leads, the atrial peaks of the residual, its spectrum, the dominant beats' P waves and the P template of the average beat.
%
%   Private helper of atrial_activity_12lead (_analysis of the Python
%   version). The steps:
%     1. Atrial leads: those of the atrial lead set (II, III, aVF, V1, V2;
%        atrial12_constants) present in the record; all leads when fewer
%        than two are present.
%     2. QRS-T cancellation (qrst_cancel_template): the median beat of each
%        beat's shape cluster is subtracted from it, each beat's window cut
%        short at the next beat's P onset so that the following P wave is
%        not cancelled with it; the QRS intervals, where the residual is not
%        reliable, are returned as a mask.
%     3. Reference P waves: the P onsets and peaks of the dominant (normal)
%        beats. Other clusters are left out because the P wave of an
%        ectopic beat's median beat is often the end of the preceding T
%        wave.
%     4. P template: the average beat on the atrial leads with its P onset,
%        peak and offset, when the average beat keeps a P wave.
%     5. Atrial peaks of the residual (atrial_peak_detect), the threshold
%        referred to the amplitude of the reference P waves and the
%        candidates correlated with the P template.
%     6. Spectrum of the residual per lead (atrial_activity_spectrum): the
%        dominant frequency, organisation index (OI) and relative power;
%        the record's values are those of the most organised lead (largest
%        OI, the first on a tie). They are NaN (and the lead []) when no
%        lead has a finite OI.
%
%   Samples are 1-based on the record axis.
%
% Syntax:
%   a = atrial12_analysis(v, p)
%
% Inputs:
%   v: The view of the delineation (detections_12lead_view)
%   p: The parameters of atrial_activity_12lead (struct)
%
% Outputs:
%   a: The working struct read by the later stages:
%       rows: 1 x k rows (1-based) of the atrial leads in v.leads
%       residual: k x samples, the QRS-T residual
%       mask: 1 x samples logical, the masked QRS
%       peaks: 1 x K atrial peaks (1-based samples)
%       info: The info struct of atrial_peak_detect
%       core_p: m x 3 [beat (1-based), P onset, P peak (1-based samples)]
%           of the dominant beats with a P wave
%       template: True when the average beat keeps a P wave
%       tpl: k x samples, the P template (the average beat of the atrial
%           leads), [] without one
%       tp: 1 x 3 [P onset, peak, offset] (1-based samples of tpl), [] without
%           a template
%       spectrum: Struct df_hz, oi, rel_power (NaN when none), lead ([] when
%           none), per_lead (struct, a field per lead: [df_hz, oi, rel_power])
%       params: p
%       march: [] (set by the classification)
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

k0 = atrial12_constants();
fs = v.fs;
% The atrial leads; with fewer than two of them present, all leads.
rows = zeros(1, 0);
for i = 1 : numel(k0.atrial_leads)
    j = find(strcmp(v.leads, k0.atrial_leads{i}), 1);
    if ~isempty(j)
        rows(end + 1) = j; %#ok<AGROW>
    end
end
if numel(rows) < 2
    rows = 1 : numel(v.leads);
end
x = v.signals(rows, :);
nb = numel(v.beats);
r = double([v.beats.r_peak]);
if numel(v.lags) == nb
    lags = v.lags;
else
    lags = zeros(1, nb);
end
if numel(v.labels) == nb
    labels = v.labels;
else
    labels = ones(1, nb);                        % one cluster (1-based labels)
end
pos = r + lags;
% QRS-T cancellation by the beat's cluster template, each beat's QRS-T bounded by the next P onset.
nxp = nan(1, nb);
for i = 1 : nb - 1
    nxp(i) = detections_12lead_number(v.beats(i + 1).points, 'p_onset');
end
[res, mask] = qrst_cancel_template(x, fs, pos, 'labels', labels, 'qrs_onsets', beat_pts(v, 'qrs_onset'), ...
    'qrs_offsets', beat_pts(v, 'qrs_offset'), 't_offsets', beat_pts(v, 't_offset'), 'next_p_onsets', nxp, ...
    'mask_post_ms', p.mask_post_ms);
% The P waves of the dominant beats only: the P wave of another cluster's median beat is often the end of the
% preceding T wave (an ectopic beat's own P wave, if any, is left to the detector).
core_p = zeros(0, 3);
for i = 1 : nb
    po = detections_12lead_number(v.beats(i).points, 'p_onset');
    pk = detections_12lead_number(v.beats(i).points, 'p_peak');
    if v.beats(i).normal && ~isnan(po) && ~isnan(pk)
        core_p(end + 1, :) = [i, po, pk]; %#ok<AGROW>
    end
end
% The P template: the average beat's atrial leads with its P points, when the average beat keeps a P wave.
gp = v.detection_points;
g_on = detections_12lead_number(gp, 'p_onset');
g_pk = detections_12lead_number(gp, 'p_peak');
g_off = detections_12lead_number(gp, 'p_offset');
tpl = [];
tp = [];
if ~isnan(g_on) && ~isnan(g_pk) && ~isnan(g_off)
    tpl = double(v.avg(rows, :));
    tp = round([g_on, g_pk, g_off]);
end
% Atrial peaks, the threshold referred to the amplitude of the dominant beats' P waves.
[peaks, info] = atrial_peak_detect(res, fs, 'mask', mask, 'ref_peaks', core_p(:, 3).', 'p_template', tpl, ...
    'template_points', tp, 'band_hz', p.band_hz, 'rel_th', p.rel_th, 'noise_k', p.noise_k, 'abs_th', p.abs_th_uv, ...
    'refractory_ms', p.refractory_ms);
% Spectrum of the residual per lead; the record's is the most organised lead's (largest OI).
[df, oi, rel] = atrial_activity_spectrum(res, fs, 'mask', mask, 'original', x);
ok = isfinite(oi);
spec = struct('df_hz', NaN, 'oi', NaN, 'rel_power', NaN, 'lead', [], 'per_lead', struct());
if any(ok)
    t = oi;
    t(~ok) = -1;
    [~, k] = max(t);                             % numpy nanargmax: the first largest
    spec.df_hz = df(k);
    spec.oi = oi(k);
    if isfinite(rel(k))
        spec.rel_power = rel(k);
    end
    spec.lead = v.leads{rows(k)};
end
for i = 1 : numel(rows)
    spec.per_lead.(matlab.lang.makeValidName(v.leads{rows(i)})) = [df(i), oi(i), rel(i)];
end
a = struct();
a.rows = rows;
a.residual = res;
a.mask = mask;
a.peaks = reshape(peaks, 1, []);
a.info = info;
a.core_p = core_p;
a.template = ~isempty(tpl);
a.tpl = tpl;
a.tp = tp;
a.spectrum = spec;
a.params = p;
a.march = [];
end

function x = beat_pts(v, key)
% beat_pts - The fiducial point key (e.g. 'qrs_onset') of every beat, as a row of 1-based samples on the record
% axis, NaN where the beat was not delineated.
x = arrayfun(@(b) detections_12lead_number(b.points, key), v.beats);
end
