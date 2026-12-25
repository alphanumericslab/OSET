function [flags, counts, starts, x] = detections_12lead_artifact_windows(raw, fs, pacing, stroke_uv, strokes_per_s, ...
    stroke_counts_as, mains_hz, mains_q)
% detections_12lead_artifact_windows - Muscle-artifact flags of a multilead ECG in 1-s windows (Philips AFACT criterion).
%
%   Internal helper of the 12-lead detectors (MATLAB port of
%   oset.ecg._detections_12lead.artifact_windows and artifact_input); not
%   part of the public API.
%
%   Muscle (EMG) artifact shows on the ECG as many fast, large up-and-down
%   excursions. Following the Philips AFACT criterion, 'more than 16
%   up-and-down strokes exceeding 1mm in amplitude ... within 1 second', the
%   recorded ECG of every lead is cut into consecutive 1-s windows and the
%   strokes higher than stroke_uv (uV; 1 mm is 100 uV at 10 mm/mV) are
%   counted in each window by sqi_stroke_count (a hysteresis zig-zag: a
%   turning point counts once the signal has moved back from it by more than
%   stroke_uv). A window has artifact when its count exceeds strokes_per_s.
%
%   The guide does not say whether an 'up-and-down stroke' is one excursion
%   or an up and a down one. stroke_counts_as selects the reading: 'cycle'
%   counts an up and a down excursion as one stroke (the excursion count
%   halved; the reading that flags fewer leads of clean records),
%   'excursion' counts each excursion.
%
%   The strokes are counted on the recorded ECG prepared for them (the fourth
%   output x):
%   - the pace spikes of pacing (a result of pacing_analysis_12lead) are
%     removed over their measured extent (pace_spike_remove): a spike
%     (0.1-2 ms, hundreds of uV) is itself an up-and-down stroke above the
%     stroke limit, so every paced beat would otherwise count as artifact;
%   - the mains frequencies mains_hz (Hz) below the Nyquist frequency are
%     notched (zero-phase iirnotch of quality factor mains_q,
%     detections_12lead_mains_notched), because Philips grades AC noise apart
%     from muscle artifact (LINE against AFACT).
%
% Syntax:
%   [flags, counts, starts, x] = detections_12lead_artifact_windows(raw, fs, pacing, stroke_uv, ...
%       strokes_per_s, stroke_counts_as, mains_hz, mains_q)
%
% Inputs:
%   raw: The recorded ECG, leads x samples (uV)
%   fs: Sampling frequency (Hz)
%   pacing: The output struct of pacing_analysis_12lead (1-based pace_spikes
%       and spike_extent), or [] (no spike removed); the spikes are removed
%       only when pacing.examined is true and pace_spikes is not empty
%   stroke_uv: Smallest stroke height (uV; 100 for the 1 mm of AFACT)
%   strokes_per_s: A 1-s window with more strokes than this has artifact
%       (count; 16 for AFACT)
%   stroke_counts_as: 'cycle' (an up and a down excursion are one stroke) or
%       'excursion' (each excursion is a stroke)
%   mains_hz: Mains frequencies notched (Hz; vector, [] for none)
%   mains_q: Quality factor of the notches (unitless)
%
% Outputs:
%   flags: Leads x windows logical, true where a window has artifact
%   counts: Leads x windows, the strokes counted in each window
%   starts: 1 x windows, the 1-based first sample of each window
%   x: Leads x samples, the ECG the strokes are counted on (pace spikes
%       removed, mains notched; uV)
%
%   Errors: detections_12lead_artifact_windows:stroke_counts_as, for a
%   stroke_counts_as other than 'cycle' or 'excursion'.
%
% References:
%   Philips, DXL ECG Algorithm Physician's Guide, PN 453564106411, Revision J,
%   2025 (the AFACT artifact criterion; AC noise graded apart, LINE).
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project); the mains
%         notch is shared with the flat-segment test of sqi_ecg_12lead
%         (detections_12lead_mains_notched).
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if ~(ischar(stroke_counts_as) || isstring(stroke_counts_as)) || ~any(strcmp(stroke_counts_as, {'cycle', 'excursion'}))
    error('detections_12lead_artifact_windows:stroke_counts_as', 'stroke_counts_as: %s is not ''cycle'' or ''excursion''', ...
        py_repr(stroke_counts_as));
end
% Strokes above stroke_uv counted per lead in 1-s windows, on the ECG without pace spikes and mains.
x = artifact_input(raw, fs, pacing, mains_hz, mains_q);
[counts, starts] = sqi_stroke_count(x, fs, min_stroke=stroke_uv, window_s=1.0);
% A "cycle" is an up and a down excursion, so half of the excursions.
if strcmp(stroke_counts_as, 'cycle')
    counts = floor(counts / 2);
end
flags = counts > strokes_per_s;
end

function x = artifact_input(raw, fs, pacing, mains_hz, mains_q)
% artifact_input - The recorded ECG prepared for the artifact strokes. The
% pace spikes of an examined pacing result are removed over their measured
% extent (each spike is itself a large up-and-down stroke), then the mains
% frequencies are notched (AC noise is graded apart from muscle artifact).
x = double(raw);
if isstruct(pacing) && isfield(pacing, 'examined') && isequal(pacing.examined, true) && ...
        isfield(pacing, 'pace_spikes') && ~isempty(pacing.pace_spikes)
    ext = [];
    if isfield(pacing, 'spike_extent'), ext = pacing.spike_extent; end % []: a fixed width around each spike
    x = pace_spike_remove(x, pacing.pace_spikes, fs, extent=ext);
end
x = detections_12lead_mains_notched(x, fs, mains_hz, mains_q);
end

function s = py_repr(v)
% py_repr - A value quoted as in the Python error message (text in quotes,
% anything else as mat2str).
if ischar(v) || isstring(v)
    s = ['''' char(v) ''''];
else
    s = mat2str(v);
end
end
