function x = detections_12lead_mains_notched(raw, fs, mains_hz, mains_q)
% detections_12lead_mains_notched - Multilead ECG with the mains frequencies removed by zero-phase notch filters.
%
%   Internal helper of the 12-lead detectors (MATLAB port of
%   oset.ecg._detections_12lead.mains_notched); not part of the public API.
%
%   Every mains frequency f0 of mains_hz below the Nyquist frequency fs/2 is
%   removed in turn with a second-order IIR notch of quality factor mains_q
%   (bandwidth f0/mains_q; scipy.signal.iirnotch design), run forward and
%   backward (filtfilt) so the ECG waves are not shifted in time. Both 50 and
%   60 Hz are notched by default because the mains frequency of a record is
%   not always known. The pad length of filtfilt is scipy's default (three
%   times the longer coefficient vector), shortened to the record length
%   less one sample for very short records. Used for the artifact strokes
%   (detections_12lead_artifact_windows) and for the flat-segment test of
%   sqi_ecg_12lead.
%
% Syntax:
%   x = detections_12lead_mains_notched(raw, fs)
%   x = detections_12lead_mains_notched(raw, fs, mains_hz, mains_q)
%
% Inputs:
%   raw: The recorded ECG, leads x samples (uV)
%   fs: Sampling frequency (Hz)
%   mains_hz: Mains frequencies notched (Hz; vector, [] for none); a
%       frequency at or above fs/2 is skipped. Default: [50, 60]
%   mains_q: Quality factor of the notches (unitless). Default: 30
%
% Outputs:
%   x: Leads x samples, the ECG with the mains notched (double; unchanged
%       for a record without samples)
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project), shared by
%         the artifact strokes and the flat-segment test of sqi_ecg_12lead.
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 3
    mains_hz = [50.0, 60.0];
end
if nargin < 4
    mains_q = 30.0;
end
c = detections_12lead_constants();
x = double(raw);
% One zero-phase notch per mains frequency, each applied to the output of the previous one.
for f0 = reshape(double(mains_hz), 1, [])
    if f0 < fs / 2 && size(x, 2)
        [b, a] = scipy_iirnotch(f0, mains_q, fs);
        % scipy's default pad length, at most the record less one sample (a record of a few samples)
        x = scipy_filtfilt(b, a, x, min(c.notch_pad_factor * max(numel(a), numel(b)), size(x, 2) - 1));
    end
end
end
