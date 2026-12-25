function tf = rhythm12_twisting(v, idx, on, off, p)
% rhythm12_twisting - Torsades de pointes over a run of beats, for the ventricular runs of rhythm_analysis_12lead.
%
%   'continually changing QRS complexes that appear to spiral around the
%   baseline of the electrocardiogram (ECG) lead in a sinusoidal pattern'
%   (ESC 2022). Read as: in at least one lead the peak-to-peak QRS amplitude
%   waxes and wanes (largest at least tdp_modulation times the smallest, with
%   the smallest or the largest strictly inside the run) and the sign of the
%   largest deflection turns at least once (the complexes twist around the
%   baseline). The QT condition of the definition ('in the context of QT
%   prolongation') is left to the reader. False with fewer than tdp_min_beats
%   beats or a beat without QRS points. Port of
%   rhythm_analysis_12lead._twisting.
%
% Syntax:
%   tf = rhythm12_twisting(v, idx, on, off, p)
%
% Inputs:
%   v: The delineation view (detections_12lead_view)
%   idx: The beats of the run (1-based)
%   on, off: QRS onset and offset of every beat (1-based samples, NaN missing)
%   p: Struct of the options (tdp_min_beats, tdp_modulation)
%
% Outputs:
%   tf: Logical
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

tf = false;
if numel(idx) < p.tdp_min_beats
    return
end
% per lead: the QRS amplitude envelope and the polarity of each complex over the run
for li = 1 : numel(v.leads)
    x = v.signals(li, :);
    amp = zeros(1, numel(idx));
    sgn = zeros(1, numel(idx));
    for t = 1 : numel(idx)
        i = idx(t);
        if ~(isfinite(on(i)) && isfinite(off(i))) || off(i) <= on(i)
            return
        end
        % clipped at the record start (a filled QRS onset may lie before it); a QRS wholly before it is not
        % measured (0-based bounds, as in the Python version; the end exclusive)
        s = x(max(round(on(i) - 1), 0) + 1 : min(max(round(off(i) - 1) + 1, 0), numel(x)));
        if isempty(s)
            return
        end
        s = s - s(1);
        amp(t) = max(s) - min(s);
        sgn(t) = 1 - 2 * (max(s) < -min(s));
    end
    if min(amp) <= 0
        continue
    end
    % waxing and waning: an extreme inside the run (a monotonic growth or decay is not a spindle)
    [~, k_min] = min(amp);
    [~, k_max] = max(amp);
    inner = (k_min > 1 && k_min < numel(amp)) || (k_max > 1 && k_max < numel(amp));
    if max(amp) >= p.tdp_modulation * min(amp) && inner && numel(unique(sgn)) == 2
        tf = true;
        return
    end
end
end
