function ml = wavedet_ml_rules(ml, order_rules)
% wavedet_ml_rules - Consistency rules of the multilead wavedet marks
%   (wavedet_interface.m:142-157).
%
%   The multilead marks come from the single-lead rule (SLR) of wavedet,
%   whose median peaks may fall between samples, so every mark is first
%   rounded (MATLAB rounding, half away from zero). Then, as in
%   wavedet_interface.m:142-157, 'trust more on peaks': an onset at or after
%   its peak, or an end at or before it, is set to NaN (the peak is kept).
%   With order_rules (param multilead_order_rules) the per-lead consistency
%   rules of wavedet_3D.m:1767-1776 and 1862-1869 are also applied to the
%   multilead marks: P marks at or after the QRS onset or the R peak, a QRS
%   end less than two samples before the T onset or T peak (at or after
%   T onset - 1 or T peak - 1), and a QRS end or T end at or after the next
%   R peak are set to NaN.
%
% Syntax:
%   ml = wavedet_ml_rules(ml, order_rules)
%
% Inputs:
%   ml - struct of the multilead marks, rows over the beats (1-based
%        samples, NaN where not found): Pon P Poff QRSon qrs QRSoff Ton T
%        Tprima Toff
%   order_rules - true to apply the order rules
%
% Outputs:
%   ml - the struct after the rules
%
% Licence:
%   GPL-2.0 (derived from ecg-kit, https://github.com/marianux/ecg-kit; full
%   text in third_party/wavedet/LICENSE).
%
% Revision History:
%   2002-2012: wavedet (ecg-kit common/wavedet)
%   2026: MATLAB port of the Python version (ecg-diagnosis project), kept in
%       sync with it
%
% Authors:
%   Original: Juan Pablo Martinez, Rute Almeida, Salvador Olmos, Ana Paula Rocha, Pablo Laguna
%   (wavedet); Mariano Llamedo Soria (ecg-kit). Python and MATLAB implementation and migration to
%   OSET: Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Round the SLR marks, then 'trust more on peaks'.
fn = fieldnames(ml);
for i = 1 : numel(fn)
    ml.(fn{i}) = round(ml.(fn{i}));
end
ml.Ton(ml.Ton >= ml.T) = NaN;
ml.Toff(ml.Toff <= ml.T) = NaN;
ml.Pon(ml.Pon >= ml.P) = NaN;
ml.Poff(ml.Poff <= ml.P) = NaN;
ml.QRSon(ml.QRSon >= ml.qrs) = NaN;
ml.QRSoff(ml.QRSoff <= ml.qrs) = NaN;
if order_rules
    % P marks must precede the QRS onset and the R peak
    for ref = {'qrs', 'QRSon'}
        for k = {'Pon', 'P', 'Poff'}
            ml.(k{1})(ml.(k{1}) >= ml.(ref{1})) = NaN;
        end
    end
    ml.QRSoff(ml.QRSoff >= ml.Ton - 1) = NaN; % less than 2 samples before, as wavedet_3D.m:1767
    ml.QRSoff(ml.QRSoff >= ml.T - 1) = NaN;
    % Next R peak of each beat (over the beats with a multilead R peak).
    q = ml.qrs;
    nxt = nan(size(q));
    good = find(~isnan(q));
    nxt(good(1 : end - 1)) = q(good(2 : end));
    ml.QRSoff(ml.QRSoff >= nxt) = NaN;
    ml.Toff(ml.Toff >= nxt) = NaN;
end
end
