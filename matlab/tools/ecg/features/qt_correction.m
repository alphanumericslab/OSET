function qtc = qt_correction(qt_ms, rr_ms, opts)
% qt_correction - Heart-rate correction of the QT interval (QTc, ms) by the formula of Bazett, Fridericia, Framingham or Hodges.
%
%     Bazett       QT / (RR/1000)^(1/2)
%     Fridericia   QT / (RR/1000)^(1/3)
%     Framingham   QT + 154 x (1 - RR/1000)
%     Hodges       QT + 1.75 x (60000/RR - 60)
%
%   QT and RR are in ms; the heart rate of Hodges is 60000 / RR. Which RR (mean, median,
%   which beats) is the caller's choice.
%
%   The QT interval shortens as the heart rate rises; QTc is the QT expected at a heart
%   rate of 60 bpm (RR = 1000 ms), where all four formulas give QTc = QT. Bazett and
%   Fridericia divide QT by a power of RR in s (1/2 and 1/3); Framingham and Hodges add a
%   linear term in RR (Sagie et al. 1992) or in the heart rate (Hodges et al. 1983).
%   Bazett overcorrects at high heart rates and undercorrects at low ones, which the
%   Fridericia and linear formulas reduce.
%
% Syntax:
%   qtc = qt_correction(qt_ms, rr_ms)
%   qtc = qt_correction(qt_ms, rr_ms, method=...)
%
% Inputs:
%   qt_ms: QT interval(s) in ms (NaN = missing); a scalar, vector (any orientation) or
%     matrix.
%   rr_ms: RR interval(s) in ms, expanded against qt_ms.
%   Name-Value options:
%   method: 'bazett' (default), 'fridericia', 'framingham' or 'hodges'.
%
% Outputs:
%   qtc: QTc in ms, in the common size of the inputs (vectors of one length, in any
%     orientation, give a row vector; a column against a row gives a matrix, as NumPy
%     broadcasting); NaN where QT or RR is NaN or RR is not positive.
%   Errors: qt_correction:method for an unknown method; qt_correction:shape for inputs of
%   sizes that cannot be expanded to one.
%
% Example:
%   % QTc of a QT of 400 ms at 75 bpm (RR = 800 ms)
%   qtc_b = qt_correction(400, 800);                       % Bazett, 447.2 ms
%   qtc_f = qt_correction(400, 800, method="fridericia");  % 430.9 ms
%
% References:
%   H. C. Bazett, An analysis of the time-relations of electrocardiograms, Heart
%   1920;7:353-370; reprinted in Ann Noninvasive Electrocardiol 1997;2:177-194,
%   doi:10.1111/j.1542-474X.1997.tb00325.x.
%   L. S. Fridericia, Die Systolendauer im Elektrokardiogramm bei normalen Menschen und bei
%   Herzkranken, Acta Med Scand 1920;53:469-486; English translation in Ann Noninvasive
%   Electrocardiol 2003;8:343-351, doi:10.1046/j.1542-474X.2003.08413.x.
%   A. Sagie et al., An improved method for adjusting the QT interval for heart rate (the
%   Framingham Heart Study), Am J Cardiol 1992;70:797-801, doi:10.1016/0002-9149(92)90562-D.
%   M. Hodges et al., Bazett's QT correction reviewed: evidence that a linear QT correction
%   for heart rate is better, J Am Coll Cardiol 1983;1:694.
%   ecg-diagnosis project (2026), ecg_diagnosis/measure/qtc.py.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    qt_ms {mustBeNumeric}
    rr_ms {mustBeNumeric}
    opts.method (1,:) char = 'bazett'
end
methods = {'bazett', 'fridericia', 'framingham', 'hodges'};
method = opts.method;
if ~any(strcmp(method, methods))
    error('qt_correction:method', 'unknown QTc method ''%s''; known: %s', method, strjoin(methods, ', '));
end
[qt, rr] = broadcast_rows('qt_correction', qt_ms, rr_ms);
% Element by element in the common size of the inputs (QT and RR expanded to one size).
qtc = zeros(size(qt));
for k = 1 : numel(qt)
    qtc(k) = one(qt(k), rr(k), method);
end
end

function q = one(qt, rr, method)
% QTc (ms) of one QT and RR (ms); NaN for a missing input or an RR that is not positive (no rate).
if isnan(qt) || isnan(rr) || rr <= 0
    q = NaN;
    return
end
switch method
    case 'bazett'
        q = qt / (rr / 1000) ^ 0.5;
    case 'fridericia'
        q = qt / (rr / 1000) ^ (1 / 3);
    case 'framingham'
        q = qt + 154 * (1 - rr / 1000);
    otherwise
        q = qt + 1.75 * (60000 / rr - 60); % heart rate 60000 / RR bpm
end
end
