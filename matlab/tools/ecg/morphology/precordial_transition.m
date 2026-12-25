function cat = precordial_transition(r_uV, s_uV, params)
% precordial_transition - Where the QRS transition lies in the precordial leads V1..V6.
%
%   The precordial QRS transition is the first lead, going from V1 towards
%   V6, in which the R wave equals (equiphasic) or exceeds the S wave. Its
%   position is used, for example, to localise an accessory pathway in
%   Wolff-Parkinson-White pattern and to judge rotation of the heart.
%
%   Method. Each lead is classified from its largest R amplitude R and its
%   largest S depth |S|: equiphasic when |R - |S|| <= equiphasic_tol x
%   (R + |S|), R-dominant when R > |S| beyond that tolerance, S-dominant
%   otherwise (a lead with neither R nor S counts as S-dominant). The
%   tolerance is a choice of this implementation; no document prints it. The
%   leads V1 to V4 are then scanned in order: the first equiphasic lead gives
%   'at Vk', the first R-dominant lead after an S-dominant one gives
%   'V(k-1)-Vk'. The categories are those of the Glasgow 12-lead ECG
%   Analysis Program (Physician's Guide, pp. 26-27) for the
%   Wolff-Parkinson-White algorithm of Fitzpatrick et al. (1994): 'before
%   V1' (V1 already R-dominant), 'at V1', 'V1-V2', 'at V2', 'V2-V3', 'at
%   V3', 'V3-V4', 'at V4', 'after V4' (V1 to V4 all S-dominant). V5 and V6,
%   when given, do not change the category.
%
% Syntax:
%   cat = precordial_transition(r_uV, s_uV)
%   cat = precordial_transition(r_uV, s_uV, params)
%
% Inputs:
%   r_uV: Largest R amplitude (>= 0) of V1, V2, V3, V4, ... (uV; any common
%       unit works, the test uses ratios only), vector of length >= 4
%   s_uV: Largest S depth of the same leads (any sign; its magnitude is
%       used), vector of length >= 4; when the lengths differ the shorter
%       one is used
%   params: Struct of overrides (optional; [] for none):
%       equiphasic_tol (0.1): equiphasic tolerance, fraction of R + |S|
%           (chosen)
%
% Outputs:
%   cat: One of the categories above (char)
%
%   Errors: precordial_transition:leads when fewer than 4 leads (V1 to V4)
%   are given.
%
% Example:
%   % S-dominant V1-V2, equiphasic V3: transition at V3
%   cat = precordial_transition([100 300 800 1200], [-900 -1000 -750 -400])
%
% References:
%   A. P. Fitzpatrick, R. P. Gonzales, M. D. Lesh, G. W. Modin, R. J. Lee,
%   M. M. Scheinman, New algorithm for the localization of accessory
%   atrioventricular connections using a baseline electrocardiogram, J Am
%   Coll Cardiol 1994;23:107-116, doi:10.1016/0735-1097(94)90508-8
%   (precordial R/S transition).
%   Glasgow 12-lead ECG Analysis Program, Physician's Guide v1.0 (P/N
%   04145.02), pp. 26-27 (Wolff-Parkinson-White pattern: the QRS transition
%   categories).
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project), kept in
%         sync with it
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 3
    params = [];
end
p = merge_params(struct('equiphasic_tol', 0.1), params);
% State of each lead: 0 equiphasic, +1 R-dominant, -1 S-dominant (a lead with neither R nor S
% counts as -1). Only the magnitudes matter, so S may be given signed or as a depth.
m = min(numel(r_uV), numel(s_uV));
state = zeros(1, m);
for k = 1 : m
    r = abs(double(r_uV(k)));
    s = abs(double(s_uV(k)));
    tot = r + s;
    if tot > 0 && abs(r - s) <= p.equiphasic_tol*tot
        state(k) = 0;
    elseif r > s
        state(k) = 1;
    else
        state(k) = -1;
    end
end
if m < 4 % V1 to V4
    error('precordial_transition:leads', 'precordial_transition: need V1 to V4 at least');
end
% V1 already R-dominant: the transition lies before V1.
if state(1) == 1
    cat = 'before V1';
    return
end
% The first lead of V1..V4 that is not S-dominant places the transition: at it (equiphasic) or
% just before it.
for k = 1 : 4 % V1 to V4
    if state(k) == 0
        cat = sprintf('at V%d', k);
        return
    end
    if state(k) == 1
        cat = sprintf('V%d-V%d', k - 1, k); % between the previous lead and this one
        return
    end
end
% V1 to V4 all S-dominant.
cat = 'after V4';
end
