function out = wavedet_twavef(w, time, S_loc, QRSoff_loc, qrs_all, fs, p)
% wavedet_twavef - T-wave delineation of wavedet (twavef.m and its script t5.m)
%
%   Method (Martinez et al. 2004, sec. II-D.3): the T wave is searched at scale
%   2^4 in a window after the QRS whose start and end depend on the averaged RR
%   interval. There is a T wave when the largest WT maximum or minimum in the
%   window exceeds umbraldetT times the RMS of the WT over the RR interval;
%   otherwise the search is repeated at scale 2^5 (t5.m). The significant
%   extrema before and after the largest one classify the wave (normal,
%   inverted, upwards or downwards only, biphasic); its peak (and the second
%   peak T' of a biphasic wave) is a zero crossing of the WT between two
%   extrema, and the onset and end are searched before the first and after the
%   last extremum with the factors Kton and Ktoff (searchon, searchoff). When
%   only one extremum of the pair exists, its own branch of the classification
%   is taken. Sample numbers are 1-based and local to the WT excerpt w.
%
% Syntax:
%   out = wavedet_twavef(w, time, S_loc, QRSoff_loc, qrs_all, fs, p)
%
% Inputs:
%   w - WT excerpt (samples x 5 scales)
%   time - 1-based local R samples of the excerpt's beats
%   S_loc, QRSoff_loc - the beats' S wave and QRS end (local samples, NaN if absent)
%   qrs_all - all R samples of the record (global; used only when the excerpt
%             has one beat, twavef.m:115-120)
%   fs - sampling frequency (Hz)
%   p - parameter struct (ecg_delineate_wavedet)
%
% Outputs:
%   out - struct of 1 x numel(time) rows: Ton, T, Tprima, Toff (1-based local
%         samples), Ttipo (0 normal, 1 inverted, 2 upwards only, 3 downwards
%         only, 4 biphasic +/-, 5 biphasic -/+) and Tscale (WT scale); NaN
%         where not found
%
% Licence:
%   GPL-2.0 (derived from ecg-kit, https://github.com/marianux/ecg-kit; full
%   text in third_party/wavedet/LICENSE).
%
% References:
%   Martinez JP, Almeida R, Olmos S, Rocha AP, Laguna P. A wavelet-based ECG
%   delineator: evaluation on standard databases. IEEE Trans Biomed Eng
%   2004;51(4):570-581. doi:10.1109/TBME.2003.821031
%   Demski A, Llamedo Soria M. ecg-kit: a Matlab toolbox for cardiovascular
%   signal processing. J Open Res Softw 2016;4:e8. doi:10.5334/jors.86
%
% Revision History:
%   2002-2012: wavedet (ecg-kit common/wavedet)
%   2026: MATLAB port of the Python port (ecg-diagnosis project), kept in sync
%         with it (switchable fixes, help text and comments)
%
% Authors:
%   Original: Juan Pablo Martinez, Rute Almeida, Salvador Olmos, Ana Paula Rocha, Pablo Laguna
%   (wavedet); Mariano Llamedo Soria (ecg-kit). Python and MATLAB implementation and migration to
%   OSET: Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

f = fs;
N = size(w, 1);
% Scales of the first and second search and of their zero crossings (twavef.m, t5.m).
scale = p.scale; scale2 = p.scale2;
zc1 = p.scalezerocros; zc2 = p.scalezerocros2;
umbraldetT = p.umbraldetT;
mintol = p.rrant_mintol; maxtol = p.rrant_maxtol;
avg = p.rrant_average;
nb = numel(time);
aux = [];
% Initial RR (samples): the first RR of the excerpt, else the last RR of the record, else 1 s.
if nb > 1
    rrant = time(2) - time(1);
else
    q = double(qrs_all(:)).';
    aux = find(q ~= 0); % nonzero R peaks only (twavef.m:115)
    if numel(aux) > 1
        rrant = q(aux(end)) - q(aux(end - 1)); % the last two R peaks
    else
        rrant = f;
    end
end
if rrant < mintol * f || rrant > maxtol * f
    if p.fix_rrant_clamp
        % twavef.m:126 resets every out-of-range RR to 0.5 s (fix_rrant_clamp)
        rrant = min(max(rrant, mintol * f), maxtol * f);
    else
        rrant = mintol * f;
    end
end
out = struct('Ton', nan(1, nb), 'T', nan(1, nb), 'Tprima', nan(1, nb), 'Toff', nan(1, nb), ...
    'Ttipo', nan(1, nb), 'Tscale', nan(1, nb));
for i = 1 : nb
    ti = time(i);
    % Exponentially averaged RR, updated only with an RR within [mintol, maxtol] times the average.
    if i > 1 && (maxtol * rrant > ti - time(i - 1)) && (ti - time(i - 1) > mintol * rrant)
        rrmed = avg(1) * rrant + avg(2) * (ti - time(i - 1));
    else
        rrmed = rrant;
    end
    rrant = rrmed;
    % Window start: inivent_tol after the R peak, at least inivent_tol_S after the S wave, after the QRS end.
    inivent = round(p.inivent_tol * f);
    inivent = max(inivent, S_loc(i) - ti + round(p.inivent_tol_S * f));
    % Window end: finvent_max after the R peak for an RR up to 1 s (and a regular next RR), else finvent_max
    % times the averaged RR; at least min(finvent_rr_frac x RR, finvent_tol) before the next R peak.
    islast = (i == nb);
    if rrmed <= f && ~islast && (maxtol * rrant > time(i + 1) - ti) && (time(i + 1) - ti > mintol * rrant)
        finvent = round(p.finvent_max * f);
    else
        finvent = round(rrmed * p.finvent_max);
    end
    if ~islast
        rr = time(i + 1) - ti;
        finvent = min(finvent, rr - min(round(rr * p.finvent_rr_frac), round(p.finvent_tol * f)));
    % Last beat of the excerpt: the previous RR (or the record's last RR) stands in for the next one.
    elseif i ~= 1
        finvent = min(finvent, ti - time(i - 1) - round(p.finvent_tol * f));
    elseif numel(aux) > 1
        q = double(qrs_all(:)).';
        finvent = min(finvent, q(aux(end)) - q(aux(end - 1)) - round(p.finvent_tol * f)); % the last two R peaks
    end
    begwin = fix(min(max(inivent + ti, QRSoff_loc(i) + 1), N));
    endwin = fix(max(1, min(finvent + ti, N)));

    T = []; Tprima = []; picon = []; picoff = []; Ton = []; Toff = []; tipoT = [];
    used_scale = scale;
    % Detection at scale 4: an extremum above umbraldetT x RMS of the WT from this R peak to the next one
    % (to the excerpt end for the last beat), in a window at least min_vent long.
    [maxpos, maxim, minpos, minim] = extrema(w, begwin, endwin, scale);
    absmax = abs(maxim); absmin = abs(minim);
    if ~islast
        xs = wavedet_seg(w, ti, time(i + 1), scale);
    else
        xs = wavedet_seg(w, ti, N, scale);
    end
    if isempty(xs), veficaz = NaN; else, veficaz = sqrt(mean(xs.^2)); end
    hay = (absmax > umbraldetT * veficaz) | (absmin > umbraldetT * veficaz);
    hay = wavedet_tr(hay);
    if endwin - begwin < p.min_vent * f
        hay = false;
    end
    sc = [];
    if hay
        [T, Tprima, picon, picoff, tipoT] = classify(w, begwin, endwin, maxpos, minpos, absmax, absmin, ...
            scale, zc1, scale, f, p, false);
        sc = scale;
    else
        % No T wave at scale 4: the same detection at scale 5 (t5.m).
        [maxpos, maxim, minpos, minim] = extrema(w, begwin, endwin, scale2);
        absmax = abs(maxim); absmin = abs(minim);
        if ~islast
            xs = wavedet_seg(w, ti, time(i + 1), scale2);
        else
            xs = wavedet_seg(w, ti, N, scale2);
        end
        if isempty(xs), veficaz = NaN; else, veficaz = sqrt(mean(xs.^2)); end
        hay2 = (absmax > umbraldetT * veficaz) | (absmin > umbraldetT * veficaz);
        if endwin - begwin < p.min_vent * f
            hay2 = false;
        end
        if wavedet_tr(hay2)
            [T, Tprima, picon, picoff, tipoT] = classify(w, begwin, endwin, maxpos, minpos, absmax, absmin, ...
                scale2, zc1, zc2, f, p, true);
            sc = scale2;
            used_scale = scale2;
        end
    end
    % Onset and end within T_bound_tol of the outer extrema, at the scale of the detection; the end is kept
    % inside the window.
    if ~isempty(sc)
        tb = round(p.T_bound_tol * f);
        if ~isempty(picon)
            Ton = wavedet_searchon(picon, wavedet_seg(w, max(begwin, picon - tb), picon, sc), p.Kton);
        end
        if ~isempty(picoff)
            Toff = wavedet_searchoff(picoff, wavedet_seg(w, picoff, min(N, picoff + tb), sc), p.Ktoff);
            if wavedet_tr(Toff > endwin)
                Toff = endwin;
            end
        end
    end
    out.Ton(i) = nan_if_empty(Ton);
    out.Toff(i) = nan_if_empty(Toff);
    out.T(i) = nan_if_empty(T);
    out.Tprima(i) = nan_if_empty(Tprima);
    out.Ttipo(i) = nan_if_empty(tipoT);
    % twavef.m:551 always reports `scale` (fix_tscale)
    if p.fix_tscale
        out.Tscale(i) = used_scale;
    else
        out.Tscale(i) = scale;
    end
end
end

function v = nan_if_empty(x)
% A point the original leaves empty ([]) is NaN in the per-beat output rows.
if isempty(x)
    v = NaN;
else
    v = x;
end
end

function [maxpos, maxim, minpos, minim] = extrema(w, begwin, endwin, sc)
% The largest positive maximum and most negative minimum in (begwin, endwin] (twavef.m:205-229).
% Returns sample numbers and WT values at scale sc, [] where none.

% Modulus maxima of each sign inside the window.
mp = begwin + wavedet_modmax(wavedet_seg(w, begwin + 1, endwin, sc), 0, +1);
mn = begwin + wavedet_modmax(wavedet_seg(w, begwin + 1, endwin, sc), 0, -1);
maxpos = []; maxim = []; minpos = []; minim = [];
if ~isempty(mp)
    [maxim, k] = max(w(mp, sc));
    maxpos = mp(k);
end
if ~isempty(mn)
    [minim, k] = min(w(mn, sc));
    minpos = mn(k);
end
% No interior extremum of a sign (the WT is monotonic there): the window edge with the larger value of that
% sign is taken instead.
wb = wavedet_col(w, begwin, sc);
we = wavedet_col(w, endwin, sc);
if isempty(maxpos)
    if wb >= we && wb > 0
        maxpos = begwin; maxim = wb;
    elseif we >= wb && we > 0
        maxpos = endwin; maxim = we;
    end
end
if isempty(minpos)
    if wb <= we && wb < 0
        minpos = begwin; minim = wb;
    elseif we <= wb && we < 0
        minpos = endwin; minim = we;
    end
end
end

function [T, Tprima, picon, picoff, tipoT] = classify(w, begwin, endwin, maxpos, minpos, absmax, absmin, ...
    sc, zc, zc2, f, p, t5)
% The T-wave classification of twavef.m:251-471 (t5 false) or t5.m:7-221 (t5 true).
% sc: the scale of the extrema; zc: the zero-crossing scale; zc2: the fallback zero-crossing scale (scale
% itself in twavef.m, scalezerocros2 in t5.m; the only-upwards branch of t5.m falls back to sc).
% The larger of the two extrema in modulus is the main slope. A secondary extremum of the opposite sign
% before (after) it counts when it exceeds umbralsig times the main one and lies within Tmax_Tmin_time_min of
% it; when both count, the smaller is kept only if it exceeds Tmax_Tmin_bifasic times that threshold (a
% biphasic wave). The two extrema around a peak must be more than 2 samples apart (2 fs/250 with
% fix_sample_constants_fs). picon/picoff are the extrema from which the onset and end are searched.
umbralsig = p.umbralsig;
tmin = p.Tmax_Tmin_time_min * f;
bif = p.Tmax_Tmin_bifasic;
if p.fix_sample_constants_fs
    two = 2.0 * f / 250;
else
    two = 2.0;
end
fix_t5 = t5 && p.fix_t5_tprima;
T = []; Tprima = []; picon = []; picoff = []; tipoT = [];
tr = @wavedet_tr;
mm = @wavedet_modmax;
seg = @(a, b, s) wavedet_seg(w, a, b, s);
colw = @(i, s) wavedet_col(w, i, s);
% Only one extremum: its branch (twavef.m:252 compares the two moduli; an empty operand would make the
% comparison false whichever is missing, so the test is explicit).
if isempty(absmin) || (~isempty(absmax) && absmax >= absmin)
    % Main slope positive: the nearest negative extremum before it (minapos) and after it (minppos), or the
    % window edge when the WT is negative there.
    minapos = begwin + max(mm(seg(begwin + 1, maxpos - 1, sc), 0, -1));
    if isempty(minapos) && maxpos ~= begwin && colw(begwin, sc) < 0
        minapos = begwin;
    end
    minppos = maxpos + min(mm(seg(maxpos + 1, endwin, sc), 0, -1));
    if isempty(minppos) && maxpos ~= endwin && colw(endwin, sc) < 0
        minppos = endwin;
    end
    % Significance (umbralsig), distance (Tmax_Tmin_time_min) and, when both remain, the biphasic test.
    mina = abs(colw(minapos, sc));
    minp = abs(colw(minppos, sc));
    if tr(mina < umbralsig * absmax) || tr((maxpos - minapos) > tmin)
        mina = [];
    end
    if tr(minp < umbralsig * absmax) || tr((minppos - maxpos) > tmin)
        minp = [];
    end
    if ~isempty(mina) && ~isempty(minp) && ~isnan(mina) && ~isnan(minp)
        if mina >= minp && minp < umbralsig * absmax * bif
            minp = [];
        elseif minp > mina && mina < umbralsig * absmax * bif
            mina = [];
        end
    end
    if isempty(mina)
        if isempty(minp)
            tipoT = 2; % only upwards
            % Peak at the zero crossing before the positive maximum; with no such extremum, the WT peak before
            % it in the window.
            if tr((maxpos - minapos) > two)
                ind = wz(w, minapos, maxpos, zc, true);
                if t5 && isempty(ind)
                    % t5.m:49 falls back to the zero crossing at scale2 (the scale of this search, sc), not
                    % at scalezerocros2 as the other branches do
                    ind = wz(w, minapos, maxpos, sc, true);
                end
                T = maxpos - (ind - 1);
                picoff = maxpos;
            elseif isempty(minapos)
                T = wavedet_picant(seg(begwin, maxpos, sc), maxpos);
                if ~isempty(T), picoff = maxpos; else, picoff = []; end
            end
        else
            tipoT = 0; % normal
            if minppos - maxpos > two
                ind = wz(w, maxpos, minppos, zc, false);
                if isempty(ind)
                    ind = wz(w, maxpos, minppos, zc2, false);
                end
                T = maxpos + (ind - 1);
                picon = maxpos; picoff = minppos;
            end
        end
    else
        if isempty(minp)
            tipoT = 1; % inverted
            if maxpos - minapos > two
                ind = wz(w, minapos, maxpos, zc, false);
                if isempty(ind)
                    ind = wz(w, minapos, maxpos, zc2, false);
                end
                T = minapos + (ind - 1);
                picon = minapos; picoff = maxpos;
            end
        else
            tipoT = 5; % biphasic neg-pos
            if maxpos - minapos > two
                ind = wz(w, minapos, maxpos, zc, true);
                if isempty(ind)
                    ind = wz(w, minapos, maxpos, zc2, true);
                end
                T = maxpos - (ind - 1);
                picon = minapos;
            end
            if minppos - maxpos > two
                ind = wz(w, maxpos, minppos, zc, true);
                if isempty(ind)
                    % t5.m:106 searches (minapos:maxpos) here (fix_t5_tprima)
                    if ~t5 || fix_t5
                        ind = wz(w, maxpos, minppos, zc2, true);
                    else
                        ind = wz(w, minapos, maxpos, zc2, true);
                    end
                end
                % t5.m:108 Tprima = maxpos + ind - 1 on a flipped window (fix_t5_tprima)
                if ~t5 || fix_t5
                    Tprima = minppos - (ind - 1);
                else
                    Tprima = maxpos + (ind - 1);
                end
                picoff = minppos;
            end
        end
    end
else
    % Main slope negative: the mirror of the branch above (positive extrema before and after it).
    maxapos = begwin + max(mm(seg(begwin + 1, minpos - 1, sc), 0, 1));
    if isempty(maxapos) && minpos ~= begwin && colw(begwin, sc) > 0
        maxapos = begwin;
    end
    maxppos = minpos + min(mm(seg(minpos + 1, endwin, sc), 0, 1));
    if isempty(maxppos) && minpos ~= endwin && colw(endwin, sc) > 0
        maxppos = endwin;
    end
    maxa = abs(colw(maxapos, sc));
    maxp = abs(colw(maxppos, sc));
    if tr(maxa < umbralsig * absmin) || tr((minpos - maxapos) > tmin)
        maxa = [];
    end
    if tr(maxp < umbralsig * absmin) || tr((maxppos - minpos) > tmin)
        maxp = [];
    end
    if ~isempty(maxa) && ~isempty(maxp) && ~isnan(maxa) && ~isnan(maxp)
        if maxa >= maxp && maxp < umbralsig * absmin * bif
            maxp = [];
        elseif maxp > maxa && maxa < umbralsig * absmin * bif
            maxa = [];
        end
    end
    if isempty(maxa)
        if isempty(maxp)
            tipoT = 3; % only downwards
            if tr((minpos - maxapos) > two)
                ind = wz(w, maxapos, minpos, zc, true);
                if isempty(ind)
                    ind = wz(w, maxapos, minpos, zc2, true);
                end
                T = minpos - (ind - 1);
                picoff = minpos;
            elseif isempty(maxapos)
                T = wavedet_picant(seg(begwin, minpos, sc), minpos);
                if ~isempty(T)
                    % t5.m:161 takes maxpos (fix_t5_tprima)
                    if t5 && ~fix_t5
                        picoff = maxpos;
                    else
                        picoff = minpos;
                    end
                else
                    picoff = [];
                end
            end
        else
            tipoT = 1; % inverted
            if maxppos - minpos > two
                ind = wz(w, minpos, maxppos, zc, false);
                if isempty(ind)
                    ind = wz(w, minpos, maxppos, zc2, false);
                end
                T = minpos + (ind - 1);
                picon = minpos; picoff = maxppos;
            end
        end
    else
        if isempty(maxp)
            tipoT = 0; % normal
            if minpos - maxapos > two
                ind = wz(w, maxapos, minpos, zc, false);
                if isempty(ind)
                    ind = wz(w, maxapos, minpos, zc2, false);
                end
                T = maxapos + (ind - 1);
                picon = maxapos; picoff = minpos;
            end
        else
            tipoT = 4; % biphasic pos-neg
            if minpos - maxapos > two
                ind = wz(w, maxapos, minpos, zc, true);
                if isempty(ind)
                    ind = wz(w, maxapos, minpos, zc2, true);
                end
                T = minpos - (ind - 1);
                picon = maxapos;
            end
            if maxppos - minpos > two
                ind = wz(w, minpos, maxppos, zc, true);
                if isempty(ind)
                    % t5.m:212 searches (minpos:maxpos) here (fix_t5_tprima)
                    if ~t5 || fix_t5
                        ind = wz(w, minpos, maxppos, zc2, true);
                    else
                        ind = wz(w, minpos, maxpos, zc2, true);
                    end
                end
                % t5.m:214 Tprima = minpos + ind - 1 on a flipped window (fix_t5_tprima)
                if ~t5 || fix_t5
                    Tprima = maxppos - (ind - 1);
                else
                    Tprima = minpos + (ind - 1);
                end
                picoff = maxppos;
            end
        end
    end
end
end

function ind = wz(w, a, b, s, flip)
% First zero crossing of the WT at scale s in [a, b], counted from b backwards when flip (1-based offset).
x = wavedet_seg(w, a, b, s);
if flip
    x = flipud(x);
end
ind = wavedet_zerocros(x);
end
