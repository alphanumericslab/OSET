function out = wavedet_pwavef(w, time, intervalo, pos, samp1, ultimo_anot, fs, p)
% wavedet_pwavef - P-wave delineation of wavedet (pwavef.m and its script pwave_task1.m)
%
%   Method (Martinez et al. 2004, sec. II-D.4): the P wave is searched at scale
%   2^4 (then 2^5) in a window before the QRS onset, which starts no earlier
%   than the previous beat's T end (or its T peak, QRS end, R peak). There is a
%   P wave when a positive and a negative WT extremum lie in the window less
%   than P_peaks_max_sep apart and both exceed umbraldetP times the RMS of the
%   WT over the previous RR interval. Its peak is the zero crossing between
%   them; a third significant extremum makes it biphasic (with a second peak
%   P'); the onset and end are searched before the first and after the last
%   extremum with the factors Kpon and Kpoff. Sample numbers are 1-based and
%   local to the WT excerpt w.
%
% Syntax:
%   out = wavedet_pwavef(w, time, intervalo, pos, samp1, ultimo_anot, fs, p)
%
% Inputs:
%   w - WT excerpt (samples x 5 scales)
%   time - 1-based local R samples
%   intervalo - [first last] 1-based beat numbers of the excerpt
%   pos - the lead's position struct (1-based global samples, rows over all
%         beats), read for QRSon of the beat and Toff/T/QRSoff/qrs of the
%         previous beat
%   samp1 - global sample of the first row of w
%   ultimo_anot - the last annotation of the previous excerpt (global)
%   fs - sampling frequency (Hz)
%   p - parameter struct (ecg_delineate_wavedet)
%
% Outputs:
%   out - struct of 1 x numel(time) rows: Pon, P, Poff, Pprima (1-based local
%         samples), Pscale (WT scale) and Ptipo (1 upright, 0 inverted, 4
%         biphasic +/-, 5 biphasic -/+); NaN where not found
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
%   2026: Python port (ecg-diagnosis project, R99) and MATLAB port of the
%       Python version, moved to OSET; the original's defects found here
%       are switchable by the params fix_sample_constants_fs,
%       fix_p_prev_beat_guard and fix_p_rms_first_beat
%
% Authors:
%   Original: Juan Pablo Martinez, Rute Almeida, Salvador Olmos, Ana Paula Rocha, Pablo Laguna
%   (wavedet); Mariano Llamedo Soria (ecg-kit). Python and MATLAB implementation and migration to
%   OSET: Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

f = fs;
umbralsig = p.umbralsig;
% Smallest separation (samples) of two extrema around a zero crossing: 2 samples in the original, written for
% 250 Hz; fix_sample_constants_fs scales it with fs.
if p.fix_sample_constants_fs
    two = 2.0 * f / 250;
else
    two = 2.0;
end
nb = numel(time);
out = struct('Pon', nan(1, nb), 'P', nan(1, nb), 'Poff', nan(1, nb), 'Pprima', nan(1, nb), ...
    'Pscale', nan(1, nb), 'Ptipo', nan(1, nb));
ua = ultimo_anot - samp1 + 1; % local to the excerpt (pwavef.m); read at the first beat only
n = [];
Ptipo = NaN;
seg = @(a, b, s) wavedet_seg(w, a, b, s);
mm = @wavedet_modmax;
for i = 1 : nb
    g = i - 1 + intervalo(1); % 1-based global beat number
    P = []; picon = []; picoff = []; Pon = []; Poff = []; Pprima = [];
    maxapos = []; minapos = []; minppos = []; maxppos = [];
    % Reference: the beat's QRS onset when found before the R peak, else finvent_tol_P before the R peak.
    qon = pos.QRSon(g);
    if ~isnan(qon) && (qon - samp1 + 1) < time(i)
        qrson = qon - samp1 + 1;
    else
        qrson = time(i) - round(p.finvent_tol_P * f);
    end
    % Window start: inivent_tol_P before the reference, but not before the previous beat's last mark (T end,
    % else T peak, else QRS end, else R peak).
    inivent = round(p.inivent_tol_P * f);
    % pwavef.m:107 protects only when the previous beat's number is > 1 (fix_p_prev_beat_guard)
    gprev = g - 1;
    if p.fix_p_prev_beat_guard
        guard = gprev >= 1;
    else
        guard = gprev > 1;
    end
    if guard
        found = false;
        for key = {'Toff', 'T', 'QRSoff'}
            v = pos.(key{1})(gprev);
            if ~isnan(v)
                inivent = min(inivent, qrson - (v - samp1 + 1));
                found = true;
                break
            end
        end
        if ~found
            inivent = min(inivent, round(qrson - (pos.qrs(gprev) - samp1 + 1)));
        end
    end
    % Window end finvent_tol_P before the reference; the first beat's window also starts after the last
    % annotation of the previous excerpt.
    finvent = round(p.finvent_tol_P * f);
    if i == 1 && ua >= 1
        begwin = round(max(max(1, qrson - inivent + 1), ua + 1));
    else
        begwin = round(max(1, qrson - inivent + 1));
    end
    endwin = round(max(1, qrson - finvent + 1));
    begwin = fix(begwin); endwin = fix(endwin);
    % Detection only in a window at least min_vent_P long.
    hay = false;
    if endwin - begwin >= p.min_vent_P * f
        n = 4; % WT scale 4 first (pwavef.m)
        [hay, maxpos, minpos, absmax, absmin] = task1(w, begwin, endwin, n, time, i, intervalo, f, p);
        if ~hay
            n = 5; % ... then scale 5
            [hay, maxpos, minpos, absmax, absmin] = task1(w, begwin, endwin, n, time, i, intervalo, f, p);
        end
    end
    if hay
        m = n;
        % A third extremum, of the sign opposite to the larger one, beyond the larger one (away from the
        % smaller): significant when at least umbralsig times the larger one (a biphasic P wave).
        if absmax > absmin
            if maxpos < minpos
                c = begwin + mm(seg(begwin + 1, maxpos, n), 0, -1);
                if ~isempty(c)
                    [v, k] = min(w(c, n));
                    minapos = c(k);
                    if abs(v) < umbralsig * absmax, minapos = []; end
                end
            else
                c = maxpos + mm(seg(maxpos + 1, endwin, n), 0, -1);
                if ~isempty(c)
                    [v, k] = min(w(c, n));
                    minppos = c(k);
                    if abs(v) < umbralsig * absmax, minppos = []; end
                end
            end
        else
            if minpos < maxpos
                c = begwin + mm(seg(begwin + 1, minpos, n), 0, 1);
                if ~isempty(c)
                    [v, k] = max(w(c, n));
                    maxapos = c(k);
                    if abs(v) < umbralsig * absmin, maxapos = []; end
                end
            else
                c = minpos + mm(seg(minpos + 1, endwin, n), 0, 1);
                if ~isempty(c)
                    [v, k] = max(w(c, n));
                    maxppos = c(k);
                    if abs(v) < umbralsig * absmin, maxppos = []; end
                end
            end
        end
        % Monophasic: upright (1) when the positive slope comes first, inverted (0) otherwise; the peak is
        % the zero crossing between the two extrema, more than 2 samples apart (2 fs/250 with the fix).
        if isempty(maxapos) && isempty(minapos) && isempty(maxppos) && isempty(minppos)
            if maxpos < minpos
                Ptipo = 1;
                if minpos - maxpos > two
                    ind = zc2(w, maxpos, minpos, m, n);
                    if ~isempty(ind), P = maxpos + ind - 1; end
                    picon = maxpos; picoff = minpos;
                end
            else
                Ptipo = 0;
                if maxpos - minpos > two
                    ind = zc2(w, minpos, maxpos, m, n);
                    if ~isempty(ind), P = minpos + ind - 1; end
                    picon = minpos; picoff = maxpos;
                end
            end
        % Biphasic (4 +/-, 5 -/+): P and P' are the zero crossings between the three sorted extrema.
        else
            if ~isempty(maxapos) || ~isempty(maxppos)
                Ptipo = 4; % P wave type label (pwavef.m)
                extra = sort([minpos, maxpos, maxapos, maxppos]);
            else
                Ptipo = 5; % P wave type label (pwavef.m)
                extra = sort([minpos, maxpos, minapos, minppos]);
            end
            if extra(2) - extra(1) > two
                ind = zc2(w, extra(1), extra(2), m, n);
                if ~isempty(ind), P = extra(1) + ind - 1; end
                picon = extra(1);
            end
            if extra(3) - extra(2) > two
                ind = zc2(w, extra(2), extra(3), m, n);
                if ~isempty(ind), Pprima = extra(2) + ind - 1; end
                picoff = extra(3);
            end
        end
        % Onset and end within P_bound_tol of the outer extrema (the end inside the window). A P wave needs its
        % peak, onset and end: otherwise all three are dropped.
        tb = round(p.P_bound_tol * f);
        if ~isempty(picon)
            Pon = wavedet_searchon(picon, seg(max(begwin, picon - tb), picon, n), p.Kpon);
        end
        if ~isempty(picoff)
            Poff = wavedet_searchoff(picoff, seg(picoff, min(picoff + tb, endwin), n), p.Kpoff);
        end
        if isempty(P) || isempty(Pon) || isempty(Poff)
            Pon = []; Poff = []; P = [];
        end
    end
    % No P wave: no type and no scale for this beat.
    if isempty(P)
        Ptipo = NaN;
        n = NaN;
    end
    out.Pon(i) = nan_if_empty(Pon);
    out.Poff(i) = nan_if_empty(Poff);
    out.P(i) = nan_if_empty(P);
    out.Pprima(i) = nan_if_empty(Pprima);
    out.Pscale(i) = nan_if_empty(n);
    out.Ptipo(i) = Ptipo;
end
end

function v = nan_if_empty(x)
% A search that found nothing ([]) is stored as NaN in the per-beat output rows.
if isempty(x)
    v = NaN;
else
    v = x;
end
end

function ind = zc2(w, a, b, m, n)
% Zero crossing between two extrema (at scale m, which equals n here).
ind = wavedet_zerocros(wavedet_seg(w, a, b, m));
if isempty(ind)
    ind = wavedet_zerocros(wavedet_seg(w, a, b, n));
end
end

function [hay, maxpos, minpos, absmax, absmin] = task1(w, begwin, endwin, n, time, i, intervalo, fs, p)
% pwave_task1.m: the extrema at scale n and whether there is a P wave.
% Returns whether there is a P wave in (begwin, endwin], the samples of the largest positive and most negative
% WT extremum ([] where none) and their moduli.

% Largest positive and most negative modulus maximum in the window; the window edge when there is none of a
% sign (as in wavedet_twavef).
mp = begwin + wavedet_modmax(wavedet_seg(w, begwin + 1, endwin, n), 0, +1);
mn = begwin + wavedet_modmax(wavedet_seg(w, begwin + 1, endwin, n), 0, -1);
maxpos = []; maxim = []; minpos = []; minim = [];
if ~isempty(mp)
    [maxim, k] = max(w(mp, n));
    maxpos = mp(k);
end
if ~isempty(mn)
    [minim, k] = min(w(mn, n));
    minpos = mn(k);
end
wb = wavedet_col(w, begwin, n);
we = wavedet_col(w, endwin, n);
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
absmax = abs(maxim);
absmin = abs(minim);
% Detection threshold reference veficaz: the RMS of the WT at scale n over the preceding RR interval (from the
% excerpt's start for its first beat) (pwave_task1.m:37-49). For the first beat the original takes
% sqrt(mean(x).^2) = |mean(x)| instead of the RMS (misplaced parenthesis; fix_p_rms_first_beat). The original's
% "First beat" / "Other ones" labels are swapped, and its always-false test length(intervalo) ~= 2 is dropped here.
first_cond = (intervalo(1) ~= intervalo(2)) || (numel(time) == 1 && intervalo(1) ~= 1);
if first_cond
    if i ~= 1
        x = wavedet_seg(w, time(i - 1), time(i), n);
        veficaz = sqrt(mean(x.^2));
    else
        x = wavedet_seg(w, 1, time(i), n);
        if p.fix_p_rms_first_beat, veficaz = sqrt(mean(x.^2)); else, veficaz = abs(mean(x)); end
    end
else
    if intervalo(1) ~= 1
        x = wavedet_seg(w, time(1), time(2), n); % errors as in MATLAB (time(2) does not exist)
        veficaz = sqrt(mean(x.^2));
    else
        x = wavedet_seg(w, 1, time(1), n);
        if p.fix_p_rms_first_beat, veficaz = sqrt(mean(x.^2)); else, veficaz = abs(mean(x)); end
    end
end
% A P wave: both extrema present, closer than P_peaks_max_sep and both above umbraldetP x RMS.
thr = p.umbraldetP * veficaz;
if isempty(maxpos) || isempty(minpos) || isempty(absmax) || isempty(absmin)
    hay = false;
else
    hay = (abs(maxpos - minpos) < p.P_peaks_max_sep * fs) && (absmax > thr) && (absmin > thr);
end
end
