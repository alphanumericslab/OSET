"""
_pwave - P-wave delineation of wavedet (private): port of pwavef.m and its script pwave_task1.m (ecg-kit
common/wavedet). Sample numbers are 1-based and local to the WT excerpt `w`.

Method (Martinez et al. 2004, sec. II-D.4): the P wave is searched at scale 2^4 (then 2^5) in a window before
the QRS onset, which starts no earlier than the previous beat's T end (or its T peak, QRS end, R peak). There is
a P wave when a positive and a negative WT extremum lie in the window less than P_peaks_max_sep apart and both
exceed umbraldetP times the RMS of the WT over the previous RR interval. Its peak is the zero crossing between
them; a third significant extremum makes it biphasic (with a second peak P'); the onset and end are searched
before the first and after the last extremum with the factors Kpon and Kpoff.

Third-party code: derived from ecg-kit (https://github.com/marianux/ecg-kit).

Revision History:
    2002-2012: MATLAB (wavedet, ecg-kit)
    2026: Python port (ecg-diagnosis project); migrated to OSET with method help and in-code comments

Authors:
    Juan Pablo Martinez, Rute Almeida, Salvador Olmos, Ana Paula Rocha, Pablo Laguna (wavedet)
    Mariano Llamedo Soria, Andres Demski (ecg-kit)
    Reza Sameni, 2026: Python port and migration to OSET

References:
    Martinez JP, Almeida R, Olmos S, Rocha AP, Laguna P. A wavelet-based ECG delineator: evaluation
    on standard databases. IEEE Trans Biomed Eng 2004;51(4):570-581. doi:10.1109/TBME.2003.821031
    Demski A, Llamedo Soria M. ecg-kit: a Matlab toolbox for cardiovascular signal processing. J Open
    Res Softw 2016;4:e8. doi:10.5334/jors.86

Licence:
    GPL-2.0 (the licence of ecg-kit; full text in the LICENSE file of the oset-wavedet package,
    third_party/wavedet/LICENSE).

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from __future__ import annotations

import math

import numpy as np

from ._mat import E, col, mmax, modmax, mround, searchoff, searchon, seg, zerocros

NAN = float("nan")
#: Hz: the original's constants in samples are for this rate (fix_sample_constants_fs scales them to fs)
SAMPLE_CONSTANTS_FS_HZ = 250.0


def _task1(w, begwin, endwin, n, time, i, intervalo, fs, p):
    """pwave_task1.m: the extrema at scale n and whether there is a P wave.

    Returns (hay, maxpos, minpos, absmax, absmin): whether there is a P wave in (begwin, endwin], the samples of
    the largest positive and most negative WT extremum ([] where none) and their moduli.
    """
    # Largest positive and most negative modulus maximum in the window; the window edge when there is none of a
    # sign (as _twave._extrema).
    mp = begwin + modmax(seg(w, begwin + 1, endwin, n), 0, +1)  # 1-based index within w(begwin+1:endwin)
    mn = begwin + modmax(seg(w, begwin + 1, endwin, n), 0, -1)
    maxpos = maxim = minpos = minim = E
    if mp.size:
        v = w[mp - 1, n - 1]  # 1-based sample and scale
        k = int(np.argmax(v))
        maxpos, maxim = int(mp[k]), float(v[k])
    if mn.size:
        v = w[mn - 1, n - 1]
        k = int(np.argmin(v))
        minpos, minim = int(mn[k]), float(v[k])
    wb, we = col(w, begwin, n), col(w, endwin, n)
    if maxpos is None:
        if wb >= we and wb > 0:
            maxpos, maxim = begwin, wb
        elif we >= wb and we > 0:
            maxpos, maxim = endwin, we
    if minpos is None:
        if wb <= we and wb < 0:
            minpos, minim = begwin, wb
        elif we <= wb and we < 0:
            minpos, minim = endwin, we
    absmax = None if maxim is None else abs(maxim)
    absmin = None if minim is None else abs(minim)
    # Detection reference veficaz (pwave_task1.m:37-49): the RMS of the WT over the previous RR interval, or from
    # the excerpt start for its first beat. For the first beat the original takes sqrt(mean(x).^2) = |mean(x)|
    # instead of the RMS (misplaced parenthesis; fix_p_rms_first_beat restores the RMS). The original's
    # "First beat" / "Other ones" labels are swapped, and its always-false test length(intervalo) ~= 2 is dropped.
    first_cond = (intervalo[0] != intervalo[1]) or (len(time) == 1 and intervalo[0] != 1)
    if first_cond:
        if i != 0:
            x = seg(w, time[i - 1], time[i], n)  # the previous RR interval
            veficaz = math.sqrt(np.mean(x ** 2))
        else:
            x = seg(w, 1, time[i], n)  # first beat: from the excerpt start
            veficaz = math.sqrt(np.mean(x ** 2)) if p["fix_p_rms_first_beat"] else abs(np.mean(x))
    else:
        if intervalo[0] != 1:
            x = seg(w, time[0], time[1], n)  # unreachable (one beat with intervalo(1) == 1 here); kept as the original
            veficaz = math.sqrt(np.mean(x ** 2))
        else:
            x = seg(w, 1, time[0], n)
            veficaz = math.sqrt(np.mean(x ** 2)) if p["fix_p_rms_first_beat"] else abs(np.mean(x))
    # A P wave: both extrema present, closer than P_peaks_max_sep and both above umbraldetP x RMS.
    thr = p["umbraldetP"] * veficaz
    if maxpos is None or minpos is None or absmax is None or absmin is None:
        hay = False
    else:
        hay = (abs(maxpos - minpos) < p["P_peaks_max_sep"] * fs) and (absmax > thr) and (absmin > thr)
    return hay, maxpos, minpos, absmax, absmin


def pwavef(w, time, intervalo, pos, samp1, ultimo_anot, fs, p):
    """Delineate the P wave of each beat (pwavef.m).

    time: 1-based local R samples; intervalo: [first, last] 1-based beat numbers of the excerpt;
    pos: the lead's global position dict (1-based global samples, arrays over all beats) read for
    QRSon of the beat and Toff/T/QRSoff/qrs of the previous beat; samp1: global sample of w's first
    row; ultimo_anot: the last annotation of the previous excerpt (global); fs: Hz; p: the params.
    Returns a dict of lists, one value per beat (1-based local samples, NaN where not found): Pon, P, Poff,
    Pprima, Pscale (the WT scale of the detection, 4 or 5) and Ptipo (1 upright, 0 inverted, 4 biphasic +/-,
    5 biphasic -/+).
    """
    f = fs
    umbralsig = p["umbralsig"]
    two = 2.0 * f / SAMPLE_CONSTANTS_FS_HZ if p["fix_sample_constants_fs"] else 2.0
    out = {k: [] for k in ("Pon", "P", "Poff", "Pprima", "Pscale", "Ptipo")}
    nb = len(time)
    ua = ultimo_anot - samp1 + 1       # local to the excerpt (pwavef.m); read at the first beat only
    n = None
    Ptipo = NAN
    for i in range(nb):
        g = i + intervalo[0]  # 1-based global beat number of this beat (i is 0-based)
        P = picon = picoff = Pon = Poff = Pprima = E
        maxapos = minapos = minppos = maxppos = E
        # Reference: the beat's QRS onset when found before the R peak, else finvent_tol_P before the R peak.
        qon = pos["QRSon"][g - 1]  # 1-based beat number to 0-based index
        if not math.isnan(qon) and (qon - samp1 + 1) < time[i]:
            qrson = qon - samp1 + 1  # global to local sample
        else:
            qrson = time[i] - mround(p["finvent_tol_P"] * f)
        # Window start: inivent_tol_P before the reference, but not before the previous beat's last mark (T end,
        # else T peak, else QRS end, else R peak).
        inivent = mround(p["inivent_tol_P"] * f)
        # The original (pwavef.m:107) reads the previous beat's marks only when its number is > 1, so the second
        # beat ignores the first; fix_p_prev_beat_guard reads them for every previous beat.
        gprev = g - 1
        if (gprev >= 1) if p["fix_p_prev_beat_guard"] else (gprev > 1):
            for key in ("Toff", "T", "QRSoff"):
                v = pos[key][gprev - 1]
                if not math.isnan(v):
                    inivent = min(inivent, qrson - (v - samp1 + 1))
                    break
            else:
                inivent = min(inivent, mround(qrson - (pos["qrs"][gprev - 1] - samp1 + 1)))
        # Window end finvent_tol_P before the reference; the first beat's window also starts after the last
        # annotation of the previous excerpt.
        finvent = mround(p["finvent_tol_P"] * f)
        if i == 0 and ua >= 1:
            begwin = mround(mmax(1, qrson - inivent + 1, ua + 1))
        else:
            begwin = mround(mmax(1, qrson - inivent + 1))
        endwin = mround(max(1, qrson - finvent + 1))  # not before the excerpt's first sample
        begwin, endwin = int(begwin), int(endwin)
        # Detection only in a window at least min_vent_P long.
        hay = False
        if endwin - begwin >= p["min_vent_P"] * f:
            n = 4                       # WT scale 4 first (pwavef.m)
            hay, maxpos, minpos, absmax, absmin = _task1(w, begwin, endwin, n, time, i, intervalo, f, p)
            if not hay:
                n = 5                   # ... then scale 5
                hay, maxpos, minpos, absmax, absmin = _task1(w, begwin, endwin, n, time, i, intervalo, f, p)
        if hay:
            m = n
            # A third extremum, of the sign opposite to the larger one, beyond the larger one (away from the
            # smaller): significant when at least umbralsig times the larger one (a biphasic P wave).
            if absmax > absmin:
                if maxpos < minpos:
                    c = begwin + modmax(seg(w, begwin + 1, maxpos, n), 0, -1)
                    if c.size:
                        v = w[c - 1, n - 1]
                        k = int(np.argmin(v))
                        minapos = int(c[k])
                        if abs(v[k]) < umbralsig * absmax:
                            minapos = E
                else:
                    c = maxpos + modmax(seg(w, maxpos + 1, endwin, n), 0, -1)
                    if c.size:
                        v = w[c - 1, n - 1]
                        k = int(np.argmin(v))
                        minppos = int(c[k])
                        if abs(v[k]) < umbralsig * absmax:
                            minppos = E
            else:
                if minpos < maxpos:
                    c = begwin + modmax(seg(w, begwin + 1, minpos, n), 0, 1)
                    if c.size:
                        v = w[c - 1, n - 1]
                        k = int(np.argmax(v))
                        maxapos = int(c[k])
                        if abs(v[k]) < umbralsig * absmin:
                            maxapos = E
                else:
                    c = minpos + modmax(seg(w, minpos + 1, endwin, n), 0, 1)
                    if c.size:
                        v = w[c - 1, n - 1]
                        k = int(np.argmax(v))
                        maxppos = int(c[k])
                        if abs(v[k]) < umbralsig * absmin:
                            maxppos = E

            # Zero crossing between two extrema (at scale m, which equals n here).
            def zc(a, b):
                ind = zerocros(seg(w, a, b, m))
                if ind is None:
                    ind = zerocros(seg(w, a, b, n))
                return ind

            # Monophasic: upright (1) when the positive slope comes first, inverted (0) otherwise; the peak is
            # the zero crossing between the two extrema, more than 2 samples apart (2 fs/250 with the fix).
            if maxapos is None and minapos is None and maxppos is None and minppos is None:
                if maxpos < minpos:
                    Ptipo = 1
                    if minpos - maxpos > two:
                        ind = zc(maxpos, minpos)
                        P = None if ind is None else maxpos + ind - 1  # zerocros is 1-based in w(maxpos:minpos)
                        picon, picoff = maxpos, minpos
                else:
                    Ptipo = 0
                    if maxpos - minpos > two:
                        ind = zc(minpos, maxpos)
                        P = None if ind is None else minpos + ind - 1
                        picon, picoff = minpos, maxpos
            # Biphasic (4 +/-, 5 -/+): P and P' are the zero crossings between the three sorted extrema.
            else:
                if maxapos is not None or maxppos is not None:
                    Ptipo = 4           # P wave type label (pwavef.m)
                    extra = sorted(x for x in (minpos, maxpos, maxapos, maxppos) if x is not None)
                else:
                    Ptipo = 5           # P wave type label (pwavef.m)
                    extra = sorted(x for x in (minpos, maxpos, minapos, minppos) if x is not None)
                if extra[1] - extra[0] > two:
                    ind = zc(extra[0], extra[1])
                    P = None if ind is None else extra[0] + ind - 1
                    picon = extra[0]
                if extra[2] - extra[1] > two:
                    ind = zc(extra[1], extra[2])
                    Pprima = None if ind is None else extra[1] + ind - 1
                    picoff = extra[2]
            # Onset and end within P_bound_tol of the outer extrema (the end inside the window). A P wave needs its
            # peak, onset and end: otherwise all three are dropped.
            tb = mround(p["P_bound_tol"] * f)
            if picon is not None:
                Pon = searchon(picon, seg(w, max(begwin, picon - tb), picon, n), p["Kpon"])  # not before the window
            if picoff is not None:
                Poff = searchoff(picoff, seg(w, picoff, min(picoff + tb, endwin), n), p["Kpoff"])
            if P is None:
                Pon = Poff = P = E
            if Pon is None or Poff is None:
                Pon = Poff = P = E
        # No P wave: no type and no scale for this beat.
        if P is None:
            Ptipo = NAN
            n = NAN
        out["Pon"].append(NAN if Pon is None else float(Pon))
        out["Poff"].append(NAN if Poff is None else float(Poff))
        out["P"].append(NAN if P is None else float(P))
        out["Pprima"].append(NAN if Pprima is None else float(Pprima))
        out["Pscale"].append(NAN if n is None else float(n))
        out["Ptipo"].append(float(Ptipo))
    return out
