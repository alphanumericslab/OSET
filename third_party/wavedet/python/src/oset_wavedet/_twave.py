"""
_twave - T-wave delineation of wavedet (private): port of twavef.m and its script t5.m (ecg-kit
common/wavedet). Sample numbers are 1-based and local to the WT excerpt `w`.

Method (Martinez et al. 2004, sec. II-D.3): the T wave is searched at scale 2^4 in a window after the QRS whose
start and end depend on the averaged RR interval. There is a T wave when the largest WT maximum or minimum in the
window exceeds umbraldetT times the RMS of the WT over the RR interval; otherwise the search is repeated at
scale 2^5 (t5.m). The significant extrema before and after the largest one classify the wave (normal, inverted,
upwards or downwards only, biphasic); its peak (and the second peak T' of a biphasic wave) is a zero crossing of
the WT between two extrema, and the onset and end are searched before the first and after the last extremum
with the factors Kton and Ktoff (searchon, searchoff).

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

from ._mat import (
    E,
    add,
    col,
    gt,
    lt,
    m_or,
    mabs,
    mmax,
    mmin,
    modmax,
    mround,
    picant,
    searchoff,
    searchon,
    seg,
    sub,
    truth,
    vmax,
    vmin,
    zerocros,
)

NAN = float("nan")
#: Hz: the original's constants in samples are for this rate (fix_sample_constants_fs scales them to fs)
SAMPLE_CONSTANTS_FS_HZ = 250.0


def _extrema(w, begwin, endwin, sc):
    """The largest positive maximum and most negative minimum in (begwin, endwin] (twavef.m:205-229).

    Returns (maxpos, maxim, minpos, minim): sample numbers and WT values at scale sc, [] where none.
    """
    # Modulus maxima of each sign inside the window.
    mp = begwin + modmax(seg(w, begwin + 1, endwin, sc), 0, +1)  # 1-based index within w(begwin+1:endwin)
    np_ = begwin + modmax(seg(w, begwin + 1, endwin, sc), 0, -1)
    maxpos = maxim = minpos = minim = E
    if mp.size:
        v = w[mp - 1, sc - 1]  # 1-based sample and scale
        k = int(np.argmax(v))
        maxpos, maxim = int(mp[k]), float(v[k])
    if np_.size:
        v = w[np_ - 1, sc - 1]
        k = int(np.argmin(v))
        minpos, minim = int(np_[k]), float(v[k])
    # No interior extremum of a sign (the WT is monotonic there): the window edge with the larger value of that
    # sign is taken instead.
    wb, we = col(w, begwin, sc), col(w, endwin, sc)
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
    return maxpos, maxim, minpos, minim


def _classify(w, begwin, endwin, maxpos, minpos, absmax, absmin, sc, zc, zc2, f, p, t5):
    """The T-wave classification of twavef.m:251-471 (t5=False) or t5.m:7-221 (t5=True).

    sc: the scale of the extrema; zc: the zero-crossing scale; zc2: the fallback zero-crossing scale
    (scale itself in twavef.m, scalezerocros2 in t5.m; the only-upwards branch of t5.m falls back to sc).
    Returns T, Tprima, picon, picoff, tipoT.

    The larger of the two extrema in modulus is the main slope. A secondary extremum of the opposite sign
    before (after) it counts when it exceeds umbralsig times the main one and lies within Tmax_Tmin_time_min of
    it; when both count, the smaller is kept only if it exceeds Tmax_Tmin_bifasic times that threshold (a
    biphasic wave). The two extrema around a peak must be more than 2 samples apart (2 fs/250 with
    fix_sample_constants_fs). picon/picoff are the extrema from which the onset and end are searched.
    """
    umbralsig = p["umbralsig"]
    tmin = p["Tmax_Tmin_time_min"] * f
    bif = p["Tmax_Tmin_bifasic"]
    two = 2.0 * f / SAMPLE_CONSTANTS_FS_HZ if p["fix_sample_constants_fs"] else 2.0
    fix_t5 = t5 and p["fix_t5_tprima"]
    T = Tprima = picon = picoff = tipoT = E

    # First zero crossing of the WT at scale s in [a, b], counted from b backwards when flip (1-based offset).
    def wz(a, b, s, flip):
        x = seg(w, a, b, s)
        return zerocros(x[::-1] if flip else x)

    # The larger extremum in modulus sets the main slope (twavef.m:252); with only one extremum present, its branch.
    if absmin is None or (absmax is not None and absmax >= absmin):
        # Main slope positive: the nearest negative extremum before it (minapos) and after it (minppos), or the
        # window edge when the WT is negative there.
        minapos = add(begwin, vmax(modmax(seg(w, begwin + 1, maxpos - 1, sc), 0, -1)))
        if minapos is None and maxpos != begwin and col(w, begwin, sc) < 0:
            minapos = begwin
        minppos = add(maxpos, vmin(modmax(seg(w, maxpos + 1, endwin, sc), 0, -1)))
        if minppos is None and maxpos != endwin and col(w, endwin, sc) < 0:
            minppos = endwin
        # Significance (umbralsig), distance (Tmax_Tmin_time_min) and, when both remain, the biphasic test.
        mina = mabs(col(w, minapos, sc) if minapos is not None else None)
        minp = mabs(col(w, minppos, sc) if minppos is not None else None)
        if truth(lt(mina, umbralsig * absmax)) or truth(gt(sub(maxpos, minapos), tmin)):
            mina = E
        if truth(lt(minp, umbralsig * absmax)) or truth(gt(sub(minppos, maxpos), tmin)):
            minp = E
        if mina is not None and minp is not None and not math.isnan(mina) and not math.isnan(minp):
            if mina >= minp and minp < umbralsig * absmax * bif:
                minp = E
            elif minp > mina and mina < umbralsig * absmax * bif:
                mina = E
        if mina is None:
            if minp is None:
                tipoT = 2  # only upwards
                # Peak at the zero crossing before the positive maximum; with no such extremum, the WT peak before
                # it in the window.
                if truth(gt(sub(maxpos, minapos), two)):
                    ind = wz(minapos, maxpos, zc, True)
                    if t5 and ind is None:
                        # t5.m:49 falls back to the zero crossing at scale2 (the scale of this search, sc), not
                        # at scalezerocros2 as the other branches do
                        ind = wz(minapos, maxpos, sc, True)
                    T = sub(maxpos, sub(ind, 1))  # flipped window: index ind is maxpos - ind + 1
                    picoff = maxpos
                elif minapos is None:
                    T = picant(seg(w, begwin, maxpos, sc), maxpos)
                    picoff = maxpos if T is not None else E
            else:
                tipoT = 0  # normal
                if minppos - maxpos > two:
                    ind = wz(maxpos, minppos, zc, False)
                    if ind is None:
                        ind = wz(maxpos, minppos, zc2, False)
                    T = add(maxpos, sub(ind, 1))
                    picon, picoff = maxpos, minppos
        else:
            if minp is None:
                tipoT = 1  # inverted
                if maxpos - minapos > two:
                    ind = wz(minapos, maxpos, zc, False)
                    if ind is None:
                        ind = wz(minapos, maxpos, zc2, False)
                    T = add(minapos, sub(ind, 1))
                    picon, picoff = minapos, maxpos
            else:
                tipoT = 5  # biphasic neg-pos
                if maxpos - minapos > two:
                    ind = wz(minapos, maxpos, zc, True)
                    if ind is None:
                        ind = wz(minapos, maxpos, zc2, True)
                    T = sub(maxpos, sub(ind, 1))
                    picon = minapos
                if minppos - maxpos > two:
                    ind = wz(maxpos, minppos, zc, True)
                    if ind is None:
                        # t5.m:106 searches (minapos:maxpos) here (fix_t5_tprima)
                        ind = wz(maxpos, minppos, zc2, True) if (not t5 or fix_t5) else wz(minapos, maxpos, zc2, True)
                    # t5.m:108 Tprima = maxpos + ind - 1 on a flipped window (fix_t5_tprima)
                    Tprima = sub(minppos, sub(ind, 1)) if (not t5 or fix_t5) else add(maxpos, sub(ind, 1))
                    picoff = minppos
    else:
        # Main slope negative: the mirror of the branch above (positive extrema before and after it).
        maxapos = add(begwin, vmax(modmax(seg(w, begwin + 1, minpos - 1, sc), 0, 1)))
        if maxapos is None and minpos != begwin and col(w, begwin, sc) > 0:
            maxapos = begwin
        maxppos = add(minpos, vmin(modmax(seg(w, minpos + 1, endwin, sc), 0, 1)))
        if maxppos is None and minpos != endwin and col(w, endwin, sc) > 0:
            maxppos = endwin
        maxa = mabs(col(w, maxapos, sc) if maxapos is not None else None)
        maxp = mabs(col(w, maxppos, sc) if maxppos is not None else None)
        if truth(lt(maxa, umbralsig * absmin)) or truth(gt(sub(minpos, maxapos), tmin)):
            maxa = E
        if truth(lt(maxp, umbralsig * absmin)) or truth(gt(sub(maxppos, minpos), tmin)):
            maxp = E
        if maxa is not None and maxp is not None and not math.isnan(maxa) and not math.isnan(maxp):
            if maxa >= maxp and maxp < umbralsig * absmin * bif:
                maxp = E
            elif maxp > maxa and maxa < umbralsig * absmin * bif:
                maxa = E
        if maxa is None:
            if maxp is None:
                tipoT = 3  # only downwards
                if truth(gt(sub(minpos, maxapos), two)):
                    ind = wz(maxapos, minpos, zc, True)
                    if ind is None:
                        ind = wz(maxapos, minpos, zc2, True)
                    T = sub(minpos, sub(ind, 1))
                    picoff = minpos
                elif maxapos is None:
                    T = picant(seg(w, begwin, minpos, sc), minpos)
                    if T is not None:
                        # t5.m:161 takes maxpos (fix_t5_tprima)
                        picoff = maxpos if (t5 and not fix_t5) else minpos
                    else:
                        picoff = E
            else:
                tipoT = 1  # inverted
                if maxppos - minpos > two:
                    ind = wz(minpos, maxppos, zc, False)
                    if ind is None:
                        ind = wz(minpos, maxppos, zc2, False)
                    T = add(minpos, sub(ind, 1))
                    picon, picoff = minpos, maxppos
        else:
            if maxp is None:
                tipoT = 0  # normal
                if minpos - maxapos > two:
                    ind = wz(maxapos, minpos, zc, False)
                    if ind is None:
                        ind = wz(maxapos, minpos, zc2, False)
                    T = add(maxapos, sub(ind, 1))
                    picon, picoff = maxapos, minpos
            else:
                tipoT = 4  # biphasic pos-neg
                if minpos - maxapos > two:
                    ind = wz(maxapos, minpos, zc, True)
                    if ind is None:
                        ind = wz(maxapos, minpos, zc2, True)
                    T = sub(minpos, sub(ind, 1))
                    picon = maxapos
                if maxppos - minpos > two:
                    ind = wz(minpos, maxppos, zc, True)
                    if ind is None:
                        # t5.m:212 searches (minpos:maxpos) here (fix_t5_tprima)
                        ind = wz(minpos, maxppos, zc2, True) if (not t5 or fix_t5) else wz(minpos, maxpos, zc2, True)
                    # t5.m:214 Tprima = minpos + ind - 1 on a flipped window (fix_t5_tprima)
                    Tprima = sub(maxppos, sub(ind, 1)) if (not t5 or fix_t5) else add(minpos, sub(ind, 1))
                    picoff = maxppos
    return T, Tprima, picon, picoff, tipoT


def twavef(w, time, S_loc, QRSoff_loc, qrs_all, fs, p):
    """Delineate the T wave of each beat (twavef.m).

    time: 1-based local R samples of the excerpt's beats; S_loc, QRSoff_loc: the beats' S wave and
    QRS end (local samples, NaN if absent); qrs_all: all R samples of the record (global; used only
    when the excerpt has one beat, twavef.m:115-120); fs: Hz; p: the params. Returns a dict of lists, one
    value per beat (1-based local samples, NaN where not found): Ton, T, Tprima, Toff, Ttipo (0 normal,
    1 inverted, 2 upwards only, 3 downwards only, 4 biphasic pos-neg, 5 biphasic neg-pos) and Tscale.

    rrant_mintol and rrant_maxtol act both as RR bounds in seconds and, in the RR averaging, as the ratio band
    of an accepted RR to the running average, exactly as in twavef.m (lines 124-126 and 148).
    """
    f = fs
    N = w.shape[0]
    # Scales of the first and second search and of their zero crossings (twavef.m, t5.m).
    scale, scale2 = p["scale"], p["scale2"]
    zc1, zc2 = p["scalezerocros"], p["scalezerocros2"]
    umbraldetT = p["umbraldetT"]
    mintol, maxtol = p["rrant_mintol"], p["rrant_maxtol"]
    avg = p["rrant_average"]
    nb = len(time)
    aux = None
    # Initial RR (samples): the first RR of the excerpt, else the last RR of the record, else 1 s.
    if nb > 1:
        rrant = time[1] - time[0]
    else:
        q = np.asarray(qrs_all, dtype=float)
        aux = np.nonzero(q != 0)[0]  # nonzero R peaks only (twavef.m:115)
        rrant = q[aux[-1]] - q[aux[-2]] if aux.size > 1 else f  # the record's last RR
    if rrant < mintol * f or rrant > maxtol * f:
        if p["fix_rrant_clamp"]:
            # Clamp into [rrant_mintol, rrant_maxtol] s; the original (twavef.m:126) resets every out-of-range RR,
            # a too-long one included, to rrant_mintol (the else branch).
            rrant = min(max(rrant, mintol * f), maxtol * f)
        else:
            rrant = mintol * f
    out = {k: [] for k in ("Ton", "T", "Tprima", "Toff", "Ttipo", "Tscale")}
    for i in range(nb):
        ti = time[i]
        # Exponentially averaged RR, updated only with an RR within [mintol, maxtol] times the average.
        if i > 0 and (maxtol * rrant > ti - time[i - 1]) and (ti - time[i - 1] > mintol * rrant):
            rrmed = avg[0] * rrant + avg[1] * (ti - time[i - 1])
        else:
            rrmed = rrant
        rrant = rrmed
        # Window start: inivent_tol after the R peak, at least inivent_tol_S after the S wave, after the QRS end.
        inivent = mround(p["inivent_tol"] * f)
        inivent = mmax(inivent, S_loc[i] - ti + mround(p["inivent_tol_S"] * f))
        # Window end: finvent_max after the R peak for an RR up to 1 s (and a regular next RR), else finvent_max
        # times the averaged RR; at least min(finvent_rr_frac x RR, finvent_tol) before the next R peak.
        last = i == nb - 1
        if rrmed <= f and not last and (maxtol * rrant > time[i + 1] - ti) and (time[i + 1] - ti > mintol * rrant):
            finvent = mround(p["finvent_max"] * f)
        else:
            finvent = mround(rrmed * p["finvent_max"])
        if not last:
            rr = time[i + 1] - ti
            finvent = min(finvent, rr - min(mround(rr * p["finvent_rr_frac"]), mround(p["finvent_tol"] * f)))
        # Last beat of the excerpt: the previous RR (or the record's last RR) stands in for the next one.
        elif i != 0:
            finvent = min(finvent, ti - time[i - 1] - mround(p["finvent_tol"] * f))
        elif aux is not None and aux.size > 1:
            q = np.asarray(qrs_all, dtype=float)
            finvent = min(finvent, q[aux[-1]] - q[aux[-2]] - mround(p["finvent_tol"] * f))  # the record's last RR
        begwin = mmin(mmax(inivent + ti, QRSoff_loc[i] + 1), N)  # at most the excerpt's last row
        endwin = max(1, min(finvent + ti, N))  # inside the excerpt
        begwin, endwin = int(begwin), int(endwin)

        T = Tprima = picon = picoff = Ton = Toff = tipoT = E
        used_scale = scale
        # Detection at scale 4: an extremum above umbraldetT x RMS of the WT from this R peak to the next one
        # (to the excerpt end for the last beat), in a window at least min_vent long.
        maxpos, maxim, minpos, minim = _extrema(w, begwin, endwin, scale)
        absmax, absmin = mabs(maxim), mabs(minim)
        xs = seg(w, ti, time[i + 1], scale) if not last else seg(w, ti, N, scale)
        veficaz = math.sqrt(np.mean(xs ** 2)) if xs.size else NAN  # empty range: no RMS
        hay = m_or(gt(absmax, umbraldetT * veficaz), gt(absmin, umbraldetT * veficaz))
        hay = False if hay is None else hay  # [] (no extremum): no T wave
        if endwin - begwin < p["min_vent"] * f:
            hay = False
        if hay:
            T, Tprima, picon, picoff, tipoT = _classify(w, begwin, endwin, maxpos, minpos, absmax, absmin,
                                                        scale, zc1, scale, f, p, t5=False)
            sc = scale
        else:
            # No T wave at scale 4: the same detection at scale 5 (t5.m).
            maxpos, maxim, minpos, minim = _extrema(w, begwin, endwin, scale2)
            absmax, absmin = mabs(maxim), mabs(minim)
            xs = seg(w, ti, time[i + 1], scale2) if not last else seg(w, ti, N, scale2)
            veficaz = math.sqrt(np.mean(xs ** 2)) if xs.size else NAN
            hay2 = m_or(gt(absmax, umbraldetT * veficaz), gt(absmin, umbraldetT * veficaz))
            if endwin - begwin < p["min_vent"] * f:
                hay2 = False
            sc = None
            if truth(hay2):
                T, Tprima, picon, picoff, tipoT = _classify(w, begwin, endwin, maxpos, minpos, absmax, absmin,
                                                            scale2, zc1, zc2, f, p, t5=True)
                sc = scale2
                used_scale = scale2
        # Onset and end within T_bound_tol of the outer extrema, at the scale of the detection; the end is kept
        # inside the window.
        if sc is not None:
            tb = mround(p["T_bound_tol"] * f)
            if picon is not None:
                Ton = searchon(picon, seg(w, max(begwin, picon - tb), picon, sc), p["Kton"])
            if picoff is not None:
                Toff = searchoff(picoff, seg(w, picoff, min(N, picoff + tb), sc), p["Ktoff"])
                if truth(gt(Toff, endwin)):
                    Toff = endwin
        out["Ton"].append(NAN if Ton is None else float(Ton))
        out["Toff"].append(NAN if Toff is None else float(Toff))
        out["T"].append(NAN if T is None else float(T))
        out["Tprima"].append(NAN if Tprima is None else float(Tprima))
        out["Ttipo"].append(NAN if tipoT is None else float(tipoT))
        # twavef.m:551 always reports `scale` (fix_tscale)
        out["Tscale"].append(float(used_scale if p["fix_tscale"] else scale))
    return out
