"""
ecg_delineate_wavedet - Wavelet-based ECG delineator (wavedet) with given R peaks: P-wave, QRS and
T-wave onsets, peaks and ends per lead, and the multilead marks of the single-lead rules (SLR).

Method (Martinez et al. 2004): the quadratic-spline wavelet transform (WT) at the dyadic scales 2^1..2^5 is,
at each scale, a smoothed derivative of the ECG, so a wave peak is a zero crossing of the WT between a pair of
modulus maxima of opposite sign, and a wave onset or end is where the WT modulus falls below a fraction of the
modulus maximum next to it (or reaches a local minimum). The QRS is delineated around the given R peaks, the
T wave and the P wave in windows set by the RR interval. Each lead is delineated alone; the multilead marks are
the single-lead rules of ecg-kit (SLR.m; Laguna et al. 1994, Almeida et al. 2009): a peak is the median over the
leads, an onset (end) is the earliest (latest) lead mark that `slr_k` other leads confirm within a tolerance.
Not the reference design: the reference design and implementation of wavedet are those of its authors and of
ecg-kit (https://github.com/marianux/ecg-kit). This is a reimplementation for OSET inspired by the ecg-kit code
and the authors' published papers, made for OSET's own comparisons (the 12-lead delineation fusion and the
delineation benchmarks); it is not a standard or reference implementation of wavedet,
and results obtained with it are those of this reimplementation, not of wavedet.

The port follows the MATLAB code line by line (MATLAB file:line in the comments); the corrections made for OSET's
comparisons are each behind a param (the fix_* entries of DEFAULTS; params={'faithful': True} restores the
original behaviour).

Not ported: the internal QRS detector of wavedet (the R peaks are given); the 3-lead spatial-loop mode, which
wavedet_3D.m cannot reach in ecg-kit 1.0 (it reads the signal with linear indexing, wavedet_3D.m:1078); the online
filter design of qs_filter_design.m for rates with no cached bank (replaced by the 'general' filter bank).

Revision History:
    2002-2012: wavedet.m / wavedet_3D.m (MATLAB; Martinez, Almeida et al.), packaged in ecg-kit 1.0
               (Llamedo Soria, physionet.org/content/ecgkit/1.0)
    2026: Python port (ecg-diagnosis project), with the fixes listed at DEFAULTS (one comment per fix_* flag);
          the `slr_leads` param (the leads that enter the multilead rules, also used for the fallback lead).
    2026: Migration to OSET. Input checks: an nsamp shorter than the excerpt overlap raises ValueError naming the
          minimum (the start went negative and the excerpt was empty); an unknown filter_bank, and 'qspfilt5' at a
          rate it does not support, raise ValueError (no silent fallback; 'auto' unchanged). A T window with one
          WT extremum takes that extremum's branch (twavef.m:252; it raised a TypeError). The P window's
          last-annotation offset is made local once per excerpt (no effect on the results).
    2026: moved from oset.ecg.delineation (ecg_delineate_wavedet.py and _wavedet/) to the package
          oset_wavedet in third_party/wavedet/ (kept under GPL-2.0, optional extra of OSET); the code
          is unchanged.

Authors:
    Juan Pablo Martinez, Rute Almeida, Salvador Olmos, Ana Paula Rocha, Pablo Laguna (wavedet)
    Mariano Llamedo Soria, Andres Demski (ecg-kit: packaging, wavedet_interface, qs_filter_design)
    Reza Sameni, 2026: Python implementation and migration to OSET

References:
    Martinez JP, Almeida R, Olmos S, Rocha AP, Laguna P. A wavelet-based ECG delineator: evaluation
    on standard databases. IEEE Trans Biomed Eng 2004;51(4):570-581. doi:10.1109/TBME.2003.821031
    Almeida R, Martinez JP, Rocha AP, Laguna P. Multilead ECG delineation using spatially projected
    leads from wavelet transform loops. IEEE Trans Biomed Eng 2009;56(8):1996-2005.
    doi:10.1109/TBME.2009.2021658
    Demski A, Llamedo Soria M. ecg-kit: a Matlab toolbox for cardiovascular signal processing. J Open
    Res Softw 2016;4:e8. doi:10.5334/jors.86
    Laguna P, Jane R, Caminal P. Automatic detection of wave boundaries in multilead ECG signals:
    validation with the CSE database. Comput Biomed Res 1994;27(1):45-60 (the single-lead rules).

Licence:
    GPL-2.0. Derived from ecg-kit (https://github.com/marianux/ecg-kit), whose licence is the GNU General
    Public License v2.0 (full text: the LICENSE file of the oset-wavedet package, third_party/wavedet/LICENSE);
    this port is a derivative work under the same licence and keeps the attribution above. It is kept in
    third_party/wavedet/ under that licence, apart from OSET (an optional extra: pip install ./third_party/wavedet/python),
    and is called from OSET through oset.ecg.delineation.ecg_delineate_wavedet.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from __future__ import annotations

import numpy as np

from ._lead import FIELDS, edge_pad, filter_path, wavedet_lead
from ._mat import MatlabError
from ._slr import MARKS, interface_rules, order_rules, slr

# Parameters. Times in seconds unless stated. The thresholds and windows are the defaults coded in qrswavef.m,
# twavef.m, pwavef.m and SLR.m (identical to common/wavedet/Wavedet_Conf_Default.mat). A threshold factor K sets
# the onset or end where |WT| falls below 1/K of the modulus maximum next to it (Martinez et al. 2004, sec. II-D.2
# and Appendix, eqs. (A.9)-(A.14)).
DEFAULTS = {
    # Filter bank and excerpts (wavedet_3D.m).
    "filter_bank": "auto",        # 'auto': qspfilt5 at 200/250/360/500/1000 Hz, else the cached ecg-kit bank ('mat',
                                  # 100/125/128/180/256/257/333 Hz), else 'general' (sinc resampling of the 250 Hz bank)
    "nsamp": 0,                   # samples per WT excerpt; 0: 2^16/250*fs (wavedet_3D.m:819)
    # QRS (qrswavef.m:62-169).
    "Kron": 20,                   # onset threshold factor when the first wave is R or S
    #                               paper Appendix eq. (A.9): xi_QRSon 0.05, first slope > 0 (R wave first)
    "Kroff": 14,                  # end threshold factor when the last wave is R or R'
    #                               paper Appendix eq. (A.10): xi_QRSend 0.71 (misprint for 0.071), last slope < 0
    #                               (fall of R); ecg-kit uses 1/14 = 0.071
    "Kq": 15,                     # onset threshold factor when the first wave is Q
    #                               paper Appendix eq. (A.9): xi_QRSon 0.07, first slope < 0 (Q wave); ecg-kit uses
    #                               1/15 = 0.067
    "Ks": 8,                      # end threshold factor when the last wave is S
    #                               paper Appendix eq. (A.10): xi_QRSend 0.125, last slope > 0 (return from S)
    "umbral": 0.2,                # relative threshold of the farther peaks paa/ppp (x max|W2| near the R peak)
    "umbral1p": 0.09,             # relative threshold of the peak after the first zero after the QRS
    #                               paper Appendix eq. (A.6): gamma_QRSpost 0.09 x max|W2| in the QRS search window
    "umbral1a": 0.06,             # relative threshold of the peak before the first zero before the QRS
    #                               paper Appendix eq. (A.5): gamma_QRSpre 0.06 x max|W2| in the QRS search window
    "umbral2a": 0.15,             # relative threshold of the second peak before the QRS
    "umbral2p": 0.18,             # relative threshold of the second peak after the QRS
    "QRS_window": 0.1,            # half window around the R peak for the main WT peaks
    "QRS_wtol_paa": 0.07,         # search window for the peak before pa
    "QRS_wtol_za": 0.08,          # search window for the zero before pa
    "QRS_wtol_pantza": 0.08,      # search window for the peak before za (and for zaa, the peak before zaa)
    "QRS_wtol_ppp": 0.13,         # search window for the peak after pp
    "QRS_wtol_zp": 0.13,          # search window for the zero after pp (and zpp)
    "QRS_wtol_ppostzp": 0.08,     # search window for the peak after zp (and after zpp)
    "farza": 0.16,                # max time between za and the R peak
    "farzaa": 0.16,               # max time between zaa and za
    "farzp": 0.16,                # max time between the R peak and zp
    "farzpp": 0.16,               # max time between zp and zpp
    "QRSon_window": 0.08,         # search window of the QRS onset before its WT peak
    "QRSoff_window": 0.08,        # search window of the QRS end after its WT peak
    "firstwaverestriction": 0.12,  # max time from the QRS onset to the R peak
    "Qwaverestriction": 0.05,     # max time from the QRS onset to the Q wave
    "Rwaverestriction": 0.08,     # max time from the QRS onset to the R wave (when it is the first wave)
    "Rprimarestriction1": 0.12,   # max time from the R peak to the QRS end (when R' is the last wave)
    "Rprimarestriction2": 0.05,   # max time from R' to the QRS end
    "Srestriction1": 0.27,        # max time from the R peak to the QRS end (when S is the last wave)
    "Srestriction2": 0.15,        # max time from S to the QRS end
    # T wave (twavef.m:25-84).
    "Kton": 4,                    # T onset threshold factor
    #                               paper Appendix eq. (A.11): xi_Ton 0.25
    "Ktoff": 2.5,                 # T end threshold factor
    #                               paper Appendix eq. (A.12): xi_Tend 0.4
    "umbraldetT": 0.25,           # T-wave detection threshold (x RMS of W4 over the RR interval)
    #                               paper Appendix eq. (A.3): eps_T 0.25 x RMS(W4) between two consecutive QRS
    "umbralsig": 0.125,           # (1/8) relative threshold of a significant secondary peak (T and P)
    #                               paper Appendix eqs. (A.7), (A.8): gamma_T, gamma_P 0.125 x max|W4| in sw_T, sw_P
    "rrant_mintol": 0.5,          # min RR (s, and min ratio to the averaged RR) accepted in the averaged RR
    "rrant_maxtol": 1.5,          # max RR (s, and max ratio) accepted in the averaged RR
    "rrant_average": (0.8, 0.2),  # weights of the exponentially averaged RR
    "inivent_tol": 0.1,           # T window start after the R peak
    "inivent_tol_S": 0.05,        # T window start after the S wave
    "finvent_tol": 0.240,         # T window end: margin before the next R peak
    "finvent_max": 0.6,           # T window end after the R peak (s, or x RR when RR > 1 s)
    "scale": 4,                   # WT scale of the T wave
    "scale2": 5,                  # WT scale of the second T-wave search
    "scalezerocros": 3,           # WT scale of the T-peak zero crossing
    "scalezerocros2": 4,          # fallback zero-crossing scale in the second search (t5.m)
    "min_vent": 0.1,              # min T window length
    "Tmax_Tmin_time_min": 0.2,    # max time between the two T-wave WT peaks
    "Tmax_Tmin_bifasic": 2.5,     # ratio factor for a biphasic T wave
    "T_bound_tol": 0.12,          # T onset/end search window
    "finvent_rr_frac": 0.4,       # T window end: at least min(this x RR, finvent_tol) before the next R peak
    #                               (twavef.m; unitless)
    # P wave (pwavef.m:57-81).
    "umbraldetP": 0.02,           # P-wave detection threshold (x RMS of W4/W5 over the previous RR)
    #                               paper Appendix eq. (A.4): eps_P 0.02 x RMS(W4) between two consecutive QRS
    "inivent_tol_P": 0.34,        # P window start before the QRS onset
    "finvent_tol_P": 0.05,        # P window end before the QRS onset
    "Kpon": 2,                    # P onset threshold factor
    #                               paper Appendix eq. (A.13): xi_Pon 0.5
    "Kpoff": 1.1,                 # P end threshold factor
    #                               paper Appendix eq. (A.14): xi_Pend 0.9; ecg-kit uses 1/1.1 = 0.909
    "P_bound_tol": 0.1,           # P onset/end search window
    "min_vent_P": 0.1,            # min P window length
    "P_peaks_max_sep": 0.11,      # s: the two WT extrema of a P wave lie closer than this (pwave_task1.m)
    # Multilead (SLR.m).
    "slr_k": 2,                   # a lead's onset/end is kept when k other leads lie within delta of it (SLR.m:75)
    "refrper": 0.275,             # refractory period between multilead beats (SLR.m:131)
    "slr_min_leads": 3,           # fewest delineated leads for the multilead rules (wavedet_interface.m:124)
    "slr_leads": None,            # row indexes of the leads that enter the multilead rules (None: all delineated
    #                               leads); e.g. the 8 independent leads of a 12-lead ECG, since III, aVR, aVL and
    #                               aVF are combinations of I and II and cannot confirm a mark independently
    # Fixes of the original, each True by default (False reproduces the original): the bug and the fix.
    # qrswavef.m:251 counts the peak before pa from pp, so pa2 lands inside the QRS when the two main
    # WT peaks have the same sign; fixed: counted from pa (as pp2 from pp, qrswavef.m:246)
    "fix_pa2_reference": True,
    # qrswavef.m:198 reads Rprimarestriction1 (0.12 s) for the R'-to-QRS-end limit; fixed: Rprimarestriction2
    "fix_rprima_restriction2": True,
    # qrswavef.m:716 searches the onset of a re-labelled first wave with Ks, an end
    # factor; fixed: Kron for S, Kq for Q, as qrswavef.m:618-625 assigns them
    "fix_onset_k_after_r_restriction": True,
    # qrswavef.m:738 keeps Kroff (of R') when the last wave becomes S; fixed: Ks
    "fix_offset_k_after_rprima_restriction": True,
    # qrswavef.m:517,542 search zp/zpp of a negative QRS at scale 2; fixed: scale 1, as every
    # other QRS zero crossing (the QRS waves are zero crossings at the finest scale, Martinez 2004 sec. II-D.2)
    "fix_negative_qrs_zc_scale": True,
    # t5.m:106,108,161,212,214 (scale-5 T search) put T' and the T end on the wrong side of the wave;
    # fixed: the formulas of the scale-4 code (twavef.m)
    "fix_t5_tprima": True,
    # twavef.m:551 reports scale 4 also when the scale-5 search found the T wave; fixed: the scale of the search
    # that found it
    "fix_tscale": True,
    # twavef.m:124-127 replaces any initial RR outside [0.5, 1.5] s by 0.5 s, also a long one, which
    # cuts the T window short; fixed: the RR clamped to [0.5, 1.5] s
    "fix_rrant_clamp": True,
    # the minimum of 2 samples between the two WT extrema of a wave is for 250 Hz; fixed: 2 fs/250
    "fix_sample_constants_fs": True,
    # pwave_task1.m:43,48 take |mean| for the RMS at an excerpt's first beat, so its P threshold
    # is near 0 (the WT has zero mean); fixed: the RMS
    "fix_p_rms_first_beat": True,
    # pwavef.m:107 (> 1) leaves the P window of beat 2 unlimited by the T end of beat 1; fixed: >= 1
    "fix_p_prev_beat_guard": True,
    # wavedet_3D.m:1587-1599 shorten the beat interval by a beat's position, so the last mark
    # handed to the next excerpt comes from a wrong beat; fixed: the interval kept
    "fix_intervalo_nan_piconset": True,
    # wavedet_3D.m:1665 writes a new field qrsoff, so the overlapping QRS end is kept; fixed: QRSoff
    "fix_qrsoff_typo": True,
    # SLR.m:151 onsets = [1 4 6] (6 is the QRS end), so the multilead T onset is always NaN; fixed: [1 4 7]
    "fix_slr_ton": True,
    # on a flat (quantised) stretch the WT is 0 +/- 1e-15 and the zero crossings there depend on rounding;
    # fixed: WT values below the FIR error bound set to 0 (platform-independent results)
    "fix_wt_roundoff": True,
    # qrswavef.m:232 with no slope around the R peak (dermax = 0) returns QRSon = R-2, QRSoff = R+2;
    # fixed: the beat's QRS marks are NaN
    "fix_flat_beat": True,
    # wavedet_3D.m:1766 tests the QRS onset only against the lead's R wave (NaN for a QS complex);
    # fixed: also QRSon >= qrs -> NaN per lead (the multilead rule of wavedet_interface.m:155)
    "fix_lead_order_rules": True,
    # qs_wt.m:104 drops 2D+2 samples of a two-stage cascade of delay D (2D+1 taps), so the WT of the cached
    # banks is one sample early; fixed: 2D+1
    "fix_qs_wt_delay": True,
    # the first l5 + 0.05 fs and last d5 samples have no WT (filter transient), so a beat there is not
    # delineated; the record is extended with its edge value (flat: zero WT, no wave created)
    "pad_edges": True,
    # the SLR picks onsets and ends of different leads independently, so Poff >= QRSon or
    # QRSoff >= Ton can occur; the per-lead consistency rules are applied to the multilead marks
    "multilead_order_rules": True,
}

# The params that {'faithful': True} turns off; the output keys of the multilead marks; the per-lead keys that
# are codes or scales, not samples.
FIX_FLAGS = tuple(k for k in DEFAULTS if k.startswith("fix_")) + ("pad_edges", "multilead_order_rules")
OUT_KEYS = ("Pon", "P", "Poff", "QRSon", "R", "QRSoff", "Ton", "T", "Toff")
_TYPE_KEYS = ("Ptipo", "Pscale", "Ttipo", "Tscale")


def _params(params):
    """The effective params: DEFAULTS updated by `params`.

    {'faithful': True} first turns every fix (FIX_FLAGS) off, so that the given params can still switch
    single fixes on. Raises ValueError for a name not in DEFAULTS (a misspelt param is not ignored).
    """
    p = dict(DEFAULTS)
    params = dict(params or {})
    if params.pop("faithful", False):
        for k in FIX_FLAGS:
            p[k] = False
    unknown = set(params) - set(DEFAULTS)
    if unknown:
        raise ValueError(f"unknown wavedet params: {', '.join(sorted(unknown))}")
    p.update(params)
    return p


def ecg_delineate_wavedet(data, fs, ecg_rpeaks_index, params=None, leads=None):
    """Wavelet-based delineation (wavedet) of every beat, per lead and multilead.

    Each lead is delineated by the single-lead wavedet (Martinez et al. 2004): the quadratic-spline
    wavelet transform at scales 2^1..2^5, the QRS waves as zero crossings between modulus maxima at
    scale 2^2 around the given R peak, the QRS onset/end where the WT falls below a fraction of its
    first/last peak, the T wave at scale 2^4 (2^5 if absent) and the P wave at scale 2^4 (2^5) in
    RR-adapted windows. The multilead marks are the single-lead rules of ecg-kit (SLR.m): the median
    over leads of the peaks, and the earliest onset (latest end) confirmed by `slr_k` other leads within
    4-12 ms. The marks are searched with the given R peaks as the QRS fiducials, so every beat (normal or
    not) should be given: the T window of a beat ends before the next given R peak.

    Parameters
    ----------
    data : array_like
        ECG in uV, leads x samples, or one lead (vector); baseline wander already removed.
    fs : float
        Sampling frequency (Hz).
    ecg_rpeaks_index : array_like
        0-based R-peak samples (required), increasing.
    params : dict, optional
        Overrides of DEFAULTS. {'faithful': True} turns every fix off (the original's behaviour).
    leads : sequence of int, optional
        Row indexes of the leads to delineate (default all).

    Returns
    -------
    dict
        One value per R peak (0-based samples, NaN where not found), multilead: Pon, P, Poff, QRSon,
        R (the multilead QRS fiducial: the given R peaks; with the SLR, a beat closer than refrper to
        the previous one is dropped and all its multilead marks are NaN), QRSoff, Ton, T, Tprima, Toff;
        'per_lead': a list (one dict per row of data; None for a lead not requested) with Pon, P,
        Pprima, Poff, QRSon, Q, R, S, Rprima, QRSoff, Ton, T, Tprima, Toff (0-based samples), the
        morphology codes Ptipo (1 normal, 0 inverted, 4 biphasic +/-, 5 biphasic -/+), Ttipo
        (0 normal, 1 inverted, 2 upwards only, 3 downwards only, 4 biphasic +/-, 5 biphasic -/+), the
        WT scales Pscale and Tscale, 'ok' and 'error' (the MATLAB error that made ecg-kit skip the lead);
        'multilead_mode' ('SLR', or 'lead <i>' when fewer than slr_min_leads leads were delineated, in
        which case the multilead marks are that lead's, as wavedet_interface.m:159-169); 'filter_bank';
        'params'.

    Raises
    ------
    ValueError
        For data that is not a vector or a leads x samples matrix or holds NaN or Inf; a non-positive fs;
        missing, non-integer, out-of-range or non-increasing R peaks; leads out of range; an unknown param;
        an unknown filter_bank or one that does not support fs; an nsamp shorter than the excerpt overlap.

    Examples
    --------
    QT interval of every beat of a 12-lead ECG (leads x samples, uV, 500 Hz, baseline removed) with
    0-based R peaks from a QRS detector:

    >>> out = ecg_delineate_wavedet(ecg, 500, rpeaks)  # doctest: +SKIP
    >>> qt_ms = 1000 * (out["Toff"] - out["QRSon"]) / 500  # doctest: +SKIP
    """
    p = _params(params)
    # Input checks: a leads x samples matrix of finite values and integer, increasing R peaks inside the record.
    x = np.asarray(data, dtype=float)
    if x.ndim == 1:
        x = x[None, :]
    if x.ndim != 2 or x.shape[1] < 2:  # one sample: wavedet_3D.m:1039's excerpt loop never runs
        raise ValueError("data must be a vector or a leads x samples matrix")
    if not np.all(np.isfinite(x)):
        raise ValueError("data contains NaN or Inf")
    fs = float(fs)
    if not np.isfinite(fs) or fs <= 0:
        raise ValueError("fs must be a positive number")
    if ecg_rpeaks_index is None:
        raise ValueError("ecg_rpeaks_index is required")
    r = np.asarray(ecg_rpeaks_index, dtype=float).ravel()
    if r.size and (not np.all(np.isfinite(r)) or np.any(r != np.round(r))):
        raise ValueError("ecg_rpeaks_index must be integer sample indexes")
    n_l, n = x.shape
    if r.size and (r.min() < 0 or r.max() > n - 1):
        raise ValueError("ecg_rpeaks_index out of range")
    if np.any(np.diff(r) <= 0):
        raise ValueError("ecg_rpeaks_index must be strictly increasing")
    sel_leads = list(range(n_l)) if leads is None else [int(i) for i in leads]
    if any(i < 0 or i >= n_l for i in sel_leads):
        raise ValueError("leads out of range")

    # The filter bank for this rate, and the edge padding that gives the first and last beats a valid WT.
    path = filter_path(fs, p)
    pad0 = pad1 = 0
    if p["pad_edges"]:
        pad0, pad1 = edge_pad(fs, path)
    qrs1 = r + 1 + pad0  # 1-based, in the padded record

    # Single-lead delineation of each requested lead; a lead that raises a MATLAB error gets NaN marks.
    per_lead = [None] * n_l
    ok = []
    for li in sel_leads:
        xi = x[li]
        if pad0 or pad1:
            xi = np.pad(xi, (pad0, pad1), mode="edge")
        try:
            pos = wavedet_lead(xi, fs, qrs1, p)
            err = None
        except MatlabError as e:  # wavedet_interface.m:66-76 skips the lead
            pos = {k: np.full(r.size, np.nan) for k in FIELDS}
            pos["qrs"] = qrs1.copy()
            err = str(e)
        # Back to 0-based samples of the unpadded record; a mark that falls in the padding is NaN.
        # The morphology codes and scales are not samples and are copied as they are.
        d = {}
        for k in FIELDS:
            v = np.asarray(pos[k], dtype=float)
            if k in _TYPE_KEYS:
                d[k] = v.copy()
            else:
                v = v - 1 - pad0
                with np.errstate(invalid="ignore"):
                    v[(v < 0) | (v > n - 1)] = np.nan
                d[k] = v
        d["ok"] = err is None
        d["error"] = err
        per_lead[li] = d
        if err is None:
            ok.append(li)

    # Multilead marks: the SLR over the delineated leads (restricted to `slr_leads` when given), then the
    # consistency rules of wavedet_interface.m and, with multilead_order_rules, those of wavedet_3D.m.
    out = {}
    ml_leads = ok if p["slr_leads"] is None else [li for li in ok if li in {int(v) for v in p["slr_leads"]}]
    if len(ml_leads) >= p["slr_min_leads"]:
        # marks array (n_beats, 10 marks, n_leads); the R column holds the given R peaks, shared by all leads.
        m = np.stack([np.column_stack([r.astype(float) if k == "qrs" else per_lead[li][k]
                                       for k in MARKS]) for li in ml_leads], axis=2)
        marks, _ = slr(m, fs, p)
        ml = {k: marks[:, j].copy() for j, k in enumerate(MARKS)}
        ml = interface_rules(ml)
        if p["multilead_order_rules"]:
            ml = order_rules(ml)
        mode = "SLR"
    else:
        # Too few leads for the SLR: the marks of the first multilead lead, else of the first delineated lead
        # (wavedet_interface.m:159-169); NaN when no lead was delineated.
        src = ml_leads[0] if ml_leads else (ok[0] if ok else None)
        ml = {k: (per_lead[src][k].copy() if src is not None and k != "qrs" else np.full(r.size, np.nan))
              for k in MARKS}
        ml["qrs"] = r.astype(float).copy() if src is not None else np.full(r.size, np.nan)
        mode = f"lead {src:d}" if src is not None else "none"
    # Output: the multilead marks; the R peak of the multilead QRS is reported as R.
    for k in ("Pon", "P", "Poff", "QRSon", "QRSoff", "Ton", "T", "Tprima", "Toff"):
        out[k] = ml[k]
    out["R"] = ml["qrs"]
    out["per_lead"] = per_lead
    out["multilead_mode"] = mode
    out["filter_bank"] = path
    out["params"] = p
    return out
