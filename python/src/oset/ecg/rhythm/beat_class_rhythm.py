"""
beat_class_rhythm - Class of every beat of a record (dominant, premature atrial /
junctional / ventricular, interpolated, fusion, aberrant, junctional / ventricular
escape, paced, unclassified) from its QRS shape cluster, its QRS width, its timing
against the local RR interval of the dominant beats and the P wave before it.

Rules, per beat (the first beat has no preceding RR interval and is judged on shape
and P wave only, and on the pause after it, `first_beat_pause`):

- paced: the paced kind given by the caller (pace spikes) wins.
- timing: RR ratio = preceding RR / reference RR, the reference being the median of
  up to `ref_window` RR intervals between two dominant beats before the beat (after
  it when there are none before; when the record has no two consecutive dominant
  beats, as in bigeminy, the mean of the RR intervals before and after the beat, the
  basic cycle under a compensatory pause; for the last beat, the median of the
  dominant-to-dominant RR intervals, or of all RR intervals when there is none).
  Premature: ratio < `premature_ratio` (0.9, empirical; no published source); late (escape): ratio >
  `escape_ratio` (MEANS: '> 1.2' escape, MEANS Physicians' Manual, pp. 40, 42).
- P wave: a P wave precedes the QRS when its onset lies `pr_range_ms` before the QRS
  onset (normal PR 120-200 ms, Emory report, p. 60; a profound first-degree block
  reaches 400 ms, Drezner et al. 2017, p. 3); it is the sinus P wave when its
  multilead correlation with the sinus P template is at least `p_corr_min` (unknown
  without a template).
- wide: QRS duration >= `wide_qrs_ms` (the 120 ms of the MEANS Physicians' Manual,
  pp. 39-42, and of the Emory definitions of ventricular beats) or >= the dominant
  QRS duration + `wide_delta_ms`.
- dominant shape: atrial_premature when premature with a P wave that is not the sinus
  P wave (Emory report, p. 66: 'a premature, abnormal P wave'; Philips DXL
  Physician's Guide, p. 42: 'early appearance, normal QRS duration, and atypical
  P-wave morphology'), and, when the P wave matches
  the sinus template, when the beat is markedly premature (RR ratio <
  `pac_marked_ratio`: a P wave that early is not on the sinus cycle, whatever its
  shape; an ectopic focus near the sinus node gives a sinus-like P wave) or premature
  with a PR differing from the dominant PR by more than `pac_pr_delta_ms` (a premature
  P wave is often conducted with a longer PR); junctional_premature when
  premature without a P wave (Philips DXL Physician's Guide, p. 42: 'the same
  characteristics as APCs, but without a P-wave'); junctional_escape when late without a P wave,
  except right after a premature beat (RR ratio < `premature_ratio`) whose pause is
  compensatory or shorter: the long RR interval is then the pause of that beat, not a late
  escape (in bigeminy without P-wave data the reference is the mean of the coupling interval
  and the pause, so the post-pause sinus beat looks late). A compensatory pause has a printed
  length: 'the measurement from the beat before the PVC to the beat after the PVC is equal to
  two R-R intervals of underlying rhythm' (Emory report, p. 82), so the exemption holds when
  RR(i-1) + RR(i) <= 2 x reference RR x `compensatory_pause_tol`; a beat that comes later
  than that (e.g. a sinus pause after a premature atrial beat, ended by a junctional beat) is
  tested for lateness like any other; else dominant.
- other shape, wide: premature -> aberrant when a distinct premature P wave (`p_clear`)
  precedes it at a PR not shorter than the dominant PR minus `pr_tol_ms` and it
  is not the sinus P wave, else ventricular_interpolated when the next beat is dominant and the RR
  intervals around it add up to no more than `interp_sum_ratio` reference RR
  intervals (Philips DXL Physician's Guide, p. 42: 'Interpolated VPCs have
  ventricular morphologic characteristics without compensatory pauses'), else ventricular_premature; late ->
  ventricular_escape without a P wave, aberrant with one; on time -> fusion when a P
  wave precedes it at a PR shorter than the dominant PR by more than `fusion_pr_ms`
  and the record has ventricular ectopic beats, aberrant with a conducting P wave,
  else unclassified.
- other shape, narrow: premature -> atrial_premature with a P wave, else
  junctional_premature; late without a P wave -> junctional_escape, with the same
  exemption of the beat after a premature beat (`compensatory_pause_tol`); else
  unclassified.
- with fibrillation or flutter (`atrial` = "fibrillation" / "flutter") the P-wave and
  prematurity rules of supraventricular beats do not apply: dominant shape ->
  dominant; other shape -> ventricular_premature when wide and premature, aberrant
  when wide and not premature, else unclassified.

R peaks are 0-based samples at `fs` (Hz); intervals and durations are in ms; NaN marks
a value that is missing or not delineated.

Revision History:
    2026: First release (ecg-diagnosis project, R90)
    2026: ref_window = 0 uses no dominant RR interval (it used all of them before the beat); the premature RR
        ratio 0.9 is documented as empirical (vendor citation removed); help text and comments revised (OSET review)
    2026: A dominant-shape beat right after a premature beat is not tested for lateness (its long RR interval is the
        compensatory pause): ventricular bigeminy without P-wave data gave 'junctional_escape' for every post-pause
        sinus beat; it now gives 'dominant'.
    2026 (v5.1.0): compensatory_pause_tol (default 1.2): the beat after a premature beat is exempt from the
        lateness test only when RR(i-1) + RR(i) <= 2 x reference RR x compensatory_pause_tol (a compensatory
        pause or shorter), in the dominant-shape branch (5.0.0: exempt whatever the pause, numpy.inf) and now
        also in the narrow other-shape branch (5.0.0: never exempt, 0)

Authors:
    Reza Sameni, 2026

References:
    Welch Allyn, MEANS ECG Physicians' Manual for Welch Allyn CP Series
    Electrocardiographs, DIR 80011564 Ver F, 2016, pp. 38-42 (RR ratio limits
    0.9 / 1.2, QRS duration 120 ms). Philips DXL ECG Algorithm Physician's Guide,
    Revision J, 2025, p. 42 (premature and interpolated complexes). M. Fatemi, An
    Overview of Electrocardiography: Devices, Features and Diagnosis (Emory report,
    2016), pp. 60, 66, 82. Drezner JA, et al. Br J Sports Med 2017;51:704-731.
    doi:10.1136/bjsports-2016-097331 (p. 3).
    Zeppenfeld K, Tfelt-Hansen J, de Riva M, et al. 2022 ESC Guidelines for the
    management of patients with ventricular arrhythmias and the prevention of sudden
    cardiac death. Eur Heart J 2022;43(40):3997-4126. doi:10.1093/eurheartj/ehac262
    (p. 16: a PVC has no preceding P wave).
    Barold SS, Herweg B. Mobitz type II second-degree atrioventricular block. Front
    Cardiovasc Med 2024;11:1450705. doi:10.3389/fcvm.2024.1450705 (p. 2: 0.02 s PR
    tolerance).
    No published source gives the reference window, the P-template correlation, the
    interpolation or the fusion limits; they are parameters.
    Page numbers are PDF page indices.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

_PACED = {"atrial": "atrial_paced", "ventricular": "ventricular_paced", "av": "av_paced",
          "biventricular": "biventricular_paced"}


def beat_class_rhythm(r_peaks, fs, dominant, qrs_ms=None, pr_ms=None, p_corr=None, paced=None, atrial="discrete_p",
                      p_clear=None,
                      premature_ratio=0.9, escape_ratio=1.2, ref_window=4, pr_range_ms=(80.0, 400.0),
                      p_corr_min=0.8, wide_qrs_ms=120.0, wide_delta_ms=20.0, pr_tol_ms=20.0, interp_sum_ratio=1.3,
                      fusion_pr_ms=40.0, first_beat_pause=True, pac_marked_ratio=None, pac_pr_delta_ms=None,
                      compensatory_pause_tol=1.2):
    """Class of every beat.

    Parameters
    ----------
    r_peaks : array_like of int
        0-based R-peak sample of every beat, increasing.
    fs : float
        Sampling frequency (Hz).
    dominant : array_like of bool
        True for the beats of the dominant QRS shape.
    qrs_ms : array_like of float, optional
        QRS duration of every beat (NaN: not delineated).
    pr_ms : array_like of float, optional
        Interval from the onset of the latest P wave before the QRS onset to the QRS
        onset, per beat (NaN: no P wave before it).
    p_corr : array_like of float, optional
        Correlation of that P wave with the sinus P template (NaN: unknown).
    paced : sequence, optional
        Per beat None or the paced kind: "atrial", "ventricular", "av", "biventricular"
        ("unknown" is not a class: the beat is classified as unpaced).
    atrial : str, optional
        "discrete_p", "flutter", "fibrillation" or "none".
    p_clear : array_like of bool, optional
        Per beat, whether its P wave is a distinct premature P wave (e.g. clear of the
        preceding beat's T wave and early against the sinus PP interval). A wide premature
        beat is called aberrant only with such a P wave (a PAC has 'a premature, abnormal
        P wave', Emory report, p. 66; a PVC has 'no preceding P-wave', 2022 ESC guidelines,
        p. 16, and a P wave found on the T wave may be the residue of that T wave). Default: all distinct.
    premature_ratio, escape_ratio : float, optional
        RR-ratio limits of a premature and a late beat (unitless). Defaults 0.9 (empirical; no
        published source) and 1.2 (MEANS Physicians' Manual, pp. 40, 42).
    ref_window : int, optional
        Number of dominant-to-dominant RR intervals in the reference. Default 4; 0 uses none, so every beat
        takes the fallback reference (the mean of the RR intervals before and after it; for the last beat, the
        median dominant-to-dominant RR interval of the record).
    pr_range_ms : tuple of float, optional
        PR range of a P wave that precedes (and may conduct) the QRS (ms). Default (80, 400).
    p_corr_min : float, optional
        Correlation from which the P wave is the sinus P wave. Default 0.8.
    wide_qrs_ms, wide_delta_ms : float, optional
        Wide QRS: >= wide_qrs_ms or >= dominant QRS + wide_delta_ms (ms). Defaults 120, 20.
    pr_tol_ms : float, optional
        PR tolerance of a conducted premature P wave (ms). Default 20 (Barold and Herweg 2024, p. 2).
    interp_sum_ratio : float, optional
        Largest (RR before + RR after) / reference RR of an interpolated beat. Default 1.3.
    fusion_pr_ms : float, optional
        PR shortening (against the dominant PR) of a fusion beat (ms). Default 40.
    pac_marked_ratio : float, optional
        RR ratio below which a premature dominant-shape beat with a P wave is
        atrial_premature even when its P wave matches the sinus template. Default None
        (off).
    pac_pr_delta_ms : float, optional
        |PR - dominant PR| above which a premature dominant-shape beat with a sinus-like P
        wave is atrial_premature. Default None (off).
    first_beat_pause : bool, optional
        A wide beat of another shape without a preceding RR interval (the first beat) and
        without a P wave is ventricular_premature when the RR interval after it exceeds
        `escape_ratio` times the median dominant RR interval (a pause; 'Usually a PVC is
        followed by a full compensatory pause', Emory report, p. 82). Default True.
    compensatory_pause_tol : float, optional
        Tolerance (unitless, a ratio) of the compensatory pause that exempts the beat after a premature beat
        from the lateness (escape) test: the beat is exempt when the interval from the beat before the premature
        beat to this beat, RR(i-1) + RR(i), is at most 2 x reference RR x `compensatory_pause_tol`. The printed
        length of a compensatory pause is exactly two RR intervals of the underlying rhythm (Emory report, p.
        82), i.e. a tolerance of 1; the default 1.2 adds the margin by which this function calls an RR interval
        late (`escape_ratio`, MEANS '> 1.2'), and it covers the pauses measured on 1000 PTB-XL records by the
        ecg-diagnosis project (0.77 to 1.11 times two median RR intervals after 9 premature beats, all
        compensatory or shorter). numpy.inf exempts the beat whatever the pause (the dominant-shape rule of OSET
        5.0.0); 0 exempts no beat (the narrow other-shape rule of OSET 5.0.0). Default 1.2.

    Returns
    -------
    classes : list of str
        Class of every beat.
    info : dict
        "rr_ratio" (per beat, NaN for the first), "reference_rr_ms", "has_p", "sinus_p",
        "wide", "dominant_qrs_ms", "dominant_pr_ms".
    """
    r = np.asarray(r_peaks, dtype=float).ravel()
    nb = r.size
    dom = np.asarray(dominant, dtype=bool).ravel()
    nan = np.full(nb, np.nan)
    q = nan.copy() if qrs_ms is None else np.asarray(qrs_ms, dtype=float).ravel()
    pr = nan.copy() if pr_ms is None else np.asarray(pr_ms, dtype=float).ravel()
    pc = nan.copy() if p_corr is None else np.asarray(p_corr, dtype=float).ravel()
    pk = [None] * nb if paced is None else list(paced)
    clear = np.ones(nb, dtype=bool) if p_clear is None else np.asarray(p_clear, dtype=bool).ravel()
    # RR interval before every beat (ms; NaN for the first).
    rr = np.full(nb, np.nan)
    if nb > 1:
        rr[1:] = np.diff(r) * 1000.0 / fs
    # RR intervals between two dominant beats, and their median over the record (all RR intervals when there are none).
    nn = [i for i in range(1, nb) if dom[i] and dom[i - 1]]
    all_nn = rr[nn] if nn else rr[1:]  # rr[0] is NaN (no beat before)
    glob = float(np.median(all_nn)) if all_nn.size else np.nan
    # Reference RR per beat: up to ref_window dominant RR intervals before the beat, else after it (not counting the
    # RR interval right after the beat).
    ref = np.full(nb, np.nan)
    for i in range(1, nb):
        before = [j for j in nn if j < i][-ref_window:] if ref_window > 0 else []   # [-0:] is the whole list
        after = [j for j in nn if j > i + 1][:ref_window] if ref_window > 0 else []
        use = before if before else after
        if use:
            ref[i] = float(np.median(rr[use]))
        elif i + 1 < nb:
            ref[i] = 0.5 * (rr[i] + rr[i + 1])     # no two consecutive dominant beats (e.g. bigeminy)
        else:
            ref[i] = glob
    # Timing, P wave and sinus P wave (NaN: unknown without a correlation).
    ratio = rr / ref
    has_p = np.isfinite(pr) & (pr >= pr_range_ms[0]) & (pr <= pr_range_ms[1])
    sinus_p = np.where(np.isfinite(pc), pc >= p_corr_min, np.nan)
    # Dominant QRS duration and dominant PR: medians over the dominant beats (NaN when none is known).
    dq = float(np.nanmedian(q[dom])) if np.any(np.isfinite(q[dom])) else np.nan
    dpr = float(np.nanmedian(pr[dom & has_p])) if np.any(dom & has_p) else np.nan
    wide = np.zeros(nb, dtype=bool)
    for i in range(nb):
        if np.isfinite(q[i]):
            wide[i] = q[i] >= wide_qrs_ms or (np.isfinite(dq) and q[i] >= dq + wide_delta_ms)
    fib = atrial in ("fibrillation", "flutter")
    prem = np.isfinite(ratio) & (ratio < premature_ratio)
    late = np.isfinite(ratio) & (ratio > escape_ratio)
    # The beat after a premature beat is exempt from the lateness test when its pause is compensatory or shorter:
    # the interval from the beat before the premature beat to this beat is at most two reference RR intervals
    # ('equal to two R-R intervals of underlying rhythm', Emory report, p. 82) times compensatory_pause_tol.
    after_prem = np.zeros(nb, dtype=bool)
    for i in range(2, nb):      # the premature beat i - 1 has a preceding RR interval, so i >= 2
        after_prem[i] = bool(prem[i - 1] and np.isfinite(ref[i])
                             and rr[i - 1] + rr[i] <= 2.0 * ref[i] * compensatory_pause_tol)
    cls = [None] * nb
    # first pass: everything but fusion (which needs to know whether ventricular ectopy exists)
    for i in range(nb):
        # A paced beat takes its paced class.
        if pk[i] in _PACED:
            cls[i] = _PACED[pk[i]]
            continue
        # Fibrillation or flutter: no P-wave or supraventricular prematurity rules.
        if fib:
            if dom[i]:
                cls[i] = "dominant"
            elif wide[i]:
                cls[i] = "ventricular_premature" if prem[i] else "aberrant"
            else:
                cls[i] = "unclassified"
            continue
        # Dominant shape: atrial premature with a P wave that is not sinus, or sinus-like but markedly premature or at a
        # PR off the dominant PR (both rules off by default); junctional without a P wave.
        if dom[i]:
            marked = pac_marked_ratio is not None and np.isfinite(ratio[i]) and ratio[i] < pac_marked_ratio
            pr_off = (pac_pr_delta_ms is not None and np.isfinite(dpr) and np.isfinite(pr[i])
                      and abs(pr[i] - dpr) > pac_pr_delta_ms)
            if prem[i] and has_p[i] and (sinus_p[i] == 0 or marked or pr_off):
                cls[i] = "atrial_premature"
            elif prem[i] and not has_p[i]:
                cls[i] = "junctional_premature"
            # Not after a premature beat with a compensatory (or shorter) pause: the long RR interval is that pause.
            elif late[i] and not has_p[i] and not after_prem[i]:
                cls[i] = "junctional_escape"
            else:
                cls[i] = "dominant"
            continue
        # Other shape, wide, premature: aberrant only when a distinct, non-sinus P wave conducts it at a PR not shorter
        # than the dominant PR minus pr_tol_ms; else interpolated (no compensatory pause) or ventricular premature.
        if wide[i]:
            if prem[i]:
                conducted = (has_p[i] and clear[i] and (not np.isfinite(dpr) or pr[i] >= dpr - pr_tol_ms)
                             and sinus_p[i] != 1)
                if conducted:
                    cls[i] = "aberrant"
                elif (i + 1 < nb and dom[i + 1] and np.isfinite(rr[i + 1])
                      and (rr[i] + rr[i + 1]) / ref[i] <= interp_sum_ratio):
                    cls[i] = "ventricular_interpolated"
                else:
                    cls[i] = "ventricular_premature"
            elif late[i]:
                cls[i] = "aberrant" if has_p[i] else "ventricular_escape"
            elif (not np.isfinite(ratio[i]) and first_beat_pause and not has_p[i] and i + 1 < nb
                  and np.isfinite(rr[i + 1]) and np.isfinite(glob) and rr[i + 1] / glob > escape_ratio):
                # no preceding RR interval (the first beat): 'Usually a PVC is followed by a full compensatory pause'
                # (Emory report, p. 82)
                cls[i] = "ventricular_premature"
            else:
                # Decided in the second pass.
                cls[i] = "on_time_wide"
        # Other shape, narrow.
        else:
            if prem[i]:
                cls[i] = "atrial_premature" if has_p[i] else "junctional_premature"
            elif late[i] and not has_p[i] and not after_prem[i]:   # as the dominant shape: not in a compensatory pause
                cls[i] = "junctional_escape"
            else:
                cls[i] = "unclassified"
    # Second pass: an on-time wide beat is fusion when its P wave comes early against the dominant PR and the record has
    # ventricular ectopic beats; aberrant with a P wave, else unclassified.
    v_ectopy = any(c in ("ventricular_premature", "ventricular_interpolated", "ventricular_escape") for c in cls)
    for i in range(nb):
        if cls[i] != "on_time_wide":
            continue
        if has_p[i] and np.isfinite(dpr) and pr[i] < dpr - fusion_pr_ms and v_ectopy:
            cls[i] = "fusion"
        elif has_p[i]:
            cls[i] = "aberrant"
        else:
            cls[i] = "unclassified"
    info = {"rr_ratio": ratio, "reference_rr_ms": ref, "has_p": has_p, "sinus_p": sinus_p, "wide": wide,
            "dominant_qrs_ms": dq, "dominant_pr_ms": dpr}
    return cls, info
