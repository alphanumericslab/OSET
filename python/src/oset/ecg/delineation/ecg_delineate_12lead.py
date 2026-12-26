"""
ecg_delineate_12lead - Fiducial points of a 12-lead (multilead) ECG: filtering, R peaks, beat grouping, the average
beat, its delineation, the per-beat median and the Bayesian fusion of several delineators.

The chain:

1. Pacemaker spikes (``remove_pace_spikes``): oset.ecg.pacing.pace_spike_detect on the 8 independent leads and
   pace_spike_remove before filtering (GE's 12SL removes them too).
2. Filter: oset.ecg.denoising.ecg_prefilter_diagnostic (zero-phase linear high-pass ``hp_cutoff_hz``, below the
   0.67 Hz the AHA allows for zero-phase linear filters; zero-phase mains notch when a 50/60 Hz line stands out),
   or another OSET baseline filter (``baseline_method``).
3. R peaks: oset.ecg.peak_detection.peak_det_likelihood on all leads (peak_det_likelihood_long_recs beyond 60 s),
   then peak_det_refine_multilead (to the main QRS peak, one global fiducial per beat), peak_det_reject_low_energy
   (T or P waves taken for beats) and peak_det_gap_search (missed beats in long gaps).
4. Beats: oset.ecg.beats.beat_clustering_correlation (QRS-shape clusters; cluster 0 is the dominant shape, its
   beats the "dominant" beats; near ties of cluster sizes (bigeminy) go to the not premature, narrower cluster).
   A beat the record does not wholly contain is incomplete: no cluster, no points (``cluster_exclude_incomplete``;
   ``incomplete_beats``).
5. Average beat: oset.ecg.beats.avg_beat_multilead (``avg_kind`` of the dominant beats, all leads on one axis,
   aligned on the R peak refined by the template lag), ``avg_pre_ms`` before and ``avg_post_ms`` after it; the
   window after it ends ``avg_post_rr_margin_ms`` before the next beat's R peak (at the RR that follows the
   averaged beats), so that it holds no part of the next QRS at fast rates.
6. Points of the average beat: oset.ecg.delineation.ecg_delineate_avg_beat (global multilead points and the
   points of every lead), then, by ``fiducial_source``:

   * "per_beat_median": ecg_delineate_per_beat_median (every dominant beat delineated on its own, each wave the
     median over the beats that have it when they are at least half of the beats);
   * "average": the average beat's own points;
   * "wavedet": the per-beat marks of the wavelet delineator (oset.ecg.delineation.ecg_delineate_wavedet, a port
     of ecg-kit's wavedet), given our R peaks, merged as the per-beat medians;
   * "lsim": the per-beat marks of OSET's LSIM delineator (ecg_delineate_lsim, single lead; the global point of a
     beat is the median over the leads), merged likewise;
   * "bayes" (default): "per_beat_median", then the global P onset and end, QRS onset and end and T end replaced
     by ecg_delineate_fusion_bayes of three delineators run on the same record, each with the parameters it was
     calibrated with: OSET's per-beat median (the method "ours" of the calibration), wavedet and a third
     configuration per wave. ``bayes_reference`` selects the calibration reference: "12sl" (default), the global
     fiducial points measured by GE 12SL on 400 PTB-XL records, or "cardiologists", the LUDB cardiologists'
     annotations combined across the 12 leads. The per-beat median supplies all lead-specific points (fused lead
     points scatter more, and the 12-lead extremes taken from them pick up any lead where the other methods end a
     wave late). The fusion can replace a global point only if the per-beat median returned that point, so the
     per-beat median decides whether a wave is present. If the fused wave would violate the order of the
     neighboring fiducial points, the per-beat median's estimate is kept for that wave. Each method's estimate is corrected by
     its training bias and the corrected estimates are combined with the minimum-variance (BLUE) weights of their
     training error covariance; a method more than ``bayes_gate_ms`` from the median of the corrected estimates is
     left out. The gate comes before the weights and takes the median over every method present: a method whose
     weight is 0 with all methods present (in the shipped 12SL calibration, the third method at the P onset and end)
     still runs and still counts in that median, and it gets a weight when another method is left out (the weights
     are recomputed over the methods left).
     When ``fiducial_source`` is left at
     its default (None) and another parameter differs from those the calibration was fitted with, the record is
     delineated by "per_beat_median" and the reason is kept in ``info["fallback"]``; an explicit "bayes" with such
     parameters raises ParamError (a ValueError). Our delineator enters the fusion with its final points, after the
     P-synchrony check (7) and the paced-onset clamp (9), as in the calibration. A component that fails on the
     record's data is listed in ``info["fusion"]["failed"]`` and the fusion weights the calibrated methods left,
     point by point; when a point our delineator gives has no calibrated method left, the record keeps our points
     and the reason is ``info["fallback"]``. A point at which the outlier gate leaves out every method is not
     delineated, and neither is its wave: the P (onset, peak, end), QRS (onset, end) or T (onset, peak, end) keys are
     left out of ``named_points["global"]`` (NaN in ``global_points``), and the point is listed in
     ``info["fusion"]["gated_out"]``.

     Without wavedet (``wavedet``): wavedet is an optional package with its own terms (see third_party/README.md),
     the optional extra oset[wavedet] (MATLAB: third_party/wavedet on the path). The fusion's calibrations include
     wavedet-based components ("12sl": "wavedet"; "cardiologists": "wavedet" and "third:E_wd_Kron"). With
     ``wavedet="required"`` (default) a missing extra stops the fusion with a ModuleNotFoundError that names the
     extra and this option. ``wavedet="exclude"`` runs the fusion on the other methods only (those that do not use
     wavedet): the wavedet-based components are not run, even when installed (the result is the same on every
     install), the warning WavedetExcludedWarning is issued, and they are listed in ``info["fusion"]["excluded"]``.
     The calibration is not refitted: each point is fused from the methods left with their own biases and the
     calibration's covariance restricted to them (fusion_blue recomputes the non-negative minimum-variance weights
     over the methods present, so they sum to 1 again and no NaN enters), as for a failed component. With two
     methods left (the per-beat median and the third) the outlier gate, which needs at least three, does not apply,
     and with the "cardiologists" reference the QRS onset and end come from the per-beat median alone (its
     bias-corrected estimate). The results therefore differ from those of the full fusion, to which the
     calibration's benchmark figures refer. Without the fusion (another ``fiducial_source``, or the fallback to
     "per_beat_median") the option changes nothing; with ``fiducial_source="wavedet"`` "exclude" raises ParamError.

7. The P wave of the average beat counts only when the dominant beats' P segments match it
   (oset.ecg.beats.wave_synchrony_index >= ``p_sync_min``): a P wave not time-locked to the QRS (fibrillation,
   dissociation) is no P wave of the average beat.
8. Points of every beat: every cluster's median beat is delineated the same way and matched to its beats
   (oset.ecg.delineation.ecg_beat_points_template). The P points of a non-dominant cluster's beats are left out
   when the cluster's P wave starts before the preceding beat's T end or the beat's P match is below
   ``beat_p_min_corr_other``.
9. Paced beats (``paced_onset_at_spike``): a QRS onset found up to ``paced_onset_max_ms`` before a removed pace
   spike moves to the spike's last sample (beats and average beats): ventricular activation cannot start before its
   stimulus.

Thresholds without a printed source are marked "Added by interpretation" in the docstrings of the functions of
the chain.

Limits: the chain expects a resting ECG with several beats of one dominant QRS shape. Without any R peak it returns
the filtered leads only (``info["failure"]``, every point NaN). The fusion's calibrations were fitted at 500 Hz and
on the 12 standard leads; at another sampling frequency it warns, and with fewer leads a component that needs
several leads drops out of the fusion. The fusion runs three delineators on the record (the per-beat median, wavedet
and a third method), so it takes longer than the per-beat median alone. "lsim" draws from OSET's global random
stream (oset.generic.random.rng), so its points depend on the random state.

Revision History:
    2026: First release (ecg-diagnosis project, R90-R107: per-beat median R98, Bayesian fusion R104, 12SL default
          reference R107); moved to OSET from ecg-diagnosis (ecg_diagnosis/delineate, the core stage of its
          delineation tool)
    2026: Review fixes: a point rejected by the outlier gate of the fusion leaves its wave out, an unknown
          global_points raises ParamError, a samples x leads array is transposed
    2026: paced_spike_extra_ms exposed as a parameter (default unchanged); the empirical defaults marked as such in
          the help
    2026: The average beat's window after the R peak capped by the RR, avg_post_rr_margin_ms
    2026: wavedet ("required", "exclude"): the fusion can run without its wavedet-based components (optional
          extra), with a WavedetExcludedWarning; the missing-dependency error names the extra and the option
    2026 (v5.1.0): cluster_exclude_incomplete (default True) and the output incomplete_beats: a beat the record
          does not wholly contain (clustering window outside the record, or in a flat run of all recorded leads at
          the record's edge) gets no cluster (beat_labels -1), is not dominant and has no beat points; its R peak
          stays in r_peaks. Before (False), a QRS cut by the record's end could start a cluster of its own
    2026 (v5.1.0): a delineator_params value given as a NumPy array no longer raises in the default fusion's
          parameter comparison (it falls back as a list does); an invalid bayes_gate_ms raises ParamError naming it
          (the fusion raised a ValueError naming "gate"); info carries mains_hz (the mains frequency notched) and
          curves (the average beat's global curves); the help states the inverted-lead error and the role of a
          zero-weight method in the outlier gate
    2026 (v5.1.0): Help only (code unchanged): references to internal review records removed (the text states
          each change); delineator_params and wavedet_params say how their DEFAULTS are imported (the package
          attribute of the same name is the function)
    2026 (v5.1.0): info carries per_beat_points: the points of every dominant beat before the per-beat median
          merges them (no other output changes)

Authors:
    Reza Sameni, 2026

References:
    Kligfield P, Gettes LS, Bailey JJ, et al. Recommendations for the standardization and interpretation of the
    electrocardiogram: part I. Circulation 2007;115:1306-1324. doi:10.1161/CIRCULATIONAHA.106.180200
    Surawicz B, Childers R, Deal BJ, Gettes LS. AHA/ACCF/HRS recommendations for the standardization and
    interpretation of the electrocardiogram: part III. Circulation 2009;119:e235-e240.
    doi:10.1161/CIRCULATIONAHA.108.191095 (a QRS of 120 ms or more in complete bundle branch block)
    Martinez JP, Almeida R, Olmos S, Rocha AP, Laguna P. A wavelet-based ECG delineator: evaluation on standard
    databases. IEEE Trans Biomed Eng 2004;51(4):570-581. doi:10.1109/TBME.2003.821031
    Karimi S, Sameni R. LSIM-Deli, the latent structure influence model delineator (2024; see
    oset.ecg.delineation.ecg_delineate_lsim)
    Wagner P, Strodthoff N, Bousseljot RD, et al. PTB-XL, a large publicly available electrocardiography dataset.
    Sci Data 2020;7:154. doi:10.1038/s41597-020-0495-6
    Strodthoff N, Mehari T, Nagel C, et al. PTB-XL+, a comprehensive electrocardiographic feature dataset. Sci Data
    2023;10:279. doi:10.1038/s41597-023-02153-8

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.ecg._lead_names import lead_name
from oset.ecg.delineation import _delineate_12lead as _core
from oset.ecg.delineation._delineate_12lead import (
    ParamError,  # noqa: F401 - the error of an invalid parameter
    WavedetExcludedWarning,  # noqa: F401 - the warning of wavedet="exclude"
)

#: the fiducial names of OSET's fiducial format (oset.ecg.features._fiducials.FIELDS) -> the delineator's names
FIDUCIALS = {"Pon": "p_onset", "P": "p_peak", "Poff": "p_offset", "QRSon": "qrs_onset", "R": None,
             "QRSoff": "qrs_offset", "Ton": "t_onset", "T": "t_peak", "Toff": "t_offset"}
#: extra fiducial names (U wave), given per lead
EXTRA_FIDUCIALS = {"Uon": "u_onset", "U": "u_peak", "Uoff": "u_offset"}


def _nan(v):
    """None (absent or not delineated) -> NaN; a sample index -> float."""
    return np.nan if v is None else float(v)


def _fiducial(pts, r, extra=False):
    """{OSET fiducial name: float sample (NaN = absent or not delineated)} of one point dict; R = r."""
    names = {**FIDUCIALS, **(EXTRA_FIDUCIALS if extra else {})}
    return {k: (_nan(r) if v is None else _nan(pts.get(v))) for k, v in names.items()}


def _stack(dicts, r, extra=False):
    """{fiducial name: 1-D float array over `dicts`}."""
    rows = [_fiducial(d, ri, extra) for d, ri in zip(dicts, r)]
    names = list(FIDUCIALS) + (list(EXTRA_FIDUCIALS) if extra else [])
    return {k: np.asarray([row[k] for row in rows], dtype=float) for k in names}


def ecg_delineate_12lead(ecg, fs, lead_names, *, fiducial_source=None, hp_cutoff_hz=0.5, baseline_method="highpass",
                         baseline_lp_hz=0.5, baseline_median_ms=200, baseline_median2_ms=600, mains="auto",
                         remove_pace_spikes=True, pace_spike_half_width_ms=10.0, paced_onset_at_spike=True,
                         paced_onset_max_ms=40.0, paced_spike_extra_ms=100.0, rpeak_search_ms=100.0,
                         rpeak_refractory_ms=200.0, rpeak_min_energy_frac=0.02, rpeak_gap_factor=1.6,
                         cluster_corr=0.9, cluster_amp_ratio=2.0,
                         cluster_width_tol_ms=None, cluster_tie_beats=1, avg_kind="median", avg_pre_ms=500.0,
                         avg_post_ms=700.0, avg_post_rr_margin_ms=60.0, delineator_params=None,
                         global_points="multilead",
                         global_curve_leads="independent", t_end_global="per_beat", wavedet_params=None,
                         wavedet_slr_leads=None, bayes_reference="12sl", bayes_calibration=None, bayes_gate_ms=40.0,
                         wavedet="required", beat_min_corr=0.6, beat_lag_ms=None, beat_p_min_corr_other=0.8,
                         p_sync_min=0.5, cluster_exclude_incomplete=True):
    """Fiducial points of a 12-lead ECG (global, per lead, per beat), with R peaks, beat groups and average beats.

    Parameters
    ----------
    ecg : array_like
        The ECG, leads x samples, in uV (samples x leads is accepted when its column count is the number of lead
        names and its row count is not). A lead entirely NaN or flat (zero span) is left out (listed in
        ``info["dropped_leads"]``); isolated NaN samples are linearly interpolated.
    fs : float
        Sampling frequency (Hz).
    lead_names : sequence of str
        Lead names, one per row of ``ecg``; spelled as I, II, III, aVR, aVL, aVF, V1-V6 (case and punctuation
        are normalized: AVR, MLII, V4r ...). The 8 independent leads I, II, V1-V6 make the global curves. An
        inverted standard lead ("-aVR") is not supported and raises ValueError: negate the samples and pass the
        lead's name.
    fiducial_source : str, optional
        "bayes" (the default when None), "per_beat_median", "average", "wavedet" or "lsim" (see the module text).
    hp_cutoff_hz : float, default 0.5
        High-pass cut-off of the diagnostic prefilter (Hz).
    baseline_method : str, default "highpass"
        "highpass" (the prefilter's high-pass), or an OSET baseline subtracted after the prefilter (without its
        high-pass): "lp" (zero-phase low-pass at ``baseline_lp_hz``), "median_200_600" (two medians, de Chazal et
        al. 2004), "mdmn" (a median then a moving mean), "md_md_mn" (two medians then a moving mean).
    baseline_lp_hz : float, default 0.5
        Cut-off of the "lp" baseline (Hz).
    baseline_median_ms, baseline_median2_ms : float, default 200, 600
        Lengths of the first and second stages of the median baselines (ms).
    mains : {"auto", 50, 60, None}, default "auto"
        Mains notch: "auto" when a 50/60 Hz line stands out, a frequency (Hz), or None (off).
    remove_pace_spikes : bool, default True
        Detect and remove pacemaker spikes before filtering.
    pace_spike_half_width_ms : float, default 10.0
        Half width of the removal of a pace spike (ms).
    paced_onset_at_spike : bool, default True
        Move a QRS onset lying before a removed pace spike to the spike's last sample (Added by interpretation).
    paced_onset_max_ms : float, default 40.0
        Largest distance from such a QRS onset to the spike (ms).
    paced_spike_extra_ms : float, default 100.0
        The pace spike of the average beat is searched in each averaged beat up to 2 x ``paced_onset_max_ms`` + this
        before its R peak (ms; 180 ms by default), which covers the delay from the stimulus to the R peak of a paced
        QRS.
    rpeak_search_ms : float, default 100.0
        Search half-window of the multilead R-peak refinement (ms).
    rpeak_refractory_ms : float, default 200.0
        Refractory period between R peaks (ms).
    rpeak_min_energy_frac : float, default 0.02
        Candidates below this fraction of the 75th-percentile QRS-band energy are rejected (unitless; 0: off).
        Empirical: evaluated on PTB-XL records, not tuned.
    rpeak_gap_factor : float, default 1.6
        Search back in RR gaps longer than this many median RR (unitless; 0: off).
    cluster_corr : float, default 0.9
        Correlation threshold of the QRS-shape clusters (unitless). Empirical (no record).
    cluster_amp_ratio : float, default 2.0
        Largest amplitude ratio within a cluster (unitless). Empirical (no record).
    cluster_width_tol_ms : float, optional
        QRS-width tolerance of a cluster's members (ms; None: off).
    cluster_tie_beats : int, default 1
        Cluster sizes within this many beats are near ties (count).
    avg_kind : str, default "median"
        The average beat: "median", "mean", "robust_median", "robust_mean" or "best_beat"
        (oset.ecg.beats.avg_beat_multilead).
    avg_pre_ms, avg_post_ms : float, default 500.0, 700.0
        Window of the average beat before and after the R peak (ms). 700 ms after the R peak holds a QT of about
        650 ms and the ST level at the J point + RR/8 up to an RR of 2000 ms (30 bpm). The window after the R peak
        is at most ``avg_post_ms``: see ``avg_post_rr_margin_ms``. The window before it is not capped by the RR:
        the delineator searches nothing before the P search, which starts after the previous beat's QRS at any rate.
    avg_post_rr_margin_ms : float or None, default 60.0
        The window after the R peak ends this long before the next beat's R peak (ms): it is
        min(``avg_post_ms``, RR - ``avg_post_rr_margin_ms``), RR the 25th percentile of the RRs that follow the
        averaged beats (the RR that bounds the delineator's T search; a cluster's own beats for its median beat).
        Above about 86 bpm a fixed 700 ms reaches the next beat, whose QRS (smeared by the beat-to-beat RR changes)
        would enter the average beat and every beat's own window. The default is half of 120 ms, the lower limit of
        a wide QRS (complete bundle branch block; Surawicz et al. 2009): the next QRS onset precedes its R peak by
        up to half of a wide QRS. The cap never takes the window below the R-peak search half-width of the
        average-beat delineator (``qrs_peak_search_ms`` of ``delineator_params``, 60 ms by default), so that the
        average beat always holds the QRS: a margin at or above the RR (or a lowered ``rpeak_refractory_ms``) gives
        that floor. The defaults never reach it (R peaks at least 200 ms apart, so at least 140 ms). With a single
        beat there is no RR and the window is ``avg_post_ms``. None: not capped.
    delineator_params : dict, optional
        Overrides of the DEFAULTS of ecg_delineate_avg_beat (``from oset.ecg.delineation.ecg_delineate_avg_beat
        import DEFAULTS``; ``oset.ecg.delineation.ecg_delineate_avg_beat`` itself is the function).
    global_points : {"multilead", "extremes"}, default "multilead"
        The global points: from the multilead curves, or the earliest onset / latest end over the leads.
    global_curve_leads : {"independent", "all"}, default "independent"
        Leads of the global curves: I, II, V1-V6, or all leads.
    t_end_global : {"per_beat", "leads"}, default "per_beat"
        The global T end: the median over the beats of each beat's global T end, or the latest of the merged
        lead T ends (stepping past a lead more than 40 ms after the next latest).
    wavedet_params : dict, optional
        Overrides of the DEFAULTS of ecg_delineate_wavedet (``from oset.ecg.delineation.ecg_delineate_wavedet
        import DEFAULTS``, with the optional wavedet package installed; fiducial_source "wavedet"; {} is the same as
        None). They
        never reach the components of the fusion, which run with their calibrated parameters, so they (and
        ``wavedet_slr_leads``) do not make the default fusion fall back.
    wavedet_slr_leads : {None, "independent"}, default None
        "independent": wavedet's multilead rules over I, II, V1-V6 only.
    bayes_reference : str, default "12sl"
        The calibration reference of the fusion. "12sl": GE 12SL's global points on 400 PTB-XL records; 12SL
        matches device conventions (use it for measurements read against vendor criteria). "cardiologists": the
        cardiologists' marks of the LUDB tuning half taken across the 12 leads (earliest onset, latest end); use
        it for agreement with LUDB-style annotators: it is best against the convention it was trained on, does not
        carry over to QTDB and is worse against 12SL. With a custom ``bayes_calibration``, the name of one of its
        references. See ecg_delineate_fusion_bayes.
    bayes_calibration : dict or str, optional
        Calibration (dict or JSON path) of the fusion, e.g. one refitted on the user's own annotations; default
        the shipped calibration of ``bayes_reference`` (oset/data/ecg_delineate_fusion_bayes_12sl.json or
        ..._cardiologists.json).
    bayes_gate_ms : float, default 40.0
        Outlier gate of the fusion (ms; finite and > 0, or None for no gate). Another value raises ParamError,
        whatever the fiducial_source.
    wavedet : {"required", "exclude"}, default "required"
        The fusion's wavedet-based components (wavedet is the optional extra oset[wavedet], with its own
        terms). "required": they run, and without the extra the fusion stops with
        ModuleNotFoundError. "exclude": they are not run, even when installed, so that the result is the same on
        every install; the fusion weights the methods that do not use wavedet with the calibration restricted to them
        (weights recomputed over the methods present, summing to 1, no NaN), a WavedetExcludedWarning is issued
        and the methods are listed in ``info["fusion"]["excluded"]``. The results differ from those of the full
        fusion (module text). No effect without the fusion; ParamError with fiducial_source "wavedet".
    beat_min_corr : float, default 0.6
        Smallest template correlation of a beat's points (unitless). Empirical (no record).
    beat_lag_ms : dict, optional
        Lag ranges of the template matching per wave (ms); default {"p": 20.0, "qrs": 10.0, "t": 50.0}.
    beat_p_min_corr_other : float, default 0.8
        P-match correlation needed by the P points of a non-dominant cluster's beats (unitless). Empirical (no record).
    p_sync_min : float or None, default 0.5
        Smallest P-wave synchrony of the dominant beats (unitless correlation; None: off).
    cluster_exclude_incomplete : bool, default True
        True: a beat the record does not wholly contain is incomplete and its shape is not judged. A beat is
        incomplete when its clustering window (60 ms before to 80 ms after the R peak, plus the 10 ms lag search of
        beat_clustering_correlation) leaves the record, or enters a run at the start or end of the recorded ECG in
        which every lead is constant (a record padded with a flat tail, whose last QRS is cut). It gets no cluster
        (``beat_labels`` -1), is not ``dominant``, enters no average beat and has no beat points; it is listed in
        ``incomplete_beats``. Its R peak stays in ``r_peaks``, so the RR intervals and the rate are unchanged.
        When no beat of the record is complete, every beat is clustered. False: every beat is clustered, as in
        OSET 5.0.0 (a cut QRS at the record's edge could start a cluster of its own); ``incomplete_beats`` is
        still returned. The parameter is not part of the fusion's calibration: either value keeps the fusion.

    Returns
    -------
    out : dict
        All indexes are 0-based samples as floats, NaN = missing (absent or not delineated); fiducial dicts have
        the keys of OSET's fiducial format: Pon, P, Poff, QRSon, R, QRSoff, Ton, T, Toff.

        ``leads`` : tuple of str
            The leads delineated (standard spelling), the rows of every per-lead output.
        ``r_peaks`` : 1-D int array
            R peaks (record axis).
        ``beat_labels`` : 1-D int array
            QRS-shape cluster of every beat (0 = the dominant shape; -1 = an incomplete beat, no cluster).
        ``dominant`` : 1-D bool array
            The beats of the dominant cluster.
        ``beat_lags`` : 1-D int array
            Template lag of every beat (samples); the alignment sample of beat i is r_peaks[i] + beat_lags[i].
        ``cluster_corr`` : 1-D float array
            Correlation of every beat with its QRS-shape cluster's template (beat_clustering_correlation); NaN for
            an incomplete beat.
        ``incomplete_beats`` : 1-D int array
            R peaks (0-based samples, record axis) of the incomplete beats: the beats the record does not wholly
            contain (``cluster_exclude_incomplete``). Empty when there is none, and when no R peak was found.
        ``template_corr`` : dict
            {wave: 1-D float array over the beats} the correlation of every beat's wave with its cluster's median
            beat in the template matching of the per-beat points (ecg_beat_points_template); NaN where not
            matched.
        ``avg_beat`` : 2-D float array
            The average beats, leads x samples (uV), of the dominant beats.
        ``avg_center`` : int or float
            Alignment sample (R peak) of the average beat (average-beat axis); NaN when no R peak is found.
        ``avg_beats_used`` : 1-D int array
            Indices of the beats averaged.
        ``global_points`` : dict
            {fiducial: float} the final global points (average-beat axis; R = avg_center).
        ``own_points`` : dict
            {fiducial: float} the global points of our delineator before the Bayesian fusion (equal to
            ``global_points`` without the fusion).
        ``global_points_multilead``, ``global_points_extremes`` : dict
            {fiducial: float} the multilead global points and the extremes over the leads.
        ``lead_points`` : dict
            {fiducial: 1-D float array over ``leads``} plus the U wave (Uon, U, Uoff); R = avg_center.
        ``beat_points`` : dict
            {fiducial: 1-D float array over the beats} (record axis; R = r_peaks).
        ``named_points`` : dict
            The same points in the delineator's naming (p_onset ... t_offset, u_onset ...), keeping None
            (absent) apart from a key left out (not delineated): ``global``, ``own``, ``multilead``,
            ``extremes`` (dicts), ``leads`` (list of dicts over ``leads``), ``beats`` (list of dicts).
        ``ecg_filtered`` : 2-D float array
            The filtered leads (uV), leads x samples.
        ``info`` : dict
            ``method`` (the fiducial_source run), ``fallback`` (None; the params that differ from the
            calibrated ones when the default fusion fell back to "per_beat_median"; or, with the fusion, the
            reason our points were kept: no calibrated method left for a point), ``fusion`` (None, or
            {"reference", "weights": {point: {method: weight}}, "failed": {method: error}, "gated_out": [point],
            "excluded": [method] (the wavedet-based methods left out by wavedet="exclude"),
            "calibration_fs_mismatch"} plus "fallback" when our points were kept), ``partial_window`` (True when
            no dominant beat's full averaging window lies in the record, so the beats were averaged on their
            partial windows; None on failure), ``per_beat_failed`` ({"n": count, "reasons": {text: count}} of the
            per-beat delineations that raised; None on failure), ``per_beat_points`` (the points of every
            dominant beat delineated on its own, before the per-beat median merges them; None on failure and with
            the fiducial_source "average", "wavedet" or "lsim". A dict: ``names`` (tuple of the point names
            p_onset, p_peak, p_offset, qrs_onset, qrs_offset, t_onset, t_peak, t_offset, u_onset, u_peak,
            u_offset: the last axis of the arrays), ``beats`` (1-D int array, the index in ``r_peaks`` of each
            beat delineated: the rows), ``global`` (float array, beats x points: each beat's global multilead
            points) and ``leads`` (float array, beats x leads x points: each beat's points per lead), both in
            0-based samples of the average-beat axis (divide by ``fs`` for seconds; R = avg_center), NaN = the
            beat does not have the point (absent or not delineated; the U columns of ``global`` are NaN: there is
            no global U wave), ``n_failed`` (count of the beats whose delineation raised; they have no row) and
            ``average`` ({"global": dict, "global_extremes": dict, "leads": list of dicts}: the average beat's
            own points before the merge, in the delineator's naming, None = absent, a key left out = not
            delineated). The merge of ecg_delineate_per_beat_median applied to them (wave by wave, the median,
            rounded half to even, over the beats that have the whole wave when these are at least half of the
            beats, n_failed included in the count; otherwise, without a delineated beat, and when the merged wave
            is out of order, the wave of ``average``) gives ``named_points["own"]`` (with global_points
            "multilead") and ``named_points["leads"]`` as they are before the P-synchrony check (7), the
            paced-onset clamp (9) and t_end_global "leads"), ``calibration_fs_mismatch`` (True when the fusion ran
            on an ECG whose fs differs from the calibration's fs_hz; a warning is issued), ``failure`` (None or
            "no R peak found"), ``filters`` (text), ``rr_ms`` and ``rr_next_ms`` (ms), ``p_sync``,
            ``sv_leads``, ``clusters`` ({label: {"n", "points", "p_note"}}), ``beat_p_corr`` (1-D float),
            ``pace_spikes`` and ``pace_spike_ends`` (1-D int, record axis), ``paced_onsets``,
            ``dropped_leads``, ``params`` (the full parameters, internal names), ``mains_hz`` (the mains frequency
            the notch removed, Hz; None when no notch was applied) and ``curves`` (the global curves of the
            average beat's delineation, see ecg_delineate_avg_beat: ``sv`` (uV/ms with the default curve_stat),
            ``t_rms`` and ``p_rms`` (uV), 1-D over the average-beat axis, and ``t_search_end`` (0-based sample);
            None on failure).

    Raises
    ------
    ParamError (a ValueError)
        A parameter that is not valid (among them ``bayes_gate_ms``), or fiducial_source "bayes" with parameters
        that differ from the calibrated ones.
    ValueError
        ``ecg`` and ``lead_names`` do not match, a lead is given twice, no usable lead, an inverted standard lead
        name ("-aVR"), an unknown key or rule value of ``delineator_params`` (ecg_delineate_avg_beat).
    ModuleNotFoundError
        The fusion with wavedet "required" and the optional extra oset[wavedet] not installed.

    References
    ----------
    See the module docstring.

    Authors
    -------
    Reza Sameni, 2026
    """
    p = {
        "hp_cutoff_hz": hp_cutoff_hz, "baseline_method": baseline_method, "baseline_lp_hz": baseline_lp_hz,
        "baseline_median_ms": baseline_median_ms, "baseline_median2_ms": baseline_median2_ms, "mains": mains,
        "remove_pace_spikes": remove_pace_spikes, "pace_spike_half_width_ms": pace_spike_half_width_ms,
        "paced_onset_at_spike": paced_onset_at_spike, "paced_onset_max_ms": paced_onset_max_ms,
        "paced_spike_extra_ms": paced_spike_extra_ms,
        "rpeak_search_ms": rpeak_search_ms, "rpeak_refractory_ms": rpeak_refractory_ms,
        "rpeak_min_energy_frac": rpeak_min_energy_frac, "rpeak_gap_factor": rpeak_gap_factor,
        "cluster_corr": cluster_corr, "cluster_amp_ratio": cluster_amp_ratio,
        "cluster_width_tol_ms": cluster_width_tol_ms, "cluster_tie_beats": cluster_tie_beats, "avg_kind": avg_kind,
        "fiducial_source": "bayes" if fiducial_source is None else fiducial_source,
        "wavedet_params": wavedet_params, "bayes_reference": bayes_reference, "bayes_calibration": bayes_calibration,
        "bayes_gate_ms": bayes_gate_ms, "wavedet": wavedet, "t_end_global": t_end_global,
        "global_curve_leads": global_curve_leads,
        "wavedet_slr_leads": wavedet_slr_leads, "avg_pre_ms": avg_pre_ms, "avg_post_ms": avg_post_ms,
        "avg_post_rr_margin_ms": avg_post_rr_margin_ms,
        "delineator": {} if delineator_params is None else dict(delineator_params), "global_points": global_points,
        "beat_min_corr": beat_min_corr,
        "beat_lag_ms": dict(_core.DEFAULTS["beat_lag_ms"]) if beat_lag_ms is None else dict(beat_lag_ms),
        "beat_p_min_corr_other": beat_p_min_corr_other, "p_sync_min": p_sync_min,
        "cluster_exclude_incomplete": cluster_exclude_incomplete}
    # The default fusion falls back to our delineator when a calibrated param was changed: its biases and
    # covariances hold only for the params it was fitted with. An explicit "bayes" raises instead.
    if fiducial_source is None:
        from oset.ecg.delineation.ecg_delineate_fusion_bayes import _load_calibration
        refs = _load_calibration(bayes_calibration, bayes_reference)["references"]
        if bayes_reference in refs:
            diff = _core.bayes_diff(p, refs[bayes_reference]["methods"]["ours"])
            if diff:
                p["fiducial_source"] = "per_beat_median"
                p["_bayes_fallback"] = diff

    # The leads: standard names, all-NaN or flat leads left out (nothing to delineate), isolated NaN samples
    # linearly interpolated so that the filters see a continuous signal.
    x = np.atleast_2d(np.asarray(ecg, dtype=float))
    names = [lead_name(lead) for lead in lead_names]
    # A samples x leads array (one column per name) is transposed; leads x samples is the documented layout.
    if x.shape[1] == len(names) != x.shape[0]:
        x = x.T
    if x.shape[0] != len(names):
        raise ValueError(f"{x.shape[0]} signals for {len(names)} lead names (ecg is leads x samples)")
    if len(set(names)) != len(names):
        raise ValueError(f"a lead is given twice: {names}")
    rows, leads, dropped = [], [], []
    for row, nm in zip(x, names):
        finite = np.isfinite(row)
        if not finite.any() or np.ptp(row[finite]) == 0:
            dropped.append(nm)
            continue
        if not finite.all():
            idx = np.arange(row.size)
            row = np.interp(idx, idx[finite], row[finite])
        rows.append(row)
        leads.append(nm)
    if not rows:
        raise ValueError("no usable lead in the ECG")
    # The chain, then its results in OSET's fiducial format (0-based samples as floats, NaN for missing).
    res = _core.run(np.vstack(rows), float(fs), tuple(leads), p)
    return _public(res, dropped)


def _public(res, dropped):
    """The public layout of the chain's results: OSET's fiducial names (0-based float samples, NaN for missing) and
    the info dict; `dropped` lists the leads left out before the chain."""
    r = np.asarray(res["r_peaks"], dtype=int)
    nl = len(res["leads"])
    params = {k: v for k, v in res["params"].items() if not k.startswith("_")}
    # The fallback reason: a changed param (before the run) or no calibrated method left (in the fusion).
    fallback = res["fallback"] if res["fallback"] is not None else (res["bayes"] or {}).get("fallback")
    info = {"method": res["params"]["fiducial_source"], "fallback": fallback, "fusion": res["bayes"],
            "partial_window": res["partial_window"], "per_beat_failed": res["per_beat_failed"],
            "per_beat_points": res.get("per_beat_points"),
            "calibration_fs_mismatch": bool((res["bayes"] or {}).get("calibration_fs_mismatch", False)),
            "failure": res["failure"], "filters": res["filters"], "rr_ms": res.get("rr_ms"),
            "rr_next_ms": res.get("rr_next_ms"), "p_sync": res.get("p_sync"), "sv_leads": res.get("sv_leads"),
            "clusters": res.get("clusters", {}),
            "beat_p_corr": np.asarray([_nan(v) for v in res.get("beat_p_corr", [])], dtype=float),
            "pace_spikes": np.asarray(res["pace_spikes"], dtype=int),
            "pace_spike_ends": np.asarray(res["pace_spike_ends"], dtype=int),
            "paced_onsets": res.get("paced_onsets"), "dropped_leads": tuple(dropped), "params": params,
            "mains_hz": res.get("mains_hz"), "curves": res.get("curves")}
    if res["failure"] is not None:
        empty = {k: np.nan for k in FIDUCIALS}
        return {"leads": res["leads"], "r_peaks": r, "beat_labels": np.zeros(0, dtype=int),
                "dominant": np.zeros(0, dtype=bool), "beat_lags": np.zeros(0, dtype=int),
                "cluster_corr": np.zeros(0), "incomplete_beats": np.zeros(0, dtype=int), "template_corr": {},
                "avg_beat": np.zeros((nl, 0)),
                "avg_center": np.nan,
                "avg_beats_used": np.zeros(0, dtype=int), "global_points": dict(empty), "own_points": dict(empty),
                "global_points_multilead": dict(empty), "global_points_extremes": dict(empty),
                "lead_points": {k: np.full(nl, np.nan) for k in list(FIDUCIALS) + list(EXTRA_FIDUCIALS)},
                "beat_points": {k: np.zeros(0) for k in FIDUCIALS}, "named_points": {},
                "ecg_filtered": res["signals"], "info": info}
    c = res["avg_center"]
    # Without the fusion, the own points are the global points.
    own = res["own_points"] or res["global_points"]
    beats = res["beats"]
    waves = sorted({w for d in res["beat_corr"] for w in d})
    template_corr = {w: np.asarray([_nan(d.get(w)) for d in res["beat_corr"]], dtype=float) for w in waves}
    return {
        "leads": res["leads"], "r_peaks": r, "beat_labels": np.asarray(res["labels"], dtype=int),
        "dominant": np.asarray(res["labels"]) == 0, "beat_lags": np.asarray(res["lags"], dtype=int),
        "cluster_corr": np.asarray(res["cluster_corr"], dtype=float),
        "incomplete_beats": r[np.asarray(res["incomplete"], dtype=bool)], "template_corr": template_corr,
        "avg_beat": res["avg"], "avg_center": int(c),
        "avg_beats_used": np.asarray(res["avg_beats_used"], dtype=int),
        "global_points": _fiducial(res["global_points"], c), "own_points": _fiducial(own, c),
        "global_points_multilead": _fiducial(res["global_multilead"], c),
        "global_points_extremes": _fiducial(res["global_extremes"], c),
        "lead_points": _stack(res["avg_points"], [c] * nl, extra=True),
        "beat_points": _stack([b["points"] for b in beats], r),
        "named_points": {"global": dict(res["global_points"]), "own": dict(own),
                         "multilead": dict(res["global_multilead"]), "extremes": dict(res["global_extremes"]),
                         "leads": [dict(d) for d in res["avg_points"]], "beats": [dict(b["points"]) for b in beats]},
        "ecg_filtered": res["signals"], "info": info}
