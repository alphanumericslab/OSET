"""
ecg_strip_viewer_waterfall - ECG preprocessing chain with a one-page overview: leads and baselines,
best lead, heart rate, average beat and beat waterfall.

Revision History:
    2023: First release (MATLAB)
    2026: Rewritten on the current OSET functions (notch_filter_iir instead of iirnotch/filtfilt,
        notch_filter_kalman instead of KFNotch, notch_filter_kalman_adaptive instead of KFNotch2,
        ecg_den_seg_wise_smoother_adaptive instead of ECGSmoothnessPriorsDenoiserBW, jade_r
        instead of jadeR, smoothness_prior_filter_tikhonov instead of TikhonovRegularization,
        ecg_den_wavelet instead of wden, ecg_den_time_domain_gp instead of
        ECGTimeDomainMAPFilter, phase_shifter instead of PhaseShifting,
        avg_beat_calculator_phase_domain instead of MeanECGExtraction); every parameter of the
        chain is an option. Fixes: w2, w3 and w4 were read from w1; Q_factor was undefined in the
        harmonic and Kalman paths; var(x_raw) was taken per sample across the leads in the Kalman
        paths; the source separation called an undefined function, read undefined plot_bss and
        x_den, and returned three rows for two leads; 'PHASE' averaging left the plotted beats
        undefined; the amplitude limits of the average beats clipped averages of one sign (now
        10% margins of the range); the default file names had the typo '_porcessed'. The second
        harmonic is removed with any notch method (it was IIR only); fourth output results.
        Python implementation (0-based max_snr_index and peak_indexes)
    2026: The Kalman notches default to the variances of notch_filter_kalman and
        notch_filter_kalman_adaptive (option kf_tuning = 'notch-defaults'); the original 2006
        rule, a much wider notch, is kf_tuning = 'legacy-2006'
    2026: 'KFNOTCH2' with 'notch-defaults': the innovation window of the adaptation of Q defaults
        to 0.01 s, a duration (was 10 samples at any fs; the same 10 samples at the 1 kHz design
        rate); 'legacy-2006' keeps the original 10 samples
    2026: 'KFNOTCH2' with 'notch-defaults' follows the new scale-invariant defaults of
        notch_filter_kalman_adaptive (R = var(lead), Qbar = 1e-6*var(lead); were R = 1 mV^2,
        Qbar = 1e-4*max(abs(lead))^2); 'legacy-2006' passes defaults='legacy' (R = 1 mV^2,
        unchanged)

Authors:
    Reza Sameni, 2006-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import json

import matplotlib.pyplot as plt
import numpy as np

from oset._compat import mround
from oset.bss.ica.jade_r import jade_r
from oset.ecg.beats.avg_beat_calculator_phase_domain import avg_beat_calculator_phase_domain
from oset.ecg.denoising.ecg_den_seg_wise_smoother_adaptive import ecg_den_seg_wise_smoother_adaptive
from oset.ecg.denoising.ecg_den_time_domain_gp import ecg_den_time_domain_gp
from oset.ecg.denoising.ecg_den_wavelet import ecg_den_wavelet
from oset.ecg.peak_detection.peak_det_likelihood import peak_det_likelihood
from oset.ecg.peak_detection.peak_det_local_search import peak_det_local_search
from oset.ecg.phase.phase_calculator import phase_calculator
from oset.ecg.phase.phase_shifter import phase_shifter
from oset.generic.events.event_stacker import event_stacker
from oset.generic.events.robust_weighted_average import robust_weighted_average
from oset.generic.filters.baseline_filter import baseline_filter
from oset.generic.filters.notch_filter_iir import notch_filter_iir
from oset.generic.filters.notch_filter_kalman import notch_filter_kalman
from oset.generic.filters.notch_filter_kalman_adaptive import notch_filter_kalman_adaptive
from oset.generic.filters.smoothness_prior_filter_tikhonov import smoothness_prior_filter_tikhonov
from oset.plot.plot_multichannel_data import plot_multichannel_data


def _defaults(ttl, diff_order, bl_diff_order):
    """Default options (the values of the original function where it had them)."""
    return {
        "plot_results": 1, "save_output_images": 0, "image_name": f"{ttl}_processed",
        "save_output_files": 0, "file_out_name": f"{ttl}_processed", "plot_bss": 0,
        "build_lead_III": 0, "correct_lead_I_polarity": 0,
        "baseline_removal_method": "MDMDMDMN", "w1": 0.29, "w2": 0.32, "w3": 0.35, "w4": 0.2,  # s
        "bl_diff_order": bl_diff_order, "bl_lambda": 4.8e3 ** bl_diff_order, "bl_fc": None,  # bl_fc in Hz
        "mains_notch_method": "IIRNOTCH", "Q_factor": 40, "remove_2nd_mains_harmonic": 0,
        "kf_tuning": "notch-defaults", "kf_q_ratio": 0.01, "kf_gamma": None, "kf_r_adapt_wlen": 0.1,  # s
        "kf_q": None, "kf_r": None, "kf2_qbar_gain": 1000, "kf2_qbar": None, "kf2_r": None,  # mV^2
        "kf2_q_adapt_wlen": None, "kf_x0": None, "kf_p0": None,
        "apply_source_separation": 0, "bss_num_sources": 2,
        "denoising_method": "BYPASS", "DiffOrder": diff_order, "den_lambda": 9.47 ** diff_order,
        "seg_smoothness": 0.8e-3, "seg_mode": 6, "seg_wlen": 15e-3,  # mV^2 in mode 6; s
        "seg_accuracy": 1e-8, "seg_max_iterations": 250, "seg_forgetting_factor": 1,
        "seg_lcurve_length": 500,
        "wavelet_params": {"TPTR": ["rigrsure"], "SORH": ["s"], "SCAL": ["sln"], "WLEVELS": 4,
                           "WNAME": ["sym5"]},
        "gp_params": {"BEAT_AVG_METHOD": "MEDIAN", "NOISE_VAR_EST_METHOD": "AVGLOWER", "p": 0.5,
                      "avg_bins": 10, "nvar_factor": 3.0, "plotresults": 0},
        "gp_peak_hr": 1.0, "gp_peak_rounds": 3,  # Hz
        "peak_det_params": None, "beat_width_factor": 1.2, "beat_avg_method": "TIME",
        "phase_bins_factor": 0.95, "phase_shift": 0.0,  # rad
        "channel_offset": 2.0,  # mV
    }


def _empty(v):
    """MATLAB isempty for an option value (None, or an empty array; a string is never empty)."""
    return v is None or (not isinstance(v, (str, dict)) and np.size(v) == 0)


def _beat_width(peak_indexes, sig_len, factor):
    """Beat window (samples): factor times the median RR interval (the signal ends count as
    events), made odd so that the R-peak is the centre sample."""
    w = int(mround(factor * np.median(np.diff(np.concatenate([[0], peak_indexes, [sig_len - 1]])))))
    return w + 1 if w % 2 == 0 else w


def _mains_notch(x, fs, f0, p):
    """Removes the line at f0 (Hz) from every lead with the method p['mains_notch_method']."""
    y_iir = notch_filter_iir(x, fs, f0, q=p["Q_factor"])
    if p["mains_notch_method"] == "IIRNOTCH":
        return y_iir
    legacy = p["kf_tuning"] == "legacy-2006"
    y = np.zeros_like(x)
    for ch in range(x.shape[0]):
        if p["mains_notch_method"] == "KFNOTCH":
            Q, R = _kf_variances(x[ch], y_iir[ch], p, legacy)
            # kf_gamma None: 0.99 with 'legacy-2006', the notch_filter_kalman default (1, fixed R) otherwise
            gamma = (0.99 if legacy else None) if _empty(p["kf_gamma"]) else p["kf_gamma"]
            y[ch] = notch_filter_kalman(x[ch], f0, fs, p["kf_r_adapt_wlen"], Q, R, gamma,
                                        p["kf_x0"], p["kf_p0"])[1]
        else:
            if not _empty(p["kf2_q_adapt_wlen"]):
                q_wlen = p["kf2_q_adapt_wlen"]
            elif legacy:
                q_wlen = 9.5 / fs  # the original 10 samples once converted by ceil(q_wlen*fs)
            else:
                # The original 10 samples at the design rate (1 kHz) as a duration
                KF2_Q_ADAPT_WLEN_S = 0.01
                q_wlen = KF2_Q_ADAPT_WLEN_S
            if not _empty(p["kf2_qbar"]):
                qbar = p["kf2_qbar"]
            elif legacy:
                Q, R = _kf_variances(x[ch], y_iir[ch], p, legacy)
                qbar = p["kf2_qbar_gain"] * Q / R
            else:
                qbar = None  # the notch_filter_kalman_adaptive default, 1e-6*var(x)
            # 'legacy-2006': the legacy default R = 1 of notch_filter_kalman_adaptive (unless kf2_r)
            y[ch] = notch_filter_kalman_adaptive(x[ch], f0, fs, q_wlen, qbar, p["kf_x0"], p["kf_p0"],
                                                 p["kf2_r"],
                                                 "legacy" if legacy else "scale-invariant")[1]
    return y


def _kf_variances(x, y_iir, p, legacy):
    """Variances of the Kalman notch of one lead: the given kf_q and kf_r; otherwise, with
    'legacy-2006', the original rule (Q a fraction of the lead variance, R the variance of the
    interference removed by the IIR notch), and with 'notch-defaults' None (the defaults of
    notch_filter_kalman: Q = 1e-4*max(abs(x))^2, R = var(x))."""
    if not _empty(p["kf_q"]):
        Q = p["kf_q"]
    else:
        Q = p["kf_q_ratio"] * np.var(x, ddof=1) if legacy else None
    if not _empty(p["kf_r"]):
        R = p["kf_r"]
    else:
        R = np.var(x - y_iir, ddof=1) if legacy else None
    return Q, R


def _g3(v):
    """MATLAB num2str(v, 3) of a scalar."""
    return "Inf" if v == np.inf else "-Inf" if v == -np.inf else "NaN" if np.isnan(v) else f"{v:.3g}"


def _mat2str3(v):
    """MATLAB mat2str(v, 3) of a row vector."""
    s = " ".join(_g3(x) for x in v)
    return s if len(v) == 1 else f"[{s}]"


def _json_value(v):
    """JSON form of a result as MATLAB's jsonencode writes it (non-finite values as null)."""
    if isinstance(v, np.ndarray):
        if v.ndim == 0:
            return _json_value(v.item())
        return [_json_value(x) for x in v]
    if isinstance(v, (float, np.floating)):
        return float(v) if np.isfinite(v) else None
    if isinstance(v, (np.integer,)):
        return int(v)
    return v


def _waterfall(ax, beat_time, stacked):
    """3-D waterfall of the stacked beats: one line per beat at its beat number (1-based), the
    segments coloured by amplitude (viridis), as MATLAB's waterfall colours its edges."""
    n = stacked.shape[0]
    beat_number = np.arange(1, n + 1)[:, None] * np.ones((1, beat_time.size))
    # One line per beat (the rows of a wireframe), then split into segments coloured by amplitude
    lc = ax.plot_wireframe(np.ones((n, 1)) * beat_time, beat_number, stacked, rstride=1, cstride=0, linewidth=1)
    segs, vals = [], []
    for k in range(n):
        pts = np.column_stack([beat_time, beat_number[k], stacked[k]])
        segs.extend(np.stack([pts[:-1], pts[1:]], axis=1))
        vals.extend(0.5 * (stacked[k, :-1] + stacked[k, 1:]))
    lo, hi = float(stacked.min()), float(stacked.max())
    lc.set_segments(segs)
    lc.set_array(np.asarray(vals))
    lc.set_cmap("viridis")
    lc.set_clim(lo, hi if hi > lo else lo + 1)
    ax.set_xlim(beat_time[0], beat_time[-1])
    ax.set_ylim(1, max(n, 2))
    ax.set_zlim(lo, hi if hi > lo else lo + 1)
    return lc


def ecg_strip_viewer_waterfall(x_raw, fs, f_mains, ttl="", params=None):
    """ECG preprocessing chain with a one-page overview: leads and baselines, best lead, heart
    rate, average beat and beat waterfall.

    Runs a configurable preprocessing chain on a single or multilead ECG and summarizes the
    result in one figure. The chain is:

    1. Lead III (optional, two-lead input only): lead III = II - alpha*I is appended, with
       alpha = 1, or the sign of the inner product of leads I and II when
       ``correct_lead_I_polarity`` is set (a lead I recorded with reversed polarity then still
       gives II - I).
    2. Baseline wander: ``baseline_reference`` is estimated by ``baseline_filter`` (default:
       three moving medians of w1, w2, w3 seconds averaged, then a moving average of w4 seconds).
    3. Mains (power-line) interference at ``f_mains`` (and optionally at 2*f_mains): bypass, a
       zero-phase second-order IIR notch (``notch_filter_iir``, quality factor ``Q_factor``),
       or a Kalman notch smoother (``notch_filter_kalman``, or ``notch_filter_kalman_adaptive``
       whose model-error variance adapts to the innovations). Unless given, the variances of the
       Kalman notches are the defaults of ``notch_filter_kalman`` and
       ``notch_filter_kalman_adaptive`` (kf_tuning 'notch-defaults'), or follow the original
       2006 rule, per lead (kf_tuning 'legacy-2006': Q = kf_q_ratio*var(x) and R the variance of
       the interference removed by the IIR notch; see Notes).
    4. Common-mode correction: x_mains_cancelled - baseline_reference, or
       (``apply_source_separation``) a JADE-based correction: the leads, the difference of leads
       1 and 2 and the baselines are separated by ``jade_r`` into ``bss_num_sources`` sources,
       the baseline of each source (same baseline filter) is removed and the leads are rebuilt
       from the corrected sources.
    5. Denoising: bypass, Tikhonov smoothing (``smoothness_prior_filter_tikhonov``), segment-wise
       smoothness priors with an optimized factor per segment
       (``ecg_den_seg_wise_smoother_adaptive``), wavelet shrinkage (``ecg_den_wavelet``), or the
       time-domain Gaussian-process filter (``ecg_den_time_domain_gp``, R-peaks from
       ``peak_det_local_search`` on lead 1).
    6. Beats: the R-peaks of every lead are detected with ``peak_det_likelihood``; the beats
       (beat_width_factor times the median RR interval, odd) are stacked (``event_stacker``) and
       the beat SNR of the lead is 10*log10 of the energy of its robust weighted average beat
       (``robust_weighted_average``) repeated at every beat over the energy of the residual
       beats (dB). The lead of highest SNR is the best lead; its beats are averaged in time
       ('TIME': mean, median and robust weighted averages of the stacked beats) or in the
       cardiac phase domain ('PHASE': ``phase_calculator``, ``phase_shifter`` and
       ``avg_beat_calculator_phase_domain`` over phase_bins_factor times the median RR interval
       bins).

    Figure (12.5 x 9 inches, the panel positions of the MATLAB version): at the top, every lead
    (raw) with its estimated baseline, stacked ``channel_offset`` apart ('Lead k' labels, k from
    1), titled with the best lead and its SNR (second title line: the SNRs of all leads); below
    it, the denoised best lead with its R-peaks (red circles), then the heart rate (60*fs/RR,
    BPM, plotted at the second R-peak of each pair) on the same time axis; at the bottom left,
    the average beats over all beats in grey ('TIME': robust median and median beats against the
    time from the R-peak, in ms; 'PHASE': the phase-domain median and mean beats against the
    cardiac phase, in rad, over all samples of the best lead); at the bottom right, the beat
    waterfall: the stacked beats of the best lead as a 3-D waterfall (time from the R-peak in ms
    x beat number x amplitude, MATLAB view azimuth 25 and elevation 30 degrees).

    Parameters
    ----------
    x_raw : array_like
        ECG, leads x samples, in mV (a 1-D array for a single lead; a matrix with more rows than
        columns is transposed). The amplitude defaults below (channel_offset, seg_smoothness)
        assume mV.
    fs : float
        Sampling frequency (Hz).
    f_mains : float or None
        Mains (power-line) frequency (Hz), e.g. 50 or 60; it and 2*f_mains (with
        remove_2nd_mains_harmonic) must be below fs/2. Unused (may be None) with
        mains_notch_method 'BYPASS'.
    ttl : str, optional
        Figure title and prefix of the default output file names. Default: '' (no title).
    params : dict, optional
        Options; missing keys or None take the defaults (the values of the original function
        where it had them). The keys and defaults are those of the MATLAB version:

        Output: ``plot_results`` (1 plots the figure, 0 only computes; 1), ``save_output_images``
        (1 saves the figure as <image_name>.png in the current folder; 0), ``image_name``
        (ttl + '_processed'), ``save_output_files`` (1 saves ``results`` as JSON in
        <file_out_name>.json in the current folder; 0), ``file_out_name`` (ttl + '_processed'),
        ``plot_bss`` (1 plots the source separation stages with ``plot_multichannel_data``, five
        figures; 0).

        Leads: ``build_lead_III`` (1 appends lead III = II - alpha*I to a two-lead input, ignored
        otherwise; 0), ``correct_lead_I_polarity`` (1 sets alpha to the sign of the inner
        product of leads I and II, 1 if zero; 0).

        Baseline (``baseline_filter``): ``baseline_removal_method`` ('MDMDMDMN' (default),
        'MD->MD->MD->MN', 'MDMN', 'MNMN', 'TIKHONOV', 'LP' or 'BYPASS'), ``w1``, ``w2``, ``w3``,
        ``w4`` (window lengths of the median and moving average stages, s, rounded to samples;
        'MDMN' and 'MNMN' use w1 and w2; 0.29, 0.32, 0.35, 0.2), ``bl_diff_order``
        (difference order of 'TIKHONOV'; 2), ``bl_lambda`` (smoothness factor of 'TIKHONOV',
        dimensionless; 4.8e3**bl_diff_order, the original rule), ``bl_fc``
        (cut-off frequency of 'LP', Hz; no default: required by 'LP').

        Mains: ``mains_notch_method`` ('IIRNOTCH' (default), 'KFNOTCH' (Kalman notch,
        ``notch_filter_kalman``), 'KFNOTCH2' (adaptive Kalman notch,
        ``notch_filter_kalman_adaptive``) or 'BYPASS'), ``Q_factor`` (quality factor of the IIR
        notch, f_mains over its -3 dB bandwidth; with kf_tuning 'legacy-2006', also the IIR notch
        whose removed component sets R of the Kalman notches; 40), ``remove_2nd_mains_harmonic``
        (1 also removes 2*f_mains, same method; 0), ``kf_tuning`` (default variances of the
        Kalman notches, used for those not given by kf_q, kf_r, kf2_qbar, kf2_r:
        'notch-defaults' (default), the defaults of ``notch_filter_kalman`` (per lead,
        Q = 1e-4*max(abs(lead))^2 and R = var(lead), mV^2; fixed R) and
        ``notch_filter_kalman_adaptive`` (per lead, R = var(lead) and Qbar = 1e-6*var(lead),
        mV^2); 'legacy-2006', the original rule of this function, per lead
        Q = kf_q_ratio*var(lead) and R the variance of the interference removed by the IIR notch
        for 'KFNOTCH' (kf_gamma 0.99), and Qbar = kf2_qbar_gain*Q/R, R = 1 mV^2 (the former
        default of ``notch_filter_kalman_adaptive``, its defaults='legacy') and a 10-sample
        innovation window for 'KFNOTCH2', a wide notch, see Notes), ``kf_q_ratio``
        (Q = kf_q_ratio*var(lead) with kf_tuning 'legacy-2006'; 0.01), ``kf_q``, ``kf_r``
        (model-error and observation variances of 'KFNOTCH', mV^2, the same for all leads; None:
        per lead, the kf_tuning rule), ``kf_gamma`` (adaptation rate of R in 'KFNOTCH', 1: fixed R;
        None: 1, the ``notch_filter_kalman`` default, with 'notch-defaults', 0.99, the original
        value, with 'legacy-2006'), ``kf_r_adapt_wlen`` (window of the adaptation of R in
        'KFNOTCH', s, used when kf_gamma < 1; 0.1, ceil(fs/10) samples as the legacy KFNotch),
        ``kf2_qbar_gain`` (gain of the nominal model-error variance of 'KFNOTCH2' with kf_tuning
        'legacy-2006', Qbar = kf2_qbar_gain*Q/R with Q and R the 'KFNOTCH' variances of the lead,
        kf_q and kf_r or the legacy rule; 1000), ``kf2_qbar`` (nominal model-error variance of
        'KFNOTCH2', mV^2, the same for all leads; None: per lead, the kf_tuning rule),
        ``kf2_r`` (observation variance of 'KFNOTCH2', mV^2; None: per lead, var(lead), the
        default of ``notch_filter_kalman_adaptive``, with 'notch-defaults'; 1, the original, with
        'legacy-2006'), ``kf2_q_adapt_wlen`` (innovation
        window of the adaptation of Q in 'KFNOTCH2', s, converted to ceil(kf2_q_adapt_wlen*fs)
        samples; None: 0.01 s with 'notch-defaults', the original 10 samples at its design rate
        of 1 kHz, the rate of the original paired example, so the duration no longer depends on
        fs; 10 samples at any fs, the original window, with 'legacy-2006'; 9.5/fs gives the
        original 10 samples with 'notch-defaults'), ``kf_x0``, ``kf_p0`` (initial state and
        state covariance of the Kalman notches, see ``notch_filter_kalman``; None: their
        defaults).

        Common mode: ``apply_source_separation`` (1 applies the JADE-based correction, needs at
        least two leads; 0; the legacy spelling ``aply_source_separation`` is accepted),
        ``bss_num_sources`` (number of JADE sources; 2).

        Denoising: ``denoising_method`` ('BYPASS' (default), 'TIKHONOV', 'SEGMENTWISETIKHONOV',
        'WAVELET' or 'GP_FILTER'), ``DiffOrder`` (difference order of 'TIKHONOV' and
        'SEGMENTWISETIKHONOV'; 2), ``den_lambda`` (smoothness factor of 'TIKHONOV',
        dimensionless; 9.47**DiffOrder), ``seg_smoothness`` (smoothness factor of
        'SEGMENTWISETIKHONOV', its meaning depends on seg_mode, in mode 6 a squared amplitude,
        mV^2; 0.8e-3), ``seg_mode`` (0..7, see ``ecg_den_seg_wise_smoother_adaptive``; 6),
        ``seg_wlen`` (segment length, s, rounded to samples; 0.015), ``seg_accuracy``,
        ``seg_max_iterations``, ``seg_forgetting_factor``, ``seg_lcurve_length`` (bisection
        accuracy, maximum iterations, forgetting factor and number of L-curve points; 1e-8, 250,
        1, 500), ``wavelet_params`` (``ecg_den_wavelet`` parameters for 'WAVELET'; default
        {'TPTR': ['rigrsure'], 'SORH': ['s'], 'SCAL': ['sln'], 'WLEVELS': 4, 'WNAME': ['sym5']},
        one configuration, the original wden call), ``gp_params`` (``ecg_den_time_domain_gp``
        parameters for 'GP_FILTER'; default {'BEAT_AVG_METHOD': 'MEDIAN',
        'NOISE_VAR_EST_METHOD': 'AVGLOWER', 'p': 0.5, 'avg_bins': 10, 'nvar_factor': 3,
        'plotresults': 0}), ``gp_peak_hr`` (expected heart rate of the R-peak search of
        'GP_FILTER', Hz; 1), ``gp_peak_rounds`` (rounds of that search,
        ``peak_det_local_search``; 3).

        Beats: ``peak_det_params`` (``peak_det_likelihood`` parameters; None: its defaults),
        ``beat_width_factor`` (beat window over the median RR interval; 1.2),
        ``beat_avg_method`` ('TIME' (default) or 'PHASE'), ``phase_bins_factor`` (number of
        phase bins over the median RR interval in samples, for 'PHASE'; 0.95), ``phase_shift``
        (phase shift of the cardiac phase, rad, for 'PHASE'; 0).

        Figure: ``channel_offset`` (vertical distance between the leads of the top panel, mV; 2).

    Returns
    -------
    x_denoised : ndarray
        Denoised ECG (leads x samples, mV).
    baseline_reference : ndarray
        Estimated baseline wander (leads x samples, mV).
    x_mains_cancelled : ndarray
        ECG after the mains notch (leads x samples, mV).
    results : dict
        Intermediate results (also the saved JSON): x_raw (the input, with lead III when built),
        baseline_reference, x_mains_cancelled, x_common_mode_den (after the common-mode
        correction), x_denoised, peaks_all_channels (R-peak impulse trains, leads x samples),
        snr (beat SNR of each lead, dB; -inf for a lead without R-peaks), max_snr, max_snr_index
        (best lead, 0-based), peaks and peak_indexes (R-peaks of the best lead, 0-based),
        lead_I_polarity (alpha), beat_time (ms, from the R-peak), stacked_beats (beats x
        samples), ECG_mean and ECG_median (plain mean and median of the stacked beats),
        ECG_robust_mean, ECG_var_mn, ECG_robust_median, ECG_var_md (robust weighted averages and
        variances; with 'PHASE', the phase-domain mean and median beats and the squared standard
        deviation of each bin), mean_phase (rad, the phase of each bin with 'PHASE'; empty with
        'TIME').

    Raises
    ------
    ValueError
        For an undefined method, 'LP' without bl_fc, notch frequencies outside (0, fs/2), source
        separation of a single lead, no R-peak on any lead, or 'PHASE' with fewer than two
        R-peaks on the best lead.

    Notes
    -----
    - The default variances of the Kalman notches (kf_tuning 'notch-defaults') are those of
      ``notch_filter_kalman`` and ``notch_filter_kalman_adaptive``. The original 2006 rule
      (kf_tuning 'legacy-2006') gives a wide notch that also removes part of the ECG: Q is large
      (1% of the lead variance) and R, the variance of the interference removed by the IIR
      notch, is small, whereas ``notch_filter_kalman`` models R as the variance of the signal of
      interest. On leads I, II and III of the PTB sample record ecg_0008 (25 s,
      0.25-80 Hz, 50 Hz mains), the RMS change of the output against the input is 0.6-1.5% with
      the IIR notch; 6.6-20% ('KFNOTCH') and 0.5-1.7% ('KFNOTCH2'; 0.4-7.7% with the former
      ``notch_filter_kalman_adaptive`` defaults R = 1 mV^2 and Qbar = 1e-4*max(abs(lead))^2) with
      'notch-defaults'; 44-70% ('KFNOTCH') and 99.9% ('KFNOTCH2') with 'legacy-2006'. Give kf_q
      and kf_r (or kf2_qbar and kf2_r) to set the notch width directly.
    - The initial state covariance of the Kalman notches defaults to that of
      ``notch_filter_kalman`` and ``notch_filter_kalman_adaptive`` (1e4 times the power of the
      lead, times the identity); the legacy KFNotch and KFNotch2 used 1000*Q and 2*Qbar. Only the
      first fraction of a second differs (give kf_p0 for the legacy value).
    - The segment-wise denoiser runs ``ecg_den_seg_wise_smoother_adaptive`` with legacy=False;
      in mode 6 this differs from the legacy ECGSmoothnessPriorsDenoiserBW only for an infinite
      first-round factor.
    - The GP filter uses the R-peaks of lead 1 for all leads.
    - The figure is that of the MATLAB version; the waterfall is drawn as lines coloured by
      amplitude (MATLAB's waterfall also fills each beat with a white curtain), and the font
      sizes are those of MATLAB scaled by 0.72. The JSON file writes non-finite values as null
      (as MATLAB's jsonencode) and 0-based indexes.

    Examples
    --------
    Lead I of a 1 kHz record in mV, 50 Hz mains, default chain, figure only:

    >>> xd, bl, xm, res = ecg_strip_viewer_waterfall(ecg[0], 1000, 50, "Record 1")  # doctest: +SKIP

    Two leads, lead III built, Kalman notch, wavelet denoising, phase averaging:

    >>> params = {"build_lead_III": 1, "mains_notch_method": "KFNOTCH",
    ...           "denoising_method": "WAVELET", "beat_avg_method": "PHASE"}
    >>> xd, bl, xm, res = ecg_strip_viewer_waterfall(ecg[:2], 1000, 50, "Record 1",
    ...                                               params)  # doctest: +SKIP
    """
    ttl = "" if ttl is None else ttl
    params_in = dict(params or {})
    if "aply_source_separation" in params_in and "apply_source_separation" not in params_in:
        params_in["apply_source_separation"] = params_in["aply_source_separation"]  # legacy spelling
    diff_order = params_in.get("DiffOrder")
    bl_diff_order = params_in.get("bl_diff_order")
    p = _defaults(ttl, 2 if _empty(diff_order) else diff_order, 2 if _empty(bl_diff_order) else bl_diff_order)
    p.update({k: v for k, v in params_in.items() if k in p and not _empty(v)})

    # Leads x samples (a single lead, or more rows than columns, is transposed)
    x_raw = np.atleast_2d(np.asarray(x_raw, dtype=float))
    if x_raw.shape[1] < x_raw.shape[0]:
        x_raw = x_raw.T
    x_raw = x_raw.copy()

    # 1. Lead III from leads I and II (two-lead input only)
    alpha = 1.0
    if x_raw.shape[0] == 2 and p["build_lead_III"]:
        if p["correct_lead_I_polarity"]:  # polarity of lead I relative to lead II
            alpha = float(np.sign(np.sum(x_raw[0] * x_raw[1]))) or 1.0
        x_raw = np.vstack([x_raw, x_raw[1] - alpha * x_raw[0]])
    num_ch, sig_len = x_raw.shape

    # 2. Baseline wander
    bl_params = {"wlen1": int(mround(p["w1"] * fs)), "wlen2": int(mround(p["w2"] * fs)),
                 "wlen3": int(mround(p["w3"] * fs)), "wlen4": int(mround(p["w4"] * fs)),
                 "DiffOrder": p["bl_diff_order"], "lambda": p["bl_lambda"], "fc": p["bl_fc"], "fs": fs}
    if p["baseline_removal_method"] == "LP" and _empty(p["bl_fc"]):
        raise ValueError("baseline_removal_method 'LP' needs params['bl_fc'] (Hz)")
    baseline_reference = np.atleast_2d(baseline_filter(x_raw, p["baseline_removal_method"], bl_params)[0])

    # 3. Mains interference at f_mains (and 2*f_mains)
    method = p["mains_notch_method"]
    if p["kf_tuning"] not in ("notch-defaults", "legacy-2006"):
        raise ValueError("kf_tuning must be 'notch-defaults' or 'legacy-2006'")
    if method == "BYPASS":
        x_mains_cancelled = x_raw.copy()
    elif method in ("IIRNOTCH", "KFNOTCH", "KFNOTCH2"):
        f_notch = [] if f_mains is None else [f_mains, 2 * f_mains] if p["remove_2nd_mains_harmonic"] else [f_mains]
        if not f_notch or any(f <= 0 or f >= fs / 2 for f in f_notch):
            raise ValueError(f"the notch frequencies ({f_notch} Hz) must lie in (0, fs/2)")
        x_mains_cancelled = x_raw.copy()
        for f0 in f_notch:
            x_mains_cancelled = _mains_notch(x_mains_cancelled, fs, f0, p)
    else:
        raise ValueError("Notch filter option undefined")

    # 4. Common-mode correction: baseline removal, or JADE-based correction
    if p["apply_source_separation"]:
        if num_ch < 2:
            raise ValueError("source separation needs at least two leads")
        x_diff = x_mains_cancelled[0] - x_mains_cancelled[1]
        x_aug = np.vstack([x_mains_cancelled, x_diff, baseline_reference])
        W = np.real(jade_r(x_aug, p["bss_num_sources"]))
        s = W @ x_aug
        baseline_s = np.atleast_2d(baseline_filter(s, p["baseline_removal_method"], bl_params)[0])
        s_den = s - baseline_s
        x_common_mode_den = np.real(np.linalg.pinv(W) @ s_den)[:num_ch]  # the rows of the leads
        if p["plot_bss"]:
            plot_multichannel_data(x_aug, x_aug.shape[0], "b", fs, "BSS stage signal xaug")
            plot_multichannel_data(s, s.shape[0], "r", fs, "BSS stage source signal s")
            plot_multichannel_data(baseline_s, baseline_s.shape[0], "g", fs, "BSS stage baselines")
            plot_multichannel_data(s_den, s_den.shape[0], "m", fs, "BSS stage baseline removed")
            plot_multichannel_data(x_common_mode_den, num_ch, "k", fs, "BSS stage x-common-mode-den")
    else:
        x_common_mode_den = x_mains_cancelled - baseline_reference

    # 5. Denoising
    den = p["denoising_method"]
    if den == "BYPASS":
        x_denoised = x_common_mode_den.copy()
    elif den == "TIKHONOV":
        x_denoised = smoothness_prior_filter_tikhonov(x_common_mode_den, p["DiffOrder"], p["den_lambda"])
    elif den == "SEGMENTWISETIKHONOV":
        x_denoised = ecg_den_seg_wise_smoother_adaptive(
            x_common_mode_den, p["seg_smoothness"], p["seg_mode"], p["DiffOrder"], int(mround(p["seg_wlen"] * fs)),
            p["seg_accuracy"], p["seg_max_iterations"], p["seg_forgetting_factor"], p["seg_lcurve_length"])[1]
    elif den == "WAVELET":
        x_denoised = ecg_den_wavelet(x_common_mode_den, p["wavelet_params"])[0]
    elif den == "GP_FILTER":
        gp_peaks = peak_det_local_search(x_common_mode_den[0], p["gp_peak_hr"] / fs, None, p["gp_peak_rounds"])[0]
        x_denoised = ecg_den_time_domain_gp(x_common_mode_den, gp_peaks, dict(p["gp_params"]))[0]
    else:
        raise ValueError("Denoising filter option undefined")
    x_denoised = np.atleast_2d(np.asarray(x_denoised, dtype=float)).reshape(num_ch, sig_len)

    # 6. R-peaks and beat SNR of every lead
    peaks_all_channels = np.zeros((num_ch, sig_len))
    snr = np.full(num_ch, -np.inf)
    for ch in range(num_ch):
        pk_params = None if p["peak_det_params"] is None else dict(p["peak_det_params"])
        peaks_ch, peak_indexes = peak_det_likelihood(x_denoised[ch], fs, pk_params)[:2]
        peaks_all_channels[ch] = peaks_ch
        peak_indexes = np.asarray(peak_indexes, dtype=int)
        if peak_indexes.size == 0:
            continue
        width = _beat_width(peak_indexes, sig_len, p["beat_width_factor"])
        stacked, _ = event_stacker(x_denoised[ch], peak_indexes, width)
        rep = np.ones((peak_indexes.size, 1)) * robust_weighted_average(stacked)[0]
        noise = stacked - rep
        snr[ch] = 10 * np.log10(np.sum(rep ** 2) / np.sum(noise ** 2))
    if not np.any(peaks_all_channels):
        raise ValueError("no R-peak was detected on any lead")

    # Best lead: the highest beat SNR
    max_snr_index = int(np.argmax(np.where(np.isnan(snr), -np.inf, snr)))  # NaN skipped, as MATLAB max
    max_snr = float(snr[max_snr_index])
    peaks = peaks_all_channels[max_snr_index].copy()
    peak_indexes = np.flatnonzero(peaks)
    num_beats = peak_indexes.size
    event_width = _beat_width(peak_indexes, sig_len, p["beat_width_factor"])
    stacked_beats, _ = event_stacker(x_denoised[max_snr_index], peak_indexes, event_width)
    ecg_mean = np.mean(stacked_beats, axis=0)
    ecg_median = np.median(stacked_beats, axis=0)
    mean_phase = np.zeros(0)
    pphase = None
    if p["beat_avg_method"] == "TIME":
        rwa = robust_weighted_average(stacked_beats)
        ecg_robust_mean, ecg_var_mn, ecg_robust_median, ecg_var_md = rwa[:4]
    elif p["beat_avg_method"] == "PHASE":
        if num_beats < 2:
            raise ValueError("'PHASE' averaging needs at least two R-peaks on the best lead")
        pphase = phase_shifter(phase_calculator(peaks)[0], p["phase_shift"])
        bins = int(mround(p["phase_bins_factor"] * np.median(np.diff(np.concatenate([[0], peak_indexes,
                                                                                     [sig_len - 1]])))))
        ecg_robust_mean, ecg_std_phase, mean_phase, ecg_robust_median = avg_beat_calculator_phase_domain(
            x_denoised[max_snr_index], pphase, bins, 0)[:4]
        ecg_var_mn = np.asarray(ecg_std_phase) ** 2
        ecg_var_md = ecg_var_mn.copy()
    else:
        raise ValueError("Undefined beat averaging method")
    # Time from the R-peak (ms; the R-peak is the centre sample of the odd window)
    beat_time = 1000.0 * (np.arange(event_width) - (event_width - 1) / 2) / fs

    results = {
        "x_raw": x_raw, "baseline_reference": baseline_reference, "x_mains_cancelled": x_mains_cancelled,
        "x_common_mode_den": x_common_mode_den, "x_denoised": x_denoised,
        "peaks_all_channels": peaks_all_channels, "snr": snr, "max_snr": max_snr,
        "max_snr_index": max_snr_index, "peaks": peaks, "peak_indexes": peak_indexes,
        "lead_I_polarity": alpha, "beat_time": beat_time, "stacked_beats": stacked_beats,
        "ECG_mean": ecg_mean, "ECG_median": ecg_median, "ECG_robust_mean": np.asarray(ecg_robust_mean),
        "ECG_var_mn": np.asarray(ecg_var_mn), "ECG_robust_median": np.asarray(ecg_robust_median),
        "ECG_var_md": np.asarray(ecg_var_md), "mean_phase": np.asarray(mean_phase),
    }

    if p["plot_results"]:
        # MATLAB's 1250 x 900-pixel figure is about 17.4 x 12.5 inches (72 pixels per inch), so its
        # font sizes are 0.72 times smaller relative to the figure than in this 12.5 x 9-inch figure
        font_size = 10
        t = np.arange(sig_len) / fs
        fig = plt.figure(figsize=(12.5, 9))

        # Leads and their baselines, stacked channel_offset apart
        ax = fig.add_axes([0.05, 0.63, 0.92, 0.29])
        label_index = int(mround(0.95 * sig_len)) - 1  # position of the lead labels
        for ch in range(num_ch):
            offset = ch * p["channel_offset"]
            ax.plot(t, x_raw[ch] - offset, linewidth=1)
            ax.plot(t, baseline_reference[ch] - offset, linewidth=2)
            ax.text(t[label_index], baseline_reference[ch, label_index] - offset - 0.15 * p["channel_offset"],
                    f"Lead {ch + 1}", fontsize=font_size)
        ax.grid(True)
        ax.set_ylabel("Amplitude (mV)", fontsize=font_size)
        ax.tick_params(labelsize=font_size)
        if num_ch > 1:
            note = ", Note: Lead 1 inverted" if alpha < 0 else " "
            ax.set_title(f"{ttl}, highest SNR lead: #{max_snr_index + 1}, SNR={_g3(max_snr)}dB\n"
                         f"Channel SNRs (dB)= {_mat2str3(snr)}{note}", fontsize=font_size)
        else:
            ax.set_title(f"{ttl}, lead #{max_snr_index + 1}, SNR={_g3(max_snr)}dB", fontsize=font_size)
        ax.set_xlim(t[0], t[-1])

        # Denoised best lead with its R-peaks
        ax = fig.add_axes([0.05, 0.48, 0.92, 0.10])
        ax.plot(t, x_denoised[max_snr_index], linewidth=1)
        ax.plot(t[peak_indexes], x_denoised[max_snr_index, peak_indexes], "o", color="r",
                markerfacecolor="none", markersize=10)
        ax.set_title(f"Highest SNR lead #{max_snr_index + 1} and R-peaks", fontsize=font_size)
        ax.set_ylabel("Amplitude (mV)", fontsize=font_size)
        ax.tick_params(labelsize=font_size)
        ax.set_xticklabels([])
        ax.grid(True)
        ax.set_xlim(t[0], t[-1])

        # Heart rate (BPM) at the second R-peak of each pair
        ax = fig.add_axes([0.05, 0.36, 0.92, 0.10])
        hr = 60.0 * fs / np.diff(peak_indexes)
        ax.plot(t[peak_indexes[1:]], hr, linewidth=1)
        ax.plot(t[peak_indexes[1:]], hr, "o", color="r", markerfacecolor="none")
        ax.set_ylabel("HR (BPM)", fontsize=font_size)
        ax.set_xlabel("time (s)", fontsize=font_size)
        ax.tick_params(labelsize=font_size)
        ax.grid(True)
        ax.set_xlim(t[0], t[-1])

        # Average beats over all beats (the averages are drawn over the beats: zorder)
        ax = fig.add_axes([0.05, 0.05, 0.41, 0.27])
        if p["beat_avg_method"] == "TIME":
            h1 = ax.plot(beat_time, ecg_robust_median, linewidth=3, zorder=3)[0]
            h2 = ax.plot(beat_time, ecg_median, linewidth=3, zorder=3)[0]
            h0 = ax.plot(beat_time, stacked_beats.T, color=(0.7, 0.7, 0.7), zorder=1)[0]
            ax.legend([h1, h2, h0], ["Robust Median Beat", "Median Beat", "All beats"], loc="best",
                      fontsize=font_size - 1)
            ax.set_xlabel("time (ms)", fontsize=font_size)
            x_lim = (beat_time[0], beat_time[-1])
            avg = np.concatenate([np.ravel(ecg_robust_median), ecg_median])
        else:
            # All samples of the best lead against the phase, broken at the phase wraps
            x_ph = x_denoised[max_snr_index].copy()
            ph = np.asarray(pphase, dtype=float).ravel().copy()
            wraps = np.append(np.abs(np.diff(ph)) > np.pi, False)
            x_ph[wraps] = np.nan
            ph[wraps] = np.nan
            h1 = ax.plot(mean_phase, ecg_robust_median, linewidth=3, zorder=3)[0]
            h2 = ax.plot(mean_phase, ecg_robust_mean, linewidth=3, zorder=3)[0]
            h0 = ax.plot(ph, x_ph, color=(0.7, 0.7, 0.7), zorder=1)[0]
            ax.legend([h1, h2, h0], ["Phase-domain Median Beat", "Phase-domain Mean Beat", "All beats"],
                      loc="best", fontsize=font_size - 1)
            ax.set_xlabel("phase (rad.)", fontsize=font_size)
            x_lim = (-np.pi, np.pi)
            avg = np.concatenate([np.ravel(ecg_robust_median), np.ravel(ecg_robust_mean)])
        ax.grid(True)
        ax.set_ylabel("Amplitude (mV)", fontsize=font_size)
        ax.tick_params(labelsize=font_size)
        # Amplitude axis: range of the averages with 10% margins (np.spacing guards a flat average)
        lo, hi = float(np.min(avg)), float(np.max(avg))
        pad = 0.1 * max(hi - lo, np.spacing(max(abs(lo), abs(hi)) + 1))
        ax.set_xlim(*x_lim)
        ax.set_ylim(lo - pad, hi + pad)

        # Beat waterfall of the best lead (MATLAB view(25, 30): matplotlib azimuth 25 - 90)
        ax = fig.add_axes([0.55, 0.05, 0.41, 0.27], projection="3d")
        _waterfall(ax, beat_time, stacked_beats)
        ax.set_xlabel("time (ms)", fontsize=font_size + 1)
        ax.set_ylabel("beat index", fontsize=font_size + 1)
        ax.set_zlabel("Amplitude (mV)", fontsize=font_size + 1)
        ax.tick_params(labelsize=font_size + 1)
        ax.view_init(elev=30, azim=25 - 90)

        if p["save_output_images"]:
            fig.savefig(f"{p['image_name']}.png")

    if p["save_output_files"]:
        with open(f"{p['file_out_name']}.json", "w") as fid:
            json.dump({k: _json_value(v) for k, v in results.items()}, fid)

    return x_denoised, baseline_reference, x_mains_cancelled, results
