"""
peak_det_likelihood - Probabilistic R-peak detector with multi-criteria peak
refinement and an R-peak likelihood.

Revision History:
    2021: First release
    2023: Replaced deprecated function PeakDetectionProbabilistic
    2023: Expanded excess peak rejection functions
    2026: Python port (0-based indexes; params as a dict).
    2026: Non-default options that errored now run: saturate = False, the
        OMIT_* flags given explicitly (their sub-parameters are set whenever
        the criterion runs), peak_amps_hist_prctile, NUM_VOTES_TO_KEEP_PEAK,
        left_pad_len/right_pad_len, power_env_wlen2, filter_type
        'GAUSSIAN_MATCHED_FILTER' and 'MULT_MATCHED_FILTER_ENV' (output
        cropped to the padded length) and 'BYPASS' with saturation. Defaults
        unchanged.
    2026: Multichannel input: the peak search ran over the interleaved
        channels; multichannel peaks are now the peaks of the multilead power
        envelope (single-channel results unchanged). New MULTILEAD_MODE 'EIG'
        and 'EIG-ENV' (principal components of the QRS-band leads).
    2026: OMIT_LOW_POWER_BEATS: the STD of zero-padded boundary beats is
        rescaled by sqrt((event_width-1)/(num_non_zeros-1)).
        OMIT_BEATS_MOST_IMPACTED_BY_PRE_PROC kept the most impacted beats (the
        opposite of its name); it now omits them (the detected peaks were
        unchanged on the test records; qrs_likelihood rises at the R peaks),
        and its settings are params fields. The 'BEAT-STD' vote has its own
        flag OMIT_BEAT_STD_OUTLIER_BEATS (it shared OMIT_LOW_CORRCOEF_BEATS
        with the 'CORRCOEF' vote). Help rewritten.
    2026: filter_type 'WAVELET': the analysis (modwt) now uses wden_type as
        the synthesis (imodwt) does; it always used 'sym4' (default unchanged).
    2026: New HRV_INCR_CANDIDATE ('SNR', default and unchanged, or 'RR'): the
        beat tested by OMIT_BEAT_HRV_INCR_BEATS (help: measured effect).
    2026 (v5.1.0): A record or segment that is constant on every channel returns no peaks, and a
        constant channel of a multichannel record is no longer turned into NaN by the matched-filter
        enhancement (both raised "Expected input signal to be finite."; a zero segment stopped
        peak_det_likelihood_long_recs). PEAK_SIGN and envelope_to_peak_search_wlen given as None
        (or empty) take their defaults, as the help says; so does an empty vote weight.

Authors:
    Reza Sameni, 2009-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import warnings

import numpy as np

from oset._compat import filtfilt, imodwt, modwt, mround, prctile, std, var
from oset.generic.events.event_stacker import event_stacker
from oset.generic.events.robust_weighted_average import robust_weighted_average
from oset.generic.filters.baseline_sliding_window import baseline_sliding_window
from oset.generic.filters.lp_filter_zero_phase import lp_filter_zero_phase
from oset.generic.filters.saturation_tanh import saturation_tanh


# Helpers
def _say(params, msg):
    """Print msg in verbose mode."""
    if params["verbose"]:
        print(msg)


def _default(params, key, value, verbose_label=None):
    """MATLAB: if ~isfield(params, key) || isempty(params.key), params.key = value."""
    v = params.get(key)
    if v is None or (np.size(v) == 0 and not isinstance(v, str)):
        params[key] = value
        _say(params, f"{verbose_label or 'params.' + key} = {value}")
        return True
    return False


def _given(params, key):
    """MATLAB: isfield(params, key) && ~isempty(params.key)."""
    v = params.get(key)
    return not (v is None or (np.size(v) == 0 and not isinstance(v, str)))


def _impulses(n, idx):
    """Impulse train of length n with ones at idx."""
    p = np.zeros(n)
    p[np.asarray(idx, dtype=int)] = 1
    return p


def _width(peak_indexes):
    """Odd beat window length: the median RR interval rounded to an odd number of samples."""
    return 2 * mround(np.median(np.diff(peak_indexes)) / 2) + 1


def _nanargmax(v):
    """MATLAB max() with NaNs: maximum and index ignoring NaN; (NaN, 0) if all are NaN."""
    v = np.asarray(v, dtype=float)
    if np.all(np.isnan(v)):
        return np.nan, 0
    i = int(np.nanargmax(v))
    return v[i], i


def _matlab_mode(v):
    """MATLAB mode(): most frequent value, smallest value on ties."""
    vals, counts = np.unique(v, return_counts=True)
    return vals[np.flatnonzero(counts == counts.max())[0]]


def _plot(data, before, after, title):
    """Diagnostic plot of the peaks before and after a refinement step."""
    import matplotlib.pyplot as plt

    n = np.arange(len(data))
    plt.figure()
    plt.plot(n, data)
    plt.plot(n[before], data[before], "gx", markersize=18)
    plt.plot(n[after], data[after], "ro", markersize=18)
    plt.legend(["data", "input peaks", "refined peaks"])
    plt.title(title)
    plt.grid(True)


# Refinement criteria (MATLAB local functions of the same purpose)
def _find_closest_peaks(data, candidates, half_wlen, mode, plot_results):
    """Relocate candidates to the closest signal peaks (data: channels x samples).

    Single channel: the peak of the signal in the window, with the polarity given by `mode`
    (PEAK_SIGN). Multichannel: the peak of the multilead power envelope (the sum over channels of
    the squared samples) in the window; polarity does not enter. The leads peak at different times,
    so a multilead R time is a consensus time and may differ from any single lead's peak.
    """
    data = np.atleast_2d(np.asarray(data, dtype=float))
    candidates = np.asarray(candidates, dtype=int)
    sig_len = data.shape[1]
    if mode not in ("AUTO-BEAT-WISE", "AUTO", "POS", "NEG", "ABS"):
        raise ValueError("Undefined peak sign detection mode.")
    single = data.shape[0] == 1
    if single:
        x = data[0]
        pol = np.sign(x[candidates])
        pol_dom = _matlab_mode(pol) if len(candidates) else 0.0
    else:
        x = np.sum(data ** 2, axis=0)  # multilead power envelope: unsigned, no lead dominates by its sign
    out = []
    for jj, c in enumerate(candidates):
        lo, hi = max(0, c - half_wlen), min(sig_len - 1, c + half_wlen)
        seg = x[lo:hi + 1]
        if not single:
            score = seg
        elif mode == "AUTO-BEAT-WISE":
            score = pol[jj] * seg
        elif mode == "AUTO":
            score = pol_dom * seg
        elif mode == "POS":
            score = seg
        elif mode == "NEG":
            score = -seg
        else:  # "ABS"
            score = np.abs(seg)
        out.append(lo + int(np.argmax(score)))
    out = np.array(out, dtype=int)
    if plot_results:
        _plot(data[0], candidates, out, "find_closest_peaks")
    return out


def _too_close_low_amp(data, candidates, half_wlen, mode, plot_results):
    """Keep the candidates that are the maximum ('POS') or minimum ('NEG') of data within +/- half_wlen.

    Of two candidates closer than the window, only the larger survives.
    """
    n = len(data)
    out = []
    for c in candidates:
        seg = data[max(0, c - half_wlen):min(n - 1, c + half_wlen) + 1]
        if (mode == "POS" and np.max(seg) == data[c]) or (mode == "NEG" and np.min(seg) == data[c]):
            out.append(c)
    out = np.array(out, dtype=int)
    if plot_results:
        _plot(data, candidates, out, "refine_peaks_too_close_low_amp")
    return out


def _low_amp_prctile(env, peak_indexes, method, pparam, plot_results):
    """Keep the peaks whose env value reaches the pparam-th percentile ('PRCTILE') or the level pparam ('LEVEL')."""
    th = prctile(env[peak_indexes], pparam) if method == "PRCTILE" else pparam
    out = peak_indexes[env[peak_indexes] >= th]
    if plot_results:
        _plot(env, peak_indexes, out, "refine_peaks_low_amp_peaks_prctile")
    return out, _impulses(len(env), out)


def _low_amp_prctile_fraction(data, peak_indexes, pp, plot_results):
    """Omit the peaks below percentile_fraction times the percentile-th percentile of the peak amplitudes."""
    amps = data[peak_indexes]
    out = peak_indexes[~(amps < pp["percentile_fraction"] * prctile(amps, pp["percentile"]))]
    if plot_results:
        _plot(data, peak_indexes, out, "refine_peaks_low_amp_peaks_prctile_fraction")
    return out, _impulses(len(data), out)


def _high_amp_std(data, peak_indexes, k_sigma, plot_results):
    """Omit the peaks more than k_sigma STDs from the mean peak amplitude."""
    amps = data[peak_indexes]
    out = peak_indexes[~(np.abs(amps - np.mean(amps)) > k_sigma * std(amps))]
    if plot_results:
        _plot(data, peak_indexes, out, "refine_peaks_high_amp_std")
    return out, _impulses(len(data), out)


def _waveform_similarity(data, peak_indexes, pp, method, plot_results):
    """Omit the outliers of the beat-to-beat similarity (self-similarity excluded).

    'CORR' and 'CORRCOEF': median inner product or correlation coefficient below
    percentile_fraction times its percentile-th percentile; 'ABS-CORRCOEF': mean correlation
    coefficient below beat_corrcoef_th; 'NEG-CORR': negative mean correlation coefficient;
    'BEAT-STD': mean correlation coefficient more than k_sigma STDs from its average.
    """
    stacked = event_stacker(data, peak_indexes, _width(peak_indexes))[0]
    nb = stacked.shape[0]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        if method == "CORR":
            rho = stacked @ stacked.T
        else:
            rho = np.corrcoef(stacked)
        rho = rho + np.diag(np.full(nb, np.nan))
        if method in ("CORR", "CORRCOEF"):
            avg = np.nanmedian(rho, axis=0)
            omit = avg < pp["percentile_fraction"] * prctile(avg, pp["percentile"])
        elif method == "ABS-CORRCOEF":
            avg = np.nanmean(rho, axis=0)
            omit = avg < pp["beat_corrcoef_th"]
        elif method == "NEG-CORR":
            omit = np.nanmean(rho, axis=0) < 0
        elif method == "BEAT-STD":
            avg = np.nanmean(rho, axis=0)
            omit = np.abs(avg - np.mean(avg)) > pp["k_sigma"] * std(avg)
        else:
            raise ValueError("undefined mode")
    out = peak_indexes[~omit]
    if plot_results:
        _plot(data, peak_indexes, out, f"refine_peaks_waveform_similarity: {method}")
    return out, _impulses(len(data), out)


def _low_power_beats(data, peak_indexes, max_amp_prctile, frac_th, plot_results):
    """Omit the beats whose STD is below frac_th times the max_amp_prctile-th percentile of the beat STDs."""
    w = _width(peak_indexes)
    stacked, nnz = event_stacker(data, peak_indexes, w)
    with np.errstate(divide="ignore", invalid="ignore"):
        # The STD of the zero-padded boundary beats is rescaled by the square root
        # of (w - 1)/(nnz - 1): their variance is scaled down by that ratio
        sb = std(stacked, axis=1) * np.sqrt((w - 1) / (nnz - 1))
    out = peak_indexes[~(sb < frac_th * prctile(sb, max_amp_prctile))]
    if plot_results:
        _plot(data, peak_indexes, out, "refine_peaks_low_power_beats")
    return out, _impulses(len(data), out)


def _low_likelihood(data, peak_indexes, qrs_likelihood, th, half_wlen, plot_results):
    """Keep the peaks at the local maxima (within +/- half_wlen) of the amplitude-weighted likelihood that reach th."""
    data2 = np.atleast_2d(data)
    n = data2.shape[1]
    sig_abs = np.sqrt(np.mean(data2**2, axis=0))
    if np.max(sig_abs) > 0:
        lik = qrs_likelihood * sig_abs / np.max(sig_abs)
    else:
        raise ValueError("signal_likelihood is undefined for an all-zero signal")
    out = [i for i in np.flatnonzero(lik >= th)
           if np.max(lik[max(0, i - half_wlen):min(n - 1, i + half_wlen) + 1]) == lik[i]]
    out = np.intersect1d(out, peak_indexes).astype(int)
    if plot_results:
        _plot(data2[0], peak_indexes, out, "refine_peaks_low_likelihood")
    return out


def _snr(stacked, idx):
    """SNR (dB) of the beats idx: robust weighted average beat against the beat-to-average residual."""
    if len(idx):
        mn = robust_weighted_average(stacked[idx])[0]
    else:
        mn = np.full(stacked.shape[1], np.nan)
    rep = np.ones((len(idx), 1)) * mn
    with np.errstate(divide="ignore", invalid="ignore"):
        return 20 * np.log10(np.linalg.norm(rep) / np.linalg.norm(stacked[idx] - rep))


def _nanargmin(v):
    """MATLAB min() with NaNs: minimum and index ignoring NaN; (NaN, 0) if all are NaN."""
    v = np.asarray(v, dtype=float)
    if np.all(np.isnan(v)):
        return np.nan, 0
    i = int(np.nanargmin(v))
    return v[i], i


def _low_snr_beats(data, peak_indexes, mmode, plot_results, candidate_rule="SNR"):
    """Greedy backward elimination of outlier beats.

    At each step one candidate beat is tested: with candidate_rule 'SNR' the beat whose removal
    maximizes the SNR of the remaining beats (robust weighted average beat against the
    beat-to-average residual); with 'RR' the beat whose removal minimizes the RR-interval STD.
    The candidate is removed if 'MORPHOLOGY': the SNR without it exceeds that of all beats;
    'HEARTRATE': the RR-interval STD decreases; 'MORPHOLOGY-HEARTRATE': both. The elimination
    stops at the first rejection.
    """
    if candidate_rule not in ("SNR", "RR"):
        raise ValueError("candidate_rule must be 'SNR' or 'RR'")
    # the SNRs are needed for the 'SNR' candidate and for the morphology test
    need_snr = candidate_rule == "SNR" or mmode != "HEARTRATE"
    stacked = event_stacker(data, peak_indexes, _width(peak_indexes))[0]
    snr0 = _snr(stacked, np.arange(len(peak_indexes))) if need_snr else np.nan
    included = list(range(len(peak_indexes)))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        for _ in range(len(peak_indexes)):
            rr_std = std(np.diff(peak_indexes[included]).astype(float))
            snr_ex, rr_ex = [], []
            for p in range(len(included)):
                rest = included[:p] + included[p + 1:]
                if need_snr:
                    snr_ex.append(_snr(stacked, np.array(rest, dtype=int)))
                rr_ex.append(std(np.diff(peak_indexes[rest]).astype(float)))
            if candidate_rule == "SNR":
                i = _nanargmax(snr_ex)[1]
            else:
                i = _nanargmin(rr_ex)[1]
            snr_cand = snr_ex[i] if snr_ex else np.nan
            if mmode == "MORPHOLOGY":
                drop = snr_cand > snr0
            elif mmode == "HEARTRATE":
                drop = rr_ex[i] < rr_std
            else:
                drop = snr_cand > snr0 and rr_ex[i] < rr_std
            if not drop:
                break
            del included[i]
    out = peak_indexes[included]
    if plot_results:
        _plot(data, peak_indexes, out, "refine_peaks_low_snr_beats")
    return out, _impulses(len(data), out)


def _filter_energy_impacted(pre, post, peak_indexes, pp):
    """Keep the beats whose pre/post filter power ratio is at most the threshold and post-filter power not too low.

    Both signals are band-limited to the same band; the beat powers are the variances over
    windows of the median RR width.
    """
    if pp.get("ff_low_cutoff") is not None:
        pre = pre - lp_filter_zero_phase(pre, pp["ff_low_cutoff"])
        post = post - lp_filter_zero_phase(post, pp["ff_low_cutoff"])
    if pp.get("ff_high_cutoff") is not None:
        pre = lp_filter_zero_phase(pre, pp["ff_high_cutoff"])
        post = lp_filter_zero_phase(post, pp["ff_high_cutoff"])
    w = _width(peak_indexes)
    v_pre = var(event_stacker(pre, peak_indexes, w)[0], axis=1)
    v_post = var(event_stacker(post, peak_indexes, w)[0], axis=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        # keep the beats NOT most impacted by the preprocessing (ratio at most the
        # threshold) whose post-filter power is not too low
        keep = (v_pre / v_post <= pp["pre_to_post_filter_power_ratio_th"]) & (
            v_post > pp["percentile_fraction"] * prctile(v_post, pp["percentile"]))
    out = peak_indexes[keep]
    return out, _impulses(np.shape(pre)[-1], out)


def _signal_specific_matched_filter(data, peak_indexes):
    """Matched filter of every channel with its time-reversed robust average beat.

    The output is aligned with the input and rescaled to the input STD (a channel whose output is
    constant, e.g. an all-zero channel, is left unchanged); the envelope is the root sum of
    squares over the channels.
    """
    if len(peak_indexes) > 1:
        w = _width(peak_indexes)
        n = data.shape[1]
        enh = np.zeros_like(data)
        for ch in range(data.shape[0]):
            rm = robust_weighted_average(event_stacker(data[ch], peak_indexes, w)[0])[0]
            out = np.convolve(rm[::-1], data[ch])
            lag = mround(len(rm) / 2)
            enh[ch] = out[lag - 1:n + lag - 1]
            s = std(enh[ch])
            if s > 0 and np.isfinite(s):
                enh[ch] = std(data[ch]) * enh[ch] / s
            else:  # a constant (e.g. disconnected) channel has no scale: left as it is
                enh[ch] = data[ch]
    else:
        enh = data
    return enh, np.sqrt(np.sum(enh**2, axis=0))


def _preprocess(padded, fs, params, nch):
    """QRS-band filter of every channel (params.filter_type); fills in its defaults."""
    _default(params, "filter_type", "WAVELET")
    ft = params["filter_type"]
    if ft == "BYPASS":
        filt = padded.copy()
    elif ft == "MDMN":
        _default(params, "wlen_md", 0.075)
        _default(params, "wlen_mn", 0.05)
        filt = np.zeros_like(padded)
        for k in range(nch):
            bl1 = baseline_sliding_window(padded[k], mround(params["wlen_md"] * fs), "md")
            bl2 = baseline_sliding_window(bl1, mround(params["wlen_mn"] * fs), "mn")
            filt[k] = padded[k] - bl2
    elif ft == "BANDPASS_FILTER":
        _default(params, "bp_lower_cutoff", 8.0)
        _default(params, "bp_upper_cutoff", 40.0)
        lpd = lp_filter_zero_phase(padded, params["bp_upper_cutoff"] / fs)
        filt = lpd - lp_filter_zero_phase(lpd, params["bp_lower_cutoff"] / fs)
    elif ft == "MD3MN":
        for key, v in (("wlen_md1", 0.07), ("wlen_md2", 0.08), ("wlen_md3", 0.09),
                       ("wlen_mn", 0.01)):
            _default(params, key, v)
        filt = np.zeros_like(padded)
        for k in range(nch):
            bls = [baseline_sliding_window(padded[k], mround(params[f"wlen_md{i}"] * fs), "md")
                   for i in (1, 2, 3)]
            filt[k] = padded[k] - baseline_sliding_window(sum(bls) / 3,
                                                          mround(params["wlen_mn"] * fs), "mn")
    elif ft == "GAUSSIAN_MATCHED_FILTER":
        _default(params, "gaus_match_filt_span", 0.1)
        _default(params, "gaus_match_filt_sigma", 0.01)
        half = mround(fs * params["gaus_match_filt_span"] / 2)
        tm = np.arange(-half, half + 1) / fs
        tmpl = np.exp(-tm**2 / (2 * params["gaus_match_filt_sigma"] ** 2))
        lag = mround(len(tmpl) / 2)
        n = padded.shape[1]  # crop to the padded length, aligned with the padded input
        filt = np.zeros_like(padded)
        for k in range(nch):
            bp = np.convolve(tmpl, padded[k]) / np.sum(tmpl**2)
            filt[k] = bp[lag - 1:n + lag - 1]
    elif ft == "MULT_MATCHED_FILTER_ENV":
        _default(params, "gaus_match_filt_span", 0.1)
        _default(params, "gaus_match_filt_sigma", 0.005)
        half = mround(fs * params["gaus_match_filt_span"] / 2)
        tm = np.arange(-half, half + 1) / fs
        tmpl1 = np.exp(-tm**2 / (2 * params["gaus_match_filt_sigma"] ** 2))
        tmpl2 = np.diff(tmpl1)
        lag1, lag2 = mround(len(tmpl1) / 2), mround(len(tmpl2) / 2)
        n = padded.shape[1]  # crop to the padded length, aligned with the padded input
        filt = np.zeros_like(padded)
        for k in range(nch):
            bp1 = (np.convolve(tmpl1, padded[k]) / np.sum(tmpl1**2))[lag1 - 1:n + lag1 - 1]
            bp2 = (np.convolve(tmpl2, padded[k]) / np.sum(tmpl2**2))[lag2 - 1:n + lag2 - 1]
            filt[k] = np.sqrt(bp1**2 + bp2**2)
    elif ft == "WAVELET":
        _default(params, "wden_type", "sym4")
        _default(params, "wden_upper_level", mround(np.log2(fs / min(49.0, fs / 2))))
        _default(params, "wden_lower_level", mround(np.log2(fs / 18.0)))
        if params["wden_upper_level"] > params["wden_lower_level"]:
            raise ValueError("requested wavelet band too narrow, or sampling frequency is too low.")
        filt = np.zeros_like(padded)
        lo_lev, up_lev = int(params["wden_lower_level"]), int(params["wden_upper_level"])
        for k in range(nch):
            wt = modwt(padded[k], params["wden_type"], lo_lev)
            rec = np.zeros_like(wt)
            rec[up_lev - 1:lo_lev] = wt[up_lev - 1:lo_lev]
            filt[k] = imodwt(rec, params["wden_type"])
    else:
        raise ValueError("Unknown preprocessing filter")
    return filt


def _principal_axes(qrs_band, params, k):
    """First k principal axes (channels x k) of the QRS-band leads, largest variance first.

    The covariance is taken after the detector's own tanh saturation, so a short artifact burst
    cannot take the first axis. Each axis is signed so that its largest weight is positive:
    eigenvector signs are arbitrary and differ between LAPACK builds, and POS/NEG need one sign.
    """
    _default(params, "saturate", 1)
    if params["saturate"] == 1:
        _default(params, "sat_k_sigma", 8.0)
        qrs_band = saturation_tanh(qrs_band, params["sat_k_sigma"], "ksigma")
    x = qrs_band - np.mean(qrs_band, axis=1, keepdims=True)
    c = x @ x.T / x.shape[1]
    d, v = np.linalg.eigh((c + c.T) / 2)  # symmetrized so both languages solve the same problem
    v = v[:, np.argsort(-d, kind="stable")[:k]]
    for j in range(k):
        if v[np.argmax(np.abs(v[:, j])), j] < 0:
            v[:, j] = -v[:, j]
    return v


def _likelihood(sig_len, peak_indexes, fs, method, max_span, sigma):
    """Gaussian ('GAUSSIAN') or box ('BOX') bumps of span max_span (s) centered on the peaks, maximum 1."""
    peaks = _impulses(sig_len, peak_indexes)
    half = mround(fs * max_span / 2)
    if method == "GAUSSIAN":
        tt = np.arange(-half, half + 1) / fs
        template = np.exp(-tt**2 / (2 * sigma**2))
    else:  # 'BOX'
        template = np.ones(2 * half + 1)
    q = np.convolve(template, peaks)[half:sig_len + half]
    return q / np.max(q) if np.max(q) > 1 else q


def peak_det_likelihood(data, fs, params=None):
    """Probabilistic R-peak detector with multi-criteria peak refinement and an R-peak likelihood.

    Detects R-peaks on the power envelope of a QRS-enhanced ECG, refines the
    candidates by a weighted vote of several morphology and rhythm criteria,
    and returns an R-peak likelihood signal for scoring. The steps are:

    1. Padding: the record is padded on both sides (zeros of 1 s by default,
       or the given left_pad/right_pad, e.g. the neighboring samples of a
       longer record) so that the filters and envelopes have no edge
       transients inside the record.
    2. QRS enhancement (filter_type): by default a maximal-overlap discrete
       wavelet transform (MODWT) keeps only the detail levels
       round(log2(fs/49)) to round(log2(fs/18)); detail level j spans
       fs/2^(j+1) to fs/2^j, so the pass band is about 8 to 60 Hz (7.8 to
       62.5 Hz at fs = 250, 500 or 1000 Hz; 11 to 45 Hz at 360 Hz), which keeps the
       QRS and rejects the baseline, P and T waves. The residual (input
       minus filtered signal, with its own baseline below f_baseline_cutoff
       removed) serves as a noise reference.
       Both are tanh-saturated at sat_k_sigma standard deviations so that a
       few artifact spikes cannot dominate the envelopes.
    3. Power envelope: the root mean square over the channels, smoothed by a
       zero-phase moving average of power_env_wlen (25 ms) and, with
       two_stage_env, the geometric mean with a second envelope of
       power_env_wlen2 (75 ms), a compromise between the time resolution of
       the short window and the smoothness of the long one.
    4. Candidate peaks: the samples of the envelope above a level set from
       its percentiles (the mean of the 95th percentile of the residual
       envelope and the 85th percentile of the signal envelope, or the
       latter if it is lower) that are also the envelope maximum within
       +/- min_peak_distance (0.2 s). With ENHANCE_MATCHED_FILTER, each
       channel is then filtered by its own robust average beat (a matched
       filter), which sharpens the envelope for the refinement stage.
    5. Refinement by vote (REFINE_PEAKS): each OMIT_* criterion below returns
       the candidates it keeps; together with the unrefined candidates
       (weight weight_base_method = 2) they form a weighted vote, and a peak
       is kept when its weighted vote fraction reaches
       CONSENSUS_WEIGHTS_THRESHOLD (0.5, a weighted majority), or its
       weighted vote count reaches NUM_VOTES_TO_KEEP_PEAK.
    6. Likelihood: each voter's peaks are convolved with a Gaussian of width
       likelihood_sigma (10 ms) and span max_likelihood_span (0.1 s); the
       weighted average over the voters is the R-peak likelihood (values in
       0 to 1, the fraction of the weight that agrees on a peak).
    7. Relocation (RETURN_SIGNAL_PEAKS): the envelope peaks are moved to the
       closest ECG peak within +/- envelope_to_peak_search_wlen/2 (single
       channel, with polarity PEAK_SIGN) or to the maximum of the multilead
       power envelope (multichannel).

    The refinement criteria (each votes with weight 1 unless stated; beat
    windows are of the median RR width, centered on the candidates):
      OMIT_BEATS_MOST_IMPACTED_BY_PRE_PROC: beats whose power the QRS filter
          reduced the most (e.g. T waves or artifacts taken for R peaks).
      OMIT_LOW_AMP_PEAKS_PRCTL_FRAC: envelope peaks below 0.3 times the 90th
          percentile of the envelope peak amplitudes.
      OMIT_LOW_POWER_BEATS: beats (QRS-band channel mean) whose standard
          deviation is below 0.5 times the 90th percentile of the beat
          standard deviations.
      OMIT_NEG_CORRCOEF_BEATS: beats whose mean correlation coefficient with
          the other beats (QRS-band channel mean) is negative.
      OMIT_BEAT_STD_OUTLIER_BEATS, OMIT_LOW_CORRCOEF_BEATS: see the params
          below.
      OMIT_LOW_CORR_BEATS: beats whose median correlation (inner product) with
          the other beats is below 0.3 times its 90th percentile.
      OMIT_LOW_AMP_PEAKS_PRCTL_ABS: envelope peaks below the
          peak_amps_hist_prctile-th percentile (25) of the envelope peaks.
      OMIT_BEAT_HRV_INCR_BEATS (weight 3): beats are removed one at a time
          as long as the removal reduces the standard deviation of the RR
          intervals; the beat tested at each step is set by
          HRV_INCR_CANDIDATE (by default the one whose removal maximizes the
          beat SNR of the envelope).
      OMIT_BEAT_SNR_REDUC_BEATS: beats are removed one at a time (the one
          whose removal maximizes the beat SNR, robust average beat against
          the residual, of the QRS-band channel mean) as long as the SNR
          stays above that of all beats.
      OMIT_HIGH_STD_AMP: envelope peaks farther than 4 standard deviations
          from the mean envelope peak amplitude.

    Parameters
    ----------
    data : array_like
        Single or multichannel ECG, channels x samples (a 1-D vector is one
        channel; any amplitude unit: the levels are percentiles and standard deviations of the
        signal). Records longer than 60 s give a warning and are better
        processed by ``peak_det_likelihood_long_recs``.
    fs : float
        Sampling frequency in Hz.
    params : dict, optional
        Algorithm parameters (the MATLAB field names); missing keys or None
        values take their defaults. Main keys:

        verbose: display the default settings. Default: False.
        PLOT_DIAGNOSTIC: plot the intermediate peak refinement steps.
            Default: False.
        PLOT_RESULTS: plot the detected peaks. Default: False.
        left_pad_len, right_pad_len: lengths (samples) of the zero paddings.
            Defaults: round(fs) (1 s).
        left_pad, right_pad: signal paddings, channels x samples (e.g. the
            end of the previous segment); they replace the zero paddings.
        filter_type: preprocessing filter, 'WAVELET' (default), 'MDMN',
            'MD3MN', 'BANDPASS_FILTER', 'GAUSSIAN_MATCHED_FILTER',
            'MULT_MATCHED_FILTER_ENV' or 'BYPASS':
            'WAVELET': MODWT detail levels wden_upper_level to
                wden_lower_level (defaults round(log2(fs/min(49, fs/2))) and
                round(log2(fs/18))) of wavelet wden_type ('sym4').
            'MDMN': input minus a median (wlen_md = 0.075 s) then moving
                average (wlen_mn = 0.05 s) baseline.
            'MD3MN': input minus the moving average (wlen_mn = 0.01 s) of the
                mean of three medians (wlen_md1/2/3 = 0.07, 0.08, 0.09 s).
            'BANDPASS_FILTER': zero-phase band-pass, bp_lower_cutoff to
                bp_upper_cutoff (defaults 8 and 40 Hz).
            'GAUSSIAN_MATCHED_FILTER', 'MULT_MATCHED_FILTER_ENV': Gaussian
                template of span gaus_match_filt_span (0.1 s) and width
                gaus_match_filt_sigma (0.01 s; 0.005 s for the latter, which
                combines the Gaussian and its derivative into an envelope).
                These are low-pass smoothers applied before the baseline
                removal: they keep the baseline and the T waves, so they are
                not suited to raw ECG (use 'WAVELET' there).
            'BYPASS': no filter (the residual is zero and saturates to zero).
        f_baseline_cutoff: baseline cut-off of the residual (Hz). Default: 0.5.
        saturate: tanh saturation of the filtered signal and the residual at
            sat_k_sigma (default 8) standard deviations. Default: True.
        power_env_wlen: first power envelope window (s). Default: 0.025.
        two_stage_env: combine with a second envelope of power_env_wlen2
            (default 0.075 s). Default: True.
        p_residual_th, p_signal_th: percentiles of the residual and signal
            envelopes that set the candidate level. Defaults: 95 and 85.
        power_env_hist_peak_th: the candidate level itself (overrides the
            two percentiles).
        min_peak_distance: half width (s) of the window over which a candidate
            must be the envelope maximum. Default: 0.2.
        ENHANCE_MATCHED_FILTER: matched filter with the robust average beat
            of each channel before the refinement. Default: True.
        RETURN_SIGNAL_PEAKS: move the envelope peaks to the closest ECG peaks
            (within envelope_to_peak_search_wlen = 0.1 s). Default: True.
            Single channel: the signal peak with polarity PEAK_SIGN ('AUTO'
            (default: the most frequent sign at the candidates),
            'AUTO-BEAT-WISE' (the sign at each candidate), 'POS', 'NEG',
            'ABS'). Multichannel: the peak of the multilead power envelope
            (sum of the squared leads), a consensus R time that may differ
            from the peak of any one lead, since each lead sees the heart from
            a different angle; PEAK_SIGN does not apply. For the R peaks of
            one lead, pass that lead alone.
        MULTILEAD_MODE: multichannel input only (ignored for one channel).
            'ENV' (default): the multilead power envelope described above.
            'EIG': the first principal component of the leads, detected as a
            single lead (PEAK_SIGN applies to it). 'EIG-ENV': the power
            envelope of the first NUM_EIG_COMPONENTS (default 1) principal
            components (PEAK_SIGN does not apply; with one component it equals
            'EIG' with PEAK_SIGN 'ABS'). The principal axes are those of the
            QRS-band signal (the output of filter_type, saturated as for
            detection), so the first component carries the QRS energy rather
            than baseline or T waves; the components are those axes applied to
            the input leads, each signed so that its largest lead weight is
            positive. One set of axes serves the whole record: on long records
            peak_det_likelihood_long_recs computes them per segment.
        REFINE_PEAKS: apply the refinement criteria (the OMIT_* flags, all
            True by default, and their weight_OMIT_* votes, default 1, or 3
            for OMIT_BEAT_HRV_INCR_BEATS). Default: True.
        weight_base_method: vote weight of the unrefined candidates.
            Default: 2.
        HRV_INCR_CANDIDATE: the beat tested at each step of
            OMIT_BEAT_HRV_INCR_BEATS (removed if the RR-interval standard
            deviation without it is lower). 'SNR' (default): the beat whose
            removal maximizes the beat SNR of the power envelope (robust average
            beat against the residual), a morphology-driven choice. 'RR': the
            beat whose removal minimizes the RR-interval standard deviation, so
            an extra beat of normal morphology that disturbs the rhythm is
            tested. Measured (2026, consensus peaks after
            ecg_prefilter_diagnostic, 10 s windows, EC57 matching within
            150 ms; all leads): MIT-BIH Arrhythmia (48 records, EC57 spans) F1
            99.48 % ('SNR') against 99.36 % ('RR'; Se 99.54 -> 99.25 %, PPV
            99.42 -> 99.48 %; 'RR' worse on 27 records, better on 10, signed-rank
            p = 0.0025); NSTDB (12 records) F1 84.83 -> 85.10 % (6 better, 6
            worse, p = 0.28); LUDB (200 records) F1 99.89 -> 99.84 %. The
            default stays 'SNR'.
        OMIT_BEATS_MOST_IMPACTED_BY_PRE_PROC: vote against the beats most
            impacted by the preprocessing filter (e.g. T waves or artifacts
            taken for R peaks). Both the input and the filtered signal (channel
            means) are band-limited to impacted_beats_low_cutoff to
            impacted_beats_high_cutoff and stacked in beat windows of the
            median RR width centered on the peaks; a beat is most impacted when
            the ratio of its pre- to post-filter power (variance) exceeds
            pre_to_post_filter_power_ratio_th (default 3: the filter removed
            more than two thirds of its power). The criterion keeps the beats
            with a ratio of at most the threshold whose post-filter power
            exceeds impacted_beats_power_prctile_frac times the
            impacted_beats_power_prctile-th percentile of the post-filter beat
            powers. Default: True.
        impacted_beats_low_cutoff, impacted_beats_high_cutoff: band (Hz) of
            OMIT_BEATS_MOST_IMPACTED_BY_PRE_PROC (the upper cut-off is capped
            at fs/2). Defaults: 3 and 50.
        pre_to_post_filter_power_ratio_th: pre/post filter beat power ratio
            above which OMIT_BEATS_MOST_IMPACTED_BY_PRE_PROC votes against a
            beat. Default: 3. With filter_type 'BANDPASS_FILTER', clean narrow
            QRS beats can have a ratio above 3 (the 8-40 Hz band removes much
            of their 3-50 Hz power), so band-pass users may need a higher
            threshold.
        impacted_beats_power_prctile, impacted_beats_power_prctile_frac: the
            beats of OMIT_BEATS_MOST_IMPACTED_BY_PRE_PROC are kept only if
            their post-filter power exceeds impacted_beats_power_prctile_frac
            times the impacted_beats_power_prctile-th percentile of the
            post-filter beat powers. Defaults: 90 and 0.25.
        OMIT_BEAT_STD_OUTLIER_BEATS: vote against the beats whose mean
            correlation coefficient with the other beats (power envelope)
            deviates from its average over the beats by more than k_sigma = 3
            standard deviations ('BEAT-STD'). Default: True, or the value of
            OMIT_LOW_CORRCOEF_BEATS when only that flag is given (this vote
            used to run under OMIT_LOW_CORRCOEF_BEATS, kept for backward
            compatibility); its weight weight_OMIT_BEAT_STD_OUTLIER_BEATS
            likewise defaults to weight_OMIT_LOW_CORRCOEF_BEATS when given,
            else 1.
        OMIT_LOW_CORRCOEF_BEATS: vote against the beats whose median
            correlation coefficient with the other beats (QRS-band channel
            mean) is below 0.3 times its 90th percentile ('CORRCOEF').
            Default: True. Passing False alone switches off both this vote and
            OMIT_BEAT_STD_OUTLIER_BEATS.
        peak_amps_hist_prctile: percentile of OMIT_LOW_AMP_PEAKS_PRCTL_ABS.
            Default: 25.
        CONSENSUS_WEIGHTS_THRESHOLD: fraction (0 to 1) of the total vote
            weight needed to keep a peak. Default: 0.5.
        NUM_VOTES_TO_KEEP_PEAK: alternative to CONSENSUS_WEIGHTS_THRESHOLD:
            the weighted sum of the votes needed to keep a peak (at most the
            number of voters). If both are given, CONSENSUS_WEIGHTS_THRESHOLD
            is used, with a warning.
        likelihood_sigma, max_likelihood_span: width and maximum span (s) of
            the Gaussian likelihood around each peak. Defaults: 0.01 and 0.1.
        POST_EXT_LIKELIHOOD_BASED_IMPROVEMENT: after relocation, keep only
            the consensus peaks that are local maxima (within
            +/- min_peak_distance) of the likelihood weighted by the
            normalized filtered signal amplitude and reach 0.4. Default: False.

    Returns
    -------
    peaks : ndarray, shape (N,)
        Impulse train with ones at ``peak_indexes``.
    peak_indexes : ndarray of int
        R-peak sample indexes (0-based) before the vote, relocated to the
        signal peaks with RETURN_SIGNAL_PEAKS.
    peak_indexes_consensus : ndarray of int
        R-peak sample indexes (0-based) kept by the weighted vote, relocated
        likewise. These are the recommended R-peaks; without refinement
        (REFINE_PEAKS False or fewer than two candidates) they equal
        ``peak_indexes``.
    qrs_likelihood : ndarray, shape (N,)
        R-peak likelihood (unitless, 0 to 1, maxima at the envelope R-peaks), for
        scoring and classification.

    Notes
    -----
    - The thresholds are set once per record; on long records with changing
      amplitude or noise use peak_det_likelihood_long_recs, which runs this
      function segment by segment, padded with the neighboring samples.
    - The vote needs at least two candidates; with fewer, no refinement is
      done and peak_indexes_consensus equals peak_indexes.
    - A record that is constant on every channel (e.g. all zeros) has no peak:
      ``peaks`` and ``qrs_likelihood`` are all zero and the index outputs are
      empty. A constant channel beside other channels does not contribute.

    Examples
    --------
    R-peaks of a single-lead ECG sampled at 500 Hz (default settings):

    >>> _, _, r_peaks, lik = peak_det_likelihood(ecg, 500.0)  # doctest: +SKIP
    """
    data = np.atleast_2d(np.asarray(data, dtype=float))
    if data.shape[1] / fs > 60.0:
        warnings.warn(f"The signal is {data.shape[1] / fs:.1f}s long; consider using "
                      "peak_det_likelihood_long_recs for this signal, which supports "
                      "segment-wise R-peak detection.", stacklevel=2)
    params = dict(params or {})
    _default(params, "verbose", False)
    if params["verbose"]:
        print("Operating in verbose mode. Default settings will be displayed.")
    _default(params, "PLOT_DIAGNOSTIC", False)
    diag = bool(params["PLOT_DIAGNOSTIC"])
    nch, sig_len = data.shape

    # A record that is constant on every channel (e.g. all zeros: a disconnected or blanked
    # stretch) has no peak
    if sig_len == 0 or np.all(np.max(data, axis=1) == np.min(data, axis=1)):
        none = np.zeros(0, dtype=int)
        return np.zeros(sig_len), none, none.copy(), np.zeros(sig_len)

    # Left and right paddings: continuity with neighboring segments and no filter
    # transients inside the record
    _default(params, "left_pad_len", mround(1.0 * fs), "left_pad_len")
    left_pad_len = int(params["left_pad_len"])
    _default(params, "right_pad_len", mround(1.0 * fs), "right_pad_len")
    right_pad_len = int(params["right_pad_len"])
    lp = params.get("left_pad")
    if lp is None or np.size(lp) == 0:
        left_pad = np.zeros((nch, left_pad_len))
    else:
        left_pad = np.atleast_2d(np.asarray(lp, dtype=float))
        if left_pad.shape[0] != nch:
            raise ValueError("size(data, 1) ~= size(params.left_pad, 1)")
        left_pad_len = left_pad.shape[1]
    rp = params.get("right_pad")
    if rp is None or np.size(rp) == 0:
        right_pad = np.zeros((nch, right_pad_len))
    else:
        right_pad = np.atleast_2d(np.asarray(rp, dtype=float))
        if right_pad.shape[0] != nch:
            raise ValueError("size(data, 1) ~= size(params.left_pad, 1)")
    padded = np.hstack([left_pad, data, right_pad])
    inner = slice(left_pad_len, left_pad_len + sig_len)

    # Multilead reduction to the principal components of the QRS-band leads
    # (MULTILEAD_MODE 'EIG' or 'EIG-ENV')
    _default(params, "MULTILEAD_MODE", "ENV")
    ml_mode = params["MULTILEAD_MODE"]
    if ml_mode not in ("ENV", "EIG", "EIG-ENV"):
        raise ValueError("params.MULTILEAD_MODE must be 'ENV', 'EIG' or 'EIG-ENV'")
    if nch > 1 and ml_mode != "ENV":
        _default(params, "NUM_EIG_COMPONENTS", 1)
        k = params["NUM_EIG_COMPONENTS"]
        if k != int(k) or not 1 <= k <= nch:
            raise ValueError("params.NUM_EIG_COMPONENTS must be an integer between 1 and the "
                             "number of channels")
        if ml_mode == "EIG" and k != 1:
            raise ValueError("params.NUM_EIG_COMPONENTS applies to MULTILEAD_MODE 'EIG-ENV'; "
                             "'EIG' uses the first component only")
        V = _principal_axes(_preprocess(padded, fs, params, nch)[:, inner], params, int(k))
        data, left_pad, right_pad, padded = (V.T @ m for m in (data, left_pad, right_pad, padded))
        nch = int(k)
        if ml_mode == "EIG-ENV":
            params["PEAK_SIGN"] = "ABS"  # envelope of one component = its square: polarity-free

    # QRS enhancement: band-limit every channel to remove the baseline, P and T waves
    filt = _preprocess(padded, fs, params, nch)

    # Residual (out-of-band content without its baseline): a noise reference for the
    # candidate level; both signals are saturated at sat_k_sigma STDs so that artifact
    # spikes cannot dominate the envelopes
    resid = padded - filt
    _default(params, "f_baseline_cutoff", 0.5)
    resid = resid - lp_filter_zero_phase(resid, params["f_baseline_cutoff"] / fs)
    _default(params, "saturate", 1)
    if params["saturate"] == 1:
        _default(params, "sat_k_sigma", 8.0)
        filt = saturation_tanh(filt, params["sat_k_sigma"], "ksigma")
        resid = saturation_tanh(resid, params["sat_k_sigma"], "ksigma")

    # Power envelope: RMS over the channels, smoothed by a zero-phase moving average of
    # power_env_wlen; stage 2: geometric mean with a longer-window envelope
    _default(params, "power_env_wlen", 0.025)
    w1 = int(np.ceil(params["power_env_wlen"] * fs))
    data_filtered = filt[:, inner]

    def envelope(sig, w):
        return filtfilt(np.ones(w), [w], np.sqrt(np.mean(sig**2, axis=0)))

    env1_pad = envelope(filt, w1)
    env1 = env1_pad[inner]
    res_env1_pad = envelope(resid, w1)
    _default(params, "two_stage_env", True)
    if params["two_stage_env"] == 1:
        _default(params, "power_env_wlen2", 0.075, "   params.power_env_wlen2")
        w2 = int(np.ceil(params["power_env_wlen2"] * fs))
        env2_pad = envelope(filt, w2)
        res_env2_pad = envelope(resid, w2)
        env_pad = np.sqrt(np.abs(env1_pad * env2_pad))
        env = np.sqrt(np.abs(env1 * env2_pad[inner]))
        res_env_pad = np.sqrt(np.abs(res_env1_pad * res_env2_pad))
    else:
        env, env_pad, res_env_pad = env1, env1_pad, res_env1_pad
    # Channel means of the input and of the QRS-band signal, used by the
    # morphology-based refinement criteria
    data_mn_pad = np.mean(padded, axis=0)
    filt_mn_pad = np.mean(filt, axis=0)

    # Envelope bumps: the samples above a level set between the upper percentiles of
    # the signal envelope and of the residual (noise) envelope; candidate R-peaks: bump
    # samples that are the envelope maximum within +/- min_peak_distance
    if params.get("power_env_hist_peak_th") is None:
        _default(params, "p_residual_th", 95.0)
        p_res = prctile(res_env_pad, params["p_residual_th"])
        _default(params, "p_signal_th", 85.0)
        p_sig = prctile(env_pad, params["p_signal_th"])
        params["power_env_hist_peak_th"] = (p_res + p_sig) / 2 if p_sig > p_res else p_sig
        _say(params, f"params.power_env_hist_peak_th = {params['power_env_hist_peak_th']}")
    bumps_pad, _ = _low_amp_prctile(env_pad, np.arange(len(env_pad)), "LEVEL",
                                    params["power_env_hist_peak_th"], diag)
    bumps = bumps_pad - left_pad_len
    bumps = bumps[(bumps >= 0) & (bumps <= sig_len - 1)]
    _default(params, "min_peak_distance", 0.2)
    half_wlen = int(np.floor(fs * params["min_peak_distance"]))
    pk_pad = _too_close_low_amp(env_pad, bumps_pad, half_wlen, "POS", diag)
    peak_indexes = pk_pad - left_pad_len
    peak_indexes = peak_indexes[(peak_indexes >= 0) & (peak_indexes <= sig_len - 1)]

    # Matched filter with the robust average beat of each channel; the enhanced
    # signal and envelope replace the filtered ones for the refinement
    _default(params, "ENHANCE_MATCHED_FILTER", True)
    if params["ENHANCE_MATCHED_FILTER"]:
        filt, env_pad = _signal_specific_matched_filter(filt, pk_pad)
        data_filtered = filt[:, inner]
        env = env_pad[inner]
        filt_mn_pad = np.mean(filt, axis=0)

    # Refinement by weighted vote: row 0 of peaks_all holds the unrefined candidates,
    # every enabled criterion adds the row of the peaks it keeps
    peaks_all = [_impulses(sig_len, peak_indexes)]
    _default(params, "weight_base_method", 2.0)
    weights = [params["weight_base_method"]]
    methods = ["PRE_REFINEMENT"]
    pp = {}

    def add(name, impulses_pad, weight_key, weight_default):
        """Record a criterion's kept peaks and its vote weight (default if not given)."""
        peaks_all.append(impulses_pad)
        methods.append(name)
        if not _given(params, weight_key):
            params[weight_key] = weight_default
        weights.append(params[weight_key])

    _default(params, "REFINE_PEAKS", True)
    if params["REFINE_PEAKS"] and len(peak_indexes) > 1:
        _default(params, "OMIT_BEATS_MOST_IMPACTED_BY_PRE_PROC", True)
        if params["OMIT_BEATS_MOST_IMPACTED_BY_PRE_PROC"]:
            _default(params, "impacted_beats_low_cutoff", 3.0)  # Hz
            _default(params, "impacted_beats_high_cutoff", 50.0)  # Hz
            _default(params, "pre_to_post_filter_power_ratio_th", 3.0)
            _default(params, "impacted_beats_power_prctile", 90.0)
            _default(params, "impacted_beats_power_prctile_frac", 0.25)
            pp.update(ff_low_cutoff=params["impacted_beats_low_cutoff"] / fs,
                      ff_high_cutoff=min(0.5, params["impacted_beats_high_cutoff"] / fs),
                      pre_to_post_filter_power_ratio_th=params["pre_to_post_filter_power_ratio_th"],
                      percentile=params["impacted_beats_power_prctile"],
                      percentile_fraction=params["impacted_beats_power_prctile_frac"])
            imp = _filter_energy_impacted(data_mn_pad, filt_mn_pad, pk_pad, pp)[1][inner]
            add("OMIT_BEATS_MOST_IMPACTED_BY_PRE_PROC", imp,
                "weight_OMIT_BEATS_MOST_IMPACTED_BY_PRE_PROC", 1.0)
        _default(params, "OMIT_LOW_AMP_PEAKS_PRCTL_FRAC", True)
        if params["OMIT_LOW_AMP_PEAKS_PRCTL_FRAC"]:
            pp.update(percentile=90.0, percentile_fraction=0.3)
            add("OMIT_LOW_AMP_PEAKS_PRCTL_FRAC",
                _low_amp_prctile_fraction(env, peak_indexes, pp, diag)[1],
                "weight_OMIT_LOW_AMP_PEAKS_PRCTL_FRAC", 1.0)
        _default(params, "OMIT_LOW_POWER_BEATS", True)
        if params["OMIT_LOW_POWER_BEATS"]:
            pp.update(beat_std_med_frac_th=0.5, max_amp_prctile=90.0)
            add("OMIT_LOW_POWER_BEATS",
                _low_power_beats(filt_mn_pad, pk_pad, pp["max_amp_prctile"],
                                 pp["beat_std_med_frac_th"], diag)[1][inner],
                "weight_OMIT_LOW_POWER_BEATS", 1.0)
        _default(params, "OMIT_NEG_CORRCOEF_BEATS", True)
        if params["OMIT_NEG_CORRCOEF_BEATS"]:
            add("OMIT_NEG_CORRCOEF_BEATS",
                _waveform_similarity(filt_mn_pad, pk_pad, pp, "NEG-CORR", diag)[1][inner],
                "weight_OMIT_NEG_CORRCOEF_BEATS", 1.0)
        # 'BEAT-STD' criterion; OMIT_LOW_CORRCOEF_BEATS and its weight, when given,
        # serve as defaults for backward compatibility
        _default(params, "OMIT_BEAT_STD_OUTLIER_BEATS",
                 params["OMIT_LOW_CORRCOEF_BEATS"] if _given(params, "OMIT_LOW_CORRCOEF_BEATS")
                 else True)
        if params["OMIT_BEAT_STD_OUTLIER_BEATS"]:
            pp.update(k_sigma=3.0)
            add("OMIT_BEAT_STD_OUTLIER_BEATS",
                _waveform_similarity(env_pad, pk_pad, pp, "BEAT-STD", diag)[1][inner],
                "weight_OMIT_BEAT_STD_OUTLIER_BEATS",
                params["weight_OMIT_LOW_CORRCOEF_BEATS"]
                if _given(params, "weight_OMIT_LOW_CORRCOEF_BEATS") else 1.0)
        _default(params, "OMIT_LOW_CORR_BEATS", True)
        if params["OMIT_LOW_CORR_BEATS"]:
            pp.update(percentile=90.0, percentile_fraction=0.3)
            add("OMIT_LOW_CORR_BEATS",
                _waveform_similarity(filt_mn_pad, pk_pad, pp, "CORR", diag)[1][inner],
                "weight_OMIT_LOW_CORR_BEATS", 1.0)
        # 'CORRCOEF' criterion
        _default(params, "OMIT_LOW_CORRCOEF_BEATS", True)
        if params["OMIT_LOW_CORRCOEF_BEATS"]:
            pp.update(percentile=90.0, percentile_fraction=0.3)
            add("OMIT_LOW_CORRCOEF_BEATS",
                _waveform_similarity(filt_mn_pad, pk_pad, pp, "CORRCOEF", diag)[1][inner],
                "weight_OMIT_LOW_CORRCOEF_BEATS", 1.0)
        _default(params, "OMIT_LOW_AMP_PEAKS_PRCTL_ABS", True)
        if params["OMIT_LOW_AMP_PEAKS_PRCTL_ABS"]:
            _default(params, "peak_amps_hist_prctile", 25.0, "   pparams.peak_amps_hist_prctile")
            pp["peak_amps_hist_prctile"] = params["peak_amps_hist_prctile"]
            add("OMIT_LOW_AMP_PEAKS_PRCTL_ABS",
                _low_amp_prctile(env_pad, pk_pad, "PRCTILE", pp["peak_amps_hist_prctile"],
                                 diag)[1][inner],
                "weight_OMIT_LOW_AMP_PEAKS_PRCTL_ABS", 1.0)
        _default(params, "OMIT_BEAT_HRV_INCR_BEATS", True)
        if params["OMIT_BEAT_HRV_INCR_BEATS"]:
            if isinstance(params.get("HRV_INCR_CANDIDATE"), str) and not params["HRV_INCR_CANDIDATE"]:
                params["HRV_INCR_CANDIDATE"] = None  # MATLAB: isempty('') gives the default
            _default(params, "HRV_INCR_CANDIDATE", "SNR")
            if params["HRV_INCR_CANDIDATE"] not in ("SNR", "RR"):
                raise ValueError("params.HRV_INCR_CANDIDATE must be 'SNR' or 'RR'")
            add("OMIT_BEAT_HRV_INCR_BEATS",
                _low_snr_beats(env_pad, pk_pad, "HEARTRATE", diag,
                               params["HRV_INCR_CANDIDATE"])[1][inner],
                "weight_OMIT_BEAT_HRV_INCR_BEATS", 3.0)
        _default(params, "OMIT_BEAT_SNR_REDUC_BEATS", True)
        if params["OMIT_BEAT_SNR_REDUC_BEATS"]:
            add("OMIT_BEAT_SNR_REDUC_BEATS",
                _low_snr_beats(filt_mn_pad, pk_pad, "MORPHOLOGY", diag)[1][inner],
                "weight_OMIT_BEAT_SNR_REDUC_BEATS", 1.0)
        _default(params, "OMIT_HIGH_STD_AMP", True)
        if params["OMIT_HIGH_STD_AMP"]:
            pp["k_sigma"] = 4.0
            add("OMIT_HIGH_STD_AMP", _high_amp_std(env_pad, pk_pad, pp["k_sigma"], diag)[1][inner],
                "weight_OMIT_HIGH_STD_AMP", 1.0)

        # Consensus: weighted vote fraction (or weighted vote count) of every sample
        n_alg = len(peaks_all)
        votes = params.get("NUM_VOTES_TO_KEEP_PEAK")
        thr = params.get("CONSENSUS_WEIGHTS_THRESHOLD")
        if votes is not None and thr is not None:
            warnings.warn("params.NUM_VOTES_TO_KEEP_PEAK and params.CONSENSUS_WEIGHTS_THRESHOLD "
                          "may not be set together; using only params.CONSENSUS_WEIGHTS_THRESHOLD",
                          stacklevel=2)
        if votes is None and thr is None:
            params["CONSENSUS_WEIGHTS_THRESHOLD"] = thr = 0.5
        W = np.asarray(weights, dtype=float)
        P = np.vstack(peaks_all)
        if thr is not None:
            if thr < 0 or thr > 1:
                raise ValueError("params.CONSENSUS_WEIGHTS_THRESHOLD must be between 0 and 1")
            consensus = np.flatnonzero(np.sum(W[:, None] * P, axis=0) / np.sum(W) >= thr)
        else:
            if votes > n_alg:
                raise ValueError("Number of required votes to keep a peak exceeds the number of "
                                 "voting algorithms")
            consensus = np.flatnonzero(np.sum(W[:, None] * P, axis=0) >= votes)
    else:
        consensus = peak_indexes.copy()
        n_alg = 1

    # R-peak likelihood: weighted average of Gaussian bumps at each voter's peaks
    _default(params, "likelihood_sigma", 0.01)
    _default(params, "max_likelihood_span", 0.1)
    W = np.asarray(weights[:n_alg], dtype=float)
    liks = np.vstack([_likelihood(sig_len, np.flatnonzero(peaks_all[k]), fs, "GAUSSIAN",
                                  params["max_likelihood_span"], params["likelihood_sigma"])
                      for k in range(n_alg)])
    qrs_likelihood = np.sum(W[:, None] * liks, axis=0) / np.sum(W)

    # Relocate the envelope peaks to the signal peaks; the data are masked by boxes
    # around the peaks so that the search cannot leave its candidate's neighborhood
    _default(params, "RETURN_SIGNAL_PEAKS", True)
    if params["RETURN_SIGNAL_PEAKS"]:
        _default(params, "PEAK_SIGN", "AUTO")
        _default(params, "envelope_to_peak_search_wlen", 0.1, "   params.envelope_to_peak_search_wlen")
        hw = int(np.floor(fs * params["envelope_to_peak_search_wlen"] / 2))
        boxes = _likelihood(sig_len, peak_indexes, fs, "BOX", params["envelope_to_peak_search_wlen"], None)
        peak_indexes = _find_closest_peaks(data * boxes, peak_indexes, hw, params["PEAK_SIGN"], diag)
        boxes = _likelihood(sig_len, consensus, fs, "BOX", params["envelope_to_peak_search_wlen"], None)
        consensus = _find_closest_peaks(data * boxes, consensus, hw, params["PEAK_SIGN"], diag)

    # Optional post-relocation refinement: keep the consensus peaks at the maxima of
    # the amplitude-weighted likelihood
    _default(params, "POST_EXT_LIKELIHOOD_BASED_IMPROVEMENT", False)
    if params["POST_EXT_LIKELIHOOD_BASED_IMPROVEMENT"]:
        consensus = _low_likelihood(data_filtered, consensus, qrs_likelihood, 0.4, half_wlen, diag)

    if params.get("PLOT_RESULTS") == 1:
        import matplotlib.pyplot as plt

        tt = np.arange(sig_len) / fs
        plt.figure()
        plt.scatter(tt, data[0], 100, c=qrs_likelihood, cmap="Reds")
        plt.plot(tt, data.T, label="signal")
        plt.plot(tt, data_filtered.T, label="filtered signal")
        plt.plot(tt, env, label="filtered signal power envelope")
        plt.plot(tt[bumps], env[bumps], "g.", label="bumps indexes")
        plt.plot(tt[peak_indexes], data[0, peak_indexes], "co", label="detected R-peaks")
        plt.plot(tt[consensus], data[0, consensus], "ko", markerfacecolor="r",
                 label="corrected R-peaks")
        plt.legend()
        plt.grid(True)
        plt.xlabel("time[s]")
        plt.ylabel("Amplitude")

    # Two candidates can be relocated to the same signal peak
    peak_indexes = np.unique(peak_indexes).astype(int)
    consensus = np.unique(consensus).astype(int)
    return _impulses(sig_len, peak_indexes), peak_indexes, consensus, qrs_likelihood
