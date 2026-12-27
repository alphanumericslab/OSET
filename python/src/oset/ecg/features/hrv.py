"""
hrv - Heart rate and heart rate variability (HRV) of a beat series.

Revision History:
    2026 (v5.1.0): First version.
    2026 (v5.1.1): The band powers of 'burg' are integrals of the autoregressive model itself;
        those of a peak narrower than the frequency step were wrong. Help: times with a large
        origin.

Authors:
    Reza Sameni, 2026

References:
    Task Force of the European Society of Cardiology and the North American Society of Pacing and
    Electrophysiology, "Heart rate variability: standards of measurement, physiological
    interpretation and clinical use," Circulation 93(5):1043-1065, 1996.
    doi:10.1161/01.CIR.93.5.1043.
    F. Shaffer and J. P. Ginsberg, "An overview of heart rate variability metrics and norms,"
    Frontiers in Public Health 5:258, 2017. doi:10.3389/fpubh.2017.00258.
    A. N. Vest et al., "An open source benchmarked toolbox for cardiovascular waveform and interval
    analysis," Physiological Measurement 39(10):105004, 2018. doi:10.1088/1361-6579/aae021.
    J. E. Mietus et al., "The pNNx files: re-examining a widely used heart rate variability
    measure," Heart 88(4):378-380, 2002. doi:10.1136/heart.88.4.378.
    M. Brennan, M. Palaniswami and P. Kamen, "Do existing measures of Poincare plot geometry
    reflect nonlinear features of heart rate variability?," IEEE Trans. Biomed. Eng.
    48(11):1342-1347, 2001. doi:10.1109/10.959330.
    N. R. Lomb, "Least-squares frequency analysis of unequally spaced data," Astrophysics and Space
    Science 39(2):447-462, 1976. doi:10.1007/BF00648343.
    J. D. Scargle, "Studies in astronomical time series analysis. II. Statistical aspects of
    spectral analysis of unevenly spaced data," The Astrophysical Journal 263:835-853, 1982.
    doi:10.1086/160554.
    G. B. Moody, "Spectral analysis of heart rate without resampling," Computers in Cardiology
    1993, 715-718. doi:10.1109/CIC.1993.378302.
    P. D. Welch, "The use of fast Fourier transform for the estimation of power spectra," IEEE
    Trans. Audio Electroacoust. 15(2):70-73, 1967. doi:10.1109/TAU.1967.1161901.
    J. P. Burg, "Maximum entropy spectral analysis," Ph.D. dissertation (1975), Stanford
    University.
    A. Bauer et al., "Phase-rectified signal averaging detects quasi-periodicities in
    non-stationary data," Physica A 364:423-434, 2006. doi:10.1016/j.physa.2005.08.080.
    A. Bauer et al., "Deceleration capacity of heart rate as a predictor of mortality after
    myocardial infarction: cohort study," The Lancet 367(9523):1674-1681, 2006.
    doi:10.1016/S0140-6736(06)68735-7.
    S. M. Pincus, "Approximate entropy as a measure of system complexity," PNAS 88(6):2297-2301,
    1991. doi:10.1073/pnas.88.6.2297.
    J. S. Richman and J. R. Moorman, "Physiological time-series analysis using approximate entropy
    and sample entropy," Am. J. Physiol. Heart Circ. Physiol. 278(6):H2039-H2049, 2000.
    doi:10.1152/ajpheart.2000.278.6.H2039.
    M. Costa, A. L. Goldberger and C.-K. Peng, "Multiscale entropy analysis of complex physiologic
    time series," Physical Review Letters 89:068102, 2002. doi:10.1103/PhysRevLett.89.068102.
    C.-K. Peng et al., "Quantification of scaling exponents and crossover phenomena in
    nonstationary heartbeat time series," Chaos 5(1):82-87, 1995. doi:10.1063/1.166141.
    G. Schmidt et al., "Heart-rate turbulence after ventricular premature beats as a predictor of
    mortality after acute myocardial infarction," The Lancet 353(9162):1390-1396, 1999.
    doi:10.1016/S0140-6736(98)08428-1.
    A. Bauer et al., "Heart rate turbulence: standards of measurement, physiological
    interpretation, and clinical use," J. Am. Coll. Cardiol. 52(17):1353-1365, 2008.
    doi:10.1016/j.jacc.2008.07.041.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
from scipy.spatial import cKDTree

# Fixed definitions and numerical tolerances, independent of the analysis protocol.
_MS_PER_S = 1000
_MS_PER_MIN = 60*_MS_PER_S
_TICKS_PER_MS = 1e9
_TIE_MS = 1/_TICKS_PER_MS
_EDGE_S = 1e-10
_COVERAGE_TOL = 1e-12
_NN50_MS = 50
_BANDS = ("ulf", "vlf", "lf", "hf")

_DEFAULTS = dict(
    time_unit="s", fs=[], burg_lag_s=4, min_block_s=1,
    thresholds=[20, _NN50_MS], segment=300, coverage=0.8, interval_mask=[],
    window=0, increment=30, method="lomb", bands=[0, 0.0033, 0.04, 0.15, 0.4],
    resample=4, order=16, scales=np.arange(1, 21), dimension=2, tolerance=0.15,
    min_anchors=20, min_pvcs=5,
    # NN selection and segment statistics
    nn_min=0.3,
    nn_max=1.8,
    min_segment_nn=2,
    min_segments=2,
    # Spectrum
    min_spectral_nn=4,
    lomb_oversampling=4,
    fft_padding=4,
    welch_seconds=300,
    welch_overlap=0.5,
    min_band_cycles=10,
    band_cycles_edge="lower",
    # PRSA and DFA
    prsa_scale=2,
    prsa_max_change=0.05,
    dfa_min_box=4,
    dfa_crossover=16,
    dfa_min_boxes=4,
    dfa_per_octave=8,
    dfa_min_scales=3,
    # HRT lengths in NN intervals, relative limits as fractions
    hrt_pre=5,
    hrt_post=15,
    hrt_onset=2,
    hrt_slope=5,
    hrt_prematurity=0.2,
    hrt_pause=0.2,
    hrt_max_change=0.2,
    hrt_max_step_ms=200,
)
_NAN = float("nan")


def _empty(x):
    return x is None or np.size(x) == 0


def _vector(x):
    a = np.asarray(x)
    if a.dtype.kind not in "buif" or a.ndim > 2 or (a.ndim == 2 and min(a.shape) > 1):
        raise ValueError("Expected a real numeric vector")
    if not np.isfinite(a).all():
        raise ValueError("Values must be finite")
    return a.astype(float).ravel()


def _mask(x, n, default, name, per):
    """Binary flags of the input `name`, one per `per` ("beat" or "RR interval"); `default` when empty."""
    if _empty(x):
        return np.full(n, default, bool)
    a = _vector(x)
    if a.size != n or not np.isin(a, [0, 1]).all():
        unit = "beat" if per == "beat" else "RR interval (number of beats minus one)"
        raise ValueError(f"{name}: expected one binary flag per {unit}: {n} values of 0 or 1; got {a.size} values"
                         + ("" if a.size != n else " that are not all 0 or 1"))
    return a.astype(bool)


def _settings(params, nn_min, nn_max):
    o = _DEFAULTS.copy()
    if not _empty(params):
        if not isinstance(params, dict) or set(params) - o.keys():
            raise ValueError("Expected a dictionary of known options")
        o.update(params)
    for k, value in (("nn_min", nn_min), ("nn_max", nn_max)):
        if not _empty(value):
            if isinstance(params, dict) and k in params and not np.array_equal(params[k], value):
                raise ValueError("Conflicting values for " + k)
            o[k] = value
    if o["method"] not in ("lomb", "fft", "welch", "burg", "none"):
        raise ValueError("Unknown spectral estimator")
    allow_zero = ("coverage", "window", "nn_min", "welch_overlap", "hrt_prematurity",
                  "hrt_pause", "hrt_max_change", "hrt_max_step_ms")
    if o["band_cycles_edge"] not in ("lower", "upper"):
        raise ValueError("band_cycles_edge must be 'lower' or 'upper'")
    if o["time_unit"] not in ("s", "samples"):
        raise ValueError("time_unit must be 's' or 'samples'")
    if _empty(o["fs"]):
        o["fs"] = np.array([])
    if isinstance(params, dict) and "order" in params and "burg_lag_s" not in params:
        o["burg_lag_s"] = _vector(params["order"]).item()/_vector(o["resample"]).item()
    for k in o.keys() - {"method", "time_unit", "band_cycles_edge"}:
        if k == "fs" and _empty(o[k]):
            continue
        a = _vector(o[k])
        if k == "interval_mask":
            o[k] = a
        elif k in ("thresholds", "bands", "scales"):
            if not a.size or np.any(a < 0) or np.any(np.diff(a) <= 0):
                raise ValueError(k)
            o[k] = a
        else:
            if a.size != 1 or a[0] < 0 or (a[0] == 0 and k not in allow_zero):
                raise ValueError(k)
            o[k] = a[0]
    # The Burg lag belongs to the resampled tachogram, independently of the ECG grid.
    order = max(1, int(np.floor(o["burg_lag_s"]*o["resample"]+0.5)))
    if isinstance(params, dict) and "order" in params and o["order"] != order:
        raise ValueError("Conflicting order and burg_lag_s")
    o["order"] = order
    counts = ("dimension", "order", "min_anchors", "min_pvcs", "min_segment_nn", "min_segments",
              "min_spectral_nn", "fft_padding", "prsa_scale", "dfa_min_box", "dfa_crossover",
              "dfa_min_boxes", "dfa_per_octave", "dfa_min_scales", "hrt_pre", "hrt_post",
              "hrt_onset", "hrt_slope")
    for k in counts:
        if o[k] != int(o[k]):
            raise ValueError(k)
        o[k] = int(o[k])
    b, s = o["bands"], o["scales"]
    if b.size != len(_BANDS)+1 or b[0] or b[-1] >= o["resample"]/2 or o["coverage"] > 1:
        raise ValueError("Invalid bands, resampling rate or coverage")
    if np.any(s < 1) or np.any(s != np.floor(s)):
        raise ValueError("Scales must be positive integers")
    if o["nn_min"] >= o["nn_max"] or min(o["min_segment_nn"], o["min_segments"]) < 2:
        raise ValueError("Invalid NN limits or insufficient samples for a standard deviation")
    if o["min_spectral_nn"] < 2 or o["welch_overlap"] >= 1 or o["lomb_oversampling"] < 1:
        raise ValueError("Invalid spectral parameters")
    if o["dfa_min_box"] < 3 or o["dfa_min_scales"] < 2 or o["dfa_crossover"] <= o["dfa_min_box"]:
        raise ValueError("Invalid DFA box sizes or fit length")
    if (o["hrt_onset"] > min(o["hrt_pre"], o["hrt_post"]) or
            not 2 <= o["hrt_slope"] <= o["hrt_post"] or o["hrt_prematurity"] >= 1):
        raise ValueError("Invalid HRT baseline, response or slope window")
    return o


def hrv(beat_times, is_sinus=None, nn_min=None, nn_max=None, time_step=None,
        is_pvc=None, params=None):
    """Heart rate and heart rate variability (HRV) of a beat series.

    Computes, from the beat (R-peak) times: the NN-interval and heart rate statistics (SDNN, RMSSD,
    pNNx, SDANN, SDNN index), the Poincare plot descriptors, the spectral powers (ULF, VLF, LF,
    HF), the acceleration and deceleration capacities, the approximate, sample and multiscale
    entropies, the detrended fluctuation exponents and the heart rate turbulence. The heart rate
    fragmentation indexes are given by hrf.

    Method:

    1. The RR intervals are the differences of the beat times. An RR interval is accepted as an NN
       interval when both of its beats are sinus beats, nn_min < RR < nn_max and interval_mask
       accepts it. A rejected interval breaks the sequence of accepted NN intervals: it is neither
       replaced by an interpolated value nor removed so that its neighbors join, and no successive
       difference, template, box or anchor spans the gap. (Only the 'fft', 'welch' and 'burg'
       spectra interpolate, between the accepted intervals of an uninterrupted series; see 4.)
    2. Time domain (Task Force, 1996): sdnn is the standard deviation (n - 1) of all the NN
       intervals; rmssd, sdsd, nnx and pnnx use the differences of adjacent NN intervals. pnnx is
       relative to the number of these differences and a difference of exactly x is not counted
       (Mietus et al., 2002). sdann and sdnni use the consecutive segments of ``params['segment']``
       seconds; an NN interval belongs to the segment that contains its midpoint.
    3. Poincare plot (Brennan et al., 2001): sd1 and sd2 are the standard deviations of (NN_(i+1) -
       NN_i) / sqrt(2) and (NN_(i+1) + NN_i) / sqrt(2); so sd1 = sdsd / sqrt(2).
    4. Spectrum: the NN series, minus its mean, is placed at the midpoints of its intervals. 'lomb'
       fits a sine and a cosine at each frequency by least squares (Lomb, 1976; Scargle, 1982) and
       needs no resampling (Moody, 1993); the density is scaled so that a sinusoid of amplitude A
       has the power A^2 / 2. 'fft', 'welch' (Welch, 1967; Hann window) and 'burg' interpolate the
       series linearly at ``params['resample']``, which attenuates the high frequencies (by about
       23 % of the power at 0.25 Hz for a heart rate of 75 bpm); they are not computed (NaN) when a
       rejected interval interrupts the series. The powers are the integrals of the density between
       the band edges: of the sampled density (trapezoidal rule) for 'lomb', 'fft' and 'welch', and
       of the autoregressive model itself for 'burg', whose peaks can be much narrower than the
       frequency step of ``info['psd']``. A band is reported when two conditions hold. First, the record lasts at
       least min_band_cycles periods of the lower edge of the band (10 by default; Task Force,
       1996: "The recording should last for at least 10 times the wavelength of the lower frequency
       bound of the investigated component"): 67 s for HF (0.15 Hz), 250 s for LF (0.04 Hz) and
       3031 s for VLF (0.0033 Hz). The rule gives no duration for ULF, whose lower edge is 0 Hz:
       this implementation requires the same number of periods of its upper edge (3031 s), the
       lowest frequency that bounds it; the Task Force assesses ULF on 24 h recordings only. For
       'welch' the duration is that of a block, not of the record. The block is welch_seconds
       (300 s, the 5 min short-term segment of the Task Force), or the whole record when it is
       shorter: the default reports lf and hf on records of 5 min and longer, while blocks of 120 s
       report hf only (lf needs a block of at least 250 s). The blocks start every (1 -
       welch_overlap) block and the samples after the last complete block are not used; a record
       shorter than 1.5 blocks (with the default overlap) holds one block, and 'welch' is then a
       single periodogram with a Hann window. Second, the
       upper edge of the band is at most half the mean heart rate (in beats per second).
       total_power is the integral of the density from 0 Hz to the upper edge of HF, i.e. the
       variance of the NN intervals below 0.4 Hz, which is the total power of a short-term
       recording in the Task Force report (Table 2: "5 min total power", "approximately <= 0.4
       Hz"). It is reported when hf is, and includes the power below the bands that are not
       reported: it is not the sum of the reported bands. lf_hf, lf_nu and hf_nu need both lf and
       hf.
    5. Deceleration and acceleration capacities (Bauer et al., 2006): the anchors are the NN
       intervals longer (dc) or shorter (ac) than the one before, by at most prsa_max_change (5 %,
       as in Bauer et al., The Lancet, 2006); with prsa_scale = 2 the capacity is the average over
       the anchors of (X(0) + X(1) - X(-1) - X(-2)) / 4, X(0) being the anchor.
    6. Entropies: apen (Pincus, 1991) and sampen (Richman and Moorman, 2000) of templates of m
       intervals with the tolerance r x sdnn; two templates match when all their intervals differ
       by at most the tolerance. sampen leaves out the self-matches. mse (Costa et al., 2002) is
       the sampen of the averages of consecutive non-overlapping groups of intervals, with the
       tolerance of the original series.
    7. Detrended fluctuation analysis (Peng et al., 1995): each run is integrated and split into
       boxes, from both of its ends, a line is removed from each box, and alpha1 and alpha2 are the
       slopes of the log of the residual fluctuation against the log of the box size, below and
       from dfa_crossover.
    8. Heart rate turbulence (Schmidt et al., 1999; Bauer et al., 2008): for each accepted PVC, the
       onset is the relative change from the last two intervals before the coupling interval to the
       first two after the compensatory pause; to is their average. ts is the largest slope of the
       regression lines over five consecutive intervals of the average of the hrt_post intervals
       after the pause.

    Parameters
    ----------
    beat_times : array_like
        Beat (R-peak) times (s), strictly increasing, at least two (vector, any orientation).
        Sample indexes are accepted with ``params['time_unit'] = 'samples'`` and ``params['fs']``
        (Hz); only their differences are used, so 0-based and 1-based indexes are equivalent.
    is_sinus : array_like of bool, optional
        True (or 1) for a normal sinus beat, False (or 0) for any other beat (ectopic, artifact,
        unknown), one value per beat. Default: every beat that is not in is_pvc is a sinus beat.
    nn_min, nn_max : float, optional
        NN intervals (s) outside the open interval (nn_min, nn_max) are excluded; an interval of
        exactly nn_min or nn_max is excluded. Defaults: 0.3 and 1.8 s, as in hrf.
    time_step : float, optional
        Time resolution of the beat times (s), e.g. 1 / fs of the ECG they come from (fs in Hz, not
        necessarily an integer). When given, the times are rounded to the nearest multiple of
        time_step before they are differenced. Default: none, the times are used as given. Give it
        for times with a large origin (see Notes).
    is_pvc : array_like of bool, optional
        True (or 1) for a ventricular premature beat, one value per beat, used by the heart rate
        turbulence (a PVC cannot be a sinus beat). Default: no PVC (the turbulence is then NaN).
    params : dict, optional
        Dictionary of the settings that differ from the defaults (an unknown key is an error); it
        can also be the second argument when no beat labels are given. The keys, with their
        defaults:

        Input:

        - ``time_unit`` ('s'): 's' or 'samples', the unit of beat_times.
        - ``fs`` (none): sampling frequency of the ECG (Hz); required with 'samples' (unless
          time_step is given); with 's' the same as time_step = 1 / fs.
        - ``nn_min`` (0.3), ``nn_max`` (1.8): as the inputs nn_min and nn_max (s).
        - ``interval_mask`` (none): True (or 1) to accept and False (or 0) to reject an RR
          interval, one value per interval (number of beats - 1), e.g. from a signal quality or
          outlier test.

        Time domain:

        - ``thresholds`` ([20, 50]): thresholds x of the pNNx (ms), increasing.
        - ``segment`` (300): segment length (s) of SDANN and SDNN index.
        - ``coverage`` (0.8): smallest accepted fraction of the duration of a segment or window
          covered by NN intervals (0 to 1).
        - ``min_segment_nn`` (2), ``min_segments`` (2): smallest number of NN intervals per
          segment, and of segments.

        Sliding windows:

        - ``window`` (0): window length (s); 0 for no window.
        - ``increment`` (30): step between the window starts (s).

        Spectrum:

        - ``method`` ('lomb'): 'lomb' (least-squares periodogram of the unevenly sampled NN series,
          no resampling), 'fft' (periodogram), 'welch' (averaged periodograms), 'burg'
          (autoregressive) or 'none'.
        - ``bands`` ([0, 0.0033, 0.04, 0.15, 0.4]): the five edges (Hz) of the ULF, VLF, LF and HF
          bands.
        - ``resample`` (4): sampling frequency (Hz) of the interpolated NN series of 'fft', 'welch'
          and 'burg' (not that of the ECG).
        - ``min_block_s`` (1): shortest accepted interpolated series (s).
        - ``min_spectral_nn`` (4): smallest number of NN intervals of a spectrum.
        - ``min_band_cycles`` (10): periods of the edge frequency of a band that the record (or the
          Welch block) must contain for its power to be reported; the record must last at least
          min_band_cycles / edge seconds (edge in Hz). The default is the recommendation of the
          Task Force (1996, doi:10.1161/01.CIR.93.5.1043): "The recording should last for at least
          10 times the wavelength of the lower frequency bound of the investigated component".
        - ``band_cycles_edge`` ('lower'): the edge of the band that is counted, 'lower' (Task
          Force, 1996; with the default bands and 10 periods: HF 67 s, LF 250 s, VLF and ULF
          3031 s, about 50 min) or 'upper' (a weaker condition: at least min_band_cycles periods of
          the fastest oscillation of the band). The ULF band, whose lower edge is 0 Hz, always uses
          its upper edge.
        - ``lomb_oversampling`` (4): the frequency step of 'lomb' is 1 / (lomb_oversampling x
          duration of the record) (Hz).
        - ``fft_padding`` (4): zero-padding factor of 'fft', 'welch' and 'burg', which sets the
          frequency step of ``info['psd']``. The powers of 'burg' do not depend on it; its density
          needs a larger one to show the very narrow peaks of a nearly periodic series.
        - ``welch_seconds`` (300), ``welch_overlap`` (0.5): longest block (s) of 'welch' and overlap
          of the blocks (fraction of a block, 0 to below 1). The default block is the 5 min segment
          of the Task Force (1996, doi:10.1161/01.CIR.93.5.1043): "In order to standardize
          different studies investigating short-term HRV, 5 min recordings of a stationary system
          are preferred"; a shorter block (e.g. 120 s) gives more averages and a coarser frequency
          resolution, and may be too short for LF.
        - ``burg_lag_s`` (4): order of the autoregressive model as a time span (s); the order is
          round(burg_lag_s x resample) samples.
        - ``order`` (16): the same order in samples of the interpolated series; it replaces
          burg_lag_s when only order is given.

        Acceleration and deceleration capacities:

        - ``prsa_scale`` (2): NN intervals averaged on each side of the anchor.
        - ``prsa_max_change`` (0.05): largest relative change (fraction) of an anchor from the NN
          interval before it; a larger change is not an anchor. The default is the 5 % of Bauer et
          al. (The Lancet, 2006, doi:10.1016/S0140-6736(06)68735-7), which excludes the artefacts
          and the ectopic beats; 0.2 is used by Vest et al. (2018).
        - ``min_anchors`` (20): smallest number of anchors.

        Entropies:

        - ``dimension`` (2): template length m (NN intervals).
        - ``tolerance`` (0.15): tolerance r (fraction of SDNN).
        - ``scales`` (1 to 20): scale factors of the multiscale entropy (NN intervals per average).

        Detrended fluctuation analysis:

        - ``dfa_min_box`` (4), ``dfa_crossover`` (16): smallest box, and smallest box of alpha2 (NN
          intervals).
        - ``dfa_min_boxes`` (4): the largest box is the longest run of NN intervals divided by this
          number.
        - ``dfa_per_octave`` (8), ``dfa_min_scales`` (3): box sizes per octave, and smallest number
          of sizes of a slope.

        Heart rate turbulence:

        - ``hrt_pre`` (5), ``hrt_post`` (15): sinus intervals required before the coupling interval
          and after the compensatory pause.
        - ``hrt_onset`` (2), ``hrt_slope`` (5): intervals per side of the onset, and per regression
          of the slope.
        - ``hrt_prematurity`` (0.2), ``hrt_pause`` (0.2): smallest shortening of the coupling
          interval and lengthening of the pause (fractions of the mean of the hrt_pre intervals).
        - ``hrt_max_change`` (0.2): largest deviation of the sinus intervals from that mean
          (fraction).
        - ``hrt_max_step_ms`` (200): largest difference of successive sinus intervals (ms).
        - ``min_pvcs`` (5): smallest number of accepted PVCs.

    ``None`` or an empty input selects the default.

    Returns
    -------
    metrics : dict
        Dictionary of the measures of the whole record (NaN when a measure cannot be estimated):

        - ``n_rr``, ``n_nn``, ``n_pairs``: numbers of RR intervals, of accepted (NN) intervals and
          of pairs of adjacent NN intervals;
        - ``nn_rr``: n_nn / n_rr;
        - ``avnn``, ``median_nn``, ``mode_nn``, ``iqr_nn``: mean, median, mode (the smallest one)
          and interquartile range of the NN intervals (ms);
        - ``sdnn``: their standard deviation (ms);
        - ``variance_nn``: its square (ms^2);
        - ``skew_nn``, ``kurt_nn``: skewness and kurtosis (3 for a Gaussian), no unit;
        - ``hr_mean``, ``hr_median``, ``hr_min``, ``hr_max``, ``hr_sd``: statistics of the beat to
          beat heart rate 60000 / NN (bpm);
        - ``hr_from_avnn``: 60000 / avnn (bpm);
        - ``rmssd``, ``sdsd``: root mean square and standard deviation of the successive
          differences (ms);
        - ``nnx``, ``pnnx``: number and percentage (%) of the successive differences larger than
          each threshold;
        - ``nn50``, ``pnn50``: those of 50 ms;
        - ``sdann``: standard deviation of the segment means (ms);
        - ``sdnni``: mean of the segment standard deviations (ms; the SDNN index);
        - ``sd1``, ``sd2``: dispersion of the Poincare plot across and along the identity line
          (ms);
        - ``sd1_sd2``, ``sd2_sd1``: their ratios, no unit;
        - ``ulf``, ``vlf``, ``lf``, ``hf``: spectral powers of the bands (ms^2), NaN for a band
          that the record is too short for (see min_band_cycles);
        - ``total_power``: power from 0 Hz to the upper edge of HF (ms^2), NaN when hf is NaN; it
          is not the sum of the reported bands (Method, 4);
        - ``lf_hf``: lf / hf, no unit;
        - ``lf_nu``, ``hf_nu``: lf and hf in normalized units (%), 100 x power / (lf + hf); lf_hf,
          lf_nu and hf_nu are NaN unless both lf and hf are reported;
        - ``ac``, ``dc``: acceleration (negative) and deceleration capacities (ms);
        - ``apen``, ``sampen``: approximate and sample entropies (nats; sampen is inf when
          templates match but none of their extensions does);
        - ``mse``: sample entropy at each scale (nats);
        - ``alpha1``, ``alpha2``: detrended fluctuation exponents of the short and long boxes, no
          unit;
        - ``to``: turbulence onset (%);
        - ``ts``: turbulence slope (ms per NN interval).

    info : dict
        Dictionary of the intermediate results:

        - ``rr_ms``: RR intervals (ms);
        - ``valid``: True for the accepted (NN) ones;
        - ``pair_valid``: True for the pairs of adjacent NN intervals;
        - ``run_lengths``: lengths of the uninterrupted runs of NN intervals;
        - ``thresholds_ms``: the thresholds of nnx and pnnx (ms);
        - ``segment_means``, ``segment_sd``: mean and standard deviation (ms) of the accepted
          segments;
        - ``frequency_hz``, ``psd``: frequencies (Hz) and one-sided power spectral density
          (ms^2/Hz); with 'burg', samples of the density of the model, which can miss the top of a
          narrow peak: use the powers of metrics, not a sum over these samples;
        - ``band_resolved``: True for the bands (ULF, VLF, LF, HF) that are reported;
        - ``n_ac``, ``n_dc``: numbers of anchors;
        - ``scales``, ``tolerance_ms``: scales and tolerance (ms) of the entropies;
        - ``dfa_sizes``, ``dfa_fluctuation``: box sizes (NN intervals) and fluctuation (ms);
        - ``n_pvcs``, ``n_hrt``: numbers of PVCs, and of those used for to and ts;
        - ``window_start``: start of the windows (s, from the first beat);
        - ``window_coverage``: fraction of each window covered by NN intervals;
        - ``windows``: list of the metrics of each window (None when the coverage is too low);
        - ``params``: the settings used (they can be given back as params).

        The vectors are 1-D arrays.

    Notes
    -----
    Times in seconds lose resolution as their origin grows: a double-precision time near 86400 s
    (one day) is a multiple of 1.5e-11 s, and one near 1.7e9 s (a Unix time) of 2.4e-7 s. The RR
    intervals then carry this rounding error, and a constant RR series is no longer exactly
    constant. The measures that depend on the sign of a change or on the ratio to the variability
    (ac, dc, the entropies, alpha1 and alpha2) turn it into ordinary-looking values. Give time_step,
    or sample indexes with ``params['time_unit'] = 'samples'`` and ``params['fs']``, or times
    computed from sample indexes that start near zero.

    A missed beat gives an RR interval of about twice the usual one, which may still be below
    nn_max; give is_sinus or interval_mask to exclude it. rmssd, pnnx, sd1, hf and alpha1 are the
    most sensitive to such errors. sdnn, the powers and the entropies depend on the duration of the
    record: compare records of the same duration. sdann, ulf and the turbulence were defined on 24
    h records. The conventions that differ between publications are settings: the ULF/VLF edge
    (0.003 Hz in the Task Force report, 0.0033 Hz here, as in Vest et al., 2018), the largest
    change of an anchor (0.05 here, as in Bauer et al., 2006; 0.2 in Vest et al., 2018), the
    tolerance (0.1 to 0.25) and the limits of the boxes. The Task Force report states its rule of
    10 periods together with "recording of approximately 1 min is needed to assess the HF
    components of HRV while approximately 2 min are needed to address the LF component"; the rule
    itself gives 250 s for the LF band of 0.04 Hz, and the rule is what is applied here. A band is
    reported from a shorter record with a smaller min_band_cycles, or with band_cycles_edge =
    'upper' and min_band_cycles = 1 (one period of the upper edge). For the 12 rhythm features of a
    record in one vector (with its own percentile-based outlier rejection) see ecg_hrv_features,
    which gives RMSSD, SDNN, the heart rate and the fragmentation indexes.

    See Also
    --------
    hrf, ecg_hrv_features, heart_rate_variability

    References
    ----------
    Task Force of the European Society of Cardiology and the North American Society of Pacing and
    Electrophysiology, "Heart rate variability: standards of measurement, physiological
    interpretation and clinical use," Circulation 93(5):1043-1065, 1996.
    doi:10.1161/01.CIR.93.5.1043.

    F. Shaffer and J. P. Ginsberg, "An overview of heart rate variability metrics and norms,"
    Frontiers in Public Health 5:258, 2017. doi:10.3389/fpubh.2017.00258.

    A. N. Vest et al., "An open source benchmarked toolbox for cardiovascular waveform and interval
    analysis," Physiological Measurement 39(10):105004, 2018. doi:10.1088/1361-6579/aae021.

    J. E. Mietus et al., "The pNNx files: re-examining a widely used heart rate variability
    measure," Heart 88(4):378-380, 2002. doi:10.1136/heart.88.4.378.

    M. Brennan, M. Palaniswami and P. Kamen, "Do existing measures of Poincare plot geometry
    reflect nonlinear features of heart rate variability?," IEEE Trans. Biomed. Eng.
    48(11):1342-1347, 2001. doi:10.1109/10.959330.

    N. R. Lomb, "Least-squares frequency analysis of unequally spaced data," Astrophysics and Space
    Science 39(2):447-462, 1976. doi:10.1007/BF00648343.

    J. D. Scargle, "Studies in astronomical time series analysis. II. Statistical aspects of
    spectral analysis of unevenly spaced data," The Astrophysical Journal 263:835-853, 1982.
    doi:10.1086/160554.

    G. B. Moody, "Spectral analysis of heart rate without resampling," Computers in Cardiology
    1993, 715-718. doi:10.1109/CIC.1993.378302.

    P. D. Welch, "The use of fast Fourier transform for the estimation of power spectra," IEEE
    Trans. Audio Electroacoust. 15(2):70-73, 1967. doi:10.1109/TAU.1967.1161901.

    J. P. Burg, "Maximum entropy spectral analysis," Ph.D. dissertation (1975), Stanford
    University.

    A. Bauer et al., "Phase-rectified signal averaging detects quasi-periodicities in
    non-stationary data," Physica A 364:423-434, 2006. doi:10.1016/j.physa.2005.08.080.

    A. Bauer et al., "Deceleration capacity of heart rate as a predictor of mortality after
    myocardial infarction: cohort study," The Lancet 367(9523):1674-1681, 2006.
    doi:10.1016/S0140-6736(06)68735-7.

    S. M. Pincus, "Approximate entropy as a measure of system complexity," PNAS 88(6):2297-2301,
    1991. doi:10.1073/pnas.88.6.2297.

    J. S. Richman and J. R. Moorman, "Physiological time-series analysis using approximate entropy
    and sample entropy," Am. J. Physiol. Heart Circ. Physiol. 278(6):H2039-H2049, 2000.
    doi:10.1152/ajpheart.2000.278.6.H2039.

    M. Costa, A. L. Goldberger and C.-K. Peng, "Multiscale entropy analysis of complex physiologic
    time series," Physical Review Letters 89:068102, 2002. doi:10.1103/PhysRevLett.89.068102.

    C.-K. Peng et al., "Quantification of scaling exponents and crossover phenomena in
    nonstationary heartbeat time series," Chaos 5(1):82-87, 1995. doi:10.1063/1.166141.

    G. Schmidt et al., "Heart-rate turbulence after ventricular premature beats as a predictor of
    mortality after acute myocardial infarction," The Lancet 353(9162):1390-1396, 1999.
    doi:10.1016/S0140-6736(98)08428-1.

    A. Bauer et al., "Heart rate turbulence: standards of measurement, physiological
    interpretation, and clinical use," J. Am. Coll. Cardiol. 52(17):1353-1365, 2008.
    doi:10.1016/j.jacc.2008.07.041.

    Examples
    --------
    NN intervals of 1, 0.8 and 1 s: the differences are -200 and +200 ms:

    >>> metrics, info = hrv([0, 1, 1.8, 2.8], time_step=0.001)
    >>> float(metrics["rmssd"]), float(metrics["pnn50"])  # ms, %
    (200.0, 100.0)

    The same from the R-peak sample indexes of an ECG sampled at 250 Hz:

    >>> metrics, info = hrv([0, 250, 450, 700], {"time_unit": "samples", "fs": 250})
    >>> float(metrics["rmssd"])
    200.0

    HRV of the R-peaks of an ECG in windows of 5 minutes, every minute:

    >>> _, _, r_peaks, _ = peak_det_likelihood_long_recs(ecg, fs, 10, 1)  # doctest: +SKIP
    >>> metrics, info = hrv(r_peaks / fs, None, None, None, 1 / fs, None,
    ...                     {"window": 300, "increment": 60})  # doctest: +SKIP
    """
    t = _vector(beat_times)
    if isinstance(is_sinus, dict):
        if not _empty(params) and params != {}:
            raise ValueError("Duplicate params")
        params, is_sinus = is_sinus, None
    o = _settings(params, nn_min, nn_max)
    lo, hi = o["nn_min"], o["nn_max"]
    if t.size < 2 or np.any(np.diff(t) <= 0):
        raise ValueError("Need strictly increasing beat times")
    pvc = _mask(is_pvc, t.size, False, "is_pvc", "beat")
    sinus = ~pvc if _empty(is_sinus) else _mask(is_sinus, t.size, True, "is_sinus", "beat")
    if np.any(sinus & pvc):
        raise ValueError("A PVC cannot be sinus")
    if not _empty(time_step):
        dt = _vector(time_step).item()
        if dt <= 0:
            raise ValueError("time_step must be positive")
        if not _empty(o["fs"]) and not np.isclose(dt*o["fs"], 1, rtol=1e-12, atol=0):
            raise ValueError("time_step and fs must be reciprocal")
        o["fs"] = 1/dt
    if o["time_unit"] == "samples" and _empty(o["fs"]):
        raise ValueError("Sample indices require fs in Hz or time_step in seconds")
    if not _empty(o["fs"]):
        dt = 1/o["fs"]
        # Difference integer indices first. Only durations enter the analysis.
        if o["time_unit"] == "samples":
            if np.any(t != np.floor(t)):
                raise ValueError("Sample indices must be integers")
            ticks = t
        else:
            ticks = np.sign(t)*np.floor(abs(t)/dt + 0.5)
        if np.any(np.diff(ticks) <= 0):
            raise ValueError("Beats coincide on the sampling grid")
        t = (ticks - ticks[0])*dt
        rr = np.diff(ticks)*dt
    else:
        rr = np.diff(t)
        t = t - t[0]

    # RR in ms, rounded to 1 ps to suppress round-off at the NN bounds.
    x = np.floor(rr*(_TICKS_PER_MS*_MS_PER_S) + 0.5)/_TICKS_PER_MS
    good = sinus[1:] & sinus[:-1] & (x > lo*_MS_PER_S) & (x < hi*_MS_PER_S)
    accepted = _mask(o["interval_mask"], x.size, True, "interval_mask", "RR interval")
    good &= accepted
    # For HRT, the coupling interval and compensatory pause must both pass the quality mask.
    pvc_ok = pvc.copy()
    pvc_ok[1:] &= accepted
    pvc_ok[:-1] &= accepted
    m, d = _measure(t, x, good, pvc_ok, o)
    d["n_pvcs"] = int(pvc.sum())
    d.update(rr_ms=x, valid=good, pair_valid=good[:-1] & good[1:], params=o,
             windows=[], window_start=np.array([]), window_coverage=np.array([]))

    # Sliding windows include only complete NN intervals. Coverage is their cumulative duration
    # divided by the window length.
    if o["window"]:
        w = o["window"]
        starts = np.arange(max(0, int(np.floor((t[-1]-w+_EDGE_S)/o["increment"]))+1))*o["increment"]
        cov = np.zeros(len(starts))
        for j, a in enumerate(starts):
            i, k = np.searchsorted(t, [a-_EDGE_S, a+w+_EDGE_S])
            sl = slice(i, max(i, k-1))
            cov[j] = x[sl][good[sl]].sum()/(_MS_PER_S*w)
            item = None
            if k-i >= 2 and cov[j]+_COVERAGE_TOL >= o["coverage"]:
                item, _ = _measure(t[i:k]-t[i], x[sl], good[sl], pvc_ok[i:k], o)
            d["windows"].append(item)
        d.update(window_start=starts, window_coverage=cov)
    return m, d


def _sd(x):
    if len(x) < 2:
        return _NAN
    return 0.0 if np.ptp(x) == 0 else np.std(x, ddof=1)


def _ratio(a, b):
    return a/b if b > 0 else _NAN


def _measure(t, x, g, pvc, o):
    # Pool NN intervals for distribution statistics. Form pairs and runs on the original RR grid
    # so a rejected interval breaks the sequence.
    y = x[g]
    pair = g[1:] & g[:-1]
    a, b = x[:-1][pair], x[1:][pair]
    delta = b-a
    edges = np.flatnonzero(np.diff(np.r_[False, g, False])).reshape(-1, 2)
    runs = [x[i:j] for i, j in edges]
    m = dict.fromkeys(("avnn median_nn mode_nn variance_nn skew_nn kurt_nn iqr_nn sdnn "
                       "hr_mean hr_median hr_min hr_max hr_sd hr_from_avnn rmssd sdsd "
                       "sd1 sd2 sd1_sd2 sd2_sd1 sdann sdnni").split(), _NAN)
    m.update(n_rr=len(x), n_nn=len(y), nn_rr=len(y)/len(x), n_pairs=len(a))
    d = dict(run_lengths=np.array([len(r) for r in runs]), thresholds_ms=o["thresholds"])
    if y.size:
        u, counts = np.unique(y, return_counts=True)
        z = y-y.mean()
        # hr_mean weights each beat equally. hr_from_avnn weights each rate by its interval
        # duration.
        r = _MS_PER_MIN/y
        m.update(avnn=y.mean(), median_nn=np.median(y), mode_nn=u[counts.argmax()],
                 variance_nn=_sd(y)**2, sdnn=_sd(y), iqr_nn=np.diff(np.percentile(y, [25, 75]))[0],
                 hr_mean=r.mean(), hr_median=np.median(r), hr_min=r.min(), hr_max=r.max(),
                 hr_sd=_sd(r), hr_from_avnn=_MS_PER_MIN/y.mean())
        if len(u) > 1:
            z = z/np.sqrt(np.mean(z*z))
            m.update(skew_nn=np.mean(z**3), kurt_nn=np.mean(z**4))

    # Poincare SD1 and SD2 are the sample SDs perpendicular and parallel to the line of
    # identity.
    if len(a):
        m.update(rmssd=np.sqrt(np.mean(delta**2)), sdsd=_sd(delta),
                 sd1=_sd(delta)/np.sqrt(2), sd2=_sd(a+b)/np.sqrt(2))
        m.update(sd1_sd2=_ratio(m["sd1"], m["sd2"]), sd2_sd1=_ratio(m["sd2"], m["sd1"]))
    # Strict pNNx threshold with a 1 ps tolerance for ties on the sampling grid.
    m["nnx"] = np.array([np.sum(abs(delta) > h+_TIE_MS) for h in o["thresholds"]])
    m["pnnx"] = 100*m["nnx"]/len(a) if len(a) else np.full(len(m["nnx"]), np.nan)
    m["nn50"] = int(np.sum(abs(delta) > _NN50_MS+_TIE_MS))
    m["pnn50"] = _ratio(100*m["nn50"], len(a))

    # SDANN and SDNNI use disjoint segments. Assign each NN by its midpoint and apportion its
    # duration by overlap for the coverage test.
    w = o["segment"]
    means, sds = [], []
    for j in range(int(np.floor((t[-1]+_EDGE_S)/w))):
        l, h = j*w, (j+1)*w
        i = max(0, np.searchsorted(t, l, "right")-1)
        k = min(len(x), np.searchsorted(t, h))
        left, right = t[i:k], t[i+1:k+1]
        mid = (left+right)/2
        v = x[i:k][g[i:k] & (mid >= l) & (mid < h)]
        cov = (np.minimum(right, h)-np.maximum(left, l))[g[i:k]].sum()
        if len(v) >= o["min_segment_nn"] and cov+_EDGE_S >= w*o["coverage"]:
            means.append(v.mean())
            sds.append(_sd(v))
    d.update(segment_means=np.array(means), segment_sd=np.array(sds))
    if len(means) >= o["min_segments"]:
        m.update(sdann=_sd(means), sdnni=np.mean(sds))
    _spectrum(m, d, (t[:-1]+t[1:])/2, x, g, o)
    _dynamics(m, d, runs, o)
    _turbulence(m, d, x, g, pvc, o)
    return m, d


def _fourier(t, y, k):
    """Nonuniform Fourier sums on integer harmonics. t is in cycles."""
    direct_limit, block_size = 2_000_000, 128
    grid_factor, taylor_degree = 16, 10
    if len(t)*k < direct_limit:
        out = np.empty(k, complex)
        for i in range(0, k, block_size):
            j = np.arange(i+1, min(i+block_size, k)+1)
            out[i:i+len(j)] = np.sum(np.exp(-2j*np.pi*j[:, None]*t)*y, axis=1)
        return out
    # Expand the residual phase about the nearest FFT grid point. The 16-fold oversampling
    # bounds the phase correction by pi/16 rad.
    n = 2**int(np.ceil(np.log2(grid_factor*k)))
    idx = np.floor(n*t+0.5).astype(int)
    residual = t*n-idx
    factor = -2j*np.pi*np.arange(1, k+1)/n
    out = np.zeros(k, complex)
    for q in range(taylor_degree, -1, -1):
        hist = np.bincount(idx % n, weights=y*residual**q, minlength=n)
        out = np.fft.rfft(hist)[1:k+1] + factor*out/(q+1)
    return out


def _ar_band_power(a, variance, fs, edges):
    """Power of an autoregressive model between consecutive frequencies `edges` (Hz, from 0 to below
    fs / 2), for a series of the given variance sampled at fs (Hz)."""
    nodes = 16  # Gauss-Legendre nodes per panel: each panel is a factor 4 or more inside the region
    #             where the density is analytic, so the relative error is about 4^(-2 x 16), below eps
    poles = np.roots(a)
    poles = poles[poles != 0]
    center = np.angle(poles)*fs/(2*np.pi)
    # Distance of a pole to the unit circle; its resolution is eps
    gap = np.maximum(abs(1-abs(poles)), np.finfo(float).eps)
    # The density varies around the frequency of a pole on the scale of the distance of the pole to
    # the unit circle, in Hz. The panels start with that width at the pole and double away from it.
    # center + fs: the periodic images of the poles of negative frequency.
    ends = np.r_[edges, fs/2]
    grid = [ends]
    for f0, width in zip(center, gap*fs/(2*np.pi)):
        steps = width*2.0**np.arange(max(0, int(np.ceil(np.log2(fs/width))))+1)
        for c in (f0, f0+fs):
            grid.append(np.r_[c-steps, c, c+steps])
    grid = np.concatenate(grid)
    grid = np.unique(np.r_[ends, grid[(grid > 0) & (grid < fs/2)]])
    x, w = np.polynomial.legendre.leggauss(nodes)
    half = np.diff(grid)/2
    f = (grid[:-1]+half)[:, None]+half[:, None]*x
    # |A(f)|^2 as the product of the squared distances to the poles, free of cancellation
    den = np.ones_like(f)
    for f0, u in zip(center, gap):
        den *= u*u+4*(1-u)*np.sin(np.pi*(f-f0)/fs)**2
    area = half*((1/den) @ w)
    # The power of a Burg model over 0 to fs / 2 is the variance of the series: the share of each
    # band gives its power, without the prediction error variance (at round-off level for a
    # periodic series).
    share = np.array([area[(grid[:-1] >= lo) & (grid[:-1] < hi)].sum()
                      for lo, hi in zip(edges, edges[1:])])
    return variance*share/area.sum()


def _spectrum(m, d, mid, x, g, o):
    names = _BANDS
    m.update(dict.fromkeys((*names, "total_power", "lf_hf", "lf_nu", "hf_nu"), _NAN))
    d.update(frequency_hz=np.array([]), psd=np.array([]), band_resolved=np.zeros(len(names), bool))
    y, t = x[g], mid[g]
    method, edges, fs = o["method"], o["bands"], o["resample"]
    if method == "none" or len(y) < o["min_spectral_nn"]:
        return
    t = t-t[0]
    # Recover the observation span from the midpoint times and the two outer half intervals.
    duration = t[-1]+(y[0]+y[-1])/(2*_MS_PER_S)
    span = duration
    power = None
    if method == "lomb":
        df = 1/(o["lomb_oversampling"]*span)
        k = int(np.ceil(edges[-1]/df))
        f = df*np.arange(1, k+1)
        # Lomb fit at f. The data projection at f and the sampling pattern at 2f determine the
        # sine and cosine normal equations.
        z = _fourier(t*df, y-(y[0] if np.ptp(y) == 0 else y.mean()), k)
        c = _fourier(2*t*df, np.ones(len(y)), k)
        n = len(y)
        det = n*n-abs(c)**2
        # At a rank-one frequency (e.g. Nyquist on a uniform grid) only
        # one projection exists. Use its power instead of dividing by zero.
        rank_tol = 1e-12
        regular = det > rank_tol*n*n
        ps = span*abs(z)**2/n**2
        numer = n*abs(z)**2-(np.conj(c)*z*z).real
        # Scale the squared projection by T/N to obtain a one-sided PSD (ms^2/Hz).
        ps[regular] = (2*span/n)*numer[regular]/det[regular]
    else:
        if not np.all(g[np.flatnonzero(g)[0]:np.flatnonzero(g)[-1]+1]):
            return  # Never interpolate across excluded intervals.
        v = np.interp(np.arange(int(np.floor(t[-1]*fs))+1)/fs, t, y)
        v -= v[0] if np.ptp(v) == 0 else v.mean()
        size = len(v) if method != "welch" else min(len(v), int(o["welch_seconds"]*fs))
        min_block_samples = max(2, int(np.ceil(o["min_block_s"]*fs)))
        if size < min_block_samples:
            return
        span = size/fs
        nfft = 2**int(np.ceil(np.log2(o["fft_padding"]*size)))
        df = fs/nfft
        k = int(np.ceil(edges[-1]/df))
        f = df*np.arange(1, k+1)
        if method == "burg":
            if o["order"] >= size-1:
                return
            # Burg recursion. Each reflection coefficient updates the AR polynomial and the
            # prediction error variance.
            a, e = np.ones(1), np.mean(v*v)
            fw, bw = v[1:], v[:-1]
            for _ in range(o["order"]):
                energy = np.sum(fw**2+bw**2)
                if energy == 0:
                    break
                r = -2*np.sum(fw*bw)/energy
                if abs(r) >= 1:
                    return
                a = np.r_[a, 0] + r*np.r_[0, a[::-1]]
                e *= 1-r*r
                fw, bw = (fw+r*bw)[1:], (bw+r*fw)[:-1]
            ps = (2*e/fs)/abs(np.fft.rfft(a, nfft)[1:k+1])**2
            power = _ar_band_power(a, np.mean(v*v), fs, edges)
        else:
            win = np.hanning(size) if method == "welch" else np.ones(size)
            ps = np.zeros(k)
            starts = range(0, len(v)-size+1, max(1, int(size*(1-o["welch_overlap"]))))
            for i in starts:
                block = v[i:i+size]
                ps += abs(np.fft.rfft(win*(block-block.mean()), nfft)[1:k+1])**2
            # One-sided density, normalized by the taper energy and number of blocks.
            ps *= 2/(len(starts)*fs*np.sum(win**2))

    # Insert the band edges before integration so each trapezoid belongs to one band.
    fp, pp = np.r_[0, f], np.r_[0, np.maximum(ps, 0)]
    grid = np.unique(np.r_[edges, f[f < edges[-1]]])
    p = np.interp(grid, fp, pp)
    if power is None:
        area = np.diff(grid)*(p[:-1]+p[1:])/2
        power = np.array([area[(grid[:-1] >= lo) & (grid[:-1] < hi)].sum()
                          for lo, hi in zip(edges, edges[1:])])
    # Require min_band_cycles periods of the lower band edge within the analysis block (Task
    # Force, 1996), or of the upper edge when that is selected or the lower edge is 0 Hz. Limit
    # the upper edge to half the mean NN sampling rate.
    cycle_tol, freq_tol_hz = 1e-12, 1e-12
    bound = edges[1:] if o["band_cycles_edge"] == "upper" else np.where(edges[:-1] == 0,
                                                                        edges[1:], edges[:-1])
    resolved = ((bound*span >= o["min_band_cycles"]-cycle_tol) &
                (edges[1:] <= len(y)/(2*duration)+freq_tol_hz))
    d.update(frequency_hz=grid, psd=p, band_resolved=resolved)
    for name, val, ok in zip(names, power, resolved):
        if ok:
            m[name] = val
    if resolved[-1]:
        m["total_power"] = power.sum()
    lf, hf = m["lf"], m["hf"]
    m.update(lf_hf=_ratio(lf, hf), lf_nu=_ratio(100*lf, lf+hf), hf_nu=_ratio(100*hf, lf+hf))


def _entropy(runs, dim, tol, approximate=False):
    """Chebyshev matches. Templates never cross gaps, comparisons may span runs."""
    def templates(n):
        return np.vstack([np.lib.stride_tricks.sliding_window_view(v, n)
                          for v in runs if len(v) >= n])

    def count(a):
        if np.all(a == a[0]):
            return np.full(len(a), len(a), dtype=np.int64)
        # On a quantized or periodic record, use multiplicities instead of
        # enumerating the same neighbors for every repeated template.
        min_rows, max_unique, min_compression = 2048, 4096, 4
        if len(a) > min_rows:
            u, inv, weight = np.unique(a, axis=0, return_inverse=True, return_counts=True)
            if len(u) <= min(max_unique, len(a)//min_compression):
                tree = cKDTree(u)
                c = np.empty(len(u), dtype=np.int64)
                for j, row in enumerate(u):
                    c[j] = weight[tree.query_ball_point(row, tol, p=np.inf)].sum()
                return c[inv.ravel()]
        return cKDTree(a).query_ball_point(a, tol, p=np.inf, return_length=True)

    if not any(len(r) > dim for r in runs):
        return _NAN, _NAN
    # SampEn compares the same starting points at both dimensions. Exclude each template from
    # its own match count.
    long = templates(dim+1)
    full = count(long)
    num = full.sum()-len(long)
    den = count(long[:, :-1]).sum()-len(long)
    samp = np.log(den/num) if num else (np.inf if den else _NAN)
    ap = _NAN
    if approximate and len(long) >= 2:
        # ApEn includes self-matches and all available starts at each dimension.
        short = count(templates(dim))
        ap = np.mean(np.log(short/len(short)))-np.mean(np.log(full/len(full)))
    return samp, ap


def _dynamics(m, d, runs, o):
    # The anchor separates two adjacent blocks of s NN intervals.
    s = o["prsa_scale"]
    for name, sign in (("ac", -1), ("dc", 1)):
        values = []
        for r in runs:
            if len(r) < 2*s:
                continue
            blocks = np.lib.stride_tricks.sliding_window_view(r, 2*s)
            prev = blocks[:, s-1]
            change = blocks[:, s]-prev
            keep = (sign*change > 0) & (abs(change) <= o["prsa_max_change"]*prev+_TIE_MS)
            contrast = (blocks[:, s:].sum(1)-blocks[:, :s].sum(1))/(2*s)
            values.extend(contrast[keep])
        d["n_"+name] = len(values)
        m[name] = np.mean(values) if len(values) >= o["min_anchors"] else _NAN

    # MSE uses the original SDNN at every scale. Restart block averaging at each gap.
    tol = o["tolerance"]*m["sdnn"]
    m["sampen"], m["apen"] = _entropy(runs, o["dimension"], tol, True)
    mse = []
    for scale in o["scales"].astype(int):
        coarse = [r[:len(r)//scale*scale].reshape(-1, scale).mean(1)
                  for r in runs if len(r)//scale > o["dimension"]]
        mse.append(m["sampen"] if scale == 1 else _entropy(coarse, o["dimension"], tol)[0])
    m["mse"] = np.array(mse)
    d.update(scales=o["scales"], tolerance_ms=tol)

    # DFA1. Integrate each run separately. Place complete boxes from both ends so the remainder
    # at either end contributes to the fluctuation estimate.
    limit = max(map(len, runs), default=0)//o["dfa_min_boxes"]
    density = o["dfa_per_octave"]
    grid_tol = 1e-10
    octaves = np.log2(max(limit, 1)/o["dfa_min_box"])
    steps = np.arange(max(0, int(np.floor(density*octaves+grid_tol))+1))
    sizes = np.unique(np.floor(o["dfa_min_box"]*2**(steps/density)+0.5))
    sizes = sizes[sizes <= limit].astype(int)
    profile = [np.cumsum(r-r.mean()) for r in runs]
    fluct = []
    for n in sizes:
        u = np.arange(n)-(n-1)/2
        ss, count = 0., 0
        for r in profile:
            k = len(r)//n*n
            if not k:
                continue
            for block in (r[:k], r[-k:]):
                z = block.reshape(-1, n)
                # Centering the time axis makes the constant and linear terms orthogonal.
                residual = z-z.mean(1, keepdims=True)-(z*u).sum(1, keepdims=True)*u/(u@u)
                ss += np.sum(residual**2)
                count += k
        fluct.append(np.sqrt(ss/count))
    fluct = np.array(fluct)
    d.update(dfa_sizes=sizes, dfa_fluctuation=fluct)
    split = o["dfa_crossover"]
    fluct_floor_ms = 1e-9
    for key, select in (("alpha1", sizes < split), ("alpha2", sizes >= split)):
        # Omit numerical zeros before fitting the log-log slope.
        use = select & (fluct > fluct_floor_ms)
        m[key] = np.polyfit(np.log(sizes[use]), np.log(fluct[use]), 1)[0] if use.sum() >= o["dfa_min_scales"] else _NAN


def _turbulence(m, d, x, g, pvc, o):
    n_pre, n_post = o["hrt_pre"], o["hrt_post"]
    onset, width = o["hrt_onset"], o["hrt_slope"]
    onsets, post = [], []
    for i in np.flatnonzero(pvc):
        # RR[i-1] ends at the PVC and RR[i] spans the compensatory pause.
        coupling, pause = i-1, i
        before = slice(coupling-n_pre, coupling)
        response = slice(pause+1, pause+1+n_post)
        if before.start < 0 or response.stop > len(x):
            continue
        if not (g[before].all() and g[response].all()):
            continue
        pre, after = x[before], x[response]
        base = pre.mean()
        if (x[coupling] > (1-o["hrt_prematurity"])*base+_TIE_MS or
                x[pause] < (1+o["hrt_pause"])*base-_TIE_MS):
            continue
        if any(np.any(abs(np.diff(v)) > o["hrt_max_step_ms"]) or
               np.any(abs(v-base) > o["hrt_max_change"]*base+_TIE_MS) for v in (pre, after)):
            continue
        onsets.append(100*(after[:onset].sum()/pre[-onset:].sum()-1))
        post.append(after)
    d.update(n_pvcs=int(pvc.sum()), n_hrt=len(post))
    m.update(to=_NAN, ts=_NAN)
    if len(post) >= o["min_pvcs"]:
        # Average onset per event. Fit slopes to the averaged tachogram.
        m["to"] = np.mean(onsets)
        u = np.arange(width)-(width-1)/2
        slope_weights = u/(u@u)
        m["ts"] = np.max(np.correlate(np.mean(post, axis=0), slope_weights, "valid"))
