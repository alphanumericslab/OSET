function [metrics, info] = hrv(beat_times, is_sinus, nn_min, nn_max, time_step, is_pvc, params)
% hrv - Heart rate and heart rate variability (HRV) of a beat series.
%
%   Computes, from the beat (R-peak) times: the NN-interval and heart rate
%   statistics (SDNN, RMSSD, pNNx, SDANN, SDNN index), the Poincare plot
%   descriptors, the spectral powers (ULF, VLF, LF, HF), the acceleration and
%   deceleration capacities, the approximate, sample and multiscale
%   entropies, the detrended fluctuation exponents and the heart rate
%   turbulence. The heart rate fragmentation indexes are given by hrf.
%
% Syntax:
%   [metrics, info] = hrv(beat_times)
%   [metrics, info] = hrv(beat_times, params)
%   [metrics, info] = hrv(beat_times, is_sinus, nn_min, nn_max, time_step, is_pvc, params)
%
% Inputs:
%   beat_times: Beat (R-peak) times (s), strictly increasing, at least two
%       (vector, any orientation). Sample indexes are accepted with
%       params.time_unit = 'samples' and params.fs (Hz); only their
%       differences are used, so 0-based and 1-based indexes are equivalent.
%   is_sinus (optional): true (or 1) for a normal sinus beat, false (or 0)
%       for any other beat (ectopic, artifact, unknown), one value per beat.
%       Default: every beat that is not in is_pvc is a sinus beat.
%   nn_min, nn_max (optional): NN intervals (s) outside the open interval
%       (nn_min, nn_max) are excluded; an interval of exactly nn_min or
%       nn_max is excluded. Defaults: 0.3 and 1.8 s, as in hrf.
%   time_step (optional): Time resolution of the beat times (s), e.g. 1 / fs
%       of the ECG they come from (fs in Hz, not necessarily an integer).
%       When given, the times are rounded to the nearest multiple of
%       time_step before they are differenced. Default: none, the times are
%       used as given. Give it for times with a large origin (see Notes).
%   is_pvc (optional): true (or 1) for a ventricular premature beat, one
%       value per beat, used by the heart rate turbulence (a PVC cannot be a
%       sinus beat). Default: no PVC (the turbulence is then NaN).
%   params (optional): Structure of the settings that differ from the
%       defaults (an unknown field is an error); it can also be the second
%       argument when no beat labels are given. The fields, with their
%       defaults:
%       Input:
%       time_unit ('s'): 's' or 'samples', the unit of beat_times.
%       fs ([]): sampling frequency of the ECG (Hz); required with
%           'samples' (unless time_step is given); with 's' the same as
%           time_step = 1 / fs.
%       nn_min (0.3), nn_max (1.8): as the inputs nn_min and nn_max (s).
%       interval_mask ([]): true (or 1) to accept and false (or 0) to reject
%           an RR interval, one value per interval (number of beats - 1),
%           e.g. from a signal quality or outlier test.
%       Time domain:
%       thresholds ([20 50]): thresholds x of the pNNx (ms), increasing.
%       segment (300): segment length (s) of SDANN and SDNN index.
%       coverage (0.8): smallest accepted fraction of the duration of a
%           segment or window covered by NN intervals (0 to 1).
%       min_segment_nn (2), min_segments (2): smallest number of NN
%           intervals per segment, and of segments.
%       Sliding windows:
%       window (0): window length (s); 0 for no window.
%       increment (30): step between the window starts (s).
%       Spectrum:
%       method ('lomb'): 'lomb' (least-squares periodogram of the unevenly
%           sampled NN series, no resampling), 'fft' (periodogram), 'welch'
%           (averaged periodograms), 'burg' (autoregressive) or 'none'.
%       bands ([0 0.0033 0.04 0.15 0.4]): the five edges (Hz) of the ULF,
%           VLF, LF and HF bands.
%       resample (4): sampling frequency (Hz) of the interpolated NN series
%           of 'fft', 'welch' and 'burg' (not that of the ECG).
%       min_block_s (1): shortest accepted interpolated series (s).
%       min_spectral_nn (4): smallest number of NN intervals of a spectrum.
%       min_band_cycles (10): periods of the edge frequency of a band that
%           the record (or the Welch block) must contain for its power to be
%           reported; the record must last at least min_band_cycles / edge
%           seconds (edge in Hz). The default is the recommendation of the
%           Task Force (1996, doi:10.1161/01.CIR.93.5.1043): "The recording
%           should last for at least 10 times the wavelength of the lower
%           frequency bound of the investigated component".
%       band_cycles_edge ('lower'): the edge of the band that is counted,
%           'lower' (Task Force, 1996; with the default bands and 10 periods:
%           HF 67 s, LF 250 s, VLF and ULF 3031 s, about 50 min) or 'upper'
%           (a weaker condition: at least min_band_cycles periods of the
%           fastest oscillation of the band). The ULF band, whose lower edge
%           is 0 Hz, always uses its upper edge.
%       lomb_oversampling (4): the frequency step of 'lomb' is
%           1 / (lomb_oversampling x duration of the record) (Hz).
%       fft_padding (4): zero-padding factor of 'fft', 'welch' and 'burg',
%           which sets the frequency step of info.psd. The powers of 'burg'
%           do not depend on it; its density needs a larger one to show the
%           very narrow peaks of a nearly periodic series.
%       welch_seconds (300), welch_overlap (0.5): longest block (s) of
%           'welch' and overlap of the blocks (fraction of a block, 0 to
%           below 1). The default block is the 5 min segment of the Task
%           Force (1996, doi:10.1161/01.CIR.93.5.1043): "In order to
%           standardize different studies investigating short-term HRV,
%           5 min recordings of a stationary system are preferred"; a
%           shorter block (e.g. 120 s) gives more averages and a coarser
%           frequency resolution, and may be too short for LF.
%       burg_lag_s (4): order of the autoregressive model as a time span
%           (s); the order is round(burg_lag_s x resample) samples.
%       order (16): the same order in samples of the interpolated series; it
%           replaces burg_lag_s when only order is given.
%       Acceleration and deceleration capacities:
%       prsa_scale (2): NN intervals averaged on each side of the anchor.
%       prsa_max_change (0.05): largest relative change (fraction) of an
%           anchor from the NN interval before it; a larger change is not
%           an anchor. The default is the 5 % of Bauer et al. (The Lancet,
%           2006, doi:10.1016/S0140-6736(06)68735-7), which excludes the
%           artefacts and the ectopic beats; 0.2 is used by Vest et al.
%           (2018).
%       min_anchors (20): smallest number of anchors.
%       Entropies:
%       dimension (2): template length m (NN intervals).
%       tolerance (0.15): tolerance r (fraction of SDNN).
%       scales (1:20): scale factors of the multiscale entropy (NN
%           intervals per average).
%       Detrended fluctuation analysis:
%       dfa_min_box (4), dfa_crossover (16): smallest box, and smallest box
%           of alpha2 (NN intervals).
%       dfa_min_boxes (4): the largest box is the longest run of NN
%           intervals divided by this number.
%       dfa_per_octave (8), dfa_min_scales (3): box sizes per octave, and
%           smallest number of sizes of a slope.
%       Heart rate turbulence:
%       hrt_pre (5), hrt_post (15): sinus intervals required before the
%           coupling interval and after the compensatory pause.
%       hrt_onset (2), hrt_slope (5): intervals per side of the onset, and
%           per regression of the slope.
%       hrt_prematurity (0.2), hrt_pause (0.2): smallest shortening of the
%           coupling interval and lengthening of the pause (fractions of the
%           mean of the hrt_pre intervals).
%       hrt_max_change (0.2): largest deviation of the sinus intervals from
%           that mean (fraction).
%       hrt_max_step_ms (200): largest difference of successive sinus
%           intervals (ms).
%       min_pvcs (5): smallest number of accepted PVCs.
%   An empty input ([]) selects the default.
%
% Outputs:
%   metrics: Structure of the measures of the whole record (NaN when a
%       measure cannot be estimated):
%       n_rr, n_nn, n_pairs: numbers of RR intervals, of accepted (NN)
%       intervals and of pairs of adjacent NN intervals; nn_rr: n_nn / n_rr;
%       avnn, median_nn, mode_nn, iqr_nn: mean, median, mode (the smallest
%       one) and interquartile range of the NN intervals (ms);
%       sdnn: their standard deviation (ms); variance_nn: its square (ms^2);
%       skew_nn, kurt_nn: skewness and kurtosis (3 for a Gaussian), no unit;
%       hr_mean, hr_median, hr_min, hr_max, hr_sd: statistics of the beat to
%       beat heart rate 60000 / NN (bpm); hr_from_avnn: 60000 / avnn (bpm);
%       rmssd, sdsd: root mean square and standard deviation of the
%       successive differences (ms);
%       nnx, pnnx: number and percentage (%) of the successive differences
%       larger than each threshold; nn50, pnn50: those of 50 ms;
%       sdann: standard deviation of the segment means (ms); sdnni: mean of
%       the segment standard deviations (ms; the SDNN index);
%       sd1, sd2: dispersion of the Poincare plot across and along the
%       identity line (ms); sd1_sd2, sd2_sd1: their ratios, no unit;
%       ulf, vlf, lf, hf: spectral powers of the bands (ms^2), NaN for a
%       band that the record is too short for (see min_band_cycles);
%       total_power: power from 0 Hz to the upper edge of HF (ms^2), NaN
%       when hf is NaN; it is not the sum of the reported bands (Method, 4);
%       lf_hf: lf / hf, no unit; lf_nu, hf_nu: lf and hf in normalized units
%       (%), 100 x power / (lf + hf); the three are NaN unless both lf and
%       hf are reported;
%       ac, dc: acceleration (negative) and deceleration capacities (ms);
%       apen, sampen: approximate and sample entropies (nats; sampen is Inf
%       when templates match but none of their extensions does); mse: sample
%       entropy at each scale (nats);
%       alpha1, alpha2: detrended fluctuation exponents of the short and
%       long boxes, no unit;
%       to: turbulence onset (%); ts: turbulence slope (ms per NN interval).
%   info: Structure of the intermediate results:
%       rr_ms: RR intervals (ms); valid: true for the accepted (NN) ones;
%       pair_valid: true for the pairs of adjacent NN intervals;
%       run_lengths: lengths of the uninterrupted runs of NN intervals;
%       thresholds_ms: the thresholds of nnx and pnnx (ms);
%       segment_means, segment_sd: mean and standard deviation (ms) of the
%       accepted segments;
%       frequency_hz, psd: frequencies (Hz) and one-sided power spectral
%       density (ms^2/Hz); with 'burg', samples of the density of the model,
%       which can miss the top of a narrow peak: use the powers of metrics,
%       not a sum over these samples; band_resolved: true for the bands (ULF, VLF, LF,
%       HF) that are reported;
%       n_ac, n_dc: numbers of anchors;
%       scales, tolerance_ms: scales and tolerance (ms) of the entropies;
%       dfa_sizes, dfa_fluctuation: box sizes (NN intervals) and fluctuation
%       (ms);
%       n_pvcs, n_hrt: numbers of PVCs, and of those used for to and ts;
%       window_start: start of the windows (s, from the first beat);
%       window_coverage: fraction of each window covered by NN intervals;
%       windows: cell array of the metrics of each window ([] when the
%       coverage is too low);
%       params: the settings used (they can be given back as params).
%       The vectors are rows.
%
% Method:
%   1. The RR intervals are the differences of the beat times. An RR interval
%      is accepted as an NN interval when both of its beats are sinus beats,
%      nn_min < RR < nn_max and interval_mask accepts it. A rejected interval
%      breaks the sequence of accepted NN intervals: it is neither replaced
%      by an interpolated value nor removed so that its neighbors join, and
%      no successive difference, template, box or anchor spans the gap.
%      (Only the 'fft', 'welch' and 'burg' spectra interpolate, between the
%      accepted intervals of an uninterrupted series; see 4.)
%   2. Time domain (Task Force, 1996): sdnn is the standard deviation
%      (n - 1) of all the NN intervals; rmssd, sdsd, nnx and pnnx use the
%      differences of adjacent NN intervals. pnnx is relative to the number
%      of these differences and a difference of exactly x is not counted
%      (Mietus et al., 2002). sdann and sdnni use the consecutive segments of
%      params.segment seconds; an NN interval belongs to the segment that
%      contains its midpoint.
%   3. Poincare plot (Brennan et al., 2001): sd1 and sd2 are the standard
%      deviations of (NN_(i+1) - NN_i) / sqrt(2) and
%      (NN_(i+1) + NN_i) / sqrt(2); so sd1 = sdsd / sqrt(2).
%   4. Spectrum: the NN series, minus its mean, is placed at the midpoints of
%      its intervals. 'lomb' fits a sine and a cosine at each frequency by
%      least squares (Lomb, 1976; Scargle, 1982) and needs no resampling
%      (Moody, 1993); the density is scaled so that a sinusoid of amplitude A
%      has the power A^2 / 2. 'fft', 'welch' (Welch, 1967; Hann window) and
%      'burg' interpolate the series linearly at params.resample, which
%      attenuates the high frequencies (by about 23 % of the power at 0.25 Hz
%      for a heart rate of 75 bpm); they are not computed (NaN) when a
%      rejected interval interrupts the series.
%      The powers are the integrals of the density between the band edges: of
%      the sampled density (trapezoidal rule) for 'lomb', 'fft' and 'welch',
%      and of the autoregressive model itself for 'burg', whose peaks can be
%      much narrower than the frequency step of info.psd. A band is reported when two conditions hold. First, the record lasts at
%      least min_band_cycles periods of the lower edge of the band (10 by
%      default; Task Force, 1996: "The recording should last for at least 10
%      times the wavelength of the lower frequency bound of the investigated
%      component"): 67 s for HF (0.15 Hz), 250 s for LF (0.04 Hz) and 3031 s
%      for VLF (0.0033 Hz). The rule gives no duration for ULF, whose lower
%      edge is 0 Hz: this implementation requires the same number of periods
%      of its upper edge (3031 s), the lowest frequency that bounds it; the
%      Task Force assesses ULF on 24 h recordings only. For 'welch' the
%      duration is that of a block, not of the record. The block is
%      welch_seconds (300 s, the 5 min short-term segment of the Task
%      Force), or the whole record when it is shorter: the default reports
%      lf and hf on records of 5 min and longer, while blocks of 120 s
%      report hf only (lf needs a block of at least 250 s). The blocks
%      start every (1 - welch_overlap) block and the samples after the last
%      complete block are not used; a record shorter than 1.5 blocks (with
%      the default overlap) holds one block, and 'welch' is then a single
%      periodogram with a Hann window. Second, the upper edge of the band is at most half
%      the mean heart rate (in beats per second).
%      total_power is the integral of the density from 0 Hz to the upper
%      edge of HF, i.e. the variance of the NN intervals below 0.4 Hz, which
%      is the total power of a short-term recording in the Task Force report
%      (Table 2: "5 min total power", "approximately <= 0.4 Hz"). It is
%      reported when hf is, and includes the power below the bands that are
%      not reported: it is not the sum of the reported bands. lf_hf, lf_nu
%      and hf_nu need both lf and hf.
%   5. Deceleration and acceleration capacities (Bauer et al., 2006): the
%      anchors are the NN intervals longer (dc) or shorter (ac) than the one
%      before, by at most prsa_max_change (5 %, as in Bauer et al., The
%      Lancet, 2006); with prsa_scale = 2 the capacity is the average over
%      the anchors of (X(0) + X(1) - X(-1) - X(-2)) / 4, X(0) being the
%      anchor.
%   6. Entropies: apen (Pincus, 1991) and sampen (Richman and Moorman, 2000)
%      of templates of m intervals with the tolerance r x sdnn; two templates
%      match when all their intervals differ by at most the tolerance. sampen
%      leaves out the self-matches. mse (Costa et al., 2002) is the sampen of
%      the averages of consecutive non-overlapping groups of intervals, with
%      the tolerance of the original series.
%   7. Detrended fluctuation analysis (Peng et al., 1995): each run is
%      integrated and split into boxes, from both of its ends, a line is
%      removed from each box, and alpha1 and alpha2 are the slopes of the log
%      of the residual fluctuation against the log of the box size, below and
%      from dfa_crossover.
%   8. Heart rate turbulence (Schmidt et al., 1999; Bauer et al., 2008): for
%      each accepted PVC, the onset is the relative change from the last two
%      intervals before the coupling interval to the first two after the
%      compensatory pause; to is their average. ts is the largest slope of
%      the regression lines over five consecutive intervals of the average
%      of the hrt_post intervals after the pause.
%
% Notes:
%   Times in seconds lose resolution as their origin grows: a
%   double-precision time near 86400 s (one day) is a multiple of 1.5e-11 s,
%   and one near 1.7e9 s (a Unix time) of 2.4e-7 s. The RR intervals then
%   carry this rounding error, and a constant RR series is no longer exactly
%   constant. The measures that depend on the sign of a change or on the
%   ratio to the variability (ac, dc, the entropies, alpha1 and alpha2) turn
%   it into ordinary-looking values. Give time_step, or sample indexes with
%   params.time_unit = 'samples' and params.fs, or times computed from sample
%   indexes that start near zero.
%   A missed beat gives an RR interval of about twice the usual one, which
%   may still be below nn_max; give is_sinus or interval_mask to exclude it.
%   rmssd, pnnx, sd1, hf and alpha1 are the most sensitive to such errors.
%   sdnn, the powers and the entropies depend on the duration of the record:
%   compare records of the same duration. sdann, ulf and the turbulence were
%   defined on 24 h records.
%   The conventions that differ between publications are settings: the
%   ULF/VLF edge (0.003 Hz in the Task Force report, 0.0033 Hz here, as in
%   Vest et al., 2018), the largest change of an anchor (0.05 here, as in
%   Bauer et al., 2006; 0.2 in Vest et al., 2018), the tolerance (0.1 to
%   0.25) and the limits of the boxes.
%   The Task Force report states its rule of 10 periods together with
%   "recording of approximately 1 min is needed to assess the HF components
%   of HRV while approximately 2 min are needed to address the LF
%   component"; the rule itself gives 250 s for the LF band of 0.04 Hz, and
%   the rule is what is applied here. A band is reported from a shorter
%   record with a smaller min_band_cycles, or with band_cycles_edge =
%   'upper' and min_band_cycles = 1 (one period of the upper edge).
%   For the 12 rhythm features of a record in one vector (with its own
%   percentile-based outlier rejection) see ecg_hrv_features, which gives
%   RMSSD, SDNN, the heart rate and the fragmentation indexes.
%   See also hrf, ecg_hrv_features, heart_rate_variability.
%
% Example:
%   % NN intervals of 1, 0.8 and 1 s: the differences are -200 and +200 ms,
%   % so metrics.rmssd = 200 (ms) and metrics.pnn50 = 100 (%)
%   metrics = hrv([0 1 1.8 2.8], [], [], [], 0.001);
%   % The same from the R-peak sample indexes of an ECG sampled at 250 Hz
%   metrics = hrv([1 251 451 701], struct('time_unit', 'samples', 'fs', 250));
%   % HRV of the R-peaks of an ECG in windows of 5 minutes, every minute
%   [~, ~, r_peaks] = peak_det_likelihood_long_recs(ecg, fs, 10, 1);
%   params = struct('time_unit', 'samples', 'fs', fs, 'window', 300, 'increment', 60);
%   [metrics, info] = hrv(r_peaks, params);
%
% References:
%   Task Force of the European Society of Cardiology and the North American
%   Society of Pacing and Electrophysiology, "Heart rate variability:
%   standards of measurement, physiological interpretation and clinical
%   use," Circulation 93(5):1043-1065, 1996. doi:10.1161/01.CIR.93.5.1043.
%   F. Shaffer and J. P. Ginsberg, "An overview of heart rate variability
%   metrics and norms," Frontiers in Public Health 5:258, 2017.
%   doi:10.3389/fpubh.2017.00258.
%   A. N. Vest et al., "An open source benchmarked toolbox for cardiovascular
%   waveform and interval analysis," Physiological Measurement 39(10):105004,
%   2018. doi:10.1088/1361-6579/aae021.
%   J. E. Mietus et al., "The pNNx files: re-examining a widely used heart
%   rate variability measure," Heart 88(4):378-380, 2002.
%   doi:10.1136/heart.88.4.378.
%   M. Brennan, M. Palaniswami and P. Kamen, "Do existing measures of
%   Poincare plot geometry reflect nonlinear features of heart rate
%   variability?," IEEE Trans. Biomed. Eng. 48(11):1342-1347, 2001.
%   doi:10.1109/10.959330.
%   N. R. Lomb, "Least-squares frequency analysis of unequally spaced data,"
%   Astrophysics and Space Science 39(2):447-462, 1976.
%   doi:10.1007/BF00648343.
%   J. D. Scargle, "Studies in astronomical time series analysis. II.
%   Statistical aspects of spectral analysis of unevenly spaced data," The
%   Astrophysical Journal 263:835-853, 1982. doi:10.1086/160554.
%   G. B. Moody, "Spectral analysis of heart rate without resampling,"
%   Computers in Cardiology 1993, 715-718. doi:10.1109/CIC.1993.378302.
%   P. D. Welch, "The use of fast Fourier transform for the estimation of
%   power spectra," IEEE Trans. Audio Electroacoust. 15(2):70-73, 1967.
%   doi:10.1109/TAU.1967.1161901.
%   J. P. Burg, "Maximum entropy spectral analysis," Ph.D. dissertation
%   (1975), Stanford University.
%   A. Bauer et al., "Phase-rectified signal averaging detects
%   quasi-periodicities in non-stationary data," Physica A 364:423-434, 2006.
%   doi:10.1016/j.physa.2005.08.080.
%   A. Bauer et al., "Deceleration capacity of heart rate as a predictor of
%   mortality after myocardial infarction: cohort study," The Lancet
%   367(9523):1674-1681, 2006. doi:10.1016/S0140-6736(06)68735-7.
%   S. M. Pincus, "Approximate entropy as a measure of system complexity,"
%   PNAS 88(6):2297-2301, 1991. doi:10.1073/pnas.88.6.2297.
%   J. S. Richman and J. R. Moorman, "Physiological time-series analysis
%   using approximate entropy and sample entropy," Am. J. Physiol. Heart
%   Circ. Physiol. 278(6):H2039-H2049, 2000.
%   doi:10.1152/ajpheart.2000.278.6.H2039.
%   M. Costa, A. L. Goldberger and C.-K. Peng, "Multiscale entropy analysis
%   of complex physiologic time series," Physical Review Letters 89:068102,
%   2002. doi:10.1103/PhysRevLett.89.068102.
%   C.-K. Peng et al., "Quantification of scaling exponents and crossover
%   phenomena in nonstationary heartbeat time series," Chaos 5(1):82-87,
%   1995. doi:10.1063/1.166141.
%   G. Schmidt et al., "Heart-rate turbulence after ventricular premature
%   beats as a predictor of mortality after acute myocardial infarction," The
%   Lancet 353(9162):1390-1396, 1999. doi:10.1016/S0140-6736(98)08428-1.
%   A. Bauer et al., "Heart rate turbulence: standards of measurement,
%   physiological interpretation, and clinical use," J. Am. Coll. Cardiol.
%   52(17):1353-1365, 2008. doi:10.1016/j.jacc.2008.07.041.
%
% Revision History:
%   2026 (v5.1.0): First version.
%   2026 (v5.1.1): The band powers of 'burg' are integrals of the
%       autoregressive model itself; those of a peak narrower than the
%       frequency step were wrong. Help: times with a large origin.
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 2, is_sinus = []; end
if nargin < 3, nn_min = []; end
if nargin < 4, nn_max = []; end
if nargin < 5, time_step = []; end
if nargin < 6, is_pvc = []; end
if nargin < 7 || isempty(params), params = struct(); end
if isstruct(is_sinus)
    if ~isempty(fieldnames(params)), error('hrv:params','Duplicate params.'); end
    params = is_sinus;
    is_sinus = [];
end
o = settings(params,nn_min,nn_max);
nn_min = o.nn_min;
nn_max = o.nn_max;
c = constants();
t = vector(beat_times);
if numel(t) < 2 || any(diff(t) <= 0) || ~scalar(nn_min) || ~scalar(nn_max) || nn_min < 0 || nn_min >= nn_max
    error('hrv:input', 'Expected increasing times and ordered nonnegative bounds.');
end
pvc = flags(is_pvc, numel(t), 'is_pvc', 'beat');
if isempty(is_sinus)
    sinus = ~pvc;
else
    sinus = flags(is_sinus, numel(t), 'is_sinus', 'beat');
end
if any(pvc & sinus), error('hrv:flags', 'A PVC cannot be sinus.'); end
if ~isempty(time_step)
    if ~scalar(time_step) || time_step <= 0, error('hrv:step','Invalid time step.'); end
    reciprocal_tol = 1e-12;
    if ~isempty(o.fs) && abs(time_step*o.fs-1) > reciprocal_tol
        error('hrv:step','time_step and fs must be reciprocal.');
    end
    o.fs = 1/time_step;
end
if strcmp(o.time_unit,'samples') && isempty(o.fs)
    error('hrv:fs','Sample indices require fs in Hz or time_step in seconds.');
end
if ~isempty(o.fs)
    time_step = 1/o.fs;
    % Difference integer indices first. Only durations enter the analysis.
    if strcmp(o.time_unit,'samples')
        if any(t ~= floor(t)), error('hrv:indices','Sample indices must be integers.'); end
        ticks = t;
    else
        ticks = round(t / time_step);
    end
    if any(diff(ticks) <= 0), error('hrv:grid','Beats coincide on the sampling grid.'); end
    t = (ticks - ticks(1)) * time_step;
    rr = diff(ticks) * time_step;
else
    rr = diff(t);
    t = t - t(1);
end

% RR in ms, rounded to 1 ps to suppress round-off at the NN bounds.
x = round(rr * (c.ticks_per_ms*c.ms_per_s)) / c.ticks_per_ms;
g = sinus(1:end-1) & sinus(2:end) & x > nn_min*c.ms_per_s & x < nn_max*c.ms_per_s;

eligible = pvc;
if ~isempty(o.interval_mask)
    accepted = flags(o.interval_mask, numel(x), 'interval_mask', 'RR interval');
    g = g & accepted;
    % For HRT, the coupling interval and compensatory pause must both pass the
    % quality mask.
    eligible = pvc & [true accepted] & [accepted true];
end
[metrics, info] = measure(t, x, g, eligible, o);
info.n_pvcs = sum(pvc);
info.rr_ms = x;
info.valid = g;
info.pair_valid = g(1:end-1) & g(2:end);
info.params = o;
info.window_start = [];
info.window_coverage = [];
info.windows = {};

% Sliding windows include only complete NN intervals. Coverage is their cumulative
% duration divided by the window length.
if o.window > 0
    w = o.window;
    starts = (0:floor((t(end)-w+c.edge_s)/o.increment))*o.increment;
    info.window_start = starts;
    info.windows = cell(1,numel(starts));
    info.window_coverage = zeros(size(starts));
    i = 1;
    k = 0;
    for j = 1:numel(starts)
        while i <= numel(t) && t(i) < starts(j)-c.edge_s, i = i+1; end
        while k < numel(t) && t(k+1) < starts(j)+w+c.edge_s, k = k+1; end
        idx = i:k-1;
        cov = sum(x(idx(g(idx)))) / (c.ms_per_s*w);
        info.window_coverage(j) = cov;
        if k > i && cov+c.coverage_tol >= o.coverage
            info.windows{j} = measure(t(i:k)-t(i), x(idx), g(idx), eligible(i:k), o);
        end
    end
end
end

function a = vector(a)
if ~(isnumeric(a) || islogical(a)) || ~isreal(a) || ~isvector(a) || any(~isfinite(a(:)))
    error('hrv:vector','Expected a finite real vector.');
end
a = double(a(:).');
end

function ok = scalar(a)
ok = isnumeric(a) && isscalar(a) && isreal(a) && isfinite(a);
end

function a = flags(a, n, name, per)
% Binary flags of the input name, one per beat or per RR interval (per); all false when empty.
if isempty(a), a = false(1,n); return; end
a = vector(a);
if numel(a) ~= n || any(a ~= 0 & a ~= 1)
    unit = per;
    if ~strcmp(per, 'beat'), unit = 'RR interval (number of beats minus one)'; end
    detail = '';
    if numel(a) == n, detail = ' that are not all 0 or 1'; end
    error('hrv:mask', '%s: expected one binary flag per %s: %d values of 0 or 1; got %d values%s', ...
        name, unit, n, numel(a), detail);
end
a = logical(a);
end

function c = constants()
% Fixed definitions and numerical tolerances.
c.ms_per_s = 1000;
c.ms_per_min = 60*c.ms_per_s;
c.ticks_per_ms = 1e9;
c.tie_ms = 1/c.ticks_per_ms;
c.edge_s = 1e-10;
c.coverage_tol = 1e-12;
c.nn50_ms = 50;
c.bands = {'ulf','vlf','lf','hf'};
end

function o = settings(s,nn_min,nn_max)
c = constants();
o = struct('thresholds',[20 c.nn50_ms],'segment',300,'coverage',0.8,'method','lomb',...
    'interval_mask',[],'bands',[0 0.0033 0.04 0.15 0.4],'resample',4,'order',16,'scales',1:20,...
    'dimension',2,'tolerance',0.15,'min_anchors',20,'min_pvcs',5,'window',0,'increment',30);
% NN selection and segment statistics
o.time_unit = 's';
o.fs = [];
o.nn_min = 0.3;
o.nn_max = 1.8;
o.min_segment_nn = 2;
o.min_segments = 2;
% Spectrum
o.burg_lag_s = 4;
o.min_block_s = 1;
o.min_spectral_nn = 4;
o.lomb_oversampling = 4;
o.fft_padding = 4;
o.welch_seconds = 300;
o.welch_overlap = 0.5;
o.min_band_cycles = 10;
o.band_cycles_edge = 'lower';
% PRSA and DFA
o.prsa_scale = 2;
o.prsa_max_change = 0.05;
o.dfa_min_box = 4;
o.dfa_crossover = 16;
o.dfa_min_boxes = 4;
o.dfa_per_octave = 8;
o.dfa_min_scales = 3;
% HRT lengths in NN intervals, relative limits as fractions
o.hrt_pre = 5;
o.hrt_post = 15;
o.hrt_onset = 2;
o.hrt_slope = 5;
o.hrt_prematurity = 0.2;
o.hrt_pause = 0.2;
o.hrt_max_change = 0.2;
o.hrt_max_step_ms = 200;
if ~isstruct(s) || ~isscalar(s), error('hrv:options','Expected a scalar struct.'); end
if ~isempty(nn_min)
    if isfield(s,'nn_min') && ~isequal(s.nn_min,nn_min), error('hrv:params','Conflicting nn_min.'); end
    s.nn_min = nn_min;
end
if ~isempty(nn_max)
    if isfield(s,'nn_max') && ~isequal(s.nn_max,nn_max), error('hrv:params','Conflicting nn_max.'); end
    s.nn_max = nn_max;
end
allow_zero = {'window','coverage','nn_min','welch_overlap','hrt_prematurity',...
    'hrt_pause','hrt_max_change','hrt_max_step_ms'};
for key = fieldnames(s).'
    k = key{1};
    if ~isfield(o,k), error('hrv:options','Unknown option %s.',k); end
    a = s.(k);
    if strcmp(k,'time_unit')
        if ~any(strcmp(a,{'s','samples'})), error('hrv:units','Use s or samples.'); end
        a = char(a);
    elseif strcmp(k,'band_cycles_edge')
        if ~any(strcmp(a,{'lower','upper'})), error('hrv:edge','Use lower or upper.'); end
        a = char(a);
    elseif strcmp(k,'fs') && isempty(a)
        a = [];
    elseif strcmp(k,'interval_mask')
        if ~isempty(a), a = vector(a); end
    elseif strcmp(k,'method')
        if ~any(strcmp(a,{'lomb','fft','welch','burg','none'})), error('hrv:method','Invalid method.'); end
        a = char(a);
    elseif any(strcmp(k,{'thresholds','bands','scales'}))
        a = vector(a);
        if isempty(a) || any(a < 0) || any(diff(a) <= 0), error('hrv:options','Invalid %s.',k); end
    elseif ~scalar(a) || a < 0 || (a == 0 && ~any(strcmp(k,allow_zero)))
        error('hrv:options','Invalid %s.',k);
    else
        a = double(a);
    end
    o.(k) = a;
end
% The Burg lag belongs to the resampled tachogram, independently of the ECG grid.
if isfield(s,'order') && ~isfield(s,'burg_lag_s')
    o.burg_lag_s = o.order/o.resample;
end
order = max(1,round(o.burg_lag_s*o.resample));
if isfield(s,'order') && o.order ~= order
    error('hrv:params','Conflicting order and burg_lag_s.');
end
o.order = order;
v = [o.dimension o.order o.min_anchors o.min_pvcs o.scales o.min_segment_nn ...
    o.min_segments o.min_spectral_nn o.fft_padding o.prsa_scale o.dfa_min_box ...
    o.dfa_crossover o.dfa_min_boxes o.dfa_per_octave o.dfa_min_scales ...
    o.hrt_pre o.hrt_post o.hrt_onset o.hrt_slope];
if o.nn_min >= o.nn_max || min(o.min_segment_nn,o.min_segments) < 2
    error('hrv:params','Invalid NN limits or segment counts.');
end
if o.min_spectral_nn < 2 || o.welch_overlap >= 1 || o.lomb_oversampling < 1
    error('hrv:params','Invalid spectral parameters.');
end
if o.dfa_min_box < 3 || o.dfa_min_scales < 2 || o.dfa_crossover <= o.dfa_min_box
    error('hrv:params','Invalid DFA box sizes or fit length.');
end
if o.hrt_onset > min(o.hrt_pre,o.hrt_post) || o.hrt_slope < 2 || ...
        o.hrt_slope > o.hrt_post || o.hrt_prematurity >= 1
    error('hrv:params','Invalid HRT baseline, response or slope window.');
end
if any(v < 1 | v ~= floor(v)) || numel(o.bands) ~= numel(c.bands)+1 || o.bands(1) ~= 0 || ...
        o.bands(end) >= o.resample/2 || o.coverage > 1
    error('hrv:options','Invalid options.');
end
end

function s = deviation(v)
s = NaN;
if numel(v) > 1
    if all(v == v(1)), s = 0; else, s = std(v); end
end
end

function r = ratio(a,b)
r = NaN;
if b > 0, r = a/b; end
end

function [m,d] = measure(t,x,g,pvc,o)
c = constants();
% Pool NN intervals for distribution statistics. Form pairs and runs on the
% original RR grid so a rejected interval breaks the sequence.
y = x(g);
pair = find(g(1:end-1) & g(2:end));
a = x(pair);
b = x(pair+1);
delta = b-a;
edges = diff([false g false]);
first = find(edges == 1);
last = find(edges == -1)-1;
runs = arrayfun(@(i,j) x(i:j),first,last,'UniformOutput',false);
for key = {'avnn','median_nn','mode_nn','variance_nn','skew_nn','kurt_nn','iqr_nn','sdnn',...
        'hr_mean','hr_median','hr_min','hr_max','hr_sd','hr_from_avnn','rmssd','sdsd',...
        'sd1','sd2','sd1_sd2','sd2_sd1','sdann','sdnni'}
    m.(key{1}) = NaN;
end
m.n_rr = numel(x);
m.n_nn = numel(y);
m.nn_rr = m.n_nn/m.n_rr;
m.n_pairs = numel(a);
d.run_lengths = last-first+1;
d.thresholds_ms = o.thresholds;
if ~isempty(y)
    m.avnn = mean(y);
    m.median_nn = median(y);
    m.mode_nn = mode(y);
    m.sdnn = deviation(y);
    m.variance_nn = m.sdnn^2;
    % Use the same fractional ranks as NumPy for the quartiles.
    v = sort(y);
    q = 1+(numel(y)-1)*[0.25 0.75];
    m.iqr_nn = diff(v(floor(q))+(q-floor(q)).*(v(ceil(q))-v(floor(q))));
    if v(end) > v(1)
        z = y-m.avnn;
        z = z/sqrt(mean(z.^2));
        m.skew_nn = mean(z.^3);
        m.kurt_nn = mean(z.^4);
    end
    % hr_mean weights each beat equally. hr_from_avnn weights each rate by its
    % interval duration.
    r = c.ms_per_min./y;
    m.hr_mean = mean(r);
    m.hr_median = median(r);
    m.hr_min = min(r);
    m.hr_max = max(r);
    m.hr_sd = deviation(r);
    m.hr_from_avnn = c.ms_per_min/m.avnn;
end

% Poincare SD1 and SD2 are the sample SDs perpendicular and parallel to the line
% of identity.
if ~isempty(a)
    m.rmssd = sqrt(mean(delta.^2));
    m.sdsd = deviation(delta);
    m.sd1 = m.sdsd/sqrt(2);
    m.sd2 = deviation(a+b)/sqrt(2);
    m.sd1_sd2 = ratio(m.sd1,m.sd2);
    m.sd2_sd1 = ratio(m.sd2,m.sd1);
end
% Strict pNNx threshold with a 1 ps tolerance for ties on the sampling grid.
m.nnx = arrayfun(@(h) sum(abs(delta) > h+c.tie_ms),o.thresholds);
m.pnnx = 100*m.nnx/numel(a);
m.nn50 = sum(abs(delta) > c.nn50_ms+c.tie_ms);
m.pnn50 = ratio(100*m.nn50,numel(a));

% SDANN and SDNNI use disjoint segments. Assign each NN by its midpoint and
% apportion its duration by overlap for the coverage test.
w = o.segment;
mid = (t(1:end-1)+t(2:end))/2;
d.segment_means = [];
d.segment_sd = [];
i = 1;
k = 0;
for j = 1:floor((t(end)+c.edge_s)/w)
    l = (j-1)*w;
    h = j*w;
    while i <= numel(x) && t(i+1) <= l, i = i+1; end
    while k < numel(x) && t(k+1) < h, k = k+1; end
    idx = i:k;
    idx = idx(g(idx));
    v = x(idx(mid(idx) >= l & mid(idx) < h));
    cov = sum(min(t(idx+1),h)-max(t(idx),l));
    if numel(v) >= o.min_segment_nn && cov+c.edge_s >= w*o.coverage
        d.segment_means(end+1) = mean(v);
        d.segment_sd(end+1) = deviation(v);
    end
end
if numel(d.segment_means) >= o.min_segments
    m.sdann = deviation(d.segment_means);
    m.sdnni = mean(d.segment_sd);
end
[m,d] = spectrum(m,d,mid,x,g,o);
[m,d] = dynamics(m,d,runs,o);
[m,d] = turbulence(m,d,x,g,pvc,o);
end

function out = fourier(t,y,k)
% Nonuniform Fourier sums, t in cycles. Taylor interpolation for long records.
out = zeros(1,k);
direct_limit = 2e6;
block_size = 128;
grid_factor = 16;
taylor_degree = 10;
if numel(t)*k < direct_limit
    for i = 1:block_size:k
        j = i:min(i+block_size-1,k);
        out(j) = (exp(-2i*pi*(j.'*t))*y.').';
    end
else
    % Expand the residual phase about the nearest FFT grid point. The 16-fold
    % oversampling bounds the phase correction by pi/16 rad.
    n = 2^nextpow2(grid_factor*k);
    idx = round(n*t);
    residual = n*t-idx;
    factor = -2i*pi*(1:k)/n;
    for q = taylor_degree:-1:0
        bins = accumarray(mod(idx(:),n)+1,y(:).*residual(:).^q,[n 1]);
        z = fft(bins);
        out = z(2:k+1).' + factor.*out/(q+1);
    end
end
end

function power = ar_band_power(a,variance,fs,edges)
% Power of an autoregressive model between consecutive frequencies edges (Hz,
% from 0 to below fs/2), for a series of the given variance sampled at fs (Hz).
% 16 Gauss-Legendre nodes per panel: each panel is a factor 4 or more inside
% the region where the density is analytic, so the relative error is about
% 4^(-2*16), below eps. Nodes and weights from the Jacobi matrix.
nodes = 16;
j = 1:nodes-1;
beta = j./sqrt(4*j.^2-1);
[V,D] = eig(diag(beta,1)+diag(beta,-1));
x = diag(D).';
w = 2*V(1,:).'.^2;
poles = roots(a);
poles = poles(poles ~= 0);
center = angle(poles)*fs/(2*pi);
% Distance of a pole to the unit circle; its resolution is eps
gap = max(abs(1-abs(poles)),eps);
% The density varies around the frequency of a pole on the scale of the distance
% of the pole to the unit circle, in Hz. The panels start with that width at the
% pole and double away from it. center + fs: the periodic images of the poles of
% negative frequency.
ends = [edges fs/2];
parts = cell(1,numel(poles));
for i = 1:numel(poles)
    width = gap(i)*fs/(2*pi);
    steps = width*2.^(0:max(0,ceil(log2(fs/width))));
    around = [-steps 0 steps];
    parts{i} = [center(i)+around, center(i)+fs+around];
end
grid = [parts{:}];
grid = unique([ends grid(grid > 0 & grid < fs/2)]);
half = diff(grid).'/2;
f = grid(1:end-1).'+half+half*x;
% |A(f)|^2 as the product of the squared distances to the poles, free of
% cancellation
den = ones(size(f));
for i = 1:numel(poles)
    den = den.*(gap(i)^2+4*(1-gap(i))*sin(pi*(f-center(i))/fs).^2);
end
area = half.*((1./den)*w);
% The power of a Burg model over 0 to fs/2 is the variance of the series: the
% share of each band gives its power, without the prediction error variance (at
% round-off level for a periodic series).
power = zeros(1,numel(edges)-1);
for i = 1:numel(power)
    power(i) = sum(area(grid(1:end-1) >= edges(i) & grid(1:end-1) < edges(i+1)));
end
power = variance*power/sum(area);
end

function [m,d] = spectrum(m,d,mid,x,g,o)
units = constants();
names = units.bands;
for key = [names {'total_power','lf_hf','lf_nu','hf_nu'}], m.(key{1}) = NaN; end
d.frequency_hz = [];
d.psd = [];
d.band_resolved = false(1,numel(names));
y = x(g);
t = mid(g);
n = numel(y);
if strcmp(o.method,'none') || n < o.min_spectral_nn, return; end
t = t-t(1);
edges = o.bands;
fs = o.resample;
% Recover the observation span from the midpoint times and the two outer half
% intervals.
duration = t(end)+(y(1)+y(end))/(2*units.ms_per_s);
span = duration;
power = [];
if strcmp(o.method,'lomb')
    df = 1/(o.lomb_oversampling*span);
    k = ceil(edges(end)/df);
    f = df*(1:k);
    center = mean(y);
    if all(y == y(1)), center = y(1); end
    % Lomb fit at f. The data projection at f and the sampling pattern at 2f
    % determine the sine and cosine normal equations.
    z = fourier(t*df,y-center,k);
    c = fourier(2*t*df,ones(size(y)),k);
    determinant = n^2-abs(c).^2;
    % Rank-one projection at a singular frequency, e.g. the Nyquist bin.
    rank_tol = 1e-12;
    regular = determinant > rank_tol*n^2;
    ps = span*abs(z).^2/n^2;
    numerator = n*abs(z).^2-real(conj(c).*z.^2);
    % Scale the squared projection by T/N to obtain a one-sided PSD (ms^2/Hz).
    ps(regular) = (2*span/n)*numerator(regular)./determinant(regular);
else
    % Uniform resampling requires a single uninterrupted NN run.
    if ~all(g(find(g,1):find(g,1,'last'))), return; end
    v = interp1(t,y,(0:floor(t(end)*fs))/fs,'linear','extrap');
    if all(v == v(1)), v(:) = 0; else, v = v-mean(v); end
    len = numel(v);
    if strcmp(o.method,'welch'), len = min(len,floor(o.welch_seconds*fs)); end
    min_block_samples = max(2,ceil(o.min_block_s*fs));
    if len < min_block_samples, return; end
    span = len/fs;
    nfft = 2^nextpow2(o.fft_padding*len);
    df = fs/nfft;
    k = ceil(edges(end)/df);
    f = df*(1:k);
    if strcmp(o.method,'burg')
        if o.order >= len-1, return; end
        % Burg recursion. Each reflection coefficient updates the AR polynomial
        % and the prediction error variance.
        a = 1;
        e = mean(v.^2);
        fw = v(2:end);
        bw = v(1:end-1);
        for j = 1:o.order
            energy = sum(fw.^2+bw.^2);
            if energy == 0, break; end
            r = -2*sum(fw.*bw)/energy;
            if abs(r) >= 1, return; end
            a = [a 0]+r*[0 fliplr(a)];
            e = e*(1-r^2);
            next = fw+r*bw;
            bw = bw+r*fw;
            fw = next(2:end);
            bw = bw(1:end-1);
        end
        z = fft(a,nfft);
        ps = (2*e/fs)./abs(z(2:k+1)).^2;
        power = ar_band_power(a,mean(v.^2),fs,edges);
        total = sum(power);
    else
        win = ones(1,len);
        if strcmp(o.method,'welch'), win = 0.5-0.5*cos(2*pi*(0:len-1)/(len-1)); end
        starts = 1:max(1,floor(len*(1-o.welch_overlap))):numel(v)-len+1;
        ps = zeros(1,k);
        for i = starts
            block = v(i:i+len-1);
            z = fft(win.*(block-mean(block)),nfft);
            ps = ps+abs(z(2:k+1)).^2;
        end
        % One-sided density, normalized by the taper energy and number of blocks.
        ps = ps*2/(numel(starts)*fs*sum(win.^2));
    end
end

% Insert the band edges before integration so each trapezoid belongs to one band.
grid = unique([edges f(f < edges(end))]);
p = interp1([0 f],[0 max(ps,0)],grid,'linear','extrap');
if isempty(power)
    area = diff(grid).*(p(1:end-1)+p(2:end))/2;
    total = sum(area);
    power = zeros(1,numel(names));
    for j = 1:numel(names)
        power(j) = sum(area(grid(1:end-1) >= edges(j) & grid(1:end-1) < edges(j+1)));
    end
end
% Require min_band_cycles periods of the lower band edge within the analysis
% block (Task Force, 1996), or of the upper edge when that is selected or the
% lower edge is 0 Hz. Limit the upper edge to half the mean NN sampling rate.
cycle_tol = 1e-12;
freq_tol_hz = 1e-12;
bound = edges(1:end-1);
if strcmp(o.band_cycles_edge,'upper'), bound = edges(2:end); end
bound(bound == 0) = edges(find(bound == 0)+1);
ok = bound*span >= o.min_band_cycles-cycle_tol & ...
    edges(2:end) <= n/(2*duration)+freq_tol_hz;
d.frequency_hz = grid;
d.psd = p;
d.band_resolved = ok;
for j = 1:numel(names)
    if ok(j), m.(names{j}) = power(j); end
end
if ok(end), m.total_power = total; end
m.lf_hf = ratio(m.lf,m.hf);
m.lf_nu = ratio(100*m.lf,m.lf+m.hf);
m.hf_nu = ratio(100*m.hf,m.lf+m.hf);
end

function v = templates(runs,n)
% Build templates within runs, then pool them for matching across runs.
parts = cell(1,numel(runs));
for j = 1:numel(runs)
    r = runs{j};
    idx = (1:numel(r)-n+1).' + (0:n-1);
    parts{j} = reshape(r(idx),size(idx));
end
v = vertcat(parts{:});
end

function counts = matches(a,tol)
% Compress identical templates and sweep the first coordinate in sorted order.
[u,~,map] = unique(a,'rows');
weights = accumarray(map,1);
c = zeros(size(weights));
left = 1;
right = 0;
for i = 1:size(u,1)
    while u(i,1)-u(left,1) > tol, left = left+1; end
    while right < size(u,1) && u(right+1,1)-u(i,1) <= tol, right = right+1; end
    idx = left:right;
    for j = 2:size(u,2)
        idx = idx(abs(u(idx,j)-u(i,j)) <= tol);
    end
    c(i) = sum(weights(idx));
end
counts = c(map);
end

function [samp,ap] = entropy_values(runs,dim,tol)
samp = NaN;
ap = NaN;
if ~any(cellfun(@numel,runs) > dim), return; end
% SampEn compares the same starting points at both dimensions. Exclude each
% template from its own match count.
v = templates(runs,dim+1);
full = matches(v,tol);
num = sum(full-1);
den = sum(matches(v(:,1:dim),tol)-1);
if den > 0, samp = log(den/num); end
if nargout > 1 && numel(full) >= 2
    % ApEn includes self-matches and all available starts at each dimension.
    short = matches(templates(runs,dim),tol);
    ap = mean(log(short/numel(short)))-mean(log(full/numel(full)));
end
end

function [m,d] = dynamics(m,d,runs,o)
% The anchor separates two adjacent blocks of s NN intervals.
c = constants();
s = o.prsa_scale;
for sign = [-1 1]
    if sign < 0, name = 'ac'; else, name = 'dc'; end
    values = [];
    for j = 1:numel(runs)
        r = runs{j};
        if numel(r) < 2*s, continue; end
        anchor = s+1:numel(r)-s+1;
        prev = r(anchor-1);
        change = r(anchor)-prev;
        keep = sign*change > 0 & abs(change) <= o.prsa_max_change*prev+c.tie_ms;
        sums = conv(r,ones(1,s),'valid');
        v = (sums(s+1:end)-sums(1:end-s))/(2*s);
        values = [values v(keep)];
    end
    d.(['n_' name]) = numel(values);
    m.(name) = NaN;
    if numel(values) >= o.min_anchors, m.(name) = mean(values); end
end

% MSE uses the original SDNN at every scale. Restart block averaging at each gap.
tol = o.tolerance*m.sdnn;
d.tolerance_ms = tol;
d.scales = o.scales;
[m.sampen,m.apen] = entropy_values(runs,o.dimension,tol);
m.mse = NaN(size(o.scales));
for i = 1:numel(o.scales)
    scale = o.scales(i);
    if scale == 1, m.mse(i) = m.sampen; continue; end
    coarse = {};
    for j = 1:numel(runs)
        r = runs{j};
        n = floor(numel(r)/scale);
        if n > o.dimension
            coarse{end+1} = mean(reshape(r(1:n*scale),scale,n),1);
        end
    end
    m.mse(i) = entropy_values(coarse,o.dimension,tol);
end

% DFA1. Integrate each run separately. Place complete boxes from both ends so the
% remainder at either end contributes to the fluctuation estimate.
limit = floor(max([0 d.run_lengths])/o.dfa_min_boxes);
density = o.dfa_per_octave;
grid_tol = 1e-10;
octaves = log2(max(limit,1)/o.dfa_min_box);
steps = 0:floor(density*octaves+grid_tol);
sizes = unique(round(o.dfa_min_box*2.^(steps/density)));
sizes = sizes(sizes <= limit);
profile = cellfun(@(r) cumsum(r-mean(r)),runs,'UniformOutput',false);
fluct = zeros(size(sizes));
for i = 1:numel(sizes)
    n = sizes(i);
    u = (0:n-1).'-(n-1)/2;
    ss = 0;
    count = 0;
    for j = 1:numel(profile)
        r = profile{j};
        k = floor(numel(r)/n)*n;
        if k == 0, continue; end
        for start = [1 numel(r)-k+1]
            z = reshape(r(start:start+k-1),n,[]);
            % Centering the time axis makes the constant and linear terms
            % orthogonal.
            residual = z-mean(z,1)-u*((u.'*z)/(u.'*u));
            ss = ss+sum(residual(:).^2);
            count = count+k;
        end
    end
    fluct(i) = sqrt(ss/count);
end
d.dfa_sizes = sizes;
d.dfa_fluctuation = fluct;
m.alpha1 = exponent(sizes,fluct,sizes < o.dfa_crossover,o.dfa_min_scales);
m.alpha2 = exponent(sizes,fluct,sizes >= o.dfa_crossover,o.dfa_min_scales);
end

function a = exponent(sizes,f,mask,min_scales)
a = NaN;
% Omit numerical zeros before fitting the log-log slope.
fluct_floor_ms = 1e-9;
use = mask & f > fluct_floor_ms;
if sum(use) >= min_scales
    p = polyfit(log(sizes(use)),log(f(use)),1);
    a = p(1);
end
end

function [m,d] = turbulence(m,d,x,g,pvc,o)
c = constants();
onset = o.hrt_onset;
width = o.hrt_slope;
onsets = [];
post = zeros(0,o.hrt_post);
for i = find(pvc)
    % RR(i-1) ends at the PVC and RR(i) spans the compensatory pause.
    coupling = i-1;
    pause_idx = i;
    first = coupling-o.hrt_pre;
    last = pause_idx+o.hrt_post;
    if first < 1 || last > numel(x), continue; end
    before = first:coupling-1;
    response = pause_idx+1:last;
    if ~all(g(before)) || ~all(g(response)), continue; end
    pre = x(before);
    after = x(response);
    base = mean(pre);
    if x(coupling) > (1-o.hrt_prematurity)*base+c.tie_ms || ...
            x(pause_idx) < (1+o.hrt_pause)*base-c.tie_ms
        continue
    end
    if any(abs([diff(pre) diff(after)]) > o.hrt_max_step_ms) || ...
            any(abs([pre after]-base) > o.hrt_max_change*base+c.tie_ms)
        continue
    end
    onsets(end+1) = 100*(sum(after(1:onset))/sum(pre(end-onset+1:end))-1);
    post(end+1,:) = after;
end
d.n_pvcs = sum(pvc);
d.n_hrt = numel(onsets);
m.to = NaN;
m.ts = NaN;
if d.n_hrt >= o.min_pvcs
    % Average onset per event. Fit slopes to the averaged tachogram.
    m.to = mean(onsets);
    u = (0:width-1)-(width-1)/2;
    slope_weights = u/sum(u.^2);
    m.ts = max(conv(mean(post,1),fliplr(slope_weights),'valid'));
end
end
