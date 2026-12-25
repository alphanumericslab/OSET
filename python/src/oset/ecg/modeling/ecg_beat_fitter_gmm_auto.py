"""
ecg_beat_fitter_gmm_auto - Automatic fit of Gaussian kernels in the phase domain to an ECG beat.

Revision History:
    2010: First release (MATLAB ECGBeatFitterAuto).
    2026: Renamed from ECGBeatFitterAuto; fitted by ecg_beat_fitter_gmm; fixes (see the MATLAB
        revision history); Python port (0-based indexes; MATLAB's random stream through
        oset._compat.rand).
    2026: The lowpass filter is skipped when 45/N >= 0.5 (N <= 90): its cut-off aliased to
        1 - 45/N (stronger smoothing for shorter beats) and N <= 45 raised an error.
    2026 update: Significant points. Each segment is measured from
        the last kept point (it started at a candidate advanced by one per kept point, so after a
        skipped candidate it re-counted the energy of waves already counted), and the first test
        spans the first two candidates after L0 (it was the single sample of the first candidate,
        stored twice when it passed: a duplicate kernel). legacy = true keeps the former rule
        (ECGBeatFitterAuto). On the mean beats (250 phase bins, first 5 min of the first lead) of
        143 MIT-BIH Arrhythmia and QT database records, 'min error' with stopth 1% and 0.5%: the
        significant peaks changed in 22 records (20 of them a legacy duplicate kernel) and the
        zero crossings in 13; the final fit error was unchanged in 120 and 118 records, paired
        difference (2026 - legacy) median 0 (bootstrap 95% CI [0, 0]), mean -0.007 and -0.011
        percentage points, Wilcoxon p = 0.86 and 0.70; median number of kernels unchanged (7 and
        9); stopth not reached: 1 record with the legacy rule, none with the 2026 rule.

Authors:
    Reza Sameni, 2010-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import matplotlib.pyplot as plt
import numpy as np

from oset._compat import colon, empty, mround, rand
from oset.ecg.modeling.ecg_beat_fitter_gmm_optimize import ecg_beat_fitter_gmm_optimize
from oset.generic.filters.baseline_sliding_window import baseline_sliding_window
from oset.generic.filters.lp_filter_zero_phase import lp_filter_zero_phase


def _significant_points(P0, s, th, L0, legacy=False):
    """Significant points among the sorted 1-based candidate samples P0.

    The candidates after sample L0 are scanned in order, and P0[i] is kept when the segment of s
    from the segment start to P0[i] (both included) holds more than th of the energy of s, so that
    weak oscillations (noise) between strong waves are skipped.

    - legacy False: the first segment starts at the first candidate after L0 and ends at the next
      candidate (the first test spans two candidates); each next segment starts at the last kept
      point, so that the energy of a segment is counted once (the boundary samples are shared by
      adjacent segments). The first kept segment contributes both of its end points. Each
      candidate is kept at most once.
    - legacy True (ECGBeatFitterAuto): the segment starts at the candidate P0[m]; m starts at the
      first candidate after L0 (the first test is the single sample P0[m]:P0[m]) and advances by
      one candidate each time a test passes. The first kept segment contributes both of its end
      points (P0[m] twice when the single-sample test passes); after skipped candidates the
      segment can start before the last kept point and count again the energy of waves already
      counted.

    Returns an empty array when no segment is significant.
    """
    E = np.sum(s ** 2)
    P = []
    after = np.flatnonzero(P0 > L0)
    if len(after) == 0:
        return np.array([], dtype=int)
    m = int(after[0])
    if legacy:
        for i in range(m, len(P0)):
            if np.sum(s[P0[m] - 1:P0[i]] ** 2) > th * E:
                P = [P0[m], P0[i]] if not P else P + [P0[i]]
                m += 1
        return np.array(P, dtype=int)
    start = int(P0[m])
    for i in range(m + 1, len(P0)):
        if np.sum(s[start - 1:P0[i]] ** 2) > th * E:
            P = [start, P0[i]] if not P else P + [P0[i]]
            start = int(P0[i])
    return np.array(P, dtype=int)


def _midpoints(v):
    """Rounded mid-points of consecutive candidates (empty for fewer than two)."""
    return mround((v[:-1] + v[1:]) / 2).astype(int) if len(v) > 1 else np.array([], dtype=int)


def ecg_beat_fitter_gmm_auto(ecg_mean, phase, approach, stopth, divisions, maxitr, energyth=None,
                             wlen=None, plot_results=False, legacy=False):
    """Automatic fit of Gaussian kernels in the phase domain to an ECG beat.

    Searches for a set of initial kernel positions from which the phase-domain Gaussian mixture
    model of the beat (ecg_gen_from_phase) reaches a target error. The beat is referred to its
    initial isoelectric level (median of the first 10% of the samples, assumed to precede the P
    wave), smoothed (median filter over 5 samples and zero-phase lowpass filter at 45/N
    cycles/sample, i.e. about the 45th harmonic of the beat; skipped for beats of N <= 90 samples,
    whose harmonics are all below the 45th since 45/N would be at or above the Nyquist frequency
    0.5) and fitted by
    ecg_beat_fitter_gmm_optimize with one kernel at each candidate sample. Candidate sets are
    tried in a fixed order, from the most physiological (wave peaks) to generic ones (uniform
    and random points), until the model error falls below stopth percent:

    - 'min error': candidates from local peaks and zero crossings of the beat, tried in this
      order (method id in parentheses): peaks (0); peaks with random shifts (7); zero crossings
      (1); zero crossings and peaks (2); uniform points (3); zero crossings and their
      mid-points (4); peaks and their mid-points (5); all of them with their mid-points (6);
      random shifts of the peaks and mid-points (8); random shifts of the zero crossings and
      peaks (9); all raw zero crossings (10); all raw peaks (11); random shifts of uniform
      points (12). If no candidate set reaches stopth, the 'fixed number' search follows.
    - 'fixed number': about 'divisions' uniformly spaced kernels with random shifts
      (method 13).

    The peaks are local maxima (positive) and minima (negative) of the smoothed beat over
    +/-wlen samples; the zero crossings are sign changes of the smoothed beat. Only the
    "significant" ones are kept (the raw sets 10 and 11 keep all of them): the candidates after
    the first 10% of the beat (sample L0 = ceil(N/10), 1-based) are scanned in order, and a
    candidate is kept when the segment from the segment start to it (both samples included)
    holds more than energyth of the beat energy (sum of squares; the beat referred to its initial
    level for the zero crossings, the smoothed beat for the peaks). The first segment runs from
    the first candidate after L0 to the next candidate, and both of its end points are kept when
    it is significant; each next segment starts at the last kept point, so the energy of every
    stretch of the beat is counted once (only the boundary samples are shared). Each candidate
    is kept at most once. With legacy=True the rule of ECGBeatFitterAuto is used: the segment of
    the i-th candidate after L0 (i = 1, 2, ...) starts at the (1 + p)-th one, p being the number
    of tests passed before it. The first test is then the single sample of the first candidate,
    which is stored twice when it passes (two identical initial kernels), and after skipped
    candidates the segment can start before the last kept point and count the energy of waves
    already counted. Random shifts are uniform within +/-N/40 samples for the peaks (method 7)
    and +/-N/20 samples otherwise. The best fit over all trials is returned; method 14 means that
    stopth was not reached.

    Parameters
    ----------
    ecg_mean : array_like
        ECG beat (vector, any orientation, N samples; any amplitude unit, e.g. mV, which the model
        amplitudes keep), e.g. from avg_beat_calculator_phase_domain.
    phase : array_like
        Cardiac phase (rad) of each sample of the beat (same length).
    approach : {'min error', 'fixed number'}
        Candidate search.
    stopth : float
        Target model error (percent), e.g. 1.
    divisions : int
        Number of uniformly spaced candidate kernels (the uniform set of 'min error' has about
        0.8*divisions points).
    maxitr : int
        Number of random trials of each randomized candidate set.
    energyth : float, optional
        Minimum energy of the beat segment that makes a candidate significant (see above), as a
        fraction of the beat energy (dimensionless). Default (None): 0.001.
    wlen : int, optional
        Half-length of the local peak search window (samples). Default (None): ceil(N/100).
    plot_results : bool, optional
        Plot the beat, the smoothed beat, the model and the kernel positions, and print the
        error. Default False.
    legacy : bool, optional
        Significant-point rule of ECGBeatFitterAuto (True) or the 2026 rule (False; see above).
        Default False. The deprecated MATLAB ECGBeatFitterAuto passes True.

    Returns
    -------
    params : ndarray or None
        Fitted parameters [alpha_1..L, b_1..L, theta_1..L] (amplitudes alpha in the unit of
        ecg_mean, widths b and centres theta in rad; None if no candidate set could be tried).
    model : ndarray
        Fitted model of the smoothed beat (length N; unit of ecg_mean).
    error_pct : float
        Model error percentage of the smoothed beat (with respect to the smoothed beat, not
        ecg_mean): 100*mean((y - model)**2)/mean(y**2).
    indexes : ndarray of int
        0-based initial kernel positions of the best fit.
    method : int
        Candidate set of the best fit (0 to 13, 14 if stopth was not reached).

    Notes
    -----
    - The random shifts use oset._compat.rand (MATLAB's rand stream); call
      oset.generic.random.rng(seed) beforehand for reproducible results.
    - An approach other than 'min error' or 'fixed number' tries no candidates and returns
      params None and method 14.
    - A message is printed when 'min error' falls back to 'fixed number'.

    References
    ----------
    P. E. McSharry, G. D. Clifford, L. Tarassenko and L. A. Smith, "A dynamical model for
    generating synthetic electrocardiogram signals," IEEE Transactions on Biomedical
    Engineering, vol. 50, no. 3, pp. 289-294, 2003, doi:10.1109/TBME.2003.808805.

    R. Sameni, M. B. Shamsollahi, C. Jutten and G. D. Clifford, "A nonlinear Bayesian filtering
    framework for ECG denoising," IEEE Transactions on Biomedical Engineering, vol. 54, no. 12,
    pp. 2172-2185, 2007, doi:10.1109/TBME.2007.897817.
    """
    x0 = np.asarray(ecg_mean, dtype=float).ravel()
    phase = np.asarray(phase, dtype=float).ravel()
    N = len(x0)
    L0 = int(np.ceil(N / 10))
    th = 0.001 if energyth is None else energyth
    wlen = int(np.ceil(N / 100)) if empty(wlen) else int(wlen)
    # Preprocessing: remove the isoelectric level of the first samples, then a 5-sample median
    # filter (spikes) and a lowpass filter (high-frequency noise)
    x = x0 - np.median(x0[:L0])
    y = np.ravel(baseline_sliding_window(x, 5, "md"))
    if 45 / N < 0.5:  # keep the first 45 harmonics; a shorter beat has none above them
        y = np.ravel(lp_filter_zero_phase(y, 45 / N))

    # Best fit so far over all candidate sets; method 14 until stopth is reached
    best = {"params": None, "model": np.zeros(N), "er": np.inf, "indexes": np.array([], dtype=int), "method": 14}
    state = {"done": False}

    def try_candidates(indx, method_id):
        # Fit kernels started at the 1-based samples indx and keep the fit if its error is lower
        # than the best one; the search stops (done) and the method id is recorded once the
        # error is below stopth. Empty candidate sets are skipped.
        if len(indx) == 0:
            return
        p, m, e = ecg_beat_fitter_gmm_optimize(y, np.asarray(indx) - 1, phase)
        if e < best["er"]:
            best.update(params=p, model=m, er=e, indexes=np.asarray(indx, dtype=int))
            if e < stopth:
                best["method"] = method_id
                state["done"] = True

    def shifted(indx, spread):
        # Random shifts of the candidates (uniform in +/-spread/2 samples), sorted, with the
        # shifted points outside the beat dropped
        indx = np.asarray(indx, dtype=float)
        indx = indx + mround((np.ravel(rand(1, len(indx))) - 0.5) * spread)
        indx = np.sort(indx)
        return indx[(indx >= 1) & (indx <= N)].astype(int)

    def random_trials(make, method_id):
        # maxitr trials of a randomized candidate set, until stopth is reached
        for _ in range(maxitr):
            if state["done"]:
                break
            try_candidates(make(), method_id)

    if approach == "min error":
        # Zero crossings of the smoothed beat (sign changes, 1-based) that delimit segments of
        # significant energy of the unsmoothed beat
        zc = np.concatenate([[0.0], y[:-1] * y[1:]])
        I = np.flatnonzero(zc <= 0) + 1
        II = _significant_points(I, x, th, L0, legacy)
        # Local peaks: positive maxima and negative minima of the smoothed beat over +/-wlen
        # samples (flat windows excluded), away from the beat ends, then reduced to those
        # delimiting segments of significant energy
        pk = np.zeros(N)
        for i in range(L0, N - L0 + 1):
            seg = y[max(i - wlen, 1) - 1:min(i + wlen, N)]
            yi = y[i - 1]
            if np.std(seg) != 0 and ((yi == np.max(seg) and yi > 0) or (yi == np.min(seg) and yi < 0)):
                pk[i - 1] = 1
        J = np.flatnonzero(pk) + 1
        JJ = _significant_points(J, y, th, L0, legacy)
        # Merged significant points, and uniform points within the beat (ends excluded)
        KK = np.sort(np.concatenate([II, JJ]))
        UU = colon(L0, int(mround(N / divisions)), N - L0).astype(int)

        # Candidate sets, from the most physiological to the most generic, until the error
        # falls below stopth (method ids as in the help)
        try_candidates(JJ, 0)
        random_trials(lambda: shifted(JJ, N / 20), 7)
        for cand, mid in ((II, 1), (KK, 2), (UU, 3), (np.sort(np.concatenate([II, _midpoints(II)])), 4),
                          (np.sort(np.concatenate([JJ, _midpoints(JJ)])), 5),
                          (np.sort(np.concatenate([KK, _midpoints(KK)])), 6)):
            if not state["done"]:
                try_candidates(cand, mid)
        random_trials(lambda: shifted(np.concatenate([JJ, _midpoints(JJ)]), N / 10), 8)
        random_trials(lambda: shifted(KK, N / 10), 9)
        if not state["done"]:
            try_candidates(I, 10)
        if not state["done"]:
            try_candidates(J, 11)
        random_trials(lambda: shifted(UU, N / 10), 12)
        if not state["done"]:
            print("Info: The specified requirements have not been met with fixed error model; "
                  "continuing with random point approach.")
            approach = "fixed number"
    # Uniformly spaced kernels between the beat ends, with random shifts
    if approach == "fixed number":
        UU = colon(L0, int(mround((N - 2 * L0) / divisions)), N - L0).astype(int)
        random_trials(lambda: shifted(UU, N / 10), 13)

    indexes = best["indexes"] - 1  # 0-based
    if plot_results:
        print(f"Final model fitting error percentage: {best['er']}")
        n = np.arange(1, N + 1)
        plt.figure()
        plt.plot(n, x, label="beat")
        plt.plot(n, y, "r", label="smoothed beat")
        plt.plot(n, best["model"], "g", label="model")
        plt.plot(n[indexes], x[indexes], "ro", linewidth=2, label="initial kernels")
        plt.grid(True)
        plt.legend()
    return best["params"], best["model"], best["er"], indexes, best["method"]
