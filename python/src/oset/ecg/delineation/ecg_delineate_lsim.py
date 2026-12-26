"""
ecg_delineate_lsim - ECG fiducial points detector based on latent structure influence models
(LSIM).

Revision History:
    2024: First release (MATLAB)
    2026: Python implementation (fuzzy c-means by fuzzy_c_means, identical to the MATLAB version
        from the same random state)
    2026: Per-beat T-wave minimum: the second minimum is kept only when it has a positive
        prominence, as for the maximum; results can change for beats of
        'Umin' clusters
    2026: The P-wave blocks of a noisy cluster are averaged across its beats only; a one-beat
        cluster is no longer smoothed along its samples
    2026 (v5.1.0): A strip with too few beats for the beat clustering (4 R-peaks, or more with a larger
        max_clusters) and a constant record without R-peaks return EXITFLAG status 'failed' with NaN
        positions instead of raising; results unchanged otherwise. The TODO items refer to docs/TODO.md.

Authors:
    Sajjad Karimi, Reza Sameni, 2024
    Reza Sameni, 2026: Python port

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.ecg.delineation._lsim_delineation import delineate, to_zero_based


def ecg_delineate_lsim(data, fs, ecg_rpeaks_index=None, flag_post_processing=None,
                       flag_prune_P=None, win_qrs=None, win_T=None, win_P=None, max_clusters=None,
                       twave_shape=None, time_prior_mode=None):
    """Onset, peak and offset of the P-wave, QRS complex and T-wave of every beat.

    Method: the R-peaks are re-located on a QRS-enhanced (band-passed) copy of the ECG, and
    the beats are grouped into morphology clusters by fuzzy c-means; the beat quality is the
    largest correlation of each beat with the cluster averages, and low-quality beats are removed.
    For each wave, a search segment is cut around the R-peak of every beat and two features
    are computed: the absolute local difference (scaled by the temporal prior, see
    time_prior_mode) and the moving standard deviation. A two-channel latent structure
    influence model (LSIM: coupled hidden Markov chains, one per feature; lsim_fit_detect) is
    fitted to the features, and the onset and offset are where the decoded state switches
    between the active (wave) and the isoelectric state. The T- and P-wave peaks come from the
    per-cluster average waves (upright, inverted or biphasic T-wave), refined beat by beat.
    With flag_post_processing = 1, the wave durations are regularized per cluster with the
    RR-interval prior.

    Parameters
    ----------
    data : array_like
        Single-lead ECG (vector), with powerline noise and baseline wander removed.
    fs : float
        Sampling frequency (Hz).
    ecg_rpeaks_index : array_like, optional
        0-based R-peak indexes. If None or empty, the R-peaks are detected with
        peak_det_likelihood_long_recs (three thresholds; the set with the lowest short-term HRV
        is kept).
    flag_post_processing : int, optional
        1: RR-interval priors refine the fiducial points (and low-quality beats are removed
        more strictly; the feature windows follow the heart rate). Default 0.
    flag_prune_P : int, optional
        1: P-waves with a low P_score are removed (NaN). Default 0.
    win_qrs, win_T, win_P : float, optional
        Feature windows (s) of the QRS, T-wave and P-wave on/off detection (defaults 0.01,
        0.02 and 0.01 s, scaled by the heart rate with post-processing).
    max_clusters : int, optional
        Maximum number of fuzzy c-means morphology clusters
        (default max(3, min(6, ceil(len(data) / (10 * fs))))).
    twave_shape : str, optional
        none (detected), 'bi-phasic', 'min' or 'max'. Default 'none'.
        A forced shape ('min', 'max') whose extremum is not found in the average T-wave of a
        cluster fails the delineation (EXITFLAG status 'failed'; the T- and P-wave points are NaN).
    time_prior_mode : str, optional
        'disabled' (default) or 'normalized' (difference feature weighted by the local moving
        standard deviation divided by its 90th percentile).

    Returns
    -------
    positions : dict
        One value per R-peak (0-based indexes; NaN for removed beats): Pon, P, Poff, QRSon, R,
        QRSoff, Ton, T, Toff; P_score (P-wave quality in [0, 1]); beat_quality_score
        (correlation-based quality q, 0 for removed beats); beat_snr (10*log10(q^2/(1-q^2)) dB,
        -100 dB for removed beats); index_clustering (morphology cluster, NaN for the first,
        last and removed beats); rpeak_bp_lower_cutoff_hz (high-pass cutoff of the internal
        R-peak detection, NaN when the R-peaks are given).
    EXITFLAG : dict
        status ('succeeded' or 'failed') and message (the exception of the failed stage; the
        points found before the failure are returned).
        With fewer than 4 R-peaks the function returns before the beat clustering: status is
        'succeeded' and every point except R is NaN. A record that reaches the clustering needs
        more beats: the number of R-peaks minus 2 must exceed max(2, max_clusters), so 4 R-peaks
        fail with the default max_clusters of a record of up to 30 s, and a later stage can
        still fail (5 and 6 R-peaks do). A constant record without given R-peaks fails in the
        R-peak detection. A failed run returns status 'failed' with NaN points. Check status,
        message and the points you need before using the result.

    Notes
    -----
    The fuzzy c-means clustering uses oset._compat.rand (MATLAB's random stream after
    oset.generic.random.rng): from the same random state, the MATLAB and Python versions give the
    same results.

    TODO
    ----
    - P-wave amplitude score: the polarity sign multiplies (P_amp - P_thr), so small inverted P
      waves always score 1; candidate: exp(3*(sign_amp*P_amp - P_thr)/P_thr) or a polarity-free
      (RMS/power-envelope) measure. Kept for reproducibility (docs/TODO.md, T02).
    - Noisy-P flag: the P-extremum jitter is measured over all beats, not the cluster's
      (docs/TODO.md, T06); the per-cluster variant was benchmarked with no accuracy
      difference. Kept.
    - Edge beats: the first and last R-peaks get quality 0 and are dropped (all points NaN);
      the next beats copy their neighbors' R-relative offsets with quality 0, so 4 beats per
      record are not delineated (large on 10-s records); positions["R"] returns the input
      R-peaks while the other points use the re-located ones. Candidate: exempt the edge beats
      from the low-quality removal (docs/TODO.md, T03). Kept.
    - QRS-onset guard: if any(this_qrson_index<1) indexes the features with the invalid
      samples (error) and assigns the same cell twice instead of skipping the beat; unreachable
      through the public interface (docs/TODO.md, T07). Kept.
    - Failed LSIM decoding: a NaN from lsim_fit_detect becomes the last sample of the search
      block (min(length(this_index), NaN)), with no flag (docs/TODO.md, T01). Kept.
    - With flag_post_processing = 1, the context keeps the QRS onsets from before
      regularize_interval while the offsets are read after it (docs/TODO.md, T04). Kept.
    - Random state: the fuzzy c-means initialization draws from the global random stream
      (oset._compat), so the delineation depends on what ran earlier in the process; call
      oset.generic.random.rng(seed) before LSIM for reproducible results. Candidate: a local seeded
      stream (docs/TODO.md, T05). Kept.

    References
    ----------
    Karimi S, Shamsollahi MB. Tractable maximum likelihood estimation for latent structure
    influence models with applications to EEG & ECoG processing. IEEE Trans Pattern Anal Mach
    Intell 2023;45(8):10466-10477. doi:10.1109/TPAMI.2023.3244130 (the LSIM model used for the
    decoding)

    Examples
    --------
    >>> positions, exitflag = ecg_delineate_lsim(ecg, fs)  # doctest: +SKIP
    >>> qt_ms = 1000 * (positions["Toff"] - positions["QRSon"]) / fs  # doctest: +SKIP
    """
    # The delineator works on 1-based R-peak indexes (MATLAB convention); the outputs are mapped
    # back to 0-based.
    r = None if ecg_rpeaks_index is None or np.size(ecg_rpeaks_index) == 0 else \
        np.asarray(ecg_rpeaks_index, dtype=float).ravel() + 1
    positions, exitflag = delineate(data, fs, r, flag_post_processing, flag_prune_P, win_qrs,
                                    win_T, win_P, max_clusters, twave_shape, time_prior_mode)
    return to_zero_based(positions), exitflag
