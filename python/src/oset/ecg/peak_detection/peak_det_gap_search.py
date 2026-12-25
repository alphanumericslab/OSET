"""
peak_det_gap_search - Search the long RR gaps of an R-peak series for missed
beats.

Revision History:
    2026: First release (ecg-diagnosis project); MATLAB port with matching
        results.

Authors:
    Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from itertools import pairwise

import numpy as np
from scipy.signal import butter, sosfiltfilt


def peak_det_gap_search(x, fs, peaks, gap_factor=1.6, refractory_ms=250.0, energy_frac=0.2, band=(8.0, 40.0),
                     low_energy_frac=0.05, broad_frac=0.5, min_peaks=3, nyquist_frac=0.45, half_s=0.05):
    """Search the long RR gaps of an R-peak series for missed beats.

    Recovers beats that an R-peak detector has missed, typically premature
    ventricular beats (PVCs) of another shape and polarity, which an
    envelope-based detector tuned on the dominant beats can skip. The method
    is a search-back in long RR intervals, in the spirit of Pan and Tompkins
    (1985):

    1. A multilead QRS-band energy ``e(t)`` is formed as the sum over leads of
       the squared band-passed signals (2nd-order Butterworth, 8-40 Hz by
       default, applied forward and backward so that its maxima stay on the
       QRS). A broadband energy ``eb(t)`` is the sum over leads of the squared
       signals.
    2. The reference energies are the medians, over the given peaks, of the
       maxima of ``e`` and ``eb`` within +/- ``half_s`` of each peak.
    3. Every RR gap longer than ``gap_factor`` times the median RR interval
       (of the given peaks) is searched: the maximum of ``e`` at least
       ``refractory_ms`` away from both neighbouring peaks is accepted as a
       beat when it reaches ``energy_frac`` of the QRS-band reference, or, as
       a second chance for wide and smooth ectopic beats that carry little
       QRS-band energy, when it reaches ``low_energy_frac`` of that reference
       and the maximum of ``eb`` within +/- ``half_s`` reaches ``broad_frac``
       of the broadband reference.
    4. After every added beat the scan restarts, since the new beat splits its
       gap and the two halves may still hold another missed beat; it stops
       when no gap yields a beat.

    The accepted samples are energy maxima of the band-passed signals, not
    necessarily the R-peak sample; refine them with
    ``peak_det_refine_multilead`` when the main QRS peak is needed.

    Parameters
    ----------
    x : array_like
        Baseline-free ECG, channels x samples (a 1-D vector is one channel),
        any unit.
    fs : float
        Sampling frequency in Hz.
    peaks : array_like of int
        R-peak sample indexes (0-based); they are sorted and duplicates
        removed.
    gap_factor : float, optional
        A gap longer than ``gap_factor`` times the median RR interval is
        searched (default 1.6).
    refractory_ms : float, optional
        Minimum distance of a new beat from both neighbouring peaks, in ms
        (default 250).
    energy_frac : float, optional
        Minimum QRS-band energy of a new beat, as a fraction of the QRS-band
        reference (default 0.2).
    band : tuple of float, optional
        QRS band of the energy, (low, high) in Hz (default (8, 40)).
    low_energy_frac, broad_frac : float or None, optional
        Second-chance acceptance: a candidate with at least
        ``low_energy_frac`` of the QRS-band reference is accepted when its
        broadband energy reaches ``broad_frac`` of the broadband reference
        (defaults 0.05 and 0.5; None for either disables the second chance,
        leaving only ``energy_frac``).
    min_peaks : int, optional
        With fewer given peaks than this, nothing is searched and the peaks
        are returned unchanged (default 3).
    nyquist_frac : float, optional
        The upper band edge is limited to this fraction of fs (default 0.45),
        which keeps it below the Nyquist frequency.
    half_s : float, optional
        Half width, in s, of the window over which the energy maxima are taken
        around each peak and candidate (default 0.05).

    Returns
    -------
    peaks : ndarray of int
        R-peak indexes (0-based) including the added beats, increasing.
    added : ndarray of int
        Indexes (0-based) of the added beats, increasing (empty if none).

    Notes
    -----
    - The thresholds were set on 12-lead PTB-XL records: in record 11177 a
      3 mV PVC reached 0.16 of the QRS-band reference, which motivates the
      broadband second chance, while T and P waves stayed below 0.02.
    - The median RR interval is computed once from the given peaks and is not
      updated as beats are added.

    References
    ----------
    J. Pan and W. J. Tompkins, "A real-time QRS detection algorithm," IEEE
    Transactions on Biomedical Engineering, vol. 32, no. 3, pp. 230-236, 1985.
    doi:10.1109/TBME.1985.325532 (search-back in RR intervals longer than 1.66
    times the average RR). The gap factor and the energy fractions used here
    are not from that paper.

    Examples
    --------
    Add PVCs missed by an envelope-based detector on a 12-lead ECG
    (``x``: 12 x N, fs = 500 Hz, ``r``: detected R-peaks):

    >>> r2, added = peak_det_gap_search(x, 500.0, r)  # doctest: +SKIP
    """
    # One channel per row; peaks as a sorted array of unique integer indexes
    x = np.atleast_2d(np.asarray(x, dtype=float))
    peaks = np.unique(np.asarray(peaks, dtype=int).ravel())
    if peaks.size < min_peaks:  # too few beats for a median RR
        return peaks, np.zeros(0, dtype=int)
    # QRS-band energy: sum over leads of the squared zero-phase band-passed signals (no delay, so its maxima stay
    # at the QRS); the upper edge is kept below the Nyquist frequency.
    sos = butter(2, [band[0] / (fs / 2), min(band[1], nyquist_frac * fs) / (fs / 2)], btype="band", output="sos")
    e = np.sum(sosfiltfilt(sos, x, axis=1) ** 2, axis=0)
    # References: median over the detected peaks of the largest QRS-band and broadband energies within +/- half_s.
    half = int(np.round(half_s * fs))
    ref_e = np.median([e[max(0, p - half):p + half + 1].max() for p in peaks])
    eb = np.sum(x * x, axis=0)
    ref_b = np.median([eb[max(0, p - half):p + half + 1].max() for p in peaks])
    # Median RR of the given peaks (not updated as beats are added) and the refractory distance, in samples.
    rr = np.median(np.diff(peaks))
    gap = int(np.round(refractory_ms * fs / 1000.0))
    added = []
    changed = True
    # Rescan from the start after every added beat: the new beat splits its gap, which may still hold another beat.
    while changed:
        changed = False
        # Only gaps longer than gap_factor times the median RR are searched.
        for a, b in pairwise(peaks):
            if b - a <= gap_factor * rr:
                continue
            # Candidate: the QRS-band energy maximum at least the refractory distance from both neighbours.
            lo, hi = a + gap, b - gap
            if hi <= lo:  # too short for a beat refractory_ms from both
                continue
            k = lo + int(np.argmax(e[lo:hi + 1]))
            ok = e[k] >= energy_frac * ref_e
            # Second chance for a wide, smooth ectopic beat: some QRS-band energy and a large broadband energy.
            if not ok and low_energy_frac is not None and broad_frac is not None and ref_b > 0:
                ok = e[k] >= low_energy_frac * ref_e and \
                    eb[max(0, k - half):k + half + 1].max() >= broad_frac * ref_b
            if ok:
                added.append(k)
                peaks = np.unique(np.append(peaks, k))
                changed = True
                break
    return peaks, np.asarray(sorted(added), dtype=int)
