"""
peak_det_reject_low_energy - Remove the R-peak candidates whose multilead
QRS-band energy is far below that of the other beats.

Revision History:
    2026: First release (ecg-diagnosis project); MATLAB port with matching
        results.

Authors:
    Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
from scipy.signal import butter, sosfiltfilt


def peak_det_reject_low_energy(x, fs, peaks, energy_frac=0.02, broad_frac=1.0, ref_percentile=75.0, half_ms=50.0,
                            band=(8.0, 40.0), min_peaks=3, nyquist_frac=0.45):
    """Remove the R-peak candidates whose multilead QRS-band energy is far below that of the other beats.

    Removes false R-peaks, typically tall T or P waves taken for beats by an
    envelope-based detector. A T or P wave has slow slopes and therefore
    little energy in the QRS band, while a true QRS complex has most of its
    energy there. The method:

    1. A multilead QRS-band energy ``e(t)`` is formed as the sum over leads of
       the squared band-passed signals (2nd-order Butterworth, 8-40 Hz by
       default, applied forward and backward so that its maxima stay on the
       QRS). A broadband energy ``eb(t)`` is the sum over leads of the squared
       signals.
    2. For every candidate, the maxima of ``e`` and ``eb`` within
       +/- ``half_ms`` are taken; the references are the
       ``ref_percentile``-th percentiles of these maxima over all candidates
       (an upper percentile, so that the reference reflects the true beats
       even when a fraction of the candidates are false).
    3. A candidate is removed when its QRS-band energy is below
       ``energy_frac`` times the QRS-band reference, unless its broadband
       energy reaches ``broad_frac`` times the broadband reference: a wide,
       smooth ectopic beat larger than the others also has little QRS-band
       energy, but must be kept.

    Parameters
    ----------
    x : array_like
        Baseline-free ECG, channels x samples (a 1-D vector is one channel),
        any unit.
    fs : float
        Sampling frequency in Hz.
    peaks : array_like of int
        R-peak candidate indexes (0-based); they are sorted and duplicates
        removed.
    energy_frac : float, optional
        A candidate whose QRS-band energy is below this fraction of the
        QRS-band reference is removed (default 0.02, an amplitude ratio of
        about 0.14).
    broad_frac : float or None, optional
        ... unless its broadband energy reaches this fraction of the
        broadband reference (default 1.0, the energy of the reference beats;
        None lets the QRS-band energy alone decide).
    ref_percentile : float, optional
        Percentile of the candidates' energies used as the reference
        (default 75).
    half_ms : float, optional
        Half width of the window around each candidate, in ms (default 50).
    band : tuple of float, optional
        QRS band of the energy, (low, high) in Hz (default (8, 40)).
    min_peaks : int, optional
        With fewer candidates than this, none is removed (default 3).
    nyquist_frac : float, optional
        The upper band edge is limited to this fraction of fs (default 0.45),
        which keeps it below the Nyquist frequency.

    Returns
    -------
    peaks : ndarray of int
        Kept candidates (0-based), increasing.
    removed : ndarray of int
        Removed candidates (0-based), increasing (empty if none).

    Notes
    -----
    - The thresholds were set on 400 random 12-lead PTB-XL records: the T
      waves an envelope detector had taken for beats reached at most 0.013 of
      the QRS-band reference and 0.55 of the broadband one (tall T waves); the
      true beats at least 0.089 of the QRS-band reference.
    - A flat signal (zero reference energy) removes nothing.

    References
    ----------
    J. Pan and W. J. Tompkins, "A real-time QRS detection algorithm," IEEE
    Transactions on Biomedical Engineering, vol. 32, no. 3, pp. 230-236, 1985.
    doi:10.1109/TBME.1985.325532 (signal and noise peaks told apart by their
    level). The energy fractions, the reference percentile and the window used
    here are not from that paper.

    Examples
    --------
    Remove T waves detected as beats on a 12-lead ECG (``x``: 12 x N,
    fs = 500 Hz, ``r``: detected R-peaks):

    >>> r2, removed = peak_det_reject_low_energy(x, 500.0, r)  # doctest: +SKIP
    """
    # One channel per row; peaks as a sorted array of unique integer indexes
    x = np.atleast_2d(np.asarray(x, dtype=float))
    peaks = np.unique(np.asarray(peaks, dtype=int).ravel())
    if peaks.size < min_peaks:  # too few candidates for a reference
        return peaks, np.zeros(0, dtype=int)
    # QRS-band energy: sum over leads of the squared zero-phase band-passed signals; the upper edge is kept below
    # the Nyquist frequency.
    sos = butter(2, [band[0] / (fs / 2), min(band[1], nyquist_frac * fs) / (fs / 2)], btype="band", output="sos")
    e = np.sum(sosfiltfilt(sos, x, axis=1) ** 2, axis=0)
    # Per candidate: the largest QRS-band and broadband energies within +/- half_ms.
    h = int(np.round(half_ms * fs / 1000.0))
    eb = np.sum(x * x, axis=0)
    pe = np.array([e[max(0, p - h):p + h + 1].max() for p in peaks])
    pb = np.array([eb[max(0, p - h):p + h + 1].max() for p in peaks])
    # References: the ref_percentile-th percentile of the candidates' energies.
    ref, ref_b = float(np.percentile(pe, ref_percentile)), float(np.percentile(pb, ref_percentile))
    # A flat signal gives no reference: nothing is removed.
    if ref <= 0 or ref_b <= 0:
        return peaks, np.zeros(0, dtype=int)
    # Kept: enough QRS-band energy, or (when broad_frac is set) a broadband energy as large as the reference beats'.
    keep = pe >= energy_frac * ref
    if broad_frac is not None:
        keep |= pb >= broad_frac * ref_b
    return peaks[keep], peaks[~keep]
