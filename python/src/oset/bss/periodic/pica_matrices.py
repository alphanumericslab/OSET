"""
pica_matrices - Covariance and phase-matched lagged covariance matrices of pseudo-periodic
component analysis (PiCA).

Revision History:
    2008: First release
    2023: Renamed from deprecated version PiCAMatrixes1
    2026: Python port. The lagged sample is counted from the clipped start of the search window
        (it was counted as if the window were not clipped, which moved the lagged sample of the
        first samples back, down to the first sample, when the RR range exceeds the mean RR); as
        MATLAB.
    2026: Lag search shared with find_in_phase_samples: window t + min(RR) ... t + max(RR) and
        circular phase distance (the window t + prd - wlen ... t + prd + wlen contained t itself
        when wlen >= prd, e.g. one missed or false R-peak, so that A equaled B)
    2026: Lags restricted to the next phase cycle by find_in_phase_samples: when max(RR) >=
        2*min(RR) (e.g. a missed R-peak) the window also held the beat after next, whose sample was
        paired whenever its phase was closer. A single-channel x may be a column vector (it raised
        an indexing error).
    2026: A and B are averages over the NN reference samples (they were the sums); new input legacy
        returns the sums
    2026 (v5.1.0): Help and comments only (code unchanged): references to internal review records
        removed; the text states each change.

Authors:
    Reza Sameni, 2008-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.bss._gevd import sym
from oset.ecg.phase.find_in_phase_samples import find_in_phase_samples
from oset.ecg.phase.phase_calculator import phase_calculator


def pica_matrices(x, peaks, legacy=False):
    """Covariance and phase-matched lagged covariance matrices of PiCA.

    The ECG phase of every sample is computed from the R-peaks (phase_calculator). Each sample t is
    then paired with the sample T1[t] of the next beat with the closest phase (circular phase
    distance), searched in the window t + min(RR) ... t + max(RR) (RR: the RR intervals of peaks,
    in samples), which contains the sample of equal phase of the next beat and never t itself or
    the previous beats (find_in_phase_samples, the lag search shared by the PiCA functions). The
    lagged covariance A compares the signals with themselves one beat later at the same cardiac
    phase, and B is their covariance on the same samples, both averaged over these samples (sample
    estimates of the expectations of the PiCA definition); the generalized eigenvectors of (A, B)
    are the PiCA separating vectors, ranked from the most to the least periodic by descending
    eigenvalue (Sameni et al. 2008).

    Parameters
    ----------
    x : array_like
        Input signals (channels x samples); a single channel may be a 1-D array, a row or a
        column vector.
    peaks : array_like
        R-peak impulse train (as long as the signal, nonzero at the R-peaks), with at least two
        peaks. Any orientation.
    legacy : bool, optional
        True to return the sums over the reference samples (not divided by NN), as before 2026.
        Default False (None also means False): the sample averages.

    Returns
    -------
    A : ndarray
        Symmetrized lagged covariance x[:, T0] @ x[:, T1].T / NN (channels x channels), each
        sample with its phase-matched sample one beat later; in squared units of x.
    B : ndarray
        Symmetrized covariance x[:, T0] @ x[:, T0].T / NN (channels x channels), in squared units
        of x.

    Raises
    ------
    ValueError
        If legacy is not a boolean scalar.

    Notes
    -----
    T0 = 0, ..., NN - 1 (0-based) with NN = len(peaks) - prd - wlen (prd: rounded mean RR
    interval, wlen = max(RR) - min(RR), in samples). Both matrices are averages over the NN
    reference samples (not demeaned); with no reference sample (NN <= 0) they are zero. With
    legacy=True they are the sums (NN times larger). The generalized eigenvectors of (A, B) are the
    same either way; the scale of the eigenvectors normalized to w' B w = 1 differs by sqrt(NN).

    Up to 2025 the window was t + prd - wlen ... t + prd + wlen, clipped to the record, and the
    phases were compared by their absolute (not circular) difference. The matrices are unchanged
    when that window matched the next beat (e.g. regular rhythms), except for the samples of phase
    close to pi, which may now be paired one sample later. When wlen >= prd (one missed or false
    R-peak suffices) the window of every sample t contained t itself, so that in general
    T1[t] = t and A was equal to B (no beat-to-beat lag).

    pica builds its matrices with the lags of synchronous_phase_samples (beat-to-beat linear time
    scaling from the R-peaks alone, on the samples from the first to the second-to-last R-peak);
    since the phase of phase_calculator is linear between R-peaks, the pairs are nearly the same,
    but the matrices differ slightly. Same results as MATLAB pica_matrices.

    References
    ----------
    R. Sameni, C. Jutten, and M. B. Shamsollahi, "Multichannel electrocardiogram decomposition
    using periodic component analysis," IEEE Transactions on Biomedical Engineering, vol. 55,
    no. 8, pp. 1935-1940, Aug. 2008, doi:10.1109/TBME.2008.919714.
    """
    legacy = _check_legacy(legacy)
    x = np.atleast_2d(np.asarray(x, dtype=float))
    if x.shape[1] == 1:  # a single channel given as a column vector
        x = x.T
    # ECG phase of every sample from the R-peaks
    phase, _ = phase_calculator(peaks)
    # Closest phase in the next beat (shared PiCA lag search)
    T0, T1 = find_in_phase_samples(peaks, phase)
    # Lagged covariance and covariance on the same samples, symmetrized
    A, B = sym(x[:, T0] @ x[:, T1].T), sym(x[:, T0] @ x[:, T0].T)
    # Sample averages over the NN reference samples (legacy: the sums)
    if not legacy:
        NN = max(len(T0), 1)  # zero matrices when there is no reference sample
        A, B = A / NN, B / NN
    return A, B


def _check_legacy(legacy):
    """legacy as a bool (None means False); ValueError if it is not a boolean or numeric scalar."""
    if legacy is None:
        return False
    if not (np.ndim(legacy) == 0 and isinstance(legacy, (bool, int, float, np.bool_, np.number))):
        raise ValueError("legacy must be a logical scalar.")
    return bool(legacy)
