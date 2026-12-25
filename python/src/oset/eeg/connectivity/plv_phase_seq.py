"""
plv_phase_seq - Pairwise phase locking value (PLV) of instantaneous phase sequences.

Source:
    Adapted from the ERP_Connectivity_EMG_Analysis toolbox (Esmaeil Seraj and Karthiga
    Mahalingam, 2018; https://github.com/EsiSeraj/ERP_Connectivity_EMG_Analysis; user guide: E.
    Seraj and K. Mahalingam, arXiv:1907.02862), where it was named PLV_PhaseSeq. Migrated into
    OSET in 2026 with these changes: snake_case name (PLV_PhaseSeq remains as a deprecated
    MATLAB wrapper); Python port. Details under Revision History.

Revision History:
    2018: First release (MATLAB, ERP_Connectivity_EMG_Analysis toolbox, PLV_PhaseSeq)
    2026: Python implementation

Authors:
    Esmaeil Seraj, Karthiga Mahalingam, 2018
    Reza Sameni, 2026: Python port

References:
    [1] J. P. Lachaux, E. Rodriguez, J. Martinerie and F. J. Varela, "Measuring phase synchrony
        in brain signals," Human Brain Mapping, vol. 8, no. 4, pp. 194-208, 1999,
        doi:10.1002/(SICI)1097-0193(1999)8:4<194::AID-HBM4>3.0.CO;2-C.
    [2] E. Seraj and R. Sameni, "Robust electroencephalogram phase estimation with applications
        in brain-computer interface systems," Physiological Measurement, vol. 38, no. 3,
        pp. 501-523, 2017. https://doi.org/10.1088/1361-6579/aa5bba
    [3] E. Seraj and K. Mahalingam, "Essential Motor Cortex Signal Processing: an ERP and
        functional connectivity MATLAB toolbox - User Guide, Version 1.0," arXiv:1907.02862, 2019.
    [4] R. Sameni and E. Seraj, "A robust statistical framework for instantaneous
        electroencephalogram phase and frequency estimation and analysis," Physiological
        Measurement, vol. 38, no. 12, pp. 2141-2163, 2017. https://doi.org/10.1088/1361-6579/aa93a1

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def plv_phase_seq(*phase_sig):
    """Pairwise phase locking value (PLV) of instantaneous phase sequences.

    The phase locking value of two phase sequences phi_k[n] and phi_l[n], n = 0, ..., L - 1, is
    the modulus of the mean phasor of their phase difference [1]::

        PLV[k, l] = |(1/L) sum_n exp(1j (phi_k[n] - phi_l[n]))|

    It is 1 when the phase difference is constant over the L samples (phase locking, whatever
    the amplitudes) and near 0 when it is spread uniformly over the circle; for independent
    phases its expected value is about sqrt(pi / (4 L)), so short windows are biased upwards.
    The phases are usually the instantaneous phases of narrowband signals, e.g. the phase of an
    EEG rhythm estimated by phase_est, phase_est_trad or phase_est_zppp [2, 3, 4]; plv_raw_sig
    estimates the phases and applies the same formula.

    Parameters
    ----------
    *phase_sig : array_like
        One matrix of phase sequences (rad), sequences x samples, at least two rows; or two or
        more phase vectors (rad) of the same length.

    Returns
    -------
    PLV : ndarray or float
        PLV matrix (dimensionless, 0 to 1), sequences x sequences (symmetric, ones on the diagonal); for two sequences,
        their PLV (a scalar).

    Raises
    ------
    ValueError
        With fewer than two sequences.

    Examples
    --------
    Two 10 Hz phases with a constant lag plus phase noise (fs = 250 Hz):

    >>> import numpy as np
    >>> rng = np.random.default_rng(0)
    >>> t = np.arange(2 * 250) / 250
    >>> phi1 = 2 * np.pi * 10 * t + 0.3 * rng.standard_normal(t.size)
    >>> phi2 = 2 * np.pi * 10 * t + np.pi / 4 + 0.3 * rng.standard_normal(t.size)
    >>> plv = plv_phase_seq(phi1, phi2)  # about exp(-0.3**2) = 0.91
    """
    # the phase sequences as rows: the rows of one matrix, or the given vectors
    if len(phase_sig) < 1:
        raise ValueError("Calculating Pairwise PLV Requires at Least TWO Phase Sequences")
    if len(phase_sig) == 1:
        p = np.atleast_2d(np.asarray(phase_sig[0], dtype=float))
        if p.shape[0] == 1:
            raise ValueError("Calculating Pairwise PLV Requires at Least TWO Phase Sequences")
        L = p.shape[1]
    else:
        L = np.size(phase_sig[0])
        p = np.vstack([np.ravel(np.asarray(s, dtype=float)) for s in phase_sig])
    # modulus of the mean phasor of the phase difference of every pair
    n = p.shape[0]
    PLV = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            PLV[i, j] = np.abs(np.sum(np.exp(1j * (p[i] - p[j])))) / L
    # two sequences: their PLV as a scalar
    return PLV[0, 1] if n == 2 else PLV
