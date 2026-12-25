"""
amp_seq_to_stm - State transition matrix (STM) of the high/low fluctuations of
an amplitude sequence; useful for detecting periodic QRS amplitude fluctuations
or T-wave alternans.

Revision History:
    2023: First release
    2026: Python port

Authors:
    Reza Sameni, 2023-2026

References:
    Use case for T-wave alternans:
    Clifford, G. D., Nemati, S., & Sameni, R. (2010). An artificial vector model
    for generating abnormal electrocardiographic rhythms. Physiological
    Measurement, 31(5), 595-609, doi:10.1088/0967-3334/31/5/001.
    T-wave alternans detection from the up/down STM of the T-wave amplitudes:
    Koscova, Z., Shah, A., Bahrami Rad, A., Li, Q., Clifford, G. D., & Sameni, R.
    (2026). A noise-robust model-based approach to T-wave amplitude measurement
    and alternans detection. IEEE Transactions on Biomedical Engineering, 73(5),
    1828-1838, doi:10.1109/TBME.2025.3616055.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def amp_seq_to_stm(amplitude_sequence):
    """State transition matrix of the high/low fluctuations of an amplitude sequence.

    The amplitude sequence (e.g., beat-to-beat QRS or T-wave amplitudes) is
    first turned into a binary fluctuation sequence: sample n is 'high' when
    ``a[n+1] >= a[n]`` and 'low' otherwise (ties count as high). The function
    then counts the transitions between consecutive fluctuation states, i.e.,
    a first-order two-state Markov chain fitted to the signs of the first
    difference. Alternating (ABAB) patterns such as T-wave alternans give large
    off-diagonal counts; slow, respiration-like modulations give large diagonal
    counts; an uncorrelated sequence gives the reference pattern of the first
    example.

    Parameters
    ----------
    amplitude_sequence : array_like
        Numeric vector (1-D, or 2-D with one singleton dimension) of at least
        3 elements, e.g., beat-wise R-peak or T-wave amplitudes of an ECG.

    Returns
    -------
    stm : ndarray, shape (2, 2)
        Transition counts (not probabilities), float;
        ``[[low->low, low->high], [high->low, high->high]]``. The N - 2
        transitions of an N-sample input are distributed over the four entries.

    Raises
    ------
    ValueError
        If the input is not a numeric vector or has fewer than 3 elements.

    Notes
    -----
    The counts are converted to transition probabilities by normalizing the
    rows, ``stm / stm.sum(axis=1, keepdims=True)`` (a state never visited gives
    a row of NaN).

    Examples
    --------
    Row-normalized STMs of typical sequences:

    - White noise, ``amp_seq_to_stm(np.random.randn(10000))``: three
      consecutive i.i.d. values are monotone with probability 1/3, so the
      normalized STM tends to [[1/3, 2/3], [2/3, 1/3]].
    - Wiener process, ``amp_seq_to_stm(np.cumsum(np.random.randn(10000)))``:
      independent symmetric increments, normalized STM near [[0.5, 0.5], [0.5, 0.5]].
    - Perfect ABAB alternation, ``amp_seq_to_stm(np.arange(1, 10001) % 2)``:
      normalized STM [[0, 1], [1, 0]].
    - Slow (respiration-like) modulation, 0.2 Hz sinusoid sampled at 250 Hz for
      100 s: normalized STM [[1 - eps, eps], [eps, 1 - eps]]; each period gives
      one low->high and one high->low transition, so the off-diagonal counts
      equal the number of oscillations (about 20).

    >>> fs, T, f = 250, 100.0, 0.2
    >>> stm = amp_seq_to_stm(np.sin(2 * np.pi * f / fs * np.arange(1, round(T * fs) + 1)))
    """
    # Accept a 1-D array or a 2-D row/column vector of numbers.
    seq = np.asarray(amplitude_sequence)
    if seq.ndim > 2 or (seq.ndim == 2 and min(seq.shape) != 1) or not np.issubdtype(
            seq.dtype, np.number):
        raise ValueError("input amplitude sequence must be a vector of numbers")
    seq = seq.ravel()
    if len(seq) < 3:
        raise ValueError("input amplitude sequence must have at least 3 elements")
    # Binary fluctuation sequence: high (True) when the next value is not lower.
    f = seq[1:] >= seq[:-1]
    # Count the transitions between consecutive states (row: current, column: next).
    a, b = f[:-1], f[1:]
    return np.array([[np.sum(~a & ~b), np.sum(~a & b)],
                     [np.sum(a & ~b), np.sum(a & b)]], dtype=float)
