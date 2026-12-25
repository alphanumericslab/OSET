"""
markov_model_next_state_gen - Next state of a first-order Markov chain given a
state transition matrix.

Revision History:
    2023: First release
    2026: Python port (0-based states); the last state is returned when the random draw falls in
          the rounding gap of a row that sums to 1 only up to rounding (as in MATLAB)

Authors:
    Reza Sameni, 2023-2026

Reference:
    Clifford, G. D., Nemati, S., & Sameni, R. (2010). An artificial vector model
    for generating abnormal electrocardiographic rhythms. Physiological
    Measurement, 31(5), 595-609, doi:10.1088/0967-3334/31/5/001.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import rand


def markov_model_next_state_gen(STM, current_state):
    """Draw the next state of a first-order Markov chain from its state transition matrix.

    Inverse transform sampling: a uniform random number a in (0, 1) is compared with the
    cumulative sum of the row STM[current_state, :], and the next state is the first state k
    whose cumulative probability exceeds a, so state k is drawn with probability
    STM[current_state, k]. Repeated calls generate state sequences with the transition
    probabilities of the STM, e.g., the beat-to-beat sequence of normal and abnormal beats (or of
    alternating T-wave morphologies) in synthetic ECG rhythms.

    Parameters
    ----------
    STM : array_like
        N x N state transition matrix; STM[i, j] is the probability of moving from state i to
        state j in the next step (rows sum to 1; STM need not be symmetric).
    current_state : int
        Current state (0-based, in 0..N-1).

    Returns
    -------
    next_state : int
        Next state (0-based).

    Raises
    ------
    ValueError
        If the draw falls beyond the sum of a row that sums to less than 1 - 1e-12.

    Notes
    -----
    Uses the OSET random generator (``oset.generic.random.rng(seed)`` reproduces MATLAB's
    ``rng(seed)``; the 0-based states equal the MATLAB states minus 1). A row that sums to 1
    only up to rounding (within 1e-12) can leave a tiny gap at the top of (0, 1); a draw in that
    gap returns the last state.

    References
    ----------
    Clifford, G. D., Nemati, S., & Sameni, R. (2010). An artificial vector model for generating
    abnormal electrocardiographic rhythms. Physiological Measurement, 31(5), 595-609,
    doi:10.1088/0967-3334/31/5/001.

    Examples
    --------
    Two-state chain that always alternates (perfect ABAB pattern):

    >>> STM = [[0, 1], [1, 0]]
    >>> state = 0
    >>> seq = []
    >>> for _ in range(6):
    ...     seq.append(state)
    ...     state = markov_model_next_state_gen(STM, state)
    >>> seq
    [0, 1, 0, 1, 0, 1]
    """
    # Cumulative transition probabilities of the current state, and a uniform draw.
    cstm = np.cumsum(np.asarray(STM, dtype=float), axis=1)[int(np.ravel(current_state)[0])]
    a = rand()
    # The next state is the first one whose cumulative probability exceeds the draw.
    if a < cstm[0]:
        return 0
    for k in range(1, len(cstm)):
        if cstm[k - 1] <= a < cstm[k]:
            return k
    if cstm[-1] > 1 - 1e-12:  # the row sums to 1 up to rounding
        return len(cstm) - 1
    raise ValueError("STM rows must sum to 1")
