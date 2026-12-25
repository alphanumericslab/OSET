"""
rng - Seed the MATLAB-compatible random generator of OSET, as MATLAB's rng(seed).

Revision History:
    2026: First release (public version of the former private helper oset._compat.rng; the
        seed is now checked as in MATLAB, and 'default' is accepted)

Authors:
    Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from oset import _compat


def rng(seed):
    """Seed the MATLAB-compatible random generator of OSET, as MATLAB's ``rng(seed)``.

    The OSET functions that draw random numbers (the ECG, VCG and noise generators, the random
    initializations of the clustering and model-fitting functions, the phase estimators, ...)
    do not use NumPy's global generator: they draw from one module-wide Mersenne Twister
    (MT19937) stream, through MATLAB-compatible ``rand``, ``randi`` and ``randn``, so that a
    Python port draws its numbers in the same order and with the same column-major filling as
    the MATLAB function. ``rng(seed)`` resets that stream, exactly as MATLAB's ``rng(seed)``
    resets MATLAB's default generator (``'twister'``):

    * ``rand`` and ``randi`` give the same numbers as MATLAB, bitwise, after the same seed:
      ``rng(0)`` (or ``rng('default')``, MATLAB's default state, MT19937 seeded with 5489) and
      ``rng(seed)`` for any other seed, so a function that draws only uniform numbers gives the
      same output in Python and MATLAB;
    * ``randn``: MATLAB's normal generator (ziggurat) has no NumPy equivalent, so normal draws
      are reproducible in Python (the same seed gives the same numbers in every run) but they
      equal MATLAB's draws only statistically, not value by value.

    NumPy's own generators (``numpy.random``, ``numpy.random.default_rng``) are not affected,
    and they do not affect OSET's stream. A function that draws random numbers says so in its
    help; seed with ``rng`` before calling it for reproducible results.

    Parameters
    ----------
    seed : int or str
        Nonnegative integer below 2**32 (as in MATLAB; an integral float is accepted), or
        ``'default'`` (the same as 0: MATLAB's start-up state).

    Returns
    -------
    None

    Raises
    ------
    ValueError
        When the seed is not a nonnegative integer below 2**32 or ``'default'``.

    Examples
    --------
    ``markov_model_next_state_gen`` draws one uniform number per step, so after the same seed
    it gives the same chain in both languages (states 0-based in Python, 1-based in MATLAB).
    MATLAB::

        STM = [0.9 0.1; 0.2 0.8];  % state transition matrix (rows sum to 1)
        rng(42); s = 1; states = zeros(1, 8);
        for k = 1 : 8, s = markov_model_next_state_gen(STM, s); states(k) = s; end
        states  % 1 2 2 2 1 1 1 1

    Python:

    >>> import numpy as np
    >>> from oset.generic.random import rng
    >>> from oset.generic.machine_learning import markov_model_next_state_gen
    >>> STM = np.array([[0.9, 0.1], [0.2, 0.8]])  # state transition matrix (rows sum to 1)
    >>> rng(42)
    >>> s, states = 0, []
    >>> for _ in range(8):
    ...     s = markov_model_next_state_gen(STM, s)
    ...     states.append(int(s))
    >>> states
    [0, 1, 1, 1, 0, 0, 0, 0]
    """
    _compat.rng(seed)
