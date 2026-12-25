"""
_common - Shared parts of the EEG phase analysis functions (Cerebral Signal Phase Analysis toolbox).

Adapted from the Cerebral Signal Phase Analysis toolbox (Esmaeil Seraj and Reza Sameni,
2012-2017; user guide: E. Seraj, arXiv:1610.02249). Migrated into OSET in 2026: the
event-indicator code that the toolbox repeated in Phase_Features, Phase_Features_SingleCh and
Phase_Features_MultiCh is one shared function here.

Revision History:
    2026: Python port of the event-indicator code repeated in Phase_Features,
        Phase_Features_SingleCh and Phase_Features_MultiCh (MATLAB)

Authors:
    Esmaeil Seraj and Reza Sameni, 2012-2017
    Reza Sameni, 2026: Python port

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def events(PDV, th, n):
    """Phase shift, phase locking and phase resetting indicators of a phase variation sequence.

    Shared by phase_features, phase_features_single_ch and phase_features_multi_ch (the MATLAB
    functions repeat this code inline). A sample n < N-1 is a phase shift event when
    |PDV[n]| >= th; the last sample is never an event (PDV is padded there). Phase locking is the
    complement of the shift events. The resetting indicator is +/-1 and changes sign at the first
    sample of each run of shift events that follows a locked sample, i.e. wherever two
    consecutive locked samples are not adjacent. All indicators are offset by th/100 so that they
    do not overlap when plotted together.

    Parameters
    ----------
    PDV : ndarray, shape (n,)
        Phase (difference) variation (rad per sample).
    th : float
        Event threshold (rad per sample).
    n : int
        Number of samples.

    Returns
    -------
    PR : ndarray, shape (n,)
        Phase resetting indicator, +/-(1 + th/100).
    PS : ndarray, shape (n,)
        Phase shift events, 1 + th/100 at events, else 0.
    PL : ndarray, shape (n,)
        Phase locking indicator, 1 + th/100 where PS is 0, else th/100.
    """
    # Shift events where the variation reaches the threshold (the padded last sample excluded)
    PS = np.zeros(n)
    big = (PDV[:n - 1] >= th) | (PDV[:n - 1] <= -th)
    PS[:n - 1][big] = 1 + th / 100
    PL = (PS == 0).astype(float)
    # Resetting indicator: flip the sign from each gap between consecutive locked samples onwards
    PR = np.ones(n) + th / 100
    ind = np.flatnonzero(PL != 0)
    for c in range(len(ind) - 1):
        if ind[c + 1] != ind[c] + 1:
            PR[ind[c] + 1:] = -PR[ind[c] + 1:]
    return PR, PS, PL + th / 100
