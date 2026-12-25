"""
sqi_hr_dynamics - Heart-rate dynamics SQI: lag-1 correlation of the RR intervals
(overall and over a moving window of beats).

TODO (to review, 2026 migration): under development; sd1/sd2 (presumably the Poincare
plot SD1/SD2) are not implemented in the MATLAB original and are returned as None.

Revision History:
    2026: Python implementation (mirrors the unfinished MATLAB version)

Authors:
    Reza Sameni

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import movmean, mround


def sqi_hr_dynamics(peak_indexes, fs, wlen):
    """Return rho, mov_rho, sd1 (None), sd2 (None), rr."""
    rr = np.diff(np.asarray(peak_indexes, dtype=float).ravel()) / fs
    h = int(mround(wlen / 2))
    d = rr - np.median(rr)
    a1 = movmean(d[:-1] ** 2, [h, h])
    a2 = movmean(d[1:] ** 2, [h, h])
    c = movmean(d[:-1] * d[1:], [h, h])
    mov_rho = c / np.sqrt(a1 * a2)
    rho = np.corrcoef(d[:-1], d[1:])[0, 1]
    return rho, mov_rho, None, None, rr
