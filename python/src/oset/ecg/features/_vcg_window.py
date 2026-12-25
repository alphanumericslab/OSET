"""
_vcg_window - Private helpers of the VCG window measures (vcg_max_vector, vcg_mean_vector,
vcg_mean_spatial_velocity, vcg_rotation_index): the check of a window and the knots of a window.

    vcg = _check(vcg, start, stop)
    knots = window_knots(start, stop)

`start` and `stop` are (fractional) 0-based sample indices, e.g. the QRS onset and offset from delineation. The
loop is read as a straight line between samples, so a window measure integrates or follows the loop over the knots
`start`, every whole sample strictly inside the window, and `stop`; the loop at the fractional edges is obtained by
linear interpolation (vcg_at). The vector of a loop at a fractional sample index is the public
oset.ecg.features.vcg_at; it is re-exported here under its former path, oset.ecg.features._vcg_window.vcg_at (the
same object), which ecg-diagnosis imports. MATLAB twins: private/vcg_window_check.m and private/vcg_window_knots.m.

Revision History:
    2026: First release (ecg-diagnosis project); split from vcg_window_vectors when moved to OSET
    2026: vcg_at made public (oset.ecg.features.vcg_at), re-exported here
    2026: Any vector (row or column) is one lead in both languages: a k x 1 array is one lead of k samples
        (Python read it as k leads of one sample); matrices stay leads x samples

Authors:
    Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import math

# Former path of the public function, kept (re-export: the same object). _as_leads is defined in vcg_at (which
# this module imports) to avoid a circular import, and re-exported here for the window measures.
from oset.ecg.features.vcg_at import _as_leads, vcg_at  # noqa: F401


# The loop as a 2-D float array, leads x samples, after checking that the window [start, stop]
# lies on the loop (0..n-1) and is in time order; a zero-length window is allowed. Raises
# ValueError otherwise. Any vector (1-D, 1 x n or n x 1) is one lead (1 x n), as in MATLAB;
# a matrix (k x n, k > 1 and n > 1) is read as leads x samples and never transposed.
def _check(vcg, start, stop):
    vcg = _as_leads(vcg)
    if start < 0 or stop > vcg.shape[1] - 1 or stop < start:
        raise ValueError(f"window {start}..{stop} is not inside the loop (0..{vcg.shape[1] - 1})")
    return vcg


def window_knots(start, stop):
    """`start`, every whole sample index strictly between, `stop`.

    The knots at which the piecewise-linear loop changes direction inside the window,
    plus the two (possibly fractional) window edges.
    """
    inner = list(range(math.floor(start) + 1, math.ceil(stop)))
    return [float(start)] + [float(k) for k in inner] + [float(stop)]
