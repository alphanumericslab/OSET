"""Parity helper mirroring tests/reference/oset_ref_modwt_roundtrip.m."""

import numpy as np

from oset._compat import imodwt, modwt


def oset_ref_modwt_roundtrip(x, level, keep_from, keep_to, wname):
    wt = modwt(x, int(level))
    rec = np.zeros_like(wt)
    rec[int(keep_from) - 1:int(keep_to)] = wt[int(keep_from) - 1:int(keep_to)]
    return imodwt(rec, wname)
