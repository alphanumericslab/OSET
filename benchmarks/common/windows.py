"""Overlap-and-discard windows, shared by every benchmark that processes a record in windows.

A record is processed in windows of ``window_s`` that overlap by ``overlap_s`` on each side; each window keeps only
the events in its core, and the cores tile the record, so every sample belongs to exactly one core and no beat is
lost at a window edge. The module is apart from the matching rules because the raw outputs depend on it: the cache
key of the raw outputs covers this module, not the scoring code.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

TAIL_FRACTION = 0.5             # fraction of a window: a remaining tail shorter than this joins the previous core


def windows(n, fs, window_s, overlap_s, lo=0, hi=None):
    """Overlap-and-discard windows over samples [lo, hi) of a record of n samples.

    Returns
    -------
    list of (start, end, core_lo, core_hi)
        The window [start, end) is processed; only events in its core [core_lo, core_hi) are kept. The cores tile
        [lo, hi) without gaps or overlaps.
    """
    hi = n if hi is None else min(hi, n)
    w, ov = round(window_s * fs), round(overlap_s * fs)
    out = []
    c = lo
    while c < hi:
        ce = hi if hi - (c + w) < w * TAIL_FRACTION else c + w     # a short tail joins the last core
        out.append((max(0, c - ov), min(n, ce + ov), c, ce))
        c = ce
    return out
