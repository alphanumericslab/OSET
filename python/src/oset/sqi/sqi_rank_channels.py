"""
sqi_rank_channels - Channel ranking by a weighted vote between several signal quality indexes.

Each entry of the list sqis names a signal quality index (SQI) function and how to read it. The
function is called on the channels x samples matrix x (followed by the extra arguments of the
entry) and its first output is the index of every channel. For each entry, the channels get a
rank from 1 (best) to the number of channels:
  - by default, by sorting the index: decreasing order when a higher index is better ('higher'),
    increasing order when a lower index is better ('lower'). Equal indexes keep the channel order
    (the lower channel number gets the better rank) and NaN indexes are ranked last;
  - with a hard threshold (a pass/fail test): rank 1 for every channel that passes and
    rank = number of channels for every channel that fails, i.e. whose index is above the
    threshold (threshold_side 'above') or below it ('below'), the comparison being strict; a NaN
    index fails. The direction 'better' is not used in this case.
The score of a channel is the weighted mean of its ranks minus one,
    score = sum_k w_k (rank_k - 1) / sum_k w_k,
from 0 (ranked first by every index) to channels - 1, and the channels are ranked by increasing
score (equal scores keep the channel order). The weights only matter relative to each other.

Method and origin: the weighted vote between the ranks of several channel indexes (saturation,
fetal-band energy, power fluctuations, negentropy, zero crossings, ...) was introduced for the
selection of fetal ECG channels in ECGChannelRanking (Sameni, 2008, MATLAB), with a fixed list of
indexes and weights; this function takes the list and the weights as inputs.

Revision History:
    2026: First release (generalizes ECGChannelRanking, 2008)

Authors:
    Reza Sameni, 2008-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numbers

import numpy as np


def _resolve_function(name, k):
    """Callable of an SQI entry, from a callable or a function name of oset.sqi."""
    if callable(name):
        return name, getattr(name, "__name__", repr(name))
    if isinstance(name, str):
        import oset.sqi as sqi_module  # imported here: this module is part of oset.sqi

        fn = getattr(sqi_module, name, None)
        if not callable(fn):
            raise ValueError(f"SQI entry {k + 1}: unknown function '{name}'.")  # noqa: TRY004 (an unknown name)
        return fn, name
    raise ValueError(f"SQI entry {k + 1}: name must be a function name or a callable.")


def _is_real_scalar(v):
    return isinstance(v, numbers.Real) or (isinstance(v, np.ndarray) and v.size == 1
                                           and np.isrealobj(v) and v.dtype.kind in "biuf")


def sqi_rank_channels(x, sqis):
    """Rank the channels of x by a weighted vote between several signal quality indexes.

    Parameters
    ----------
    x : array_like
        Multichannel signal (channels x samples), in any amplitude unit (the unit expected by the
        SQI functions of the list); a vector is one channel (any orientation).
    sqis : list of dict
        One dict per index, with the keys:
        name : str or callable
            SQI function, by name (a function of oset.sqi, e.g. 'sqi_negentropy') or as a
            callable, called as name(x, *args); its first output (or its only output) is the index
            of each channel (channels values, in the unit of that SQI).
        args : list or tuple, optional
            Extra arguments passed after x (in the units of that SQI function, e.g. a window
            length in samples); a 1-D numeric array is taken as a list of numeric arguments.
            Default: none.
        weight : float
            Weight of the index in the vote (positive).
        better : {'higher', 'lower'}
            Direction of a better index (not used, and may be None or absent, for an entry with a
            threshold).
        threshold : float, optional
            Hard threshold of a pass/fail test, in the unit of the index (None: rank by sorting).
            Default: None.
        threshold_side : {'above', 'below'}
            Side of the threshold on which a channel fails (required with a threshold).

    Returns
    -------
    ranking : ndarray of int
        0-based channel numbers from best to worst (channels,).
    score : ndarray
        Score of each channel, in the channel order (channels,; dimensionless, from 0 for the best
        possible channel to channels - 1).
    details : dict
        'index': index of each channel (channels x entries, column k in the unit of the SQI of
        entry k); 'rank': rank of each channel for each entry (channels x entries, 1 = best, as
        in MATLAB: ranks are positions, not channel numbers).

    Examples
    --------
    The indexes and weights of ECGChannelRanking (2008), without its saturation test, for a signal
    x (channels x samples) sampled at fs Hz (fs in Hz; windows of 0.2 s and 3 s, in samples):

    >>> sqis = [
    ...     {"name": "sqi_fetal_band_energy", "args": [fs], "weight": 2, "better": "higher"},
    ...     {"name": "sqi_power_fluctuation", "args": [0.2 * fs], "weight": 1, "better": "higher"},
    ...     {"name": "sqi_power_fluctuation", "args": [3 * fs], "weight": 0.5, "better": "lower"},
    ...     {"name": "sqi_negentropy", "weight": 0.5, "better": "higher"},
    ...     {"name": "sqi_zero_crossing", "weight": 0.5, "better": "lower"},
    ... ]
    >>> ranking, score, details = sqi_rank_channels(x, sqis)

    A hard threshold entry: channels with more than 30% of samples above 0.95 times their maximum
    get the worst rank:

    >>> sqis.append({"name": lambda x: sqi_level_crossing(x, 0.95 * x.max(axis=1), x.max(axis=1)),
    ...              "weight": 1, "threshold": 30, "threshold_side": "above"})
    """
    x = np.asarray(x)
    if x.ndim <= 1 or (x.ndim == 2 and x.shape[1] == 1):
        x = x.reshape(1, -1)  # a vector (row or column) is one channel
    if isinstance(sqis, dict):
        sqis = [sqis]
    if not isinstance(sqis, (list, tuple)) or len(sqis) == 0:
        raise ValueError("sqis must be a non-empty list of SQI entries (dicts).")
    n_ch = x.shape[0]
    n_sqi = len(sqis)
    index = np.zeros((n_ch, n_sqi))
    rank = np.zeros((n_ch, n_sqi))
    weight = np.zeros(n_sqi)
    for k, s in enumerate(sqis):
        if not isinstance(s, dict):
            raise ValueError(f"SQI entry {k + 1}: each entry must be a dict.")  # noqa: TRY004 (input validation, as the other checks)
        for key in ("name", "weight"):
            if key not in s:
                raise ValueError(f"Every SQI entry needs the key '{key}'.")
        fn, label = _resolve_function(s["name"], k)
        args = s.get("args")
        if args is None:
            args = []
        elif isinstance(args, np.ndarray):
            args = list(np.ravel(args))  # a numeric array is a list of numeric arguments
        elif not isinstance(args, (list, tuple)):
            raise ValueError(f"SQI entry {k + 1} ({label}): args must be a list or a tuple.")
        w = s["weight"]
        if not (_is_real_scalar(w) and not isinstance(w, bool) and np.isfinite(float(w))
                and float(w) > 0):
            raise ValueError(f"SQI entry {k + 1} ({label}): weight must be a positive finite scalar.")
        weight[k] = float(w)
        threshold = s.get("threshold")
        if isinstance(threshold, np.ndarray) and threshold.size == 0:
            threshold = None
        if threshold is not None:
            if not (_is_real_scalar(threshold) and not np.isnan(float(threshold))):
                raise ValueError(f"SQI entry {k + 1} ({label}): threshold must be a real scalar.")
            threshold = float(threshold)
            side = s.get("threshold_side")
            if side not in ("above", "below"):
                raise ValueError(f"SQI entry {k + 1} ({label}): threshold_side must be 'above' or "
                                 "'below'.")
        else:
            better = s.get("better")
            if better not in ("higher", "lower"):
                raise ValueError(f"SQI entry {k + 1} ({label}): better must be 'higher' or 'lower'.")

        # Index of each channel: first output of the SQI function
        out = fn(x, *args)
        ind = out[0] if isinstance(out, tuple) else out
        ind = np.asarray(ind, dtype=float).ravel()
        if ind.size != n_ch:
            raise ValueError(f"SQI entry {k + 1} ({label}) returned {ind.size} values for "
                             f"{n_ch} channels.")
        index[:, k] = ind

        if threshold is not None:
            # Pass/fail test: rank 1, or the worst rank for the channels that fail (NaN fails)
            with np.errstate(invalid="ignore"):
                fail = (ind > threshold) if side == "above" else (ind < threshold)
            fail |= np.isnan(ind)
            rank[:, k] = np.where(fail, n_ch, 1)
        else:
            # Rank by sorting (stable: equal indexes keep the channel order; NaN last)
            nan = np.isnan(ind)
            key = np.where(nan, 0.0, -ind if better == "higher" else ind)
            order = np.lexsort((key, nan))
            rank[order, k] = np.arange(1, n_ch + 1)

    # Weighted vote: weighted mean of the ranks minus one, summed entry by entry in the order of the
    # list (as in MATLAB); equal scores keep the channel order
    score = np.zeros(n_ch)
    for k in range(n_sqi):
        score = score + weight[k] * (rank[:, k] - 1)
    score = score / sum(weight.tolist())
    ranking = np.argsort(score, kind="stable")
    return ranking, score, {"index": index, "rank": rank}
