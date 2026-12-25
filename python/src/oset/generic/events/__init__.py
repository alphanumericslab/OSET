"""Synchronous events (beats, trials): stacking, robust weighted averaging, cancellation and SNR (oset.generic.events).

MATLAB counterparts: matlab/tools/generic/events/. The functions are also available as oset.generic.<name>.

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from .event_canceller import event_canceller
from .event_snr import event_snr
from .event_stacker import event_stacker
from .robust_weighted_average import robust_weighted_average

__all__ = [
    "event_canceller",
    "event_snr",
    "event_stacker",
    "robust_weighted_average",
]
