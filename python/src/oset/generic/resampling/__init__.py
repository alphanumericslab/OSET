"""Resampling, time warping and alignment of two recordings (oset.generic.resampling).

MATLAB counterparts: matlab/tools/generic/resampling/. The functions are also available as oset.generic.<name>.

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from .linear_warp import linear_warp
from .polyphase_decimate_causal import polyphase_decimate_causal
from .resample_sliding_median import resample_sliding_median
from .signal_align_xcorr import signal_align_xcorr
from .signal_offset_image_xcorr import signal_offset_image_xcorr
from .warping_transform import warping_transform

__all__ = [
    "linear_warp",
    "polyphase_decimate_causal",
    "resample_sliding_median",
    "signal_align_xcorr",
    "signal_offset_image_xcorr",
    "warping_transform",
]
