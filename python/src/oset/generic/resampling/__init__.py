"""Resampling and time warping (oset.generic.resampling).

MATLAB counterparts: matlab/tools/generic/resampling/. The functions are also available as oset.generic.<name>.

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from .linear_warp import linear_warp
from .polyphase_decimate_causal import polyphase_decimate_causal
from .warping_transform import warping_transform

__all__ = [
    "linear_warp",
    "polyphase_decimate_causal",
    "warping_transform",
]
