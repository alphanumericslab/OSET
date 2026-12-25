"""Quantization: data scaling, saturation and quantization, approximate quantizer, binary representation and rounding (oset.generic.quantization).

MATLAB counterparts: matlab/tools/generic/quantization/. The functions are also available as oset.generic.<name>.

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from .approximate_quantizer import approximate_quantizer
from .data_scaling_quantization import data_scaling_quantization
from .double_to_binary import double_to_binary
from .mround import mround

__all__ = [
    "approximate_quantizer",
    "data_scaling_quantization",
    "double_to_binary",
    "mround",
]
