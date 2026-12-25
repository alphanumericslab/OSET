"""Synthetic EEG (oset.eeg.modeling).

MATLAB counterparts: matlab/tools/eeg/modeling/. The functions are also available as oset.eeg.<name>.

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from .eeg_gen_ar import eeg_gen_ar

__all__ = [
    "eeg_gen_ar",
]
