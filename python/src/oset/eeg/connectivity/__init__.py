"""Functional connectivity: phase locking value and coherence (oset.eeg.connectivity).

MATLAB counterparts: matlab/tools/eeg/connectivity/. The functions are also available as oset.eeg.<name>.

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from .plv_phase_seq import plv_phase_seq
from .plv_raw_sig import plv_raw_sig
from .pw_coherence import pw_coherence
from .pw_plv import pw_plv
from .tc_plv import tc_plv

__all__ = [
    "plv_phase_seq",
    "plv_raw_sig",
    "pw_coherence",
    "pw_plv",
    "tc_plv",
]
