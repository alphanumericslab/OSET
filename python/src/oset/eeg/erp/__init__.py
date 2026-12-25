"""Event-related potentials: trial synchronization, averaging and quantification (oset.eeg.erp).

MATLAB counterparts: matlab/tools/eeg/erp/. The functions are also available as oset.eeg.<name>.

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from .erp_extractor_rwa import erp_extractor_rwa
from .erp_quantification import erp_quantification
from .trigger_avg_erp import trigger_avg_erp
from .trigger_avg_tf_erp import trigger_avg_tf_erp
from .trigger_synch import trigger_synch

__all__ = [
    "erp_extractor_rwa",
    "erp_quantification",
    "trigger_avg_erp",
    "trigger_avg_tf_erp",
    "trigger_synch",
]
