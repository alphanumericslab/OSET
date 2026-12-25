"""Electroencephalogram (EEG) processing (oset.eeg).

Subpackages:

    artifacts     EOG and other artifact removal
    erp           Event-related potentials: trial synchronization, averaging and quantification
    phase         Instantaneous phase, frequency and amplitude (Hilbert, Z-PPP and TFP methods) and phase features
    connectivity  Functional connectivity: phase locking value and coherence
    modeling      Synthetic EEG

Every function is also available directly in oset.eeg (e.g. oset.eeg.eog_canceller_nsca).
MATLAB counterparts: matlab/tools/eeg/.

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from . import artifacts, connectivity, erp, modeling, phase
from .artifacts import (
    eog_canceller_nsca,
)
from .connectivity import (
    plv_phase_seq,
    plv_raw_sig,
    pw_coherence,
    pw_plv,
    tc_plv,
)
from .erp import (
    erp_extractor_rwa,
    erp_quantification,
    trigger_avg_erp,
    trigger_avg_tf_erp,
    trigger_synch,
)
from .modeling import (
    eeg_gen_ar,
)
from .phase import (
    phase_est,
    phase_est_tfp,
    phase_est_trad,
    phase_est_zppp,
    phase_features,
    phase_features_multi_ch,
    phase_features_single_ch,
)

__all__ = [
    "artifacts",
    "connectivity",
    "eeg_gen_ar",
    "eog_canceller_nsca",
    "erp",
    "erp_extractor_rwa",
    "erp_quantification",
    "modeling",
    "phase",
    "phase_est",
    "phase_est_tfp",
    "phase_est_trad",
    "phase_est_zppp",
    "phase_features",
    "phase_features_multi_ch",
    "phase_features_single_ch",
    "plv_phase_seq",
    "plv_raw_sig",
    "pw_coherence",
    "pw_plv",
    "tc_plv",
    "trigger_avg_erp",
    "trigger_avg_tf_erp",
    "trigger_synch",
]
