"""ECG phase: phase calculation, phase shifting and phase-domain sampling (oset.ecg.phase).

MATLAB counterparts: matlab/tools/ecg/phase/. The functions are also available as oset.ecg.<name>.

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from .ecg_phase_to_matrix import ecg_phase_to_matrix
from .find_in_phase_samples import find_in_phase_samples
from .phase2kernel import phase2kernel
from .phase_calculator import phase_calculator
from .phase_shifter import phase_shifter
from .synchronous_phase_samples import synchronous_phase_samples

__all__ = [
    "ecg_phase_to_matrix",
    "find_in_phase_samples",
    "phase2kernel",
    "phase_calculator",
    "phase_shifter",
    "synchronous_phase_samples",
]
