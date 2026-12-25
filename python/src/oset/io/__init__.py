"""Reading and writing data files (binary signals, MATLAB v4, BioSemi BDF) (oset.io).
MATLAB counterparts: matlab/tools/io/. WFDB records are read with WFDB-x (package wfdb-x, import wfdbx),
an optional dependency: pip install wfdb-x.

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from .eeg_read_bdf import eeg_read_bdf
from .load_mat_v4 import load_mat_v4
from .read_binary_signal import read_binary_signal
from .task_separator import task_separator
from .write_binary_signal import write_binary_signal

__all__ = [
    "eeg_read_bdf",
    "load_mat_v4",
    "read_binary_signal",
    "task_separator",
    "write_binary_signal",
]
