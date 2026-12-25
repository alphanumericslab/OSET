"""Sample ERP recording of the EEG examples (16 channels + trigger channel, fs = 512 Hz)."""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from oset_examples import load_sample

FS = 512


def erp_sample(seconds=None):
    """(x, target_indexes, nontarget_indexes): EEG (16 x T) and 0-based trigger samples.

    Sample ERP data provided by Dr. Marco Congedo."""
    raw = load_sample("eeg_0004")["data"]
    if seconds is not None:
        raw = raw[:, :round(seconds * FS) - 1]
    x, trigs = raw[:16], raw[16]
    return x, np.flatnonzero(trigs == 33285), np.flatnonzero(trigs == 33286)
