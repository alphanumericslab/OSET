"""Write a multichannel signal to an OSET binary file and read it back.

OSET provides a simple binary file format for multichannel signals (a header with the sampling
frequency and the data size, followed by the samples), written by `write_binary_signal` and read
by `read_binary_signal`. This example writes a random 5-channel signal to a temporary file, reads
it back and checks that the data and the sampling frequency are unchanged.

Python twin of matlab/examples/generic/example_binary_signal_io.m.
"""
import os
import tempfile

import numpy as np

from oset._compat import randn
from oset.io import read_binary_signal, write_binary_signal

# %% [markdown]
# ## Write, read and compare
# %%
fs = 1200.0  # sampling frequency (Hz), stored in the file header
x = randn(5, 500)
fname = os.path.join(tempfile.gettempdir(), "oset_sample_binary_file.bin")
status1, count = write_binary_signal(x, fs, fname)
xx, ffs, status2 = read_binary_signal(fname)
os.remove(fname)
same_fs = fs == ffs
same_data = np.array_equal(x, xx)
print("same_fs =", same_fs, "\nsame_data =", same_data)
