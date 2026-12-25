"""
write_binary_signal - Saves a multichannel signal as a binary file readable by
read_binary_signal.

Revision History:
    2020: First release (MATLAB)
    2023: Renamed from deprecated version MatToBinaryFileConverter()
    2026: Python port

Authors:
    Reza Sameni, 2020-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def write_binary_signal(x, fs, ofname):
    """Save a multichannel signal as a binary file readable by read_binary_signal.

    Writes a multichannel signal and its sampling frequency in a simple binary format, a
    compact, language-independent exchange format for long recordings (e.g. multichannel ECG or
    EEG) between MATLAB, Python and C/C++ code; read_binary_signal reads it back.

    The file holds a 24-byte header followed by the samples, all little endian: fs (float64),
    rows (uint64), cols (float64; stored as a double, not uint64, for compatibility with
    existing files), then rows x cols float64 samples written column-wise (MATLAB order).

    An existing file of the same name is overwritten.

    Parameters
    ----------
    x : array_like
        Data (channels x samples by convention), written as float64 with its own shape; a 1-D
        vector is written as one row. Any amplitude unit; the unit is not stored in the file.
    fs : float
        Sampling frequency (Hz).
    ofname : str or path-like
        Output file name (including path and extension).

    Returns
    -------
    status : int
        0: write successful; -2: file not opened (MATLAB also returns -1 if the file cannot be
        closed).
    count : int
        Number of 8-byte values written (3 + x.size).

    Examples
    --------
    >>> import numpy as np
    >>> fs = 500.0
    >>> x = np.random.randn(2, 10 * int(fs))
    >>> status, count = write_binary_signal(x, fs, "ecg.bin")  # doctest: +SKIP
    >>> y, fs2, _ = read_binary_signal("ecg.bin")  # y equals x  # doctest: +SKIP
    """
    x = np.atleast_2d(np.asarray(x, dtype=float))
    rows, cols = x.shape
    try:
        with open(ofname, "wb") as fh:
            # Header (fs, rows, cols), then the samples column-wise (MATLAB order).
            fh.write(np.array([fs], "<f8").tobytes())
            fh.write(np.array([rows], "<u8").tobytes())
            fh.write(np.array([cols], "<f8").tobytes())
            fh.write(x.astype("<f8").tobytes(order="F"))
    except OSError:
        return -2, 0
    return 0, 3 + x.size
