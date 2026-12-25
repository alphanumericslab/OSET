"""
read_binary_signal - Reads a multichannel signal from a binary file written by
write_binary_signal.

Revision History:
    2020: First release (MATLAB)
    2023: Renamed from deprecated version ReadBinaryFile()
    2026: Python port; a file shorter than the 24-byte header returns status -1, as in MATLAB
    2026-12-24: Status -1 also when cols is not a finite non-negative integer or the file is not
        exactly 24 + 8*rows*cols bytes long (trailing partial samples and fractional dimensions
        were accepted; a NaN cols raised an error); same in MATLAB

Authors:
    Reza Sameni, 2020-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def read_binary_signal(ifname):
    """Read a multichannel signal from a binary file written by write_binary_signal.

    Reads a multichannel signal and its sampling frequency from the simple binary format written
    by write_binary_signal, a compact, language-independent exchange format for long recordings
    (e.g. multichannel ECG or EEG) between MATLAB, Python and C/C++ code.

    The file holds a 24-byte header followed by the samples, all little endian: fs (float64),
    rows (uint64), cols (float64; stored as a double, not uint64, for compatibility with
    existing files), then rows x cols float64 samples written column-wise (MATLAB order).

    The header gives the matrix size; the file is accepted only if cols is a finite non-negative
    integer and the file is exactly 24 + 8 * rows * cols bytes long (no partial or extra bytes).

    Parameters
    ----------
    ifname : str or path-like
        Input file name (including path and extension).

    Returns
    -------
    x : ndarray or None
        Data, rows x cols as written (channels x samples by convention); None if status is
        not 0. Units as written (the file stores no amplitude unit).
    fs : float
        Sampling frequency (Hz); 0 if the file could not be opened or is shorter than 8 bytes
        (MATLAB returns an empty fs in the latter case).
    status : int
        0: read successful; -1: file size does not match the header (including a file shorter
        than the 24-byte header, trailing bytes and a cols field that is not a finite
        non-negative integer); -2: file not opened.

    Examples
    --------
    >>> import numpy as np
    >>> fs = 500.0
    >>> x = np.random.randn(2, 10 * int(fs))
    >>> write_binary_signal(x, fs, "ecg.bin")  # doctest: +SKIP
    >>> y, fs2, status = read_binary_signal("ecg.bin")  # y equals x  # doctest: +SKIP
    """
    try:
        with open(ifname, "rb") as fh:
            raw = fh.read()
    except OSError:
        return None, 0.0, -2
    if len(raw) < 24:  # shorter than the header (MATLAB: status -1)
        return None, float(np.frombuffer(raw[0:8], "<f8")[0]) if len(raw) >= 8 else 0.0, -1
    # Header: fs, rows and cols (cols stored as a double).
    fs = float(np.frombuffer(raw[0:8], "<f8")[0])
    rows = int(np.frombuffer(raw[8:16], "<u8")[0])
    cols_f = float(np.frombuffer(raw[16:24], "<f8")[0])
    # cols is checked before the integer conversion: a finite non-negative integer
    if not np.isfinite(cols_f) or cols_f < 0 or cols_f != np.floor(cols_f):
        return None, fs, -1
    cols = int(cols_f)
    # The payload must be exactly rows x cols samples; any other size flags a truncated or
    # foreign file.
    if len(raw) != 24 + 8 * rows * cols:
        return None, fs, -1
    data = np.frombuffer(raw[24:], "<f8")
    # Restore the rows x cols matrix (samples were written column-wise).
    return data.reshape((rows, cols), order="F").copy(), fs, 0
