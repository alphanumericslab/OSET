"""
load_mat_v4 - Reads the first matrix of a MATLAB Level 4 MAT-file.

Revision History:
    2023: First release (MATLAB)
    2026: Python port; the name's terminating null is skipped before the data (the data read
        was misaligned by one byte)
    2026: The header is read little endian and, if its MOPT is invalid, big endian; big-endian
        files (M = 1) are read correctly

Authors:
    Reza Sameni, 2023-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

# numpy type of the data type code P of the MOPT header field (double, single, int32, int16,
# uint16, uint8).
_TYPES = {0: "f8", 1: "f4", 2: "i4", 3: "i2", 4: "u2", 5: "u1"}


def _valid_mopt(mopt):
    """True for a valid level 4 type code: MOPT <= 4052 and its byte-order digit M is 0 or 1."""
    return mopt <= 4052 and (mopt // 1000) % 10 in (0, 1)


def load_mat_v4(filename):
    """Read the first matrix of a MATLAB Level 4 MAT-file without scipy.io.loadmat.

    Parses the level 4 MAT-file format directly, e.g. for ECG records distributed as v4
    MAT-files (PhysioNet/WFDB-style .mat signals and the OSET sample data). A level 4 file is a
    sequence of matrices, each with a 20-byte header of five 32-bit integers: the type code
    MOPT, the number of rows, the number of columns, the imaginary flag and the name length
    (including the terminating null). The name follows, then the real part of the matrix in
    column-major order and, if the imaginary flag is set, the imaginary part. The decimal digits
    of MOPT give the byte order M (0: little endian, 1: big endian), the stored data type P
    (0: double, 1: single, 2: int32, 3: int16, 4: uint16, 5: uint8) and the matrix type T. Only
    the first matrix of the file is read.

    Parameters
    ----------
    filename : str or path-like
        Name of the MAT-file (level 4 format).

    Returns
    -------
    data : ndarray
        Matrix stored in the file, mrows x ncols, float64 (complex if the file holds an
        imaginary part).
    name : str
        Name of the matrix.
    T : int
        Matrix type code of the header (0: full numeric, 1: text, 2: sparse). Text matrices are
        returned as character codes and sparse matrices as their stored [row, column, value]
        triplets.

    Notes
    -----
    The 20-byte header is first read little endian. If its MOPT is not a valid type code
    (MOPT > 4052 or byte-order digit M not 0 or 1), the header is read again big endian, and the
    byte order of the header that gives a valid MOPT is used for the whole file (name and data),
    so both little-endian (M = 0) and big-endian (M = 1) files are read.

    References
    ----------
    The MathWorks, "MAT-File Format," Level 4 MAT-file matrix header format, pp. 1-25 to 1-28:
    https://www.mathworks.com/help/pdf_doc/matlab/matfile_format.pdf

    Examples
    --------
    >>> data, name, T = load_mat_v4("ecg_0001.mat")  # doctest: +SKIP
    """
    with open(filename, "rb") as fh:
        # Matrix header: MOPT, rows, columns, imaginary flag, name length, read little endian;
        # an invalid MOPT means a big-endian header.
        raw = fh.read(20)
        order = "<"
        header = np.frombuffer(raw, order + "u4")
        if not _valid_mopt(int(header[0])):
            order = ">"
            header = np.frombuffer(raw, order + "u4")
            if not _valid_mopt(int(header[0])):
                raise ValueError("Unsupported byte order.")
        mopt = int(header[0])
        # Decimal digits of MOPT = 1000*M + 100*O + 10*P + T (M, the numeric format, is checked
        # by _valid_mopt; the file is read in the byte order of its header).
        P, T = (mopt // 10) % 10, mopt % 10
        mrows, ncols, imagf, namelen = (int(v) for v in header[1:])
        # Matrix name: namelen bytes including the terminating null.
        name = fh.read(namelen - 1).decode("latin-1")
        fh.read(1)  # skip the terminating null so the data read starts aligned
        if P not in _TYPES:
            raise ValueError("Unsupported data type.")
        dt = np.dtype(order + _TYPES[P])
        # Real (then imaginary) part, column-major, in the stored type and byte order.
        n = mrows * ncols
        real = np.frombuffer(fh.read(n * dt.itemsize), dt).astype(float)
        data = real.reshape((mrows, ncols), order="F")
        if imagf:
            imag = np.frombuffer(fh.read(n * dt.itemsize), dt).astype(float)
            data = data + 1j * imag.reshape((mrows, ncols), order="F")
    return data, name, T
