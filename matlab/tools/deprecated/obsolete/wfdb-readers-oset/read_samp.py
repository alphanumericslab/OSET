"""
read_samp - Reads a WFDB record (.hea and signal file) without the WFDB library.
Supported formats: 8, 16, 24, 32, 80 and 212, with an optional byte offset ('16+24').

See https://physionet.org/physiotools/wag/signal-5.htm

Revision History:
    2025: First release
    2025: Export of the sampling frequency (fs)
    2026: WFDB default baseline (ADC zero) and gain (200) when missing
    2026: Python implementation
    2026: The signal file named in the header is read (e.g. the record.mat files of the
        PhysioNet challenges, format '16+24'), with the byte offset of the format field
    2026: Returns channels x samples (was samples x channels); format-24 invalid-sample
        code -2^23 (was -2^22)
    2026: Format 212 with an odd total number of samples: the last sample (stored in two
        bytes) is decoded (it raised a reshape error). A missing ADC zero is 0 (the samples
        were NaN).

Authors:
    Qiao Li, Reza Sameni, 2025

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import os

import numpy as np

from oset.io.wfdb_desc import wfdb_desc

_DTYPES = {"8": "i1", "16": "<i2", "80": "u1", "212": "u1", "24": "u1", "32": "<i4"}


def read_samp(record):
    """Read a WFDB record and convert it to physical units.

    Parameters
    ----------
    record : str or path-like
        Record name (path without extension); record.hea and the signal file it names
        (usually record.dat) must exist.

    Returns
    -------
    data : ndarray or None
        Signals in physical units (channels x samples), None for unsupported formats.
    fs : float
        Sampling frequency (also returned for an unsupported format, as in MATLAB).
    """
    info = wfdb_desc(record)
    ch = int(info[0]["channels"])
    n = int(info[0]["LengthSamples"])
    fmt, _, offset = str(info[0]["Format"]).partition("+")
    if fmt not in _DTYPES:
        print("Data format currently unsupported. Exit.")
        return None, info[0]["SamplingFrequency"]
    signal_file = os.path.join(os.path.dirname(os.fspath(record)), info[0]["File"]) \
        if info[0].get("File") else f"{record}.dat"
    raw = np.fromfile(signal_file, dtype=np.dtype(_DTYPES[fmt]), offset=int(offset or 0))
    if fmt == "212":
        b = raw[:int(np.floor(ch * n * 1.5 + 0.5))].astype(np.int32)
        if len(b) % 3:  # odd number of samples: the last one takes two bytes
            b = np.concatenate([b, np.zeros(3 - len(b) % 3, dtype=np.int32)])
        b = b.reshape(-1, 3)
        s = np.empty(2 * len(b), dtype=np.int32)
        s[0::2] = ((b[:, 1] & 0x0F) << 8) | b[:, 0]
        s[1::2] = ((b[:, 1] & 0xF0) << 4) | b[:, 2]
        s[s > 2047] -= 4096
        data = s[:ch * n].reshape((ch, n), order="F").astype(float)
    elif fmt == "24":
        b = raw[:ch * n * 3].astype(np.int32).reshape(-1, 3)
        s = b[:, 0] | (b[:, 1] << 8) | (b[:, 2] << 16)
        s[s >= 1 << 23] -= 1 << 24
        data = s.reshape((ch, n), order="F").astype(float)
    else:
        m = min(raw.size, ch * n) // ch * ch
        data = raw[:m].reshape((ch, m // ch), order="F").astype(float)
        if fmt == "8":
            data = np.cumsum(data, axis=1) + np.array(
                [info[i]["InitialValue"] for i in range(ch)])[:, None]
        elif fmt == "80":
            data -= 128
    nan_code = {"16": -2.0**15, "24": -2.0**23, "32": -2.0**31}.get(fmt)
    if nan_code is not None:
        data[data == nan_code] = np.nan
    for i in range(ch):
        baseline = info[i]["Baseline"]
        if np.isnan(baseline):  # WFDB: a missing baseline equals the ADC zero
            baseline = info[i]["AdcZero"]
        if np.isnan(baseline):  # WFDB: a missing ADC zero is 0
            baseline = 0.0
        gain = info[i]["Gain"]
        if np.isnan(gain) or gain == 0:  # WFDB: a missing or zero gain defaults to 200
            gain = 200.0
        data[i] = (data[i] - baseline) / gain
    return data, info[0]["SamplingFrequency"]
