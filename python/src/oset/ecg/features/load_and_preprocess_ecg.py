"""
load_and_preprocess_ecg - Read an ECG record (WFDB, or an OSET MAT-file record) in microvolts and
order its leads for feature extraction.

Revision History:
    2026: First release (MATLAB)
    2026: Python port of the MATLAB version
    2026: The record is read with WFDB-x (wfdbx.read_record, package wfdb-x); same samples,
        units, gains and lead names, except that an uncalibrated signal (gain 0) is refused
        instead of scaled with the default gain 200
    2026: Also reads an OSET MAT-file record (data, fs, channel_names, units, and adc_gain and
        adc_zero for integer samples), as the sample records of datasets/sample-data; WFDB
        records are read as before
    2026: WFDB-x is an optional dependency (pip install wfdb-x); without it an ImportError
        with the install command is raised
    2026-12-24: The stored type and calibration of an OSET MAT-file record are checked before
        any conversion: integer samples need adc_gain (finite, nonzero, one value or one per
        channel); adc_zero is optional (0 when absent) and finite; floating-point samples without
        adc_gain are physical values, kept as they are; fs is a finite positive scalar
    2026 (v5.1.0): A lead requested twice in lead_list, and a requested lead that names more
        than one channel of the record (names compared case-insensitively), raise a ValueError
        (the first matching channel was taken, and a repeated name copied one channel twice)

Authors:
    Seyedeh Somayyeh Mousavi, Reza Sameni, 2026
    Reza Sameni, 2026: update

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import os

import numpy as np

from oset._optional import require_wfdbx


def _calibration(rec, key, n, base_name, nonzero):
    """The values of the calibration variable `key` (adc_gain or adc_zero) of an OSET record, one per channel:
    real, finite (and nonzero if `nonzero`), one value for every channel or one per channel."""
    v = np.asarray(rec[key])
    what = "finite and nonzero" if nonzero else "finite"
    if not (np.issubdtype(v.dtype, np.integer) or np.issubdtype(v.dtype, np.floating)) or v.size not in (1, n):
        raise ValueError(f"Record {base_name}: {key} must be real, {what}, one value or one per channel "
                         f"({n} channels), not {v.size} values")
    v = v.astype(float).ravel()
    if not np.all(np.isfinite(v)) or (nonzero and np.any(v == 0)):
        raise ValueError(f"Record {base_name}: {key} must be real, {what}, one value or one per channel "
                         f"({n} channels)")
    return np.full(n, v[0]) if v.size == 1 else v


def _read_oset_record(path, base_name):
    """(physical samples, channels x samples; fs in Hz; units; gains; channel names) of an OSET
    MAT-file record (variables data, fs, channel_names, units and, for integer samples, adc_gain
    and the optional adc_zero). The stored type and the metadata are checked before any conversion."""
    import scipy.io as sio

    rec = sio.loadmat(path)
    missing = [k for k in ("data", "fs", "channel_names", "units") if k not in rec]
    if missing:
        raise ValueError(f"Record {base_name} is not a WFDB record (no header) and lacks the "
                         f"OSET record variables {missing}")
    raw = np.asarray(rec["data"])
    integer = np.issubdtype(raw.dtype, np.integer)
    if raw.ndim != 2 or not (integer or np.issubdtype(raw.dtype, np.floating)):
        raise ValueError(f"Record {base_name}: data must be a real integer or floating-point matrix "
                         f"(channels x samples)")
    n = raw.shape[0]
    fs = np.asarray(rec["fs"])
    if fs.size != 1 or not (np.issubdtype(fs.dtype, np.integer) or np.issubdtype(fs.dtype, np.floating)) or \
            not np.isfinite(float(fs.ravel()[0])) or float(fs.ravel()[0]) <= 0:
        raise ValueError(f"Record {base_name}: fs must be a finite positive scalar (Hz)")
    names = str(rec["channel_names"].ravel()[0]).split(",")
    units = str(rec["units"].ravel()[0]).split(",")
    if len(units) == 1:
        units = units * n  # one unit for every channel
    if len(names) != n or len(units) != n:
        raise ValueError(f"channel_names and units of record {base_name} must name its {n} channels")
    if "adc_gain" in rec:  # ADC samples: physical value = (data - adc_zero) ./ adc_gain, adc_zero 0 when absent
        gains = _calibration(rec, "adc_gain", n, base_name, nonzero=True)
        zeros = _calibration(rec, "adc_zero", n, base_name, nonzero=False) if "adc_zero" in rec else np.zeros(n)
        data = (raw.astype(float) - zeros[:, None]) / gains[:, None]
    elif integer:  # integer samples are ADC counts: never taken as physical values
        raise ValueError(f"Record {base_name}: integer samples (ADC counts) need adc_gain "
                         f"(physical value = (data - adc_zero) / adc_gain)")
    elif "adc_zero" in rec:
        raise ValueError(f"Record {base_name}: adc_zero is given without adc_gain")
    else:  # floating-point samples in physical units, kept as they are
        data = raw.astype(float)
        gains = np.ones(n)
    return data, float(fs.ravel()[0]), units, list(gains), names


def load_and_preprocess_ecg(file_entry, lead_list):
    """Read an ECG record in microvolts and order its leads for feature extraction.

    Two record formats are read:

    - a WFDB record (header and signal files in the same folder; ``file_entry`` names the
      header or the signal file), read in physical units with WFDB-x (invalid samples are NaN);
    - an OSET MAT-file record, as the sample records of datasets/sample-data (a .mat file
      without a WFDB header of the same name next to it), with the variables ``data``
      (channels x samples), ``fs`` (Hz), ``channel_names`` and ``units`` (comma-separated, one
      entry per channel, or one unit for all) and, for ADC samples, ``adc_gain`` and
      ``adc_zero``: physical value = (data - adc_zero) / adc_gain. The units are required
      (never assumed). The stored type is checked before any conversion: integer samples are
      ADC counts and need ``adc_gain`` (finite, nonzero, one value for all channels or one per
      channel); ``adc_zero`` is optional, 0 when absent (finite, one value or one per channel);
      floating-point samples without ``adc_gain`` are physical values and are kept as they are
      (an ``adc_zero`` without ``adc_gain`` is an error); ``fs`` is a finite positive scalar
      (Hz, not necessarily an integer).

    Each channel is converted to microvolts (from mV or uV, the only units accepted); all
    channels must share the same unit and gain, as expected for a standard 12-lead record. The
    channels are then reordered to the order of ``lead_list`` (lead names compared
    case-insensitively), so the feature extractors always see the leads in the same row order.
    Every requested lead must name exactly one channel of the record, and be requested once.

    Parameters
    ----------
    file_entry : str or dict
        Path of the record's signal or header file (e.g. 'folder/rec001.hea' for a WFDB
        record, 'datasets/sample-data/ecg_0006.mat' for an OSET record), or a dict with the
        keys 'name' and 'folder' (one element of a MATLAB dir() listing).
    lead_list : list of str
        Expected lead names (case insensitive, each given once); the channels are reordered to
        this order.

    Returns
    -------
    data : ndarray
        ECG (leads x samples) in microvolts, in the order of ``lead_list``.
    fs : float
        Sampling frequency (Hz).
    base_name : str
        Record name (file name without extension).

    Raises
    ------
    ValueError
        Unknown units (other than mV and uV), inconsistent units or gains, missing leads, a
        lead given twice in ``lead_list``, a requested lead that names more than one channel
        of the record (e.g. 'AVR' and 'aVR', equal case-insensitively), or a
        MAT-file without a WFDB header that lacks the OSET record variables (data, fs,
        channel_names, units) or whose data, fs, adc_gain or adc_zero are invalid (integer data
        without adc_gain, a zero or non-finite gain, a gain or zero vector whose length is
        neither 1 nor the number of channels, a non-positive or non-finite fs). WFDB-x refuses an uncalibrated signal (gain 0) in physical units.
    OSError
        The header or the signal file cannot be read.
    ImportError
        A WFDB record is read and WFDB-x is not installed (pip install wfdb-x).

    Notes
    -----
    WFDB records are read with WFDB-x (https://wfdb-x.org, PyPI package ``wfdb-x``), an optional
    dependency of OSET (pip install wfdb-x), imported only when a WFDB record is read; OSET
    MAT-file records are read without it.

    Examples
    --------
    The PTB-XL sample record of OSET (12 leads, 500 Hz, in mV), leads in the standard order:

    >>> leads = ["I", "II", "III", "aVR", "aVL", "aVF", "V1", "V2", "V3", "V4", "V5", "V6"]
    >>> data, fs, name = load_and_preprocess_ecg("datasets/sample-data/ecg_0006.mat", leads)  # doctest: +SKIP

    A WFDB record of a PhysioNet challenge folder:

    >>> data, fs, name = load_and_preprocess_ecg("data/rec001.hea", leads)  # doctest: +SKIP
    """
    if isinstance(file_entry, dict):
        name, folder = file_entry["name"], file_entry["folder"]
    else:
        folder, name = os.path.split(os.fspath(file_entry))
    base_name, ext = os.path.splitext(name)
    # absolute path: a relative name would be read from WFDB-x's input directory, if one is set
    record = os.path.abspath(os.path.join(folder, base_name))
    if ext.lower() == ".mat" and not os.path.isfile(record + ".hea"):
        # OSET MAT-file record (no WFDB header next to it)
        data, fs, units, gains, descriptions = _read_oset_record(record + ext, base_name)
    else:
        read_record = require_wfdbx("load_and_preprocess_ecg").read_record  # WFDB-x record reader

        rec = read_record(record, physical=True)  # physical units, invalid samples NaN
        fs = float(rec.fs)
        units = ["" if u is None else u for u in rec.units]
        gains = list(rec.gains)
        descriptions = list(rec.names)
        data = np.array(rec.signals, dtype=float).T  # channels x samples
    # Convert every channel to microvolts
    for h in range(data.shape[0]):
        unit = str(units[h]).lower()
        if unit == "mv":
            ratio = 1000
        elif unit == "uv":
            ratio = 1
        else:
            raise ValueError(f"Unknown unit in signal {base_name} (channel {h + 1}): '{units[h]}'")
        data[h] = ratio * data[h]
    # All channels must share one unit and gain
    if not all(u == units[0] for u in units) or not all(g == gains[0] for g in gains):
        raise ValueError(f"Units or gains are not consistent in file: {base_name}")
    # Reorder the channels to lead_list (case-insensitive lead names)
    lower = [str(d).lower() for d in descriptions]
    wanted = [str(n).lower() for n in lead_list]
    # Every requested lead once, and naming one channel only (never the first of several)
    twice = sorted({w for w in wanted if wanted.count(w) > 1})
    if twice:
        raise ValueError(f"A lead is given twice in lead_list ({', '.join(twice)}): {base_name}")
    ambiguous = sorted({w for w in wanted if lower.count(w) > 1})
    if ambiguous:
        raise ValueError(f"More than one channel is named {', '.join(ambiguous)} (case-insensitive) in: {base_name}")
    if lower != wanted:
        if any(w not in lower for w in wanted):
            raise ValueError(f"Mismatch in channel order or missing leads in: {base_name}")
        data = data[[lower.index(w) for w in wanted]]
    return data, float(fs), base_name
