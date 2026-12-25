"""
eeg_read_bdf - Reads EEG data and header information from a BioSemi BDF file.

Licence:
    Third-party code. Copyleft by Gleb Tcheslavski, distributed with the
    ERP_Connectivity_EMG_Analysis toolbox; included in OSET with attribution and kept under its
    author's terms in third_party/eeg-read-bdf/ (see LICENSE there), apart from OSET, as the
    package oset-eeg-read-bdf (an optional extra of OSET: pip install ./third_party/eeg-read-bdf/python), called by
    oset.io.eeg_read_bdf.

Revision History:
    2026: Python port; each record is read as numSam samples per channel (the header field is
        per record), since RecDur * numSam was correct only for 1-s records
    2026: The number of records, record duration, number of channels and samples per record are
        read with their full EDF widths (8, 8, 4, 8); they were cut to 7, 3, 3 and 4 characters
        (e.g. 16384 read as 1638)
    2026: moved from oset/io/ to the package oset_eeg_read_bdf in third_party/eeg-read-bdf/ (kept
        under its author's terms, optional extra of OSET); the code is unchanged

Authors:
    Gleb Tcheslavski
    Reza Sameni, 2026: Python port and update (record length)

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import os

import numpy as np

# Electrode permutation (1-based) from the ActiveTwo cap order to the 10-20 order of _LABELS
# (65 channels, the status channel last).
_IDX = [1, 34, 5, 40, 13, 50, 21, 58, 27, 64, 7, 42, 15, 52, 23, 60, 38, 48, 31, 47, 32, 18, 55,
        10, 45, 16, 53, 8, 43, 33, 37, 30, 26, 63, 3, 36, 2, 35, 25, 62, 4, 39, 12, 49, 20, 57, 6,
        41, 9, 44, 14, 51, 17, 54, 22, 59, 19, 56, 11, 46, 24, 61, 28, 29, 65]
_LABELS = ["Fp1", "Fp2", "F3", "F4", "C3", "C4", "P3", "P4", "O1", "O2", "F7", "F8", "T7", "T8",
           "P7", "P8", "Fz", "Cz", "Pz", "Fcz", "Cpz", "Cp3", "Cp4", "Fc3", "Fc4", "Tp7", "Tp8",
           "Ft7", "Ft8", "Fpz", "Afz", "Poz", "Po3", "Po4", "Af3", "Af4", "Af7", "Af8", "Po7",
           "Po8", "F1", "F2", "C1", "C2", "P1", "P2", "F5", "F6", "Fc5", "Fc6", "C5", "C6", "Cp5",
           "Cp6", "P5", "P6", "Cp1", "Cp2", "Fc1", "Fc2", "P9", "P10", "Iz", "Oz", "Status"]
# Characters removed from the right of header fields (MATLAB deblank: whitespace and nulls).
_WS = " \t\n\r\x0b\x0c\x00"


def _text(raw: bytes) -> str:
    """Decode an ASCII header field and strip trailing blanks and nulls."""
    return raw.decode("latin-1").rstrip(_WS)


def _number(raw: bytes) -> float:
    """Parse a numeric header field; NaN if it is not a number (as MATLAB str2double)."""
    try:
        return float(_text(raw))
    except ValueError:
        return float("nan")


def eeg_read_bdf(filename, SecLoad, reshape):
    """Read EEG data and header information from a BioSemi BDF file.

    Reads the header and the first data records of a BioSemi BDF file (the 24-bit variant of
    the European Data Format, EDF). The file starts with a 256-byte fixed header (number of data
    records, record duration, number of channels), followed by 256 bytes per channel holding,
    field after field for all channels, the labels, transducers, physical dimension, physical
    and digital ranges, prefiltering and the number of samples per data record. The data follow
    as consecutive records; each record holds, channel after channel, numSam samples of every
    channel, each a signed 24-bit little-endian integer. A record lasts RecDur seconds, hence
    fs = numSam / RecDur.

    The function reads whole records from the first sample, so it returns at least SecLoad
    seconds (ceil(SecLoad / RecDur) records, at most all of them). The samples are returned as
    raw digital values; the gain maps the digital range [Dmin, Dmax] onto the physical range
    [Pmin, Pmax].

    Parameters
    ----------
    filename : str
        BDF file name.
    SecLoad : float or str
        Duration to load (s), or 'all' to load all records.
    reshape : str
        'y' reorders the channels and labels of a 65-channel BioSemi ActiveTwo recording (64 EEG
        electrodes and the status channel) into the standard 10-20 order; 'n' keeps the file
        order. 'y' requires numChan = 65.

    Returns
    -------
    data : ndarray
        EEG data, numChan x (number of records loaded * numSam), raw 24-bit digital values
        (float). Physical value = Pmin + gain * (data - Dmin), which reduces to gain * data up to
        a negligible offset for the near-symmetric ranges of BioSemi files; the status (trigger)
        channel is a bit field and is not to be scaled.
    numChan : float
        Number of channels (including the status channel).
    labels : list of str
        Channel labels (first 7 characters of each label, as in MATLAB; the 10-20 labels when
        reshape = 'y').
    txt : list of str
        Recording text, header bytes 131-184 (1-based; one element, as MATLAB's cell): the last
        38 characters of the local recording identification entered during the recording,
        followed by the start date and start time fields.
    fs : float
        Sampling frequency (Hz).
    gain : float
        Physical units per digital unit, (Pmax - Pmin) / (Dmax - Dmin).
    prefiltering : list of str
        Filters used during the recording (first channel, first 25 characters).
    ChanDim : list of str
        Physical dimension of the channels (first channel, for instance uV).

    Notes
    -----
    BDF stores fs, gain, ChanDim and prefiltering per channel; as in the MATLAB version, this
    function returns the values of the first channel only, and all channels must have the first
    channel's numSam.

    References
    ----------
    B. Kemp, A. Varri, A. C. Rosa, K. D. Nielsen, and J. Gade, "A simple format for exchange of
    digitized polygraphic recordings," Electroencephalography and Clinical Neurophysiology,
    vol. 82, no. 5, pp. 391-393, 1992.

    K. Mahalingam and E. Seraj, "Essential Motor Cortex Signal Processing: an ERP and functional
    connectivity MATLAB toolbox - User Guide, Version 1.0," arXiv:1907.02862, 2019.
    """
    if not os.path.exists(filename):
        raise FileNotFoundError(f"Specified file {filename} does not exist in MATLAB path.")
    with open(filename, "rb") as fh:
        def at(pos, n):
            fh.seek(pos)
            return fh.read(n)

        # Fixed header: user text, number of records, record duration, channels.
        txt = [_text(at(130, 54))]
        numRec = _number(at(236, 8))
        RecDur = _number(at(244, 8))
        numChan = _number(at(252, 4))
        nc = int(numChan)
        # Channel header: each field is stored for all channels in turn, so the first channel's
        # value of a field starts at byte 256 + nc * (offset of the field); labels are
        # 16-character fields.
        fh.seek(256)
        raw = fh.read(16 * nc)
        labels = [_text(raw[16 * k:16 * k + 7]) for k in range(nc)]
        if reshape == "y":
            labels = list(_LABELS)
        prefiltering = [_text(at(256 + nc * 136, 25))]
        ChanDim = [_text(at(256 + nc * 96, 5))]
        numSam = _number(at(256 + nc * 216, 8))
        fs = numSam / RecDur  # sampling frequency (Hz)
        Pmin = _number(at(256 + nc * 104, 8))
        Pmax = _number(at(256 + nc * 112, 8))
        Dmin = _number(at(256 + nc * 120, 8))
        Dmax = _number(at(256 + nc * 128, 8))
        gain = (Pmax - Pmin) / (Dmax - Dmin)  # physical units per digital unit
        if isinstance(SecLoad, str) and SecLoad == "all":
            recs = int(numRec)
        else:
            recs = int(min(np.ceil(SecLoad / RecDur), numRec))  # whole records covering SecLoad s
        # Data start after the 256-byte fixed and 256-byte-per-channel headers.
        fh.seek(256 * (nc + 1))
        n = int(numSam)  # samples of each channel in one record
        blocks = []
        for _ in range(recs):
            # One record: numSam signed 24-bit little-endian samples of each channel, channel after
            # channel; assemble the three bytes and restore the sign (two's complement).
            b = np.frombuffer(fh.read(3 * n * nc), dtype=np.uint8).reshape(-1, 3).astype(np.int32)
            v = b[:, 0] | (b[:, 1] << 8) | (b[:, 2] << 16)
            v = np.where(v >= 1 << 23, v - (1 << 24), v).astype(float)
            aux = v.reshape(nc, n)  # channel by channel
            if reshape == "y":
                aux = aux[np.asarray(_IDX) - 1]
            blocks.append(aux)
    data = np.hstack(blocks) if blocks else np.zeros((0, 0))
    return data, numChan, labels, txt, fs, gain, prefiltering, ChanDim
