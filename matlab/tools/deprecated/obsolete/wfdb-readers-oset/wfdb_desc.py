"""
wfdb_desc - Reads and parses a WFDB header (.hea) file.

Revision History:
    2025: First release
    2026: Python implementation
    2026: Multi-word signal descriptions are kept whole (only the first word was kept)
    2026: A sampling frequency written with a counter frequency ("250/360(0)") is read as 250 (was NaN)

Authors:
    Reza Sameni, 2025

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import re

import numpy as np

_ITEMS = [("File", "s"), ("Format", "s"), ("Gains", "s"), ("AdcResolution", "d"),
          ("AdcZero", "d"), ("InitialValue", "d"), ("CheckSum", "d"), ("BlockSize", "d"),
          ("Description", "s")]


def _num(tok):
    try:
        v = float(tok)
    except ValueError:
        return np.nan
    return v if np.isfinite(v) else np.nan


def wfdb_desc(headname):
    """Parse a WFDB header.

    Parameters
    ----------
    headname : str or path-like
        Record name (without the .hea extension).

    Returns
    -------
    sig_info : list of dict
        One dict per signal with the record fields (RecordName, channels,
        SamplingFrequency, LengthSamples, time, date, StartTime), the signal
        specification fields (File, Format, Gains, AdcResolution, AdcZero,
        InitialValue, CheckSum, BlockSize, Description) and the derived Gain,
        Baseline and Units.
    """
    fname = f"{headname}.hea"
    try:
        with open(fname, encoding="latin-1") as fh:
            lines = fh.read().splitlines()
    except OSError as err:
        raise OSError(f"Cannot open {fname}: {err}") from err
    if not lines:
        raise ValueError(f"Header file {fname} is empty.")
    cc = lines[0].split()
    if len(cc) < 3:
        raise ValueError(f"Header summary line is incomplete in {fname}.")
    channels = _num(cc[1])
    common = {
        "RecordName": cc[0],
        "channels": channels if np.isfinite(channels) and channels >= 1 else 0,
        # WFDB writes the field as fs[/counter_freq[(base_counter)]]; the sampling frequency is the first part.
        "SamplingFrequency": _num(re.split(r"[/(]", cc[2])[0]),
        "LengthSamples": _num(cc[3]) if len(cc) >= 4 and not cc[3].startswith("#") else np.nan,
        "time": cc[4] if len(cc) >= 5 else "",
        "date": " ".join(cc[5:]) if len(cc) >= 6 else "",
    }
    common["StartTime"] = (f"[{common['time']} {common['date']}]"
                           if common["time"] and common["date"] else "")
    n_ch = int(common["channels"])
    info = [dict(common) for _ in range(max(n_ch, 1))]
    n_files = 0
    for line in lines[1:]:
        if line.startswith("#"):
            break
        toks = line.split()
        if not toks:
            continue
        n_files += 1
        if n_files > len(info):
            info.append(dict(common))
        rec = info[n_files - 1]
        for i, (fld, typ) in enumerate(_ITEMS):
            if i < len(toks):
                rec[fld] = _num(toks[i]) if typ == "d" else toks[i]
            else:
                rec[fld] = np.nan if typ == "d" else ""
        if len(toks) > len(_ITEMS):  # the description is the rest of the line
            rec["Description"] = " ".join(toks[len(_ITEMS) - 1:])
        gains = rec["Gains"]
        nums = re.findall(r"[+-]?\d+(?:\.\d+)?", gains)
        rec["Gain"] = float(nums[0]) if nums else np.nan
        rec["Baseline"] = float(nums[1]) if len(nums) >= 2 else np.nan
        k = gains.find("/")
        rec["Units"] = gains[k + 1:].strip() if k >= 0 else ""
    return info
