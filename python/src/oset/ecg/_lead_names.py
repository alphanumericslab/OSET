"""
_lead_names - The standard spelling of ECG lead names, shared by the 12-lead delineation and the 12-lead detectors.
Not part of the public API.

A lead name is matched case-insensitively with everything but letters and digits removed, so the spellings of the
datasets map to one name: PTB-XL's AVR, AVL, AVF, "aVR" or "a-VR", the MIT-BIH monitoring lead "MLII", "V4r", the
European "DI"-"DIII" and "lead 1"-"lead 3". A name that is not a known lead is kept as given, so non-ECG channels
(e.g. "RESP") pass through unchanged.

A leading minus sign (ASCII "-" or the Unicode minus sign U+2212) marks an inverted lead ("-aVR"): such a name is
rejected with a ValueError instead of losing its sign with the punctuation (the samples are not negated here, so
the label would otherwise contradict the signal). Negate the samples and pass the plain name ("aVR"). Internal
hyphens ("a-VR", "D-III") are punctuation as before.

Revision History:
    2026: First release in the ecg-diagnosis project (ecg_diagnosis/delineate/record.py).
    2026: Moved to OSET as its own private module, read by ecg_delineate_12lead and the 12-lead detectors.
    2026-12-24: A known lead with a leading minus ("-aVR", or with U+2212) raises a ValueError (inverted leads are
          not supported) instead of silently becoming the uninverted lead (pre-release review, item 02).

Authors:
    Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import re

#: the standard lead names: the 12 leads, the right precordial leads and the posterior leads
STANDARD_LEADS = ("I", "II", "III", "aVR", "aVL", "aVF", "V1", "V2", "V3", "V4", "V5", "V6",
                  "V3R", "V4R", "V5R", "V7", "V8", "V9")
# Lookup key: lower case with everything but letters and digits removed ("aVR", "AVR" and "a-VR" share one key).
_CANON = {re.sub(r"[^a-z0-9]", "", lead.lower()): lead for lead in STANDARD_LEADS}
# other spellings of the limb leads (monitoring leads MLI-MLIII, "lead 1", the Roman "DI"-"DIII")
_CANON.update({"mlii": "II", "mli": "I", "mliii": "III", "lead1": "I", "lead2": "II", "lead3": "III",
               "di": "I", "dii": "II", "diii": "III"})

# the signs that mark an inverted lead when they lead the name: the ASCII hyphen-minus and the Unicode minus sign
_MINUS = ("-", "\u2212")


def lead_name(name):
    """The standard spelling of a lead name, or the name itself when it is not a known lead.

    Parameters
    ----------
    name : str or object
        Lead name as given by a dataset (e.g. "AVR", "MLII", "v4r"); converted with str().

    Returns
    -------
    str
        The standard spelling (one of STANDARD_LEADS, e.g. "aVR", "II", "V4R"), or str(name) when unknown.

    Raises
    ------
    ValueError
        If the name is a known lead with a leading minus sign ("-aVR", or with U+2212): inverted leads are not
        supported; negate the samples and pass "aVR".

    Examples
    --------
    >>> lead_name("AVF"), lead_name("MLII"), lead_name("RESP")
    ('aVF', 'II', 'RESP')
    """
    text = str(name)
    key = re.sub(r"[^a-z0-9]", "", text.lower())
    if text.strip().startswith(_MINUS) and key in _CANON:
        raise ValueError(f"lead name {text!r}: inverted leads are not supported; negate the samples and pass "
                         f"{_CANON[key]!r}")
    return _CANON.get(key, text)
