"""
Feature tables of the ECG feature-extraction runners (private): the layout of the MATLAB
tables written by writetable (first column 'Features', then one column per feature; rows
Descriptions, Units and one row of values per lead or record).

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import csv

import numpy as np


def _cell(v):
    """One CSV cell as MATLAB's writetable writes it: text as is, NaN as "NaN", whole numbers without a decimal
    point, other numbers with 15 significant digits."""
    if isinstance(v, str):
        return v
    v = float(v)
    if np.isnan(v):
        return "NaN"
    # Whole numbers below 1e15 are exact as integers; larger ones keep the 15-digit form.
    return repr(int(v)) if v.is_integer() and abs(v) < 1e15 else f"{v:.15g}"


def feature_table(row_names, info, values):
    """Table dict: row_names, names, descriptions, units and the values matrix."""
    return {"row_names": list(row_names), "names": [str(n) for n in info["names"]],
            "descriptions": [str(d) for d in info["description"]],
            "units": [str(u) for u in info["units"]],
            "values": np.atleast_2d(np.asarray(values, dtype=float))}


def write_feature_table(table, filename):
    """Write a feature table to `filename` as CSV: a header row 'Features' plus the feature names, then one row per
    row name (descriptions, units, then the values of each lead or record). Errors of the file system propagate."""
    with open(filename, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["Features"] + table["names"])
        rows = [table["descriptions"], table["units"]] + [list(r) for r in table["values"]]
        for name, row in zip(table["row_names"], rows):
            w.writerow([name] + [_cell(v) for v in row])


def concat_info(infos):
    """Concatenate the 'names', 'units' and 'description' lists of several feature-info dicts, in order."""
    out = {"names": [], "units": [], "description": []}
    for fi in infos:
        for k in out:
            out[k] += list(fi[k])
    return out
