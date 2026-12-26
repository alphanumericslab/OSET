"""
fusion_blue_load - Read and check a calibration of the BLUE fusion (fusion_blue): a dict or a JSON file, checked
strictly against the schema of fusion_blue_fit.

The check is strict:

* exactly the keys of the schema (no missing, no unknown key), schema_version 1, m distinct method names;
* bias and sd of m numbers or null, sd non-negative;
* an m x m covariance, symmetric (within a relative 1e-9, for the rounding of a sample covariance), with
  non-negative variances, finite between any two methods of usable variance (finite and > 0), positive
  semidefinite between them (smallest eigenvalue >= -1e-9 x the largest variance) and, in "univariate" mode,
  with zero off-diagonal entries;
* non-negative integer counts, with the mode that follows from them ("covariance" exactly when there are at least
  2 methods and n_covariance >= max(n_needed, m + 1));
* trim_sd finite and > 0, sd_floor finite and >= 0 or null, and a `provenance` field with exactly the three
  entries "dataset", "split" and "oset_commit" (a string or null each).

A file must be plain JSON (UTF-8; the non-standard NaN and Infinity literals are refused: null stands for a value
that could not be estimated). A calibration that fails raises oset.generic.statistics.FusionCalibrationError (a
ValueError) naming the first violation. The schema is in the docstring of oset.generic.statistics.fusion_blue_fit.

Revision History:
    2026: First release (ecg-diagnosis project)
    2026 (v5.1.0): Help: the provenance field is described by its three entries.

Authors:
    Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import copy
import json
import os

from ._fusion_blue_common import FusionCalibrationError, _check_schema


def _refuse_constant(name):
    """json parse_constant: the NaN and Infinity literals are not plain JSON."""
    raise FusionCalibrationError(f"calibration: the literal {name} is not plain JSON (use null)")


def fusion_blue_load(calibration):
    """A checked copy of a calibration of fusion_blue.

    Parameters
    ----------
    calibration : dict, str or os.PathLike
        The calibration (the dict returned by fusion_blue_fit) or the path of its JSON file.

    Returns
    -------
    calibration : dict
        A deep copy of the calibration, checked against the schema (FusionCalibrationError, a ValueError, when it
        does not follow it; also when the file is not plain JSON).

    References
    ----------
    See the module docstring.

    Authors
    -------
    Reza Sameni, 2026
    """
    if isinstance(calibration, dict):
        cal = copy.deepcopy(calibration)
    elif isinstance(calibration, (str, os.PathLike)):
        try:
            with open(calibration, encoding="utf-8") as fh:
                cal = json.load(fh, parse_constant=_refuse_constant)
        except json.JSONDecodeError as e:
            raise FusionCalibrationError(f"calibration {os.fspath(calibration)}: not valid JSON ({e})") from e
    else:
        raise FusionCalibrationError(f"calibration: a dict or a JSON path expected, got {type(calibration).__name__}")
    _check_schema(cal)
    return cal
