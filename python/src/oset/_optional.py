"""
Optional dependencies of OSET, imported on demand.

OSET installs and runs without its optional dependencies; only the features that need one import
it, through the helpers of this module, when they are called. A missing optional dependency raises
an ImportError (ModuleNotFoundError) that names the feature and the install command; OSET never
falls back silently to another implementation.

Optional dependencies (extras of python/pyproject.toml):
    wfdb-x: WFDB-x (https://wfdb-x.org; package wfdb-x, import wfdbx; pure Python), the WFDB record reader: pip install wfdb-x
    wavedet: the wavedet port of ecg-kit (package oset-wavedet, import oset_wavedet), kept in
        third_party/wavedet/ with its own terms (see third_party/README.md): from the repository root (the
        folder that contains python/ and third_party/), pip install ./third_party/wavedet/python
    bdf: the BioSemi BDF reader of G. Tcheslavski (package oset-eeg-read-bdf, import
        oset_eeg_read_bdf), kept in third_party/eeg-read-bdf/ under its author's terms: from the
        repository root, pip install ./third_party/eeg-read-bdf/python

require_optional is the generic helper; require_wfdbx, require_wavedet and require_eeg_read_bdf
name the feature and the install command of each extra.

MATLAB counterparts: matlab/tools/io/require_wfdbx.m, matlab/tools/ecg/delineation/require_wavedet.m
and matlab/tools/io/require_eeg_read_bdf.m (error identifier OSET:missingDependency).

This module is private API.

Revision History:
    2026: First release
    2026: require_wavedet takes an optional hint appended to its message (the 12-lead fusion names its
          wavedet="exclude" option there)
    2026: require_wavedet tells the user how to include wavedet in the installation (from a clone)
    2026: the install commands are those of a clone of the repository (pip install ./python[<extra>],
          ./third_party/<package>/python) and, for WFDB-x, pip install wfdb-x

Authors:
    Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from __future__ import annotations

import importlib

__all__ = ["require_eeg_read_bdf", "require_optional", "require_wavedet", "require_wfdbx"]

# where the install commands of the messages are run
ROOT = "the repository root (the folder that contains python/ and third_party/)"


def require_optional(module, extra, feature, *, message=None):
    """Import and return an optional dependency of OSET, or raise an actionable ImportError.

    Parameters
    ----------
    module : str
        Import name of the optional dependency (e.g. "wfdbx", "oset_wavedet").
    extra : str
        Name of the extra of python/pyproject.toml that installs it (e.g. "wfdb-x", "wavedet").
    feature : str
        Name of the function or feature that needs it (shown in the error message).
    message : str, optional
        Full error message, in place of the generic one (which names `feature`, `module` and the
        command pip install "./python[<extra>]", run from the repository root).

    Returns
    -------
    module
        The imported module.

    Raises
    ------
    ModuleNotFoundError
        The module is not installed (or cannot be imported); its ``name`` attribute is `module`.

    Examples
    --------
    >>> wavedet = require_optional("oset_wavedet", "wavedet", "ecg_delineate_wavedet")  # doctest: +SKIP
    """
    try:
        return importlib.import_module(module)
    except ImportError as err:  # not installed, or blocked (sys.modules[module] = None)
        if message is None:
            message = (f"{feature} needs {module}, an optional dependency of OSET that is not installed: "
                       f'pip install "./python[{extra}]", run from {ROOT}')
        raise ModuleNotFoundError(message, name=module) from err


def require_wfdbx(feature):
    """Import and return the WFDB-x module (wfdbx), or raise an actionable ImportError.

    Parameters
    ----------
    feature : str
        Name of the function or feature that needs WFDB-x (shown in the error message).

    Returns
    -------
    module
        The wfdbx module.

    Raises
    ------
    ModuleNotFoundError
        WFDB-x is not installed (or cannot be imported): the message names `feature` and the
        install command pip install wfdb-x.

    Examples
    --------
    >>> read_record = require_wfdbx("load_and_preprocess_ecg").read_record  # doctest: +SKIP
    """
    return require_optional(
        "wfdbx", "wfdb-x", feature,
        message=(f"{feature} reads WFDB records with WFDB-x, an optional dependency of OSET that is not "
                 "installed: pip install wfdb-x (https://wfdb-x.org)"))


def require_wavedet(feature, hint=None):
    """Import and return the wavedet port of ecg-kit (oset_wavedet), or raise an actionable ImportError.

    The port is kept in third_party/wavedet/ as an optional package with its own terms (see
    third_party/README.md), installed as the optional extra ``wavedet``.

    Parameters
    ----------
    feature : str
        Name of the function or feature that needs wavedet (shown in the error message).
    hint : str, optional
        Text appended to the error message (e.g. an option that runs the feature without wavedet).

    Returns
    -------
    module
        The oset_wavedet module.

    Raises
    ------
    ModuleNotFoundError
        oset_wavedet is not installed: the message names `feature` and the install commands (and `hint`).

    Examples
    --------
    >>> out = require_wavedet("ecg_delineate_wavedet").ecg_delineate_wavedet(x, fs, r)  # doctest: +SKIP
    """
    msg = (f"{feature} needs wavedet (the ecg-kit port, package oset-wavedet), which is not installed. wavedet "
           "is an optional package with its own terms (see third_party/README.md), installed separately. To include it "
           "in your installation, from a clone of the OSET repository (https://github.com/alphanumericslab/OSET) "
           f"run, from {ROOT}: pip install ./third_party/wavedet/python; then restart Python")
    if hint:
        msg = f"{msg}; {hint}"
    return require_optional("oset_wavedet", "wavedet", feature, message=msg)


def require_eeg_read_bdf(feature):
    """Import and return the BDF reader of G. Tcheslavski (oset_eeg_read_bdf), or raise an actionable ImportError.

    The reader is kept in third_party/eeg-read-bdf/ as an optional package with its author's terms
    (see third_party/README.md), installed as the optional extra ``bdf``.

    Parameters
    ----------
    feature : str
        Name of the function or feature that needs the reader (shown in the error message).

    Returns
    -------
    module
        The oset_eeg_read_bdf module.

    Raises
    ------
    ModuleNotFoundError
        oset_eeg_read_bdf is not installed: the message names `feature` and the install commands.

    Examples
    --------
    >>> read = require_eeg_read_bdf("eeg_read_bdf").eeg_read_bdf  # doctest: +SKIP
    """
    return require_optional(
        "oset_eeg_read_bdf", "bdf", feature,
        message=(f"{feature} reads BioSemi BDF files with eeg_read_bdf (G. Tcheslavski, package "
                 "oset-eeg-read-bdf), an optional dependency of OSET that is not installed: "
                 "from a clone of the OSET repository (https://github.com/alphanumericslab/OSET), run, from "
                 f"{ROOT}: pip install ./third_party/eeg-read-bdf/python"))
