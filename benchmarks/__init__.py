"""OSET benchmark suite (not part of the oset package): one folder per application, ``ecg-<application>/``
(e.g. ``ecg-fiducial-points/``, ``ecg-r-peak-detection/``), each with one sub-folder per benchmark and its results beside
its code (``<benchmark>/results/LATEST/``); shared code in benchmarks.common; the protocol in PROTOCOL.md.

The application folders are hyphenated, which Python cannot import by name. Each ``ecg-*`` folder that holds an
``__init__.py`` is registered here as the importable package ``benchmarks.ecg_<application>`` (hyphens to
underscores): its spec is built from the folder's ``__init__.py`` with the folder as its submodule search location,
so ``python -m benchmarks.ecg_fiducial_points.qtdb`` and ``from benchmarks.ecg_fiducial_points import framework`` work, and
a new ``ecg-*`` folder is importable without any change here. The aliases are found from the folder names, never
from a list.

Three application folders were renamed for v5.0.0 (``RENAMED``: ecg-delineation, ecg-measurements and
ecg-qrs-detection became ecg-fiducial-points, ecg-12lead-measurements and ecg-r-peak-detection). A run archived
under the old names is read under the new ones (``current_name``: its manifest sections, scenario ids, table and
tape names and modules; benchmarks/common/archive.py), so ``run_all --from-archive`` and ``--add`` work on it; the
raw-output cache key hashes the code under the old names (``legacy_name``), so the renaming alone keeps the cache
of the delineation and R-peak stages (the measurement stage's key changed with the order of its imports).

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import importlib.util
import re
import sys
from pathlib import Path

#: the folder of the suite (benchmarks/)
ROOT = Path(__file__).resolve().parent
#: the prefix of an application folder
APP_PREFIX = "ecg-"


#: application folders renamed for v5.0.0, old name -> new name
RENAMED = {"ecg-delineation": "ecg-fiducial-points",
           "ecg-measurements": "ecg-12lead-measurements",
           "ecg-qrs-detection": "ecg-r-peak-detection"}


def _rename_table(table):
    """[(compiled pattern, replacement)] of `table` in its hyphenated and its module (underscore) forms."""
    out = []
    for a, b in table.items():
        for x, y in ((a, b), (a.replace("-", "_"), b.replace("-", "_"))):
            out.append((re.compile(rf"(?<![A-Za-z0-9_]){re.escape(x)}(?![A-Za-z0-9_])"), y))
    return out


_TO_NEW = _rename_table(RENAMED)
_TO_OLD = _rename_table({b: a for a, b in RENAMED.items()})


def current_name(s):
    """`s` (an application, a manifest section 'app/bench', a scenario id 'app.bench/db/cond', a table or module
    name) with every old application name of RENAMED replaced by its new name; unchanged otherwise."""
    for pat, new in _TO_NEW:
        s = pat.sub(new, s)
    return s


def legacy_name(s):
    """The inverse of current_name: `s` with every renamed application written under its old name."""
    for pat, old in _TO_OLD:
        s = pat.sub(old, s)
    return s


def module_name(folder):
    """The importable name of an application folder: 'ecg-fiducial-points' -> 'ecg_fiducial_points'."""
    return folder.replace("-", "_")


def application_folders():
    """The application folders of the suite (ecg-* with an __init__.py), sorted by name."""
    return sorted(p for p in ROOT.glob(f"{APP_PREFIX}*") if p.is_dir() and (p / "__init__.py").is_file())


def _register(folder):
    """Import the application folder `folder` as benchmarks.<module_name(folder.name)> (once)."""
    name = f"{__name__}.{module_name(folder.name)}"
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, folder / "__init__.py",
                                                  submodule_search_locations=[str(folder)])
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    try:
        spec.loader.exec_module(mod)
    except BaseException:
        del sys.modules[name]
        raise
    globals()[module_name(folder.name)] = mod
    return mod


for _folder in application_folders():
    _register(_folder)
