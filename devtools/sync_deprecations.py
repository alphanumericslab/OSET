"""Keep the deprecated-name layer in sync with deprecations.csv.

deprecations.csv (repository root) is the single source of truth for renamed
functions. Columns: old_name, new_name, notes, decision.

This script:
  1. bootstraps deprecations.csv from the legacy wrappers in <old>/deprecated
     (only if the CSV does not exist yet; <old> is a checkout of the legacy v4 tree, branch v4-archived);
  2. installs a MATLAB wrapper matlab/tools/deprecated/<old_name>.m for every row whose
     new_name already exists in matlab/ (legacy wrapper copied verbatim when --old is given, or a
     generic pass-through wrapper);
  3. reports the rows without a replacement.

The wrappers exist only in MATLAB: OSET v5 is the first official Python release (the earlier
oset 0.1 package was an unannounced preview), so Python has no aliases of renamed functions or
former import paths. Its only deprecated name is oset.ecg.heart_rate_fragmentation0 (the earlier
heart rate fragmentation implementation, kept so that earlier results can be reproduced; use
hrf), which has its row in deprecations.csv.

Usage:
    python devtools/sync_deprecations.py [--old <legacy v4 tree>]
"""

from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path

NEW = Path(__file__).resolve().parents[1]
CSV = NEW / "deprecations.csv"
FIELDS = ["old_name", "new_name", "notes", "decision"]


def bootstrap(old: Path) -> None:
    rows = []
    for f in sorted((old / "deprecated").glob("*.m")):
        txt = f.read_text(errors="replace")
        m = re.search(r"^\s*%.*?Use\s+([A-Za-z0-9_]+)\s+instead\.?[ \t]*(.*)$", txt, re.MULTILINE)
        notes = m.group(2).strip().rstrip("';)").strip() if m else ""
        rows.append({"old_name": f.stem, "new_name": m.group(1) if m else "",
                     "notes": notes,
                     "decision": "" if m else "TODO: no replacement named"})
    with CSV.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS)
        w.writeheader()
        w.writerows(rows)
    print(f"bootstrapped {CSV.name} with {len(rows)} rows")


def matlab_functions() -> dict[str, Path]:
    return {p.stem: p for p in (NEW / "matlab" / "tools").rglob("*.m") if "deprecated" not in p.parts}


GENERIC_WRAPPER = """function varargout = {old}(varargin)
% {old} has been deprecated. Use {new} instead.
warning('{old} has been deprecated. Use {new} instead.');
[varargout{{1:nargout}}] = {new}(varargin{{:}});
"""

def sync(old: Path | None) -> None:
    if not CSV.exists():
        if old is None:
            raise SystemExit("deprecations.csv is missing: give --old to bootstrap it")
        bootstrap(old)
    rows = list(csv.DictReader(CSV.open()))
    ml = matlab_functions()
    dep_dir = NEW / "matlab/tools/deprecated"
    dep_dir.mkdir(exist_ok=True)
    n_ml = 0
    for r in rows:
        old_name, new_name = r["old_name"], r["new_name"]
        if not new_name or new_name not in ml:
            continue
        target = dep_dir / f"{old_name}.m"
        legacy = old / "deprecated" / f"{old_name}.m" if old else None
        if not target.exists():
            if legacy is not None and legacy.exists():
                target.write_text(legacy.read_text(errors="replace"))
            else:
                target.write_text(GENERIC_WRAPPER.format(old=old_name, new=new_name))
        n_ml += 1
    todo = sum(1 for r in rows if not r["new_name"])
    print(f"{len(rows)} deprecated names: {n_ml} MATLAB wrappers installed, "
          f"{todo} without a replacement (see 'decision')")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--old", type=Path, default=None)
    sync(ap.parse_args().old)
