"""Uniform help of the deprecated MATLAB wrappers (matlab/tools/deprecated).

The first help line 'X has been deprecated. Use y instead.' becomes the summary line
'X - Deprecated: use y instead.', and the OSET reference closes the leading comment block. The
rest of the help (legacy headers kept for reference) is unchanged. Idempotent.

Usage (from the repository root):
    python devtools/deprecated_headers.py [--check]

Reza Sameni, 2026
The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

NEW = Path(__file__).resolve().parents[1]
OSET = ["% The Open-Source Electrophysiological Toolbox (OSET)", "% https://github.com/alphanumericslab/OSET"]


def rewrite(text: str, name: str) -> str:
    lines = text.splitlines()
    d = next(i for i, l in enumerate(lines) if l.lstrip().startswith("function"))
    while lines[d].rstrip().endswith("..."):
        d += 1
    i = d + 1
    while i < len(lines) and not lines[i].strip():
        i += 1
    if i >= len(lines) or not lines[i].lstrip().startswith("%"):
        lines[d + 1:d + 1] = [f"% {name} - Deprecated.", "%", *OSET]
        return "\n".join(lines) + "\n"
    lines[i] = re.sub(rf"^%\s*{re.escape(name)} (?:has been|is) deprecated[.:]?\s*(\S)",
                      lambda m: f"% {name} - Deprecated: {m.group(1).lower()}", lines[i])
    j = i
    while j < len(lines) and lines[j].lstrip().startswith("%"):
        j += 1
    if lines[j - 1].strip() != OSET[1]:
        while j > i + 1 and lines[j - 1].strip() == "%":
            j -= 1
        lines[j:j] = ["%", *OSET]
    return "\n".join(lines) + "\n"


def main() -> None:
    check, bad = "--check" in sys.argv, []
    for p in sorted((NEW / "matlab" / "tools" / "deprecated").glob("*.m")):
        old = p.read_text(encoding="latin-1")
        if not old.lstrip().startswith("function"):
            continue
        new = rewrite(old, p.stem)
        if new != old:
            bad.append(p.name)
            if not check:
                p.write_bytes(new.encode("latin-1"))  # encode first (no truncation on error)
    print(("not unified: " if check else "rewritten: ") + str(len(bad)))
    sys.exit(1 if check and bad else 0)


if __name__ == "__main__":
    main()
