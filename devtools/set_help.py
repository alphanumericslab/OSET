"""Replace the help header of MATLAB functions with hand-written texts (devtools/headers/*.txt).

Each block of a headers file starts with a line '=== <path relative to the repository root>' followed by the help
text without the comment signs (summary, sections, Revision History, Authors). The block replaces
the leading comment block of the function (and the help-like comment paragraphs that legacy files
kept at the top of the body); the OSET reference is appended. A [Changes Made:] block at the top of
the old header is kept.

Usage (from the repository root):
    python devtools/set_help.py devtools/headers/<file>.txt [...]

Reza Sameni, 2026
The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

NEW = Path(__file__).resolve().parents[1]
OSET = ["The Open-Source Electrophysiological Toolbox (OSET)", "https://github.com/alphanumericslab/OSET"]
HELP_LIKE = re.compile(r"Inputs?:|Outputs?:|Authors?:|\bRefs?:|^\s*%\s*function |Revision|Syntax|Usage|"
                       r"@|Emory|20\d\d$|Dependencies|Open-Source Electro|alphanumericslab", re.MULTILINE)


def blocks(path: Path) -> dict[str, list[str]]:
    out, cur = {}, None
    for line in path.read_text().splitlines():
        if line.startswith("=== "):
            cur = out.setdefault(line[4:].strip(), [])
        elif cur is not None:
            cur.append(line)
    for v in out.values():
        while v and not v[-1].strip():
            v.pop()
    return out


def apply(rel: str, text: list[str]) -> None:
    p = NEW / rel
    lines = p.read_text(encoding="latin-1").splitlines()
    d = 0
    while lines[d].rstrip().endswith("..."):
        d += 1
    i = d + 1
    changes = []
    if i < len(lines) and "[Changes Made:]" in lines[i]:
        while i < len(lines) and lines[i].lstrip().startswith("%") and lines[i].strip() != "%":
            changes.append(lines[i])
            i += 1
        changes.append("%")
    # leading comments and blank lines: header and help-like paragraphs are replaced, code comments kept
    j, paras, cur = i, [], []
    while j < len(lines) and (not lines[j].strip() or (lines[j].lstrip().startswith("%")
                                                        and not lines[j].lstrip().startswith("%%"))):
        if lines[j].strip():
            cur.append(lines[j])
        elif cur:
            paras.append(cur)
            cur = []
        j += 1
    if cur:
        paras.append(cur)
    keep = [para for para in paras if not HELP_LIKE.search("\n".join(para))]
    header = ["% " + t if t and not t.startswith(" ") else ("%" + t if t else "%") for t in text]
    header += ["%"] + ["% " + l for l in OSET]
    body = []
    for para in keep:
        body += para + [""]
    new = lines[:d + 1] + changes + header + [""] + body + lines[j:]
    p.write_bytes(("\n".join(new) + "\n").encode("latin-1"))  # encode first (no truncation on error)


def main() -> None:
    for f in sys.argv[1:]:
        for rel, text in blocks(Path(f)).items():
            apply(rel, text)
            print("set", rel)


if __name__ == "__main__":
    main()
