"""Apply the narrative text of the topic notebooks (python/notebooks/<domain>/tutorial_*.ipynb) from a text file.

The topic notebooks are written by hand; this tool only edits their markdown cells, so that their
text can be reviewed and rewritten in one place. Text file format:

    === <domain>/<notebook name>.ipynb    (the path relative to python/notebooks/)
    @cell <i>      the markdown of cell i (an existing markdown cell) is replaced by the text below
    @before <i>    a new markdown cell with the text below is inserted before cell i
    @end           a new markdown cell with the text below is appended

Cell indexes are those of the notebook before the edit. Code cells are never changed. A notebook
whose markdown already matches is left untouched. The tool is idempotent only for @cell entries:
a text with @before or @end entries is refused on a notebook that already has the inserted cells
(the marker is the "Things to try" heading of the @end cell); @cell entries alone are always applied.

Usage (from the repository root):
    python devtools/notebook_text.py <text file> [...]
then run devtools/run_notebooks.py on the edited notebooks.

Reza Sameni, 2026
The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

import nbformat

NB = Path(__file__).resolve().parents[1] / "python" / "notebooks"


def parse(path: Path) -> dict[str, list[tuple[str, int | None, str]]]:
    out: dict[str, list] = {}
    cur, op, buf = None, None, []

    def flush():
        if cur is not None and op is not None:
            out[cur].append((op[0], op[1], "\n".join(buf).strip("\n")))
    for ln in path.read_text().splitlines():
        if ln.startswith("=== "):
            flush()
            cur, op, buf = ln[4:].strip(), None, []
            out[cur] = []
        elif re.match(r"^@(cell|before) \d+$|^@end$", ln):
            flush()
            parts = ln[1:].split()
            op, buf = (parts[0], int(parts[1]) if len(parts) > 1 else None), []
        else:
            buf.append(ln.rstrip())
    flush()
    return out


def apply(name: str, ops: list) -> bool:
    path = NB / name
    nb = nbformat.read(path, as_version=4)
    inserts = any(kind != "cell" for kind, _, _ in ops)
    if inserts and any(c.cell_type == "markdown" and "## Things to try" in c.source for c in nb.cells):
        print(f"skipped (already edited): {name}")
        return False
    cells = list(nb.cells)
    before: dict[int, list] = {}
    end = []
    changed = False
    for kind, i, text in ops:
        if kind == "cell":
            if cells[i].cell_type != "markdown":
                raise SystemExit(f"{name}: cell {i} is not a markdown cell")
            if cells[i].source != text:  # the cell keeps its id
                cells[i].source = text
                changed = True
        elif kind == "before":
            before.setdefault(i, []).append(nbformat.v4.new_markdown_cell(text))
        else:
            end.append(nbformat.v4.new_markdown_cell(text))
    new = []
    for i, c in enumerate(cells):
        new += before.get(i, [])
        new.append(c)
    nb.cells = new + end
    if not (changed or before or end):
        print(f"unchanged: {name}")
        return False
    nbformat.write(nb, path)
    print(f"edited {name}")
    return True


def main() -> None:
    for f in sys.argv[1:]:
        for name, ops in parse(Path(f)).items():
            apply(name, ops)


if __name__ == "__main__":
    main()
