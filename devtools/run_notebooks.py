"""Execute notebooks in place, so that their saved outputs (shown on GitHub) are up to date.

Usage (from the repository root):
    python devtools/run_notebooks.py path/to/nb.ipynb ...  # the given notebooks
    python devtools/run_notebooks.py --all                 # every notebook of python/notebooks (long: it
                                                           # rewrites the stored outputs of all of them)
Without a notebook and without --all nothing is run (an error): rerunning every notebook is never the default.

The absolute paths of the machine in the outputs (warnings name the file that raised them) are made relative:
<repository>/python/... becomes python/..., <environment>/lib/pythonX.Y/site-packages/ becomes site-packages/,
and the temporary folder of the system (/var/folders/.../T/, /tmp/) becomes <tmp>/ (a folder of tempfile:
<tmp>/tmp.../). The warnings of the stderr
streams that still name a path of the machine (those raised by the code of a cell, which IPython names
<tmp>/ipykernel_<pid>/<hash>.py) are removed, with any other stderr line that names one; a stream left
empty is removed.
Each notebook runs in its own folder with the "python3" kernel of the current environment
(install it with: python -m ipykernel install --prefix .venv --name python3). Exits with 1 if
any notebook fails; failing notebooks are not rewritten.

Reza Sameni, 2026
The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from __future__ import annotations

import re
import sys
import time
from pathlib import Path

import nbformat
from nbclient import NotebookClient

NEW = Path(__file__).resolve().parents[1]
# absolute paths of the machine in the outputs: the repository (any checkout) and the Python environment
ROOTS = r"(?:/(?:Users|home|private|Volumes|tmp|opt|var|mnt|srv|root)/|[A-Za-z]:\\\\)"
REPO_PATH = re.compile(ROOTS + r"[^\s\"':]{0,300}?[/\\](?=python[/\\](?:src|examples|tests)[/\\])")
SITE_PATH = re.compile(ROOTS + r"[^\s\"':]{0,300}?[/\\]site-packages[/\\]")


TMP_PATH = re.compile(r"(?:/private)?/var/folders/[^/\s]+/[^/\s]+/T/|(?:/private)?/tmp/")
TMP_NAME = re.compile(r"<tmp>/tmp[A-Za-z0-9_]{6,}/")
MACHINE_PATH = re.compile(ROOTS + r"|<tmp>/")
WARNING_LINE = re.compile(r"^\S.*:\d+: \w*(?:Warning|Error)\b")


def relative_paths(text: str) -> str:
    """Text of an output with the machine's absolute paths made relative (see the module docstring)."""
    text = TMP_PATH.sub("<tmp>/", SITE_PATH.sub("site-packages/", REPO_PATH.sub("", text)))
    return TMP_NAME.sub("<tmp>/tmp.../", text)  # the random names of tempfile's folders


def strip_machine_warnings(text: str) -> str:
    """A stderr text without the warnings (header line and its indented source line) and the other lines that
    name a path of the machine."""
    out, skip = [], False
    for line in text.splitlines(keepends=True):
        if skip and line.startswith("  "):
            continue
        skip = bool(WARNING_LINE.match(line)) and bool(MACHINE_PATH.search(line))
        if not skip and not MACHINE_PATH.search(line):
            out.append(line)
    return "".join(out)


def clean_outputs(nb) -> None:
    for cell in nb.cells:
        for out in cell.get("outputs", []):
            if "text" in out:
                out["text"] = relative_paths(out["text"])
                if out.get("name") == "stderr":
                    out["text"] = strip_machine_warnings(out["text"])
            if "traceback" in out:
                out["traceback"] = [relative_paths(x) for x in out["traceback"]]
            if "text/plain" in out.get("data", {}):
                out["data"]["text/plain"] = relative_paths(out["data"]["text/plain"])
        if "outputs" in cell:
            cell["outputs"] = [o for o in cell["outputs"] if not (o.get("name") == "stderr" and not o["text"])]


def run(path: Path, timeout: int = 900) -> str | None:
    nb = nbformat.read(path, as_version=4)
    nb.metadata["kernelspec"] = {"display_name": "Python 3", "language": "python", "name": "python3"}
    client = NotebookClient(nb, timeout=timeout, kernel_name="python3",
                            resources={"metadata": {"path": str(path.parent)}})
    try:
        client.execute()
    except Exception as e:  # noqa: BLE001
        return f"{type(e).__name__}: {str(e).splitlines()[-1] if str(e) else ''}"
    clean_outputs(nb)
    nbformat.write(nb, path)
    return None


def select(argv: list[str]) -> list[Path]:
    """The notebooks to run: the given paths, or every notebook of python/notebooks with --all. Raises ValueError
    when neither is given (running every notebook must be asked for), when both are, or for a path that is not
    an existing notebook."""
    run_all = "--all" in argv
    given = [a for a in argv if a != "--all"]
    unknown = [a for a in given if a.startswith("-")]
    if unknown:
        raise ValueError(f"unknown option {', '.join(unknown)} (usage: run_notebooks.py NOTEBOOK ... | --all)")
    if run_all and given:
        raise ValueError("give notebooks or --all, not both")
    if run_all:
        return sorted(p for p in (NEW / "python" / "notebooks").rglob("*.ipynb")
                      if ".ipynb_checkpoints" not in p.parts)
    if not given:
        raise ValueError("no notebook given: name the notebooks to run, or pass --all to run every notebook of "
                         "python/notebooks (long; it rewrites all the stored outputs)")
    paths = [Path(p).resolve() for p in given]
    missing = [str(p) for p in paths if p.suffix != ".ipynb" or not p.is_file()]
    if missing:
        raise ValueError("not a notebook: " + ", ".join(missing))
    return paths


def main() -> None:
    try:
        paths = select(sys.argv[1:])
    except ValueError as err:
        sys.exit(f"run_notebooks.py: {err}")
    failed = 0
    for p in paths:
        t0 = time.time()
        err = run(p)
        failed += err is not None
        print(f"{'FAIL' if err else 'ok  '} {p.relative_to(NEW)} ({time.time() - t0:.0f} s){' ' + err if err else ''}")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
