"""Code base gate: the generated files and help headers are up to date with the code, and the project rules hold.

Each test runs a maintenance tool of devtools/ with --check: the folder READMEs, CONTRIBUTORS.md, the
Requirements sections of the MATLAB helps, the example and demo notebooks, the sample-data inventory, the
help headers and the links (devtools/check_links.py: no broken relative link or named path). When a test fails, run
the command given in the message (the tool without --check, from the repository root) and commit the result; for a
tool that only checks (the links), repair what it lists.
The project rules (devtools/rules.py: every function tested, paired, documented, in its domain folder; deprecated
wrappers, names, declared dependencies) are checked one by one.
The user's manual (docs/user-manual/) is checked against the code by its own check_manual.py.
"""

import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
TOOLS = ROOT / "devtools"

CHECKS = {
    # matlab/tools/<domain>, python/src/oset/<domain>, matlab/tools/deprecated and python/notebooks READMEs; the
    # MATLAB help and the Python docstring of a function name the same authors (plus the Python port's)
    "folder_readmes": "folder_readmes.py",
    # CONTRIBUTORS.md lists the people of the Authors lines of the code
    "contributors": "contributors.py",
    # Requirements: help sections and the matlab/README.md table match devtools/matlab_toolboxes.csv
    "matlab_requirements": "matlab_requirements.py",
    # python/notebooks/<domain>/example_*.ipynb and <domain>/demos_<domain>[_<application>].ipynb run the code of the
    # paired Python examples, every demo notebook is under 16 MB (GitHub's notebook viewer), and the Demos tables
    "example_notebooks": "example_notebooks.py",
    # docs/function-gallery.md and .csv list where each function is used (notebooks, MATLAB examples, tests), and
    # every function is shown in a Python notebook and a MATLAB example (or exempted, devtools/test_exemptions.csv)
    "function_gallery": "function_gallery.py",
    # datasets/sample-data/README.md lists the sample records
    "sample_data_inventory": "sample_data_inventory.py",
    # the help headers of the MATLAB functions and Python modules have the OSET layout
    "unify_headers": "unify_headers.py",
    # the help headers of the deprecated MATLAB wrappers
    "deprecated_headers": "deprecated_headers.py",
    # every relative link of the Markdown files and notebooks, the links and \file paths of the user's manual and
    # the repository paths named in the helps exist (no broken link)
    "check_links": "check_links.py",
}


# the tools that only check (running them without --check changes nothing): what to repair instead
CHECK_ONLY = {
    "check_links.py": "repair the links and paths listed above (the file named first, at the line given)",
}


def repair_hint(tool):
    """What to do when `tool --check` fails: the command that regenerates the files (the tool is in devtools/,
    run from the repository root), or, for a tool that only checks, what to repair."""
    if tool in CHECK_ONLY:
        return CHECK_ONLY[tool]
    path = (TOOLS / tool).relative_to(ROOT).as_posix()
    assert (ROOT / path).is_file(), f"{path} does not exist"
    return f"run: python {path}"


@pytest.mark.parametrize("name", sorted(CHECKS))
def test_generated_files_are_up_to_date(name):
    tool = CHECKS[name]
    r = subprocess.run([sys.executable, str(TOOLS / tool), "--check"], capture_output=True, text=True,
                       check=False, cwd=ROOT)
    assert r.returncode == 0, r.stdout + r.stderr + "\n" + repair_hint(tool)


def test_repair_hints_name_existing_commands():
    """The message of a failed check names a command that exists (it said `python tools/<tool>` until v5.1.0)."""
    for tool in CHECKS.values():
        hint = repair_hint(tool)
        if tool not in CHECK_ONLY:
            assert hint == f"run: python devtools/{tool}" and (ROOT / "devtools" / tool).is_file()


sys.path.insert(0, str(TOOLS))
import rules


@pytest.mark.parametrize("name", list(rules.RULES))
def test_project_rule(name):
    """devtools/rules.py: every shipped function is tested, exists in both languages (or is a listed language
    gap), is documented and is in its domain folder; the deprecated wrappers are complete; the code files have
    snake_case names; the package imports only its declared dependencies."""
    found = rules.RULES[name]()
    assert not found, f"{name}:\n  " + "\n  ".join(found) + f"\n{rules.REPAIR[name]}"


def test_user_manual_agrees_with_the_code():
    """docs/user-manual/check_manual.py: the function names, signatures and example calls of the manual exist
    in the code, and its LaTeX sources are consistent (environments, braces, references, citations)."""
    script = ROOT / "docs" / "user-manual" / "check_manual.py"
    r = subprocess.run([sys.executable, str(script), str(ROOT)], capture_output=True, text=True, check=False,
                       cwd=ROOT)
    assert r.returncode == 0, r.stdout + r.stderr + "\nfix the manual (docs/user-manual/) or the code"


def test_every_function_is_shown_in_a_notebook_and_a_matlab_example():
    """Every public Python function is used in a Python notebook and every shipped MATLAB function in a MATLAB
    example (devtools/function_gallery.py), except the helpers and the exemptions of devtools/test_exemptions.csv."""
    sys.path.insert(0, str(TOOLS))
    import function_gallery
    gaps = function_gallery.gaps()
    assert not gaps, ("functions without a notebook or a MATLAB example (add one to a paired example, or exempt "
                      "them with the reason in devtools/test_exemptions.csv):\n  " + "\n  ".join(gaps))


def test_stored_notebook_figures_are_intact():
    """Every PNG figure stored in a notebook has intact chunks (their CRC-32), so a text replacement over the notebooks
    that also changes the encoded images is found."""
    import base64
    import json
    import zlib

    bad = []
    for f in sorted((ROOT / "python" / "notebooks").rglob("*.ipynb")):
        for i, cell in enumerate(json.loads(f.read_text(encoding="utf-8"))["cells"]):
            for out in cell.get("outputs", []):
                b64 = out.get("data", {}).get("image/png")
                if b64 is None:
                    continue
                png, pos, last = base64.b64decode("".join(b64)), 8, b""
                while pos + 12 <= len(png) and last != b"IEND":
                    n, last = int.from_bytes(png[pos:pos + 4], "big"), png[pos + 4:pos + 8]
                    crc = png[pos + 8 + n:pos + 12 + n]
                    if zlib.crc32(png[pos + 4:pos + 8 + n]) != int.from_bytes(crc, "big"):
                        break
                    pos += 12 + n
                else:
                    if last == b"IEND":
                        continue
                bad.append(f"{f.relative_to(ROOT)}, cell {i}")
    assert not bad, bad
