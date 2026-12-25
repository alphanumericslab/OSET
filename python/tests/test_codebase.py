"""Code base gate: the generated files and help headers are up to date with the code.

Each test runs a maintenance tool of devtools/ with --check: the folder READMEs, CONTRIBUTORS.md, the
Requirements sections of the MATLAB helps, the example and demo notebooks, the sample-data inventory, the
help headers and the links (devtools/check_links.py: no broken relative link or named path). When a test fails, run the tool named in the message (without --check) and commit the result.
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


@pytest.mark.parametrize("name", sorted(CHECKS))
def test_generated_files_are_up_to_date(name):
    tool = CHECKS[name]
    r = subprocess.run([sys.executable, str(TOOLS / tool), "--check"], capture_output=True, text=True,
                       check=False, cwd=ROOT)
    assert r.returncode == 0, r.stdout + r.stderr + f"\nrun: python tools/{tool}"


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
