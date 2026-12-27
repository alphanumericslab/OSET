"""The notebooks of python/notebooks (and of its per-domain folders) run without errors (marker: examples).

The notebooks are read with nbformat and run with nbclient in a python3 kernel (ipykernel), which the `dev` extra
installs (pip install -e "./python[dev]"). In a base installation, without them, the notebook tests are skipped
with that reason; in a run that must execute the notebooks (a release run, the development environment) set
OSET_REQUIRE_NOTEBOOKS=1: the missing packages (the optional ones that a notebook uses included: WFDB-x and the
tools of third_party/), a missing datasets/ folder or an empty list of notebooks are then failures, so that a green run means that every notebook was executed.
"""

import os
from pathlib import Path

import pytest
from optional_deps import skip_if_missing_tool, skip_without_optional

ROOT = Path(__file__).resolve().parents[2]
NB_DIR = ROOT / "python" / "notebooks"
NOTEBOOKS = sorted(p for p in NB_DIR.rglob("*.ipynb") if ".ipynb_checkpoints" not in p.parts)
REQUIRED = os.environ.get("OSET_REQUIRE_NOTEBOOKS", "") not in ("", "0")  # the notebooks must be executed


def notebook_tools(required=REQUIRED):
    """(nbformat, nbclient), the packages that read and run the notebooks. Without them: an ImportError naming
    the install command when the notebooks must be executed (`required`), else the module is skipped with it."""
    import importlib

    how = 'the notebook tests need nbformat, nbclient and ipykernel: pip install -e "./python[dev]"'
    try:
        return importlib.import_module("nbformat"), importlib.import_module("nbclient")
    except ImportError as err:
        if required:
            raise ImportError(f"OSET_REQUIRE_NOTEBOOKS is set, but {how}") from err
        pytest.skip(how, allow_module_level=True)


nbformat, nbclient = notebook_tools()
needs_data = pytest.mark.skipif(not REQUIRED and not (ROOT / "datasets").exists(), reason="datasets/ not available")


def test_notebooks_are_executed_when_required():
    """With OSET_REQUIRE_NOTEBOOKS=1 the run must really execute the notebooks: they are found, their data is
    there and a python3 kernel is installed (otherwise this test says what is missing, instead of a run that
    passes with every notebook skipped). Without the variable it only checks that the notebooks are found."""
    assert NOTEBOOKS, f"no notebook found under {NB_DIR}"
    if not REQUIRED:
        return
    assert (ROOT / "datasets").exists(), "OSET_REQUIRE_NOTEBOOKS is set, but datasets/ is not available"
    from jupyter_client.kernelspec import KernelSpecManager
    assert "python3" in KernelSpecManager().find_kernel_specs(), \
        'OSET_REQUIRE_NOTEBOOKS is set, but there is no python3 kernel: pip install -e "./python[dev]"'


@pytest.mark.examples
@needs_data
@pytest.mark.parametrize("path", NOTEBOOKS, ids=[p.relative_to(NB_DIR).with_suffix("").as_posix() for p in NOTEBOOKS])
def test_notebook_runs(path):
    nb = nbformat.read(path, as_version=4)
    if not REQUIRED:  # a missing optional package (WFDB-x, third_party/) skips only a run that may skip notebooks
        skip_without_optional("\n".join(c.source for c in nb.cells if c.cell_type == "code"))
    client = nbclient.NotebookClient(nb, timeout=600, kernel_name="python3",
                                     resources={"metadata": {"path": str(path.parent)}})
    try:
        client.execute()  # raises CellExecutionError on failure
    except nbclient.exceptions.CellExecutionError as err:
        # a notebook that reaches an optional third-party tool (third_party/, an extra) that is not installed
        if not REQUIRED:
            skip_if_missing_tool(err)
        raise
