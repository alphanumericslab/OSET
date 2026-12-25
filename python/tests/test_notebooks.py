"""The notebooks of python/notebooks (and of its per-domain folders) run without errors (marker: examples)."""

from pathlib import Path

import pytest
from optional_deps import skip_if_missing_tool, skip_without_optional

ROOT = Path(__file__).resolve().parents[2]
NB_DIR = ROOT / "python" / "notebooks"
NOTEBOOKS = sorted(p for p in NB_DIR.rglob("*.ipynb") if ".ipynb_checkpoints" not in p.parts)
nbformat = pytest.importorskip("nbformat")
nbclient = pytest.importorskip("nbclient")
needs_data = pytest.mark.skipif(not (ROOT / "datasets").exists(), reason="datasets/ not available")


@pytest.mark.examples
@needs_data
@pytest.mark.parametrize("path", NOTEBOOKS, ids=[p.relative_to(NB_DIR).with_suffix("").as_posix() for p in NOTEBOOKS])
def test_notebook_runs(path):
    nb = nbformat.read(path, as_version=4)
    skip_without_optional("\n".join(c.source for c in nb.cells if c.cell_type == "code"))  # WFDB-x is optional
    client = nbclient.NotebookClient(nb, timeout=600, kernel_name="python3",
                                     resources={"metadata": {"path": str(path.parent)}})
    try:
        client.execute()  # raises CellExecutionError on failure
    except nbclient.exceptions.CellExecutionError as err:
        # a notebook that reaches an optional third-party tool (third_party/, an extra) that is not installed
        skip_if_missing_tool(err)
        raise
