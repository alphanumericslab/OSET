"""The checks of devtools/ can fail (v5.1.0, audit batch 14): each test gives a tool a broken input, in a
temporary folder or as a made-up change, and expects a finding.

impact.py (changes that selected no test; names given as one string), check_links.py (classes of references it
did not check), rules.py (a function named only in a test comment), run_notebooks.py (no argument ran every
notebook), matlab_requirements.py (a toolbox call without a row), codebase.py (tests that call a function by
name), test_notebooks.py (the notebooks skipped without a word).
"""

import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[3]
DEVTOOLS = ROOT / "devtools"
sys.path.insert(0, str(DEVTOOLS))


# ------------------------------------------------------------------------------------------ impact.py (14-02)
@pytest.fixture(scope="module")
def graph():
    import impact
    return impact, impact.Graph()


def _first(folder, pattern="*"):
    return next(p for p in sorted((ROOT / folder).rglob(pattern)) if p.is_file()).relative_to(ROOT).as_posix()


@pytest.mark.parametrize("changed, keys", [
    (lambda: _first("tests/reference/python_data", "*.mat"), ("python_unit", "matlab_unit")),
    (lambda: _first("tests/reference/python_data_measure", "*.mat"), ("python_unit", "matlab_unit")),
    (lambda: _first("tests/reference/ecg_diagnosis_data", "*.mat"), ("python_unit",)),
    (lambda: "tests/reference/examples/parity.json", ("examples",)),
    (lambda: _first("third_party/wavedet/python/src", "*.py"), ("python_unit",)),
    (lambda: _first("third_party/wavedet/matlab", "wavedet_*.m"), ("matlab_unit",)),
    (lambda: _first("datasets/predesigned", "*.mat"), ("python_unit", "matlab_unit")),
    (lambda: _first("datasets/sample-data", "ecg_0006.mat"), ("python_unit",)),
], ids=["python_data", "python_data_measure", "ecg_diagnosis_data", "parity_json", "third_party_python",
        "third_party_matlab", "predesigned", "sample_data"])
def test_change_of_test_data_or_third_party_selects_tests(graph, changed, keys):
    impact, g = graph
    sel = impact.select(g, {changed()})
    for k in keys:
        assert sel[k], f"a change of {changed()} selects no {k}"


def test_parity_json_selects_every_paired_example(graph):
    impact, g = graph
    sel = impact.select(g, {"tests/reference/examples/parity.json"})
    assert len(sel["examples"]) == len(g.examples) > 0
    assert impact.select(g, {"docs/README.md"})["examples"] == []     # and not for an unrelated file


def test_stored_references_select_their_tests(graph):
    impact, g = graph
    sel = impact.select(g, {_first("tests/reference/python_data", "*.mat")})
    assert "python/tests/unit/test_stored_references.py" in sel["python_unit"]
    assert "matlab/tests/unit/test_python_reference.m" in sel["matlab_unit"]


def test_function_names_are_split_and_unknown_names_are_errors(graph):
    impact, g = graph
    one = impact.function_files(g, ["lp_filter_zero_phase"])
    assert one and all("lp_filter_zero_phase" in f for f in one)
    both = impact.function_files(g, ["lp_filter_zero_phase", "trimmed_filter"])
    # several names given as one string (a quoted shell variable): split, not silently ignored
    assert impact.function_files(g, ["lp_filter_zero_phase trimmed_filter"]) == both
    assert impact.function_files(g, ["lp_filter_zero_phase,trimmed_filter"]) == both
    with pytest.raises(ValueError, match="no_such_function"):
        impact.function_files(g, ["lp_filter_zero_phase", "no_such_function"])


def test_a_path_that_does_not_exist_is_an_error():
    import impact
    assert impact.given_files(["devtools/impact.py"]) == {"devtools/impact.py"}
    with pytest.raises(ValueError, match="no such file"):
        impact.given_files(["matlab/tools/generic/no_such_file.m"])
    r = subprocess.run([sys.executable, str(DEVTOOLS / "impact.py"), "-f", "no_such_function"],
                       capture_output=True, text=True, check=False, cwd=ROOT)
    assert r.returncode != 0 and "no_such_function" in r.stderr


# -------------------------------------------------------------------------------------- check_links.py (14-08)
def _tree(tmp_path):
    (tmp_path / "docs").mkdir()
    (tmp_path / "matlab" / "tools").mkdir(parents=True)
    (tmp_path / "third_party" / "tool" / "src").mkdir(parents=True)
    (tmp_path / "docs" / "guide.md").write_text("# Guide\n\n## Getting started\n\ntext\n\n## Getting started\n")
    (tmp_path / "matlab" / "tools" / "f.m").write_text("function f\n% f - help\nend\n")
    (tmp_path / "third_party" / "tool" / "src" / "core.py").write_text("x = 1\n")
    (tmp_path / "README.md").write_text("# Title\n")
    return tmp_path


def _links(root):
    import check_links
    check_links._LISTDIR.clear()
    check_links._ANCHORS.clear()
    return (check_links.check_markdown(root) + check_links.check_manual(root) + check_links.check_named_paths(root)
            + check_links.check_markdown_code_paths(root))


# "|" stands for "/" so that devtools/check_links.py does not read the paths of this temporary tree as paths of OSET
GOOD = """# Title

See [the guide](docs|guide.md#getting-started), [again](docs|guide.md#getting-started-1), [top](#title) and
`matlab|tools|f.m`; the pattern `matlab|tools|<name>.m` and the former `matlab|old|g.m` are not paths to check.

```bash
python matlab|tools|f.m
```
""".replace("|", "/")


def test_good_references_pass(tmp_path):
    root = _tree(tmp_path)
    (root / "README.md").write_text(GOOD)
    (root / "third_party" / "tool" / "README.md").write_text("The code is in `src/core.py`; see `docs|guide.md`.\n".replace("|", "/"))
    assert _links(root) == []


@pytest.mark.parametrize("text, expected", [
    ("# Title\n\nRun `matlab/tools/missing.m`.\n", "named path matlab/tools/missing.m"),          # inline code
    ("# Title\n\n```bash\npython matlab/tools/missing.m\n```\n", "named path matlab/tools/missing.m"),  # code block
    ("# Title\n\nSee [guide](docs/guide.md#no-such-heading).\n", "broken anchor docs/guide.md#no-such-heading"),
    ("# Title\n\nSee [top](#no-such-heading).\n", "broken anchor #no-such-heading"),
    ("# Title\n\nSee [f](https://github.com/alphanumericslab/OSET/blob/master/matlab/tools/missing.m).\n",
     "broken link https://github.com/alphanumericslab/OSET/blob/master/matlab/tools/missing.m"),
    ("# Title\n\nSee [guide](docs/Guide.md).\n", "broken link docs/Guide.md"),                      # letter case
    ("# Title\n\nSee [guide](docs/missing.md).\n", "broken link docs/missing.md"),
], ids=["inline_code_path", "code_block_path", "anchor", "own_anchor", "repository_url", "letter_case",
        "relative_link"])
def test_each_class_of_broken_reference_is_found(tmp_path, text, expected):
    root = _tree(tmp_path)
    (root / "README.md").write_text(text)
    found = _links(root)
    assert len(found) == 1 and expected in found[0], found


def test_third_party_readme_path_relative_to_its_folder(tmp_path):
    root = _tree(tmp_path)
    (root / "third_party" / "tool" / "README.md").write_text("The cases are in `docs/cases/missing.json`.\n")
    found = _links(root)
    assert len(found) == 1 and "named path docs/cases/missing.json" in found[0]


def test_shipped_tree_has_no_broken_reference_of_the_new_classes():
    import check_links
    assert check_links.check_markdown_code_paths(ROOT) == []


# -------------------------------------------------------------------------------------------- rules.py (14-06)
def _rules_tree(tmp_path, matlab_test, python_test):
    """A minimal repository with one function, foo, in both languages, and the given test files."""
    (tmp_path / "devtools").mkdir()
    for f in ("codebase.py", "rules.py"):
        shutil.copy(DEVTOOLS / f, tmp_path / "devtools" / f)
    ml = tmp_path / "matlab" / "tools" / "generic"
    ml.mkdir(parents=True)
    (ml / "foo.m").write_text("function y = foo(x)\n% foo - Doubles its input, a function made for the test.\n"
                              "y = 2 * x;\nend\n")
    py = tmp_path / "python" / "src" / "oset" / "generic"
    py.mkdir(parents=True)
    (py / "__init__.py").write_text('from .foo import foo\n\n__all__ = ["foo"]\n')
    (py / "foo.py").write_text('def foo(x):\n    """Doubles its input."""\n    return 2 * x\n')
    (tmp_path / "python" / "pyproject.toml").write_text('[project]\nname = "oset"\ndependencies = ["numpy"]\n')
    (tmp_path / "matlab" / "tests" / "unit").mkdir(parents=True)
    (tmp_path / "python" / "tests" / "unit").mkdir(parents=True)
    (tmp_path / "tests" / "reference" / "cases").mkdir(parents=True)
    (tmp_path / "matlab" / "tests" / "unit" / "test_x.m").write_text(matlab_test)
    (tmp_path / "python" / "tests" / "unit" / "test_x.py").write_text(python_test)
    return tmp_path


def _rule(root, name):
    return subprocess.run([sys.executable, str(root / "devtools" / "rules.py"), "--check", name],
                          capture_output=True, text=True, check=False, cwd=root)


def test_function_named_only_in_a_test_comment_is_untested(tmp_path):
    root = _rules_tree(tmp_path,
                       "function tests = test_x\n% foo is only mentioned here\ntests = functiontests(localfunctions);\nend\n",
                       '"""foo is named in this docstring."""\n\n\ndef test_x():\n    assert True  # foo, in a comment\n')
    r = _rule(root, "untested")
    assert r.returncode == 1 and "matlab: foo" in r.stdout and "python: foo" in r.stdout, r.stdout + r.stderr


def test_function_called_by_a_test_is_tested(tmp_path):
    root = _rules_tree(tmp_path,
                       "function tests = test_x\ntests = functiontests(localfunctions);\nend\n"
                       "function test_foo(tc)\ntc.verifyEqual(foo(2), 4);\nend\n",
                       "from oset.generic import foo\n\n\ndef test_x():\n    assert foo(2) == 4\n")
    r = _rule(root, "untested")
    assert r.returncode == 0, r.stdout + r.stderr


def test_function_called_by_name_is_tested(tmp_path):
    root = _rules_tree(tmp_path,
                       "function tests = test_x\ntests = functiontests(localfunctions);\nend\n"
                       "function test_foo(tc)\ntc.verifyEqual(feval('foo', 2), 4);\nend\n",
                       'def test_x(fn):\n    assert fn("foo")(2) == 4\n')
    assert _rule(root, "untested").returncode == 0


def test_unpaired_function_and_undeclared_import_are_reported(tmp_path):
    root = _rules_tree(tmp_path, "function tests = test_x\ntests = functiontests(localfunctions);\nend\n", "")
    (root / "matlab" / "tools" / "generic" / "bar.m").write_text(
        "function y = bar(x)\n% bar - A MATLAB function without a Python counterpart, for the test.\ny = x;\nend\n")
    r = _rule(root, "pairing")
    assert r.returncode == 1 and "MATLAB only: bar" in r.stdout
    (root / "python" / "src" / "oset" / "generic" / "foo.py").write_text(
        'import pandas\n\n\ndef foo(x):\n    """Doubles its input."""\n    return 2 * x\n')
    r = _rule(root, "dependencies")
    assert r.returncode == 1 and "imports pandas" in r.stdout
    (root / "matlab" / "tools" / "generic" / "NoHelp.m").write_text("function y = NoHelp(x)\ny = x;\nend\n")
    assert "NoHelp" in _rule(root, "docs").stdout and "NoHelp" in _rule(root, "naming").stdout


def test_shipped_tree_respects_the_rules():
    import rules
    for name, check in rules.RULES.items():
        assert check() == [], name


# ---------------------------------------------------------------------------- codebase.py: Tests column (14-14)
def test_functions_called_by_name_count_as_tested():
    import codebase
    uses = codebase.function_uses()
    for name in ("wave_synchrony_index", "peak_det_gap_search", "peak_det_refine_multilead",
                 "peak_det_reject_low_energy"):
        assert uses[name]["python_tests"], f"{name}: no Python test counted"
        assert uses[name]["matlab_tests"], f"{name}: no MATLAB test counted"
    assert codebase._string_names("""fn("foo")(1); x = 'bar'; y = "not a name"; z = 'a''b'""") == {"foo", "bar"}
    assert "foo" not in codebase._string_names(codebase._python_strings('"""foo"""\n\ndef f():\n    """foo"""\n'))


# -------------------------------------------------------------------------------------- run_notebooks.py
def test_run_notebooks_needs_notebooks_or_all(tmp_path):
    pytest.importorskip("nbformat")
    pytest.importorskip("nbclient")
    import run_notebooks
    with pytest.raises(ValueError, match="--all"):
        run_notebooks.select([])                       # it ran every notebook before v5.1.0
    assert len(run_notebooks.select(["--all"])) > 10
    nb = next((ROOT / "python" / "notebooks").rglob("*.ipynb"))
    assert run_notebooks.select([str(nb)]) == [nb.resolve()]
    with pytest.raises(ValueError, match="not both"):
        run_notebooks.select(["--all", str(nb)])
    with pytest.raises(ValueError, match="not a notebook"):
        run_notebooks.select([str(tmp_path / "missing.ipynb")])
    with pytest.raises(ValueError, match="unknown option"):
        run_notebooks.select(["--everything"])
    r = subprocess.run([sys.executable, str(DEVTOOLS / "run_notebooks.py")], capture_output=True, text=True,
                       check=False, cwd=ROOT)
    assert r.returncode != 0 and "--all" in r.stderr


# ------------------------------------------------------------------------------- matlab_requirements.py (14-07)
def test_toolbox_call_without_a_row_is_reported(tmp_path):
    import matlab_requirements as mr
    a = tmp_path / "uses_filtfilt.m"
    a.write_text("function y = uses_filtfilt(x)\n% help\ny = filtfilt(1, 1, x);\nend\n")
    b = tmp_path / "calls_a.m"
    b.write_text("function y = calls_a(x)\n% help\ny = uses_filtfilt(x);\nend\n")
    c = tmp_path / "names_only.m"
    c.write_text("function y = names_only(x, resample)\n% filtfilt is named in a comment\n"
                 "o.filtfilt = 1; y = x + resample + o.filtfilt; s = 'filtfilt(x)'; %#ok\nend\n")
    fns = {p.stem: p for p in (a, b, c)}
    row = {"toolbox": "Signal Processing Toolbox", "need": "required", "condition": "", "uses": "filtfilt, resample"}
    known = {"other": [dict(row, function="other")]}                 # the CSV knows filtfilt and resample
    found = mr.missing_rows(known, fns)
    assert len(found) == 1 and "uses_filtfilt has no row for Signal Processing Toolbox (filtfilt)" in found[0]
    found = mr.missing_rows({**known, "uses_filtfilt": [dict(row, function="uses_filtfilt")]}, fns)
    assert len(found) == 1 and "calls_a has no row" in found[0] and "via uses_filtfilt" in found[0]
    full = {**known, "uses_filtfilt": [dict(row)], "calls_a": [dict(row, uses="via uses_filtfilt")]}
    assert mr.missing_rows(full, fns) == []
    assert mr.missing_rows(mr.load(), mr.functions()) == []          # the shipped table


# --------------------------------------------------------------------------------- test_notebooks.py (14-15)
def test_notebook_tests_fail_when_required_and_not_installed(monkeypatch):
    """With OSET_REQUIRE_NOTEBOOKS=1 a missing nbformat/nbclient is an error of the run; without it the module is
    skipped with the install command (it was skipped without a reason before v5.1.0)."""
    pytest.importorskip("nbformat")
    pytest.importorskip("nbclient")
    import importlib
    sys.path.insert(0, str(ROOT / "python" / "tests"))
    import test_notebooks
    real = importlib.import_module

    def without_nbformat(name, *a, **k):
        if name == "nbformat":
            raise ImportError("nbformat is not installed (simulated)")
        return real(name, *a, **k)

    monkeypatch.setattr(importlib, "import_module", without_nbformat)
    with pytest.raises(ImportError, match="OSET_REQUIRE_NOTEBOOKS is set"):
        test_notebooks.notebook_tools(required=True)
    with pytest.raises(pytest.skip.Exception, match="pip install -e"):
        test_notebooks.notebook_tools(required=False)
    monkeypatch.undo()
    assert test_notebooks.notebook_tools(required=True)[0].__name__ == "nbformat"


@pytest.mark.parametrize("required", [True, False])
def test_optional_packages_do_not_skip_a_required_notebook(monkeypatch, tmp_path, required):
    """A notebook that needs an optional package that is not installed fails when the notebooks must be executed, and
    is skipped otherwise: when its code names WFDB-x, and when a cell reaches a tool of third_party/."""
    nbformat = pytest.importorskip("nbformat")
    pytest.importorskip("nbclient")
    sys.path.insert(0, str(ROOT / "python" / "tests"))
    import importlib.util

    import optional_deps
    import test_notebooks
    path = tmp_path / "nb.ipynb"
    nbformat.write(nbformat.v4.new_notebook(cells=[nbformat.v4.new_code_cell("import wfdbx")]), path)
    ran = []

    class Client:
        def __init__(self, *args, **kwargs):
            pass

        def execute(self):
            ran.append(True)
            raise CellError("ModuleNotFoundError: No module named 'oset_wavedet'")

    class CellError(Exception):
        pass

    monkeypatch.setattr(test_notebooks, "REQUIRED", required)
    monkeypatch.setattr(test_notebooks.nbclient, "NotebookClient", Client)
    monkeypatch.setattr(test_notebooks.nbclient.exceptions, "CellExecutionError", CellError)
    monkeypatch.setitem(sys.modules, "wfdbx", None)          # not installed (simulated)
    real = importlib.util.find_spec
    monkeypatch.setattr(importlib.util, "find_spec", lambda name, *a: None if name == "oset_wavedet" else real(name, *a))
    with pytest.raises(CellError if required else pytest.skip.Exception):
        test_notebooks.test_notebook_runs(path)
    assert bool(ran) == required                             # WFDB-x named: skipped before it runs, or executed
    monkeypatch.setattr(optional_deps, "WFDB_USERS", re.compile("(?!)"))
    with pytest.raises(CellError if required else pytest.skip.Exception):
        test_notebooks.test_notebook_runs(path)
    assert ran


def test_dev_extra_declares_the_notebook_packages():
    text = (ROOT / "python" / "pyproject.toml").read_text()
    dev = next(ln for ln in text.splitlines() if ln.startswith("dev = "))
    for package in ("nbformat", "nbclient", "ipykernel", "pytest", "ruff"):
        assert f'"{package}' in dev, f"the dev extra does not declare {package}"
