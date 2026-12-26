"""Select the tests and references affected by a change, from a dependency graph of the code base.

The graph has one node per file: MATLAB functions, examples and tests; Python modules, examples,
tests and notebooks; sample data. An edge A -> B means that A uses B:
- MATLAB: an identifier (outside comments; string contents included, for feval and data names) that
  is the name of a MATLAB function file (`oset_ref.<name>` for the test package);
- Python: imports resolved to the module that defines the imported name (not to the package
  `__init__.py` that re-exports it), attributes of imported oset modules, and local helper modules
  (`reference`, `_signals`, `oset_examples`); notebooks are parsed from their code cells;
- data: a string that names a file of datasets/sample-data or datasets/predesigned (e.g.
  `load_sample("ecg_0005")`);
- stored references: a file that names one of the folders tests/reference/python_data,
  python_data_measure, ecg_diagnosis_data or datasets/predesigned depends on every file of that folder
  (the tests read them through computed paths or a glob);
- third-party tools: the MATLAB files of third_party/ are nodes like the other MATLAB files, and a
  Python file that names an optional package of third_party/<tool>/python/src (e.g. `oset_wavedet`,
  also in a string, as oset._optional does) depends on every file of that package.
The parity cases (tests/reference/cases/*.json) depend on both implementations of their function, on
the functions passed as arguments and on their inputs; the paired examples (tests/reference/examples/
parity.json) on their MATLAB and Python scripts; a change of parity.json itself selects every paired
example.

A change affects everything that depends on the changed files, transitively (the functions they call
are not affected). The script prints, per language, the unit tests, parity cases, paired examples and
notebooks to run, and the MATLAB references to regenerate when a change is meant to change results.
Changes to the test machinery (parity runners, +oset_ref, conftest, package __init__ files, setup_oset,
pyproject) select the full suite of that language. The code base gate (python/tests/test_codebase.py) is
always selected.

Limits (the selection over-approximates, but can miss): calls built at run time (feval of a computed
name, getattr), data or input files named by computed strings (f-strings, sprintf), and code outside
the scanned folders (matlab/, python/, tests/reference, third_party/, datasets/sample-data and
datasets/predesigned; not benchmarks/, cpp/, docs/ or devtools/, whose own checks are the code base
gate). Run the full suite from time to time.

Usage (from the repository root):
    python devtools/impact.py                      # files changed in the working tree (git)
    python devtools/impact.py --since HEAD~3       # files changed since a commit
    python devtools/impact.py FILE [FILE ...]      # given files (a path that does not exist is an error)
    python devtools/impact.py -f NAME [NAME ...]   # given functions (both languages); the names are
                                                   # separate words (a quoted "a b" or "a,b" is split),
                                                   # and a name that is no function is an error
    options: --run {python,matlab,all}  run the selected tests
             --regenerate               regenerate the selected MATLAB references first (only when
                                        the change is meant to change results)
             --graph FILE               save the graph (JSON: file -> files it uses)
             --why FILE                 show the dependency chain from a changed file to FILE
    MATLAB executable: $OSET_MATLAB (default /Applications/MATLAB_R2024b.app/bin/matlab); reference
    generators (--regenerate): tests/reference/generate_reference.m and example_reference.m

Reza Sameni, 2026
The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from __future__ import annotations

import argparse
import ast
import json
import os
import re
import subprocess
import sys
import tempfile
from collections import defaultdict, deque
from pathlib import Path

NEW = Path(__file__).resolve().parents[1]
MATLAB_DIRS = ["matlab/tools", "matlab/examples", "matlab/tests", "tests/reference", "third_party"]
MATLAB_FILES = ["matlab/setup_oset.m"]
PYTHON_DIRS = ["python/src/oset", "python/examples", "python/tests"]
# the MATLAB reference generators (generate_reference.m, example_reference.m), used by --regenerate
GEN = NEW / "tests" / "reference"
NOTEBOOK_DIR = "python/notebooks"
DATA_DIRS = ["datasets/sample-data", "datasets/predesigned"]  # indexed by file stem
# folders read through computed paths (the stored references; the predesigned filters, which the tests list with
# a glob): a file that names the folder depends on all its files
REFERENCE_DIRS = ["tests/reference/python_data_measure", "tests/reference/python_data",
                  "tests/reference/ecg_diagnosis_data", "datasets/predesigned"]
THIRD_PARTY = "third_party"  # optional Python packages: third_party/<tool>/python/src/<package>/
EXAMPLES_SPEC = "tests/reference/examples/parity.json"
LOCAL_PY_DIRS = ["python/examples", "python/tests", "python/tests/unit"]
GLOBAL = {
    "python": [r"python/tests/(reference|conftest|test_parity|test_examples|test_notebooks)\.py$",
               r"python/tests/unit/conftest\.py$", r"python/pyproject\.toml$", r"python/src/oset/.*__init__\.py$"],
    "matlab": [r"matlab/tests/(test_parity|run_matlab_tests)\.m$", r"tests/reference/\+oset_ref/",
               r"tests/reference/rng_recorder/.*\.m$", r"matlab/setup_oset\.m$"],
}
GATE = "tests/test_codebase.py"
MATLAB = os.environ.get("OSET_MATLAB", "/Applications/MATLAB_R2024b.app/bin/matlab")
TOKEN = re.compile(r"[A-Za-z]\w*(?:\.[A-Za-z]\w*)*")


def rel(p: Path) -> str:
    return p.relative_to(NEW).as_posix()


def files(dirs: list[str], pattern: str) -> list[Path]:
    out = []
    for d in dirs:
        out += [p for p in (NEW / d).rglob(pattern) if "__pycache__" not in p.parts
                and ".ipynb_checkpoints" not in p.parts]
    return sorted(set(out))


# ----------------------------------------------------------------------------------------- MATLAB
def strip_matlab_comments(text: str) -> str:
    """Remove comments (% to the end of the line, %{ ... %} blocks); string contents are kept."""
    out, block = [], False
    for line in text.splitlines():
        s = line.strip()
        if s == "%{":
            block = True
            continue
        if block:
            block = s != "%}"
            continue
        quote, cut = None, len(line)
        for i, ch in enumerate(line):
            if quote:
                if ch == quote:
                    quote = None
            elif ch == "%":
                cut = i
                break
            elif ch == '"':
                quote = '"'
            elif ch == "'" and not (i and (line[i - 1].isalnum() or line[i - 1] in ")]}_.'")):
                quote = "'"  # a quote after a value is a transpose
        out.append(line[:cut])
    return "\n".join(out)


def matlab_names(paths: list[Path]) -> dict[str, list[str]]:
    names = defaultdict(list)
    for p in paths:
        pkg = [part[1:] for part in p.parts if part.startswith("+")]
        names[".".join(pkg + [p.stem])].append(rel(p))
        if pkg and p.parent.name == "private":  # called by its bare name inside the package
            names[p.stem].append(rel(p))
    return names


# ----------------------------------------------------------------------------------------- Python
def module_name(p: Path) -> str:
    parts = p.relative_to(NEW / "python/src").with_suffix("").parts
    return ".".join(parts[:-1] if parts[-1] == "__init__" else parts)


class PythonIndex:
    def __init__(self, src_files: list[Path]):
        self.module_file = {module_name(p): rel(p) for p in src_files}
        self.defs = defaultdict(list)  # name -> [(module, file)]
        for p in src_files:
            try:
                tree = ast.parse(p.read_text())
            except SyntaxError:
                continue
            for node in tree.body:
                names = []
                if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
                    names = [node.name]
                elif isinstance(node, (ast.Assign, ast.AnnAssign)):
                    targets = node.targets if isinstance(node, ast.Assign) else [node.target]
                    names = [t.id for t in targets if isinstance(t, ast.Name)]
                for n in names:
                    if p.name != "__init__.py":
                        self.defs[n].append((module_name(p), rel(p)))

    def under(self, base: str) -> list[str]:
        return [f for m, f in self.module_file.items() if m == base or m.startswith(base + ".")]

    def resolve(self, base: str, name: str) -> tuple[set[str], str | None]:
        """Files defining `name` under the module or package `base`; a submodule name is returned as
        the second value (to bind an alias)."""
        sub = f"{base}.{name}"
        if sub in self.module_file:
            return ({self.module_file[sub]} if not self.module_file[sub].endswith("__init__.py") else set()), sub
        hits = {f for m, f in self.defs.get(name, []) if m == base or m.startswith(base + ".")}
        return (hits or set(self.under(base))), None


def python_deps(source: str, path: Path, index: PythonIndex, data: dict[str, list[str]]) -> set[str]:
    try:
        tree = ast.parse(source)
    except SyntaxError:  # fall back to the names defined in the package
        return {f for tok in set(TOKEN.findall(source)) for _, f in index.defs.get(tok, [])}
    deps, aliases = set(), {}  # alias -> oset module path

    def local_module(name: str) -> None:
        top = name.split(".")[0]
        for d in [path.parent] + [NEW / x for x in LOCAL_PY_DIRS]:
            if (d / f"{top}.py").exists():
                deps.add(rel(d / f"{top}.py"))
                return

    pkg = module_name(path) if path.is_relative_to(NEW / "python/src") else ""
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom):
            mod = node.module or ""
            if node.level:  # relative import inside the package
                base = pkg.split(".") if path.name == "__init__.py" else pkg.split(".")[:-1]
                base = base[:len(base) - node.level + 1]
                mod = ".".join(base + ([mod] if mod else []))
            if mod == "oset" or mod.startswith("oset."):
                for a in node.names:
                    if a.name == "*":
                        deps.update(index.under(mod))
                        continue
                    hits, sub = index.resolve(mod, a.name)
                    deps.update(hits)
                    if sub:
                        aliases[a.asname or a.name] = sub
            elif mod:
                local_module(mod)
        elif isinstance(node, ast.Import):
            for a in node.names:
                if a.name == "oset" or a.name.startswith("oset."):
                    aliases[a.asname or a.name.split(".")[0]] = a.name if a.asname else "oset"
                    if a.name in index.module_file and not index.module_file[a.name].endswith("__init__.py"):
                        deps.add(index.module_file[a.name])
                else:
                    local_module(a.name)
        elif isinstance(node, ast.Attribute):
            chain, cur = [], node
            while isinstance(cur, ast.Attribute):
                chain.append(cur.attr)
                cur = cur.value
            if isinstance(cur, ast.Name) and cur.id in aliases:
                base = aliases[cur.id]
                for comp in reversed(chain):
                    hits, sub = index.resolve(base, comp)
                    if sub:
                        base = sub
                        deps.update(hits)
                        continue
                    deps.update(hits)
                    break
        elif isinstance(node, ast.Constant) and isinstance(node.value, str) and len(node.value) < 200:
            for tok in TOKEN.findall(node.value):
                deps.update(data.get(tok.split(".")[0], []))
    return deps


def notebook_source(p: Path) -> str:
    cells = json.loads(p.read_text()).get("cells", [])
    code = ["".join(c["source"]) for c in cells if c.get("cell_type") == "code"]
    return "\n".join(line for line in "\n".join(code).splitlines() if not line.lstrip().startswith(("%", "!")))


# ------------------------------------------------------------------------------------------ graph
def case_args(a, inputs: set[str], funcs: set[str]) -> None:
    """Collect the input files and the function names used by the arguments of a parity case."""
    if isinstance(a, dict):
        if "input" in a:
            inputs.add(f"tests/reference/inputs/{a['input']}.mat")
        if "func" in a:
            funcs.add(a["func"])
        if "path" in a:  # a file or record under inputs/ (e.g. wfdb/rec16.hea and .dat)
            base = NEW / "tests/reference/inputs" / a["path"]
            inputs.update(rel(q) for q in base.parent.glob(base.name + "*"))
        for v in a.values():
            case_args(v, inputs, funcs)
    elif isinstance(a, list):
        for v in a:
            case_args(v, inputs, funcs)


class Graph:
    def __init__(self):
        ml_files = files(MATLAB_DIRS, "*.m") + [NEW / f for f in MATLAB_FILES if (NEW / f).exists()]
        py_src = files(["python/src/oset"], "*.py")
        py_files = files(PYTHON_DIRS, "*.py")
        notebooks = files([NOTEBOOK_DIR], "*.ipynb")
        self.data = defaultdict(list)
        for d in DATA_DIRS:
            for p in (NEW / d).rglob("*"):
                if p.is_file() and p.suffix != ".md":
                    self.data[p.stem].append(rel(p))
        self.ml_names = matlab_names(ml_files)
        self.py = PythonIndex(py_src)
        self.uses: dict[str, set[str]] = {}
        for p in ml_files:
            toks = set(TOKEN.findall(strip_matlab_comments(p.read_text(errors="replace"))))
            dep = set()
            for t in toks:
                for k in (t, t.split(".")[0]):
                    dep.update(self.ml_names.get(k, []))
                    dep.update(self.data.get(k, []))
            self.uses[rel(p)] = dep - {rel(p)}
        for p in py_files:
            self.uses[rel(p)] = python_deps(p.read_text(errors="replace"), p, self.py, self.data) - {rel(p)}
        for p in notebooks:
            self.uses[rel(p)] = python_deps(notebook_source(p), p, self.py, self.data)
        self._folder_edges({rel(p): p for p in ml_files + py_files} | {rel(p): p for p in notebooks})
        self.cases = self._cases()
        self.examples = self._examples()
        self.used_by = defaultdict(set)
        for a, bs in self.uses.items():
            for b in bs:
                self.used_by[b].add(a)

    def _folder_edges(self, nodes: dict[str, Path]) -> None:
        """Edges to the files that the code reads through computed paths: the stored references (a file that
        names the folder uses every file of it) and the optional Python packages of third_party/ (a Python file
        that names the package uses every file of it)."""
        groups = []  # (word that names the group, its files, languages of the files that can use it)
        for d in REFERENCE_DIRS:
            members = {rel(p) for p in (NEW / d).rglob("*") if p.is_file() and "__pycache__" not in p.parts}
            groups.append((re.compile(rf"\b{re.escape(Path(d).name)}\b"), members, (".py", ".m", ".ipynb")))
        for pkg in sorted((NEW / THIRD_PARTY).glob("*/python/src/*")):
            if pkg.is_dir():
                members = {rel(p) for p in pkg.parents[1].rglob("*") if p.is_file() and "__pycache__" not in p.parts}
                groups.append((re.compile(rf"\b{re.escape(pkg.name)}\b"), members, (".py", ".ipynb")))
        for f, p in nodes.items():
            if any(f.startswith(d + "/") for d in REFERENCE_DIRS):
                continue  # the generators kept beside the references are not their users
            text = p.read_text(errors="replace")
            if p.suffix == ".m":
                text = strip_matlab_comments(text)
            for word, members, suffixes in groups:
                if p.suffix in suffixes and word.search(text):
                    self.uses[f] = self.uses.get(f, set()) | (members - {f})

    def _cases(self) -> list[dict]:
        out = []
        for path in sorted((NEW / "tests/reference/cases").glob("*.json")):
            spec = json.loads(path.read_text())
            fn = spec["function"]
            py = spec.get("python", f"oset.{spec['domain']}.{fn}")
            base, _, name = py.rpartition(".")
            ml = set(self.ml_names.get(fn, []))
            pyf = self.py.resolve(base, name)[0] if name else set()
            inputs, funcs = set(), set()
            for c in spec["cases"]:
                case_args(c.get("args", []), inputs, funcs)
            for f in funcs:
                ml.update(self.ml_names.get(f, []))
                pyf.update(f2 for _, f2 in self.py.defs.get(f, []))
            out.append({"function": fn, "json": rel(path), "ids": [f"{fn}/{c['name']}" for c in spec["cases"]],
                        "matlab": ml, "python": pyf, "inputs": inputs,
                        "data": {rel(p) for p in (NEW / "tests/reference/data" / fn).glob("*.mat")}})
        return out

    def _examples(self) -> list[dict]:
        spec = json.loads((NEW / EXAMPLES_SPEC).read_text())["examples"]
        return [{"example": s["example"], "matlab": s.get("matlab", f"matlab/examples/{s['example']}.m"),
                 "python": s.get("python", f"python/examples/{s['example']}.py"),
                 "reference": f"tests/reference/examples/{s['example'].replace('/', '__')}.mat"} for s in spec]

    def affected(self, changed: set[str]) -> dict[str, str | None]:
        """Changed files and their transitive dependents (value: the file it was reached from)."""
        seen = {f: None for f in changed}
        queue = deque(changed)
        while queue:
            f = queue.popleft()
            for g in self.used_by.get(f, ()):
                if g not in seen:
                    seen[g] = f
                    queue.append(g)
        return seen


# -------------------------------------------------------------------------------------- selection
def select(g: Graph, changed: set[str]) -> dict:
    hit = g.affected(changed)
    full = {lang: sorted(f for f in changed if any(re.search(p, f) for p in pats)) for lang, pats in GLOBAL.items()}
    sel = {"changed": sorted(changed), "affected": hit, "full": full}
    sel["matlab_unit"] = sorted(f for f in hit if re.match(r"matlab/tests/unit/test_\w+\.m$", f))
    sel["python_unit"] = sorted(f for f in hit if re.match(r"python/tests/unit/test_\w+\.py$", f))
    sel["notebooks"] = sorted(f for f in hit if f.endswith(".ipynb"))
    ml_cases, py_cases, regen = [], [], []
    for c in g.cases:
        own = {c["json"]} | c["inputs"] | c["data"]
        ml_hit = bool((c["matlab"] | own) & hit.keys())
        py_hit = bool((c["python"] | own) & hit.keys())
        if ml_hit:
            ml_cases.append(c["function"])
            if c["matlab"] & hit.keys() or c["json"] in hit or c["inputs"] & hit.keys():
                regen.append(c["function"])
        if ml_hit or py_hit:
            py_cases += c["ids"]
    sel.update(matlab_cases=sorted(set(ml_cases)), python_cases=py_cases, regenerate=sorted(set(regen)))
    ex_ml, ex_py = [], []
    spec_hit = EXAMPLES_SPEC in hit  # the compared variables or tolerances changed: every paired example
    for e in g.examples:
        ml_hit, py_hit = e["matlab"] in hit, e["python"] in hit or e["reference"] in hit or spec_hit
        if ml_hit:
            ex_ml.append(e["example"])
        if ml_hit or py_hit:
            ex_py.append(e["example"])
    sel.update(examples_regenerate=ex_ml, examples=ex_py)
    return sel


def python_targets(sel: dict) -> list[str]:
    """pytest node ids, relative to python/."""
    nb = NEW / NOTEBOOK_DIR
    t = [f[len("python/"):] for f in sel["python_unit"]]
    t += [f"tests/test_parity.py::test_parity[{i}]" for i in sel["python_cases"]]
    t += [f"tests/test_examples.py::test_example_matches_matlab[{e}]" for e in sel["examples"]]
    t += [f"tests/test_notebooks.py::test_notebook_runs[{(NEW / f).relative_to(nb).with_suffix('').as_posix()}]"
          for f in sel["notebooks"] if (NEW / f).is_relative_to(nb)]   # not the notebooks of under-development/
    return t + [GATE]


def matlab_script(sel: dict, regenerate: bool) -> str:
    setup = [f"root = '{NEW}';", ("restoredefaultpath; addpath(fullfile(root, 'matlab')); setup_oset('nosave'); "
              "set(groot, 'DefaultFigureVisible', 'off');"),  # tests and examples draw figures: keep them off screen
             ("addpath(fullfile(root, 'tests', 'reference'), fullfile(root, 'matlab', 'tests'), "
              "fullfile(root, 'matlab', 'tests', 'unit'));")]
    lines = list(setup)
    # the examples clear the base workspace, so the setup is repeated after the regeneration
    if regenerate and sel["regenerate"]:
        names = ", ".join(f"'{f}'" for f in sel["regenerate"])
        lines.append(f"cd('{GEN}'); generate_reference({{{names}}}); cd('{NEW}');")
    if regenerate and sel["examples_regenerate"]:
        names = ", ".join(f"'{e}'" for e in sel["examples_regenerate"])
        lines.append(f"cd('{GEN}'); example_reference({{{names}}}); cd('{NEW}');")
        lines += setup
    if sel["full"]["matlab"]:
        lines.append("run(fullfile(root, 'matlab', 'tests', 'run_matlab_tests.m'));")
        return "\n".join(lines)
    lines.append("suite = matlab.unittest.Test.empty;")
    for f in sel["matlab_unit"]:
        lines.append(f"suite = [suite, testsuite(fullfile(root, '{f}'))];")
    for fn in sel["matlab_cases"]:
        lines.append(f"suite = [suite, testsuite(fullfile(root, 'matlab', 'tests', 'test_parity.m'), "
                     f"'ParameterName', '{fn}__*')];")
    lines += ["results = run(suite); disp(table(results));",
              ("fprintf('%d passed, %d failed, %d incomplete\\n', nnz([results.Passed]), "
               "nnz([results.Failed]), nnz([results.Incomplete]));"),
              "if any([results.Failed]) || any([results.Incomplete]), exit(1); end"]
    return "\n".join(lines)


def report(sel: dict) -> None:
    def show(title, items, n=40):
        print(f"\n{title} ({len(items)})")
        for x in items[:n]:
            print(f"  {x}")
        if len(items) > n:
            print(f"  ... and {len(items) - n} more")
    print(f"Changed files: {len(sel['changed'])}; affected files: {len(sel['affected'])}")
    for lang in ("python", "matlab"):
        if sel["full"][lang]:
            print(f"\n** {lang}: the test machinery changed ({', '.join(sel['full'][lang][:3])}...): "
                  f"--run uses the full {lang} suite **")
    show("MATLAB unit tests", sel["matlab_unit"])
    show("MATLAB parity functions", sel["matlab_cases"])
    show("Python unit tests", sel["python_unit"])
    show("Python parity cases", sel["python_cases"], 20)
    show("Paired examples (Python vs MATLAB reference)", sel["examples"])
    show("Notebooks", sel["notebooks"])
    if sel["regenerate"] or sel["examples_regenerate"]:
        print("\nIf the change is meant to change results, regenerate first (MATLAB, then rerun):")
        if sel["regenerate"]:
            names = ", ".join(f"'{f}'" for f in sel["regenerate"])
            print(f"  cd {GEN}; generate_reference({{{names}}})")
        if sel["examples_regenerate"]:
            names = ", ".join(f"'{e}'" for e in sel["examples_regenerate"])
            print(f"  cd {GEN}; example_reference({{{names}}})")
        print("  (or: devtools/impact.py ... --regenerate --run matlab)")
    print("\nRun: devtools/impact.py ... --run {python,matlab,all}")


# ------------------------------------------------------------------------------------------- main
def git_changed(since: str | None) -> set[str]:
    def git(*args):
        return subprocess.run(["git", "-C", str(NEW), *args], capture_output=True, text=True, check=True).stdout
    top = Path(git("rev-parse", "--show-toplevel").strip())
    prefix = NEW.relative_to(top).as_posix() + "/" if NEW != top else ""
    names = git("diff", "--name-only", since).splitlines() if since else []
    for line in git("status", "--porcelain", "--untracked-files=all").splitlines():
        names += [s.strip().strip('"') for s in line[3:].split(" -> ")]
    return {n[len(prefix):] for n in names if n.startswith(prefix)}


def given_files(paths: list[str]) -> set[str]:
    """The given files, relative to the repository root (given relative to the current folder or to the root).
    A path that is no file of the repository raises ValueError (a mistyped path would select nothing)."""
    out, missing = set(), []
    for p in paths:
        q = next((c for c in (Path(p).resolve(), (NEW / p).resolve()) if c.exists() and c.is_relative_to(NEW)), None)
        if q is None:
            missing.append(p)
        else:
            out.add(q.relative_to(NEW).as_posix())
    if missing:
        raise ValueError("no such file in the repository: " + ", ".join(missing))
    return out


def function_files(g: Graph, names: list[str]) -> set[str]:
    """Files that define the functions `names` (both languages). Several names given as one string ("a b",
    "a,b": a quoted or unsplit shell variable) are split; a name that is no MATLAB or Python function raises
    ValueError, so that a mistyped name never falls back silently to the files changed in the working tree."""
    names = [n for name in names for n in re.split(r"[\s,;]+", name) if n]
    out, unknown = set(), []
    for fn in names:
        found = set(g.ml_names.get(fn, [])) | {f for _, f in g.py.defs.get(fn, [])}
        if not found:
            unknown.append(fn)
        out |= found
    if unknown:
        raise ValueError("-f: no MATLAB or Python function named " + ", ".join(repr(n) for n in unknown))
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("paths", nargs="*")
    ap.add_argument("--since")
    ap.add_argument("-f", "--function", nargs="+", default=[])
    ap.add_argument("--run", choices=["python", "matlab", "all"])
    ap.add_argument("--regenerate", action="store_true")
    ap.add_argument("--graph")
    ap.add_argument("--why")
    a = ap.parse_args(argv)
    try:
        changed = given_files(a.paths)
    except ValueError as err:
        ap.error(str(err))
    g = Graph()
    try:
        changed |= function_files(g, a.function)
    except ValueError as err:
        ap.error(str(err))
    if not changed:
        changed = git_changed(a.since)
    if a.graph:
        Path(a.graph).write_text(json.dumps({k: sorted(v) for k, v in sorted(g.uses.items())}, indent=1))
    sel = select(g, changed)
    if a.why:
        chain, f = [], a.why
        while f is not None and f in sel["affected"]:
            chain.append(f)
            f = sel["affected"][f]
        print(" <- ".join(reversed(chain)) if chain else f"{a.why} is not affected")
        return 0
    report(sel)
    sys.stdout.flush()
    status = 0
    if a.run in ("matlab", "all"):
        with tempfile.TemporaryDirectory() as d:
            tmp = Path(d) / "impact_run.m"
            tmp.write_text(matlab_script(sel, a.regenerate) + "\n")
            r = subprocess.run([MATLAB, "-batch", f"run('{tmp}')"], cwd=NEW, check=False)
        status |= r.returncode
    if a.run in ("python", "all"):
        targets = ["tests"] if sel["full"]["python"] else python_targets(sel)
        r = subprocess.run([sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider", *targets],
                           cwd=NEW / "python", check=False)
        status |= r.returncode
    return status


if __name__ == "__main__":
    sys.exit(main())
