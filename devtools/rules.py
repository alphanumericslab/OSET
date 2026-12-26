"""The project rules of the OSET code base, checked on the shipped tree.

Every function is tested, exists in both languages, is documented and sits in the folder of its domain; the
deprecated wrappers warn and point to an existing function; the code files have snake_case names; the Python
package imports only its declared dependencies. The code base gate (python/tests/test_codebase.py) runs every
rule; a contributor who adds a function without a test, without its counterpart or with an undeclared import
gets a failing gate.

Rules (each returns a list of findings; an empty list means the rule holds):

  untested      Shipped MATLAB functions and public Python functions without a test. A function is tested when
                it has a parity case (tests/reference/cases/<function>.json), or when a test file of its language
                (matlab/tests, python/tests) uses it: calls it, names it in a string literal that is exactly its
                name (the stored-reference cases call the functions by name), or, in MATLAB, replays its stored
                references (tests/reference/python_data*/<function>/). A name in a comment or a docstring does
                not count. Exemptions: rows `matlab` / `python` of devtools/test_exemptions.csv.
  pairing       MATLAB functions without a Python counterpart of the same name (and vice versa) that are listed
                neither in docs/language_gaps.csv nor as `pairing` rows of devtools/test_exemptions.csv.
                Signatures and defaults are not compared here (the parity cases and the manual check do that).
  docs          Folders without a README.md; MATLAB functions without a help header (at least 40 characters);
                public Python functions without a docstring.
  layout        Python modules and MATLAB files that do not mirror each other: a function in
                python/src/oset/<domain>/<subpackage>/ must be in matlab/tools/<domain>/<subpackage>/ (a
                Python-only subpackage, whose functions are all in docs/language_gaps.csv, has none).
  deprecated    MATLAB files in matlab/tools/deprecated that do not say they are deprecated, do not warn (or
                error), or do not call an existing function (unless deprecations.csv documents that there is no
                replacement); deprecations.csv rows without a file (unless on hold) or with a target missing
                from matlab/tools.
  naming        Code files with names that are not snake_case (matlab/, python/, devtools/, cpp/; the deprecated
                wrappers keep their legacy names), other than the `naming` rows of devtools/test_exemptions.csv.
  dependencies  Imports of the oset package that are not required dependencies of python/pyproject.toml; an
                optional dependency (an extra) is never imported by an import statement, it is loaded on demand
                through oset/_optional.py.

Usage (from the repository root):
    python devtools/rules.py               # every rule; exit 1 if any has findings
    python devtools/rules.py --check NAME  # one rule

Reza Sameni, 2026
The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from __future__ import annotations

import argparse
import ast
import csv
import functools
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from codebase import (
    PY_DOMAINS,
    ROOT,
    SNAKE,
    function_uses,
    m_files,
    m_info,
    names,
    py_docstring,
    py_public,
    shipped_functions,
    shipped_tree,
    strip_matlab,
    subpackages,
)

README_DIRS = ["", "matlab", "matlab/tools", "matlab/tools/deprecated", "matlab/examples", "matlab/tests",
               "python", "python/src/oset", "python/examples", "python/notebooks", "python/tests",
               "datasets", "datasets/sample-data", "tests", "tests/reference", "devtools",
               "under-development", "third_party", "cpp", "docs"]
README_DIRS += [f"matlab/tools/{d}" for d in PY_DOMAINS] + [f"python/src/oset/{d}" for d in PY_DOMAINS]
README_DIRS += [f"{root}/{d}/{s}" for d, s in subpackages() for root in ("matlab/tools", "python/src/oset")]


@functools.cache
def deprecated_tree() -> dict[str, list[Path]]:
    """Name -> files of the deprecated MATLAB wrappers (matlab/tools/deprecated; obsolete/ is archived code)."""
    return names([p for p in m_files("matlab/tools/deprecated") if "obsolete" not in p.parts])


@functools.cache
def parity_functions() -> set[str]:
    """The functions that have a parity case file (tests/reference/cases/<function>.json)."""
    return {json.loads(p.read_text())["function"] for p in (ROOT / "tests" / "reference" / "cases").glob("*.json")}


@functools.cache
def exemptions() -> dict[tuple[str, str], str]:
    """(language, function) -> reason; language is matlab, python, notebook, matlab_example, pairing or naming."""
    p = ROOT / "devtools" / "test_exemptions.csv"
    if not p.exists():
        return {}
    with p.open() as f:
        return {(r["language"], r["function"]): r["reason"] for r in csv.DictReader(f)}


@functools.cache
def gaps() -> set[str]:
    """The functions that exist in one language only, with the reason (docs/language_gaps.csv)."""
    p = ROOT / "docs" / "language_gaps.csv"
    if not p.exists():
        return set()
    with p.open() as f:
        return {r["function"] for r in csv.DictReader(f)}


def check_untested() -> list[str]:
    """Shipped MATLAB functions and public Python functions without a test: no parity case and no test file of
    the language that uses the function (a call, a string literal that is exactly its name, or, in MATLAB, its
    stored references replayed); a name in a comment or a docstring does not count. Exemptions: rows `matlab` /
    `python` of devtools/test_exemptions.csv."""
    ex, par, uses = exemptions(), parity_functions(), function_uses()
    out = []
    for n in sorted(shipped_functions()):
        if n not in par and not uses[n]["matlab_tests"] and ("matlab", n) not in ex:
            out.append(f"matlab: {n}")
    for n in sorted(py_public()):
        if n not in par and not uses[n]["python_tests"] and ("python", n) not in ex:
            out.append(f"python: {n}")
    return out


def check_pairing() -> list[str]:
    """MATLAB functions without a Python counterpart of the same name, and vice versa, that are listed neither in
    docs/language_gaps.csv nor as `pairing` rows of devtools/test_exemptions.csv."""
    ml, py, g = set(shipped_functions()), set(py_public()), gaps()
    ex = exemptions()
    out = [f"MATLAB only: {n}" for n in sorted(ml - py - g) if ("pairing", n) not in ex]
    out += [f"Python only: {n}" for n in sorted(py - ml - g) if ("pairing", n) not in ex]
    return out


def check_docs() -> list[str]:
    """Folders without a README.md; MATLAB functions without a help header; public Python functions without a
    docstring."""
    out = [f"missing README.md in {d or '.'}/" for d in README_DIRS
           if (ROOT / d).is_dir() and not (ROOT / d / "README.md").exists()]
    for _, p in sorted(shipped_functions().items()):
        if len(m_info(p)["help"].strip()) < 40:
            out.append(f"matlab help header missing or too short: {p.relative_to(ROOT)}")
    for n, p in sorted(py_public().items()):
        if p.exists() and not py_docstring(p, n):
            out.append(f"python docstring missing: {n} ({p.relative_to(ROOT)})")
    return out


def check_layout() -> list[str]:
    """A function of both languages is in the same place: matlab/tools/<domain>[/<subpackage>]/<f>.m and
    python/src/oset/<domain>[/<subpackage>]/<f>.py; every MATLAB function is in a domain folder."""
    out = []
    ml = shipped_functions()
    for n, py in sorted(py_public().items()):
        rel = py.relative_to(ROOT / "python" / "src" / "oset").parent
        if n in ml:
            mrel = ml[n].relative_to(ROOT / "matlab" / "tools").parent
            if mrel != rel:
                out.append(f"{n}: matlab/{mrel}/ vs python/src/oset/{rel}/")
    for _, p in sorted(ml.items()):
        if len(p.relative_to(ROOT / "matlab" / "tools").parts) < 2:
            out.append(f"{p.relative_to(ROOT)}: not in a domain folder")
    for d, s in subpackages():
        if not (ROOT / "matlab" / "tools" / d / s).is_dir():
            # a Python-only subpackage is allowed when every function of it is a listed language gap
            only = {n for n, py in py_public().items()
                    if py.relative_to(ROOT / "python" / "src" / "oset").parent.as_posix() == f"{d}/{s}"}
            if not only or not only <= gaps():
                out.append(f"oset.{d}.{s} has no matlab/{d}/{s}/ folder")
    return out


def check_deprecated() -> list[str]:
    """The deprecated MATLAB wrappers (matlab/tools/deprecated) say that they are deprecated, warn or error, and
    call an existing function (unless deprecations.csv documents that there is no replacement); the rows of
    deprecations.csv have their file (unless on hold) and an existing target."""
    dep, shipped = deprecated_tree(), set(shipped_tree())
    out = []
    table = ROOT / "deprecations.csv"
    if not table.exists():
        return ["deprecations.csv is missing"] if dep else []
    with table.open() as f:
        rows = list(csv.DictReader(f))
    decision = {r["old_name"]: r["decision"] for r in rows}
    for n, ps in sorted(dep.items()):
        info = m_info(ps[0])
        if "deprecated" not in info["text"].lower():
            out.append(f"matlab/tools/deprecated/{n}.m: does not say it is deprecated")
        if not re.search(r"\b(warning|error)\s*\(", strip_matlab(info["text"])):
            out.append(f"matlab/tools/deprecated/{n}.m: no deprecation warning or error")
        without = decision.get(n, "").startswith("deprecated")  # documented: no replacement
        if not without and not ((info["used"] & shipped) or (info["used"] & set(dep) - {n})):
            out.append(f"matlab/tools/deprecated/{n}.m: calls no OSET function")
    for r in rows:
        if r["decision"].startswith("on hold"):
            continue
        if r["old_name"] not in dep:
            out.append(f"deprecations.csv: {r['old_name']} has no file in matlab/tools/deprecated")
        if r["new_name"] and r["new_name"] not in shipped:
            out.append(f"deprecations.csv: target {r['new_name']} of {r['old_name']} is not in matlab/")
    listed = {r["old_name"] for r in rows}
    for n in sorted(set(dep) - listed):
        out.append(f"matlab/tools/deprecated/{n}.m is not listed in deprecations.csv")
    return out


NAMING_ROOTS = ["matlab", "python", "devtools", "cpp"]
CODE_EXT = {".m", ".py", ".ipynb", ".c", ".cpp", ".h", ".sh"}


def check_naming() -> list[str]:
    """Code files with names that are not snake_case, outside the folders meant for legacy names
    (matlab/tools/deprecated/); exemptions: the `naming` rows of devtools/test_exemptions.csv."""
    allowed = {fn for (lang, fn) in exemptions() if lang == "naming"}
    out = []
    for root in NAMING_ROOTS:
        for p in sorted((ROOT / root).rglob("*")):
            if (p.suffix not in CODE_EXT or "deprecated" in p.relative_to(ROOT).parts[:3]
                    or "__pycache__" in p.parts or ".ipynb_checkpoints" in p.parts):
                continue
            stem = p.stem.lstrip("_")
            if stem != "__init__" and p.stem != "__init__" and not SNAKE.match(stem) and p.stem not in allowed:
                out.append(f"{p.relative_to(ROOT)}")
    out += [f"python function: {n}" for n in sorted(py_public()) if not SNAKE.match(n) and n not in allowed]
    return out


# the import names of distributions whose import differs from their name (pyproject.toml dependencies)
IMPORT_NAMES = {"pywavelets": "pywt", "wfdb-x": "wfdbx"}


def _requirement_names(block: str) -> set[str]:
    block = re.sub(r"#[^\n]*", "", block)
    return {re.split(r"[<>=!~\[; ]", q)[0].lower() for q in re.findall(r"[\"']([^\"']+)[\"']", block)}


def check_dependencies() -> list[str]:
    """The oset package imports only the standard library and the required dependencies declared in
    python/pyproject.toml: a plain `pip install` brings everything except the optional extras. An optional
    dependency is never imported by an import statement: it is loaded on demand through oset/_optional.py
    (importlib), which raises an ImportError with the install command when it is missing. A new third-party
    import must be added as a required dependency."""
    text = (ROOT / "python" / "pyproject.toml").read_text()
    block = re.search(r"(?ms)^dependencies\s*=\s*\[(.*?)\]", text)
    declared = _requirement_names(block.group(1)) if block else set()
    extras = re.search(r"(?ms)^\[project\.optional-dependencies\](.*?)(?=^\[)", text)
    optional = {IMPORT_NAMES.get(d, d.replace("-", "_"))
                for m in re.finditer(r"(?ms)^(\w+)\s*=\s*\[(.*?)\]", extras.group(1) if extras else "")
                if m.group(1) != "dev" for d in _requirement_names(m.group(2)) if d != "oset"}
    allowed = {IMPORT_NAMES.get(d, d.replace("-", "_")) for d in declared} | set(sys.stdlib_module_names) | {"oset"}
    out = []
    for f in sorted((ROOT / "python" / "src" / "oset").rglob("*.py")):
        for node in ast.walk(ast.parse(f.read_text(encoding="utf-8"))):
            if isinstance(node, ast.Import):
                mods = [a.name for a in node.names]
            elif isinstance(node, ast.ImportFrom) and node.level == 0 and node.module:
                mods = [node.module]
            else:
                continue
            for name in mods:
                if name.split(".")[0] in optional:
                    out.append(f"{f.relative_to(ROOT).as_posix()}:{node.lineno}: imports {name}, an optional "
                               "dependency: load it through oset._optional (e.g. require_wfdbx)")
                elif name.split(".")[0] not in allowed:
                    out.append(f"{f.relative_to(ROOT).as_posix()}:{node.lineno}: imports {name}, which is not a "
                               "required dependency in python/pyproject.toml")
    return out


RULES = {
    "untested": check_untested, "pairing": check_pairing, "docs": check_docs, "layout": check_layout,
    "deprecated": check_deprecated, "naming": check_naming, "dependencies": check_dependencies,
}
# what to do about a finding of each rule (shown by the code base gate)
REPAIR = {
    "untested": "add a unit test (matlab/tests/unit, python/tests/unit) or a parity case (tests/reference/cases)",
    "pairing": "add the function in the other language, or list it with the reason in docs/language_gaps.csv",
    "docs": "add the README.md, the MATLAB help header or the Python docstring (docs/code-comments.md)",
    "layout": "move the file so that matlab/tools/<domain>/<subpackage>/ and python/src/oset/<domain>/<subpackage>/ agree",
    "deprecated": "complete the wrapper in matlab/tools/deprecated or its row of deprecations.csv",
    "naming": "rename the file in snake_case (or move a legacy-named wrapper to matlab/tools/deprecated)",
    "dependencies": "declare the import in python/pyproject.toml, or load an optional one through oset/_optional.py",
}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", choices=list(RULES), help="run one rule only")
    a = ap.parse_args()
    total = 0
    for name in ([a.check] if a.check else RULES):
        found = RULES[name]()
        total += len(found)
        print(f"{name}: {len(found) or 'ok'}")
        for x in found:
            print(f"  {x}")
        if found:
            print(f"  -> {REPAIR[name]}")
    return 1 if total else 0


if __name__ == "__main__":
    sys.exit(main())
