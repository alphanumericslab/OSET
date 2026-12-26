"""Scan the OSET code base: the MATLAB functions and the public Python functions, and their helps.

Shared by the maintenance tools of devtools/ (folder_readmes.py) and by the code base audit of the development
tools. Paths are relative to the repository root (the folder that contains matlab/, python/ and devtools/).

Reza Sameni, 2026
The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from __future__ import annotations

import ast
import functools
import re
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SNAKE = re.compile(r"^[a-z][a-z0-9_]*$")
PY_DOMAINS = ("acoustic", "bp", "bss", "ecg", "eda", "eeg", "emg", "generic", "io", "plot", "ppg", "resp", "sqi")


def subpackages() -> list[tuple[str, str]]:
    """(domain, subpackage) of the oset package (directories with an __init__.py)."""
    return sorted((d, p.parent.name) for d in PY_DOMAINS
                  for p in (ROOT / "python" / "src" / "oset" / d).glob("*/__init__.py"))



def read(p: Path) -> str:
    b = p.read_bytes()
    try:
        return b.decode("utf-8")
    except UnicodeDecodeError:
        return b.decode("latin-1")


def strip_matlab(text: str) -> str:
    """Code without comments and string literals (approximate, good enough for call scanning)."""
    text = re.sub(r"^\s*%\{.*?^\s*%\}", "", text, flags=re.DOTALL | re.MULTILINE)
    out = []
    for line in text.splitlines():
        line = re.sub(r"\.\.\..*$", "", line)
        res, i, prev = [], 0, ""
        while i < len(line):
            c = line[i]
            if c == "%":
                break
            if c == "'" and not (prev and (prev.isalnum() or prev in ")]}_.'")):  # a quote opening a line is a string
                j = line.find("'", i + 1)
                while j != -1 and j + 1 < len(line) and line[j + 1] == "'":
                    j = line.find("'", j + 2)
                i = len(line) if j == -1 else j + 1
                res.append("''")
                prev = "'"
                continue
            if c == '"':
                j = line.find('"', i + 1)
                i = len(line) if j == -1 else j + 1
                res.append('""')
                prev = '"'
                continue
            res.append(c)
            if not c.isspace():
                prev = c
            i += 1
        out.append("".join(res))
    return "\n".join(out)


@functools.cache
def m_info(p: Path) -> dict:
    """Function name, local functions, identifiers used, script/function, help header."""
    text = read(p)
    code = strip_matlab(text)
    first = next((ln.strip() for ln in code.splitlines() if ln.strip()), "")
    is_function = first.startswith("function")
    local = set(re.findall(r"^\s*function\b[^=\n]*?=?\s*([A-Za-z]\w*)\s*(?:\(|$)", code, flags=re.MULTILINE))
    nested_vars = set(re.findall(r"\b([A-Za-z]\w*)\s*=", code))
    used = set(re.findall(r"\b([A-Za-z]\w*)\b", code))
    lines = text.splitlines()
    k = 0
    while k < len(lines) and (not lines[k].strip() or lines[k].lstrip().startswith(("function", "classdef"))):
        k += 1
        while k < len(lines) and lines[k - 1].rstrip().endswith("..."):  # multi-line declaration
            k += 1
    help_lines = []
    while k < len(lines) and lines[k].lstrip().startswith("%"):
        help_lines.append(lines[k])
        k += 1
    return {"name": p.stem, "function": is_function, "local": local, "vars": nested_vars,
            "used": used, "help": "\n".join(help_lines), "text": text}


def m_files(*roots: str | Path) -> list[Path]:
    out = []
    for r in roots:
        base = r if isinstance(r, Path) else ROOT / r
        if base.exists():
            out += [p for p in base.rglob("*.m") if ".ipynb_checkpoints" not in p.parts]
    return sorted(out)


def names(files) -> dict[str, list[Path]]:
    d = defaultdict(list)
    for p in files:
        d[p.stem].append(p)
        if "@" in str(p.parent):  # class folder: the class name is also callable
            d[p.parent.name.lstrip("@")].append(p)
    return d


@functools.cache
def shipped_tree() -> dict[str, list[Path]]:
    """Name -> files of the toolbox functions (matlab/tools, without matlab/tools/deprecated)."""
    return names([p for p in m_files("matlab/tools") if "deprecated" not in p.parts])


@functools.cache
def py_public() -> dict[str, Path]:
    """Public functions of oset.<domain> (its __all__, subpackage names excluded) -> defining
    module path (python/src/oset/<domain>/[<subpackage>/]<function>.py)."""
    out = {}
    for dom in PY_DOMAINS:
        init = ROOT / "python" / "src" / "oset" / dom / "__init__.py"
        if not init.exists():
            continue
        names = []
        for node in ast.parse(init.read_text()).body:
            if isinstance(node, ast.Assign) and any(getattr(t, "id", "") == "__all__" for t in node.targets):
                names = [e.value for e in node.value.elts]
        subs = {s for d, s in subpackages() if d == dom}
        for n in names:
            if n in subs:
                continue
            hits = [p for p in (ROOT / "python" / "src" / "oset" / dom).rglob(f"{n}.py")
                    if re.search(rf"^def {n}\(", p.read_text(), re.MULTILINE)]
            out[n] = hits[0] if hits else ROOT / "python" / "src" / "oset" / dom / f"{n}.py"
    return out


def py_docstring(path: Path, name: str) -> bool:
    tree = ast.parse(path.read_text())
    for node in ast.walk(tree):
        if isinstance(node, (ast.FunctionDef, ast.ClassDef)) and node.name == name:
            return ast.get_docstring(node) is not None
    return False


def shipped_functions() -> dict[str, Path]:
    """Callable MATLAB functions of the toolbox (not scripts, not setup files)."""
    out = {}
    for n, ps in shipped_tree().items():
        p = ps[0]
        # parts relative to the repository: the clone itself may be under a folder named private (the macOS temporary folders)
        if p.name == "setup_oset.m" or "private" in p.relative_to(ROOT).parts:
            continue
        if m_info(p)["function"] or "@" in str(p.parent) or is_classdef(p):
            out[n] = p
    return out


def is_classdef(p: Path) -> bool:
    """A MATLAB class definition file (classdef as the first statement)."""
    for line in p.read_text(errors="replace").splitlines():
        s = line.strip()
        if s and not s.startswith("%"):
            return s.startswith("classdef")
    return False


# ----------------------------------------------------------------------------------------------
# Where each function is used: notebooks, examples and unit tests (devtools/function_gallery.py,
# devtools/folder_readmes.py and the code base audit share this index)
# ----------------------------------------------------------------------------------------------
# the kinds of places scanned, in the order of the gallery's columns
USE_KINDS = ("topic_notebooks", "example_notebooks", "matlab_examples", "matlab_tests", "python_tests")


def _python_names(src: str) -> set[str]:
    """The names a Python source uses (calls and references), without those of strings and comments, of import
    statements, of def/class statements, and of attributes of non-OSET objects: x.name counts only when x is
    oset (or a dotted chain from it) or a name bound by an import from oset."""
    import io
    import tokenize
    src = "\n".join("" if ln.lstrip().startswith(("%", "!")) else ln for ln in src.splitlines())  # notebook magics
    try:
        toks = list(tokenize.generate_tokens(io.StringIO(src).readline))
    except (tokenize.TokenError, SyntaxError, IndentationError):
        return set(re.findall(r"\b([A-Za-z_]\w*)\s*\(", src))
    oset_names = {"oset"}
    for m in re.finditer(r"^\s*import\s+(oset[\w.]*)(?:\s+as\s+(\w+))?", src, re.MULTILINE):
        oset_names.add(m.group(2) or "oset")
    for m in re.finditer(r"^\s*from\s+(oset[\w.]*)\s+import\s+\(?([^)\n]*(?:\n[^)\n]*)*?)\)?\s*$", src, re.MULTILINE):
        for part in m.group(2).replace("\n", " ").split(","):
            w = part.split("#")[0].split()
            if w:
                oset_names.add(w[-1])  # 'name' or 'name as alias'
    out: set[str] = set()
    in_import, prev, chain_root = False, None, None
    for t in toks:
        if t.type in (tokenize.NEWLINE, tokenize.NL):
            in_import, prev, chain_root = False, None, None
            continue
        if t.type == tokenize.NAME:
            if t.string in ("import", "from") and prev is None:
                in_import = True
            if in_import or (prev is not None and prev.type == tokenize.NAME and prev.string in ("def", "class")):
                pass
            elif prev is not None and prev.string == ".":
                if chain_root in oset_names:
                    out.add(t.string)
            else:
                out.add(t.string)
                chain_root = t.string
        elif not (t.type == tokenize.OP and t.string == "."):
            chain_root = None
        if t.type not in (tokenize.COMMENT, tokenize.INDENT, tokenize.DEDENT):
            prev = t
    return out


def _matlab_names(p: Path) -> set[str]:
    """The identifiers a MATLAB file uses outside strings and comments, without struct fields (s.name) and the
    functions defined in the file itself."""
    code = strip_matlab(read(p))
    local = set(re.findall(r"^\s*function\b[^=\n]*?=?\s*([A-Za-z]\w*)\s*(?:\(|$)", code, flags=re.MULTILINE))
    return set(re.findall(r"(?<![.\w])([A-Za-z]\w*)\b", code)) - local


def _string_names(text: str) -> set[str]:
    """The string literals of a source ('...' or "...") that are exactly an identifier: the names by which a test
    calls a function indirectly (fn("name") of the stored-reference cases, feval('name'), str2func('name'))."""
    return {m[1] for m in re.findall(r"""(?<![\w'"])(['"])([A-Za-z]\w*)\1(?![\w'"])""", text)}


def _stored_reference_names(p: Path) -> set[str]:
    """The functions that a MATLAB test replays from the stored references (tests/reference/python_data*/<function>/):
    a test that names one of these folders in its code runs every function that has a folder there."""
    code = "\n".join(ln.split("%")[0] for ln in read(p).splitlines())
    out = set()
    for folder in ("python_data_measure", "python_data"):
        if re.search(rf"'{folder}'", code):
            base = ROOT / "tests" / "reference" / folder
            out |= {d.name for d in base.iterdir() if d.is_dir()} if base.is_dir() else set()
    return out


def _notebook_code(p: Path) -> str:
    import json
    nb = json.loads(p.read_text())
    return "\n".join("".join(c["source"]) for c in nb["cells"] if c["cell_type"] == "code")


@functools.cache
def use_sources() -> dict[str, list[tuple[Path, set[str]]]]:
    """kind -> [(file, names it uses)] for the places of USE_KINDS. The topic notebooks are
    python/notebooks/<domain>/tutorial_<topic>.ipynb. Example notebooks are represented by the notebook
    (python/notebooks/<domain>/example_<name>.ipynb) but scanned from the narrated Python example it is built
    from (python/examples/<domain>/example_<name>.py), so that the generated setup cell does not count. The demo
    notebooks (python/notebooks/<domain>/demos_<domain>[_<application>].ipynb) repeat the example notebooks and are not
    scanned."""
    nb = ROOT / "python" / "notebooks"
    ex = ROOT / "python" / "examples"
    out: dict[str, list[tuple[Path, set[str]]]] = {k: [] for k in USE_KINDS}
    for p in sorted(nb.glob("*/tutorial_*.ipynb")):
        out["topic_notebooks"].append((p, _python_names(_notebook_code(p))))
    for p in sorted(nb.glob("*/example_*.ipynb")):
        if ".ipynb_checkpoints" in p.parts:
            continue
        src = ex / p.parent.name / f"{p.stem}.py"
        out["example_notebooks"].append((p, _python_names(read(src) if src.exists() else _notebook_code(p))))
    for p in m_files("matlab/examples"):
        out["matlab_examples"].append((p, _matlab_names(p)))
    # tests: a function also counts when the test names it in a string (it is then called by name: the
    # stored-reference cases of python/tests/ecg_reference_cases.py call fn("<name>"), MATLAB tests use feval and
    # str2func) or replays its stored references (MATLAB, tests/reference/python_data*/<function>/)
    for p in m_files("matlab/tests"):
        code = "\n".join(ln for ln in read(p).splitlines() if not ln.lstrip().startswith("%"))
        out["matlab_tests"].append((p, _matlab_names(p) | _string_names(code) | _stored_reference_names(p)))
    for p in sorted((ROOT / "python" / "tests").rglob("*.py")):
        if "__pycache__" not in p.parts:
            out["python_tests"].append((p, _python_names(read(p)) | _string_names(_python_strings(read(p)))))
    return out


def _python_strings(src: str) -> str:
    """The string literals of a Python source, one per line and quoted, without the docstrings and comments (a
    name in a comment or in a docstring is not a use)."""
    try:
        tree = ast.parse(src)
    except SyntaxError:
        return ""
    doc = set()
    for node in ast.walk(tree):
        if isinstance(node, (ast.Module, ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)) and node.body \
                and isinstance(node.body[0], ast.Expr) and isinstance(getattr(node.body[0], "value", None), ast.Constant):
            doc.add(id(node.body[0].value))
    return "\n".join(repr(n.value) for n in ast.walk(tree)
                     if isinstance(n, ast.Constant) and isinstance(n.value, str) and id(n) not in doc)


def _rank(name: str, p: Path) -> tuple:
    """Order of the places of a function: those whose file name contains the function name (or more of its
    words) first, then by path."""
    words = set(name.split("_"))
    stem = p.stem.removeprefix("test_").removeprefix("example_").removeprefix("tutorial_")
    return (name not in stem, -len(words & set(stem.split("_"))), p.as_posix())


@functools.cache
def function_uses() -> dict[str, dict[str, list[Path]]]:
    """Function name -> kind (USE_KINDS) -> files where it is used (most specific first), for every shipped
    MATLAB function and every public Python function. A MATLAB function counts in the MATLAB files and a Python
    function in the Python files (notebooks, Python examples and tests); the names are matched as whole words
    (identifiers), so a name that is the prefix of another one does not match it. In the tests a function also
    counts when the test names it in a string literal that is exactly its name, or (MATLAB) replays its stored
    references; a name in a comment or a docstring never counts."""
    ml, py = set(shipped_functions()), set(py_public())
    lang = {"topic_notebooks": py, "example_notebooks": py, "python_tests": py,
            "matlab_examples": ml, "matlab_tests": ml}
    out = {n: {k: [] for k in USE_KINDS} for n in sorted(ml | py)}
    for kind, files in use_sources().items():
        for p, used in files:
            for n in used & lang[kind]:
                out[n][kind].append(p)
    for n, d in out.items():
        for k in d:
            d[k].sort(key=lambda p, n=n: _rank(n, p))
    return out


def function_notebooks(name: str) -> list[Path]:
    """The Python notebooks (example and topic notebooks) that use a function, most specific first."""
    u = function_uses()[name]
    return sorted(u["example_notebooks"] + u["topic_notebooks"], key=lambda p: _rank(name, p))
