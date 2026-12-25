"""Check the user's manual of OSET against the code.

Run from anywhere:

    python3 docs/user-manual/check_manual.py [ROOT] [--print-signature NAME]

ROOT is the root of the repository (the folder that holds matlab/, python/,
third_party/, ...); by default, the folder two levels above this file
(../.. from docs/user-manual). The check reads the LaTeX sources of the
manual (oset-user-manual.tex, preamble.tex and chapters/*.tex) and checks:

* the files: the main file inputs every chapter of chapters/ and every
  chapter it inputs exists; every source is ASCII; no source holds an
  absolute path of a machine (a home folder of macOS or Linux, a Windows drive);
* the LaTeX structure: every \\begin{...} has its \\end{...}, in order, and
  the braces of each file are balanced (outside listings, comments and
  escaped braces); every \\ref, \\cref, \\Cref, \\cpageref and \\autoref
  target is a \\label, and no label is defined twice; every
  \\includegraphics file exists;
* the functions: every name of an \\apientry is an OSET function (MATLAB,
  matlab/tools/ and the MATLAB folders of third_party/; or Python,
  python/src/oset/ and the Python packages of third_party/). The signature
  listings after an \\apientry (style=signature) are compared with the
  code: for MATLAB, the input and output names of the function line of the
  .m file; for Python, the signature rendered from the source (parameter
  names, defaults, * and **), exactly;
* the examples: in every MATLAB listing, each name called with parentheses
  that is not a variable of the listing, a MATLAB built-in of the list
  MATLAB_BUILTINS below or a local function, is an OSET MATLAB function; in
  every Python listing, every "from oset... import a, b" names a module of
  oset and names that it defines, every "oset.x.y(" or "alias.y(" call of
  an imported oset module names a function of that module, and every bare
  call is an imported name, a local definition or a Python built-in;
* the citations: every \\cite key (\\cite, \\parencite, \\textcite, ...) is
  an entry of oset-user-manual.bib, every entry of the .bib is cited at
  least once, no key is defined twice, and the .bib is ASCII with balanced
  braces. Every DOI of the .bib is looked for in the help texts and READMEs
  of the code (matlab/tools, python/src/oset, third_party, docs,
  benchmarks); the DOIs found nowhere there are listed as "manual-only"
  (information; with --strict-dois they are problems).

With --print-signature NAME it prints the MATLAB function line and the
Python signature of NAME, as the signature listings must give them, and
exits.

It prints every problem, and exits with status 1 if there is one.
"""

import argparse
import ast
import builtins
import glob
import os
import re
import sys
from pathlib import Path

HERE = os.path.dirname(os.path.abspath(__file__))
MAIN = "oset-user-manual.tex"

problems = []


def problem(where, msg):
    problems.append(f"{where}: {msg}")


# ---------------------------------------------------------------------------
# The code: MATLAB and Python functions


def matlab_functions(root):
    """name -> (path, function line) of every MATLAB function a user can call
    (private/ folders left out)."""
    out = {}
    folders = [os.path.join(root, "matlab", "tools")]
    folders += glob.glob(os.path.join(root, "third_party", "*", "matlab"))
    folders += glob.glob(os.path.join(root, "third_party", "*", "*", "matlab"))
    folders += [os.path.join(root, "matlab")]          # setup_oset
    folders += [os.path.join(root, "tests", "reference")]  # the reference generators (testing chapter)
    flat = (os.path.join(root, "matlab"), os.path.join(root, "tests", "reference"))
    for top in folders:
        recursive = top not in flat
        pattern = os.path.join(top, "**", "*.m") if recursive else os.path.join(top, "*.m")
        for path in glob.glob(pattern, recursive=recursive):
            # the folders are tested relative to the repository root: a clone under /private/
            # (the macOS temporary folders) must not lose every function
            parts = os.path.relpath(path, root).split(os.sep)
            if "private" in parts or "obsolete" in parts:
                continue
            name = os.path.basename(path)[:-2]
            line = ""
            with open(path, encoding="utf-8", errors="replace") as f:
                for raw in f:
                    s = raw.strip()
                    if s.startswith("function"):
                        line = s
                        while line.endswith("..."):
                            line = line[:-3] + next(f).strip()
                        break
                    if s and not s.startswith("%"):
                        break          # a script
            out.setdefault(name, (path, line))
    return out


def parse_matlab_function_line(line):
    """(outputs, name, inputs) of a MATLAB function line."""
    m = re.match(r"function\s+(?:(\[[^\]]*\]|\w+)\s*=\s*)?(\w+)\s*(?:\(([^)]*)\))?", line)
    if not m:
        return None
    outs = m.group(1) or ""
    outs = [o for o in re.split(r"[\s,\[\]]+", outs) if o]
    ins = [a.strip() for a in (m.group(3) or "").split(",") if a.strip()]
    return outs, m.group(2), ins


def _render_args(args):
    """The signature of a Python function from its ast.arguments."""
    parts = []
    pos = args.posonlyargs + args.args
    defaults = [None] * (len(pos) - len(args.defaults)) + list(args.defaults)
    for i, (a, d) in enumerate(zip(pos, defaults)):
        parts.append(a.arg if d is None else f"{a.arg}={ast.unparse(d)}")
        if args.posonlyargs and i == len(args.posonlyargs) - 1:
            parts.append("/")
    if args.vararg:
        parts.append("*" + args.vararg.arg)
    elif args.kwonlyargs:
        parts.append("*")
    for a, d in zip(args.kwonlyargs, args.kw_defaults):
        parts.append(a.arg if d is None else f"{a.arg}={ast.unparse(d)}")
    if args.kwarg:
        parts.append("**" + args.kwarg.arg)
    return ", ".join(parts)


class PyModule:
    def __init__(self, name, path):
        self.name = name
        self.path = path
        self.defs = {}         # public function -> rendered signature
        self.names = set()     # every public name the module defines or imports
        tree = ast.parse(Path(path).read_text(encoding="utf-8"), path)
        for node in tree.body:
            if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
                self.names.add(node.name)
                self.defs[node.name] = f"{node.name}({_render_args(node.args)})"
            elif isinstance(node, ast.ClassDef):
                self.names.add(node.name)
            elif isinstance(node, (ast.Import, ast.ImportFrom)):
                for a in node.names:
                    self.names.add((a.asname or a.name).split(".")[0])
            elif isinstance(node, ast.Assign):
                for t in node.targets:
                    if isinstance(t, ast.Name):
                        self.names.add(t.id)
            elif isinstance(node, (ast.If, ast.Try)):
                for sub in ast.walk(node):
                    if isinstance(sub, (ast.Import, ast.ImportFrom)):
                        for a in sub.names:
                            self.names.add((a.asname or a.name).split(".")[0])
                    elif isinstance(sub, (ast.FunctionDef, ast.ClassDef)):
                        self.names.add(sub.name)


def python_modules(root):
    """dotted module name -> PyModule, for oset and the third-party packages."""
    mods = {}
    tops = [os.path.join(root, "python", "src")]
    tops += glob.glob(os.path.join(root, "third_party", "*", "python", "src"))
    tops += [os.path.join(root, "python", "examples")]      # oset_examples (load_sample, ...)
    for top in tops:
        if top.endswith("examples"):
            paths = [os.path.join(top, "oset_examples.py")]
        else:
            paths = glob.glob(os.path.join(top, "**", "*.py"), recursive=True)
        for path in paths:
            if not os.path.exists(path) or "__pycache__" in path:
                continue
            rel = os.path.relpath(path, top)[:-3].split(os.sep)
            if rel[-1] == "__init__":
                rel = rel[:-1]
            name = ".".join(rel)
            try:
                mods[name] = PyModule(name, path)
            except SyntaxError as e:
                problem(path, f"cannot parse: {e}")
    return mods


def python_functions(mods):
    """public function name -> list of (module, rendered signature) where it is defined."""
    out = {}
    for mod in mods.values():
        if any(part.startswith("_") for part in mod.name.split(".")):
            continue
        for name, sig in mod.defs.items():
            if not name.startswith("_"):
                out.setdefault(name, []).append((mod.name, sig))
    return out


# ---------------------------------------------------------------------------
# Reading the LaTeX sources


def strip_comments(text):
    """The text without comments (an unescaped % to the end of the line), outside listings."""
    out = []
    in_listing = False
    for line in text.split("\n"):
        if re.match(r"\s*\\begin\{lstlisting\}", line):
            in_listing = True
        if not in_listing:
            line = re.sub(r"(?<!\\)%.*", "", line)
        if re.match(r"\s*\\end\{lstlisting\}", line):
            in_listing = False
        out.append(line)
    return "\n".join(out)


def untex(s):
    s = s.replace(r"\_", "_").replace(r"\#", "#").replace(r"\%", "%")
    s = s.replace(r"\&", "&").replace(r"\{", "{").replace(r"\}", "}")
    s = s.replace(r"\allowbreak", "").replace(r"\-", "")
    s = re.sub(r"\\(code|texttt|textit|emph|opt|cmd|textbf)\{([^{}]*)\}", r"\2", s)
    return s.replace("{", "").replace("}", "").strip()


LISTING = re.compile(r"\\begin\{lstlisting\}(\[[^\]]*\])?[^\n]*\n(.*?)\n?[ \t]*\\end\{lstlisting\}", re.DOTALL)
APIENTRY = re.compile(r"\\apientry\{((?:[^{}]|\{[^{}]*\})*)\}")


def listing_options(opt):
    return {k.lower(): v.strip("{} ") for k, v in
            re.findall(r"(\w+)\s*=\s*(\{[^}]*\}|[^,\]]*)", opt or "")}


# ---------------------------------------------------------------------------
# The structure: environments, braces, labels, figures


def check_structure(files):
    labels = {}
    refs = []
    for path, raw in files.items():
        where = os.path.relpath(path, HERE)
        text = strip_comments(raw)
        # environments, in order (the content of listings and verbatim is skipped)
        stack = []
        # (the newlines of a listing are kept, so that the line numbers stay those of the file)
        body = re.sub(r"\\begin\{lstlisting\}.*?\\end\{lstlisting\}",
                      lambda m: "\\begin{lstlisting}" + "\n" * m.group(0).count("\n") + "\\end{lstlisting}",
                      text, flags=re.DOTALL)
        body = re.sub(r"\\verb(.).*?\1", "", body)
        body = re.sub(r"\\lstinline(.).*?\1", "", body)
        for m in re.finditer(r"\\(begin|end)\{([^}]*)\}", body):
            line = body.count("\n", 0, m.start()) + 1
            if m.group(1) == "begin":
                stack.append((m.group(2), line))
            elif not stack:
                problem(where, f"line {line}: \\end{{{m.group(2)}}} without \\begin")
            elif stack[-1][0] != m.group(2):
                problem(where, f"line {line}: \\end{{{m.group(2)}}} closes \\begin{{{stack[-1][0]}}} of line "
                        f"{stack[-1][1]}")
                stack.pop()
            else:
                stack.pop()
        for env, line in stack:
            problem(where, f"line {line}: \\begin{{{env}}} is never closed")
        # braces (escaped braces, \verb and listings left out)
        depth = 0
        b = body.replace("\\\\", "  ")
        b = re.sub(r"\\[{}]", "", b)
        for i, ch in enumerate(b):
            if ch == "{":
                depth += 1
            elif ch == "}":
                depth -= 1
                if depth < 0:
                    problem(where, f"line {b.count(chr(10), 0, i) + 1}: unbalanced '}}'")
                    depth = 0
        if depth:
            problem(where, f"{depth} unclosed '{{'")
        # labels and references
        for m in re.finditer(r"\\label\{([^}]*)\}", body):
            if m.group(1) in labels:
                problem(where, f"label {m.group(1)} defined twice (also in {labels[m.group(1)]})")
            labels[m.group(1)] = where
        for m in re.finditer(r"\\(?:[cC]ref|[cC]pageref|ref|pageref|autoref|nameref)\{([^}]*)\}", body):
            for target in m.group(1).split(","):
                refs.append((where, target.strip()))
        for m in re.finditer(r"\\includegraphics(?:\[[^\]]*\])?\{([^}]*)\}", body):
            name = m.group(1)
            cands = [os.path.join(HERE, name)] + [os.path.join(HERE, name + e) for e in (".png", ".pdf", ".jpg")]
            if not any(os.path.isfile(c) for c in cands):
                problem(where, f"\\includegraphics{{{name}}}: no such file")
    for where, target in refs:
        if target not in labels:
            problem(where, f"reference to undefined label {target}")


def check_files(main_text):
    chapters = sorted(os.path.splitext(os.path.basename(p))[0]
                      for p in glob.glob(os.path.join(HERE, "chapters", "*.tex")))
    inputs = re.findall(r"\\(?:input|include)\{chapters/([^}]*)\}", strip_comments(main_text))
    for c in chapters:
        if c not in inputs:
            problem(MAIN, f"chapters/{c}.tex is not input")
    for c in inputs:
        if c not in chapters:
            problem(MAIN, f"inputs chapters/{c}.tex, which does not exist")
    if not re.search(r"\\input\{preamble\}", main_text):
        problem(MAIN, "does not input the preamble")


# ---------------------------------------------------------------------------
# Functions and examples

MATLAB_BUILTINS = {"abs", "all", "any", "arrayfun", "assert", "atan2", "axis", "bsxfun", "cat", "ceil", "cell", "cellfun", "char", "class", "colorbar", "colormap", "cos", "cumsum", "datestr", "deal", "diag", "diff", "disp", "double", "eig", "eps", "erf", "error", "exist", "exp", "eye", "fclose", "fieldnames", "figure", "filter", "filtfilt", "find", "fix", "fliplr", "flipud", "floor", "fopen", "fprintf", "fread", "fullfile", "fwrite", "gca", "gcf", "grid", "hold", "imag", "imagesc", "int16", "int32", "interp1", "inv", "isa", "iscell", "isempty", "isequal", "isfield", "islogical", "isnan", "isnumeric", "isreal", "isscalar", "isstruct", "isvector", "legend", "length", "linspace", "load", "log", "log10", "logical", "lower", "max", "mean", "median", "min", "mod", "nan", "nargin", "nargout", "ndims", "nnz", "norm", "num2str", "numel", "ones", "pi", "plot", "plot3", "polyfit", "polyval", "prctile", "rand", "randi", "randn", "randperm", "range", "real", "regexp", "rem", "repmat", "reshape", "rng", "round", "rmfield", "set", "setdiff", "sign", "sin", "single", "size", "sort", "sprintf", "sqrt", "squeeze", "std", "strcmp", "strcmpi", "strjoin", "strsplit", "struct", "subplot", "sum", "svd", "tan", "tic", "title", "toc", "trapz", "true", "false", "uint8", "unique", "upper", "var", "xlabel", "xlim", "ylabel", "ylim", "zeros", "zlabel", "histogram", "histcounts", "conv", "fft", "ifft", "angle", "unwrap", "hilbert", "resample", "butter", "cheby1", "freqz", "fir1", "pwelch", "spectrogram", "hamming", "hann", "kron", "cov", "corrcoef", "xcorr", "cummax", "cummin", "columns", "containers", "isrow", "iscolumn", "kurtosis", "skewness", "quantile", "mat2str", "int2str", "string", "strtrim", "contains", "startsWith", "endsWith", "cellstr", "keys", "values", "isKey", "nexttile", "tiledlayout", "sgtitle", "stem", "scatter", "bar", "text", "line", "area", "fill", "patch", "box", "view", "rotate3d", "drawnow", "pause", "close", "clf", "print", "saveas", "exportgraphics", "mfilename", "fileparts", "which", "addpath", "rmpath", "genpath", "dir", "run", "cd", "pwd", "getenv", "setenv", "warning", "lastwarn", "try", "catch", "ischar", "isstring", "triu", "tril", "accumarray", "histc", "hist", "circshift", "flip", "nanmean", "nanstd", "nanmedian", "prod", "cumprod", "linsolve", "pinv", "det", "trace", "rank", "null", "orth", "expm", "logm", "sqrtm", "chol", "qr", "lu", "schur", "isinf", "isfinite", "mat2cell", "num2cell", "cell2mat", "conj", "sinc", "downsample", "upsample", "decimate", "interp", "medfilt1", "movmean", "movmedian", "smoothdata", "detrend", "normpdf", "normrnd", "chi2inv", "tinv", "norminv", "mvnrnd", "fminsearch", "fminbnd", "lsqnonlin", "lsqcurvefit", "optimset", "optimoptions", "mkdir"}


def check_apientries(files, mlf, pyf, mods):
    for path, raw in files.items():
        where = os.path.relpath(path, HERE)
        text = strip_comments(raw)
        for m in APIENTRY.finditer(text):
            name = untex(m.group(1)).split(".")[-1].split(" ")[0]
            if name not in mlf and name not in pyf:
                problem(where, f"\\apientry{{{name}}}: no MATLAB or Python function of that name")
                continue
            # the signature listings of this entry: up to the next \apientry or sectioning command
            nxt = re.search(r"\\apientry\{|\\(sub)*section\{|\\chapter\{", text[m.end():])
            block = text[m.end(): m.end() + (nxt.start() if nxt else len(text))]
            for lm in LISTING.finditer(block):
                opts = listing_options(lm.group(1))
                if opts.get("style") != "signature":
                    continue
                lang = opts.get("language", "").lower()
                for sig in [s.strip() for s in lm.group(2).split("\n") if s.strip()]:
                    if lang == "matlab":
                        check_matlab_signature(where, name, sig, mlf)
                    elif lang == "python":
                        check_python_signature(where, name, sig, pyf)
                    else:
                        problem(where, f"signature listing of {name} without language=Matlab or Python")


def check_matlab_signature(where, name, sig, mlf):
    if name not in mlf:
        problem(where, f"MATLAB signature of {name}, which has no MATLAB function")
        return
    want = parse_matlab_function_line(mlf[name][1])
    got = parse_matlab_function_line("function " + sig.rstrip(";"))
    if not want or not got:
        problem(where, f"cannot read the MATLAB signature {sig!r} of {name}")
        return
    if got[1] != name:
        problem(where, f"MATLAB signature {sig!r} is not of {name}")
        return
    if got[2] != want[2]:
        problem(where, f"MATLAB inputs of {name}: manual {got[2]}, code {want[2]}")
    if got[0] and got[0] != want[0][:len(got[0])]:
        problem(where, f"MATLAB outputs of {name}: manual {got[0]}, code {want[0]}")


def check_python_signature(where, name, sig, pyf):
    if name not in pyf:
        problem(where, f"Python signature of {name}, which has no Python function")
        return
    sig = re.sub(r"^\w+(\.\w+)*\.(?=\w+\()", "", sig)   # oset.ecg.name(...) -> name(...)
    sig = re.sub(r"\s*->.*$", "", sig)
    norm = lambda s: re.sub(r"\s+", "", s)
    if not any(norm(s) == norm(sig) for _, s in pyf[name]):
        problem(where, f"Python signature of {name}: manual {sig!r}, code {pyf[name][0][1]!r}")


def matlab_clean(code):
    """MATLAB code without comments and strings."""
    out = []
    for line in code.split("\n"):
        line = re.sub(r"(?<![\w\)\]\}'.])'[^'\n]*'", "''", line)    # 'strings' (not transposes)
        line = re.sub(r'"[^"\n]*"', '""', line)
        line = re.sub(r"%.*", "", line)
        out.append(line)
    return "\n".join(out)


def check_matlab_listing(where, code, mlf):
    code = matlab_clean(code)
    assigned = set()
    for m in re.finditer(r"^\s*(\[[^\]]*\]|[\w.]+(?:\([^)]*\))?)\s*=(?!=)", code, re.MULTILINE):
        for v in re.findall(r"[A-Za-z]\w*", m.group(1).split("(")[0] if not m.group(1).startswith("[")
                            else m.group(1)):
            assigned.add(v)
    for m in re.finditer(r"\bfor\s+(\w+)\s*=", code):
        assigned.add(m.group(1))
    for m in re.finditer(r"\bfunction\s+(?:(?:\[[^\]]*\]|\w+)\s*=\s*)?(\w+)", code):
        assigned.add(m.group(1))
    for m in re.finditer(r"(?<![\w.@])([A-Za-z]\w*)\s*\(", code):
        n = m.group(1)
        if n in assigned or n in MATLAB_BUILTINS or n in mlf or n in ("if", "elseif", "while", "for",
                                                                       "switch", "case", "end", "function"):
            continue
        problem(where, f"MATLAB listing calls {n}, which is not an OSET function, a variable of the listing "
                "or a MATLAB built-in of check_manual.MATLAB_BUILTINS")
    for m in re.finditer(r"@([A-Za-z]\w*)", code):
        n = m.group(1)
        if n not in mlf and n not in MATLAB_BUILTINS and n not in assigned:
            problem(where, f"MATLAB listing uses the handle @{n} of an unknown function")


PY_BUILTINS = set(dir(builtins))


def check_python_listing(where, code, mods):
    try:
        tree = ast.parse(code)
    except SyntaxError as e:
        problem(where, f"Python listing does not parse: {e.msg} (line {e.lineno})")
        return
    aliases = {}           # local name -> module name (oset modules)
    known = set()          # names bound in the listing
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom) and node.module:
            mod = node.module
            for a in node.names:
                known.add(a.asname or a.name)
            if mod.split(".")[0] not in ("oset", "oset_wavedet", "oset_eeg_read_bdf", "oset_examples"):
                continue
            if mod not in mods:
                problem(where, f"from {mod} import ...: no such module")
                continue
            for a in node.names:
                if a.name == "*":
                    continue
                sub = mod + "." + a.name
                if a.name not in mods[mod].names and sub not in mods:
                    problem(where, f"from {mod} import {a.name}: {mod} does not define {a.name}")
                elif sub in mods and a.name not in mods[mod].defs:
                    aliases[a.asname or a.name] = sub
        elif isinstance(node, ast.Import):
            for a in node.names:
                known.add((a.asname or a.name).split(".")[0])
                if a.name.split(".")[0] in ("oset", "oset_wavedet", "oset_eeg_read_bdf"):
                    if a.name not in mods:
                        problem(where, f"import {a.name}: no such module")
                    elif a.asname:
                        aliases[a.asname] = a.name
                    else:
                        aliases[a.name.split(".")[0]] = a.name.split(".")[0]
        elif isinstance(node, (ast.FunctionDef, ast.ClassDef)):
            known.add(node.name)
            if isinstance(node, ast.FunctionDef):
                for a in node.args.args + node.args.kwonlyargs:
                    known.add(a.arg)
        elif isinstance(node, ast.Name) and isinstance(node.ctx, ast.Store):
            known.add(node.id)
        elif isinstance(node, ast.arg):
            known.add(node.arg)
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call):
            continue
        f = node.func
        if isinstance(f, ast.Name):
            if f.id not in known and f.id not in PY_BUILTINS:
                problem(where, f"Python listing calls {f.id}, which it does not import or define")
        elif isinstance(f, ast.Attribute):
            chain = []
            v = f
            while isinstance(v, ast.Attribute):
                chain.append(v.attr)
                v = v.value
            if not isinstance(v, ast.Name) or v.id not in aliases:
                continue
            chain.reverse()
            mod = aliases[v.id]
            for part in chain[:-1]:
                if mod + "." + part in mods:
                    mod = mod + "." + part
                else:
                    break
            if mod not in mods or chain[-1] not in mods[mod].names:
                problem(where, "Python listing calls {}.{}, which {} does not define".format(v.id, ".".join(chain), mod))


def check_listings(files, mlf, mods):
    for path, raw in files.items():
        where = os.path.relpath(path, HERE)
        for lm in LISTING.finditer(raw):
            opts = listing_options(lm.group(1))
            if opts.get("style") == "signature":
                continue
            lang = opts.get("language", "").lower()
            line = raw.count("\n", 0, lm.start()) + 1
            w = f"{where}:{line}"
            if lang == "matlab":
                check_matlab_listing(w, lm.group(2), mlf)
            elif lang == "python":
                check_python_listing(w, lm.group(2), mods)


# ---------------------------------------------------------------------------
# Citations

BIB = "oset-user-manual.bib"
CITE = re.compile(r"\\(?:[cC]ite|[pP]arencite|[tT]extcite|[aA]utocite|footcite|nocite)\*?"
                  r"(?:\[[^\]]*\]){0,2}\{([^}]*)\}")


def read_bib(path):
    """key -> dict of the fields of each entry of a BibTeX file (a simple reader)."""
    entries = {}
    raw = Path(path).read_bytes()
    try:
        text = raw.decode("ascii")
    except UnicodeDecodeError as e:
        problem(BIB, f"line {raw[:e.start].count(10) + 1}: not ASCII")
        text = raw.decode("utf-8", errors="replace")
    body = "\n".join(l for l in text.split("\n") if not l.lstrip().startswith("%"))
    for m in re.finditer(r"@(\w+)\s*\{\s*([^,\s]+)\s*,", body):
        start = m.end()
        depth, i = 1, start
        while i < len(body) and depth:
            if body[i] == "{" and body[i - 1] != "\\":
                depth += 1
            elif body[i] == "}" and body[i - 1] != "\\":
                depth -= 1
            i += 1
        if depth:
            problem(BIB, f"entry {m.group(2)}: unbalanced braces")
        key = m.group(2)
        if key in entries:
            problem(BIB, f"entry {key} defined twice")
        fields = {k.lower(): v.strip() for k, v in
                      re.findall(r"(\w+)\s*=\s*(\{(?:[^{}]|\{(?:[^{}]|\{[^{}]*\})*\})*\}|\"[^\"]*\"|\d+)",
                                 body[start:i])}
        entries[key] = {"type": m.group(1).lower(), "fields": fields}
    return entries


def code_dois(root):
    """The DOIs (lower case) that appear in the help texts and READMEs of the repository."""
    out = set()
    pats = ["matlab/tools/**/*.m", "python/src/oset/**/*.py", "third_party/**/*.m", "third_party/**/*.py",
            "**/README.md", "docs/**/*.md", "benchmarks/*/*/results/**/report.md"]
    seen = set()
    for pat in pats:
        for path in glob.glob(os.path.join(root, pat), recursive=True):
            if path in seen or "__pycache__" in path:
                continue
            seen.add(path)
            try:
                t = Path(path).read_text(encoding="utf-8", errors="replace")
            except OSError:
                continue
            for d in re.findall(r"10\.\d{4,9}/[^\s,;\]}>\"']+", t):
                out.add(d.rstrip(".)").lower())
            # SICI DOIs (Wiley) contain < and >, e.g. 10.1002/(SICI)1097-0193(1999)8:4<194::AID-HBM4>3.0.CO;2-C
            for d in re.findall(r"10\.\d{4,9}/\(SICI\)[^\s,\]}\"']+", t):
                out.add(d.rstrip(".)").lower())
    return out


def check_citations(files, root, strict_dois):
    bibpath = os.path.join(HERE, BIB)
    if not os.path.exists(bibpath):
        problem(BIB, "missing")
        return []
    bib = read_bib(bibpath)
    cited = {}
    for path, raw in files.items():
        where = os.path.relpath(path, HERE)
        for m in CITE.finditer(strip_comments(raw)):
            for key in m.group(1).split(","):
                key = key.strip()
                if key:
                    cited.setdefault(key, where)
    for key, where in sorted(cited.items()):
        if key not in bib:
            problem(where, f"\\cite{{{key}}}: no such entry in {BIB}")
    for key in sorted(bib):
        if key not in cited:
            problem(BIB, f"entry {key} is never cited")
    if not re.search(rf"\\addbibresource\{{{re.escape(BIB)}\}}", files.get(os.path.join(HERE, "preamble.tex"), "")):
        problem("preamble.tex", f"does not \\addbibresource{{{BIB}}}")
    if not re.search(r"\\printbibliography", files.get(os.path.join(HERE, MAIN), "")):
        problem(MAIN, "has no \\printbibliography")
    known = code_dois(root)
    manual_only = []
    for key, e in sorted(bib.items()):
        doi = e["fields"].get("doi", "").strip("{}\" ").replace("\\_", "_")
        if not doi:
            continue
        if not re.match(r"10\.\d{4,9}/\S+$", doi):
            problem(BIB, f"entry {key}: malformed DOI {doi!r}")
        elif doi.lower() not in known:
            manual_only.append((key, doi))
            if strict_dois:
                problem(BIB, f"entry {key}: DOI {doi} appears in no help text of the code")
    return manual_only


# ---------------------------------------------------------------------------


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("root", nargs="?", default=os.path.join(HERE, "..", ".."),
                    help="the root of the repository (default: ../.. from this file)")
    ap.add_argument("--print-signature", metavar="NAME", action="append",
                    help="print the MATLAB and Python signatures of NAME and exit")
    ap.add_argument("--strict-dois", action="store_true",
                    help="report the DOIs of the .bib that appear in no help text of the code as problems")
    args = ap.parse_args(argv)
    root = os.path.abspath(args.root)
    if not os.path.isdir(os.path.join(root, "matlab", "tools")) and \
            os.path.isdir(os.path.join(root, "public", "matlab", "tools")):
        root = os.path.join(root, "public")
    if not os.path.isdir(os.path.join(root, "matlab", "tools")):
        sys.exit(f"check_manual: {root} is not the root of the OSET repository (no matlab/tools)")

    mlf = matlab_functions(root)
    mods = python_modules(root)
    pyf = python_functions(mods)

    if args.print_signature:
        for name in args.print_signature:
            if name in mlf:
                print("MATLAB:", mlf[name][1][len("function "):])
            for mod, sig in pyf.get(name, []):
                print(f"Python ({mod}):", sig)
            if name not in mlf and name not in pyf:
                print(f"{name}: not found")
        return 0

    paths = [os.path.join(HERE, MAIN), os.path.join(HERE, "preamble.tex")]
    paths += sorted(glob.glob(os.path.join(HERE, "chapters", "*.tex")))
    files = {}
    for p in paths:
        if not os.path.exists(p):
            problem(os.path.basename(p), "missing")
            continue
        data = Path(p).read_bytes()
        try:
            files[p] = data.decode("ascii")
        except UnicodeDecodeError as e:
            line = data[:e.start].count(b"\n") + 1
            problem(os.path.relpath(p, HERE), f"line {line}: not ASCII")
            files[p] = data.decode("utf-8", errors="replace")
        for m in re.finditer(r"(/Users/|/home/|/private/|[A-Za-z]:\\\\)", files[p]):
            problem(os.path.relpath(p, HERE), f"line {files[p].count(chr(10), 0, m.start()) + 1}: absolute path")

    if os.path.join(HERE, MAIN) in files:
        check_files(files[os.path.join(HERE, MAIN)])
    check_structure(files)
    check_apientries(files, mlf, pyf, mods)
    check_listings(files, mlf, mods)
    manual_only = check_citations(files, root, args.strict_dois)

    n_entries = sum(len(APIENTRY.findall(strip_comments(t))) for t in files.values())
    n_listings = sum(len(LISTING.findall(t)) for t in files.values())
    if manual_only and not args.strict_dois:
        print(f"manual-only DOIs (in the .bib, in no help text of the code): {len(manual_only)}")
        for key, doi in manual_only:
            print(f"  {key}: {doi}")
    for p in problems:
        print(p)
    print(f"check_manual: {len(files)} files, {n_entries} entries, {n_listings} listings, {len(mlf)} MATLAB and "
          f"{len(pyf)} Python functions in the code: {len(problems)} problem(s)")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
