r"""Check the links and file paths of the repository: every relative link must lead to an existing file.

Three checks, each finding printed as file:line (file:cell n for a notebook):

1. Relative links of every **/*.md file and of the markdown cells of every notebook (**/*.ipynb): Markdown
   links and images ``[text](target)``, reference definitions ``[id]: target`` and HTML ``src=``/``href=``
   attributes. A target without a scheme (http:, https:, mailto:, ...) and not a pure anchor must name an
   existing file or folder, relative to the file (or to the repository root when it starts with ``/``).
2. The user's manual (docs/user-manual/**/*.tex): the targets of ``\href`` and ``\url`` that are relative, or
   that are a file or folder of this repository on GitHub (github.com/alphanumericslab/OSET/blob|tree/<branch>/
   <path>), and the repository paths of ``\file{...}`` (those that start with a top-level folder, or name a file
   of the root, such as CHANGELOG.md), must exist; templates (``<``, ``*``, ``...``) are skipped.
3. Repository paths named in the helps of the MATLAB and Python code and in the notebooks:
   a token that starts with a top-level folder of public/ (matlab/, python/, datasets/, ...)
   and names a file (it has an extension) or a folder (it ends with ``/``) must exist,
   relative to public/. Paths with wildcards or placeholders (``*``, ``<``, ``{``, ``NNNN``)
   are templates and are skipped, as are hidden folders (``benchmarks/.cache/``), the lines of a Revision
   History (former locations) and the paths of the ecg-diagnosis project (a line that names it, or the two
   lines before).

A link to a file that the maintainer builds at release time (RELEASE_BUILDS: the PDF of the user's manual,
built on Overleaf from docs/user-manual/) is accepted while the file is absent, when its source exists.

Usage (from the repository root, or from anywhere):
    python devtools/check_links.py [--check] [--root DIR]
Prints the findings and their number; exits with 1 when there is a finding (with or without --check, which
only prints the number; used by python/tests/test_codebase.py).

Reza Sameni, 2026
The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
from pathlib import Path
from urllib.parse import unquote

PUBLIC = Path(__file__).resolve().parents[1]  # the repository root (the folder of matlab/, python/, devtools/)

SKIP_DIRS = {".git", ".venv", "node_modules", "__pycache__", ".pytest_cache", ".ruff_cache", "_site", "build",
             ".ipynb_checkpoints"}
MD_LINK = re.compile(r"!?\[(?:[^\[\]]|\[[^\]]*\])*\]\(\s*<?([^)\s>]+)>?(?:\s+\"[^\"]*\")?\s*\)")
MD_REF = re.compile(r"^\s{0,3}\[[^\]]+\]:\s*<?(\S+?)>?(?:\s+.*)?$")
HTML_ATTR = re.compile(r"""(?:src|href)\s*=\s*["']([^"']+)["']""")
SCHEME = re.compile(r"^[a-zA-Z][a-zA-Z0-9+.-]*:")
CODE_FENCE = re.compile(r"^\s*(```|~~~)")
INLINE_CODE = re.compile(r"`[^`]*`")
# Files built by the maintainer at release time and committed then, with the source they are built from
# (relative to public/): links to them are accepted before the first build.
RELEASE_BUILDS = {"docs/user-manual/oset-user-manual.pdf": "docs/user-manual/oset-user-manual.tex"}


def top_folders(public: Path) -> list[str]:
    return sorted(p.name for p in public.iterdir() if p.is_dir() and not p.name.startswith("."))


def walk(public: Path, suffixes: tuple[str, ...]):
    """The files of public with these suffixes: those git would ship (tracked, or untracked and not ignored), or
    every file outside a git tree."""
    try:
        out = subprocess.run(["git", "-C", str(public), "ls-files", "-z", "--cached", "--others", "--exclude-standard",
                              "--", "."], capture_output=True, check=True).stdout
        for f in sorted(f for f in out.decode("utf-8", "surrogateescape").split("\0") if f.endswith(suffixes)):
            if (public / f).is_file():
                yield public / f
        return
    except (OSError, subprocess.CalledProcessError):
        pass
    for root, dirs, files in os.walk(public):
        dirs[:] = sorted(d for d in dirs if d not in SKIP_DIRS)
        for f in sorted(files):
            if f.endswith(suffixes):
                yield Path(root) / f


def markdown_sources(public: Path):
    """(file, [(location, line)]) of the Markdown files and of the markdown cells of the notebooks."""
    for md in walk(public, (".md",)):
        yield md, list(enumerate(md.read_text(encoding="utf-8", errors="replace").splitlines(), 1))
    for nb_path in walk(public, (".ipynb",)):
        try:
            nb = json.loads(nb_path.read_text(encoding="utf-8"))
        except (json.JSONDecodeError, UnicodeDecodeError):
            continue
        lines = []
        for c, cell in enumerate(nb.get("cells", []), 1):
            if cell.get("cell_type") != "markdown":
                continue
            src = cell.get("source", "")
            src = "".join(src) if isinstance(src, list) else src
            lines += [(f"cell {c}", line) for line in src.splitlines()]
        yield nb_path, lines


def link_target_missing(public: Path, base: Path, target: str) -> bool:
    """Whether a link target (relative to the folder base, or to public/ when it starts with /) is missing."""
    path = unquote(target.split("#", 1)[0].split("?", 1)[0])
    if not path:
        return False
    dest = (public / path.lstrip("/")) if path.startswith("/") else (base / path)
    if dest.exists():
        return False
    rel = os.path.relpath(dest, public).replace(os.sep, "/")
    return not (rel in RELEASE_BUILDS and (public / RELEASE_BUILDS[rel]).is_file())


def check_markdown(public: Path) -> list[str]:
    findings = []
    for md, lines in markdown_sources(public):
        fence = False
        for n, line in lines:
            if CODE_FENCE.match(line):
                fence = not fence
                continue
            if fence:
                continue
            text = INLINE_CODE.sub("", line)
            targets = MD_LINK.findall(text) + HTML_ATTR.findall(text)
            m = MD_REF.match(text)
            if m:
                targets.append(m.group(1))
            for target in targets:
                if SCHEME.match(target) or target.startswith(("#", "//")):
                    continue
                if link_target_missing(public, md.parent, target):
                    findings.append(f"{md.relative_to(public)}:{n}: broken link {target}")
    return findings


TEX_LINK = re.compile(r"\\(?:href|url)\{([^}]*)\}")
TEX_FILE = re.compile(r"\\file\{((?:[^{}]|\{[^{}]*\})*)\}")
REPO_URL = re.compile(r"^https?://github\.com/alphanumericslab/OSET/(?:blob|tree)/[^/]+/(.+)$")


def check_manual(public: Path) -> list[str]:
    r"""Links (\href, \url) and repository paths (\file) of the user's manual."""
    tops = set(top_folders(public))
    root_files = {p.name for p in public.iterdir() if p.is_file()}
    findings = []
    for tex in walk(public / "docs" / "user-manual", (".tex",)):
        for n, line in enumerate(tex.read_text(encoding="utf-8", errors="replace").splitlines(), 1):
            code = re.sub(r"(?<!\\)%.*$", "", line)  # without the LaTeX comment
            for target in TEX_LINK.findall(code):
                target = target.replace("\\_", "_").replace("\\#", "#").replace("\\%", "%")
                m = REPO_URL.match(target)
                if m:
                    path = m.group(1)
                    if not (public / unquote(path.split("#", 1)[0])).exists():
                        findings.append(f"{tex.relative_to(public)}:{n}: broken link {target}")
                elif not SCHEME.match(target) and not target.startswith("#") and \
                        link_target_missing(public, tex.parent, target):
                    findings.append(f"{tex.relative_to(public)}:{n}: broken link {target}")
            for raw in TEX_FILE.findall(code):
                p = re.sub(r"\\(?:allowbreak|linebreak|-)\b\s*|\{\}", "", raw).replace("\\_", "_").strip()
                if any(ch in p for ch in "*<{\\") or "..." in p or "NNNN" in p:
                    continue
                first = p.split("/", 1)[0]
                if not ((first in tops and "/" in p) or p in root_files):
                    continue  # a file name without its folder (e.g. jade.m), an extension, a folder of another tree
                if not (public / p).exists():
                    findings.append(f"{tex.relative_to(public)}:{n}: \\file path {p} does not exist")
    return findings


def help_text_lines(path: Path):
    """Yield (line number, text) of the parts of a file that are documentation."""
    if path.suffix == ".ipynb":
        try:
            nb = json.loads(path.read_text(encoding="utf-8"))
        except (json.JSONDecodeError, UnicodeDecodeError):
            return
        for c, cell in enumerate(nb.get("cells", []), 1):
            src = cell.get("source", "")
            src = "".join(src) if isinstance(src, list) else src
            for line in src.splitlines():
                yield f"cell {c}", line
        return
    text = path.read_text(encoding="utf-8", errors="replace").splitlines()
    if path.suffix == ".m":
        for n, line in enumerate(text, 1):
            s = line.lstrip()
            if s.startswith("%"):
                yield n, s
        return
    # Python: docstrings and comments
    in_doc = False
    for n, line in enumerate(text, 1):
        s = line.strip()
        quotes = s.count('"""') + s.count("'''")
        if in_doc or quotes or s.startswith("#"):
            yield n, s
        if quotes % 2 == 1:
            in_doc = not in_doc


def check_named_paths(public: Path) -> list[str]:
    tops = "|".join(re.escape(t) for t in top_folders(public))
    token = re.compile(rf"(?<![\w./-])((?:{tops})/[\w./+-]*)")
    findings = []
    for f in walk(public, (".m", ".py", ".ipynb")):
        recent: list[str] = []
        history = False
        for n, line in help_text_lines(f):
            body = line.lstrip("%#").strip()
            if "Revision History" in body:
                history = True
            elif not body:
                history = False
            recent = (recent + [line])[-3:]
            if history or "ecg-diagnosis" in " ".join(recent):
                continue  # former locations (Revision History) and paths of the ecg-diagnosis project
            for raw in token.findall(line):
                p = raw.rstrip(".,;:)")
                if any(ch in p for ch in "*<{") or "NNNN" in p or "..." in p or p + "..." in line:
                    continue
                if any(part.startswith(".") for part in p.split("/")):
                    continue  # hidden, git-ignored folders such as benchmarks/.cache/
                last = p.rstrip("/").rsplit("/", 1)[-1]
                is_folder = p.endswith("/")
                if not is_folder and "." not in last:
                    continue  # neither a file (no extension) nor an explicit folder: a phrase such as matlab/python
                if not (public / p).exists():
                    findings.append(f"{f.relative_to(public)}:{n}: named path {p} does not exist")
    return findings


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", action="store_true", help="print only the findings and their number (exit 1 if any)")
    ap.add_argument("--root", "--public", dest="root", type=Path, default=PUBLIC,
                    help="the repository root (default: the parent of devtools/)")
    args = ap.parse_args(argv)
    public = args.root.resolve()
    findings = check_markdown(public) + check_manual(public) + check_named_paths(public)
    for f in findings:
        print(f)
    print(f"{len(findings)} broken links or paths" if findings or args.check else "0 broken links or paths")
    return 1 if findings else 0


if __name__ == "__main__":
    sys.exit(main())
