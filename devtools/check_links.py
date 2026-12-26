r"""Check the links and file paths of the repository: every relative link must lead to an existing file.

Four checks, each finding printed as file:line (file:cell n for a notebook):

1. Relative links of every **/*.md file and of the markdown cells of every notebook (**/*.ipynb): Markdown
   links and images ``[text](target)``, reference definitions ``[id]: target`` and HTML ``src=``/``href=``
   attributes. A target without a scheme (http:, https:, mailto:, ...) must name an existing file or folder,
   relative to the file (or to the repository root when it starts with ``/``). The ``#anchor`` of a link to a
   Markdown file (or of a pure ``#anchor``, in the file itself) must be a heading of that file (GitHub's
   heading slugs, or an explicit ``<a name=...>`` / ``id=...``). An absolute link to this repository on GitHub
   (github.com/alphanumericslab/OSET/blob|tree/<branch>/<path>) must name an existing path too.
2. The user's manual (docs/user-manual/**/*.tex): the targets of ``\href`` and ``\url`` that are relative, or
   that are a file or folder of this repository on GitHub (github.com/alphanumericslab/OSET/blob|tree/<branch>/
   <path>), and the repository paths of ``\file{...}`` (those that start with a top-level folder, or name a file
   of the root, such as CHANGELOG.md), must exist; templates (``<``, ``*``, ``...``) are skipped.
3. Repository paths named in the helps of the MATLAB and Python code and in the notebooks, and (4.) in the
   inline code and the code blocks of the Markdown files (where most READMEs name files; there a path is
   resolved against the repository root, then against the folder of the file and its parents up to the root,
   so that the README of a third-party tool may name the files of its own folder; not the lines that call a
   location former or name the staging branch, nor the paths inside a folder that ignores its content, such as
   datasets/test-data):
   a token that starts with a top-level folder of public/ (matlab/, python/, datasets/, ...)
   and names a file (it has an extension) or a folder (it ends with ``/``) must exist,
   relative to public/. Paths with wildcards or placeholders (``*``, ``<``, ``{``, ``NNNN``)
   are templates and are skipped, as are hidden folders (``benchmarks/.cache/``), the lines of a Revision
   History (former locations) and the paths of the ecg-diagnosis project (a line that names it, or the two
   lines before).

Every path is compared with the names on disk letter by letter: ``Readme.md`` for ``README.md`` is a finding on
every system (a case-insensitive file system would open it; GitHub and Linux do not).

Not checked (out of scope, by design): external URLs; anchors into files that are not Markdown; files that are
not .md, .ipynb, .tex, .m or .py (the Jekyll pages _layouts/, _includes/, _config.yml; the CSV and JSON files
that hold paths, which their own tools read: function_index.csv, parity.json, test_exemptions.csv); names
without a folder (a bare file name such as ecg_0006.mat or jade.m, function names in "See also" lines, sample
record names); in the .m files, trailing comments (only the lines that start with ``%`` are read); in the code
helps, the lines that name the ecg-diagnosis project and the two lines after one (paths of that project), and
the lines of a Revision History (former locations).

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


_LISTDIR: dict[str, set[str]] = {}


def exists_exact(public: Path, dest: Path) -> bool:
    """Whether dest exists with exactly this spelling: every component under public/ is compared with the names
    on disk (a case-insensitive file system accepts Readme.md for README.md; GitHub and Linux do not)."""
    if not dest.exists():
        return False
    dest = Path(os.path.normpath(dest))
    try:
        parts = dest.relative_to(Path(os.path.normpath(public))).parts
    except ValueError:
        return True  # outside the repository: only its existence is known
    cur = Path(os.path.normpath(public))
    for part in parts:
        key = str(cur)
        if key not in _LISTDIR:
            _LISTDIR[key] = set(os.listdir(cur))
        if part not in _LISTDIR[key]:
            return False
        cur = cur / part
    return True


def link_target_missing(public: Path, base: Path, target: str) -> bool:
    """Whether a link target (relative to the folder base, or to public/ when it starts with /) is missing."""
    path = unquote(target.split("#", 1)[0].split("?", 1)[0])
    if not path:
        return False
    dest = (public / path.lstrip("/")) if path.startswith("/") else (base / path)
    if exists_exact(public, dest):
        return False
    rel = os.path.relpath(dest, public).replace(os.sep, "/")
    return not (rel in RELEASE_BUILDS and (public / RELEASE_BUILDS[rel]).is_file())


HEADING = re.compile(r"^\s{0,3}(#{1,6})\s+(.*?)\s*#*\s*$")
ANCHOR_ATTR = re.compile(r"""<[^>]*\b(?:name|id)\s*=\s*["']([^"']+)["']""")
_ANCHORS: dict[str, set[str]] = {}


def heading_slug(text: str) -> str:
    """GitHub's anchor of a heading: the text without its markup, lower case, punctuation removed, spaces as
    hyphens."""
    text = re.sub(r"!?\[((?:[^\[\]]|\[[^\]]*\])*)\]\([^)]*\)", r"\1", text)  # links and images: their text
    text = re.sub(r"<[^>]+>", "", text).replace("`", "").replace("*", "")
    text = re.sub(r"(?<![\w])_|_(?![\w])", "", text)  # emphasis underscores, not those inside a name
    text = re.sub(r"[^\w\- ]", "", text.strip().lower(), flags=re.UNICODE)
    return text.replace(" ", "-")


def anchors(md: Path) -> set[str]:
    """The anchors of a Markdown file: the slugs of its headings (a repeated heading gets -1, -2, ...) and its
    explicit name= / id= attributes."""
    key = str(md)
    if key not in _ANCHORS:
        out, count, fence = set(), {}, False
        for line in md.read_text(encoding="utf-8", errors="replace").splitlines():
            if CODE_FENCE.match(line):
                fence = not fence
                continue
            if fence:
                continue
            out.update(ANCHOR_ATTR.findall(line))
            m = HEADING.match(line)
            if m:
                slug = heading_slug(m.group(2))
                k = count.get(slug, 0)
                count[slug] = k + 1
                out.add(slug if k == 0 else f"{slug}-{k}")
        _ANCHORS[key] = out
    return _ANCHORS[key]


def anchor_missing(public: Path, source: Path, target: str) -> bool:
    """Whether the #anchor of a link is not a heading of the Markdown file it leads to (the file itself for a
    pure #anchor). Anchors into other kinds of files (code lines, notebooks, folders) are not checked."""
    path, _, frag = target.partition("#")
    frag = unquote(frag)
    if not frag:
        return False
    path = unquote(path.split("?", 1)[0])
    dest = source if not path else ((public / path.lstrip("/")) if path.startswith("/") else (source.parent / path))
    if dest.is_dir():
        dest = dest / "README.md"  # GitHub shows the README of a folder
    if dest.suffix.lower() != ".md" or not dest.is_file():
        return False
    return frag.lower() not in anchors(dest)


REPO_URL = re.compile(r"^https?://github\.com/alphanumericslab/OSET/(?:blob|tree)/[^/]+/(.+)$")


def check_markdown(public: Path) -> list[str]:
    findings = []
    for md, lines in markdown_sources(public):
        fence = False
        is_md = md.suffix == ".md"  # the anchors of a notebook's own cells are not Markdown headings of a file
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
                m = REPO_URL.match(target)
                if m:  # an absolute link to this repository on GitHub
                    path = unquote(m.group(1).split("#", 1)[0].split("?", 1)[0])
                    if not exists_exact(public, public / path):
                        findings.append(f"{md.relative_to(public)}:{n}: broken link {target}")
                    continue
                if SCHEME.match(target) or target.startswith("//"):
                    continue
                if target.startswith("#"):
                    if is_md and anchor_missing(public, md, target):
                        findings.append(f"{md.relative_to(public)}:{n}: broken anchor {target}")
                    continue
                if link_target_missing(public, md.parent, target):
                    findings.append(f"{md.relative_to(public)}:{n}: broken link {target}")
                elif anchor_missing(public, md, target):
                    findings.append(f"{md.relative_to(public)}:{n}: broken anchor {target}")
    return findings


TEX_LINK = re.compile(r"\\(?:href|url)\{([^}]*)\}")
TEX_FILE = re.compile(r"\\file\{((?:[^{}]|\{[^{}]*\})*)\}")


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
                    if not exists_exact(public, public / unquote(path.split("#", 1)[0])):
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
                if not exists_exact(public, public / p):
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


def path_token(public: Path):
    """The pattern of a repository path in a text: a token that starts with a top-level folder of public/."""
    tops = "|".join(re.escape(t) for t in top_folders(public))
    return re.compile(rf"(?<![\w./-])((?:{tops})/[\w./+-]*)")


def named_path(raw: str, line: str) -> str | None:
    """The path named by a token, or None when the token is not a checkable path: a template (wildcards and
    placeholders), a hidden folder, or a phrase that is neither a file (no extension) nor an explicit folder
    (it does not end with /)."""
    p = raw.rstrip(".,;:)")
    if any(ch in p for ch in "*<{") or "NNNN" in p or "..." in p or p + "..." in line or p + "<" in line \
            or p + "*" in line or p + "{" in line:
        return None
    if any(part.startswith(".") for part in p.split("/")):
        return None  # hidden, git-ignored folders such as benchmarks/.cache/
    last = p.rstrip("/").rsplit("/", 1)[-1]
    if not p.endswith("/") and "." not in last:
        return None  # a phrase such as matlab/python
    return p


# a line that describes where something was (the former folder, its former location, the staging branch)
FORMER = re.compile(r"\b(?:former|formerly|staging)\b", re.IGNORECASE)


def external_path(public: Path, p: str) -> bool:
    """Whether a path is inside a folder whose content is not part of the repository: a folder with a .gitignore
    that ignores everything (datasets/test-data, the external and private recordings)."""
    cur = public
    for part in p.strip("/").split("/"):
        cur = cur / part
        ignore = cur / ".gitignore"
        if ignore.is_file() and "*" in {ln.strip() for ln in ignore.read_text(errors="replace").splitlines()}:
            return True
    return False


def check_markdown_code_paths(public: Path) -> list[str]:
    """Repository paths named in the inline code and in the code blocks of the Markdown files. A path is looked
    for from the repository root, then from the folder of the file and from its parent folders (the README of a
    sub-project names the files of its own tree); templates are skipped as in the helps (named_path), and so
    are the lines that name another project (ecg-diagnosis) or that call the location former (FORMER), and the
    paths inside a folder whose content is not shipped (external_path)."""
    token = path_token(public)
    findings = []
    for md in walk(public, (".md",)):
        fence = False
        bases = [public]
        b = md.parent
        while b != public and public in b.parents:
            bases.append(b)
            b = b.parent
        for n, line in enumerate(md.read_text(encoding="utf-8", errors="replace").splitlines(), 1):
            if CODE_FENCE.match(line):
                fence = not fence
                continue
            code = [line] if fence else INLINE_CODE.findall(line)
            if "ecg-diagnosis" in line or "ecg_diagnosis" in line or FORMER.search(line):
                continue  # paths of the ecg-diagnosis project; a location that the text calls former
            for chunk in code:
                for raw in token.findall(chunk):
                    p = named_path(raw, chunk)
                    if p is None or re.search(r"(?:https?:/|~|\$\w*|\.\.)/?" + re.escape(raw), chunk):
                        continue  # part of a URL, of a home or variable path, or of a path that leaves the tree
                    rel = RELEASE_BUILDS.get(p)
                    if (rel and (public / rel).is_file()) or external_path(public, p):
                        continue
                    if not any(exists_exact(public, base / p) for base in bases):
                        findings.append(f"{md.relative_to(public)}:{n}: named path {p} does not exist")
    return findings


def check_named_paths(public: Path) -> list[str]:
    token = path_token(public)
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
                if not exists_exact(public, public / p):
                    findings.append(f"{f.relative_to(public)}:{n}: named path {p} does not exist")
    return findings


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", action="store_true", help="print only the findings and their number (exit 1 if any)")
    ap.add_argument("--root", "--public", dest="root", type=Path, default=PUBLIC,
                    help="the repository root (default: the parent of devtools/)")
    args = ap.parse_args(argv)
    public = args.root.resolve()
    findings = (check_markdown(public) + check_manual(public) + check_named_paths(public)
                + check_markdown_code_paths(public))
    for f in findings:
        print(f)
    print(f"{len(findings)} broken links or paths" if findings or args.check else "0 broken links or paths")
    return 1 if findings else 0


if __name__ == "__main__":
    sys.exit(main())
