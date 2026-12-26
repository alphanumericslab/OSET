"""Write CONTRIBUTORS.md: the note of the author (docs/author-note.md, copied word for word; also written as the
preface of the user's manual), the contributors and the parts each contributed, the acknowledgments, and the
authors of the third-party code.

Policy (maintainer, 2026-12-23): the contributors list counts only significant algorithmic contributions to
OSET; everyone else named in the Authors lines of the code is acknowledged, or not listed. The decision is
explicit for each person:
  CONTRIBUTORS   the people with significant algorithmic contributions, each with the maintainer's description
                 and the parts found for them in the code (below)
  ACKNOWLEDGED   the people thanked, by name only, with one sentence for the group, for their contributions to
                 OSET and its earlier versions (e.g. the Python ports done as training, rewritten from the MATLAB
                 code in 2026); a person may move to CONTRIBUTORS after a more fundamental contribution
  UNLISTED       the people the maintainer decided not to list (their names stay in the Authors lines of the
                 deprecated code)
Reza Sameni, the creator and maintainer, signs the note of the author; COLLABORATORS are listed with the
contributors without an Authors line in the code. A person named in an Authors line who is in none of
these sets (nor among the third-party authors) is an error, so a new author forces a decision; a contributor
whose name no longer appears in the code is an error too.

Sources (third_party/ and python/src/oset/_third_party/ excluded):
  matlab/**/*.m            the Authors section of the help (and "... contributors:" sections), and the
                           "Name, year" footer lines of the help of the examples and tests
  python/src/**/*.py       the Authors and "... contributors:" sections of the docstrings
  benchmarks/, devtools/      the same, and the "Name, year" footer lines of the module docstrings

Each name is matched with ALIASES (canonical name -> regular expression of every spelling of that person
found in the code), so that different spellings of the same person are merged. A name-like sequence of
capitalized words in an Authors section that matches no alias and is not in NOT_NAMES is an error: add the
person to ALIASES (and SURNAMES if the surname is not the last word) or the phrase to NOT_NAMES.

The parts of each contributor are the toolbox folders of their files (matlab/tools/<domain>/<package> and
python/src/oset/<domain>/<package> are the same part, deprecated code included), with the toolboxes of
TOOLBOXES grouped under their name. Upstream authors of the code kept in third_party/ are listed by package
from THIRD_PARTY; --check also verifies that each of these names still appears in the files of its package. No
e-mail addresses, affiliations or other contact details are written.

With --check it only reports whether CONTRIBUTORS.md is up to date (used by python/tests/test_codebase.py);
--aliases prints the spellings found for each person.

Usage (from the repository root):
    python devtools/contributors.py [--check] [--aliases]

Reza Sameni, 2026
The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from __future__ import annotations

import argparse
import ast
import re
import sys
from collections import defaultdict
from pathlib import Path

NEW = Path(__file__).resolve().parents[1]
OUT = NEW / "CONTRIBUTORS.md"
MAINTAINER = "Reza Sameni"

# canonical name -> every spelling of that person (regular expression)
ALIASES = {
    "Reza Sameni": r"Reza\s+Sameni",
    "Amulya Jain": r"Amulya(?:\s+Jain)?\b",
    "Giulia Baldazzi": r"Giulia\s+Baldazzi",
    "Jean-Francois Cardoso": r"Jean[- ]Fran(?:c|ç|\\c\{c\})ois\s+Cardoso|J\.\s*-?F\.\s*Cardoso",
    "Andres Demski": r"Andr(?:e|é)s\s+Demski",
    "Mircea Dumitru": r"Mircea\s+Dumitru",
    "Davood Fattahi": r"Davood\s+Fattahi",
    "Fahimeh Jamshidian Tehrani": r"Fahimeh\s+Jamshidian[\s-]+Tehrani",
    "Sajjad Karimi": r"Sajjad\s+Karimi",
    "Pablo Laguna": r"Pablo\s+Laguna",
    "Qiao Li": r"Qiao\s+Li\b",
    "Mariano Llamedo Soria": r"Mariano\s+Llamedo[\s-]+Soria",
    "Karthiga Mahalingam": r"Karthiga\s+Mahalingam",
    "Juan Pablo Martinez": r"Juan\s+Pablo\s+Mart(?:i|í)nez",
    "Seyedeh Somayyeh Mousavi": r"Seyedeh\s+Somayyeh\s+Mousavi",
    "Masoud Nateghi": r"Masoud\s+Nateghi",
    "Rute Almeida": r"Rute\s+Almeida",
    "Salvador Olmos": r"Salvador\s+Olmos",
    "Ana Paula Rocha": r"Ana\s+Paula\s+Rocha",
    "Esmaeil Seraj": r"Esmaeil\s+Seraj|ESMAEIL\s+SERAJ",
    "Ikaro Silva": r"Ikaro\s+Silva",
    "Gleb Tcheslavski": r"Gleb\s+Tcheslavski",
    "David Williams": r"David\s+Williams",
}
ALIAS_RE = {k: re.compile(v) for k, v in ALIASES.items()}

# the contributors (significant algorithmic contributions; maintainer, 2026-12-23) and their descriptions
CONTRIBUTORS = {
    "Giulia Baldazzi": "one-to-one matching of source separation components",
    "Davood Fattahi": "Gaussian fitting and sum-of-Gaussians delineation",
    "Fahimeh Jamshidian Tehrani": "the channel-ranking SQIs and the two-stage matched filter",
    "Sajjad Karimi": "LSIM delineation and the chmm-lsim functions",
    "Seyedeh Somayyeh Mousavi": "ECG features",
    "Masoud Nateghi": "ECG-derived respiration and its multichannel fusion",
    "Esmaeil Seraj": "the phase toolbox and the ERP_Connectivity_EMG_Analysis toolbox",
}
# acknowledged by name (maintainer, 2026-12-23), with one sentence for the group
ACKNOWLEDGED = ["Mircea Dumitru", "Amulya Jain", "Karthiga Mahalingam", "David Williams"]
ACKNOWLEDGEMENT = "for their contributions to OSET and its earlier versions"
# contributors without an Authors line in the code (maintainer, 2026-12-24), listed with the contributors
COLLABORATORS = {
    "Gari D. Clifford": ("long-standing collaborator; co-author of the methods behind the ECG dynamical model, "
                         "the model-based ECG filtering, the artificial vector model and the signal quality "
                         "indices"),
}
# the note of the author (hand-written; copied word for word to the top of CONTRIBUTORS.md and to the preface of
# the user's manual)
NOTE = NEW / "docs" / "author-note.md"
PREFACE = NEW / "docs" / "user-manual" / "chapters" / "preface.tex"
# not listed: the maintainer decided not to list them (2026-12-23); their names stay in the Authors lines of the
# deprecated code
UNLISTED = ["Qiao Li", "Ikaro Silva"]
# surnames that are not the last word of the name (for the alphabetical order)
SURNAMES = {"Fahimeh Jamshidian Tehrani": "Jamshidian Tehrani", "Mariano Llamedo Soria": "Llamedo Soria"}
# capitalized phrases of Authors sections that are not names (affiliations, labels)
NOT_NAMES = {"Emory University", "Georgia", "Python Port", "Date", "Version", "Modified", "Original"}

# toolboxes listed under their name (function names; the rest of a person's files are listed by folder)
sys.path.insert(0, str(NEW / "devtools"))
from unify_headers import ERP_TOOLBOX_CHANGES, PHASE_TOOLBOX_CHANGES

TOOLBOXES = {
    "Cerebral Signal Phase Analysis toolbox": lambda stem, part: stem in PHASE_TOOLBOX_CHANGES
    or (stem == "_common" and part == "eeg/phase"),
    "ERP_Connectivity_EMG_Analysis toolbox": lambda stem, part: stem in ERP_TOOLBOX_CHANGES,
}

# upstream authors of the code kept in third_party/ under its own license, by package (the OSET ports and edits
# of the wavedet, JADE and BDF-reader packages are by Reza Sameni); each name must appear in the files of its
# package
THIRD_PARTY = {
    "wavedet/ (wavedet ECG delineator, ecg-kit port; GPL-2.0)": ("wavedet", [
        "Juan Pablo Martinez", "Rute Almeida", "Salvador Olmos", "Ana Paula Rocha", "Pablo Laguna",
        "Mariano Llamedo Soria", "Andres Demski"]),
    "jade/ (JADE, and the port jade_r)": ("jade", ["Jean-Francois Cardoso"]),
    "eeg-read-bdf/ (BDF reader eeg_read_bdf)": ("eeg-read-bdf", ["Gleb Tcheslavski"]),
    "fast-ica/ (FastICA)": ("fast-ica", ["Hugo Gavert", "Jarmo Hurri", "Jaakko Sarela", "Aapo Hyvarinen"]),
    "mutual-information-ica/ (MILCA and SNICA)": ("mutual-information-ica", [
        "Sergey Astakhov", "Peter Grassberger", "Alexander Kraskov", "Harald Stögbauer"]),
    "sobi/ (SOBI)": ("sobi", ["A. Belouchrani", "A. Cichocki"]),
}

SECTION_RE = re.compile(r"^(Authors?|[A-Z][A-Za-z ]* contributors)\s*:\s*(.*)$")
FOOTER_RE = re.compile(r"^[A-Z][A-Za-z.\-' ]+(?:,| and) .*\b(?:19|20)\d\d\b.*$|^[A-Z][A-Za-z.\-' ]+, (?:19|20)\d\d")
OSET_RE = re.compile(r"Open[- ]Source Electrophysiological Toolbox|github\.com/alphanumericslab/OSET")
HEADING_RE = re.compile(r"^[A-Z][A-Za-z ()]*:\s*$")


# ----------------------------------------------------------------------------------------------- reading
def sections(lines: list[str], footer: bool) -> list[str]:
    """Author texts of a help block: each Authors section joined into one string, and footer lines."""
    out, cur = [], None
    for i, raw in enumerate(lines):
        s = raw.strip()
        m = SECTION_RE.match(s) if len(raw) - len(raw.lstrip()) <= 2 else None
        if m:
            if cur is not None:
                out.append(" ".join(cur))
            cur = [m.group(2)] if m.group(2) else []
            continue
        if cur is not None:
            if not s or OSET_RE.search(s) or (HEADING_RE.match(s) and not raw.startswith("  ")):
                out.append(" ".join(cur))
                cur = None
            else:
                cur.append(s)
            continue
        if footer and FOOTER_RE.match(s) and i + 1 < len(lines) and OSET_RE.search(lines[i + 1]):
            out.append(s)
    if cur is not None:
        out.append(" ".join(cur))
    return [t for t in out if t]


def matlab_texts(path: Path, footer: bool) -> list[str]:
    lines = [l.lstrip()[1:] for l in path.read_text(encoding="latin-1").splitlines()
             if l.lstrip().startswith("%") and not l.lstrip().startswith("%%")]
    return sections([l.removeprefix(" ") for l in lines], footer)


def python_texts(path: Path, footer: bool) -> list[str]:
    try:
        tree = ast.parse(path.read_text(encoding="utf-8"))
    except (SyntaxError, UnicodeDecodeError):
        return []
    out = []
    nodes = [tree] + [n for n in ast.walk(tree) if isinstance(n, (ast.FunctionDef, ast.ClassDef))]
    for k, n in enumerate(nodes):
        doc = ast.get_docstring(n, clean=True)
        if doc:
            out += sections(doc.splitlines() + [""], footer and k == 0)
    return out


def part_of(rel: str) -> tuple[str, str]:
    """(part, language) of a file path relative to the repository root."""
    p = Path(rel)
    parent = p.parent.as_posix()
    for prefix, lang in (("matlab/tools/", "MATLAB"), ("python/src/oset/", "Python")):
        if parent.startswith(prefix) or parent + "/" == prefix:
            part = parent[len(prefix):]
            return re.sub(r"/private$", "", part), lang
    if parent.startswith("matlab/examples"):
        sub = parent[len("matlab/examples"):].strip("/")
        return ("examples/" + sub if sub else "examples"), "MATLAB"
    if parent.split("/")[0] == "matlab":
        return (parent.split("/") + ["matlab"])[1], "MATLAB"
    if parent.startswith("devtools"):
        return "devtools", "Python"
    return parent.split("/")[0], "Python"


def scan() -> tuple[dict, dict, list[str]]:
    """{person: {part: {stem: {languages}}}}, {person: {spellings}}, unknown names."""
    files = []
    for p in sorted((NEW / "matlab").rglob("*.m")):
        rel = p.relative_to(NEW).as_posix()
        files.append((p, rel, matlab_texts(p, footer=not rel.startswith("matlab/tools/"))))
    for root in ("python/src", "benchmarks", "devtools"):
        for p in sorted((NEW / root).rglob("*.py")):
            if p.resolve() == Path(__file__).resolve():
                continue
            files.append((p, p.relative_to(NEW).as_posix(), python_texts(p, footer=root != "python/src")))
    contrib: dict = defaultdict(lambda: defaultdict(lambda: defaultdict(set)))
    spellings: dict = defaultdict(set)
    unknown = []
    for p, rel, texts in files:
        if {"third_party", "_third_party"} & set(Path(rel).parts):  # kept under their own licenses
            continue
        part, lang = part_of(rel)
        for t in texts:
            rest = t
            for name, rx in ALIAS_RE.items():
                for m in rx.finditer(t):
                    contrib[name][part][p.stem].add(lang)
                    spellings[name].add(m.group(0))
                rest = rx.sub(" ", rest)
            rest = re.sub(r"\([^)]*\)", " ", rest)
            for cand in re.findall(r"\b[A-Z][a-z]+(?:[ \-][A-Z][a-z]+)+\b", rest):
                if cand not in NOT_NAMES:
                    unknown.append(f"{rel}: {cand!r} in {t!r}")
    return contrib, spellings, unknown


# ----------------------------------------------------------------------------------------------- writing
def surname(name: str) -> str:
    return SURNAMES.get(name, name.split()[-1])


def listing(stems: dict, limit: int = 4) -> str:
    names = sorted(stems, key=lambda s: (s.startswith("_"), s))
    langs = sorted({lang for s in names for lang in stems[s]})
    shown = ", ".join(f"`{s}`" for s in names[:limit])
    more = f" and {len(names) - limit} more" if len(names) > limit else ""
    return f"{shown}{more} ({', '.join(langs)})"


def person_lines(parts: dict) -> list[str]:
    toolbox: dict = defaultdict(dict)
    folders: dict = defaultdict(dict)
    for part, stems in parts.items():
        for stem, langs in stems.items():
            tb = next((t for t, f in TOOLBOXES.items() if f(stem, part)), None)
            target = toolbox[tb] if tb else folders[part]
            target.setdefault(stem, set()).update(langs)
    out = [f"  - {tb}: {listing(stems)}" for tb, stems in sorted(toolbox.items())]
    out += [f"  - `{part}`: {listing(stems)}" for part, stems in sorted(folders.items())]
    return out


def joined(names: list[str]) -> str:
    return names[0] if len(names) == 1 else ", ".join(names[:-1]) + " and " + names[-1]


def note_paragraphs() -> list[list[str]]:
    """The paragraphs of the author's note (lists of lines; the last one is the signature), comments dropped."""
    text = re.sub(r"<!--.*?-->", "", NOTE.read_text(), flags=re.DOTALL).strip()
    return [para.split("\n") for para in re.split(r"\n\s*\n", text)]


def tex(text: str) -> str:
    for a, b in (("\\", "\\textbackslash{}"), ("&", "\\&"), ("%", "\\%"), ("_", "\\_"), ("#", "\\#"),
                 ("$", "\\$")):
        text = text.replace(a, b)
    text = re.sub(r"\bOSET\b", r"\\oset{}", text)
    return re.sub(r"(\d)-(\d)", r"\1--\2", text)


def render_preface() -> str:
    paras = note_paragraphs()
    body = [tex(" ".join(p)) for p in paras[:-1]]
    sign = " \\\\\n".join(tex(line) for line in paras[-1])
    return ("% Generated by devtools/contributors.py from docs/author-note.md (the note of the author, also at the\n"
            "% top of CONTRIBUTORS.md); edit that file, not this one.\n"
            "\\chapter*{Preface}\n\\addcontentsline{toc}{chapter}{Preface}\n\n{\\itshape\n" + "\n\n".join(body)
            + "\n\n\\begin{flushright}\n" + sign + "\n\\end{flushright}\n}\n")


def render(contrib: dict) -> str:
    lines = ["# Contributors", "",
             "<!-- Generated by devtools/contributors.py from docs/author-note.md (the note, hand-written) and the",
             "lists CONTRIBUTORS, COLLABORATORS and ACKNOWLEDGED of the generator; edit those, not this file. -->", "",
             ]
    # the note of the author: an italic box (a quotation block) at the top, with its signature
    paras = note_paragraphs()
    lines += [q for para in paras[:-1] for q in (f"> *{' '.join(para)}*", ">")]
    lines += ["  \n".join(f"> *{line}*" for line in paras[-1]), "", "## Contributors", "",
              "The people with significant algorithmic contributions to OSET, each with the parts found for them",
              "in the Authors lines of the code (MATLAB, Python, benchmarks and developer tools): the toolbox",
              "folders, as `<domain>/<package>` (the same for `matlab/tools/` and `python/src/oset/`), or the",
              "toolboxes included in OSET.", ""]
    entries = {**CONTRIBUTORS, **COLLABORATORS}
    for name in sorted(entries, key=lambda n: (surname(n), n)):
        lines.append(f"- **{name}**: {entries[name]}")
        lines += person_lines(contrib[name]) if name in contrib else []
    acknowledged = sorted(ACKNOWLEDGED, key=lambda n: (surname(n), n))
    lines += ["", "## Acknowledgements", "", f"We thank the following people {ACKNOWLEDGEMENT}:", ""]
    lines += [f"- {name}" for name in acknowledged]
    lines += ["", "## Third-party code", "",
              ("Code by other authors kept in `third_party/` under its own licence. OSET developers may have "
               "contributed to"), ("porting or maintaining it (the wavedet, JADE and BDF-reader ports and "
                                   "edits: Reza Sameni), but it is kept"),
              "under its original licence; see [third_party/README.md](third_party/README.md):", ""]
    for pkg, (_, names) in THIRD_PARTY.items():
        lines.append(f"- `{pkg}`: {', '.join(names)}")
    return "\n".join(lines) + "\n"


def third_party_missing() -> list[str]:
    missing = []
    for folder, names in THIRD_PARTY.values():
        root = NEW / "third_party" / folder
        files = [root] if root.is_file() else [f for f in root.rglob("*") if f.is_file()]
        text = "".join(f.read_bytes().decode("utf-8", errors="ignore") + f.read_bytes().decode("latin-1")
                       for f in files)
        missing += [f"third_party/{folder}: {n!r} not found" for n in names if n not in text]
    return missing


def decisions(contrib: dict) -> list[str]:
    """Every person named in the code is the maintainer, a contributor, acknowledged, unlisted or a third-party
    author; every contributor is named in the code; the sets are disjoint and their names have aliases."""
    third = {n for _, names in THIRD_PARTY.values() for n in names}
    sets = {"CONTRIBUTORS": set(CONTRIBUTORS), "ACKNOWLEDGED": set(ACKNOWLEDGED), "UNLISTED": set(UNLISTED)}
    decided = {MAINTAINER} | third | set().union(*sets.values())
    errors = [f"no decision for {n!r} (named in the Authors lines of {', '.join(sorted(contrib[n]))}): add the "
              "person to CONTRIBUTORS, ACKNOWLEDGED or UNLISTED" for n in sorted(contrib) if n not in decided]
    errors += [f"contributor {n!r} is not named in the Authors lines of the code" for n in CONTRIBUTORS
               if n not in contrib]
    names = sorted(n for s in sets.values() for n in s)
    errors += [f"{n!r} is in more than one of CONTRIBUTORS, ACKNOWLEDGED, UNLISTED" for n in set(names)
               if names.count(n) > 1]
    errors += [f"{n!r} has no entry in ALIASES" for n in sorted(set(names)) if n not in ALIASES]
    return errors


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--aliases", action="store_true", help="print the spellings found for each person")
    args = ap.parse_args()
    contrib, spellings, unknown = scan()
    errors = [f"unknown name (add it to ALIASES or NOT_NAMES): {u}" for u in unknown] + third_party_missing()
    errors += decisions(contrib)
    if args.aliases:
        for name in sorted(spellings, key=surname):
            print(f"{name}: {sorted(spellings[name])}")
    if errors:
        print("\n".join(errors))
        sys.exit(1)
    outputs = {OUT: render(contrib), PREFACE: render_preface()}
    if args.check:
        stale = [p.relative_to(NEW).as_posix() for p, t in outputs.items() if not p.exists() or p.read_text() != t]
        print(f"out of date: {', '.join(stale)}" if stale else "up to date")
        sys.exit(1 if stale else 0)
    for path, text in outputs.items():
        path.write_text(text)
    print(f"wrote {OUT.relative_to(NEW)} and the preface (maintainer, {len(CONTRIBUTORS)} contributors, "
          f"{len(ACKNOWLEDGED)} acknowledged)")


if __name__ == "__main__":
    main()
