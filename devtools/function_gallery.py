"""Write the function gallery: where each OSET function can be seen in action.

For every shipped MATLAB function (matlab/tools, without the deprecated wrappers) and every public Python
function (the __all__ of oset.<domain>), the script lists the places where it is used, from the shared index
codebase.function_uses() (also used by devtools/folder_readmes.py for the Examples column of the function tables):

  Python notebooks   the topic notebooks (python/notebooks/<domain>/tutorial_<topic>.ipynb) and the example
                     notebooks (python/notebooks/<domain>/example_<name>.ipynb, scanned from the narrated Python
                     examples python/examples/<domain>/example_<name>.py they are built from);
  MATLAB examples    matlab/examples/<domain>/example_<name>.m;
  tests              the MATLAB unit tests (matlab/tests) and the Python unit tests (python/tests).

A function is used where its name appears as a whole identifier outside strings and comments (a call, or a
reference such as a function handle); a name that is the prefix of another one does not match it. It writes:

  docs/function-gallery.md    one section per domain, one table per subpackage: function, what it does, the
                              first notebooks and MATLAB examples that use it, and the number of MATLAB and
                              Python unit tests;
  docs/function-gallery.csv   every place of every function (the "+n more" links of the page lead to it).

Rule (the gallery gate): every function is shown in at least one Python notebook (if it has a Python version)
and in at least one MATLAB example (if it has a MATLAB version), except
  - the MATLAB-only helper subpackages of HELPER_SUBPACKAGES (numpy/scipy emulations, private helpers of the
    12-lead detectors), and
  - the exemptions of devtools/test_exemptions.csv, with their reason: language "notebook" (no Python notebook)
    and "matlab_example" (no MATLAB example).

With --check, the script reports whether the files are up to date and whether the rule holds (exit 1
otherwise; used by python/tests/test_codebase.py); --gaps lists the functions that break the rule, by domain.

Usage (from the repository root):
    python devtools/function_gallery.py [--check] [--gaps]

Reza Sameni, 2026
The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from __future__ import annotations

import argparse
import csv
import io
import os
import sys
from collections import Counter
from pathlib import Path

NEW = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(NEW / "devtools"))
import codebase
import folder_readmes

PAGE = NEW / "docs" / "function-gallery.md"
CSV = NEW / "docs" / "function-gallery.csv"
# MATLAB-only subpackages of helpers, not shown in examples (their description: folder_readmes.MATLAB_ONLY)
HELPER_SUBPACKAGES = {
    ("generic", "compat"): "numpy/scipy emulations used by the MATLAB ports to match their Python reference "
                           "exactly; not called by users",
    ("ecg", "detections_12lead"): "private helpers of the 12-lead detectors (MATLAB only; in Python the private "
                                  "module oset.ecg._detections_12lead); shown through the detectors",
}
MAX_LINKS = 2  # links per cell of the page, then "+n more"


def exemptions() -> dict[tuple[str, str], str]:
    """(language, function) -> reason, from devtools/test_exemptions.csv."""
    with (NEW / "devtools" / "test_exemptions.csv").open() as f:
        return {(r["language"], r["function"]): r["reason"] for r in csv.DictReader(f)}


def functions() -> list[dict]:
    """One row per function: name, domain, subpackage, description, MATLAB/Python availability, its uses
    (codebase.function_uses) and whether it is exempted from the notebook and the MATLAB example rule."""
    uses = codebase.function_uses()
    ml, py = codebase.shipped_functions(), codebase.py_public()
    ex = exemptions()
    rows = []
    for dom in codebase.PY_DOMAINS:
        for r in folder_readmes.domain_rows(dom):
            n = r["name"]
            helper = HELPER_SUBPACKAGES.get((dom, r["sub"]))
            u = uses[n]
            rows.append({"name": n, "domain": dom, "sub": r["sub"], "desc": r["desc"],
                         "ml": n in ml, "py": n in py, "uses": u,
                         "notebooks": codebase.function_notebooks(n),
                         "nb_exempt": helper or ex.get(("notebook", n)),
                         "mex_exempt": helper or ex.get(("matlab_example", n))})
    return rows


def gaps(rows: list[dict] | None = None) -> list[str]:
    """The functions that break the gallery rule: 'domain: name (no Python notebook / no MATLAB example)'."""
    out = []
    for r in rows if rows is not None else functions():
        miss = []
        if r["py"] and not r["notebooks"] and not r["nb_exempt"]:
            miss.append("no Python notebook")
        if r["ml"] and not r["uses"]["matlab_examples"] and not r["mex_exempt"]:
            miss.append("no MATLAB example")
        if miss:
            out.append(f"{r['domain']}: {r['name']} ({', '.join(miss)})")
    return out


def rel(p: Path, base: Path) -> str:
    return Path(os.path.relpath(p, base)).as_posix()


def _label(p: Path) -> str:
    return p.stem


def _cell(paths: list[Path], available: bool, exempt: str | None) -> str:
    if not available:
        return "-"
    if not paths:
        return "*helper*" if exempt else "**none**"
    links = [f"[{_label(p)}]({rel(p, PAGE.parent)})" for p in paths[:MAX_LINKS]]
    more = len(paths) - MAX_LINKS
    return ", ".join(links) + (f", [+{more} more]({CSV.name})" if more > 0 else "")


def _tests(r: dict) -> str:
    def one(kind: str, available: bool) -> str:
        ps = r["uses"][kind]
        if not available:
            return "-"
        return f"[{len(ps)}]({rel(ps[0], PAGE.parent)})" if ps else "0"
    return f"{one('matlab_tests', r['ml'])} · {one('python_tests', r['py'])}"


def page(rows: list[dict]) -> str:
    doms = [d for d in codebase.PY_DOMAINS if any(r["domain"] == d for r in rows)]
    def counts(sel: list[dict]) -> tuple[int, int, int, int, int]:
        """shown in a notebook, Python functions not exempted, shown in a MATLAB example, MATLAB functions not
        exempted, exempted (helpers)"""
        nb = [r for r in sel if r["py"] and not (r["nb_exempt"] and not r["notebooks"])]
        m = [r for r in sel if r["ml"] and not (r["mex_exempt"] and not r["uses"]["matlab_examples"])]
        helpers = sum(1 for r in sel if r not in nb and r not in m)
        return (sum(bool(r["notebooks"]) for r in nb), len(nb), sum(bool(r["uses"]["matlab_examples"]) for r in m),
                len(m), helpers)
    a, b, c, d, h = counts(rows)
    out = ["# Where to see each function in action\n",
           ("Every OSET function, with the Python notebooks and the MATLAB examples that use it, and the number of "
            "unit tests that call it. The notebooks are the topic notebooks "
            "([python/notebooks/](../python/notebooks/README.md), Python) and the example notebooks, each built from a "
            "narrated Python example that has a MATLAB twin with the same narration and, on the compared variables "
            "(`tests/reference/examples/parity.json`), the same results "
            "([matlab/examples/](../matlab/examples/README.md)). Open a notebook on GitHub to see its stored "
            "outputs, or run a MATLAB example section by section.\n"),
           (f"{a} of the {b} Python functions are shown in a notebook and {c} of the {d} MATLAB functions in a MATLAB "
            f"example; {h} functions are helpers, not shown. *helper* marks the functions not "
            "meant to be called directly (the numpy/scipy emulations of `generic/compat`, the private helpers of the "
            "12-lead detectors, dependency checks and aliases; the reasons are in "
            "[devtools/test_exemptions.csv](../devtools/test_exemptions.csv)); `-` means that the function does not "
            "exist in that language ([language_gaps.csv](language_gaps.csv)). At most two places are linked per "
            f"cell, the most specific first; every place is listed in [{CSV.name}]({CSV.name}). **Tests** gives the "
            "number of MATLAB and Python test files that use the function: they call it, name it in a string (the "
            "stored-reference cases call the functions by name) or, in MATLAB, replay its stored references (the "
            "MATLAB/Python parity cases of `tests/reference` are not counted).\n"),
           "| Domain | Functions | In a notebook | In a MATLAB example | Helpers |", "|---|---|---|---|---|"]
    for dom in doms:
        sel = [r for r in rows if r["domain"] == dom]
        a, b, c, d, h = counts(sel)
        out.append(f"| [{dom}](#{dom}) | {len(sel)} | {a} of {b} | {c} of {d} | {h} |")
    out.append("")
    for d in doms:
        sel = [r for r in rows if r["domain"] == d]
        out += [f"## {d}", "", folder_readmes.INTRO.get(d, ""), ""]
        subs = [""] * any(not r["sub"] for r in sel) + sorted({r["sub"] for r in sel if r["sub"]})
        for s in subs:
            sub_rows = [r for r in sel if r["sub"] == s]
            if s:
                out += [f"### {d}/{s}", ""]
            out += ["| Function | What it does | Python notebooks | MATLAB examples | Tests (MATLAB · Python) |",
                    "|---|---|---|---|---|"]
            for r in sub_rows:
                desc = folder_readmes._short(r["desc"], 90)
                out.append(f"| `{r['name']}` | {desc} | {_cell(r['notebooks'], r['py'], r['nb_exempt'])} | "
                           f"{_cell(r['uses']['matlab_examples'], r['ml'], r['mex_exempt'])} | {_tests(r)} |")
            out.append("")
    out.append("*Generated by `devtools/function_gallery.py` from the notebooks, examples and tests; do not edit by "
               "hand.*\n")
    return "\n".join(out)


def table_csv(rows: list[dict]) -> str:
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator="\n")
    w.writerow(["function", "domain", "subpackage", "python_notebooks", "matlab_examples", "matlab_tests",
                "python_tests"])
    for r in rows:
        w.writerow([r["name"], r["domain"], r["sub"],
                    *(" ".join(rel(p, NEW) for p in ps) for ps in
                      (r["notebooks"], r["uses"]["matlab_examples"], r["uses"]["matlab_tests"],
                       r["uses"]["python_tests"]))])
    return buf.getvalue()


def targets(rows: list[dict]) -> dict[Path, str]:
    return {PAGE: page(rows), CSV: table_csv(rows)}


def gap_report(rows: list[dict]) -> str:
    g = gaps(rows)
    by = Counter(x.split(":")[0] for x in g)
    lines = [f"{len(g)} functions without a notebook or a MATLAB example"]
    lines += [f"  {d}: {by[d]}" for d in codebase.PY_DOMAINS if by[d]]
    return "\n".join(lines + [f"  {x}" for x in g])


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="report out-of-date files and gaps (exit 1)")
    ap.add_argument("--gaps", action="store_true", help="list the functions without a notebook or MATLAB example")
    args = ap.parse_args()
    rows = functions()
    if args.gaps:
        print(gap_report(rows))
        return
    if args.check:
        stale = [p for p, text in targets(rows).items() if not p.exists() or p.read_text() != text]
        msg = [f"out of date: {p.relative_to(NEW)}" for p in stale]
        if gaps(rows):
            msg.append(gap_report(rows))
        print("\n".join(msg) or "up to date")
        sys.exit(1 if msg else 0)
    for p, text in targets(rows).items():
        p.write_text(text)
    print(f"wrote {', '.join(str(p.relative_to(NEW)) for p in targets(rows))}")


if __name__ == "__main__":
    main()
