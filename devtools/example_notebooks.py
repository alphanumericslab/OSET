"""Build the notebooks of the paired examples from the Python examples.

Every MATLAB example (matlab/examples/<domain>/example_<name>.m, many of them from legacy OSET test scripts)
has a Python twin (python/examples/<domain>/example_<name>.py). The Python examples are narrated scripts in
the percent format: the module docstring introduces the example, and "# %% [markdown]" blocks
(markdown text in comment lines) separate the code sections, which start at "# %%". This script
builds, from the examples:

* one notebook per example, python/notebooks/<domain>/example_<name>.ipynb (the notebook equivalent of
  the legacy MATLAB test script; the legacy names are listed in python/notebooks/README.md);
* the demo notebooks of each domain, which run the examples of the domain in sequence: one notebook,
  python/notebooks/<domain>/demos_<domain>.ipynb, or, for the domains of DEMO_PARTS, one notebook per
  application, python/notebooks/<domain>/demos_<domain>_<application>.ipynb (every demo notebook stays under
  MAX_DEMO_BYTES, which GitHub's notebook viewer renders);
* the "Demos" table (one row per demo notebook) between the DEMOS_START and DEMOS_END markers of
  python/README.md and python/notebooks/README.md (the latter written by devtools/folder_readmes.py too).

The hand-written topic notebooks of the same folders (python/notebooks/<domain>/tutorial_<topic>.ipynb) are
not generated and are left untouched.

The notebooks are generated: edit the example, then rerun this script and devtools/run_notebooks.py on the
notebooks it wrote (which stores the outputs); when only the markdown text changed, the markdown cells are updated in place and
the stored outputs are kept (also when only the generated __file__ line of a code cell changed: it only
feeds the sys.path insertions of the example, which the setup cell already makes). A demo notebook built anew
(a new part, or examples moved between parts) takes the stored outputs of the code cells that the demo
notebooks of its domain already hold (same code), so that its figures do not change; the others are left
without outputs for devtools/run_notebooks.py. With --check, the script only reports notebooks whose text or
code differs from the examples, notebooks whose generated __file__ does not resolve to the Python example it
was built from, examples missing from DEMO_PARTS (or listed twice, or not existing), demo notebooks larger
than MAX_DEMO_BYTES and out-of-date Demos tables (used by the unit tests).

Usage (from the repository root):
    python devtools/example_notebooks.py [--check]

Reza Sameni, 2026
The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from __future__ import annotations

import argparse
import ast
import csv
import re
import sys
from pathlib import Path

import nbformat

NEW = Path(__file__).resolve().parents[1]
PY = NEW / "python" / "examples"
NB = NEW / "python" / "notebooks"

TITLES = {
    "bss": "Blind source separation",
    "ecg": "ECG processing",
    "eeg": "EEG processing",
    "emg": "EMG processing",
    "fetal-ecg": "Fetal ECG extraction",
    "generic": "Generic signal processing and linear algebra",
    "io": "Data files",
    "modeling": "ECG and VCG generators",
    "sqi": "Signal quality indexes",
}

# GitHub's notebook viewer gives up on large notebooks: a 15.8 MB demo (all the generic examples) is the largest
# checked to render, the 34 MB demo of the ECG examples does not. A demo notebook larger than this is split by
# application (DEMO_PARTS).
MAX_DEMO_BYTES = 16_000_000

# The demos split by application: domain -> [(part, title, what it covers, [examples without the example_
# prefix])]; the part is python/notebooks/<domain>/demos_<domain>_<part>.ipynb. Every example of the domain is in
# exactly one part (checked by --check). The other domains have one demo notebook, demos_<domain>.ipynb.
DEMO_PARTS: dict[str, list[tuple[str, str, str, list[str]]]] = {
    "ecg": [
        ("peaks_rhythm", "R-peaks, heart rate and rhythm",
         ("R-peak detectors, heart rate, heart rate fragmentation and variability, multilead peaks and pacing "
          "spikes, atrial activity, rhythm measures, PPG fiducials, acoustic beat detection and ECG-derived "
          "respiration"),
         ["peak_det_likelihood", "peak_det_two_stage_matched_filter", "peak_detectors",
          "peak_det_matched_filter_pwr_env", "peak_detection", "heart_rate", "heart_rate_variability",
          "multilead_peaks_and_pacing", "atrial_activity", "rhythm_measures", "rhythm_12lead", "ppg_fiducials", "acoustic_peak_detection",
          "ecg_derived_respiration"]),
        ("filtering", "Baseline removal, denoising and filtering",
         ("Baseline wander removal, smoothness-prior, Kalman (EKF) and beat-model denoising, the Kalman notch "
          "filter, the LMS adaptive filter and the ECG spectrum"),
         ["baseline_wander_median_filter", "baseline_wander_dft", "baseline_wander_curve_fitting",
          "sparse_baseline_removal", "baseline_filters", "ecg_smoothness_prior_denoising", "ecg_ekf_denoising",
          "ecg_beat_model_denoising", "ecg_kalman_notch", "adaptive_filter_lms", "ecg_spectrum"]),
        ("delineation_features", "Phase, delineation and features",
         ("ECG phase and mean beats, wave bounds, delineation and its 12-lead fusion, LSIM, QT intervals, "
          "Gaussian beat models, beat selection, morphology and feature sets"),
         ["ecg_phase_wrapping", "ecg_phase_and_mean_beat", "ecg_phase_and_events", "avg_beat_wave_bounds",
          "ecg_delineation", "ecg_delineation_12lead_methods", "12lead_fusion", "lsim_building_blocks",
          "qt_interval_gaussian_fit", "qt_gaussian_kernels", "gaus_fit_log_poly", "ecg_beat_fitter_gmm",
          "ecg_beat_fitter_gmm_auto", "ecg_multilead_beat_selection", "ecg_morphology", "ecg_feature_sets",
          "ecg_wave_measurements", "ecg_axis_features", "ecg_features_12lead", "script_extract_features"]),
        ("multichannel", "Multichannel ECG and VCG",
         ("ICA, PCA and PiCA components, VCG construction, loop alignment and features, the electrode-to-lead "
          "matrix and exchanged electrodes, multi-lead viewers, Laplacian eigenmaps and the correlation dimension"),
         ["ecg_ica_pca_pica_components", "ecg_ica_vcg", "vcg_construction", "vcg_loop_alignment", "vcg_features",
          "ecg_electrode_swap", "multi_lead_ecg_viewers", "laplacian_eigenmap", "correlation_dimension"]),
        ("images", "ECG images",
         "Grid size of an ECG image, extraction of the trace and its alignment with the original signal",
         ["ecg_image_digitization"]),
    ],
    "generic": [
        ("filters", "Filters and filter design",
         ("Band-pass, baseline and outlier filters, Kalman notch and ARMA filters, the common-mode noise canceller, "
          "equalizer and innovations filter design, and the extended Kalman filter and smoother"),
         ["arma_filter_kalman", "bandpass_filters", "baseline_outlier_filters", "common_mode_noise_canceller",
          "equalizer_filter_design", "linear_phase_equalizer_design", "notch_filter_kalman",
          "notch_filter_kalman_stability", "notch_kalman_filters", "spatio_temp_innovs_flt_designer",
          "state_space_filter_ekf"]),
        ("signals", "Signal statistics, tracking and models",
         ("Signal statistics, scaling and quantization, instantaneous and sliding lag correlations, frequency "
          "tracking, spectral power, splines and time warping, noise and process models, AR modal analysis, "
          "estimator fusion, binary signal files, blood pressure and electrodermal activity features, "
          "state-space model identification, sliding exponential fits, alignment of two recordings and median "
          "resampling of irregular series"),
         ["signal_statistics", "data_scaling_quantization", "binary_signal_io", "instantaneous_correlation",
          "sliding_lag_correlation", "ifm_correlator", "relative_spectral_power", "periodic_splines",
          "warping_transform", "noise_markov_generators", "modified_van_der_pol", "modal_analysis_ar",
          "fusion_blue", "bp_features", "eda_features", "state_space_identify_em", "exponential_fit_sliding",
          "signal_align_xcorr", "resample_sliding_median"]),
        ("linear_algebra", "Linear algebra",
         "Householder triangularization, Jacobi diagonalization, generalized SVD, orthogonal Procrustes and "
         "subspace mapping",
         ["linear_algebra", "householder_triangularization_01", "householder_triangularization_02",
          "householder_triangularization_03", "jacobi_diagonalization_01", "jacobi_diagonalization_02",
          "generalized_svd", "orthogonal_procrustes", "subspace_mapping"]),
    ],
}

# What the demo notebook of each domain that is not split covers (the Demos table)
DEMO_COVERS = {
    "bss": "ICA (JADE) of simulated and real mixtures, periodic and spectral component analysis, second-order "
           "blind identification (SOBI), dimension reduction, permutation correction, component similarity and "
           "one-to-one component matching",
    "eeg": "ECG and EOG artifact removal, event-related potentials, synthetic EEG, EEG phase estimation and "
           "features, phase locking values and connectivity",
    "emg": "BioSemi BDF trial files, EMG trends, amplitude, onset, contraction and spectral measures",
    "fetal-ecg": "Preprocessing, maternal ECG cancellation, fetal ECG extraction (EKF, PCA, ICA, PiCA), denoising, "
                 "periodicity and fetal heart rate series",
    "io": "MATLAB v4 MAT-files and HTML reports, WFDB (PhysioNet) records",
    "modeling": "Gaussian-kernel beat models, single-channel and dipole (VCG) ECG generators, T-wave alternans, "
                "noise models, synthetic maternal-fetal ECG mixtures and a continuous-wave Doppler ultrasound signal",
    "sqi": "Signal quality indexes of ECG and fetal ECG channels, and the channel rankings they give",
}

DEMOS_START = "<!-- demos-table:start (generated by devtools/example_notebooks.py) -->"
DEMOS_END = "<!-- demos-table:end -->"


def examples(domain: str) -> list[Path]:
    """The paired examples of a domain (python/examples/<domain>/example_*.py; helpers start with _)."""
    return sorted((PY / domain).glob("example_*.py"))


def split(path: Path) -> tuple[str, list[tuple[str, str]]]:
    """(docstring, [(cell type, source), ...]) of a narrated example."""
    src = path.read_text()
    tree = ast.parse(src)
    doc = ast.get_docstring(tree) or ""
    lines = src.splitlines()
    if tree.body and isinstance(tree.body[0], ast.Expr) and isinstance(getattr(tree.body[0], "value", None), ast.Constant):
        lines = lines[tree.body[0].end_lineno:]
    cells, kind, cur = [], "code", []

    def flush():
        text = "\n".join(cur).strip("\n")
        if text:
            cells.append((kind, text))
    for ln in lines:
        if ln.strip() == "# %% [markdown]":
            flush()
            kind, cur = "markdown", []
        elif ln.strip() == "# %%":
            flush()
            kind, cur = "code", []
        elif kind == "markdown":
            cur.append(ln[2:] if ln.startswith("# ") else ln.lstrip("#"))
        else:
            cur.append(ln)
    flush()
    return doc, cells


def legacy_names() -> dict[str, list[str]]:
    """Legacy MATLAB test scripts of each example (devtools/function_index.csv)."""
    out: dict[str, list[str]] = {}
    inv = NEW / "devtools" / "function_index.csv"
    if inv.exists():
        for r in csv.DictReader(inv.open()):
            if r["example"]:
                out.setdefault(r["example"], []).append(r["name"])
    return out


def setup_cell(domain: str, rel: str) -> str:
    return ("%matplotlib inline\n"
            "import sys\n"
            "from pathlib import Path\n\n"
            f"sys.path.insert(0, str(Path('{rel}examples').resolve()))  # oset_examples (sample records)\n"
            f"sys.path.insert(0, str(Path('{rel}examples/{domain}').resolve()))  # helpers of the examples\n"
            "import oset.generic.random as _oset_random  # OSET's MATLAB-compatible random state (reset before each example)")


def example_cells(p: Path, domain: str, rel: str, level: int) -> list:
    """The cells of one example; markdown headings are shifted to the given level."""
    _, cells = split(p)
    pre = "_oset_random.rng(0)  # MATLAB's default random state, as in the paired MATLAB example\n"
    if any("__file__" in c for k, c in cells if k == "code"):
        # the notebook is in python/notebooks/<domain>/: rel leads to python/, the example is in examples/
        pre += f"__file__ = str(Path('{rel}examples/{domain}/{p.name}').resolve())\n"
    out, first = [], True
    for kind, text in cells:
        if kind == "markdown":
            text = re.sub(r"^## ", "#" * level + " ", text, flags=re.MULTILINE)
            out.append(nbformat.v4.new_markdown_cell(text))
        else:
            out.append(nbformat.v4.new_code_cell((pre if first else "") + text))
            first = False
    return out


def links(p: Path, domain: str, legacy: dict) -> str:
    rel = p.relative_to(NEW).as_posix()
    mat = f"matlab/examples/{domain}/{p.stem}.m"
    old = legacy.get(f"{domain}/{p.stem}", [])
    s = f"Python: `{rel}`; MATLAB twin: `{mat}`"
    if old:
        s += "; legacy MATLAB test script(s): " + ", ".join(f"`{n}`" for n in sorted(old))
    return s + "."


def summary(doc: str) -> tuple[str, str]:
    """(first paragraph on one line, the other paragraphs) of an example docstring."""
    first, _, rest = doc.strip().partition("\n\n")
    return " ".join(first.split()), rest.strip()


def build_example(p: Path, domain: str, legacy: dict) -> nbformat.NotebookNode:
    doc, _ = split(p)
    title, rest = summary(doc)
    cells = [nbformat.v4.new_markdown_cell(f"# {title.rstrip('.')}\n\n{rest}\n\n{links(p, domain, legacy)}\n\n"
                                           f"*Generated from the Python example by `devtools/example_notebooks.py`; "
                                           f"edit the example, not the notebook.*"),
             nbformat.v4.new_code_cell(setup_cell(domain, "../../"))]
    cells += example_cells(p, domain, "../../", 2)
    nb = nbformat.v4.new_notebook(cells=cells)
    nb.metadata["kernelspec"] = {"display_name": "Python 3", "language": "python", "name": "python3"}
    return nb


def demo_parts(domain: str) -> list[tuple[Path, str, str, list[Path]]]:
    """[(notebook, title, what it covers, examples)] of the demo notebooks of a domain, in the order of
    DEMO_PARTS (one notebook with all the examples for a domain that is not split)."""
    stem = f"demos_{domain.replace('-', '_')}"
    if domain not in DEMO_PARTS:
        return [(NB / domain / f"{stem}.ipynb", "all the examples", DEMO_COVERS.get(domain, ""), examples(domain))]
    return [(NB / domain / f"{stem}_{part}.ipynb", title, covers,
             [PY / domain / f"example_{n}.py" for n in names])
            for part, title, covers, names in DEMO_PARTS[domain]]


def part_errors(domains: list[str]) -> list[str]:
    """Examples of the split domains that are in no part, in several parts, or that do not exist."""
    out = []
    for d in sorted(DEMO_PARTS):
        have = {p.stem[len("example_"):] for p in examples(d)}
        listed = [n for _, _, _, names in DEMO_PARTS[d] for n in names]
        out += [f"{d}: example_{n} is in no part of DEMO_PARTS" for n in sorted(have - set(listed))]
        out += [f"{d}: example_{n} of DEMO_PARTS does not exist" for n in sorted(set(listed) - have)]
        out += [f"{d}: example_{n} is in several parts of DEMO_PARTS" for n in sorted(set(listed))
                if listed.count(n) > 1]
    out += [f"DEMO_PARTS: {d} is not a domain of python/examples/" for d in sorted(set(DEMO_PARTS) - set(domains))]
    return out


def build(domain: str, legacy: dict, part: tuple[Path, str, str, list[Path]] | None = None) -> nbformat.NotebookNode:
    title = TITLES.get(domain, domain)
    if domain not in DEMO_PARTS:
        intro = (f"# {title}: demos\n\n"
                 f"All the paired examples of `python/examples/{domain}/` in one notebook, one section per "
                 f"example (each example also has its own notebook, `python/notebooks/{domain}/example_*.ipynb`). ")
        exs = examples(domain)
    else:
        path, ptitle, covers, exs = part
        others = [f"[{t}]({q.name})" for q, t, _, _ in demo_parts(domain) if q != path]
        intro = (f"# {title}: demos, {ptitle.lower() if ptitle[1:2].islower() else ptitle}\n\n"
                 f"{covers}: {len(exs)} paired examples of `python/examples/{domain}/`, one section per example (each "
                 f"example also has its own notebook, `python/notebooks/{domain}/example_*.ipynb`). The demos of "
                 f"the domain are split by application, so that every notebook stays small enough for GitHub's "
                 f"notebook viewer; the other parts: {', '.join(others)} (all the demos: the Demos table of "
                 f"[python/notebooks/README.md](../README.md#demos)). ")
    cells = [nbformat.v4.new_markdown_cell(
        intro +
        f"The "
        f"paired MATLAB examples in `matlab/examples/{domain}/` give the same results (the variables "
        f"listed in `tests/reference/examples/parity.json` are compared by `python/tests/test_examples.py`; normal random draws agree statistically, not sample by sample, see `python/notebooks/README.md`).\n\n"
        f"This notebook is generated by `devtools/example_notebooks.py`: edit the examples, not "
        f"the notebook."),
        nbformat.v4.new_code_cell(setup_cell(domain, "../../"))]
    for p in exs:
        doc, _ = split(p)
        first, rest = summary(doc)
        cells.append(nbformat.v4.new_markdown_cell(
            f"## {p.stem}\n\n**{first.rstrip('.')}.**\n\n{rest}\n\n{links(p, domain, legacy)}"))
        cells += example_cells(p, domain, "../../", 3)
    nb = nbformat.v4.new_notebook(cells=cells)
    nb.metadata["kernelspec"] = {"display_name": "Python 3", "language": "python", "name": "python3"}
    return nb


def demos_table() -> list[str]:
    """The Demos table (links relative to python/notebooks/; python/README.md prefixes notebooks/)."""
    domains = sorted(d.name for d in PY.iterdir() if d.is_dir() and examples(d.name))
    out = ["| Domain | Demo notebook | What it covers | Examples |", "|---|---|---|---|"]
    for d in domains:
        for path, title, covers, exs in demo_parts(d):
            rel = path.relative_to(NB).as_posix()
            out.append(f"| {TITLES.get(d, d)} | [{title[:1].upper() + title[1:]}]({rel}) | {covers} | {len(exs)} |")
    return out


def demos_block(prefix: str = "") -> str:
    """The Demos table between its markers, its links prefixed by prefix (the folder of python/notebooks/)."""
    rows = [re.sub(r"\]\(", f"]({prefix}", r, count=1) if r.startswith("| ") and "](" in r else r
            for r in demos_table()]
    return "\n".join([DEMOS_START, "", *rows, "", DEMOS_END])  # blank lines: kramdown reads a table glued to a comment as text


def with_demos_block(text: str, prefix: str) -> str:
    """text with its Demos block replaced (the markers must be there)."""
    i, j = text.find(DEMOS_START), text.find(DEMOS_END)
    if i < 0 or j < i:
        raise SystemExit(f"the Demos table markers ({DEMOS_START} ... {DEMOS_END}) are missing")
    return text[:i] + demos_block(prefix) + text[j + len(DEMOS_END):]


# README -> prefix of the links of its Demos table (python/notebooks/README.md is written by
# devtools/folder_readmes.py, with the same block)
DEMO_READMES = {NEW / "python" / "README.md": "notebooks/", NB / "README.md": ""}


def stored_outputs(domain: str) -> dict[str, tuple]:
    """code source -> (outputs, execution count) of the code cells of the demo notebooks of a domain on disk."""
    out = {}
    for q in sorted((NB / domain).glob("demos_*.ipynb")):
        for c in nbformat.read(q, as_version=4).cells:
            if c.cell_type == "code" and c.get("outputs") and c.source not in out:
                out[c.source] = (c.outputs, c.execution_count)
    return out


def reuse_outputs(nb, stored: dict[str, tuple]) -> tuple[int, int]:
    """Copy the stored outputs of the same code into the code cells of nb (execution counts renumbered);
    (cells given outputs, code cells)."""
    n = k = 0
    for c in nb.cells:
        if c.cell_type != "code":
            continue
        n += 1
        if c.source in stored:
            k += 1
            c.outputs = nbformat.from_dict(stored[c.source][0])
            c.execution_count = k
            for o in c.outputs:
                if o.get("output_type") == "execute_result":
                    o["execution_count"] = k
    return k, n


def sources(nb) -> list[tuple[str, str]]:
    return [(c.cell_type, c.source) for c in nb.cells]


FILE_LINE = re.compile(r"^__file__ = str\(Path\('([^']*)'\)\.resolve\(\)\)$", re.MULTILINE)


def without_file_line(code: str) -> str:
    """A code cell without the generated __file__ line."""
    return FILE_LINE.sub("", code)


def text_only(old, new) -> bool:
    """The two notebooks differ only in the text of their markdown cells or in the generated __file__ line
    of their code cells (which only feeds the sys.path insertions of the example: the outputs are kept)."""
    a, b = sources(old), sources(new)
    return len(a) == len(b) and all(x[0] == y[0] and (x[0] == "markdown" or x[1] == y[1] or
                                                      without_file_line(x[1]) == without_file_line(y[1]))
                                    for x, y in zip(a, b))


def broken_file_paths(path: Path, nb) -> list[str]:
    """The generated __file__ paths of a notebook that do not resolve, from its folder, to an existing file."""
    return [m.group(1) for c in nb.cells if c.cell_type == "code" for m in FILE_LINE.finditer(c.source)
            if not (path.parent / m.group(1)).resolve().is_file()]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="report out-of-date notebooks (exit 1)")
    args = ap.parse_args()
    domains = sorted(d.name for d in PY.iterdir() if d.is_dir() and examples(d.name))
    errors = part_errors(domains)
    if errors and not args.check:
        sys.exit("DEMO_PARTS does not match the examples: " + "; ".join(errors))
    legacy = legacy_names()
    wanted, demos = {}, {}
    for d in domains:
        for part in demo_parts(d):
            wanted[part[0]] = build(d, legacy, part)
            demos[part[0]] = d
        for p in examples(d):
            wanted[NB / d / f"{p.stem}.ipynb"] = build_example(p, d, legacy)
    stored: dict[str, dict] = {}  # domain -> the outputs of its demo notebooks on disk (read before any write)
    stale = []
    for path, nb in wanted.items():
        old = nbformat.read(path, as_version=4) if path.exists() else None
        if old is not None and sources(old) == sources(nb):
            continue
        stale.append(path.relative_to(NB).as_posix())
        if not args.check:
            path.parent.mkdir(exist_ok=True)
            if old is not None and text_only(old, nb):  # keep the stored outputs
                for c_old, c_new in zip(old.cells, nb.cells):
                    c_old.source = c_new.source
                nbformat.write(old, path)
                stale[-1] += " (text only)"
            else:
                if path in demos:  # the outputs of the same code in the demo notebooks of the domain
                    d = demos[path]
                    if d not in stored:
                        stored[d] = stored_outputs(d)
                    k, n = reuse_outputs(nb, stored[d])
                    stale[-1] += f" (stored outputs of {k} of its {n} code cells reused)"
                nbformat.write(nb, path)
    extra = sorted(p.relative_to(NB).as_posix() for p in
                   list(NB.glob("*.ipynb")) + [q for d in domains for pat in ("example_*.ipynb", "demos_*.ipynb")
                                               for q in (NB / d).glob(pat)]
                   if p not in wanted)  # tutorial_*.ipynb are written by hand
    # Every generated __file__ must name the Python example the notebook was built from
    broken = [(path, b) for path, nb in wanted.items() for b in broken_file_paths(path, nb)]
    # The Demos tables of the READMEs
    tables = [path for path, prefix in DEMO_READMES.items()
              if not path.exists() or with_demos_block(path.read_text(), prefix) != path.read_text()]
    if args.check:
        # the notebooks on disk too (a stale generator could have written them)
        broken += [(path, b) for path in wanted if path.exists()
                   for b in broken_file_paths(path, nbformat.read(path, as_version=4))]
        big = [(path, path.stat().st_size) for path in demos if path.exists() and path.stat().st_size > MAX_DEMO_BYTES]
        for e in errors:
            print(e)
        for s in stale + extra:
            print(f"out of date: python/notebooks/{s}")
        for path, b in sorted(set(broken)):
            print(f"__file__ does not resolve: python/notebooks/{path.relative_to(NB).as_posix()}: {b}")
        for path, size in big:
            print(f"larger than {MAX_DEMO_BYTES / 1e6:g} MB (GitHub's notebook viewer): "
                  f"python/notebooks/{path.relative_to(NB).as_posix()} ({size / 1e6:.1f} MB): split it in DEMO_PARTS")
        for path in tables:
            print(f"out of date: the Demos table of {path.relative_to(NEW).as_posix()}")
        sys.exit(1 if errors or stale or extra or broken or big or tables else 0)
    if broken:
        sys.exit("generated __file__ paths that do not resolve: " +
                 ", ".join(f"{path.relative_to(NB).as_posix()}: {b}" for path, b in broken))
    for path in tables:
        path.write_text(with_demos_block(path.read_text(), DEMO_READMES[path]))
        print(f"wrote the Demos table of {path.relative_to(NEW).as_posix()}")
    print(f"wrote {len(stale)} notebook(s) (run devtools/run_notebooks.py on them to store their outputs)")
    for s in stale:
        print(f"  {s}")
    for s in extra:
        (NB / s).unlink()
        print(f"removed {s}")
    for path in demos:
        if path.exists() and path.stat().st_size > MAX_DEMO_BYTES:
            print(f"warning: python/notebooks/{path.relative_to(NB).as_posix()} is larger than "
                  f"{MAX_DEMO_BYTES / 1e6:g} MB (GitHub's notebook viewer): split it in DEMO_PARTS")


if __name__ == "__main__":
    main()
