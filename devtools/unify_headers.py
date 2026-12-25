"""Unify the help headers of the OSET MATLAB functions and Python modules.

MATLAB (matlab/**/*.m, except matlab/tools/deprecated): the leading comment block of every function is
rewritten in one layout:

    % name - One-line summary.
    %   Description (optional).
    %
    % Syntax:            Inputs:            Outputs:            Requirements:
    % <other sections in their original order: Notes, Method, Example, ...>
    % References:
    % Revision History:
    % Authors:
    %
    % The Open-Source Electrophysiological Toolbox (OSET)
    % https://github.com/alphanumericslab/OSET

Section names are normalized (Usage -> Syntax, Input -> Inputs, Reference -> References, ...),
section bodies are indented by three spaces (relative indentation kept), the OSET reference is
written once, and licence texts are removed: OSET code carries no per-file licence text (the
repository LICENSE applies), except the files from third-party code whose authors have not relicensed
them (THIRD_PARTY, empty since the third-party tools moved to third_party/), which keep theirs. The functions adapted from other toolboxes (SOURCE_NOTES) get a
Source section: provenance and the changes made in OSET, without licence wording. Python
(python/src/oset/**/*.py): the module docstrings get the same reference, Authors line and Source
section, and their licence paragraphs are removed (same exception).

With --log FILE, the lines removed from each file are listed in FILE (CSV), for review. A
[Changes Made:] review block, if present, is kept at the top. Missing Authors lines are taken from
devtools/function_index.csv.

Usage (from the repository root):
    python devtools/unify_headers.py [--check] [--log FILE]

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
import textwrap
from pathlib import Path

NEW = Path(__file__).resolve().parents[1]
OSET = ["The Open-Source Electrophysiological Toolbox (OSET)", "https://github.com/alphanumericslab/OSET"]
# OSET code carries no per-file licence text: the repository LICENSE (AGPL-3.0-or-later) applies (maintainer,
# 2026-12-22). Exceptions, whose licence statements are kept as they are: functions of matlab/tools and
# python/src/oset imported from third-party code whose authors have not relicensed them.
# None are left (2026-12-22): the third-party tools that OSET uses (the wavedet port, the JADE port jade_r and
# eeg_read_bdf) are kept under their own licences in third_party/ (and python/src/oset/_third_party/), which this
# script does not rewrite, and the chmm-lsim functions are under the OSET licence (LSIM_TOOLBOX below).
THIRD_PARTY: set[str] = set()
# functions adapted from toolboxes whose authors included them in OSET under its licence: their header gets a
# Source section (provenance and the changes made in OSET), rewritten on every run; no licence wording
# the ERP_Connectivity_EMG_Analysis toolbox (Esmaeil Seraj and Karthiga Mahalingam, 2018; GPL-3 until the
# authors' permission, confirmed 2026-12-22; tracker item 198). Legacy name (or None) and changes per function.
ERP_TOOLBOX = ("Adapted from the ERP_Connectivity_EMG_Analysis toolbox (Esmaeil Seraj and Karthiga Mahalingam, "
               "2018; https://github.com/EsiSeraj/ERP_Connectivity_EMG_Analysis; user guide: E. Seraj and "
               "K. Mahalingam, arXiv:1907.02862){0}. Migrated into OSET in 2026 with these changes: {1}; Python "
               "port. Details under Revision History.")
ERP_TOOLBOX_CHANGES = {
    "task_separator": (None, ("help rewritten; the code is unchanged")),
    "sig_trend": (None, ("help rewritten; the code is unchanged")),
    "plv_phase_seq": ("PLV_PhaseSeq", ("snake_case name (PLV_PhaseSeq remains as a deprecated MATLAB wrapper)")),
    "emg_onset": (None, ("calls baseline_sliding_window_twice (it had a local copy of BaseLine2); NaN outputs and "
                  "a warning when no onset is found (the empty outputs made emg_trials_from_bdf fail); several "
                  "channels raise an error (they were mixed into one sequence)")),
    "emg_quantification": (None, ("calls baseline_sliding_window_twice (it had a local copy of BaseLine2); "
                           "typos that made every call fail fixed; the smoothing windows are inputs in seconds "
                           "(defaults: the former samples at 2048 Hz); a trial with a NaN onset is skipped; a "
                           "single trial, non-integer duration*fs and column-vector trials handled")),
    "emg_trials_from_bdf": ("bdf2mat_main", ("renamed from bdf2mat_main (it remains as a deprecated MATLAB "
                            "wrapper); the call to emg_onset fixed (every call with onset_flag = 1 failed); the "
                            "windows scaled by fs/2048 (tuned for 2048 Hz); a trial without an onset gets NaN; "
                            "the onset is detected once with 'nodrift', on the first channel of a vector emg_ch")),
    "erp_quantification": (None, ("reference period and trigger rounded to samples; events end before the next "
                           "event; empty outputs when there is no ERD or ERS event; confidence band mean +/- "
                           "cof_intv*std of the reference period (it was cof_intv*sqrt(std)); column-vector ERPs "
                           "accepted")),
    "trigger_avg_erp": (None, ("calls baseline_sliding_window_twice and bp_filter_complex_ma (it had local copies "
                        "of BaseLine2 and BPFilter5); onset_time may be a vector (one onset per trial); synch_emg "
                        "holds all the trials; the smoothing windows are an input in seconds; time_vec common to "
                        "all trials")),
    "trigger_avg_tf_erp": ("trigger_avg_TF_erp", ("snake_case name (trigger_avg_TF_erp remains as a deprecated "
                           "MATLAB wrapper); calls baseline_sliding_window_twice and bp_filter_complex_ma (it had "
                           "local copies of BaseLine2 and BPFilter5); the method check that made every call fail "
                           "fixed; onset_time may be a vector; window lengths are inputs in seconds; 'STFT' "
                           "averages the power |S|.^2 (it averaged S); 'CWT' on an analytic Morlet filterbank (the "
                           "legacy cwt syntax was removed from MATLAB); time_vec common to all trials")),
    "trigger_synch": (None, ("onset_time may be a vector (one onset per trial); each row of ensemble_eeg is its "
                      "own trial (all rows were the last trial); synch_emg holds all the trials; onsets and "
                      "duration rounded to samples; a trial with a NaN onset is skipped; time_vec common to all "
                      "trials")),
    "phase_est": (None, ("calls bp_filter_complex_ma (it had a local copy of BPFilter5); typos that made every "
                  "call with pertnum fail fixed; averages along the perturbations (pertnum = 1 gave scalars); "
                  "the dither SD is relative to the SD of the band-filtered signal (it was an absolute level)")),
    "pw_coherence": ("PWCoherence", ("snake_case name (PWCoherence remains as a deprecated MATLAB wrapper); calls "
                     "bp_filter_complex_ma (it had a local copy of BPFilter5); onset and steps rounded to "
                     "samples; Welch segments set by the inputs seg_len and overlap (the fixed 1024-sample window "
                     "failed below 1024 Hz); the MSC is averaged over the bins inside freq_rng (it was over all "
                     "the bins); more than 9 steps can be plotted")),
    "pw_plv": ("PWPLV", ("snake_case name (PWPLV remains as a deprecated MATLAB wrapper); no parallel pool (the "
               "random draws of phase_est are reproducible); onset and steps rounded to samples; more than 9 "
               "steps can be plotted")),
    "tc_plv": ("TCPLV", ("snake_case name (TCPLV remains as a deprecated MATLAB wrapper); no parallel pool (the "
               "random draws of phase_est are reproducible); a numeric channel pair and a single trial handled; "
               "onset and steps rounded to samples; refchan input (the reference channel was hard-coded as "
               "channel 6, still the default)")),
}
SOURCE_NOTES = {n: ERP_TOOLBOX.format(f", where it was named {c[0]}" if c[0] else "", c[1])
                for n, c in ERP_TOOLBOX_CHANGES.items()}
# the Cerebral Signal Phase Analysis toolbox (Esmaeil Seraj and Reza Sameni): included in OSET under its licence
# with the authors' permission (maintainer, 2026-12-22; decision 10). Legacy name and changes per function.
PHASE_TOOLBOX = ("Adapted from the Cerebral Signal Phase Analysis toolbox (Esmaeil Seraj and Reza Sameni, "
                 "2012-2017; user guide: E. Seraj, arXiv:1610.02249), where it was named {0}. Migrated into OSET "
                 "in 2026 with these changes: snake_case name ({0} remains as a deprecated MATLAB wrapper), Python "
                 "{1}; {2}. Details under Revision History.")
PHASE_TOOLBOX_CHANGES = {
    "phase_est_trad": ("Phase_Ex_Trad", "port", ("no elapsed-time printouts; the band filter is a lowpass FIR "
                       "filter (passband WS/2 Hz, stopband WS Hz) whose delay is compensated (it was a bandpass "
                       "filter from 0.2*WS to 0.8*WS Hz with an uncompensated delay); the bands are exactly 1, "
                       "..., max_f Hz (ndft is ignored) and the amplitude is that of the band (it was half of it)")),
    "phase_est_zppp": ("Phase_Ex_ZPPP", "port", ("no elapsed-time printouts; the perturbation size is an input "
                       "(pert_size) and the perturbations are conjugate-symmetric and zero-mean (they were "
                       "hard-coded and one-sided); the filters are designed and applied in zero-pole-gain form and "
                       "second-order sections, with the DC gain kept; the bands are exactly 1, ..., max_f Hz "
                       "(ndft is ignored) and the amplitude is that of the band (it was half of it)")),
    "phase_est_tfp": ("Phase_Ex_TFP", "port", ("calls bp_filter_complex_ma (formerly BPFilter5); averages over "
                      "the perturbations along dimension 1 (pertnum = 1 gave scalars); dither_std is relative to "
                      "the SD of the band-filtered signal (it was an absolute level)")),
    "phase_features": ("Phase_Features", "port", ("a 2 x N input gives the same outputs as two sequences; for one "
                       "sequence the first difference of the phase is padded with its last value (the 0 pad gave "
                       "a spurious phase shift event at the end)")),
    "phase_features_single_ch": ("Phase_Features_SingleCh", "port", ("calls phase_est_trad and phase_est_zppp; the "
                                 "first difference of the phase is padded with its last value (the 0 pad gave a "
                                 "spurious phase shift event at the end); optional event threshold Th")),
    "phase_features_multi_ch": ("Phase_Features_MultiCh", "port", ("calls phase_est_trad and phase_est_zppp; "
                                "optional event threshold Th")),
    "plv_raw_sig": ("PLV_RawSig", "implementation", ("calls phase_est_trad and phase_est_zppp; a single-channel "
                    "sig1 is an error with the optional inputs too (it returned PLV = 1)")),
    "eeg_gen_ar": ("Synth_EEG", "implementation", ("corrected input checks and error messages (positive fs, "
                   "duration and win); fs need not be an integer; power modes: the driving noise is scaled from "
                   "the Burg prediction-error variance and the filter state is carried across the windows (the "
                   "legacy unit-variance noise is the mode 'unit-variance', used by Synth_EEG)")),
}
SOURCE_NOTES |= {n: PHASE_TOOLBOX.format(*c) for n, c in PHASE_TOOLBOX_CHANGES.items()}
# the chmm-lsim-karimi-toolbox (Sajjad Karimi): the six functions used by the LSIM delineators are included in OSET
# under its licence with the author's permission (maintainer, 2026-12-22; they were CC BY-NC-SA 4.0). LSIM code is
# frozen: only the help changes. The rest of the toolbox stays in third_party/chmm-lsim-matlab-toolbox/ under its
# own licence.
LSIM_TOOLBOX = ("From the chmm-lsim-karimi-toolbox of Sajjad Karimi (a MATLAB toolbox for HMMs, CHMMs and LSIMs "
                "in multichannel data processing, modeling and classification; "
                "https://github.com/sajjadkarimi91/chmm-lsim-karimi-toolbox), file {0}; included in OSET with the "
                "author's permission (confirmed 2026-12-22), with an OSET help header and a Python port. The rest "
                "of the toolbox is kept in third_party/chmm-lsim-matlab-toolbox/. Details under Revision History.")
LSIM_TOOLBOX_FILES = {"gmm_pdf": "common function/gmm_pdf.m", "gmm_pdf_fast": "common function/gmm_pdf_fast.m",
                      "im_para_eqhmm": "common function/im_para_eqhmm.m", "em_lsim": "lsim hmm/em_lsim.m",
                      "viterbi_chmm": "chmm/viterbi_chmm.m", "chmm_cartesian_product": "chmm/chmm_cartesian_product.m"}
SOURCE_NOTES |= {n: LSIM_TOOLBOX.format(f) for n, f in LSIM_TOOLBOX_FILES.items()}
CANON = {
    "syntax": "Syntax", "usage": "Syntax", "calling syntax": "Syntax",
    "inputs": "Inputs", "input": "Inputs", "input arguments": "Inputs", "inputs (constructor)": "Inputs",
    "parameters": "Inputs",
    "outputs": "Outputs", "output": "Outputs", "output arguments": "Outputs", "returns": "Outputs",
    "description": "Description",
    "notes": "Notes", "note": "Notes",
    "example": "Example", "examples": "Example", "example usage": "Example",
    "references": "References", "reference": "References", "refs": "References", "read more": "References",
    "reference and usage": "References", "references and usages": "References",
    "references and usage": "References", "reference for the notion of ecg phase domain": "References",
    "revision history": "Revision History",
    "licence": "Licence", "license": "Licence", "source": "Source",
    "authors": "Authors", "author": "Authors",
    "method": "Method", "methods": "Methods", "algorithm": "Algorithm", "todo": "TODO",
    "modes of operation": "Modes of operation", "available options": "Available options",
    "steps": "Steps", "dependencies": "Dependencies", "related reading": "Related reading",
    # the MATLAB toolboxes a function needs (written by devtools/matlab_requirements.py)
    "requirements": "Requirements", "requires": "Requirements", "required toolboxes": "Requirements",
}
FIRST = ["Syntax", "Inputs", "Outputs", "Requirements"]
LAST = ["References", "Revision History"]
LICENCE_RE = re.compile(r"GNU General Public|free software|WITHOUT ANY WARRANTY|Free Software Foundation|"
                        r"Copyright \(C\)|Released under|redistribute it|MERCHANTABILITY|copyleft", re.IGNORECASE)
OSET_RE = re.compile(r"Open[- ]Source Electrophysiological Toolbox|github\.com/alphanumericslab/OSET|"
                     r"Open Source ECG Toolbox|www\.oset\.ir|oset\.ir\b", re.IGNORECASE)
AUTHOR_RE = re.compile(r"^[A-Z][A-Za-z.\-' ]+(\([^)]*\))?([,;]? (and )?[A-Z][A-Za-z.\-' ]+(\([^)]*\))?)*[,;]?\s*"
                       r"(Copyright\s+)?(\(?(19|20)\d\d([-/](19|20)?\d\d)?\)?[, ]*)+\.?$")
CHANGES_TAG = "[Changes Made:]"
OSET_PHRASE = re.compile(r"\s*(The\s+)?Open[- ]Source Electrophysiological Toolbox( \(OSET\))?|\s*https?://github\.com/"
                         r"alphanumericslab/OSET(\.git)?/?", re.IGNORECASE)


def strip_oset(line: str) -> str:
    """The line without the OSET reference (e.g. an author name written on the same line)."""
    return OSET_PHRASE.sub("", line).strip(" ,;.")


def heading(line: str):
    """(canonical name, inline text) if the line is a section heading."""
    m = re.match(r"^\s*([A-Za-z][A-Za-z ()]*?)\s*:\s*(.*)$", line)
    if not m:
        return None
    indent = len(line) - len(line.lstrip())
    if indent >= 4 or (m.group(1)[0].islower() and indent >= 2):
        return None  # an indented argument or sub-heading (e.g. "method:" or "Available options:" in Inputs)
    key = m.group(1).strip().lower()
    if key in CANON:
        return CANON[key], m.group(2).strip()
    return None


def dedent(lines: list[str]) -> list[str]:
    body = [l.rstrip() for l in lines]
    while body and not body[0].strip():
        body.pop(0)
    while body and not body[-1].strip():
        body.pop()
    ind = min((len(l) - len(l.lstrip()) for l in body if l.strip()), default=0)
    return [l[ind:] if l.strip() else "" for l in body]


def split_paragraphs(lines):
    paras, cur = [], []
    for l in lines:
        if l.strip():
            cur.append(l)
        elif cur:
            paras.append(cur)
            cur = []
    if cur:
        paras.append(cur)
    return paras


def clean_licence(lines, keep_licence, dropped):
    """Remove the paragraphs with licence statements (unless keep_licence) and the OSET reference lines."""
    out = []
    for para in split_paragraphs(lines) if lines else []:
        text = " ".join(para)
        if not keep_licence and LICENCE_RE.search(text):
            dropped.extend(para)
            continue
        kept = []
        for l in para:
            if OSET_RE.search(l):
                dropped.append(l)
                rest = strip_oset(l)
                if rest and not OSET_RE.search(rest):
                    kept.append(rest)
                continue
            kept.append(l)
        if kept:
            out.append(kept)
    res = []
    for p in out:
        if res:
            res.append("")
        res.extend(p)
    return res


def parse_matlab(text_lines: list[str], name: str):
    """Sections of a MATLAB help block (lines without the leading '%')."""
    changes, rest, i = [], [], 0
    while i < len(text_lines) and not text_lines[i].strip():
        i += 1
    if i < len(text_lines) and text_lines[i].strip().startswith(CHANGES_TAG):  # keep the review block
        while i < len(text_lines) and text_lines[i].strip():
            changes.append(text_lines[i])
            i += 1
    rest = text_lines[i:]
    sections = []  # (name, inline, body lines)
    pre, cur = [], None
    for l in rest:
        h = heading(l)
        if h:
            cur = [h[0], [h[1]] if h[1] else []]
            sections.append(cur)
        elif cur is None:
            pre.append(l)
        else:
            cur[1].append(l)
    return changes, pre, sections


def matlab_header(path: Path, authors_db: dict) -> tuple[list[str], list[str]] | None:
    raw = path.read_text(encoding="latin-1")
    lines = raw.splitlines()
    if not lines or not lines[0].lstrip().startswith(("function", "classdef")):
        return None
    # the definition (with continuation lines)
    d = 0
    while lines[d].rstrip().endswith("...") and d + 1 < len(lines):
        d += 1
    start = d + 1
    end = start
    while end < len(lines) and lines[end].lstrip().startswith("%"):
        end += 1
    if end == start:  # help written in the body, after blank lines (it becomes the header)
        j = start
        while j < len(lines) and not lines[j].strip():
            j += 1
        k = j
        while k < len(lines) and lines[k].lstrip().startswith("%") and not lines[k].lstrip().startswith("%%"):
            k += 1
        if k > j:
            end = k
            block = [l.lstrip()[1:] for l in lines[j:k]]
            while end < len(lines) and not lines[end].strip():
                end += 1
            lines = lines[:end] if False else lines
        else:
            block = []
    else:
        block = [l.lstrip()[1:] for l in lines[start:end]]
    # a "function ..." line in the help is the syntax
    # (only a real declaration, "function [out] = name(...)": prose may begin with the word)
    decl = re.compile(r"function\s+(\[?[\w,\s~]*\]?\s*=\s*)?\w+\s*(\(|$)")
    block = [("Syntax: " + l.strip()[len("function"):].strip()) if decl.match(l.strip()) else l
             for l in block]
    name = path.stem
    keep_lic = name in THIRD_PARTY
    dropped: list[str] = []
    changes, pre, sections = parse_matlab(block, name)

    # summary (H1) and description
    pre = dedent(pre)
    summary, desc = [], []
    for k, l in enumerate(pre):
        if not l.strip():
            desc = pre[k + 1:]
            break
        summary.append(l)
    else:
        desc = []
    if summary and not re.match(rf"^\s*{re.escape(name)}\s*[-:]", summary[0]):
        summary[0] = f"{name} - {summary[0].strip()}"
    if not summary:
        summary = [f"{name} - (no description)"]
    # call lines in the description (headers without a Syntax section) become the Syntax section
    if not any(sec == "Syntax" for sec, _ in sections):
        calls = [l for l in desc if re.match(rf"^\s*(\[[^\]]*\]\s*=\s*|\w+\s*=\s*)?{re.escape(name)}\s*\(", l)]
        if calls:
            desc = [l for l in desc if l not in calls]
            sections.insert(0, ["Syntax", calls])
    desc = clean_licence(dedent(desc), keep_lic, dropped)

    # footer lines (authors, OSET) inside the last section bodies
    authors: list[str] = []
    merged: dict[str, list[str]] = {}
    order: list[str] = []
    for sec, body in sections:
        body = dedent(body)
        if sec in ("Revision History", "References", "Example", "Notes") or sec == (sections[-1][0] if sections else ""):
            keep, tail = [], False
            for l in body:
                s = l.strip()
                if OSET_RE.search(s):
                    dropped.append(l)
                    tail = True
                    rest = strip_oset(s)
                    if rest and not OSET_RE.search(rest):
                        authors.append(rest)
                    continue
                if AUTHOR_RE.match(s) or (tail and re.search(r"@|\bEmail\b|\bWeb\b", s)):
                    authors.append(s)
                    tail = True
                    continue
                keep.append(l)
            body = keep
        if sec == "Authors":
            authors.extend(l.strip() for l in body if l.strip() and not OSET_RE.search(l))
            continue
        if sec == "Source" and name in SOURCE_NOTES:
            continue  # rewritten below from SOURCE_NOTES
        if sec == "Licence":
            if keep_lic:
                body = dedent(body)
            else:
                dropped.extend(body)
                continue
        body = clean_licence(dedent(body), keep_lic or sec == "Licence", dropped)
        if not body:
            continue
        if sec == "Description":
            desc = desc + ([""] if desc else []) + body
            continue
        if sec in merged:
            merged[sec] += [""] + body
        else:
            merged[sec] = body
            order.append(sec)
    # authors from the description tail (headers without sections)
    if not authors:
        keep = []
        for l in desc:
            (authors if AUTHOR_RE.match(l.strip()) else keep).append(l.strip() if AUTHOR_RE.match(l.strip()) else l)
        desc = keep
    if not authors and name in authors_db:
        authors = [authors_db[name]]
    authors = list(dict.fromkeys(a.rstrip(".") for a in authors))

    out = []
    if changes:
        out += ["%" + l if l.startswith(" ") else "% " + l for l in changes] + ["%"]
    out.append("% " + summary[0].strip())
    out += ["%   " + l.strip() for l in summary[1:]]
    if desc:
        out.append("%")
        out += ["%   " + l if l else "%" for l in dedent(desc)]
    if name in SOURCE_NOTES:  # provenance of a function adapted from another toolbox
        merged["Source"] = textwrap.wrap(SOURCE_NOTES[name], 72, subsequent_indent="   ", break_on_hyphens=False)
        order.append("Source")
    seq = [s for s in FIRST if s in merged] + [s for s in order if s not in FIRST + LAST] + [s for s in LAST if s in merged]
    for sec in seq:
        out.append("%")
        out.append(f"% {sec}:")
        out += ["%   " + l if l else "%" for l in merged[sec]]
    out += ["%", "% Authors:"] + ["%   " + a for a in authors] if authors else []
    out += ["%"] + ["% " + l for l in OSET]
    tail = lines[end:]
    if tail and tail[0].strip():
        tail = [""] + tail if not lines[start].lstrip().startswith("%") else tail
    new_lines = lines[:start] + out + tail
    return new_lines, dropped


def python_module(path: Path, authors_db: dict) -> tuple[str, list[str]] | None:
    src = path.read_text()
    tree = ast.parse(src)
    if not tree.body or not isinstance(tree.body[0], ast.Expr) or not isinstance(
            getattr(tree.body[0], "value", None), ast.Constant):
        return None
    node = tree.body[0]
    lines = src.splitlines()
    doc = ast.get_docstring(tree, clean=False) or ""
    name = path.stem
    keep_lic = name in THIRD_PARTY
    dropped: list[str] = []
    body = doc.strip("\n").splitlines()
    cur, in_lic, in_src = [], False, False
    for l in body:
        h = re.match(r"^(Licen[cs]e|License note)\s*:", l.strip())
        if h and not keep_lic:
            in_lic = True
            dropped.append(l)
            continue
        if in_lic:
            if l.strip() and (l.startswith(" ") or not re.match(r"^[A-Z][A-Za-z ]+:\s*$", l)):
                dropped.append(l)
                continue
            in_lic = False
        if name in SOURCE_NOTES and re.match(r"^Source\s*:", l):  # rewritten below from SOURCE_NOTES
            in_src = True
            continue
        if in_src:
            if not l.strip() or l.startswith(" "):
                continue
            in_src = False
        if OSET_RE.search(l):
            dropped.append(l)
            rest = strip_oset(l)
            if rest and not OSET_RE.search(rest):
                cur.append(("    " if l.startswith(" ") else "") + rest)
            continue
        cur.append(l)
    text = "\n".join(cur).rstrip()
    if name in SOURCE_NOTES:
        # the provenance of a module adapted from another toolbox, after its summary paragraph
        src = "Source:\n" + "\n".join(textwrap.wrap(SOURCE_NOTES[name], 96, initial_indent="    ",
                                                     subsequent_indent="    ", break_on_hyphens=False))
        parts = re.split(r"\n\s*\n", text.strip("\n"), maxsplit=1)
        text = parts[0] + "\n\n" + src + ("\n\n" + parts[1] if len(parts) > 1 else "")
    if not keep_lic:
        kept = []
        for para in re.split(r"\n\s*\n", text):
            if LICENCE_RE.search(para):
                dropped.extend(para.splitlines())
            else:
                kept.append(para)
        text = "\n\n".join(kept).rstrip()
    if not re.search(r"^(Authors?|Author\(s\))\s*:", text, re.MULTILINE) and name in authors_db:
        text += f"\n\nAuthors:\n    {authors_db[name]}"
    new_doc = '"""\n' + text.strip("\n") + "\n\n" + "\n".join(OSET) + '\n"""'
    new = "\n".join(lines[:node.lineno - 1] + new_doc.splitlines() + lines[node.end_lineno:]) + "\n"
    return new, dropped


def authors_from_inventory() -> dict:
    db = {}
    for r in csv.DictReader((NEW / "devtools" / "function_index.csv").open()):
        for col in ("new_matlab", "new_python"):
            stem = Path(r[col]).stem if r[col] else ""
            if stem and r["authors"]:
                years = r["author_years"].strip()
                db.setdefault(stem, r["authors"].replace(";", ",") + (f", {years}" if years else ""))
    return db


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--log", type=Path, help="CSV file that collects the removed lines (merged with earlier runs)")
    args = ap.parse_args()
    adb = authors_from_inventory()
    report, changed = [], []
    for p in sorted((NEW / "matlab" / "tools").rglob("*.m")):
        if "deprecated" in p.parts:
            continue
        res = matlab_header(p, adb)
        if res is None:
            continue
        new_lines, dropped = res
        new = "\n".join(new_lines) + "\n"
        if new != p.read_text(encoding="latin-1"):
            changed.append(p)
            if not args.check:
                p.write_bytes(new.encode("latin-1"))  # encode first (no truncation on error)
        report += [[str(p.relative_to(NEW)), d.strip()] for d in dropped if d.strip() and d.strip() not in OSET]
    for p in sorted((NEW / "python" / "src" / "oset").rglob("*.py")):
        if p.name == "__init__.py" or "_third_party" in p.parts:  # third-party code keeps its own header
            continue
        res = python_module(p, adb)
        if res is None:
            continue
        new, dropped = res
        if new != p.read_text():
            changed.append(p)
            if not args.check:
                p.write_text(new)
        report += [[str(p.relative_to(NEW)), d.strip()] for d in dropped if d.strip() and d.strip() not in OSET]
    if args.check:
        for p in changed:
            print(f"not unified: {p.relative_to(NEW)}")
        sys.exit(1 if changed else 0)
    if not report or args.log is None:  # an idempotent re-run keeps the log of the first run
        print(f"{len(changed)} files rewritten")
        return
    log = args.log  # merged with the log of earlier runs
    rows = [r for r in csv.reader(log.open())][1:] if log.exists() else []
    rows += [list(r) for r in report if list(r) not in rows]
    with log.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["file", "removed line (licence statements and repeated OSET references)"])
        w.writerows(rows)
    print(f"{len(changed)} files rewritten; {len(report)} removed lines -> {log}")


if __name__ == "__main__":
    main()
