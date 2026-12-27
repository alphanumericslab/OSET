# OSET user's manual

The user's manual of OSET (the Open-Source Electrophysiological Toolbox), version 5.1.1, in
LaTeX: the concepts shared by the MATLAB and Python implementations (installation, conventions,
sample data, testing and parity), one chapter per toolbox (ECG, EEG, EMG/PPG/blood pressure/EDA/respiration/acoustic signals,
blind source separation, signal quality indexes, generic signal processing, input/output,
plotting) with the main functions and paired MATLAB and Python examples, and a reference part
(the index of every function, the licenses and the third-party tools, the benchmarks, the
migration from version 4, the contributors and how to cite OSET).

* **PDF:** [oset-user-manual.pdf](oset-user-manual.pdf), next to `oset-user-manual.tex` in this
  folder, built from these sources by the maintainer for each release.
* **Sources:** `oset-user-manual.tex` (the main file), `preamble.tex` (the design: fonts,
  colors, headings, listings, boxes and the macros of the manual), `chapters/*.tex` and
  `oset-user-manual.bib` (the bibliography: the references of the help texts of the functions
  the manual covers, with their DOIs, and the references of the benchmark reports).

## Building the PDF

The manual is built with pdfLaTeX and biber (biblatex), from the files of this folder only. It
uses only packages of TeX Live (fonts XCharter, Source Sans and Inconsolata `zi4`), needs no
shell escape, and its listings use `listings` (not `minted`).

**On Overleaf:** upload this folder (`oset-user-manual.tex`, `preamble.tex`,
`oset-user-manual.bib`, `latexmkrc` and `chapters/`; the Python scripts are not needed) as a new
project; in the project's menu, set the compiler to **pdfLaTeX**, the main document to
**oset-user-manual.tex** and, if Overleaf offers the choice, the bibliography tool to **biber**.
Overleaf runs latexmk, which reads `latexmkrc` (pdfLaTeX, then biber). Download the PDF and save
it here as `oset-user-manual.pdf`.

**Locally,** with TeX Live (or MiKTeX) and biber:

```sh
cd docs/user-manual
latexmk oset-user-manual.tex          # uses ./latexmkrc: pdfLaTeX, then biber
```

or, by hand: `pdflatex oset-user-manual`, `biber oset-user-manual`, then `pdflatex
oset-user-manual` twice (for the bibliography, the table of contents and the cross-references).
The build products (`.aux`, `.bbl`, `.log`, ...) are ignored by git; the PDF is committed.

## Keeping the manual in step with the code

The manual describes the code, and every change of a function it covers (name, signature,
argument order, defaults, units, options, behavior or references) is reflected here in the same
change. `check_manual.py` compares the manual with the code; it needs Python 3.9 or later and no
package (it reads the code without importing it):

```sh
python docs/user-manual/check_manual.py                         # from the repository root
python docs/user-manual/check_manual.py /path/to/OSET           # or give the root of the repository
python docs/user-manual/check_manual.py --print-signature hrf   # the signatures a listing must give
```

It checks that the main file inputs every chapter, that the sources are ASCII with no absolute
paths, that every `\begin` has its `\end` and the braces balance, that every `\cref`/`\ref`
target is defined, that every `\includegraphics` file exists, that every `\apientry` names an
OSET function and its signature listings are exactly the MATLAB function line and the Python
`def` of the code, that every OSET function called in a MATLAB or Python listing exists, that
every `\cite` key is in the .bib and every .bib entry is cited, and it lists the DOIs of the .bib
that appear in no help text of the code (`--strict-dois` makes them errors). It prints each
problem and exits with a nonzero status if there is one.

The generated tables (the function index, the renamed functions) are rewritten from the code and
`deprecations.csv` with `python docs/user-manual/generate_tables.py`, not edited by hand.

## Writing conventions

So that the chapters read as one manual, and so that `check_manual.py` can read them:

* **Wording.** Plain, technical, impersonal English; "OSET" for the project. The source is ASCII:
  special characters are written as LaTeX commands (`\'e`, `\textmu V`).
* **Units.** Every physical quantity is given with its unit (Hz, s, ms, mV, \textmu V, ...), as
  the help of the function states it.
* **Markup.** `\code{...}` for identifiers and values (escape `_ # % & { }` as `\_ \# \% \& \{ \}`),
  `\file{...}` for files and folders (paths relative to the root of the repository), `\cmd{...}`
  for command lines. Boxes: `note`, `tip`, and `phibox` for patient data. No patient data appear
  in the manual: sample records are named as in `datasets/sample-data` (`ecg_0006`).
* **Function entries.** Each main function of a toolbox chapter is one entry:

  ```latex
  \apientry{hrf}{Heart rate fragmentation indexes}
  \langlabel{MATLAB}
  \begin{lstlisting}[language=Matlab,style=signature]
  [pip, ials, pss, pas, info] = hrf(beat_times, is_sinus, nn_min, nn_max, time_step)
  \end{lstlisting}
  \langlabel{Python}
  \begin{lstlisting}[language=Python,style=signature]
  hrf(beat_times, is_sinus=None, nn_min=None, nn_max=None, time_step=None)
  \end{lstlisting}
  What the function does, in a few sentences.
  \begin{params}
  \item[beat\_times] Beat (R-peak) times (s), ...
  \end{params}
  \returns{...}
  \references{\cite{costa2017heart,costa2024software}}
  ```

  The signature listings are copied from `check_manual.py --print-signature NAME`; the
  references are those of the function's help.
* **Examples** are paired listings, `\langlabel{MATLAB}` with `[language=Matlab,style=example]`
  and `\langlabel{Python}` with `[language=Python,style=example]`, taken from the shipped paired
  examples (`matlab/examples/`, `python/examples/`) and notebooks, whose file they name. They run
  as given (in MATLAB after `setup_oset`; in Python with `python/examples` on the path, for
  `load_sample`) on the sample records of `datasets/sample-data`; a listing that continues an
  earlier one says so.
* **Chapters** begin with `\chapter{...}` and a `\label{chap:...}`. Labels: `part:`, `chap:`,
  `sec:`, `tab:`.
