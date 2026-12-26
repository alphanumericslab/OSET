# Maintenance tools

Scripts that keep the generated files of the repository in step with the code: the folder
READMEs, `CONTRIBUTORS.md`, the toolbox requirements of the MATLAB helps, the notebooks and the
sample-data inventory. Run them from the repository root (the folder that contains `matlab/`,
`python/` and `devtools/`) with a Python environment where `oset` is installed (see
[../CONTRIBUTING.md](../CONTRIBUTING.md)). Each `--check` option only reports whether the files are
up to date; `python/tests/test_codebase.py` runs these checks and the project rules (`rules.py`).

| Script | Purpose |
|---|---|
| `folder_readmes.py` | Generates the README of every `matlab/tools/<domain>/`, `python/src/oset/<domain>/` (and subpackage) and `matlab/tools/deprecated/` folder, and of `python/notebooks/` (`--check`) |
| `function_index.csv` | The functions and examples of the toolbox with their MATLAB and Python files, authors, the legacy MATLAB test scripts of each example and the MATLAB/Python match level; read by `folder_readmes.py`, `unify_headers.py` and `example_notebooks.py`. Add a row when you add a function |
| `codebase.py` | Scans the MATLAB functions and public Python functions and their helps, and indexes where each function is used (notebooks, examples, unit tests; `function_uses`, shared by `folder_readmes.py` and `function_gallery.py`) |
| `function_gallery.py` | Generates `docs/function-gallery.md` and `docs/function-gallery.csv`: where to see each function in action (Python notebooks, MATLAB examples, unit tests); with `--check` it also fails when a function is in no Python notebook or no MATLAB example and is not exempted (`--gaps` lists them) |
| `contributors.py` | Generates `CONTRIBUTORS.md`: the contributors (significant algorithmic contributions, an explicit list) with the parts found for them in the Authors lines of the code, and the acknowledgments; every other name in an Authors line must be acknowledged or explicitly unlisted (an alias map merges spellings of the same person; `--check`) |
| `matlab_requirements.py` | Writes the `Requirements:` help section of every MATLAB function that needs a MathWorks toolbox, and the toolbox table of `matlab/README.md`, from `matlab_toolboxes.csv` (`--check`) |
| `matlab_toolboxes.csv` | The MathWorks toolboxes each MATLAB function needs: required (default settings) or optional (the condition), and the toolbox functions it calls |
| `unify_headers.py` | Gives the help headers of the MATLAB functions and the Python module docstrings the OSET layout (`--check`) |
| `deprecated_headers.py` | Gives the deprecated MATLAB wrappers a uniform help (`--check`) |
| `sync_deprecations.py` | Installs a wrapper in `matlab/tools/deprecated/` for every renamed function of `deprecations.csv` |
| `set_help.py` | Replaces the help header of MATLAB functions with hand-written texts (`headers/*.txt`) |
| `sample_data_inventory.py` | Generates `datasets/sample-data/README.md` from the sample records (`--check`) |
| `example_notebooks.py` | Builds the example and demo notebooks of `python/notebooks/` from the narrated examples of `python/examples/`, the demo of a domain too large for GitHub's notebook viewer (ECG, generic) split by application (`DEMO_PARTS`: `demos_<domain>_<application>.ipynb`, every demo notebook under 16 MB), and the Demos table of `python/README.md` and `python/notebooks/README.md` (`--check`; a text-only change keeps the stored outputs, and a new demo part reuses the stored outputs of the same code) |
| `run_notebooks.py` | Runs the given notebooks in place and stores their outputs (`--all`: every notebook; without arguments nothing is run) |
| `notebook_text.py` | Applies edited text (from `notebook_text/`) to the tutorials (`python/notebooks/<domain>/tutorial_*.ipynb`) |
| `check_links.py` | Checks that every relative link of the Markdown files and of the notebooks, the links and `\file` paths of the user's manual, and the repository paths named in the helps lead to existing files (`--check`) |
| `impact.py` | Dependency graph of the code base: lists (and with `--run` runs) the unit tests, parity cases, paired examples and notebooks affected by a change (code, sample data, predesigned filters, stored references, `parity.json`, the tools of `third_party/`); `-f NAME [NAME ...]` for functions (separate words; a name that is no function, or a path that does not exist, is an error), `--why FILE` for the dependency chain |
| `rules.py` | The project rules, checked on the tree: every function is tested, exists in both languages (or is a listed language gap), is documented and is in its domain folder; the deprecated wrappers are complete; snake_case file names; only declared dependencies are imported (`--check NAME` for one rule; run by `python/tests/test_codebase.py`) |
| `test_exemptions.csv` | Functions exempted from a project rule (a test, a notebook, a MATLAB example, a counterpart in the other language, a file name), each with a reason; read by `rules.py` and `function_gallery.py` |

Typical update after changing functions:

```bash
python devtools/sync_deprecations.py      # after renaming a function (add the row to deprecations.csv first)
python devtools/folder_readmes.py
python devtools/contributors.py           # after changing Authors lines
python devtools/matlab_requirements.py    # after changing the toolbox calls of a MATLAB function
python devtools/example_notebooks.py      # after changing a Python example, then devtools/run_notebooks.py <the notebooks it wrote>
python devtools/function_gallery.py       # after adding a function, an example or a notebook
python devtools/check_links.py            # after moving or renaming a file: no broken link
python devtools/impact.py --run all       # only the tests affected by the change
pytest python/tests                    # full suite, from time to time
```
