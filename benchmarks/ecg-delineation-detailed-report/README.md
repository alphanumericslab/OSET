# Delineation technical report

A manuscript-style report on the multilead 12-lead ECG delineator of OSET: its design, the development study that led to it, and its validation in the OSET benchmark [ECG fiducial points](../ecg-fiducial-points/README.md) (run `20261224T162447Z_93b9d5c`, protocol version 3).

The folder is self-contained apart from its links to the OSET benchmark pages, which are relative to `benchmarks/ecg-delineation-detailed-report/` (for example `../ecg-fiducial-points/README.md`). Its figures are in `figures/`.

| File | Content |
|---|---|
| `delineation_detailed_report.md` | the report (Markdown; the source) |
| `delineation_detailed_report.html` | the same report as one stand-alone HTML page, for reading offline (the [website page](https://sameni.org/OSET/benchmarks/ecg-delineation-detailed-report/delineation_detailed_report.html) is made from the Markdown file): inline styles, no scripts, figures linked from `figures/`; opens in any browser |
| `figures/oset_*.png` | figures copied from the OSET benchmark pages (credited in their captions) |
| `figures/dev_*.png` | figures of the development study |
| `figures/fig_dev_finalists.png`, `figures/fig_dev_finalists.py` | the development-study summary figure and the script that draws it from the tabulated numbers (matplotlib; `python fig_dev_finalists.py out.png`) |

**Data use.** Section V-A (development study) gives validation numbers from records seen during development, obtained with an earlier reference implementation of the same designs, which is not public. Section V-B quotes the OSET benchmark: LUDB and QTDB numbers are validation numbers on records seen during development, and PTB-XL fold 9 is a validation set not used for any training. No test-set number is quoted. Appendix B gives the source of every number.

**HTML.** After editing the Markdown, regenerate the HTML so that the two stay the same. Any Markdown converter that supports pipe tables gives an equivalent page, for example:

    pandoc delineation_detailed_report.md -s --metadata title="Delineation technical report" -o delineation_detailed_report.html
