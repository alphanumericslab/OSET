# Obsolete

Code archived for reference only: superseded by other tools and not to be migrated. Not on the MATLAB path
added by `setup_oset` and not shipped.

| Folder | Contents | Replaced by |
|---|---|---|
| [wfdb-readers-from-staging/](wfdb-readers-from-staging/) | `rddat_wfdb.m`, `rdmat_wfdb.m` (WFDB readers of the OSET staging branch, Sajjad Karimi, 2025) | the maintainer's separate WFDB toolbox |
| [wfdb-readers-oset/](wfdb-readers-oset/) | `wfdb_desc` and `read_samp` (MATLAB `.m` and Python `.py`): OSET's own WFDB header parser and signal reader (Qiao Li, Reza Sameni, 2025-2026), as they were when archived (2026-12-21) | WFDB-x (`wfdbx.read_header`, `wfdbx.read_record`; https://wfdb-x.org): MATLAB package `wfdbx`, Python package `wfdb-x` |
