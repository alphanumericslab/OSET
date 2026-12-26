# Third-party code

**Only the tools under `third_party/` may carry a licence other than OSET's. OSET developers may
have contributed to porting or maintaining them, but they are kept under their original licences.**
Everything else in the repository is under the OSET licence, the GNU Affero General Public License,
version 3 or later (AGPL-3.0-or-later, [../LICENSE](../LICENSE)), or a commercial licence of OSET
([../COMMERCIAL.md](../COMMERCIAL.md)); neither covers the tools of this folder, which keep their own terms.

## Tools used by OSET

Each is kept under its own licence, with its licence file, as a package of its own; OSET calls it
through an OSET function of the same name that holds none of its code. MATLAB: `setup_oset` adds
every `third_party/<tool>/matlab` (and `<tool>/<part>/matlab`) folder to the path; without it the
OSET function raises `OSET:missingDependency`. Python: see each row.

| Folder | Tool (authors) | Licence (verified 2026-12-22) | OSET entry point | Python |
|---|---|---|---|---|
| `wavedet/` | wavedet ECG delineator of ecg-kit (J. P. Martinez, R. Almeida, S. Olmos, A. P. Rocha, P. Laguna; ecg-kit packaging: M. Llamedo Soria, A. Demski), reimplemented in MATLAB and Python for OSET, inspired by the ecg-kit code and the authors' published papers, for OSET's comparisons, with the corrections they needed; not the reference implementation (R. Sameni, 2026; the original code: <https://github.com/marianux/ecg-kit>) | GPL-2.0 (ecg-kit's licence; `wavedet/LICENSE`) | `ecg_delineate_wavedet` (and the 12-lead delineation and features, whose default fusion runs it) | separate package `oset-wavedet` (import `oset_wavedet`), optional: `pip install ./third_party/wavedet/python` from the repository root |
| `jade/` | JADE (J.-F. Cardoso): the original files (`jade.m`, `jadeR.m`, ...) and, in `jade/oset-port/`, the OSET port of `jadeR` (R. Sameni, 2026) | BSD-like, stated in `jade.m` (version 1.6, 2013); `jadeR.m` "released in the public domain" (its version 1.3 notes); `jade/oset-port/LICENSE` | `jade_r` | shipped with the `oset` package under that licence, in `oset/_third_party/jade/` (with the same `LICENSE`): a required part of the install |
| `sobi/oset-port/` | SOBI, second-order blind identification (method of A. Belouchrani, K. Abed-Meraim, J.-F. Cardoso and E. Moulines, 1997): an independent MATLAB and Python implementation of the published method (implementation: R. Sameni, 2026; copyright R. Sameni and C. Jutten) | BSD-3-Clause (`sobi/oset-port/LICENSE`) | `sobi` | shipped with the `oset` package under that licence, in `oset/_third_party/sobi/` (with the same `LICENSE`): a required part of the install |
| `eeg-read-bdf/` | BioSemi BDF reader `eeg_read_bdf` (G. Tcheslavski; distributed with the ERP_Connectivity_EMG_Analysis toolbox), with OSET's fixes and a Python port (R. Sameni, 2026) | "Copyleft by Gleb Tcheslavski", the only licence statement of the original file (no licence text came with it): kept under the same terms (`eeg-read-bdf/LICENSE`) | `eeg_read_bdf` (and `emg_trials_from_bdf`) | separate package `oset-eeg-read-bdf` (import `oset_eeg_read_bdf`), optional: `pip install ./third_party/eeg-read-bdf/python` from the repository root |

## Other third-party code (not used by OSET, not in the toolbox or the package)

| Folder | Code (authors) | Licence (verified 2026-12-22) |
|---|---|---|
| `chmm-lsim-matlab-toolbox/` | chmm-lsim-matlab-toolbox (S. Karimi), <https://github.com/sajjadkarimi91/chmm-lsim-matlab-toolbox>. The six functions used by the LSIM delineators (`gmm_pdf`, `gmm_pdf_fast`, `viterbi_chmm`, `em_lsim`, `chmm_cartesian_product`, `im_para_eqhmm`) are part of OSET under the OSET licence with the author's permission (confirmed 2026-12-22); this folder keeps the original toolbox | CC BY-NC-SA 4.0 (`chmm-lsim-matlab-toolbox/LICENSE`) |
| `fast-ica/` | FastICA 2.1 for MATLAB (H. Gävert, J. Hurri, J. Särelä, A. Hyvärinen, 2001) | GPL: the files carry only the authors' copyright line; the FastICA page (<https://research.ics.aalto.fi/ica/fastica/>) describes the package as "a free (GPL) MATLAB program" (version not stated) |
| `sobi/` | SOBI, `sobi.m` (A. Belouchrani, A. Cichocki; adapted by A. Delorme and S. Makeig), the EEGLAB file `functions/sigprocfunc/sobi.m`; the OSET function `sobi` does not use it (it calls the implementation of `sobi/oset-port/`, see the table above) | BSD-2-Clause: the file carries no licence text; it is part of EEGLAB's `functions/` folder, whose licence is the BSD 2-Clause licence of the EEGLAB repository (<https://github.com/sccn/eeglab/blob/develop/LICENSE>) |
| `mutual-information-ica/` | MILCA and SNICA (H. Stögbauer, A. Kraskov, S. A. Astakhov, P. Grassberger), downloaded in 2006 from <https://www.ucl.ac.uk/ion/milca-0>, with the MILCA ECG data `milcaECG8ch.mat` | GPL: the files carry no licence text; the UCL download page is indexed as stating that the GNU General Public License is enclosed in the distributed archive (version not stated; the licence file was not kept in this copy). The page itself refused automated access (HTTP 403) on 2026-12-22, so this statement is second-hand and should be confirmed in a browser |

Removed (maintainer, 2026-12-22): `cliffordlab/rrprocess.m` (GPL-2 or later, P. McSharry and
G. Clifford), replaced by `ecg_gen_rr_tachogram`, a clean-room implementation of the RR model of
McSharry et al. (IEEE TBME 2003); `figuresize.m` (W. Robertson), whose only use (an
`under-development` script) was commented out.

## Compatibility with OSET's licence (2026-12-23)

OSET is under the AGPL-3.0-or-later (and commercial licences); each tool keeps its own terms:

- **Permissive** (compatible with the AGPL and with a commercial licence of OSET): JADE (BSD-like;
  `jadeR.m` in the public domain), SOBI (the EEGLAB file: BSD-2-Clause; the OSET implementation: BSD-3-Clause) and libFLAC (BSD-3-Clause), which [WFDB-x](https://wfdb-x.org)
  uses; WFDB-x itself is under the LGPL-2.1-or-later and installed separately.
- **GPL, not used by OSET**: FastICA and MILCA/SNICA are kept here, but no OSET function calls them
  and they are not shipped in the toolbox or the package.
- **wavedet** (`wavedet/`): GPL-2.0, the licence of ecg-kit
  (<https://github.com/marianux/ecg-kit>), from which it is ported. It stays a separate,
  optional package installed by the user, called through an OSET function that holds none of its
  code, so an install of OSET without it contains no GPL-2 code (the 12-lead delineation and
  features then run with `wavedet='exclude'`).
- **eeg_read_bdf** (`eeg-read-bdf/`): "Copyleft by Gleb Tcheslavski", with no licence text; it
  stays isolated, as a separate, optional package.

The OSET code is under the repository [LICENSE](../LICENSE); see also [../NOTICE](../NOTICE).

The original README of the legacy `external/` folder follows.

---

# External tools

**COPYRIGHT NOTICE**: This directory includes files, programs, and data that are sourced from the public domain or have been provided by their original developers specifically for ACADEMIC PURPOSES. **These files are excluded from the OSET open-source license and fall under their respective ownership and permissions**. Users are advised to contact the original owners of these codes on a case-by-case basis to obtain permission for reproducing or utilizing them. It is also important to appropriately acknowledge the original developers in any usage or publications that rely on the files in this directory.
