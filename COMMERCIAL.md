# Commercial licensing

OSET is free software, distributed under the
[GNU Affero General Public License, version 3 or later](LICENSE) (AGPL-3.0-or-later). The
copyright holder also offers OSET under separate commercial licences, for uses that cannot meet
the terms of the AGPL. This page explains the difference and how to obtain a commercial licence.
The licence text is authoritative; this page summarizes it and is not legal advice.

## Use that needs no further permission

The AGPL permits any use of OSET, commercial use included, provided its terms are met. You may
run OSET, study it, change it, build on it and distribute it. The main conditions are:

- **Distribution.** When you distribute OSET or a work based on it (source code, a package, a
  program or a device that includes it), you give its recipients the complete corresponding
  source code under the AGPL-3.0-or-later, with the licence text and the copyright notices.
- **Use over a network.** When you modify OSET and let users interact with the modified version
  over a network (a web service, a cloud platform, a remote analysis tool), you offer those users
  the complete corresponding source code of that version under the AGPL-3.0-or-later.

Running OSET unmodified, or modifying it for your own use without distributing it or offering it
to others over a network, triggers neither condition.

## When a commercial licence is useful

A commercial licence replaces the AGPL's source-code obligations by terms agreed in writing.
It is useful, for example, for:

- embedding OSET, or a work derived from it, in a proprietary product or device;
- offering a closed-source service, hosted or on premises, built on a modified OSET;
- any organization that cannot, or does not wish to, release its source code under the AGPL.

If you are unsure whether your use meets the AGPL's terms, ask before you use it.

## How to obtain a commercial licence

Contact Reza Sameni at reza.sameni@gmail.com with a short description of your organization and
the intended use. Commercial licences are agreed case by case, in writing.

## Components under other licences

The tools of [third_party/](third_party/README.md) and the Tokarev fetal ECG dataset
([datasets/tokarev-fetal-ecg-dataset/](datasets/tokarev-fetal-ecg-dataset/README.md)) keep their
own terms ([NOTICE](NOTICE)). A commercial licence of OSET covers OSET's own code only; the terms
of those components continue to apply to them:

- **wavedet** (the ecg-kit port, GPL-2.0; `third_party/wavedet/`) is optional and not part of the
  OSET packages: it is a separate package that the user installs. OSET runs without it; the
  12-lead delineation and features then need the option `wavedet='exclude'`, with which their
  fusion runs on OSET's own methods only, so that an install without wavedet holds no GPL-2.0 code.
- **eeg_read_bdf** (the BioSemi BDF reader of G. Tcheslavski, under its author's terms;
  `third_party/eeg-read-bdf/`) is optional, a separate package that the user installs.
- **The JADE port** (`jade_r`, J.-F. Cardoso; a permissive licence, `third_party/jade/`) ships
  with the OSET package, under its own licence file.
- **WFDB-x** (LGPL-2.1-or-later, <https://wfdb-x.org>), which reads WFDB records, is an optional
  dependency installed separately; its licence permits its use by programs under other licences,
  on its terms.

## Contributions

So that OSET can be offered under the AGPL and under commercial licences, contributions are
accepted under the [Contributor License Agreement](CLA.md) ([CONTRIBUTING.md](CONTRIBUTING.md)).
