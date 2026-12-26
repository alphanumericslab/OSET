"""Third-party code shipped with OSET under its own license (private).

Each subpackage holds a port of a third-party tool, with the LICENSE file of the original, and is kept
under that license (not the OSET license). OSET calls it through its public functions:

    jade/: J.-F. Cardoso's jadeR (BSD-like license of the JADE package; jadeR in the public domain),
        called by oset.bss.ica.jade_r
    sobi/: an independent implementation of SOBI (A. Belouchrani, K. Abed-Meraim, J.-F. Cardoso, E. Moulines;
        BSD 3-Clause license), called by oset.bss.periodic.sobi

The original files are in third_party/ of the repository (third_party/README.md).
"""
