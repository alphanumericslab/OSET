# JADE: the OSET port of jadeR (jade_r)

The real-valued JADE of J.-F. Cardoso (`../jadeR.m`, version 1.8, 2005), included in OSET as
`jade_r` with an OSET help header (and an error, instead of a message, when more sources than
sensors are asked); Python port. Port and help: R. Sameni, 2026.

**Licence:** the BSD-like licence of the JADE package (stated in `../jade.m`); `jadeR.m` itself was
"released in the public domain" ([LICENSE](LICENSE)). The port is kept under that licence, apart from
OSET's. OSET developers ported and maintain it, but it is kept under its original licence.

| Language | Port | OSET entry point |
|---|---|---|
| MATLAB | `matlab/+oset_jade/jade_r.m` (package `oset_jade`; `setup_oset` adds `matlab/` to the path) | `matlab/tools/bss/ica/jade_r.m` (error `OSET:missingDependency` without the package) |
| Python | `python/src/oset/_third_party/jade/jade_r.py` of the `oset` package, with a copy of [LICENSE](LICENSE): JADE is permissive, so the port ships with the package (no extra) | `oset.bss.ica.jade_r` |

The original JADE files (`jade.m`, `jadeR.m`, `joint_diag*.m`, demos) are in the parent folder; they
are not on the MATLAB path (`jadeR` is a deprecated OSET wrapper of `jade_r`).
