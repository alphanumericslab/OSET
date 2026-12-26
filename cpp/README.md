# C/C++ sources

C/C++ implementations of some OSET filters, kept as source code. They are **not part of** the
MATLAB toolbox or the Python package, and no compiled MEX/DLL files are distributed (the build
artifacts of the legacy tree were removed in 2026).

| Folder | Content | Pure MATLAB/Python counterpart |
|---|---|---|
| [`trimmed-mean-filter/`](trimmed-mean-filter/README.md) | sliding mean, median, trimmed-mean, weighted sum of order statistics (`'wmedian'`), max/min filters (`build.sh`, MEX gateway); arguments validated as in MATLAB and Python | `trimmed_filter` (identical results, NaN samples included (sorted last); `'wmedian'` to round-off, a few units in the last place, because the compiler may fuse its multiply-add; the same rejections) |
| [`fractional-resampler/`](fractional-resampler/README.md) | streaming fractional-rate resampler, Lagrange interpolation on 2, 3 or 4 samples (+ MEX gateway); output m at input time m × Fs(in)/Fs(out), every call returns its valid output count, streaming equals one-shot conversion, an output on the last input sample is always emitted | – |
| [`ring-buffer/`](ring-buffer/README.md) | thread-safe ring buffer delivering frames of block + overlap samples, with a hop of block × inRate / outRate samples (the block at equal rates); the constructor refuses a capacity that could stall | – |

The specification of each component is in its README and header.

Build the command-line tools with the scripts in each folder (e.g.
`trimmed-mean-filter/build.sh`) or MEX files from MATLAB with
`mex trimmed_filter_mex.cpp trimmed_filter.cpp list.cpp -output trimmed_filter`.

`bash cpp/run_tests.sh` (from the repository root) builds the three folders with `$CXX`
(default `c++`, C++17, `-Wall -Wextra`) and runs their tests (`ring-buffer/test_ring_buffer.cpp`,
`fractional-resampler/resampler_test.cpp`, `trimmed-mean-filter/trimmed_filter_test.cpp` and the
command-line tool). It is not part of an automated job: run it locally before changing these sources
(last run: Apple clang 21 on macOS arm64, 2026-12-26, v5.1.0). The MEX gateways need MATLAB and are not
built by the script.

The legacy IIR, notch and nonlinear filter sources (Windows build, `fstream.h`) do not
compile with current compilers; they are in OSET v4 (branch `v4-archived`).

The legacy Visual C++ median filter project (`Median.cpp`, MEX `Median`, used by some
under-development scripts) has a non-snake_case name and is in
OSET v4 (branch `v4-archived`); `trimmed_filter` (mode `median`) replaces it.
