# Fractional Resampler

The Resampler is a C++ class that converts a signal from one sampling rate to another, including non-integer (fractional) rate ratios, by Lagrange interpolation on 2 (linear), 3 (quadratic) or 4 (cubic) input samples. It processes a stream block by block and gives the same output as a one-shot conversion.

## Introduction

The Resampler class converts a signal block by block (streaming), so that long recordings or real-time
streams can be resampled with constant memory, where standard resampling (upsampling/downsampling with
anti-imaging/anti-aliasing filters) would need the whole signal. It is a local polynomial interpolator:
it does not low-pass filter, so a signal downsampled with it must already be band-limited to the new
Nyquist frequency.

## Specification

The input stream x[0], x[1], ... (all blocks concatenated) lies at times 0, 1, 2, ... in input sampling
periods. With `ConversionRate` = Fs(in)/Fs(out) = Ts(out)/Ts(in) > 0, output m is the value at the time
t_m = m * ConversionRate, for every order (output 0 is at the first input sample), obtained by Lagrange
interpolation on `Order` consecutive input samples (the polynomial of degree Order - 1 through them):

| Order | Interpolation | Samples used | k |
|---|---|---|---|
| 2 | linear | k, k + 1 | floor(t) |
| 3 | quadratic | k - 1, k, k + 1 | floor(t + 1/2), the nearest sample |
| 4 | cubic | k - 1, k, k + 1, k + 2 | floor(t) |

- **Edges.** Samples before the start of the stream take the value x[0]; samples after its end (only
  needed by `flush()`) take the value x[N-1], N being the total input length.
- **Valid outputs per call.** `resample()` writes, in order, every output whose samples have all
  arrived, and returns their number (an output can wait for the next block: up to two samples of
  delay for the cubic case). `flush()` ends the stream and writes the remaining outputs with
  t_m <= N - 1. `outputCount(InputLength)` and `flushCount()` give these numbers beforehand, to size
  the output buffer; nothing is written beyond them.
- **Time rule.** t_m is the double-precision product m × ConversionRate. A product that differs from
  an integer j by round-off only, |t_m − j| <= 4 × `DBL_EPSILON` × j, is taken as t_m = j: 273 × (1/91)
  evaluates to 3.0000000000000004 and 55 × (3/11) to 14.999999999999998, and both outputs are on an
  input sample. The same t_m is used for the interpolation nodes, for the interpolation and for the end
  of the stream.
- **Total.** A complete conversion (blocks + `flush()`) gives the outputs m = 0, ..., M, with M the
  largest index with t_m <= N - 1 (time rule above, so an output that falls on the last input sample is
  always emitted and equals x[N-1]), identical whatever the block lengths: streaming equals one-shot
  conversion. In exact arithmetic that is floor((N - 1) / ConversionRate) + 1 outputs. Do not size a
  buffer with this formula evaluated in floating point: 33 / 1.1 evaluates to 29.999999999999996, which
  gives 30 for the 31 outputs of N = 34 at a rate of 1.1. Use `totalCount(N)` for a whole stream, or
  `outputCount()` and `flushCount()` call by call (`numel(y)` in MATLAB).
- **Limits.** A call that would give more than `INT_MAX` (2^31 − 1) outputs, e.g. 3,000,000 samples at a
  rate of 0.001, throws `std::length_error` before anything is written and leaves the state unchanged:
  pass shorter blocks. The counts are computed in closed form, whatever the rate.
- **Exactness.** At an integer t_m the output is x[t_m] exactly: a `ConversionRate` of 1 returns the
  input unchanged. Constants are reproduced everywhere, and polynomials of degree < Order wherever the
  interpolation samples lie inside the input.
- **State between blocks.** The number of inputs received, the index of the next output, x[0] and the
  last three input samples. The rate and the order are fixed at construction; `reset()` starts a new
  stream.
- **int overload.** The same computation in double precision, rounded to the nearest integer (halves
  away from zero).
- **Errors.** Invalid arguments (a rate that is not positive and finite, an order other than 2, 3 or 4,
  a negative length, null pointers) throw `std::invalid_argument`; input after `flush()` throws
  `std::logic_error`.

## Files

1. `resampler.h`: the Resampler class declaration and its specification.
2. `resampler.cpp`: the implementation.
3. `resampler_test.cpp`: the tests (see [Tests](#tests)).
4. `resampler_mex.cpp`: the MATLAB mexFunction interface (one-shot conversion).
5. `test_fractional_resampler.m`: a MATLAB demonstration of the MEX file.

## Usage

```cpp
#include "resampler.h"

Resampler r(ConversionRate, Order);       // Fs(in)/Fs(out), Order 2, 3 or 4
std::vector<double> y(r.outputCount(n));  // the number of outputs this block will give
int written = r.resample(x, y.data(), n); // == y.size()
// ... further blocks ...
std::vector<double> tail(r.flushCount());
r.flush(tail.data());                     // the last outputs, at the end of the stream
```

```cpp
explicit Resampler(double ConversionRate, int Order = 2);
int resample(const double* x, double* y, int InputLength);  // returns the number of outputs written
int resample(const int* x, int* y, int InputLength);
int flush(double* y);
int flush(int* y);
int outputCount(int InputLength) const;
int flushCount() const;
int totalCount(int InputLength) const;  // outputs of a complete conversion of InputLength samples
void reset();
```

## Tests

`resampler_test.cpp` checks, for the orders 2, 3 and 4 and the rates 0.5, 1, 1.5, 2 (and 0.7, 2.37, 1/3
for other fractional phases), on constants, ramps, impulses (first, inner and last sample) and a sine:
the output count, the values against an independent Lagrange reference, streaming with several block
lengths (1, 2, 3, 5, 64 and a varying pattern) equal to one-shot conversion for the double and int
overloads, the int overload equal to the rounded double one, no slot written beyond the returned count,
exact identity conversion, polynomial reproduction, the sine accuracy, edge cases and invalid
arguments. `cpp/run_tests.sh` runs it:

```bash
c++ -std=c++17 -Wall resampler_test.cpp resampler.cpp -o resampler_test && ./resampler_test
```

## Compilation

To compile the sample test program (`resampler_test.cpp`) and the MATLAB mexFunction interface (`resampler_mex.cpp`) along with the Resampler class, use a C++ compiler such as g++ or clang++. Follow the steps below:

### Compiling the Sample Test Program (resampler_test.cpp):

1. Open a terminal or command prompt.
2. Navigate to the directory containing the Resampler files (`resampler.h`, `resampler.cpp`, and `resampler_test.cpp`).
3. Use the following command to compile the program:

   ```bash
   g++ -std=c++17 resampler_test.cpp resampler.cpp -o resampler_test
   ```

   or

   ```bash
   clang++ -std=c++17 resampler_test.cpp resampler.cpp -o resampler_test
   ```

4. After successful compilation, you will find an executable named `resampler_test` in the same directory.

### Compiling the MATLAB mexFunction Interface (resampler_mex.cpp):

1. Open MATLAB.
2. Navigate to the directory containing the Resampler files (`resampler.h`, `resampler.cpp`, and `resampler_mex.cpp`).
3. Use the following command to compile the `mexFunction` interface:

   ```matlab
   mex resampler_mex.cpp resampler.cpp
   ```

   This command will compile the C++ code into a MEX-file (`resampler_mex.mexa64` on Linux, `resampler_mex.mexmaca64` on Apple silicon macOS, `resampler_mex.mexmaci64` on Intel macOS, or `resampler_mex.mexw64` on Windows).

   With MATLAB R2024b and a recent Xcode (tested with Xcode 27 and clang 21), the link step can fail with
   `Undefined symbols for architecture arm64: "_mexCreateMexFunction"` (the C++ MEX API symbols that `mex` exports
   for every C++ file, which this C-API gateway does not define). Leave them out of the link:

   ```matlab
   mex resampler_mex.cpp resampler.cpp LINKEXPORTCPP=''
   ```

   The compiled library name can be changed to an arbitrary name using the `-output` option in `mex`, e.g.,

   ```matlab
   mex resampler_mex.cpp resampler.cpp -output fractional_resampler
   ```

   which will change the compiled library names to `fractional_resampler.mexa64` on Linux, `fractional_resampler.mexmaca64` on Apple silicon macOS, `fractional_resampler.mexmaci64` on Intel macOS, or `fractional_resampler.mexw64` on Windows.

   `test_fractional_resampler.m` (in this folder) resamples a random low-pass signal from 11025 Hz to 4000 Hz and
   back with the MEX file; it needs OSET on the MATLAB path (`lp_filter_zero_phase`). Build outputs are not
   distributed with OSET: build the MEX file where you use it.

## MATLAB Usage

`y = resampler_mex(x, conversionRate, order)` converts the whole vector `x` at once (a `resample` call and
a `flush`): `y` holds the outputs m with m × conversionRate <= numel(x) - 1 (see the time rule and the
total count in the [Specification](#specification): floor((numel(x) - 1) / conversionRate) + 1 samples in
exact arithmetic; use `numel(y)`, not the formula, which can be one short in floating point; none for an
empty `x`), all of them computed, with the orientation of `x` (a row for a scalar). `x` is a real double or int32 vector (an
int32 `x` gives an int32 `y`); `conversionRate` = Fs(in)/Fs(out) must be positive and finite and `order`
2, 3 or 4, otherwise the MEX file stops with an error (identifiers `resampler_mex:*`).

   ```matlab
   fs_in = 100; % Hz
   x = sin(2 * pi * 2 * (0 : 100) / fs_in); % 2 Hz sine wave, 1 s at 100 Hz
   conversionRate = 2.0; % Fs(in)/Fs(out): 50 Hz output
   y = resampler_mex(x, conversionRate, 4); % cubic interpolation; 51 samples

   t_in = (0 : numel(x) - 1) / fs_in; % s
   t_out = (0 : numel(y) - 1) * conversionRate / fs_in; % s, output m at input time m * conversionRate
   plot(t_in, x, 'b-', t_out, y, 'r--');
   xlabel('time (s)'); legend('input (100 Hz)', 'resampled (50 Hz)');
   ```

---

## Revision history:

- 2012: First release
- 2023: Commented and renamed from deprecated version resampler.cpp
- 2026-12-24: Specified and rewritten (see [Specification](#specification)). The former code left
  output slots unwritten (the MEX output had ceil(N / ConversionRate) samples whatever the valid count,
  the unwritten ones returned as zeros), kept the phase in the previous block's coordinates (a second
  block on the same object wrote nothing), placed the time origin differently for each order and filled
  missing samples with zeros in the int overload; its test checked one case.
- 2026 (v5.1.0): Time rule: an output time within round-off of an integer is that integer, so an output
  on the last input sample is no longer dropped (4 samples at a rate of 1/91 gave 273 outputs instead of
  274; 188 samples at 1.1 gave 170 instead of 171) and equals that sample. `totalCount()` added. The
  counts are computed in closed form (a rate of 1e-12 no longer loops for ever) and more than `INT_MAX`
  outputs in one call throw `std::length_error` (formerly the returned count wrapped while the true
  number of samples was written). The documentation no longer gives the floating-point formula as the
  output count.

## Credit information:

Reza Sameni, 2012-2026 The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET

---