# Trimmed Filter

The `trimmed_filter` function is a C++ implementation of a filter that supports moving averaging, median filtering, trimmed mean filtering, a weighted sum of order statistics (`wmedian`), and local max/min filtering. It is designed to process one-dimensional signals, providing a robust way to remove noise or outliers from data. See [Gonzalo R. Arce (2004)](https://www.amazon.com/Nonlinear-Signal-Processing-Statistical-Approach/dp/0471676241)
 for details.

## Function description

The `trimmed_filter` function is implemented in C++ and can be compiled using the provided `build.sh` script or used as a MATLAB MEX function. It takes an input array representing the signal to be filtered and applies different nonlinear filtering modes based on the specified parameters.

### Supported filtering modes:

1. **Moving averaging (mean)**: Calculates the moving average of the signal using a specified sliding window length.

2. **Median filtering (median)**: Computes the median value within a specified sliding window.

3. **Trimmed mean filtering (trmean)**: Calculates the trimmed mean within a specified sliding window: the mean of the sorted window samples s[alpha], ..., s[wlen-alpha-1], excluding the `alpha` smallest and the `alpha` largest samples.

4. **Weighted sum of order statistics (wmedian)**: sum_k weights[k] s[k], k = alpha, ..., wlen-alpha-1, s the sorted window (an L-filter). With weights summing to one it is a weighted average of the sorted samples; it is not the conventional weighted median defined by sample repetition (the mode keeps its historical name `wmedian`).

5. **Local maximum and minimum (max, min)**, and their (0-based in C++, 1-based in MATLAB) indexes (`max_index`, `min_index`, MEX gateway and C++ API only).

### Argument validation

The C++ API (`trimmed_filter.h`), the command-line tool and the MEX gateway check the arguments before filtering, as the MATLAB and Python `trimmed_filter` of OSET do, and reject invalid ones with an error (the C++ API returns a status code, `trimmed_filter_error_message` gives its text, and the output is not touched):

- the window length is an integer with 1 <= wlen <= the input length;
- the mode is one of the listed ones;
- in `trmean` and `wmedian` modes, `alpha` is a non-negative integer (a count of samples) with 2*alpha < wlen (the other modes ignore it);
- in `wmedian` mode, the weights are required: a real vector of wlen values (weights[alpha .. wlen-alpha-1] are used, so at least wlen-alpha values; the C++ API takes their number `hlen`).

### NaN samples

A NaN sample sorts last (after every number), as in the MATLAB and NumPy `sort` used by the MATLAB and
Python `trimmed_filter`. For every window that holds a NaN, `max` is therefore NaN, `min` is the smallest
number, `median` is taken on the sorted window with the NaN at its upper end, and `trmean`/`wmedian` are
NaN unless `alpha` trims the NaN away. `mean` is NaN for every window that holds a NaN. The three
implementations give the same values and the same NaN positions.

### Syntax:

```bash
./trimmed_filter -mode [filtering_mode] -wlen [window_length] [-alpha alpha] -i input_file -o output_file [-weights weights_file]
```

### Arguments:

- `[filtering_mode]`: Specify the filtering mode. Use one of the following options: 'mean', 'median', 'trmean', 'wmedian', 'max', 'min'.

- `[window_length]`: The window length used for filtering (samples; an integer, 1 <= wlen <= input length).

- `[alpha]`: The number of sorted samples excluded at each end of the window (a non-negative integer with 2*alpha < wlen; default 0). Used by the 'trmean' and 'wmedian' modes.

- `input_file` (required): The text/CSV file containing the input signal: numbers only (no header), one value per line or values separated by spaces, tabs, commas or semicolons (any number per line). A token that is not a number stops the tool with an error naming the file, the line and the token (exit status 1, no output file).

- `output_file` (required): The file to store the filtered output, one value per line, each written with the fewest digits (15 to 17 significant) that read back as the same double, so the file holds exactly the values of the C++ API.

- `[weights_file]`: The file containing the weights of the sorted window samples (wlen values, same format as the input file), required in 'wmedian' mode.

The index modes `max_index` and `min_index` are not available from the command-line tool (use `trimmed_filter_max_min_indexes` or the MEX gateway).

## Compiling with g++

To compile the C++ code using `g++`, navigate to the root folder of the project and run the following command in the terminal:

```bash
g++ trimmed_filter_main.cpp trimmed_filter.cpp list.cpp -o trimmed_filter
```

After successful compilation, you can use the `trimmed_filter` function from the terminal as shown in the example section below.

## Using MATLAB's MEX interface

To use the `trimmed_filter` function as a MATLAB MEX function, you need to compile it with the MATLAB MEX command. Open MATLAB and navigate to the root folder of the project. Then, run the following command in the MATLAB Command Window:

```matlab
mex trimmed_filter_mex.cpp trimmed_filter.cpp list.cpp -output trimmed_filter
```

With MATLAB R2024b and a recent Xcode (tested with Xcode 27 and clang 21), the link step can fail with
`Undefined symbols for architecture arm64: "_mexCreateMexFunction"` (the C++ MEX API symbols that `mex` exports
for every C++ file, which this C-API gateway does not define). Leave them out of the link:

```matlab
mex trimmed_filter_mex.cpp trimmed_filter.cpp list.cpp -output trimmed_filter LINKEXPORTCPP=''
```

The MEX file (`trimmed_filter.mexmaca64` on Apple silicon macOS, `.mexmaci64` on Intel macOS, `.mexa64` on Linux,
`.mexw64` on Windows) has the name of the MATLAB function `trimmed_filter` of OSET (`matlab/tools/generic/filters/`):
whichever comes first on the MATLAB path is called. Both give the same values, the same output orientation (that of
the input) and reject the same invalid arguments. Build outputs are not
distributed with OSET: build the MEX file where you use it.

After successful compilation, you can call the `trimmed_filter` function directly from MATLAB as shown in the example section below. Note that the `mex` function requires an external C/C++ compiler on the local system. It requires setup, if it has not been set up before:

```matlab
mex -setup
```


### Example usage from the terminal

Suppose we have a CSV file named `input_signal.csv` containing the input signal that we want to filter. The file looks like this:

```csv
5.7
7.5
8
8
9
17
-1
22
32
1.5
2
9
-18
7
```

To filter the input signal using trimmed mean mode, window length 5, and alpha 2, we can run the following command:

```bash
./trimmed_filter -mode trmean -wlen 5 -alpha 2 -i input_signal.csv -o filtered_output.csv
```

The filtered output will be saved in a CSV file named `filtered_output.csv`.

### Example usage in MATLAB
This example filters a sample vector using the trimmed mean mode with window length 5 and alpha 2 (replace 'trimmed_filter' with the appropriate path and file name used to compile the code with `mex`):

```matlab
%% Example Usage in MATLAB

% Example data (same as in the README.md)
x = [5.7, 7.5, 8, 8, 9, 17, -1, 22, 32, 1.5, 2, 9, -18, 7];
wlen = 7;
alpha = 2;

% Call the trimmed_filter function in different modes
y_mean = trimmed_filter(x, 'mean', wlen);
y_median = trimmed_filter(x, 'median', wlen);
y_trmean = trimmed_filter(x, 'trmean', wlen, alpha);

window = hamming(wlen);
% remove the DC bias and normalize the window
window = window - window(1);
window = window/sum(window);
y_wmedian = trimmed_filter(x, 'wmedian', wlen, alpha, window); % weighted sum of order statistics
y = [y_mean; y_median; y_trmean; y_wmedian]'; % one column per mode (the outputs are rows, as x)

% Display and plot the filtered output
disp('Input Signal:');
disp(x);
disp('Input and filtered outputs:');
disp([x', y]);

figure
plot(x);
hold on
plot(y);
grid
legend('input', 'mean', 'median', 'trmean', 'wmedian');
```

Remember to include the required steps to compile the MEX function as mentioned in the previous sections of the README.md file before running this MATLAB script.

## Revision history:

- 2008: First release
- 2023: Commented and renamed from deprecated version TrimmedFilter
- 2026-12-24: The C++ API, the command-line tool and the MEX gateway validate the arguments before filtering
  (see [Argument validation](#argument-validation)); the MEX gateway had read missing `wmedian` weights through a null
  pointer, and the command-line tool through a dangling one. The MEX output has the orientation of the input.
  `trimmed_filter_test.cpp` compares valid `trmean`, `wmedian`, `median`, `max` and `min` examples with values computed
  by the Python `trimmed_filter` and checks the rejections; `cpp/run_tests.sh` runs it.
- 2026 (v5.1.0): NaN samples sort last, as in MATLAB and Python (formerly a NaN was never moved in the sorted
  list, and every window containing it returned a wrong order statistic, e.g. the minimum as the "median").
  The command-line tool writes every sample with the digits needed to read back the same double (formerly 6
  significant digits), reads comma-, semicolon-, space- or line-separated values, and stops with an error on a
  token that is not a number (formerly it silently filtered the values before that token only). The
  unknown-mode message says which modes belong to `trimmed_filter` and which to
  `trimmed_filter_max_min_indexes`.

## Further reading
Gonzalo R. Arce (2004). Nonlinear Signal Processing: A Statistical Approach. John Wiley & Sons Inc.


## Credit information:

Reza Sameni, 2008-2026 The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET