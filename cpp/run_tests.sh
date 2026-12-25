#!/usr/bin/env bash
# Builds the three C++ folders and runs their tests.
# Usage, from the repository root: bash cpp/run_tests.sh
# The compiler is $CXX (default c++); build products go to a temporary folder.
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CXX="${CXX:-c++}"
FLAGS="-std=c++17 -O2 -Wall -Wextra"
BUILD="$(mktemp -d)"
trap 'rm -rf "$BUILD"' EXIT

echo "== ring-buffer"
$CXX $FLAGS -o "$BUILD/test_ring_buffer" "$HERE/ring-buffer/test_ring_buffer.cpp" "$HERE/ring-buffer/ring_buffer.cpp"
"$BUILD/test_ring_buffer"

echo "== fractional-resampler"
$CXX $FLAGS -o "$BUILD/resampler_test" "$HERE/fractional-resampler/resampler_test.cpp" "$HERE/fractional-resampler/resampler.cpp"
"$BUILD/resampler_test"

echo "== trimmed-mean-filter"
# The C++ API against values of the Python trimmed_filter, and its argument validation
$CXX $FLAGS -o "$BUILD/trimmed_filter_test" "$HERE/trimmed-mean-filter/trimmed_filter_test.cpp" \
    "$HERE/trimmed-mean-filter/trimmed_filter.cpp" "$HERE/trimmed-mean-filter/list.cpp"
"$BUILD/trimmed_filter_test"
# The command-line tool
$CXX $FLAGS -o "$BUILD/trimmed_filter" "$HERE/trimmed-mean-filter/trimmed_filter_main.cpp" \
    "$HERE/trimmed-mean-filter/trimmed_filter.cpp" "$HERE/trimmed-mean-filter/list.cpp"
# The README example: trimmed mean, window 5 samples, alpha 2. The expected output is
# the one of the MATLAB/Python trimmed_filter(x, 'trmean', 5, 2).
printf '%s\n' 5.7 7.5 8 8 9 17 -1 22 32 1.5 2 9 -18 7 > "$BUILD/input.csv"
printf '%s\n' 5.7 7.5 8 8 8 9 17 17 2 9 2 2 7 7 > "$BUILD/expected.csv"
"$BUILD/trimmed_filter" -mode trmean -wlen 5 -alpha 2 -i "$BUILD/input.csv" -o "$BUILD/output.csv"
if ! diff -q <(tr -d '\r' < "$BUILD/output.csv" | sed '/^$/d') "$BUILD/expected.csv" > /dev/null; then
    echo "FAIL: trimmed_filter output differs from the expected one:"
    diff <(tr -d '\r' < "$BUILD/output.csv" | sed '/^$/d') "$BUILD/expected.csv" || true
    exit 1
fi
# The weighted sum of order statistics ('wmedian') from a weights file (expected: Python
# trimmed_filter(x, 'wmedian', 4, 1, [1, 2, 3, 4]))
printf '%s\n' 1 2 3 4 > "$BUILD/weights.csv"
printf '%s\n' 28.5 33.9 39 40 43 43 69 100 69 70 31 9 25 35 > "$BUILD/expected_w.csv"
"$BUILD/trimmed_filter" -mode wmedian -wlen 4 -alpha 1 -weights "$BUILD/weights.csv" -i "$BUILD/input.csv" -o "$BUILD/output_w.csv"
if ! diff -q <(tr -d '\r' < "$BUILD/output_w.csv" | sed '/^$/d') "$BUILD/expected_w.csv" > /dev/null; then
    echo "FAIL: trimmed_filter wmedian output differs from the expected one:"
    diff <(tr -d '\r' < "$BUILD/output_w.csv" | sed '/^$/d') "$BUILD/expected_w.csv" || true
    exit 1
fi
# Invalid arguments are rejected (exit status 1)
for bad in "-mode wmedian -wlen 4" "-mode trmean -wlen 5 -alpha 1.5" "-mode trmean -wlen 5 -alpha -1" \
           "-mode trmean -wlen 5 -alpha 3" "-mode median -wlen 0" "-mode wmean -wlen 3"; do
    # shellcheck disable=SC2086
    if "$BUILD/trimmed_filter" $bad -i "$BUILD/input.csv" -o "$BUILD/rejected.csv" 2> /dev/null > /dev/null; then
        echo "FAIL: trimmed_filter accepted $bad"
        exit 1
    fi
done
echo "PASS"

echo "All C++ tests passed."
