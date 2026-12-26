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
# The output keeps the full precision of the samples: a window of 1 is the identity, so the
# output read back as doubles must equal the input (formerly written with 6 significant digits)
printf '%s\n' 12345.678 12345.679 0.000123456789 1234567.25 -0.1 1e-300 > "$BUILD/precise.csv"
"$BUILD/trimmed_filter" -mode max -wlen 1 -i "$BUILD/precise.csv" -o "$BUILD/precise_out.csv" > /dev/null
if ! diff -q <(awk '{printf "%.17g\n", $1}' "$BUILD/precise_out.csv") <(awk '{printf "%.17g\n", $1}' "$BUILD/precise.csv") > /dev/null \
   || ! diff -q "$BUILD/precise_out.csv" "$BUILD/precise.csv" > /dev/null; then
    echo "FAIL: trimmed_filter does not write the samples back exactly (shortest round-trip form):"
    diff "$BUILD/precise_out.csv" "$BUILD/precise.csv" || true
    exit 1
fi
# Comma-, semicolon- and space-separated values on one or several lines (with CRLF) are all read
printf '1,2,3;4 5\r\n6,\t7\r\n' > "$BUILD/commas.csv"
printf '%s\n' 1 2 3 4 5 6 7 > "$BUILD/expected_c.csv"
"$BUILD/trimmed_filter" -mode mean -wlen 1 -i "$BUILD/commas.csv" -o "$BUILD/commas_out.csv" > /dev/null
if ! diff -q "$BUILD/commas_out.csv" "$BUILD/expected_c.csv" > /dev/null; then
    echo "FAIL: trimmed_filter did not read the 7 comma/semicolon/space-separated values:"
    cat "$BUILD/commas_out.csv"
    exit 1
fi
printf '0.25,0.5,0.25\n' > "$BUILD/weights_c.csv"
"$BUILD/trimmed_filter" -mode wmedian -wlen 3 -weights "$BUILD/weights_c.csv" -i "$BUILD/commas.csv" -o "$BUILD/commas_w.csv" > /dev/null
if [ "$(wc -l < "$BUILD/commas_w.csv" | tr -d ' ')" != 7 ]; then
    echo "FAIL: trimmed_filter did not read the comma-separated weights"
    exit 1
fi
# Text that is not a number (a header, a stray token in the middle) is an error naming the file
# line: exit status 1 and no output file (formerly the signal was silently truncated there)
printf '%s\n' 1 2 oops 4 5 > "$BUILD/stray.csv"
printf '%s\n' signal 1 2 3 > "$BUILD/header.csv"
printf '%s\n' 1 2x 3 > "$BUILD/suffix.csv"
for badfile in stray header suffix; do
    rm -f "$BUILD/bad_out.csv"
    if "$BUILD/trimmed_filter" -mode mean -wlen 1 -i "$BUILD/$badfile.csv" -o "$BUILD/bad_out.csv" 2> "$BUILD/bad_err.txt" > /dev/null; then
        echo "FAIL: trimmed_filter accepted the non-numeric input file $badfile.csv"
        exit 1
    fi
    if [ -e "$BUILD/bad_out.csv" ] || ! grep -q "is not a number" "$BUILD/bad_err.txt"; then
        echo "FAIL: $badfile.csv: an output file was written or the message does not name the token"
        exit 1
    fi
done
"$BUILD/trimmed_filter" -mode mean -wlen 1 -i "$BUILD/stray.csv" -o "$BUILD/bad_out.csv" 2> "$BUILD/bad_err.txt" > /dev/null || true
if ! grep -q "line 3: 'oops'" "$BUILD/bad_err.txt"; then
    echo "FAIL: the unreadable-token message does not give line 3 and the token"
    exit 1
fi
rm -f "$BUILD/bad_out.csv"
if "$BUILD/trimmed_filter" -mode wmedian -wlen 3 -weights "$BUILD/stray.csv" -i "$BUILD/input.csv" -o "$BUILD/bad_out.csv" 2> /dev/null > /dev/null \
   || [ -e "$BUILD/bad_out.csv" ]; then
    echo "FAIL: trimmed_filter accepted a non-numeric weights file"
    exit 1
fi
# An index mode is refused with a message that says where it is available
if "$BUILD/trimmed_filter" -mode max_index -wlen 1 -i "$BUILD/input.csv" -o "$BUILD/bad_out.csv" 2> "$BUILD/bad_err.txt" > /dev/null \
   || ! grep -q "trimmed_filter_max_min_indexes" "$BUILD/bad_err.txt"; then
    echo "FAIL: -mode max_index: not refused, or the message does not name trimmed_filter_max_min_indexes"
    exit 1
fi
echo "PASS"

echo "All C++ tests passed."
