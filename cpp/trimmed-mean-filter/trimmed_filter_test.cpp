// trimmed_filter_test.cpp: tests of the trimmed_filter C++ API (valid examples against the
// Python trimmed_filter; argument validation)

/*
% Revision History:
%   2026-12-24: First release. The expected values were computed with the OSET Python function
%       oset.generic.filters.trimmed_filter.trimmed_filter (python/src/oset/generic/filters/
%       trimmed_filter.py, the version that rejects negative, fractional and NaN alpha) on the
%       input x below, printed with repr (17 significant digits) and pasted here.
%   2026 (v5.1.0): Cases with a NaN sample (NaN sorts last, as in MATLAB and Python; expected
%       values from the same Python function on the input xn below), and the unknown-mode message.
%
% Reza Sameni, 2026 The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

*/

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include "trimmed_filter.h"

static int failures = 0;

static void check(bool ok, const std::string& what)
{
    if (!ok)
    {
        std::cerr << "FAIL: " << what << std::endl;
        failures++;
    }
}

struct Case
{
    const char* mode;
    int wlen;
    int alpha;
    std::vector<double> weights;
    std::vector<double> expected;  // Python trimmed_filter(x, mode, wlen, alpha, weights)
};

int main()
{
    const std::vector<double> x = {5.7, 7.5, 8, 8, 9, 17, -1, 22, 32, 1.5, 2, 9, -18, 7};
    const int n = static_cast<int>(x.size());

    const std::vector<Case> cases = {
        {"trmean", 5, 2, {},
         {5.7, 7.5, 8.0, 8.0, 8.0, 9.0, 17.0, 17.0, 2.0, 9.0, 2.0, 2.0, 7.0, 7.0}},
        {"trmean", 7, 2, {},
         {6.3, 7.066666666666666, 7.833333333333333, 7.833333333333333, 8.333333333333334,
          11.333333333333334, 11.333333333333334, 9.333333333333334, 9.333333333333334,
          4.166666666666667, 6.0, 5.333333333333333, 5.333333333333333, 7.0}},
        {"trmean", 6, 1, {},
         {6.15, 6.725, 7.3, 8.125, 8.125, 10.5, 14.0, 12.375, 10.625, 8.625, 8.625, 4.875, 4.375, 5.75}},
        {"trmean", 4, 0, {},
         {6.15, 6.725, 7.3, 8.125, 10.5, 8.25, 11.75, 17.5, 13.625, 14.375, 11.125, -1.375, 0.0, 1.25}},
        {"wmedian", 5, 0, {0.1, 0.2, 0.4, 0.2, 0.1},
         {6.29, 7.11, 7.770000000000001, 9.05, 8.2, 10.7, 16.1, 14.600000000000001, 8.600000000000001,
          11.75, 4.300000000000001, 1.6, 3.7000000000000006, 4.700000000000001}},
        {"wmedian", 7, 2, {0.5, -1, 0.25, 0.5, 0.25, -1, 0.5},
         {6.15, 7.175, 7.875, 7.875, 8.25, 10.75, 10.75, 9.25, 9.25, 3.625, 6.25, 5.75, 5.75, 7.0}},
        {"wmedian", 4, 1, {1, 2, 3, 4},
         {28.5, 33.9, 39.0, 40.0, 43.0, 43.0, 69.0, 100.0, 69.0, 70.0, 31.0, 9.0, 25.0, 35.0}},
        // wlen - alpha = 4 weights, the fewest accepted (weights[alpha .. wlen-alpha-1] = 0.75, 0.25)
        {"wmedian", 6, 2, {9, 9, 0.75, 0.25},
         {5.7, 6.15, 7.625, 8.0, 8.0, 8.25, 11.0, 11.0, 5.75, 3.75, 3.75, 3.25, 3.25, 7.0}},
        {"median", 4, 0, {},
         {5.7, 6.6, 7.75, 8.0, 8.5, 8.5, 13.0, 19.5, 11.75, 12.0, 5.5, 1.75, 4.5, 7.0}},
        {"max", 3, 0, {},
         {7.5, 8.0, 8.0, 9.0, 17.0, 17.0, 22.0, 32.0, 32.0, 32.0, 9.0, 9.0, 9.0, 7.0}},
        {"min", 3, 0, {},
         {5.7, 5.7, 7.5, 8.0, 8.0, -1.0, -1.0, -1.0, 1.5, 1.5, 1.5, -18.0, -18.0, -18.0}},
    };

    for (const Case& c : cases)
    {
        const std::string name = std::string(c.mode) + ", wlen " + std::to_string(c.wlen) +
                                 ", alpha " + std::to_string(c.alpha);
        std::vector<double> y(x.size(), NAN);
        int status = trimmed_filter(x.data(), y.data(), n, c.mode, c.wlen, c.alpha,
                                    c.weights.empty() ? nullptr : c.weights.data(),
                                    static_cast<int>(c.weights.size()));
        check(status == TRIMMED_FILTER_OK, name + ": status");
        for (size_t i = 0; i < y.size(); i++)
            check(std::fabs(y[i] - c.expected[i]) <= 1e-12,
                  name + ": sample " + std::to_string(i) + " differs from the Python value");
    }

    // A NaN sample sorts last (the MATLAB/NumPy order): the same values, and NaN at the same
    // samples, as the Python trimmed_filter(xn, mode, wlen, alpha, weights)
    const std::vector<double> xn = {-2.4, 1.3, 5.8, -6.1, 2.9, NAN, 4.5, -0.4, -6.5, 6, -3.5, 2.4};
    const std::vector<Case> nan_cases = {
        {"median", 7, 0, {},
         {-2.4, -2.4, 1.3, 2.9, 2.9, 2.9, 2.9, 2.9, 2.4, 2.4, 2.4, 2.4}},
        {"median", 4, 0, {},
         {-2.4, -0.5499999999999999, -0.5499999999999999, 2.1, 4.35, 3.7, 3.7, 2.05, 2.05, -1.95, -0.55, 2.4}},
        {"trmean", 7, 1, {},
         {-1.6599999999999997, -0.5999999999999999, 1.0399999999999998, 2.42, 2.8200000000000003,
          1.3399999999999999, 1.3800000000000001, 1.9, 1.8, 1.08, 0.6599999999999999, 1.22}},
        {"max", 7, 0, {},
         {5.8, 5.8, NAN, NAN, NAN, NAN, NAN, NAN, NAN, 6.0, 6.0, 6.0}},
        {"max", 3, 0, {},
         {1.3, 5.8, 5.8, 5.8, NAN, NAN, NAN, 4.5, 6.0, 6.0, 6.0, 2.4}},
        {"min", 7, 0, {},
         {-6.1, -6.1, -6.1, -6.1, -6.1, -6.5, -6.5, -6.5, -6.5, -6.5, -6.5, -6.5}},
        {"wmedian", 5, 1, {1, 2, 3, 4, 5},
         {-6.8, -6.8, 10.7, 34.5, 42.5, 25.9, 25.9, 36.7, 9.8, 1.4000000000000004, 9.799999999999999, 21.6}},
    };
    for (const Case& c : nan_cases)
    {
        const std::string name = std::string("NaN input, ") + c.mode + ", wlen " + std::to_string(c.wlen) +
                                 ", alpha " + std::to_string(c.alpha);
        std::vector<double> y(xn.size(), -99);
        int status = trimmed_filter(xn.data(), y.data(), static_cast<int>(xn.size()), c.mode, c.wlen, c.alpha,
                                    c.weights.empty() ? nullptr : c.weights.data(),
                                    static_cast<int>(c.weights.size()));
        check(status == TRIMMED_FILTER_OK, name + ": status");
        for (size_t i = 0; i < y.size(); i++)
        {
            const bool same = std::isnan(c.expected[i]) ? std::isnan(y[i])
                                                        : std::fabs(y[i] - c.expected[i]) <= 1e-12;
            check(same, name + ": sample " + std::to_string(i) + " differs from the Python value");
        }
    }
    {
        // The unknown-mode message says which function has which modes
        const std::string msg = trimmed_filter_error_message(TRIMMED_FILTER_UNKNOWN_MODE);
        check(msg.find("'min' (trimmed_filter)") != std::string::npos &&
                  msg.find("trimmed_filter_max_min_indexes") != std::string::npos,
              "unknown-mode message separates the value modes from the index modes");
    }

    // Invalid arguments: the status, and the output left untouched
    struct Bad
    {
        const char* mode;
        int wlen;
        int alpha;
        int nweights;  // -1: no weight pointer
        int status;
        const char* what;
    };
    const std::vector<Bad> bad = {
        {"wmedian", 5, 0, -1, TRIMMED_FILTER_BAD_WEIGHTS, "wmedian without weights"},
        {"wmedian", 5, 0, 4, TRIMMED_FILTER_BAD_WEIGHTS, "wmedian with fewer than wlen weights"},
        {"wmedian", 5, 1, 3, TRIMMED_FILTER_BAD_WEIGHTS, "wmedian with fewer than wlen - alpha weights"},
        {"wmedian", 5, -1, 5, TRIMMED_FILTER_BAD_ALPHA, "wmedian with a negative alpha"},
        {"wmedian", 6, 3, 6, TRIMMED_FILTER_BAD_ALPHA, "wmedian with 2 * alpha = wlen"},
        {"trmean", 5, -1, -1, TRIMMED_FILTER_BAD_ALPHA, "trmean with a negative alpha"},
        {"trmean", 5, 3, -1, TRIMMED_FILTER_BAD_ALPHA, "trmean with 2 * alpha > wlen"},
        {"trmean", 4, 2, -1, TRIMMED_FILTER_BAD_ALPHA, "trmean with 2 * alpha = wlen"},
        {"median", 0, 0, -1, TRIMMED_FILTER_BAD_WINDOW, "window length 0"},
        {"mean", -3, 0, -1, TRIMMED_FILTER_BAD_WINDOW, "negative window length"},
        {"max", 15, 0, -1, TRIMMED_FILTER_BAD_WINDOW, "window longer than the input"},
        {"wmean", 5, 0, -1, TRIMMED_FILTER_UNKNOWN_MODE, "unknown mode"},
    };
    const std::vector<double> ones(20, 1.0);
    for (const Bad& b : bad)
    {
        std::vector<double> y(x.size(), -99);
        int status = trimmed_filter(x.data(), y.data(), n, b.mode, b.wlen, b.alpha,
                                    b.nweights < 0 ? nullptr : ones.data(), b.nweights < 0 ? 0 : b.nweights);
        check(status == b.status, std::string(b.what) + ": rejected with status " + std::to_string(b.status) +
                                      " (got " + std::to_string(status) + ")");
        check(y == std::vector<double>(x.size(), -99), std::string(b.what) + ": output untouched");
        check(std::string(trimmed_filter_error_message(status)).size() > 0, std::string(b.what) + ": message");
    }
    {
        std::vector<double> y(x.size());
        check(trimmed_filter(nullptr, y.data(), n, "mean", 3) == TRIMMED_FILTER_NULL_POINTER, "null input");
        check(trimmed_filter(x.data(), nullptr, n, "mean", 3) == TRIMMED_FILTER_NULL_POINTER, "null output");
        check(trimmed_filter(x.data(), y.data(), n, nullptr, 3) == TRIMMED_FILTER_NULL_POINTER, "null mode");
        // alpha is ignored (not validated) by the modes that do not use it, as in Python and MATLAB
        check(trimmed_filter(x.data(), y.data(), n, "median", 3, -1) == TRIMMED_FILTER_OK, "median ignores alpha");
        std::vector<int> idx(x.size());
        check(trimmed_filter_max_min_indexes(x.data(), idx.data(), n, "max_index", 0) == TRIMMED_FILTER_BAD_WINDOW,
              "max_index with window length 0");
        check(trimmed_filter_max_min_indexes(x.data(), idx.data(), n, "max", 3) == TRIMMED_FILTER_UNKNOWN_MODE,
              "index function with a value mode");
        check(trimmed_filter_max_min_indexes(x.data(), idx.data(), n, "max_index", 3) == TRIMMED_FILTER_OK &&
                  idx[4] == 5 && idx[0] == 1,
              "max_index of the example");
    }

    if (failures)
    {
        std::cerr << failures << " trimmed_filter check(s) failed." << std::endl;
        return 1;
    }
    std::cout << "PASS" << std::endl;
    return 0;
}
