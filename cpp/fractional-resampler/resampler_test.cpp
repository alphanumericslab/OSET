// resampler_test.cpp: tests of the Resampler class (see resampler.h for the semantics)

/*
% Revision History:
%   2023: First release (one fourth-order downsampling case, valid interior only)
%   2026-12-24: Rewritten: identity conversion, output counts, an independent Lagrange
%       reference, exact polynomial reproduction, streaming (concatenated blocks) equal to
%       one-shot conversion for rates 0.5, 1, 1.5 and 2 (and fractional-phase rates), both
%       overloads, all orders, with constants, ramps, impulses and a sine; every returned slot
%       written and none beyond; invalid arguments rejected.
%   2026 (v5.1.0): End-point rule: the total count equals floor((N - 1) * q / p) + 1 in integer
%       arithmetic for rates p/q (including 1/91 with N = 4 and 1.1 with N = 34, 188), the last
%       output of such a stream is the last input sample, ramps, a long record and several
%       chunkings; counts above INT_MAX throw std::length_error without writing or changing the
%       state; tiny and huge rates return at once.
%
% Reza Sameni, 2012-2026 The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

*/

#include <climits>
#include <algorithm>
#include <cmath>
#include <functional>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "resampler.h"

static const double kPi = 3.14159265358979323846;
static int failures = 0;
static int checks = 0;

static void check(bool ok, const std::string& what)
{
    checks++;
    if (!ok)
    {
        if (failures < 30)
            std::cerr << "FAIL: " << what << std::endl;
        failures++;
    }
}

static std::string tag(double rate, int order, const std::string& sig)
{
    return "rate " + std::to_string(rate) + ", order " + std::to_string(order) + ", " + sig;
}

// Independent reference: Lagrange interpolation in product form on the nodes of resampler.h,
// samples outside [0, N-1] clamped to the first/last sample; outputs m with m * rate <= N - 1.
static std::vector<double> reference(const std::vector<double>& x, double rate, int order)
{
    const long long n = static_cast<long long>(x.size());
    std::vector<double> y;
    for (long long m = 0; static_cast<double>(m) * rate <= static_cast<double>(n - 1); m++)
    {
        const double t = static_cast<double>(m) * rate;
        const long long k = static_cast<long long>(std::floor(order == 3 ? t + 0.5 : t));
        const long long lo = (order == 2) ? k : k - 1;
        double v = 0;
        for (long long i = lo; i < lo + order; i++)
        {
            double w = 1;
            for (long long j = lo; j < lo + order; j++)
                if (j != i)
                    w *= (t - static_cast<double>(j)) / static_cast<double>(i - j);
            const long long c = i < 0 ? 0 : (i > n - 1 ? n - 1 : i);
            v += w * x[static_cast<size_t>(c)];
        }
        y.push_back(v);
    }
    return y;
}

// One-shot conversion: a single resample() call and flush()
template <typename T>
static std::vector<T> oneShot(const std::vector<T>& x, double rate, int order)
{
    Resampler r(rate, order);
    const int n = static_cast<int>(x.size());
    std::vector<T> y(static_cast<size_t>(r.outputCount(n)));
    int c = r.resample(x.data(), y.data(), n);
    check(c == static_cast<int>(y.size()), "outputCount predicts the resample() count");
    std::vector<T> tail(static_cast<size_t>(r.flushCount()));
    int f = r.flush(tail.data());
    check(f == static_cast<int>(tail.size()), "flushCount predicts the flush() count");
    y.insert(y.end(), tail.begin(), tail.end());
    return y;
}

// Streaming conversion with the given cyclic block lengths; output buffers are prefilled with a
// sentinel, and the slots beyond the returned count must keep it.
template <typename T>
static std::vector<T> streamed(const std::vector<T>& x, double rate, int order,
                               const std::vector<int>& blocks, const std::string& name)
{
    Resampler r(rate, order);
    const T sentinel = static_cast<T>(-12345);
    std::vector<T> y;
    size_t pos = 0, b = 0;
    while (pos < x.size())
    {
        int len = blocks[b++ % blocks.size()];
        if (pos + len > x.size())
            len = static_cast<int>(x.size() - pos);
        const int predicted = r.outputCount(len);
        std::vector<T> out(static_cast<size_t>(predicted) + 8, sentinel);
        int c = r.resample(x.data() + pos, out.data(), len);
        check(c == predicted, name + ": outputCount predicts the block count");
        for (size_t i = static_cast<size_t>(c); i < out.size(); i++)
            check(out[i] == sentinel, name + ": no slot written beyond the returned count");
        y.insert(y.end(), out.begin(), out.begin() + c);
        pos += static_cast<size_t>(len);
    }
    std::vector<T> out(static_cast<size_t>(r.flushCount()) + 8, sentinel);
    int c = r.flush(out.data());
    for (size_t i = static_cast<size_t>(c); i < out.size(); i++)
        check(out[i] == sentinel, name + ": no slot written beyond the flush count");
    y.insert(y.end(), out.begin(), out.begin() + c);
    return y;
}

int main(int argc, char* argv[])
{
    if (argc > 1)
    {
        std::cout << "Usage: resampler_test (runs the tests; exit status 0 if all pass)" << std::endl;
        return std::string(argv[1]) == "-h" || std::string(argv[1]) == "--help" ? 0 : 1;
    }

    const int orders[] = {2, 3, 4};
    const double rates[] = {0.5, 1.0, 1.5, 2.0, 0.7, 2.37, 1.0 / 3.0};
    const std::vector<std::vector<int>> blockings = {{1}, {2}, {3}, {5}, {7, 1, 4, 2, 9}, {64}};
    const int n = 57;

    // Test signals: constant, ramp, impulses (at the start, inside, at the end), sine
    std::vector<std::pair<std::string, std::vector<double>>> signals;
    signals.push_back({"constant", std::vector<double>(n, 3.25)});
    std::vector<double> rampv(n), imp0(n, 0), imp(n, 0), impEnd(n, 0), sine(n);
    for (int i = 0; i < n; i++)
    {
        rampv[i] = 2.0 * i - 7.0;
        sine[i] = std::sin(2 * kPi * 2.0 * i / 100.0); // 2 Hz at 100 Hz
    }
    imp0[0] = 1;
    imp[20] = 1;
    impEnd[n - 1] = 1;
    signals.push_back({"ramp", rampv});
    signals.push_back({"impulse at 0", imp0});
    signals.push_back({"impulse at 20", imp});
    signals.push_back({"impulse at the end", impEnd});
    signals.push_back({"sine", sine});

    for (int order : orders)
    {
        for (double rate : rates)
        {
            const long long expectedCount = static_cast<long long>(std::floor((n - 1) / rate)) + 1;
            for (const auto& s : signals)
            {
                const std::string name = tag(rate, order, s.first);
                std::vector<double> y = oneShot(s.second, rate, order);
                std::vector<double> ref = reference(s.second, rate, order);
                check(static_cast<long long>(y.size()) == expectedCount, name + ": output count");
                check(y.size() == ref.size(), name + ": output count equals the reference");
                for (size_t m = 0; m < y.size() && m < ref.size(); m++)
                    check(std::fabs(y[m] - ref[m]) <= 1e-12, name + ": value equals the reference");
                for (const auto& blocks : blockings)
                {
                    std::vector<double> z = streamed(s.second, rate, order, blocks, name);
                    check(z == y, name + ": streaming equals one-shot (double)");
                }
                // int overload: integer-valued version of the signal
                std::vector<int> xi(s.second.size());
                for (size_t i = 0; i < xi.size(); i++)
                    xi[i] = static_cast<int>(std::lround(1000 * s.second[i]));
                std::vector<double> xd(xi.begin(), xi.end());
                std::vector<int> yi = oneShot(xi, rate, order);
                std::vector<double> yd = oneShot(xd, rate, order);
                check(yi.size() == yd.size(), name + ": int and double counts agree");
                for (size_t m = 0; m < yi.size() && m < yd.size(); m++)
                    check(yi[m] == static_cast<int>(std::lround(yd[m])), name + ": int is the rounded double");
                for (const auto& blocks : blockings)
                    check(streamed(xi, rate, order, blocks, name) == yi, name + ": streaming equals one-shot (int)");
            }

            // Constants reproduced everywhere (edges included)
            std::vector<double> y = oneShot(signals[0].second, rate, order);
            for (double v : y)
                check(std::fabs(v - 3.25) <= 1e-12, tag(rate, order, "constant reproduced"));
            // Polynomials of degree < order reproduced wherever the nodes lie inside the input
            for (int degree = 1; degree < order; degree++)
            {
                std::vector<double> p(n);
                for (int i = 0; i < n; i++)
                    p[i] = std::pow(0.1 * i, degree) - 0.5 * i;
                std::vector<double> yp = oneShot(p, rate, order);
                for (size_t m = 0; m < yp.size(); m++)
                {
                    const double t = m * rate;
                    const long long k = static_cast<long long>(std::floor(order == 3 ? t + 0.5 : t));
                    const long long lo = order == 2 ? k : k - 1;
                    if (lo < 0 || lo + order - 1 > n - 1)
                        continue;
                    check(std::fabs(yp[m] - (std::pow(0.1 * t, degree) - 0.5 * t)) <= 1e-9,
                          tag(rate, order, "polynomial of degree " + std::to_string(degree) + " reproduced"));
                }
            }
            // Sine accuracy (interior): the interpolation error bound of each order
            std::vector<double> ys = oneShot(sine, rate, order);
            const double tol = order == 2 ? 3e-3 : (order == 3 ? 3e-4 : 1e-4);
            for (size_t m = 0; m < ys.size(); m++)
            {
                const double t = m * rate;
                if (t < 1 || t > n - 3)
                    continue;
                check(std::fabs(ys[m] - std::sin(2 * kPi * 2.0 * t / 100.0)) <= tol,
                      tag(rate, order, "sine accuracy"));
            }
        }

        // Identity conversion preserves every sample, both overloads, any blocking
        for (const auto& s : signals)
        {
            check(oneShot(s.second, 1.0, order) == s.second, tag(1.0, order, s.first + ": identity"));
            for (const auto& blocks : blockings)
                check(streamed(s.second, 1.0, order, blocks, "identity") == s.second,
                      tag(1.0, order, s.first + ": streamed identity"));
        }
        std::vector<int> xi = {1, -2, 3, 7, 7, -40, 0, 5};
        check(oneShot(xi, 1.0, order) == xi, tag(1.0, order, "int identity"));

        // The review case: [1..6], rate 1, two blocks on the same object, then flush
        {
            Resampler r(1.0, order);
            std::vector<double> x = {1, 2, 3, 4, 5, 6}, y(6, -99), all;
            int c1 = r.resample(x.data(), y.data(), 6);
            all.insert(all.end(), y.begin(), y.begin() + c1);
            int c2 = r.resample(x.data(), y.data(), 6);
            all.insert(all.end(), y.begin(), y.begin() + c2);
            int c3 = r.flush(y.data());
            all.insert(all.end(), y.begin(), y.begin() + c3);
            std::vector<double> expected = {1, 2, 3, 4, 5, 6, 1, 2, 3, 4, 5, 6};
            check(all == expected, tag(1.0, order, "two blocks on one object then flush"));
            check(c1 > 0 && c2 > 0, tag(1.0, order, "the second block produces outputs"));
        }
    }

    // Upsampling by 2 (rate 0.5) of a linear impulse: the triangle
    {
        std::vector<double> y = oneShot(imp, 0.5, 2);
        for (size_t m = 0; m < y.size(); m++)
            check(std::fabs(y[m] - std::fmax(0.0, 1 - std::fabs(0.5 * m - 20))) <= 1e-15, "linear impulse response");
    }

    // Edge cases: empty and single-sample streams, empty blocks
    {
        Resampler r(1.5, 4);
        check(r.resample(static_cast<const double*>(nullptr), nullptr, 0) == 0, "empty block");
        check(r.flushCount() == 0 && r.flush(static_cast<double*>(nullptr)) == 0, "empty stream");
        r.reset();
        double one = 4.5, y[2] = {0, 0};
        int c = r.resample(&one, y, 1);
        c += r.flush(y + c);
        check(c == 1 && y[0] == 4.5, "single-sample stream");
    }

    // End-point rule (v5.1.0): for a rate p/q the outputs are m = 0 .. floor((N - 1) * q / p)
    // (integer arithmetic), whatever the rounding of m * rate; totalCount(), one-shot and
    // streamed conversions agree, and an output on the last sample is that sample.
    {
        for (int p = 1; p <= 40; p++)
            for (int q = 1; q <= 100; q += (q < 40 ? 1 : 17))
                for (int total = 1; total <= 200; total += (total < 40 ? 1 : 7))
                {
                    const double rate = static_cast<double>(p) / q;
                    const long long expected = (static_cast<long long>(total - 1) * q) / p + 1;
                    for (int order = 2; order <= 4; order++)
                    {
                        Resampler r(rate, order);
                        const std::string name = "end point, rate " + std::to_string(p) + "/" + std::to_string(q) +
                                                 ", order " + std::to_string(order) + ", N " + std::to_string(total);
                        check(r.totalCount(total) == expected, name + ": totalCount");
                        std::vector<double> x(static_cast<size_t>(total));
                        for (int i = 0; i < total; i++)
                            x[static_cast<size_t>(i)] = 0.5 * i - 3;  // ramp
                        std::vector<double> y(static_cast<size_t>(expected) + 4, -12345.0);
                        int c = r.resample(x.data(), y.data(), total);
                        c += r.flush(y.data() + c);
                        check(c == expected, name + ": resample() + flush() count " + std::to_string(c) +
                                                 ", expected " + std::to_string(expected));
                        if (c != expected)
                            continue;
                        check(y[static_cast<size_t>(c)] == -12345.0, name + ": nothing written beyond the count");
                        if ((static_cast<long long>(total - 1) * q) % p == 0)  // the last output is on the last sample
                            check(y[static_cast<size_t>(c - 1)] == x.back(), name + ": last output is the last sample");
                        // linear interpolation reproduces a ramp up to the end (orders 3 and 4
                        // use the constant extension there): output m is 0.5 * m * rate - 3
                        const double last = 0.5 * (c - 1) * rate - 3;
                        if (order == 2)
                            check(std::fabs(y[static_cast<size_t>(c - 1)] - last) <= 1e-9, name + ": ramp value at the end");
                    }
                }
        // The cases of the 2026-12-25 audit
        for (int order = 2; order <= 4; order++)
        {
            check(Resampler(1.0 / 91, order).totalCount(4) == 274, "rate 1/91, N 4: 274 outputs");
            check(Resampler(1.1, order).totalCount(34) == 31, "rate 1.1, N 34: 31 outputs");
            check(Resampler(1.1, order).totalCount(188) == 171, "rate 1.1, N 188: 171 outputs");
            const std::vector<double> x = {2, -1, 7, 4.25};
            const std::vector<double> one = oneShot(x, 1.0 / 91, order);
            check(one.size() == 274 && one.back() == 4.25 && one.front() == 2, "rate 1/91, N 4: last output is x[3]");
            for (const std::vector<int>& blocks : {std::vector<int>{1}, std::vector<int>{2}, std::vector<int>{3, 1}, std::vector<int>{1, 3}})
                check(streamed(x, 1.0 / 91, order, blocks, "rate 1/91 streamed") == one,
                      "rate 1/91: streaming equals one-shot");
        }
        // A long record (200001 samples, rate 0.1: 2000001 outputs), one-shot and in chunks
        {
            const int total = 200001;
            std::vector<double> x(static_cast<size_t>(total));
            for (int i = 0; i < total; i++)
                x[static_cast<size_t>(i)] = 0.25 * i;
            for (int order = 2; order <= 4; order++)
            {
                Resampler r(0.1, order);
                check(r.totalCount(total) == 2000001, "long record: totalCount");
                std::vector<double> y(2000001 + 8, -1.0);
                int c = 0, pos = 0;
                const int blocks[3] = {65536, 1, 4097};
                for (int b = 0; pos < total; b++)
                {
                    const int blockLen = std::min(blocks[b % 3], total - pos);
                    const int predicted = r.outputCount(blockLen);
                    const int got = r.resample(x.data() + pos, y.data() + c, blockLen);
                    if (got != predicted)
                        check(false, "long record: outputCount predicts the block count");
                    c += got;
                    pos += blockLen;
                }
                c += r.flush(y.data() + c);
                check(c == 2000001, "long record: " + std::to_string(c) + " outputs, expected 2000001");
                check(y[2000000] == x.back() && y[2000001] == -1.0, "long record: last output is the last sample");
                double worst = 0;
                for (int m = 1000; m < c - 1000; m += 997)  // away from the ends (constant extension)
                    worst = std::max(worst, std::fabs(y[static_cast<size_t>(m)] - 0.25 * (m * 0.1)));
                check(worst <= 1e-9, "long record: ramp reproduced");
            }
        }
    }

    // Output counts beyond INT_MAX and extreme rates (v5.1.0)
    {
        auto throwsLength = [](const std::function<void()>& f) {
            try { f(); } catch (const std::length_error&) { return true; }
            return false;
        };
        for (int order = 2; order <= 4; order++)
        {
            Resampler r(1e-3, order);  // 3,000,000 samples would give 2,999,998,001 outputs
            check(throwsLength([&] { r.outputCount(3000000); }), "outputCount above INT_MAX throws length_error");
            check(throwsLength([&] { r.totalCount(3000000); }), "totalCount above INT_MAX throws length_error");
            double x[4] = {1, 2, 3, 4}, y[4000] = {0};
            check(throwsLength([&] { r.resample(x, y, 3000000); }) && y[0] == 0,
                  "resample() above INT_MAX throws before writing");
            // the state is unchanged: the stream goes on with a short block
            check(r.outputCount(4) == r.resample(x, y, 4) && y[0] == 1, "resample() after a refused call");
            Resampler tiny(1e-12, order);  // formerly did not return
            check(throwsLength([&] { tiny.outputCount(3); }), "rate 1e-12: outputCount throws at once");
            check(throwsLength([&] { tiny.resample(x, y, 4); }) && throwsLength([&] { tiny.totalCount(4); }),
                  "rate 1e-12: resample and totalCount throw at once");
            Resampler fine(1e-6, order);  // about 2e9 outputs: counted in closed form
            const int big = fine.outputCount(2001);
            check(big > 1990000000 && big <= 2000000000, "rate 1e-6: " + std::to_string(big) + " outputs counted at once");
            Resampler huge(1e300, order);  // only output 0 lies in the stream
            int c = huge.resample(x, y, 4);
            c += huge.flush(y + c);
            check(c == 1 && y[0] == 1 && huge.totalCount(4) == 1, "rate 1e300: one output");
        }
    }

    // Invalid arguments
    {
        auto throwsInvalid = [](double rate, int order) {
            try { Resampler r(rate, order); } catch (const std::invalid_argument&) { return true; }
            return false;
        };
        check(throwsInvalid(0, 2) && throwsInvalid(-1, 2) && throwsInvalid(NAN, 2) && throwsInvalid(INFINITY, 2),
              "non-positive or non-finite rates are rejected");
        check(throwsInvalid(1, 1) && throwsInvalid(1, 5), "orders other than 2, 3, 4 are rejected");
        Resampler r(1, 2);
        double x[2] = {1, 2}, y[4];
        bool negative = false, afterFlush = false;
        try { r.resample(x, y, -1); } catch (const std::invalid_argument&) { negative = true; }
        r.resample(x, y, 2);
        r.flush(y);
        try { r.resample(x, y, 2); } catch (const std::logic_error&) { afterFlush = true; }
        check(negative, "a negative length is rejected");
        check(afterFlush, "input after flush() is rejected");
        r.reset();
        int c = r.resample(x, y, 2);
        c += r.flush(y + c);
        check(c == 2 && y[0] == 1 && y[1] == 2, "reset() starts a new stream");
    }

    std::cout << checks << " checks, " << failures << " failures" << std::endl;
    if (failures)
    {
        std::cerr << "FAIL: resampler tests" << std::endl;
        return 1;
    }
    std::cout << "PASS" << std::endl;
    return 0;
}
