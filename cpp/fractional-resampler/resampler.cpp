// resampler.cpp: implementation of the Resampler class, a streaming fractional-rate resampler
// (see resampler.h for the semantics)

/*
% Revision History:
%   2012: First release
%   2023: Renamed from deprecated version Resampler.cpp
%   2026-12-24: Rewritten to the semantics of resampler.h. The former code left output slots
%       unwritten (the buffer was sized ceil(N / ConversionRate) whatever the valid count),
%       kept the phase in the previous block's coordinates (a second block wrote nothing),
%       placed the time origin differently for each order and filled missing samples with
%       zeros in the int overload.
%   2026 (v5.1.0): (1) Time rule: an output time m * ConversionRate that differs from an
%       integer by round-off only (relative 4 * DBL_EPSILON) is that integer, so the output is
%       that input sample exactly and an output on the last sample N - 1 is part of the stream
%       (formerly 273 * (1/91) = 3.0000000000000004 was beyond the last of 4 samples: 273
%       outputs instead of 274; 188 samples at 1.1 gave 170 instead of 171). One function
%       (time) is used for the interpolation, for the counts of resample() and flush() and for
%       totalCount(). (2) The output counts are computed in closed form (formerly one loop
%       iteration per output: a rate of 1e-12 never returned) and a call that would give more
%       than INT_MAX outputs throws std::length_error before anything is written (formerly
%       the int count wrapped while resample() wrote the true number of samples). (3) A very
%       large rate no longer converts an out-of-range time to an integer.
%
% Reza Sameni, 2012-2026 The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

*/
//////////////////////////////////////////////////////////////////////

#include "resampler.h"
#include <cfloat>
#include <climits>
#include <cmath>
#include <stdexcept>
#include <vector>

Resampler::Resampler(double ConversionRate, int Order)
    : rate(ConversionRate), ord(Order)
{
    if (!std::isfinite(ConversionRate) || ConversionRate <= 0)
        throw std::invalid_argument("Resampler: ConversionRate must be a positive finite number (Fs(in)/Fs(out)).");
    if (Order < 2 || Order > 4)
        throw std::invalid_argument("Resampler: Order must be 2, 3 or 4.");
    reset();
}

void Resampler::reset()
{
    received = 0;
    next = 0;
    first = 0;
    hist[0] = hist[1] = hist[2] = 0;
    finished = false;
}

// Sample indexes are capped at this value (far beyond any stream) so that a huge time, e.g.
// from a rate of 1e300, is never converted to an out-of-range integer
static const long long kIndexCap = 4000000000000000000LL;
static const double kTooMany = static_cast<double>(INT_MAX) + 4.0;

static void tooMany()
{
    throw std::length_error("Resampler: the number of outputs of this call exceeds INT_MAX; "
                            "split the input into shorter blocks or use a larger ConversionRate.");
}

// Time of output m in input sampling periods: m * rate, taken as the nearest integer when it
// differs from it by round-off only (see resampler.h). Non-decreasing in m.
double Resampler::time(long long m) const
{
    const double t = static_cast<double>(m) * rate;
    const double r = std::round(t);
    return std::fabs(t - r) <= 4 * DBL_EPSILON * r ? r : t;
}

long long Resampler::base(long long m) const
{
    const double t = time(m);
    const double f = std::floor(ord == 3 ? t + 0.5 : t);
    return f >= static_cast<double>(kIndexCap) ? kIndexCap : static_cast<long long>(f);
}

long long Resampler::highest(long long m) const
{
    return base(m) + (ord == 4 ? 2 : 1);
}

// Number of outputs next, next + 1, ... whose samples are all among the first `available`
// inputs (highest(m) < available; highest is non-decreasing in m). Closed-form estimate of the
// last such index, corrected by the exact test, so the cost does not grow with the count.
long long Resampler::countUntil(long long available) const
{
    const long long limit = available - (ord == 4 ? 2 : 1);  // need base(m) < limit
    if (limit <= 0)
        return 0;
    const double guess = std::floor((static_cast<double>(limit) - (ord == 3 ? 0.5 : 0.0)) / rate);
    if (guess - static_cast<double>(next) > kTooMany)
        tooMany();
    long long last = guess < 0 ? 0 : static_cast<long long>(guess);  // candidate: last index with base < limit
    while (last >= 0 && base(last) >= limit)
        last--;
    while (base(last + 1) < limit)
        last++;
    const long long count = last - next + 1;
    if (count > INT_MAX)
        tooMany();
    return count > 0 ? count : 0;
}

// The last output index of a stream of n >= 1 input samples: the largest m with
// time(m) <= n - 1.
long long Resampler::lastOutputIndex(long long n) const
{
    const double end = static_cast<double>(n - 1);
    const double guess = std::floor(end / rate);
    if (guess - static_cast<double>(next) > kTooMany)
        tooMany();
    long long last = static_cast<long long>(guess);
    while (last > 0 && time(last) > end)
        last--;
    while (time(last + 1) <= end)
        last++;
    return last;
}

int Resampler::outputCount(int InputLength) const
{
    if (InputLength < 0)
        throw std::invalid_argument("Resampler: InputLength must be non-negative.");
    if (finished)
        return 0;
    return static_cast<int>(countUntil(received + InputLength));
}

int Resampler::flushCount() const
{
    if (finished || received == 0)
        return 0;
    const long long count = lastOutputIndex(received) - next + 1;
    if (count > INT_MAX)
        tooMany();
    return static_cast<int>(count > 0 ? count : 0);
}

int Resampler::totalCount(int InputLength) const
{
    if (InputLength < 0)
        throw std::invalid_argument("Resampler: InputLength must be non-negative.");
    if (InputLength == 0)
        return 0;
    Resampler fresh(rate, ord);  // next = 0: the count of a whole stream, whatever this one's state
    const long long count = fresh.lastOutputIndex(InputLength) + 1;
    if (count > INT_MAX)
        tooMany();
    return static_cast<int>(count);
}

// Input sample j of the stream: x[0] before the start, x[N-1] after the end (flush only), the
// block, or the last three samples of the previous blocks (an output still to be emitted
// never needs an older one).
double Resampler::sample(long long j, const double* x, long long blockStart, long long blockLength) const
{
    if (j < 0)
        return first;
    if (j >= blockStart + blockLength)
        return hist[2];
    if (j >= blockStart)
        return x[j - blockStart];
    return hist[3 - (blockStart - j)];
}

double Resampler::value(long long m, const double* x, long long blockStart, long long blockLength) const
{
    const double t = time(m);
    const long long k = base(m);
    const double u = t - static_cast<double>(k);
    if (u == 0)
        return sample(k, x, blockStart, blockLength);  // on an input sample: that sample, exactly
    switch (ord)
    {
        case 2: // linear, samples k and k + 1, 0 < u < 1
        {
            const double a = sample(k, x, blockStart, blockLength);
            const double b = sample(k + 1, x, blockStart, blockLength);
            return (1 - u) * a + u * b;
        }
        case 3: // quadratic, samples k - 1, k, k + 1, -1/2 <= u < 1/2
        {
            const double a = sample(k - 1, x, blockStart, blockLength);
            const double b = sample(k, x, blockStart, blockLength);
            const double c = sample(k + 1, x, blockStart, blockLength);
            return b + u * (c - a) / 2 + u * u * (c - 2 * b + a) / 2;
        }
        default: // cubic, samples k - 1, ..., k + 2, 0 < u < 1
        {
            const double a = sample(k - 1, x, blockStart, blockLength);
            const double b = sample(k, x, blockStart, blockLength);
            const double c = sample(k + 1, x, blockStart, blockLength);
            const double d = sample(k + 2, x, blockStart, blockLength);
            const double wa = -u * (u - 1) * (u - 2) / 6;
            const double wb = (u + 1) * (u - 1) * (u - 2) / 2;
            const double wc = -(u + 1) * u * (u - 2) / 2;
            const double wd = (u + 1) * u * (u - 1) / 6;
            return wa * a + wb * b + wc * c + wd * d;
        }
    }
}

void Resampler::remember(const double* x, long long blockLength)
{
    for (long long i = (blockLength > 3 ? blockLength - 3 : 0); i < blockLength; i++)
    {
        hist[0] = hist[1];
        hist[1] = hist[2];
        hist[2] = x[i];
    }
}

//////////////////////////////////////////////////////////////////////

int Resampler::resample(const double* x, double* y, int InputLength)
{
    if (finished)
        throw std::logic_error("Resampler: the stream was flushed; call reset() to start a new one.");
    if (InputLength < 0)
        throw std::invalid_argument("Resampler: InputLength must be non-negative.");
    if (InputLength > 0 && x == nullptr)
        throw std::invalid_argument("Resampler: null input.");
    const long long count = countUntil(received + InputLength);
    if (count > 0 && y == nullptr)
        throw std::invalid_argument("Resampler: null output.");
    if (received == 0 && InputLength > 0)
        first = x[0];
    for (long long c = 0; c < count; c++)
        y[c] = value(next + c, x, received, InputLength);
    next += count;
    remember(x, InputLength);
    received += InputLength;
    return static_cast<int>(count);
}

int Resampler::flush(double* y)
{
    const int count = flushCount();
    if (count > 0 && y == nullptr)
        throw std::invalid_argument("Resampler: null output.");
    for (int c = 0; c < count; c++)
        y[c] = value(next + c, nullptr, received, 0);
    next += count;
    finished = true;
    return count;
}

// The int overload: the same computation in double precision, rounded to the nearest integer
int Resampler::resample(const int* x, int* y, int InputLength)
{
    if (InputLength < 0)
        throw std::invalid_argument("Resampler: InputLength must be non-negative.");
    if (InputLength > 0 && x == nullptr)
        throw std::invalid_argument("Resampler: null input.");
    const int expected = outputCount(InputLength);
    if (expected > 0 && y == nullptr)
        throw std::invalid_argument("Resampler: null output.");
    std::vector<double> xd(x, x + InputLength);
    std::vector<double> yd(static_cast<size_t>(expected));
    const int count = resample(xd.data(), yd.data(), InputLength);
    for (int c = 0; c < count; c++)
        y[c] = static_cast<int>(std::lround(yd[c]));
    return count;
}

int Resampler::flush(int* y)
{
    const int expected = flushCount();
    if (expected > 0 && y == nullptr)
        throw std::invalid_argument("Resampler: null output.");
    std::vector<double> yd(static_cast<size_t>(expected));
    const int count = flush(yd.data());
    for (int c = 0; c < count; c++)
        y[c] = static_cast<int>(std::lround(yd[c]));
    return count;
}
