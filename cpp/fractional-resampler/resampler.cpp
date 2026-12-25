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
%
% Reza Sameni, 2012-2026 The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

*/
//////////////////////////////////////////////////////////////////////

#include "resampler.h"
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

long long Resampler::base(long long m) const
{
    double t = static_cast<double>(m) * rate;
    return static_cast<long long>(std::floor(ord == 3 ? t + 0.5 : t));
}

long long Resampler::highest(long long m) const
{
    return base(m) + (ord == 4 ? 2 : 1);
}

long long Resampler::countUntil(long long available) const
{
    long long c = 0;
    while (highest(next + c) < available)
        c++;
    return c;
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
    long long c = 0;
    while (static_cast<double>(next + c) * rate <= static_cast<double>(received - 1))
        c++;
    return static_cast<int>(c);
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
    const double t = static_cast<double>(m) * rate;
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
