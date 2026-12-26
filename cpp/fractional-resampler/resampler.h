// resampler.h: interface for the Resampler class, a streaming fractional-rate resampler

/*
% Revision History:
%   2012: First release
%   2023: Renamed from deprecated version Resampler.cpp
%   2026-12-24: Specified and rewritten: one time origin for every order (output m at input
%       time m * ConversionRate), Lagrange interpolation on 2, 3 or 4 samples, first-sample
%       extension on the left, an output emitted once all its samples have arrived (flush()
%       ends the stream with last-sample extension), the valid output count returned by every
%       call, and the conversion rate and order fixed at construction. Streaming equals
%       one-shot conversion; a rate of 1 returns the input unchanged.
%   2026 (v5.1.0): Time rule (an output time within round-off of an integer is that integer:
%       the output is that input sample, and an output on the last sample is emitted);
%       totalCount() added; counts in closed form; a call that would give more than INT_MAX
%       outputs throws std::length_error.
%
% Reza Sameni, 2012-2026 The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

*/
//////////////////////////////////////////////////////////////////////

#if !defined(RESAMPLER_H_)
#define RESAMPLER_H_

// Semantics. The input stream x[0], x[1], ... (all blocks concatenated) is at times 0, 1, 2, ...
// (in input sampling periods). Output m is the value at time t_m = m * ConversionRate, where
// ConversionRate = Fs(in) / Fs(out) = Ts(out) / Ts(in) > 0, by Lagrange interpolation on Order
// consecutive input samples (the polynomial of degree Order - 1 through them):
//   Order 2 (linear):    samples k, k + 1          with k = floor(t)
//   Order 3 (quadratic): samples k - 1, k, k + 1   with k = floor(t + 1/2) (nearest sample)
//   Order 4 (cubic):     samples k - 1, ..., k + 2 with k = floor(t)
// Time rule. t_m is the double-precision product m * ConversionRate; a product that differs
// from an integer j by round-off only, |t_m - j| <= 4 * DBL_EPSILON * j, is taken as t_m = j
// (273 * (1/91) evaluates to 3.0000000000000004 and 55 * (3/11) to 14.999999999999998: both
// outputs are on an input sample). This one t_m is used for the nodes, for the interpolation
// and for the end of the stream.
// Samples before the start of the stream take the value x[0]. resample() emits, in order,
// every output whose samples have all arrived (so an output can wait for the next block);
// flush() ends the stream: it emits the remaining outputs with t_m <= N - 1 (N: total input
// length), samples after the end taking the value x[N - 1].
// The outputs of a complete conversion are therefore m = 0, ..., M with M the largest index
// with t_m <= N - 1 (time rule above: an output on the last sample up to round-off is emitted,
// and equals x[N - 1]): floor((N - 1) / ConversionRate) + 1 outputs in exact arithmetic,
// identical whatever the block lengths. Do not size buffers with that formula evaluated in
// floating point (33 / 1.1 evaluates to 29.999999999999996, one output short): use
// totalCount(N) for a whole stream, or outputCount() and flushCount() call by call.
// At an integer t_m the output is x[t_m] exactly (so a rate of 1 returns the input).
// State carried between blocks: the number of inputs received, the next output index, x[0]
// and the last three input samples.
// The int overload interpolates in double precision and rounds to the nearest integer (halves
// away from zero). Both overloads return the number of outputs written to y; size y with
// outputCount() (or flushCount()) first. Errors throw std::invalid_argument (bad arguments),
// std::logic_error (input after flush(); call reset() to start a new stream) or
// std::length_error (a call that would give more than INT_MAX outputs, e.g. 3,000,000 samples
// at a rate of 0.001: nothing is written and the state is unchanged; use shorter blocks).
class Resampler
{
public:
    explicit Resampler(double ConversionRate, int Order = 2);

    int resample(const double* x, double* y, int InputLength);
    int resample(const int* x, int* y, int InputLength);
    int flush(double* y);
    int flush(int* y);

    int outputCount(int InputLength) const;  // outputs the next resample() call will write
    int flushCount() const;                  // outputs flush() will write
    int totalCount(int InputLength) const;   // outputs of a complete conversion (all resample()
                                             // calls + flush()) of a stream of InputLength samples
    void reset();                            // start a new stream (same rate and order)

    double conversionRate() const { return rate; }
    int order() const { return ord; }

private:
    double rate;
    int ord;
    long long received;   // input samples received so far
    long long next;       // index of the next output
    double first;         // x[0]
    double hist[3];       // the last three input samples (hist[2] the latest)
    bool finished;

    double time(long long m) const;       // t_m (time rule above)
    long long base(long long m) const;    // index k of the interpolation (see above)
    long long highest(long long m) const; // last input sample needed by output m
    long long countUntil(long long available) const;
    long long lastOutputIndex(long long n) const;  // last output M of a stream of n samples
    double value(long long m, const double* x, long long blockStart, long long blockLength) const;
    double sample(long long j, const double* x, long long blockStart, long long blockLength) const;
    void remember(const double* x, long long blockLength);
};

#endif // !defined(RESAMPLER_H_)
