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
// Samples before the start of the stream take the value x[0]. resample() emits, in order,
// every output whose samples have all arrived (so an output can wait for the next block);
// flush() ends the stream: it emits the remaining outputs with t_m <= N - 1 (N: total input
// length), samples after the end taking the value x[N - 1]. A complete conversion therefore
// returns floor((N - 1) / ConversionRate) + 1 outputs, identical whatever the block lengths.
// At an integer t_m the output is x[t_m] exactly (so a rate of 1 returns the input).
// State carried between blocks: the number of inputs received, the next output index, x[0]
// and the last three input samples.
// The int overload interpolates in double precision and rounds to the nearest integer (halves
// away from zero). Both overloads return the number of outputs written to y; size y with
// outputCount() (or flushCount()) first. Errors throw std::invalid_argument (bad arguments)
// or std::logic_error (input after flush(); call reset() to start a new stream).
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

    long long base(long long m) const;    // index k of the interpolation (see above)
    long long highest(long long m) const; // last input sample needed by output m
    long long countUntil(long long available) const;
    double value(long long m, const double* x, long long blockStart, long long blockLength) const;
    double sample(long long j, const double* x, long long blockStart, long long blockLength) const;
    void remember(const double* x, long long blockLength);
};

#endif // !defined(RESAMPLER_H_)
