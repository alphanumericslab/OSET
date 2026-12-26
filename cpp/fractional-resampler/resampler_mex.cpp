// resampler_mex.cpp: MATLAB mexFunction interface for the Resampler class

/*
% y = resampler_mex(x, conversionRate, order)
%
% One-shot fractional-rate conversion of the vector x (see resampler.h): output m is the
% Lagrange interpolation (order 2, 3 or 4 samples) of x at the input time m * conversionRate
% (in input sampling periods, the first sample at time 0), conversionRate = Fs(in)/Fs(out) > 0.
% Samples before the first and after the last one take their values. y holds the outputs m
% with m * conversionRate <= numel(x) - 1, a product within round-off (relative 4 * eps) of an
% integer being taken as that integer (resampler.h, time rule): floor((numel(x) - 1) /
% conversionRate) + 1 samples in exact arithmetic (use numel(y), not this formula, which can
% be one short when evaluated in floating point; none for an empty x), all computed, with the
% orientation of x (a row for a scalar or an empty x); a double x gives a double y, an int32 x
% an int32 y (rounded to the nearest integer). A conversionRate of 1 returns x.
%
% Revision History:
%   2012: First release
%   2023: Renamed from deprecated version Resampler.cpp
%   2026-12-24: The output has the valid count only (formerly ceil(N / conversionRate) slots,
%       some never written and returned as zeros); inputs validated (real double or int32
%       vector, positive finite rate, order 2, 3 or 4); int32 input; orientation of x kept.
%   2026 (v5.1.0): The output is sized with Resampler::totalCount (one definition of the last
%       output; more than 2^31 - 1 output samples is an error, formerly an overflow of the
%       count); the documented count no longer relies on the floating-point formula.
%
% Reza Sameni, 2012-2026 The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET
*/

#include <cmath>
#include <exception>
#include <vector>
#include "mex.h"
#include "resampler.h"

static const char* USAGE = "Usage: y = resampler_mex(x, conversionRate, order)";

static bool isRealScalar(const mxArray* a)
{
    return mxIsNumeric(a) && !mxIsComplex(a) && !mxIsSparse(a) && mxGetNumberOfElements(a) == 1;
}

void mexFunction(int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[])
{
    if (nrhs != 3 || nlhs > 1)
        mexErrMsgIdAndTxt("resampler_mex:usage", USAGE);

    const mxArray* xa = prhs[0];
    const bool isInt = mxIsInt32(xa);
    if ((!mxIsDouble(xa) && !isInt) || mxIsComplex(xa) || mxIsSparse(xa))
        mexErrMsgIdAndTxt("resampler_mex:invalidInput", "x must be a real, full double or int32 vector.");
    const size_t rows = mxGetM(xa), cols = mxGetN(xa);
    if (mxGetNumberOfDimensions(xa) != 2 || (rows > 1 && cols > 1))
        mexErrMsgIdAndTxt("resampler_mex:invalidInput", "x must be a vector.");
    const size_t len = mxGetNumberOfElements(xa);
    if (len > 2147483647u)
        mexErrMsgIdAndTxt("resampler_mex:invalidInput", "x is too long.");

    if (!isRealScalar(prhs[1]))
        mexErrMsgIdAndTxt("resampler_mex:invalidRate", "conversionRate must be a real scalar.");
    const double rate = mxGetScalar(prhs[1]);
    if (!std::isfinite(rate) || rate <= 0)
        mexErrMsgIdAndTxt("resampler_mex:invalidRate", "conversionRate (Fs(in)/Fs(out)) must be positive and finite.");

    if (!isRealScalar(prhs[2]))
        mexErrMsgIdAndTxt("resampler_mex:invalidOrder", "order must be 2, 3 or 4.");
    const double orderValue = mxGetScalar(prhs[2]);
    if (orderValue != 2 && orderValue != 3 && orderValue != 4)
        mexErrMsgIdAndTxt("resampler_mex:invalidOrder", "order must be 2, 3 or 4.");

    const int n = static_cast<int>(len);
    const bool column = rows > 1;  // a column vector gives a column; otherwise a row
    try
    {
        Resampler resampler(rate, static_cast<int>(orderValue));
        // totalCount throws std::length_error for more than INT_MAX outputs (reported below)
        const int total = resampler.totalCount(n);
        if (isInt)
        {
            const int* x = static_cast<const int*>(mxGetData(xa));
            std::vector<int> y(static_cast<size_t>(total));
            int written = resampler.resample(x, y.data(), n);
            written += resampler.flush(y.data() + written);
            plhs[0] = mxCreateNumericMatrix(column ? written : 1, column ? 1 : written, mxINT32_CLASS, mxREAL);
            int* out = static_cast<int*>(mxGetData(plhs[0]));
            for (int i = 0; i < written; i++)
                out[i] = y[static_cast<size_t>(i)];
        }
        else
        {
            const double* x = static_cast<const double*>(mxGetData(xa));
            std::vector<double> y(static_cast<size_t>(total));
            int written = resampler.resample(x, y.data(), n);
            written += resampler.flush(y.data() + written);
            plhs[0] = mxCreateDoubleMatrix(column ? written : 1, column ? 1 : written, mxREAL);
            double* out = static_cast<double*>(mxGetData(plhs[0]));
            for (int i = 0; i < written; i++)
                out[i] = y[static_cast<size_t>(i)];
        }
    }
    catch (const std::exception& e)
    {
        mexErrMsgIdAndTxt("resampler_mex:failed", "%s", e.what());
    }
}
