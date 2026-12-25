// trimmed_filter_mex.cpp - MEX function wrapper for the trimmed_filter.cpp function (for compiling with MATLAB MEX command and running from MATLAB)

/*
% trimmed_filter - Trimmed filtering function.
%
%   [y] = trimmed_filter(x, mode, wlen, alpha, weights)
%
% Inputs:
%   x: Input signal (real double vector, any orientation; any amplitude unit).
%   mode: String specifying the filter mode.
%         Available modes: 'mean', 'median', 'trmean', 'wmedian', 'max', 'min',
%         'max_index', 'min_index'.
%   wlen: Window length (samples; an integer, 1 <= wlen <= numel(x)).
%   alpha (optional): Number of sorted samples (a count) excluded at each end of the window
%         in 'trmean' and 'wmedian' modes (default 0; a non-negative integer with
%         2*alpha < wlen, an error otherwise; ignored by the other modes).
%   weights (optional): Weights of the sorted window samples, required in 'wmedian' mode
%         (a real double vector of wlen values; weights(alpha+1 : wlen-alpha) are used, so
%         at least wlen-alpha values are required).
%
% Outputs:
%   y: Filtered output with the size of x ('max_index', 'min_index': int32 1-based indexes
%      of the local maxima/minima). 'wmedian' is the weighted sum of order statistics
%      sum_k weights(k) s(k), k = alpha+1 ... wlen-alpha, s the sorted window (an L-filter,
%      not the weighted median defined by sample repetition).
%
% Example:
%   x = [5.7, 7.5, 8, 8, 9, 17, -1, 22, 32, 1.5, 2, 9, -18, 7];
%   wlen = 5;
%   alpha = 2;
%   mode = 'trmean';
%   y = trimmed_filter(x, mode, wlen, alpha);
%
% References:
%   [1] Gonzalo R. Arce (2004). Nonlinear Signal Processing: A Statistical Approach.
%       John Wiley & Sons Inc.
%
% Revision History:
%   2008: First release
%   2023: Renamed from deprecated version TrimmedFilter.cpp
%   2026-12-24: Inputs validated before dispatch, with the errors of the MATLAB and Python
%       trimmed_filter: real double x; integer wlen in [1, numel(x)]; for 'trmean' and
%       'wmedian' a non-negative integer alpha with 2*alpha < wlen; for 'wmedian' a real
%       double weight vector of at least wlen-alpha values (missing weights were read through a
%       null pointer). The output has the size of x (formerly always a column).
%
% Reza Sameni, 2008-2026 The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET
*/

#include <cmath>
#include <cstring>
#include <string>
#include "trimmed_filter.h"
#include "mex.h"

static bool isRealNumericScalar(const mxArray* a)
{
    return mxIsNumeric(a) && !mxIsComplex(a) && !mxIsSparse(a) && mxGetNumberOfElements(a) == 1;
}

void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
    if (nrhs < 3 || nrhs > 5 || nlhs > 1)
    {
        mexErrMsgIdAndTxt("trimmed_filter:usage", "Usage: y = trimmed_filter(x, mode, wlen, alpha, weights)");
    }

    // x: a real, full double vector
    const mxArray* xa = prhs[0];
    if (!mxIsDouble(xa) || mxIsComplex(xa) || mxIsSparse(xa))
    {
        mexErrMsgIdAndTxt("trimmed_filter:invalidInput", "x must be a real, full double vector.");
    }
    if (mxGetNumberOfDimensions(xa) != 2 || (mxGetM(xa) > 1 && mxGetN(xa) > 1))
    {
        mexErrMsgIdAndTxt("trimmed_filter:invalidInput", "x must be a vector.");
    }
    if (mxGetNumberOfElements(xa) > 2147483647u)
    {
        mexErrMsgIdAndTxt("trimmed_filter:invalidInput", "x is too long.");
    }
    const double *x = static_cast<const double*>(mxGetData(xa));
    const int n = static_cast<int>(mxGetNumberOfElements(xa));

    // mode
    if (!mxIsChar(prhs[1]))
    {
        mexErrMsgIdAndTxt("trimmed_filter:invalidMode", "mode must be a character vector.");
    }
    char *type = mxArrayToString(prhs[1]);
    const std::string modeStr(type ? type : "");
    mxFree(type);

    // wlen: an integer in [1, n]
    if (!isRealNumericScalar(prhs[2]))
    {
        mexErrMsgIdAndTxt("trimmed_filter:invalidWindow", "wlen must be a real scalar.");
    }
    const double wv = mxGetScalar(prhs[2]);
    if (!std::isfinite(wv) || wv != std::floor(wv))
    {
        mexErrMsgIdAndTxt("trimmed_filter:invalidWindow", "wlen must be an integer (a number of samples).");
    }
    if (wv < 1)
    {
        mexErrMsgIdAndTxt("trimmed_filter:invalidWindow", "Window length must be greater than 0.");
    }
    if (wv > n)
    {
        mexErrMsgIdAndTxt("trimmed_filter:invalidWindow", "Window length exceeds the input vector length.");
    }
    const int w = static_cast<int>(wv);

    const bool indexMode = modeStr == "max_index" || modeStr == "min_index";
    if (modeStr != "mean" && modeStr != "median" && modeStr != "trmean" && modeStr != "wmedian" &&
        modeStr != "max" && modeStr != "min" && !indexMode)
    {
        mexErrMsgIdAndTxt("trimmed_filter:invalidMode", "Invalid mode. Available modes: 'mean', 'median', 'trmean', 'wmedian', 'max', 'min', 'max_index', 'min_index'");
    }

    // alpha ('trmean', 'wmedian'): a non-negative integer with 2 * alpha < wlen; [] means 0
    int a = 0;
    const bool trimmed = modeStr == "trmean" || modeStr == "wmedian";
    if (trimmed && nrhs >= 4 && !mxIsEmpty(prhs[3]))
    {
        const double av = isRealNumericScalar(prhs[3]) ? mxGetScalar(prhs[3]) : -1;
        if (!std::isfinite(av) || av < 0 || av != std::floor(av))
        {
            mexErrMsgIdAndTxt("trimmed_filter:invalidAlpha", "alpha must be a non-negative integer (a count of samples).");
        }
        if (2 * av >= w)
        {
            mexErrMsgIdAndTxt("trimmed_filter:invalidAlpha", "alpha must be smaller than half the window length.");
        }
        a = static_cast<int>(av);
    }

    // weights ('wmedian'): a real double vector of at least wlen - alpha values
    const double *h = nullptr;
    int hlen = 0;
    if (modeStr == "wmedian")
    {
        if (nrhs >= 5 && !mxIsEmpty(prhs[4]))
        {
            if (!mxIsDouble(prhs[4]) || mxIsComplex(prhs[4]) || mxIsSparse(prhs[4]))
            {
                mexErrMsgIdAndTxt("trimmed_filter:invalidWeights", "weights must be a real, full double vector.");
            }
            h = static_cast<const double*>(mxGetData(prhs[4]));
            hlen = mxGetNumberOfElements(prhs[4]) > 2147483647u ? 2147483647
                                                                : static_cast<int>(mxGetNumberOfElements(prhs[4]));
        }
        if (h == nullptr || hlen < w - a)
        {
            mexErrMsgIdAndTxt("trimmed_filter:invalidWeights", "The wmedian mode needs the weights of the sorted window samples (wlen values).");
        }
    }

    int status;
    if (indexMode)
    {
        mxArray *out = mxCreateNumericMatrix(mxGetM(xa), mxGetN(xa), mxINT32_CLASS, mxREAL);
        int *y = static_cast<int*>(mxGetData(out));
        status = trimmed_filter_max_min_indexes(x, y, n, modeStr.c_str(), w);
        // C indexing (from 0) to MATLAB indexing (from 1)
        if (status == TRIMMED_FILTER_OK)
        {
            for (int i = 0; i < n; i++)
            {
                y[i] += 1;
            }
        }
        plhs[0] = out;
    }
    else
    {
        mxArray *out = mxCreateDoubleMatrix(mxGetM(xa), mxGetN(xa), mxREAL);
        double *y = static_cast<double*>(mxGetData(out));
        status = trimmed_filter(x, y, n, modeStr.c_str(), w, a, h, hlen);
        plhs[0] = out;
    }

    // The gateway checks above make a failure here a bug of the gateway
    if (status != TRIMMED_FILTER_OK)
    {
        mxDestroyArray(plhs[0]);
        plhs[0] = nullptr;
        mexErrMsgIdAndTxt("trimmed_filter:failed", "%s", trimmed_filter_error_message(status));
    }
}
