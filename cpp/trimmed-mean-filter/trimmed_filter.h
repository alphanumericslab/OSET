#ifndef _TRIMMED_FILTER_H_
#define _TRIMMED_FILTER_H_
// Sliding-window mean, median, trimmed-mean, weighted sum of order statistics ('wmedian'), max
// and min filters (the same results as trimmed_filter of the OSET MATLAB and Python toolboxes)

/*
% Revision History:
%   2008: First release
%   2023: Renamed from deprecated version TrimmedFilter.cpp
%   2026-12-24: Arguments validated before filtering (status codes below); the number of
%       weights (hlen) is passed with the weights.
%
% Reza Sameni, 2008-2026 The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

*/

// Status codes returned by trimmed_filter and trimmed_filter_max_min_indexes (the output is
// not touched unless the status is TRIMMED_FILTER_OK)
enum
{
    TRIMMED_FILTER_OK = 0,
    TRIMMED_FILTER_UNKNOWN_MODE = 1,     // mode not one of the listed ones
    TRIMMED_FILTER_BAD_WINDOW = 2,       // w < 1 or w > n
    TRIMMED_FILTER_BAD_ALPHA = 3,        // 'trmean'/'wmedian': alpha < 0 or 2 * alpha >= w
    TRIMMED_FILTER_BAD_WEIGHTS = 4,      // 'wmedian': no weights or fewer than w - alpha (hlen)
    TRIMMED_FILTER_NULL_POINTER = 5      // null input, output or mode
};

// Filters arr (n samples) into output (n samples) with a window of w samples:
//   'mean', 'median', 'trmean' (mean of the sorted window s[alpha .. w-alpha-1]),
//   'wmedian' (the weighted sum of order statistics sum_k h[k] s[k], k = alpha .. w-alpha-1;
//              h holds hlen >= w - alpha weights, w expected), 'max', 'min'.
// alpha is used (and validated: 0 <= alpha, 2 * alpha < w) by 'trmean' and 'wmedian' only.
int trimmed_filter(const double *arr, double *output, int n, const char* type, int w, int alpha = 0,
                   const double* h = 0, int hlen = 0);
// 'max_index', 'min_index': the (0-based) index of the local maximum/minimum
int trimmed_filter_max_min_indexes(const double *arr, int *output, int n, const char* type, int w);
// A message for a status code
const char* trimmed_filter_error_message(int status);

#endif /*_TRIMMED_FILTER_H_*/
