// A filter for moving averaging, median, trimmed mean, weighted sum of order statistics
// ('wmedian'), and max/min filtering

/*
% Revision History:
%   2008: First release
%   2023: Renamed from deprecated version TrimmedFilter.cpp
%   2026-12-24: Arguments validated before dispatch (window length, mode, alpha for 'trmean'
%       and 'wmedian', weights and their number for 'wmedian', null pointers), as the MATLAB
%       and Python trimmed_filter; 'wmedian' is the weighted sum of order statistics.
%   2026 (v5.1.0): NaN samples sort last, as in the MATLAB and Python trimmed_filter (list.cpp);
%       the unknown-mode message names the modes of the function that was called (the value
%       modes for trimmed_filter, the index modes for trimmed_filter_max_min_indexes).
%
% Reza Sameni, 2008-2026 The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

*/

#include <stdio.h>
#include <string.h>
#include <fstream>
#include <iostream>
#include <cstdlib>

using namespace std;

#include "list.h"
#include "trimmed_filter.h"

/////////////////////
const char* trimmed_filter_error_message(int status)
{
	switch (status)
	{
		case TRIMMED_FILTER_OK: return "No error.";
		case TRIMMED_FILTER_UNKNOWN_MODE: return "Invalid mode. Available modes: 'mean', 'median', 'trmean', 'wmedian', 'max', 'min' (trimmed_filter); 'max_index', 'min_index' (trimmed_filter_max_min_indexes and the MEX gateway only).";
		case TRIMMED_FILTER_BAD_WINDOW: return "The window length must be at least 1 and at most the input vector length.";
		case TRIMMED_FILTER_BAD_ALPHA: return "alpha must be a non-negative integer (a count of samples) smaller than half the window length.";
		case TRIMMED_FILTER_BAD_WEIGHTS: return "The wmedian mode needs the weights of the sorted window samples (wlen values).";
		case TRIMMED_FILTER_NULL_POINTER: return "Null input, output or mode.";
		default: return "Unknown status.";
	}
}

static bool is_mode(const char* type)
{
	static const char* modes[] = {"mean", "median", "trmean", "wmedian", "max", "min"};
	for (const char* m : modes)
		if (!strcmp(type, m))
			return true;
	return false;
}

/////////////////////
int trimmed_filter(const double *arr, double *output, int n, const char* type, int w, int alpha, const double* h, int hlen)
{
	int i;

	// Validation before dispatch, in the order of the MATLAB and Python trimmed_filter
	if (!arr || !output || !type)
		return TRIMMED_FILTER_NULL_POINTER;
	if (w < 1 || w > n)
		return TRIMMED_FILTER_BAD_WINDOW;
	if (!is_mode(type))
		return TRIMMED_FILTER_UNKNOWN_MODE;
	const bool trimmed = !strcmp(type, "trmean") || !strcmp(type, "wmedian");
	if (trimmed && (alpha < 0 || 2 * alpha >= w))
		return TRIMMED_FILTER_BAD_ALPHA;
	if (!strcmp(type, "wmedian") && (!h || hlen < w - alpha))
		return TRIMMED_FILTER_BAD_WEIGHTS;


    // Moving average filter
	if(!strcmp(type,"mean"))
	{
		double temp;
		int n1,n2,i,j;
		for (i=0;i<w/2;i++)
		{
			temp = 0;
            n1 = 0;
			n2 = (i < n-w/2) ? i+(w+1)/2:n;
			for(j=n1;j<n2;j++)
				temp += arr[j];
			output[i] = temp/(n2-n1);
		}
		for (i=w/2;i<n-w/2;i++)
		{
			temp = 0;
			n1 = i-w/2;
			n2 = i+(w+1)/2;
			for(j=n1;j<n2;j++)
				temp += arr[j];
			output[i] = temp/(n2-n1);
		}
		for (i=n-w/2;i<n;i++)
		{
			temp = 0;
			n1 = i-w/2;
			n2 = n;
			for(j=n1;j<n2;j++)
				temp += arr[j];
			output[i] = temp/(n2-n1);
		}
	}
    // Median filter
	else if(!strcmp(type,"median"))
	{
		list lst(w);
		lst.initialize(arr[0]);
		if(w%2==0)
		{
			for(i = 0 ; i < (w-1)/2 ; i++)
			{
				lst.insert(arr[i]);
			}
			for(i = 0 ; i < n-(w-1)/2 ; i++)
			{
				lst.insert(arr[i+(w-1)/2]);
				output[i] = lst.median_even();
			}
			for(i = n-(w-1)/2 ; i < n ; i++)
			{
				lst.insert(arr[n-1]);
				output[i] = lst.median_even();
			}
		}
		else
		{
			for(i=0;i<(w-1)/2;i++)
			{
				lst.insert(arr[i]);
			}
			for(i=0;i<n-(w-1)/2;i++)
			{
				lst.insert(arr[i+(w-1)/2]);
				output[i] = lst.median_odd();
			}
			for(i=n-(w-1)/2;i<n;i++)
			{
				lst.insert(arr[n-1]);
				output[i] = lst.median_odd();
			}
		}
	}
    // Trimmed-mean filter
	else if(!strcmp(type,"trmean"))
	{
		list lst(w);
		lst.initialize(arr[0]);
		for(i=0;i < (w-1)/2;i++)
		{
			lst.insert(arr[i]);
		}
		for(i=0;i<n-(w-1)/2;i++)
		{
			lst.insert(arr[i+(w-1)/2]);
			output[i] = lst.mean(alpha);
		}
		for(i=n-(w-1)/2;i<n;i++)
		{
			lst.insert(arr[n-1]);
			output[i] = lst.mean(alpha);
		}
	}
    // Weighted sum of order statistics ('wmedian', an L-filter)
	else if(!strcmp(type,"wmedian"))
	{
		list lst(w);
		lst.initialize(arr[0]);
        for(i=0;i < (w-1)/2;i++)
        {
            lst.insert(arr[i]);
        }
        for(i=0;i<n-(w-1)/2;i++)
        {
            lst.insert(arr[i+(w-1)/2]);
            output[i] = lst.wmedian(h,hlen,alpha);
        }
        for(i=n-(w-1)/2;i<n;i++)
        {
            lst.insert(arr[n-1]);
            output[i] = lst.wmedian(h,hlen,alpha);
        }
    }
    // local max finder
	else if(!strcmp(type,"max"))
	{
		list lst(w);
		lst.initialize(arr[0]);
        for(i=0 ; i < (w-1)/2 ; i++)
        {
            lst.insert(arr[i]);
        }
        for(i = 0 ; i < n-(w-1)/2 ; i++)
        {
            lst.insert(arr[i+(w-1)/2]);
            output[i] = lst.max();
        }
        for(i = n-(w-1)/2 ; i < n ; i++)
        {
            lst.insert(arr[n-1]);
            output[i] = lst.max();
        }
    }
    // local min finder
	else if(!strcmp(type,"min"))
	{
		list lst(w);
		lst.initialize(arr[0]);
        for(i = 0 ; i < (w-1)/2 ; i++)
        {
            lst.insert(arr[i]);
        }
        for(i = 0 ; i < n-(w-1)/2 ; i++)
        {
            lst.insert(arr[i+(w-1)/2]);
            output[i] = lst.min();
        }
        for(i = n-(w-1)/2 ; i < n ; i++)
        {
            lst.insert(arr[n-1]);
            output[i] = lst.min();
        }
    }
    else
    {
        return TRIMMED_FILTER_UNKNOWN_MODE;
    }

	return TRIMMED_FILTER_OK;
}

/////////////////////
int trimmed_filter_max_min_indexes(const double *arr, int *output, int n, const char* type, int w)
{
	int i;

	if (!arr || !output || !type)
		return TRIMMED_FILTER_NULL_POINTER;
	if (w < 1 || w > n)
		return TRIMMED_FILTER_BAD_WINDOW;
	if (strcmp(type, "max_index") && strcmp(type, "min_index"))
		return TRIMMED_FILTER_UNKNOWN_MODE;


    // local max finder
	if(!strcmp(type,"max_index"))
	{
		list lst(w);
		lst.initialize(arr[0]);
        for(i=0 ; i < (w-1)/2 ; i++)
        {
            lst.insert(arr[i], i);
        }
        for(i = 0 ; i < n-(w-1)/2 ; i++)
        {
            lst.insert(arr[i+(w-1)/2], i+(w-1)/2);
            output[i] = lst.max_index();
        }
        for(i = n-(w-1)/2 ; i < n ; i++)
        {
            lst.insert(arr[n-1], n-1);
            output[i] = lst.max_index();
        }
    }
    // local min finder
	else if(!strcmp(type,"min_index"))
	{
		list lst(w);
		lst.initialize(arr[0]);
        for(i = 0 ; i < (w-1)/2 ; i++)
        {
            lst.insert(arr[i], i);
        }
        for(i = 0 ; i < n-(w-1)/2 ; i++)
        {
            lst.insert(arr[i+(w-1)/2], i+(w-1)/2);
            output[i] = lst.min_index();
        }
        for(i = n-(w-1)/2 ; i < n ; i++)
        {
            lst.insert(arr[n-1], n-1);
            output[i] = lst.min_index();
        }
    }
    else
    {
        return TRIMMED_FILTER_UNKNOWN_MODE;
    }

	return TRIMMED_FILTER_OK;
}
