function [y_med, y_mean] = ecg_den_wavelet(x, varargin)
% ecg_den_wavelet - A wavelet-based ECG denoiser using majority voting or
%   averaging between multiple wavelet denoising configurations.
%
%   Each channel is denoised by wavelet shrinkage (wden): the signal is
%   decomposed by the discrete wavelet transform, the detail coefficients
%   are thresholded (threshold rule TPTR, soft or hard thresholding SORH,
%   noise level rescaling SCAL) and the signal is reconstructed. The
%   result of a single configuration depends on the wavelet and on the
%   decomposition depth, and each choice favors some ECG waves (sharp QRS
%   complexes versus smooth P and T waves). The function therefore runs
%   every combination of the given rules, levels and wavelets and combines
%   the outputs sample by sample: the median (a robust "majority vote"
%   that rejects outlying configurations) and the mean.
%
% Syntax:
%   [y_med, y_mean] = ecg_den_wavelet(x)
%   [y_med, y_mean] = ecg_den_wavelet(x, params)
%
% Inputs:
%   x: Matrix of input ECG data (channels x samples; any amplitude unit).
%   params: Struct of denoising parameters (optional; missing fields take
%       the defaults; see wden for the options):
%       - TPTR: Cell array of threshold selection rules (default: {'rigrsure'})
%       - SORH: Cell array of soft ('s') or hard ('h') thresholding (default: {'s'})
%       - SCAL: Cell array of threshold rescaling modes (default: {'sln'},
%         rescaling by a noise level estimated at the first level)
%       - WLEVELS: Vector of wavelet decomposition levels (default: [5, 7, 9])
%       - WNAME: Cell array of wavelet names (default: {'coif2', 'coif3',
%         'coif4', 'coif5', 'sym5', 'sym6', 'sym7', 'sym8', 'db2'})
%
% Outputs:
%   y_med: Denoised ECG (channels x samples; units of x), the sample-wise median of the
%       wavelet denoising outputs.
%   y_mean: Denoised ECG (channels x samples; units of x), the sample-wise mean of the
%       wavelet denoising outputs.
%
% Requirements:
%   Wavelet Toolbox (wden)
%
% Notes:
%   - The default setting runs 27 configurations (3 levels x 9 wavelets)
%     per channel; the decomposition levels should be supported by the
%     signal length.
%
% Example:
%   % Default configurations, then hard thresholding with two wavelets only:
%   y = ecg_den_wavelet(ecg_noisy);
%   params = struct('SORH', {{'h'}}, 'WNAME', {{'sym8', 'coif4'}});
%   y_hard = ecg_den_wavelet(ecg_noisy, params);
%
% References:
%   The default parameters were found to outperform other wavelet
%   configurations over multiple ECG datasets. Read more:
%   Sameni, R. (2017). Online filtering using piecewise smoothness priors:
%   Application to normal and abnormal electrocardiogram denoising. Signal
%   Processing, 133, 52-63. https://doi.org/10.1016/j.sigpro.2016.10.019
%
% Revision History:
%   2023: First release
%   2026: The output buffer uses the number of samples (it used length(x),
%       which failed with more channels than samples)
%
% Authors:
%   Reza Sameni, 2023
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Default parameter values (the alternatives that wden accepts are listed
% in the end-of-line comments)
TPTR = {'rigrsure'}; % {'rigrsure', 'heursure', 'sqtwolog', 'minimaxi'};
SORH = {'s'}; % {'s', 'h'};
SCAL = {'sln'}; % {'one', 'sln', 'mln'};
WLEVELS = [5, 7, 9]; % 1:10
WNAME = {'coif2', 'coif3', 'coif4', 'coif5', 'sym5', 'sym6', 'sym7', 'sym8', 'db2'}; % {'haar', 'db2', 'db3' ,'db4', 'db5', 'db6', 'db7', 'db8', 'db9', 'db10', 'db12', 'db16', 'coif1', 'coif2', 'coif3', 'coif4', 'coif5', 'sym2', 'sym3', 'sym4', 'sym5', 'sym6', 'sym7', 'sym8', 'bior1.5', 'bior2.6', 'bior2.8', 'bior5.5', 'bior6.8'};

% Check if denoising parameters are provided in varargin
if nargin > 1 && ~isempty(varargin{1})
    params = varargin{1};
    if isfield(params, 'TPTR')
        TPTR = params.TPTR;
    end
    if isfield(params, 'SORH')
        SORH = params.SORH;
    end
    if isfield(params, 'SCAL')
        SCAL = params.SCAL;
    end
    if isfield(params, 'WLEVELS')
        WLEVELS = params.WLEVELS;
    end
    if isfield(params, 'WNAME')
        WNAME = params.WNAME;
    end
end

y_med = zeros(size(x));
y_mean = zeros(size(x));

% Loop over all channels
for ch = 1 : size(x, 1)
    % Create a matrix to store wavelet denoising outputs for all configurations
    x_filtered_wavelet = zeros(length(TPTR), length(SORH), length(SCAL), length(WLEVELS), length(WNAME), size(x, 2));

    % Loop through all denoising configurations
    for tptr = 1 : length(TPTR)
        for sorh = 1 : length(SORH)
            for scal = 1 : length(SCAL)
                for wlevel = 1 : length(WLEVELS)
                    for wname = 1 : length(WNAME)
                        % Apply wavelet denoising to the input signal
                        x_filtered_wavelet(tptr, sorh, scal, wlevel, wname, :) = wden(x(ch, :), TPTR{tptr}, SORH{sorh}, SCAL{scal}, WLEVELS(wlevel), WNAME{wname});
                    end
                end
            end
        end
    end

    % Stack the outputs (configurations x samples) and combine them sample
    % by sample
    x_filtered_wavelet_stacked = reshape(x_filtered_wavelet, [], size(x, 2));

    % Calculate the median and mean of the stacked denoising outputs
    y_med(ch, :) = median(x_filtered_wavelet_stacked, 1, 'omitnan');
    y_mean(ch, :) = mean(x_filtered_wavelet_stacked, 1, 'omitnan');
end
