function K = phase2kernel(phase, num_bins, sigma)
% phase2kernel - Circular kernel representation of a phase time series over uniform phase bins.
%
%   Represents the phase of each sample (e.g. the cardiac phase from
%   phase_calculator) by a column of weights over num_bins uniformly spaced
%   phase bins centered at -pi, -pi + 2*pi/num_bins, ..., pi - 2*pi/num_bins.
%   Each weight is a Gaussian function of the circular distance between the
%   sample phase and the bin center, so phases near -pi and pi are treated as
%   neighbors and every column is centered at the phase of its sample. The
%   matrix is a soft (sigma > 0) or hard (sigma = 0) phase-bin assignment,
%   usable to pool samples of different beats by phase, e.g. for phase-domain
%   beat averaging or as a phase-domain regression basis.
%
% Syntax:
%   K = phase2kernel(phase, num_bins, sigma)
%
% Inputs:
%   phase: Vector of phase values in radians (any orientation). Phase is
%       treated as a circular variable with period 2*pi and wrapped to
%       [-pi, pi).
%   num_bins: Number of uniformly spaced phase bins over [-pi, pi) (positive
%       integer).
%   sigma: Standard deviation of the circular Gaussian kernel in radians
%       (nonnegative scalar). If sigma = 0, each time sample is assigned to its
%       nearest phase bin, resulting in a binary kernel with exactly one
%       nonzero value per column.
%
% Outputs:
%   K: num_bins-by-length(phase) circular kernel matrix (dimensionless
%       weights). Each column corresponds to one time sample and is centered at the phase value
%       of that sample.
%
% Notes:
%   Circular distance is used so that phase values near -pi and pi are
%   treated as neighbors.
%
%   For sigma > 0, the kernel is
%
%       K(m,t) = exp(-d(m,t)^2 / (2*sigma^2)),
%
%   where d(m,t), in [-pi, pi), is the signed circular distance between phase
%   bin m and phase(t). The kernel has a peak value of 1 and is not
%   normalized (neither over bins nor over samples); only the nearest
%   2*pi-image of each phase is used, so it is a close approximation of the
%   wrapped Gaussian when sigma is small compared with pi.
%
%   For sigma = 0, K is a binary matrix with one nonzero entry per column,
%   corresponding to the nearest phase bin (ties go to the lower bin).
%
% Example:
%   % Soft assignment of a 500 Hz ECG phase to 100 bins, 0.05 rad wide kernel
%   phase = phase_calculator(peaks);
%   K = phase2kernel(phase, 100, 0.05);
%   avg_beat = (ecg * K') ./ sum(K, 2)';   % kernel-weighted phase-domain average beat
%
% Revision History:
%   Sep 2026: First release
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Check inputs
if ~isscalar(num_bins) || num_bins < 1 || num_bins ~= round(num_bins)
    error('num_bins must be a positive integer.');
end

if ~isscalar(sigma) || sigma < 0
    error('sigma must be a nonnegative scalar.');
end

% Ensure phase is a row vector
phase = phase(:).';

% Wrap phase to [-pi, pi)
phase = mod(phase + pi, 2*pi) - pi;

% Uniform phase-bin centers over [-pi, pi)
bin_spacing = 2*pi/num_bins;
bin_centers = -pi + (0:num_bins-1).' * bin_spacing;

% Signed circular distance between each phase bin and each time sample, wrapped to [-pi, pi)
delta = mod(bsxfun(@minus, bin_centers, phase) + pi, 2*pi) - pi;

if sigma == 0
    % Hard assignment to the nearest phase bin
    [~, nearest_bin] = min(abs(delta), [], 1);

    K = zeros(num_bins, length(phase));
    K(sub2ind(size(K), nearest_bin, 1:length(phase))) = 1;
else
    % Circular Gaussian kernel
    K = exp(-0.5 * (delta/sigma).^2);
end

end
