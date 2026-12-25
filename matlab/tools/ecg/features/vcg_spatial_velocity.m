function sv = vcg_spatial_velocity(vcg, fs, opts)
% vcg_spatial_velocity - Spatial velocity of a VCG loop at every sample (amplitude unit per second).
%
%   The spatial velocity is the speed at which the tip of the cardiac vector
%   moves along the VCG loop: high during the fast ventricular depolarization
%   (QRS), low on the slow repolarization (T) and the isoelectric segments,
%   which makes it a marker of the QRS onset and offset. At every sample
%   the derivative of each lead is the central difference (one-sided at the
%   two ends, as numpy.gradient) times fs.
%     'euclidean' (default): the length of the derivative vector,
%         ((dX/dt)^2 + (dY/dt)^2 + (dZ/dt)^2)^(1/2);
%     'sum_abs': 'An equally useful function can be derived as
%         |dx|+|dy|+|dz|, where dx is the amplitude difference between 2
%         consecutive samples in lead x, etc, which is a spatial velocity
%         function' (Kligfield et al. 2007, p. 6 of the PDF), per second.
%   The mean over a window is vcg_mean_spatial_velocity.
%
% Syntax:
%   sv = vcg_spatial_velocity(vcg, fs)
%   sv = vcg_spatial_velocity(vcg, fs, Name=Value)
%
% Inputs:
%   vcg: Leads x samples (3 x n, or k x n for any k leads; a vector is one
%     lead), at least 2 samples.
%   fs: Sampling frequency (Hz).
%   Name-Value options:
%   norm: 'euclidean' (default) or 'sum_abs'.
%
% Outputs:
%   sv: 1 x n spatial velocity, in the amplitude unit of vcg per second.
%
% Example:
%   % Spatial velocity of an average-beat VCG in mV, and its peak in the QRS
%   sv = vcg_spatial_velocity(vcg, fs);       % mV/s
%   sv_qrs_max = max(sv(qrs_on:qrs_off));
%
% References:
%   P. Kligfield, L.S. Gettes, J.J. Bailey, et al., Recommendations for the
%   standardization and interpretation of the electrocardiogram, part I: the
%   electrocardiogram and its technology. A scientific statement from the
%   AHA, ACCF and HRS, Circulation 2007;115(10):1306-1324,
%   doi:10.1161/CIRCULATIONAHA.106.180200 (p. 6 of the PDF: the spatial
%   velocity |dx| + |dy| + |dz|).
%   Related: the spatial-velocity QRS detection of ecg_delineate_avg_beat (not
%   derived).
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project), kept in
%       sync with it
%   2026: Any vector (row or column) is one lead in both languages: a k x 1 array is one lead of k samples
%       (Python read it as k leads of one sample); matrices stay leads x samples
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    vcg {mustBeNumeric}
    fs (1,1) double {mustBePositive}
    opts.norm {mustBeTextScalar} = 'euclidean'
end
norm_type = char(opts.norm);
if ~any(strcmp(char(norm_type), {'euclidean', 'sum_abs'}))
    error('vcg_spatial_velocity:norm', 'unknown norm ''%s'' (euclidean, sum_abs)', char(norm_type));
end
vcg = double(vcg);
% A vector is one lead: a row of samples.
if isvector(vcg)
    vcg = vcg(:).';
end
n = size(vcg, 2);
if n < 2
    error('vcg_spatial_velocity:short', 'a spatial velocity needs at least 2 samples');
end
% Central differences (one-sided at the ends) are per sample; times fs gives per second.
sv = vcg_step_norm(np_gradient(vcg, 2) * double(fs), norm_type);
end
