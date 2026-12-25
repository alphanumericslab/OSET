function [h, A, S_mean, S_median, S_max, S_min, S_max_min_avg] = SpatioTemporalInnovationsFilterDesigner(template_records, varargin)
% SpatioTemporalInnovationsFilterDesigner - Deprecated: use spatio_temp_innovs_flt_designer instead.
%
%   Keeps the legacy plot axis: with plot_results and no params.fs, the
%   plots assume fs = 1 Hz (with the legacy warning).
%
% Revision History:
%   2026: Sets params.fs = 1 when plot_results is given without fs
%       (spatio_temp_innovs_flt_designer now requires fs for the plots).
%       Outputs unchanged.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('SpatioTemporalInnovationsFilterDesigner has been deprecated. Use spatio_temp_innovs_flt_designer instead.');
if ~isempty(varargin) && isstruct(varargin{1}) && isfield(varargin{1}, 'plot_results') ...
        && varargin{1}.plot_results && ~isfield(varargin{1}, 'fs')
    warning('Sampling frequency not provided. Assuming fs = 1(Hz) by default in the plots.');
    varargin{1}.fs = 1; % the legacy plot axis
end
[h, A, S_mean, S_median, S_max, S_min, S_max_min_avg] = spatio_temp_innovs_flt_designer(template_records, varargin{:});
