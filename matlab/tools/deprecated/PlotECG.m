function PlotECG(data, L, varargin)
% PlotECG - Deprecated: use plot_multichannel_data instead.
%
%   PlotECG(data, L, color, fs, title): without fs, the legacy time axis in
%   samples (fs = 1 is passed; the axis is labelled samples).
%
% Revision History:
%   2026: Passes fs = 1 when fs is not given (plot_multichannel_data now
%       requires fs).
%   2026: Without fs the time axis is labelled 'samples' (it read 'time(s)'
%       for an axis in samples).
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('PlotECG has been deprecated. Use plot_multichannel_data instead.');
args = [varargin, cell(1, max(0, 2 - numel(varargin)))];
in_samples = isempty(args{2});
if in_samples
    args{2} = 1; % legacy: time axis in samples
end
figs_before = findall(groot, 'Type', 'figure');
plot_multichannel_data(data, L, args{:});
if in_samples
    % The axis counts samples (fs = 1): label it so on the figures just drawn
    new_figs = setdiff(findall(groot, 'Type', 'figure'), figs_before);
    for ax = findall(new_figs, 'Type', 'axes')'
        if any(strcmp(ax.XLabel.String, {'time(s)', 'Time (s)'}))
            xlabel(ax, 'samples');
        end
    end
end
