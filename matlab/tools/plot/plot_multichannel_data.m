function plot_multichannel_data(data, L, varargin)
% plot_multichannel_data - Plot multichannel signals in several panels and figures.
%
%   Plots each channel of a multichannel recording (e.g. multilead ECG,
%   EEG or the outputs of a source separation) in its own panel, stacked
%   vertically, L panels per figure; a new figure is opened every L
%   channels. The panels are labelled with the channel numbers and share
%   the time axis, the title is shown above the first panel of each figure
%   and the time label under the last panel of each figure. Each figure is
%   14 in wide and 1.3 in tall per panel (plus 1 in for the title and the
%   time label).
%
% Syntax:
%   plot_multichannel_data(data, L, color, fs)
%   plot_multichannel_data(data, L, color, fs, title)
%   plot_multichannel_data(data, L, color, fs, title, time_window)
%
% Inputs:
%   data: Multichannel signal (channels x samples). A matrix with more rows
%       than columns is transposed, so the channels are always along the
%       shorter dimension. Any amplitude unit (plotted as given; the y-axes carry no unit).
%   L: Number of panels per figure.
%   color: Line color or style of the plots ('b', 'r', 'k', 'r--', ...);
%       [] for the default 'b'.
%   fs: Sampling frequency (Hz; required, positive): the time axis is in
%       seconds. No default (give fs = 1 for a time axis in samples).
%   title (optional): Title shown on each figure. Default: '' (no title).
%   time_window (optional): [t1, t2] (s, t1 < t2): only the samples with
%       t1 <= t <= t2 are plotted, t = 0 at the first sample, so short
%       windows of long records stay readable. Default: the whole record.
%   Empty color, title and time_window ([]) take their default values.
%
% Outputs:
%   None. ceil(channels/L) new figures are created.
%
% Notes:
%   The time label and the time tick labels are placed on the last panel
%   of each figure.
%
% Example:
%   % 12-lead ECG at 500 Hz, six leads per figure (two figures), the
%   % first 5 s only
%   plot_multichannel_data(ecg, 6, 'k', 500, 'Record 100', [0 5]);
%
% Revision History:
%   2008: First release
%   2018: Added title and sampling frequency inputs
%   2023: Renamed from deprecated version PlotECG
%   2026: fs is required (it defaulted to 1, a time axis in samples
%       labelled 'index'); the time axis is always in seconds.
%   2026: Figures 14 in wide with 1.3 in per panel (they used the default
%       figure size), panels share the time axis, optional time window
%       time_window = [t1, t2] in seconds; the time label is on the last
%       panel of every figure (the last figure had none when the number of
%       channels was not a multiple of L)
%
% Authors:
%   Reza Sameni, 2008-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET


fig_width_in = 14; % figure width (inches)
panel_height_in = 1.3; % height of each panel (inches)
margin_height_in = 1; % extra height for the title and the time label (inches)

% Optional inputs; empty inputs take the defaults
if nargin > 2 && ~isempty(varargin{1})
    color = varargin{1};
else
    color = 'b';
end

if nargin < 4 || isempty(varargin{2})
    error('plot_multichannel_data:fs', 'fs (the sampling frequency, in Hz) is required');
end
fs = varargin{2};
if ~(isnumeric(fs) && isscalar(fs) && isfinite(fs) && fs > 0)
    error('plot_multichannel_data:fs', 'fs must be a positive finite scalar (Hz)');
end
lbl = 'Time (s)';

if nargin > 4 && ~isempty(varargin{3})
    ttl = varargin{3};
else
    ttl = '';
end

% Channels along the shorter dimension
if size(data, 1) > size(data, 2)
    data = data';
end

L1 = size(data, 1);
L2 = size(data, 2);

t = (0:L2-1) / fs;

% Optional time window (s)
if nargin > 5 && ~isempty(varargin{4})
    tw = double(varargin{4}(:)');
    if numel(tw) ~= 2 || ~all(isfinite(tw)) || tw(1) >= tw(2)
        error('plot_multichannel_data:time_window', 'time_window must be [t1, t2] in seconds with t1 < t2');
    end
    keep = t >= tw(1) & t <= tw(2);
    if ~any(keep)
        error('plot_multichannel_data:time_window', 'time_window contains no sample of the record');
    end
    t = t(keep);
    data = data(:, keep);
end

% One panel per channel; a new figure every L channels, with the title on
% its first panel and the time label on its last panel
for i = 1:L1
    k = mod(i-1, L) + 1; % panel index in the current figure
    if k == 1
        h = figure('Units', 'inches');
        pos = get(h, 'Position');
        set(h, 'Position', [pos(1), pos(2), fig_width_in, panel_height_in * L + margin_height_in]);
        axs = gobjects(0);
    end
    axs(end+1) = subplot(L, 1, k); %#ok<AGROW>
    plot(t, data(i, :), color);
    if numel(t) > 1, xlim([t(1), t(end)]); end
    ylabel(num2str(i));
    grid on;
    if k == 1
        title(ttl);
    end
    if k == L || i == L1
        xlabel(lbl);
        linkaxes(axs, 'x');
    else
        set(gca, 'XTickLabel', []);
    end
end
