function MultiLeadECGPlotterStandardSize(data, ch_names, fs, ref_ch, t1_small, t2_small, Title)
% MultiLeadECGPlotterStandardSize - Deprecated: use ecg_strip_viewer_standard_grid instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('MultiLeadECGPlotterStandardSize has been deprecated. Use ecg_strip_viewer_standard_grid instead.');
ecg_strip_viewer_standard_grid(data, fs, ch_names, ref_ch, t1_small, t2_small, Title);
