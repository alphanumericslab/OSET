function x = ECGModel(params, phase)
% ECGModel - Deprecated: use ecg_gen_from_phase instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('ECGModel has been deprecated. Use ecg_gen_from_phase instead.');
x = ecg_gen_from_phase(params, phase);
