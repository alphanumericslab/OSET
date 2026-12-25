clc

clear
close all
% [samples, signalInfo, nsig, freq] = rdsamp_oset('record', 'ecg_wfdb_0001');
[samples, signalInfo, nsig, freq] = rdsamp_oset('record', 'ecg_wfdb_0001');

% [samples, signalInfo, nsig, freq] = rdsamp_oset2('ecg_wfdb_0001');

% [samples, signalInfo, nsig, freq] = rdsamp_oset('record', 'ecg_wfdb_0001', 'format', 'raw', ...
%                                                 'start_time', 0, 'stop_time', 10, ...
%                                                 'signals', [1, 2]);