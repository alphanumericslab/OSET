clear
close all
clc

% The sample record eeg_ecg_0003.mat (legacy sample.mat) holds the first 10000 samples
% of a longer I-CARE EEG + ECG segment (not kept); it is in datasets/sample-data
rec = load('eeg_ecg_0003.mat');
signal = double(rec.data);
channel_names = strsplit(rec.channel_names, ',');

% Save the raw data matrix in CSV format
fout_csv = 'sample_raw.csv';
writematrix(signal', fout_csv);
% Read back the file
signal_text = num2cell(readmatrix(fout_csv));
% Append the channel names and units in the headers
combined_data = string([channel_names ; repmat({'mV'}, 1, size(signal, 1)) ; signal_text]);
% Write the combined data back to the CSV file
writematrix(combined_data, fout_csv);

