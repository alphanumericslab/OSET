function [data,numChan,labels,txt,fs,gain,prefiltering,ChanDim] = eeg_read_bdf(filename,SecLoad,reshape)
% eeg_read_bdf - Reads EEG data and header information from a BioSemi BDF file.
%   Reads the header and the first data records of a BioSemi BDF file (the
%   24-bit variant of the European Data Format, EDF). The file starts with
%   a 256-byte fixed header (number of data records, record duration,
%   number of channels), followed by 256 bytes per channel holding, field
%   after field for all channels, the labels, transducers, physical
%   dimension, physical and digital ranges, prefiltering and the number of
%   samples per data record. The data follow as consecutive records; each
%   record holds, channel after channel, numSam samples of every channel,
%   each a signed 24-bit little-endian integer. A record lasts RecDur
%   seconds, hence fs = numSam/RecDur.
%
%   The function reads whole records from the first sample, so it returns
%   at least SecLoad seconds (ceil(SecLoad/RecDur) records, at most all of
%   them). The samples are returned as raw digital values; the gain maps
%   the digital range [Dmin, Dmax] onto the physical range [Pmin, Pmax].
%
% Syntax:
%   [data,numChan,labels,txt,fs,gain,prefiltering,ChanDim] = oset_eeg_read_bdf.eeg_read_bdf(filename,SecLoad,reshape)
%   (or eeg_read_bdf(...), the OSET function that calls it)
%
% Inputs:
%   filename: BDF file name (char).
%   SecLoad: Duration to load (s, scalar), or 'all' to load all records.
%   reshape: 'y' reorders the channels and labels of a 65-channel BioSemi
%       ActiveTwo recording (64 EEG electrodes and the status channel) into
%       the standard 10-20 order; 'n' keeps the file order. 'y' requires
%       numChan = 65.
%
% Outputs:
%   data: EEG data, numChan x (number of records loaded * numSam), raw
%       24-bit digital values (double). Physical value = Pmin +
%       gain*(data - Dmin), which reduces to gain*data up to a negligible
%       offset for the near-symmetric ranges of BioSemi files; the status
%       (trigger) channel is a bit field and is not to be scaled.
%   numChan: number of channels (including the status channel)
%   labels: channel labels (cell array, first 7 characters of each label;
%       the 10-20 labels when reshape = 'y')
%   txt: recording text, header bytes 131-184 (cell array): the last 38
%       characters of the local recording identification entered during
%       the recording, followed by the start date and start time fields
%   fs: sampling frequency (Hz)
%   gain: physical units per digital unit, (Pmax-Pmin)/(Dmax-Dmin)
%   prefiltering: filters used during the recording (cell array, first 25
%       characters)
%   ChanDim: physical dimension of the channels (cell array, for instance
%       uV)
%
% Notes:
%   BDF stores fs, gain, ChanDim and prefiltering per channel; this
%   function returns the values of the first channel only, and all channels
%   must have the first channel's numSam.
%
% Licence:
%   third-party code. Copyleft by Gleb Tcheslavski,
%      distributed with the ERP_Connectivity_EMG_Analysis toolbox; included in
%      OSET with attribution and kept under its author's terms in
%      third_party/eeg-read-bdf/ (see LICENSE there), apart from OSET, as the
%      package oset_eeg_read_bdf, called by the OSET function eeg_read_bdf.
%
% References:
%   B. Kemp, A. Varri, A. C. Rosa, K. D. Nielsen, and J. Gade, "A simple
%     format for exchange of digitized polygraphic recordings,"
%     Electroencephalography and Clinical Neurophysiology, vol. 82, no. 5,
%     pp. 391-393, 1992.
%   K. Mahalingam and E. Seraj, "Essential Motor Cortex Signal Processing:
%     an ERP and functional connectivity MATLAB toolbox - User Guide,
%     Version 1.0," arXiv:1907.02862, 2019.
%
% Revision History:
%   2026: Included in OSET (OSET help header); each record is read as
%       numSam samples per channel (the header field is per record), since
%       RecDur*numSam was correct only for 1-s records
%   2026: The number of records, record duration, number of channels and
%       samples per record are read with their full EDF widths (8, 8, 4, 8);
%       they were cut to 7, 3, 3 and 4 characters (e.g. 16384 read as 1638)
%   2026: moved from matlab/tools/io/ to third_party/eeg-read-bdf/ (package
%       oset_eeg_read_bdf, kept under its author's terms); the code is
%       unchanged
%
% Authors:
%   Gleb Tcheslavski
%   Reza Sameni, 2026: update (record length)
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if ~exist(filename,'file')
  error(['Specified file ' filename ' does not exist in MATLAB path.']);
end

% Electrode permutation from the ActiveTwo cap order to the 10-20 order
% of the labels below (65 channels, the status channel last)
idx = [1 34 5 40 13 50 21 58 27 64 7 42 15 52 23 60 38 48 31 47 32 18 55 10 45 16 53 8 43 33 37 30 26 63 3 36 2 35 25 62 4 39 12 49 20 57 6 41 9 44 14 51 17 54 22 59 19 56 11 46 24 61 28 29 65];

fid = fopen(filename);

% Fixed header: user text, number of records, record duration, channels

fseek(fid,130,'bof');
txt = cellstr(char(fread(fid,54,'10*char'))');                 % user text (local recording identification)

fseek(fid,236,'bof');
numRec = str2double(deblank(char(fread(fid,8,'1*char'))));     % number of data records

fseek(fid,244,'bof');
RecDur = str2double(deblank(char(fread(fid,8,'1*char'))));     % duration of a data record (s)

fseek(fid,252,'bof');
numChan = str2double(deblank(char(fread(fid,4,'1*char'))));     % number of channels

% Channel header: each field is stored for all channels in turn, so the
% first channel's value of a field starts at byte 256 + numChan*(offset of
% the field); labels are 16-character fields
fseek(fid,256,'bof');
labels = cellstr(deblank(char(fread(fid,[7,numChan],'7*char',9)')));     % channel labels (first 7 characters)
if reshape == 'y'
    labels = {'Fp1','Fp2','F3','F4','C3','C4','P3','P4','O1','O2','F7','F8','T7','T8','P7','P8','Fz','Cz','Pz','Fcz','Cpz','Cp3','Cp4'...
        'Fc3' 'Fc4' 'Tp7' 'Tp8' 'Ft7' 'Ft8' 'Fpz' 'Afz' 'Poz' 'Po3' 'Po4' 'Af3' 'Af4' 'Af7' 'Af8' 'Po7' 'Po8' 'F1' 'F2' 'C1' 'C2' 'P1' 'P2'...
        'F5' 'F6' 'Fc5' 'Fc6' 'C5' 'C6' 'Cp5' 'Cp6' 'P5' 'P6' 'Cp1' 'Cp2' 'Fc1' 'Fc2' 'P9' 'P10' 'Iz' 'Oz' 'Status'};
end

fseek(fid,256+numChan*136,'bof');
prefiltering = cellstr(char(fread(fid,25,'10*char'))');              % prefiltering of the first channel

fseek(fid,256+numChan*96,'bof');
ChanDim = cellstr(deblank(char(fread(fid,5,'5*char'))'));           % physical dimension of the first channel (uV, for instance)

fseek(fid,256+numChan*216,'bof');
numSam = str2double(deblank(char(fread(fid,8,'1*char'))));          % samples of the first channel in each record

fs = numSam/RecDur;                                               % sampling frequency (Hz)

fseek(fid,256+numChan*104,'bof');
Pmin = str2double(deblank(char(fread(fid,8,'1*char'))));            % physical min

fseek(fid,256+numChan*112,'bof');
Pmax = str2double(deblank(char(fread(fid,8,'1*char'))));            % physical max

fseek(fid,256+numChan*120,'bof');
Dmin = str2double(deblank(char(fread(fid,8,'1*char'))));            % digital min

fseek(fid,256+numChan*128,'bof');
Dmax = str2double(deblank(char(fread(fid,8,'1*char'))));            % digital max

gain = (Pmax-Pmin)/(Dmax-Dmin);                                      % physical units per digital unit

if SecLoad == 'all'                                                 % load all records
    RecsLoad = numRec;
else
    RecsLoad = ceil(SecLoad/RecDur);                                    % whole records covering SecLoad seconds
    if RecsLoad > numRec
        RecsLoad = numRec;
    end;
end

fseek(fid,256*(numChan+1),'bof');                                  % data start after the 256-byte fixed and 256-byte-per-channel headers
data = [];
for ind = 1:RecsLoad
    aux = fread(fid,[numSam,numChan],'bit24')';                     % one record: numSam samples of each channel, channel after channel
    if reshape == 'y'
        aux = aux(idx,:);
    end;
    data = [data, aux];
end;

fclose(fid);
