function sep_file_names = task_separator(filename)
% task_separator - Splits a multi-task data file into one file per task.
%   Splits a whole-session recording file, e.g. EEG/EMG data of several
%   motor tasks recorded in one session, into one MAT-file per task so
%   that each task can be loaded and analysed separately (ERP,
%   time-frequency or connectivity analysis) without holding the whole
%   session in memory. The input MAT-file must contain a variable data: a
%   cell array of task structs, each with a dataname field
%   ('<task>.<ext>'). Task i is saved in the current folder as
%   'data_<task>.mat' (variable task), where <task> is the part of its
%   dataname before the first '.'. The list of the new file names is also
%   saved to '<filename>-filenames' (variable sep_file_names).
%
% Syntax:
%   sep_file_names = task_separator(filename)
%
% Inputs:
%   filename: name of the whole-session MAT-file (char; the '.mat'
%       extension may be omitted)
%
% Outputs:
%   sep_file_names: 1 x (number of tasks) cell array of the saved file
%       names ('data_<task>', without extension)
%
% Notes:
%   The function prints its progress in the Command Window. Tasks with the
%   same name prefix overwrite each other's file.
%
% Source:
%   Adapted from the ERP_Connectivity_EMG_Analysis toolbox (Esmaeil Seraj
%      and Karthiga Mahalingam, 2018;
%      https://github.com/EsiSeraj/ERP_Connectivity_EMG_Analysis; user
%      guide: E. Seraj and K. Mahalingam, arXiv:1907.02862). Migrated into
%      OSET in 2026 with these changes: help rewritten; the code is
%      unchanged; Python port. Details under Revision History.
%
% References:
%   E. Seraj and K. Mahalingam, "Essential Motor Cortex Signal Processing:
%     an ERP and functional connectivity MATLAB toolbox - User Guide,
%     Version 1.0," arXiv:1907.02862, 2019.
%
% Revision History:
%   2018: First release (ERP_Connectivity_EMG_Analysis toolbox)
%   2026: Included in OSET
%
% Authors:
%   Esmaeil Seraj, Karthiga Mahalingam, 2018
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Check the input
if nargin ~= 1
    error('***wrong number of input arguments. Refer to manual for details***')
else
    if ~ischar(filename)
        error('***file name has to be a string***')
    end
end

% Load the whole-session cell array of tasks
fprintf('\n Starting the Separation Process...\n');
fprintf('1.5 Loading Data...\n');
data = load(filename);
data = data.data; m = length(data);

% Save each task to its own file, named after its dataname
fprintf('2.5 Separating Data and Saving New Files...\n');
sep_file_names = cell(1, m);
for i=1:m
    task = data{i};
    % Task name: the dataname up to the first '.' (file extension)
    [task_name, ~] = strtok(task.dataname, '.');
    new_filename = strcat('data_', task_name);
    save(new_filename, 'task');
    sep_file_names{i} = new_filename;
end
fprintf('3.5 Files Saved..!\n');
% Record the list of new files beside the input file
save(strcat(filename, '-filenames'), 'sep_file_names')
fprintf('4.5 New Files Names Recorded..!\n');

% Release the loaded session data
clearvars -except sep_file_names
fprintf('5.5 Memory Cleaned Up..!\n');
fprintf('Done..!\n');

end
