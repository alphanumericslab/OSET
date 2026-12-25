% example_mat_v4_html_report - Reading MATLAB v4 MAT-files without MATLAB's
%   load, and writing an HTML report of the results.
%
%   load_mat_v4 reads the data matrix of three sample records (checked
%   against load), and html_generator writes a table of the results.
%
% Revision History:
%   2026: First release. Python twin: python/examples/io/example_mat_v4_html_report.py
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Reading MATLAB v4 MAT-files, and writing an HTML report
% The sample records of OSET are MATLAB v4 MAT-files, a simple format (a 20-byte header, the matrix name, then
% the values column by column). load_mat_v4 reads the first matrix of such a file with plain file reading, in
% both languages: its values (as double), its name and its type code (0: full numeric matrix). Here it reads
% the data matrix of three sample records, and the result is checked against MATLAB's load (SciPy's
% loadmat in Python).
%
% html_generator writes a minimal HTML report: a page header, then tables filled row by row ('H' header
% cells, 'D' data cells); closing the report completes the HTML document. The report here lists, per record,
% the matrix read, its size, its sampling frequency and the peak-to-peak range of its first channel.
%
% What to look for: the same matrices as load; the report file, written in a temporary folder and printed.
% Try opening the report in a browser (comment out the removal of the folder), or add a column with the heart
% rate of each record.

clear
close all
clc

%% Reading MAT-files with load_mat_v4
% The first matrix of each file is data (channels x samples); fs (Hz) comes from the full load.
records = {'ecg_0001', 'ecg_0006', 'fetal_ecg_0001'};
tf = {'False', 'True'};
rows = cell(1, numel(records));
for k = 1 : numel(records)
    r = records{k};
    [val, name, mtype] = load_mat_v4(which([r, '.mat']));
    rec = load([r, '.mat']);
    same = isequal(val, rec.data);
    p2p = max(val(1, :)) - min(val(1, :));
    fprintf(['%s: matrix ''%s'', type %d, %d x %d, fs = %g Hz, same as load: %s, peak-to-peak of channel 1: ' ...
        '%g\n'], r, name, mtype, size(val, 1), size(val, 2), rec.fs, tf{1 + same}, p2p);
    rows{k} = {r, name, sprintf('%d x %d', size(val, 1), size(val, 2)), sprintf('%g', rec.fs), sprintf('%g', p2p)};
end

%% An HTML report of the results
% One table, a header row, then one row per record; the last row closes the table.
folder = tempname;
mkdir(folder);
report = html_generator(folder, 'report.html', 'OSET report', 'Sample records read by load_mat_v4');
report.add_table('Records');
report.add_table_row({'Record', 'Matrix', 'Size', 'fs (Hz)', 'Peak-to-peak, channel 1 (record units)'}, ...
    repmat({'H'}, 1, 5), false);
for k = 1 : numel(rows)
    report.add_table_row(rows{k}, repmat({'D'}, 1, 5), k == numel(rows));
end
report.close();
html = fileread(fullfile(folder, 'report.html'));
fprintf('report.html: %d table rows, %d data cells\n', numel(strfind(html, '<tr>')), numel(strfind(html, '<td>')));
i0 = strfind(html, '<table');
i1 = strfind(html, '</table>');
fprintf('%s\n', html(i0(1) : i1(end) + numel('</table>') - 1));
rmdir(folder, 's'); % the temporary report
