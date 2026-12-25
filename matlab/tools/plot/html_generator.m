classdef html_generator < handle
% html_generator - Minimal HTML report writer (title, header and tables).
%
%   Writes a simple HTML report, for example a table of results per record
%   or per lead. The constructor creates the file and writes the document
%   head and a page header (h1); tables are then added with a caption and
%   filled row by row; close() (or deleting the object) completes the HTML
%   document and closes the file. The text is written as given, so cells
%   may contain HTML markup; characters such as < and & are not escaped.
%
% Syntax:
%   report = html_generator(fpath, fname, title, header)
%   report.add_table(caption)
%   report.add_table_row(row, style, lastrow)
%   report.close()
%
% Inputs:
%   fpath: Folder of the file (char).
%   fname: File name (e.g. 'report.html'); an existing file is overwritten.
%   title: Title of the HTML document (browser tab).
%   header: Header (h1) shown at the top of the page.
%
% Outputs:
%   report: html_generator handle object.
%
% Methods:
%   add_table(caption): Starts a table with the given caption.
%   add_table_row(row, style, lastrow): Adds a row; row is a cell array of
%       strings, style a cell array with 'H' (header cell) or 'D' (data cell)
%       for each element (cells with another style are skipped), and lastrow
%       (true/false) closes the table.
%   close(): Completes the HTML document and closes the file; further calls
%       do nothing. Adding to a closed report gives an error.
%
% Example:
%   report = html_generator(tempdir, 'report.html', 'Results', 'QT analysis');
%   report.add_table('QT intervals');
%   report.add_table_row({'Lead', 'QT (ms)'}, {'H', 'H'}, false);
%   report.add_table_row({'II', '402'}, {'D', 'D'}, true);
%   report.close();
%
% Revision History:
%   2020: First release (class HTMLGenerator)
%   2026: Renamed from HTMLGenerator (snake_case); HTMLGenerator remains as a
%       deprecated subclass with the legacy method names AddTableHTML and
%       AddTableRowHTML. A handle class with an explicit close() (the value
%       class never ran its destructor, so the document was never completed
%       nor the file closed); error if the file cannot be created; the file
%       path is built with fullfile (fpath no longer needs a trailing
%       separator).
%   2026: Table style: one rule 'th, td {...}' (the CSS '}, td {' was
%       invalid, so data cells had no padding nor bottom border)
%   2026: Table width in the CSS rule: 750px (the legacy 'width: 750%' made
%       the tables 7.5 times wider than the page wherever the inline width
%       did not apply)
%
% Authors:
%   Reza Sameni, 2020-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

    properties
        fid = -1 % file identifier
    end

    methods
        function obj = html_generator(fpath, fname, title, header)
            % Create the file and write the document head (title, table
            % style) and the page header
            obj.fid = fopen(fullfile(fpath, fname), 'w');
            if obj.fid < 0
                error('html_generator:file', 'Cannot create %s', fullfile(fpath, fname));
            end
            fprintf(obj.fid, '<!DOCTYPE html>\n<html lang="en">\n\t<head>\n\t\t<meta charset="utf-8">\n\t\t<title>%s</title>\n', title);
            fprintf(obj.fid, '\t\t<style>\n\t\t\ttable { border-collapse: collapse;width: 750px;}');
            fprintf(obj.fid, '\n\t\t\tth, td {padding: 8px; text-align: left; border-bottom: 1px solid #ddd;}\n\t\t</style>');
            fprintf(obj.fid, '\n\t</head>\n\t<body style="font-family: sans-serif">');
            fprintf(obj.fid, '\n\t\t<h1>%s</h1>', header);
        end

        function add_table(obj, caption)
            % Open a table; its rows follow with add_table_row
            obj.check_open();
            fprintf(obj.fid, '\n\t\t<table style="width:750px">\n\t\t\t<caption><h3>%s</h3></caption>', caption);
        end

        function add_table_row(obj, row, style, lastrow)
            obj.check_open();
            % One row: a header or data cell per element (the browser closes the cells and the row)
            fprintf(obj.fid, '\n\t\t\t\t<tr>');
            for k = 1 : length(row)
                if style{k} == 'H'
                    fprintf(obj.fid, '<th> %s', row{k});
                elseif style{k} == 'D'
                    fprintf(obj.fid, '<td> %s', row{k});
                end
            end
            if lastrow
                fprintf(obj.fid, '\n\t\t</table>');
            end
        end

        function close(obj)
            % Complete the document once; a closed report has fid = -1
            if obj.fid >= 0
                fprintf(obj.fid, '\n\t</body>\n</html>');
                fclose(obj.fid);
                obj.fid = -1;
            end
        end

        function delete(obj)
            % Destructor: an unclosed report is completed when the object is cleared
            obj.close();
        end
    end

    methods (Access = private)
        function check_open(obj)
            % Error when the report is closed or its file could not be opened
            if obj.fid < 0
                error('Invalid file ID');
            end
        end
    end
end
