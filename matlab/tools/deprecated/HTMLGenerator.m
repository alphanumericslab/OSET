classdef HTMLGenerator < html_generator
% HTMLGenerator has been deprecated. Use html_generator instead (methods add_table and add_table_row).
    methods
        function obj = HTMLGenerator(fpath, fname, title, header)
            warning('HTMLGenerator has been deprecated. Use html_generator instead.');
            obj = obj@html_generator(fpath, fname, title, header);
        end
        function AddTableHTML(obj, caption)
            obj.add_table(caption);
        end
        function AddTableRowHTML(obj, row, style, lastrow)
            obj.add_table_row(row, style, lastrow);
        end
    end
end
