"""
html_generator - Minimal HTML report writer (title, header and tables).

Revision History:
    2020: First release (MATLAB class HTMLGenerator)
    2026: Renamed from HTMLGenerator (methods add_table, add_table_row, close); Python
        implementation (also a context manager)
    2026: Table style: one rule 'th, td {...}' (the CSS '}, td {' was invalid, so data cells had
        no padding nor bottom border)
    2026: Table width in the CSS rule: 750px (the legacy 'width: 750%' made the tables 7.5 times
        wider than the page wherever the inline width did not apply)

Authors:
    Reza Sameni, 2020-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from pathlib import Path


class html_generator:
    """Write an HTML file with a title, a header and tables added row by row.

    Writes a simple HTML report, for example a table of results per record or per lead. The
    constructor creates the file and writes the document head and a page header (h1); tables
    are then added with a caption and filled row by row; ``close()`` (or leaving the ``with``
    block, or deleting the object) completes the HTML document and closes the file. The text is
    written as given, so cells may contain HTML markup; characters such as < and & are not
    escaped.

    Parameters
    ----------
    fpath : str or Path
        Folder of the file.
    fname : str
        File name (e.g. 'report.html'); an existing file is overwritten.
    title : str
        Title of the HTML document (browser tab).
    header : str
        Header (h1) shown at the top of the page.

    Notes
    -----
    Methods: ``add_table(caption)`` starts a table; ``add_table_row(row, style, lastrow)`` adds
    a row (``style[k]`` is 'H' for a header cell or 'D' for a data cell; cells with another style
    are skipped; ``lastrow`` closes the table); ``close()`` completes the document (further calls
    do nothing). Adding to a closed report raises ValueError.

    Examples
    --------
    A report with one table, written to a temporary folder:

    >>> import tempfile
    >>> folder = tempfile.mkdtemp()
    >>> with html_generator(folder, "report.html", "Results", "QT analysis") as report:
    ...     report.add_table("QT intervals")
    ...     report.add_table_row(["Lead", "QT (ms)"], ["H", "H"], False)
    ...     report.add_table_row(["II", "402"], ["D", "D"], True)
    """

    def __init__(self, fpath, fname, title, header):
        # Create the file and write the document head (title, table style) and the page header
        self.fid = open(Path(fpath) / fname, "w", encoding="utf-8")  # noqa: SIM115 (closed by close())
        self.fid.write('<!DOCTYPE html>\n<html lang="en">\n\t<head>\n\t\t<meta charset="utf-8">\n'
                       f"\t\t<title>{title}</title>\n")
        self.fid.write("\t\t<style>\n\t\t\ttable { border-collapse: collapse;width: 750px;}")
        self.fid.write("\n\t\t\tth, td {padding: 8px; text-align: left; border-bottom: 1px solid #ddd;}"
                       "\n\t\t</style>")
        self.fid.write('\n\t</head>\n\t<body style="font-family: sans-serif">')
        self.fid.write(f"\n\t\t<h1>{header}</h1>")

    def _check(self):
        """Raise ValueError when the report is closed."""
        if self.fid is None:
            raise ValueError("Invalid file ID")

    def add_table(self, caption):
        """Start a table with the given caption."""
        self._check()
        self.fid.write(f'\n\t\t<table style="width:750px">\n\t\t\t<caption><h3>{caption}</h3></caption>')

    def add_table_row(self, row, style, lastrow):
        """Add a row: style[k] is 'H' (header cell) or 'D' (data cell); lastrow closes the table."""
        self._check()
        self.fid.write("\n\t\t\t\t<tr>")
        for cell, sty in zip(row, style):
            if sty == "H":
                self.fid.write(f"<th> {cell}")
            elif sty == "D":
                self.fid.write(f"<td> {cell}")
        if lastrow:
            self.fid.write("\n\t\t</table>")

    def close(self):
        """Complete the HTML document and close the file (once; a closed report has fid None)."""
        if self.fid is not None:
            self.fid.write("\n\t</body>\n</html>")
            self.fid.close()
            self.fid = None

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()

    def __del__(self):
        # An unclosed report is completed when the object is garbage-collected
        if getattr(self, "fid", None) is not None and not self.fid.closed:
            self.close()
