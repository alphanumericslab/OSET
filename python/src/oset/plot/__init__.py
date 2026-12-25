"""Plotting and reporting: multichannel data, ECG strip viewers and HTML reports (oset.plot).
MATLAB counterparts: matlab/tools/plot/.

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from .ecg_strip_viewer_multichannel import ecg_strip_viewer_multichannel
from .ecg_strip_viewer_standard_grid import ecg_strip_viewer_standard_grid
from .ecg_strip_viewer_waterfall import ecg_strip_viewer_waterfall
from .html_generator import html_generator
from .plot_multichannel_data import plot_multichannel_data

__all__ = [
    "ecg_strip_viewer_multichannel",
    "ecg_strip_viewer_standard_grid",
    "ecg_strip_viewer_waterfall",
    "html_generator",
    "plot_multichannel_data",
]
