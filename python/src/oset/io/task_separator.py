"""
task_separator - Splits a multi-task data file into one file per task.

Source:
    Adapted from the ERP_Connectivity_EMG_Analysis toolbox (Esmaeil Seraj and Karthiga
    Mahalingam, 2018; https://github.com/EsiSeraj/ERP_Connectivity_EMG_Analysis; user guide: E.
    Seraj and K. Mahalingam, arXiv:1907.02862). Migrated into OSET in 2026 with these changes:
    help rewritten; the code is unchanged; Python port. Details under Revision History.

Revision History:
    2018: First release (MATLAB, ERP_Connectivity_EMG_Analysis toolbox)
    2026: Python port

Authors:
    Esmaeil Seraj, Karthiga Mahalingam, 2018
    Reza Sameni, 2026: Python port

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
import scipy.io as sio


def task_separator(filename):
    """Split a multi-task data file into one MAT-file per task.

    Splits a whole-session recording file, e.g. EEG/EMG data of several motor tasks recorded in
    one session, into one MAT-file per task so that each task can be loaded and analysed
    separately (ERP, time-frequency or connectivity analysis) without holding the whole session
    in memory. The input MAT-file must contain a variable data: a cell array of task structs,
    each with a dataname field ('<task>.<ext>'). Each task is saved in the current folder as
    'data_<task>.mat' (variable task), where <task> is the part of its dataname before the
    first '.'. The list of the new file names is also saved to '<filename>-filenames.mat'
    (variable sep_file_names).

    Parameters
    ----------
    filename : str
        Name of the whole-session MAT-file (the '.mat' extension may be omitted).

    Returns
    -------
    sep_file_names : list of str
        Names of the saved files ('data_<task>', without extension), in task order.

    Notes
    -----
    The function prints its progress. Tasks with the same name prefix overwrite each other's
    file. A dataname starting with '.' gives an empty task name here, whereas MATLAB's strtok
    skips the leading '.'. For a filename given with its '.mat' extension, the list is saved to
    '<name>.mat-filenames.mat' here and to '<name>.mat-filenames' by MATLAB.

    References
    ----------
    E. Seraj and K. Mahalingam, "Essential Motor Cortex Signal Processing: an ERP and functional
    connectivity MATLAB toolbox - User Guide, Version 1.0," arXiv:1907.02862, 2019.
    """
    if not isinstance(filename, str):
        raise TypeError("file name has to be a string")
    print("\n Starting the Separation Process...")
    print("1.5 Loading Data...")
    # Load the whole-session cell array of tasks.
    src = filename if filename.endswith(".mat") else filename + ".mat"
    data = sio.loadmat(src)["data"].ravel()
    print("2.5 Separating Data and Saving New Files...")
    names = []
    # Save each task to its own file, named after its dataname up to the first '.'.
    for task in data:
        # A cell element is a 1 x 1 struct array (or an object array wrapping it).
        task = task.reshape(-1)[0] if task.dtype == object else task
        dataname = str(task["dataname"].ravel()[0].ravel()[0])
        new = "data_" + dataname.split(".")[0]
        sio.savemat(new + ".mat", {"task": task})
        names.append(new)
    print("3.5 Files Saved..!")
    # Record the list of new files beside the input file.
    sio.savemat(filename + "-filenames.mat", {"sep_file_names": np.array(names, dtype=object)})
    print("4.5 New Files Names Recorded..!")
    print("5.5 Memory Cleaned Up..!")
    print("Done..!")
    return names
