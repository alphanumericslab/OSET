"""
eeg_read_bdf - Reads EEG data and header information from a BioSemi BDF file.

This function is the OSET entry point of the BDF reader of Gleb Tcheslavski, which is
kept in third_party/eeg-read-bdf/ under its author's terms as the separate package oset-eeg-read-bdf
(import oset_eeg_read_bdf), an optional extra of OSET: from the root of a clone of the
repository (the folder that contains python/ and third_party/), pip install ./third_party/eeg-read-bdf/python. This module holds none of its code:
it imports oset_eeg_read_bdf when it is called (oset._optional.require_eeg_read_bdf) and raises a
ModuleNotFoundError with the install command when the package is missing.

Revision History:
    2026: the reader moved to third_party/eeg-read-bdf/ (package oset_eeg_read_bdf, optional extra
          bdf); this module calls it

Authors:
    Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from oset._optional import require_eeg_read_bdf


def eeg_read_bdf(filename, SecLoad, reshape):
    """Read EEG data and header information from a BioSemi BDF file.

    Calls oset_eeg_read_bdf.eeg_read_bdf (third_party/eeg-read-bdf/, optional extra ``bdf``) with the
    same arguments; see its docstring for the file format and the outputs in full.

    Parameters
    ----------
    filename : str
        BDF file name.
    SecLoad : float or str
        Duration to load (s), or 'all' to load all records.
    reshape : str
        'y' reorders the 65 channels of a BioSemi ActiveTwo recording into the 10-20 order; 'n'
        keeps the file order.

    Returns
    -------
    data, numChan, labels, txt, fs, gain, prefiltering, ChanDim
        EEG data (numChan x samples, raw 24-bit digital values: ADC units, no gain applied;
        multiply by gain for the physical unit ChanDim), number of channels (including the
        status channel), labels, recording text, sampling frequency (Hz) of the first channel,
        gain (physical units (ChanDim) per digital (ADC) unit) of the first channel,
        prefiltering of the first channel and physical dimension of the first channel only
        (a list with one element, for instance uV) (see oset_eeg_read_bdf.eeg_read_bdf).

    Raises
    ------
    ModuleNotFoundError
        The optional package oset_eeg_read_bdf is not installed (the message gives the install
        command).
    FileNotFoundError
        The file does not exist.

    References
    ----------
    B. Kemp, A. Varri, A. C. Rosa, K. D. Nielsen and J. Gade, "A simple format for exchange of
    digitized polygraphic recordings," Electroencephalography and Clinical Neurophysiology, vol. 82,
    no. 5, pp. 391-393, 1992. doi:10.1016/0013-4694(92)90009-7 (the EDF format, which BDF extends
    to 24-bit samples)

    E. Seraj and K. Mahalingam, "Essential Motor Cortex Signal Processing: an ERP and functional
    connectivity MATLAB toolbox - User Guide, Version 1.0," arXiv:1907.02862, 2019 (the toolbox
    that distributed the reader)

    Examples
    --------
    >>> data, n, labels, txt, fs, gain, pf, dim = eeg_read_bdf("rec.bdf", "all", "n")  # doctest: +SKIP
    """
    return require_eeg_read_bdf("eeg_read_bdf").eeg_read_bdf(filename, SecLoad, reshape)
