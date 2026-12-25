"""Published results used for comparison in the reports, with their source.

``MARTINEZ_2004``: wavedet (WT) on QTDB, two channels, Table III of Martínez JP, Almeida R, Olmos S, Rocha AP,
Laguna P. A wavelet-based ECG delineator: evaluation on standard databases. IEEE Trans Biomed Eng.
2004;51(4):570-581. Error = automatic − cardiologist ("the time differences between automatic and
cardiologist annotations"; the benchmarks compute method − reference in the same order). m is the mean of the
errors over all annotations and s the average of the within-record SDs; "we chose for each point the channel with
less error" (section II-E, p. 575). The values were checked against Table III by the OSET
developer.

``CSE_2SCSE``: the CSE tolerances 2 s_CSE, from the last row of the same Table III ("Tolerances (2s_CSE)"), which
cites the CSE Working Party (Eur Heart J 1985;6:815-825, the paper's ref. 48).

``MARTINEZ_2004_MITDB``: R-peak detection on MIT-BIH, Table II of the same paper: the first lead of all 48 records,
the ventricular flutter episode of record 207 left out (2 min 24 s), no learning period ("entire recordings were
considered"). The abstract's 99.66 / 99.56 % pools MIT-BIH, QTDB and the European ST-T database and is not used.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

#: point -> (m, s) in ms, Martínez et al. 2004, Table III, WT on QTDB (checked against Table III)
MARTINEZ_2004 = {"p_onset": (2.0, 14.8), "p_peak": (3.6, 13.2), "p_offset": (1.9, 12.8), "qrs_onset": (4.6, 7.7),
                 "qrs_offset": (0.8, 8.7), "t_peak": (0.2, 13.9), "t_offset": (-1.6, 18.1)}
#: point -> Se (%), Martínez et al. 2004, Table III, WT on QTDB
MARTINEZ_2004_SE = {"p_onset": 98.87, "p_peak": 98.87, "p_offset": 98.75, "qrs_onset": 99.97, "qrs_offset": 99.97,
                    "t_peak": 99.77, "t_offset": 99.77}
#: wave -> P+ (%), the smallest over the wave's points, Martínez et al. 2004, Table III
MARTINEZ_2004_PPV = {"P": 91.03, "T": 97.79}
#: wave -> count of the cardiologists' annotations in Table III
MARTINEZ_2004_ANNOTATIONS = {"P": 3194, "QRS": 3623, "T": 3542}
MARTINEZ_2004_BEATS = MARTINEZ_2004_ANNOTATIONS["QRS"]  # count: the q1c beats of the paper
#: point -> 2 s_CSE (ms), Martínez et al. 2004, Table III, last row, from the CSE Working Party 1985
CSE_2SCSE = {"p_onset": 10.2, "p_offset": 12.7, "qrs_onset": 6.5, "qrs_offset": 11.6, "t_offset": 30.6}
#: method -> (Se %, P+ %), MIT-BIH, Martínez et al. 2004, Table II
MARTINEZ_2004_MITDB = {"WT (Martínez et al. 2004)": (99.80, 99.86),
                       "Pan and Tompkins (as in Martínez et al. 2004, Table II)": (99.75, 99.54)}
MARTINEZ_2004_MITDB_BEATS = 109428  # count: the annotated beats of Table II
MARTINEZ_2004_REF = ("Martínez JP, Almeida R, Olmos S, Rocha AP, Laguna P. A wavelet-based ECG delineator: "
                     "evaluation on standard databases. IEEE Trans Biomed Eng. 2004;51(4):570-581 (Tables II and "
                     "III).")
PAN_TOMPKINS_REF = "Pan J, Tompkins WJ. A real-time QRS detection algorithm. IEEE Trans Biomed Eng. 1985;32(3):230-236."
CSE_REF = ("CSE Working Party. Recommendations for measurement standards in quantitative electrocardiography. "
           "Eur Heart J. 1985;6:815-825.")
