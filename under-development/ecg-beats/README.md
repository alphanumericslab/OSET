# ECG beats (under development)

`pvc_detect_beat_snr` (Python; author: Reza Sameni): candidate premature ventricular contractions of a
single-lead ECG. The wavelet scales of the normal QRS band are removed, the beats are stacked, tapered
and normalized, and the beats whose SNR against the median beat (`event_snr`) is below both an absolute
threshold (dB) and a percentile of the record are returned.

It is not part of the toolbox because:

- no sample record of `datasets/sample-data` has annotated ectopic beats, so the two thresholds
  (10 dB, 5th percentile) and the removed band (18-49 Hz) are checked on a synthetic ECG only;
- the toolbox already groups the beats by QRS shape (`beat_clustering_correlation`) and classifies
  them from the cluster, the QRS width, the timing and the P wave (`beat_class_rhythm`,
  `beat_classify_12lead`); this function has to be compared with them on annotated records before it
  is offered beside them. It returns atypical beats (noisy and aberrant beats included), not a beat
  class, and at most `snr_percentile` percent of the beats;
- there is no MATLAB version.

To move it to the toolbox: validate it on annotated records (sensitivity and positive predictivity of
the ventricular ectopic beats, against `beat_class_rhythm`), set the defaults from that study, port it
to MATLAB, and add the unit tests, the parity case and an example.

Smoke test: `python -m pytest test_pvc_detect_beat_snr_unit.py` from this folder (synthetic ECG with
three wide ectopic beats).
