"""Unit tests of resp_est_ecg: the respiration of a synthetic ECG whose R-wave amplitude is modulated at a known
rate, the output time grid and normalization, irregular and repeated R-peaks, a real multi-lead record
(ecg_0009: the leads give the same respiratory rate), vectors of any orientation, an ECG without modulation, and
input validation. Mirrored by matlab/tests/unit/test_resp_est_ecg.m.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from pathlib import Path

import numpy as np
import pytest
import scipy.io as sio

from oset.ecg.peak_detection import peak_det_local_search
from oset.generic.filters import lp_filter_zero_phase
from oset.resp import resp_est_ecg, resp_features, resp_fusion_pca

pytestmark = pytest.mark.unit
FS = 250.0  # Hz
F_RESP = 0.25  # Hz


def _ecg(rr, fs=FS, dur_s=120.0, depth=0.2):
    """ECG-like train of R waves (10 ms wide) at the beat times of the RR series, amplitude 1 + depth sin(2 pi F_RESP t)."""
    t = np.arange(0, dur_s, 1 / fs)
    centers = 0.5 + np.concatenate([[0], np.cumsum(rr)])
    peaks = np.round(centers[centers < dur_s - 0.5] * fs).astype(int)
    ecg = np.zeros(t.size)
    for c in peaks / fs:
        ecg += (1 + depth * np.sin(2 * np.pi * F_RESP * c)) * np.exp(-(t - c) ** 2 / (2 * 0.01 ** 2))
    return ecg, peaks


def test_known_respiration():
    ecg, peaks = _ecg(np.full(200, 0.8))
    resp, time = resp_est_ecg(ecg, FS, peaks)
    assert resp.shape == time.shape == (1200,) and np.allclose(time, np.arange(1200) / 10)
    ref = np.sin(2 * np.pi * F_RESP * time)
    assert np.corrcoef(resp[50:-50], ref[50:-50])[0, 1] > 0.99
    # zero mean and unit variance between the first and last R-peaks
    inside = (time >= peaks[0] / FS) & (time <= peaks[-1] / FS)
    assert abs(resp[inside].mean()) < 1e-12 and resp[inside].std() == pytest.approx(1)
    # the scale of the ECG and the depth of the modulation do not change the normalized output
    resp2, _ = resp_est_ecg(3 * ecg, FS, peaks)
    assert np.allclose(resp2, resp, atol=1e-9)


def test_irregular_beats_and_other_rates():
    # RR intervals of 0.8 s modulated by +-10 % (respiratory sinus arrhythmia)
    rr = 0.8 * (1 + 0.1 * np.sin(2 * np.pi * F_RESP * 0.8 * np.arange(200)))
    ecg, peaks = _ecg(rr, fs=360.5)
    resp, time = resp_est_ecg(ecg, 360.5, peaks, (0.1, 0.5), 8.0, 2)
    assert time[1] == pytest.approx(1 / 8) and time[-1] <= (ecg.size - 1) / 360.5 < time[-1] + 1 / 8
    assert np.corrcoef(resp[40:-40], np.sin(2 * np.pi * F_RESP * time)[40:-40])[0, 1] > 0.97


def test_peak_order_duplicates_and_orientation():
    ecg, peaks = _ecg(np.full(200, 0.8), dur_s=60.0)
    resp, _ = resp_est_ecg(ecg, FS, peaks)
    shuffled = np.concatenate([peaks[::-1], peaks[:5]])
    assert np.array_equal(resp_est_ecg(ecg, FS, shuffled)[0], resp)
    for x in (ecg[:, None], ecg[None, :]):
        out, time = resp_est_ecg(x, FS, peaks[:, None])
        assert out.ndim == 1 and time.ndim == 1 and np.array_equal(out, resp)


def test_leads_of_a_real_record_agree():
    # ecg_0009 (PTB, 1000 Hz): the respiration of leads I, II and V1 has its spectral peak at the same frequency
    rec = sio.loadmat(Path(__file__).resolve().parents[3] / "datasets" / "sample-data" / "ecg_0009.mat")
    fs = float(rec["fs"].ravel()[0])
    x = rec["data"][[0, 1, 6]].astype(float)
    x = x - lp_filter_zero_phase(x, 0.5 / fs)
    _, peaks = peak_det_local_search(x[1], 1.2 / fs, 1, 2)
    peak_freq = []
    for lead in x:
        resp, time = resp_est_ecg(lead, fs, peaks)
        spectrum = np.abs(np.fft.rfft(resp)) ** 2
        peak_freq.append(np.fft.rfftfreq(resp.size, time[1])[np.argmax(spectrum)])
    assert max(peak_freq) - min(peak_freq) < 0.02 and 0.2 < peak_freq[0] < 0.45  # 0.33 Hz: 20 breaths/min


def test_no_modulation_is_nan():
    # one impulse of the same amplitude per second: no respiration, whatever the unit of the ECG
    peaks = np.arange(50, 12000, 100)
    ecg = np.zeros(12000)
    for amplitude in (1e-6, 0.1, 1.0, 1000.0, 1.1e7):
        ecg[peaks] = amplitude
        with pytest.warns(UserWarning, match="no modulation in the respiratory band"):
            resp, time = resp_est_ecg(ecg, 100.0, peaks)
        assert resp.shape == time.shape == (1200,) and np.isnan(resp).all()
    # amplitudes that differ by one rounding error only
    ecg[peaks] = 0.1
    ecg[peaks[::3]] = np.nextafter(0.1, 1)
    with pytest.warns(UserWarning, match="no modulation"):
        assert np.isnan(resp_est_ecg(ecg, 100.0, peaks)[0]).all()
    # the breath detection does not accept it, and the fusion rejects the channel
    with pytest.raises(ValueError, match="NaN"):
        resp_features(resp, 10.0, 3.0)
    ecg[peaks] = 1 + 0.2 * np.sin(2 * np.pi * F_RESP * peaks / 100)
    good, _ = resp_est_ecg(ecg, 100.0, peaks)
    assert resp_fusion_pca(np.vstack([good, resp, -good]), 0)[2].tolist() == [0, 2]
    # a small modulation is found, and the polarity of the lead only changes the sign
    ecg[peaks] = 1000 + 1e-6 * np.sin(2 * np.pi * F_RESP * peaks / 100)
    assert np.allclose(resp_est_ecg(ecg, 100.0, peaks)[0], good, atol=1e-5)
    assert np.allclose(resp_est_ecg(-ecg, 100.0, peaks)[0], -good, atol=1e-5)


def test_bad_inputs():
    ecg, peaks = _ecg(np.full(200, 0.8), dur_s=30.0)
    with pytest.raises(ValueError, match="ecg must be a vector"):
        resp_est_ecg(np.ones((2, 100)), FS, [10, 50])
    with pytest.raises(ValueError, match="at least two R-peaks"):
        resp_est_ecg(ecg, FS, peaks[:1])
    with pytest.raises(ValueError, match="at least two R-peaks"):
        resp_est_ecg(ecg, FS, [10, ecg.size])
    for bad in ([10.5, 200, 300], [10, np.nan, 300], [10, np.inf]):
        with pytest.raises(ValueError, match="peak_indexes must be whole numbers"):
            resp_est_ecg(ecg, FS, bad)
    with pytest.raises(ValueError, match="fs and fs_out must be"):
        resp_est_ecg(ecg, FS, peaks, fs_out=0)
    with pytest.raises(ValueError, match="resp_band must be"):
        resp_est_ecg(ecg, FS, peaks, (0.1, 6.0))
    with pytest.raises(ValueError, match="resp_band must be"):
        resp_est_ecg(ecg, FS, peaks, (0.5, 0.1))
