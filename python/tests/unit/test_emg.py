"""EMG, ERP and EEG connectivity tools (oset.emg)."""

import numpy as np
import pytest
import scipy.io as sio
from reference import REF

from oset._compat import rng as oset_rng
from oset.eeg.connectivity import plv_phase_seq, pw_coherence, pw_plv, tc_plv
from oset.eeg.erp import erp_quantification, trigger_avg_erp, trigger_avg_tf_erp, trigger_synch
from oset.eeg.phase import phase_est
from oset.emg import emg_onset, emg_quantification, emg_trials_from_bdf
from oset.generic.filters import baseline_sliding_window_twice, sig_trend
from oset.io import eeg_read_bdf, task_separator

pytestmark = pytest.mark.unit
BDF = str(REF / "inputs" / "emg_trial_%d.bdf")


def test_eeg_read_bdf_header_and_samples():
    data, nchan, labels, txt, fs, gain, _, dim = eeg_read_bdf(BDF % 1, "all", "n")
    assert nchan == 6 and fs == 2048 and data.shape == (6, 6 * 2048)
    assert labels == ["Fp1", "C3", "Cz", "C4", "EXG1", "Status"]
    assert dim == ["uV"] and txt[0].endswith("01.01.1810.00.00")  # bytes 130-183, as in MATLAB
    assert gain == pytest.approx(524287 / 16777215)
    assert np.array_equal(data[5, :7168], np.zeros(7168)) and data[5, 7168] == 1  # status
    assert eeg_read_bdf(BDF % 1, 2.5, "n")[0].shape == (6, 3 * 2048)  # whole records
    with pytest.raises(FileNotFoundError):
        eeg_read_bdf("missing.bdf", "all", "n")


def _write_test_bdf(path, x, rec_dur, num_sam):
    """Minimal BioSemi BDF file: 256-byte header, 256 bytes per signal, 24-bit little-endian
    samples, each record holding num_sam samples of every channel in turn."""
    num_chan, n = x.shape
    num_rec = n // num_sam

    def field(v, w):
        return str(v).ljust(w)[:w].encode("latin-1")

    hdr = (b"\xff" + field("BIOSEMI", 7) + field("test patient", 80) + field("test recording", 80)
           + field("01.01.26", 8) + field("00.00.00", 8) + field(256 * (num_chan + 1), 8)
           + field("24BIT", 44) + field(num_rec, 8) + field(f"{rec_dur:g}", 8) + field(num_chan, 4))
    sig = [(lambda k: f"A{k + 1}", 16), (lambda k: "electrode", 80), (lambda k: "uV", 8),
           (lambda k: "-262144", 8), (lambda k: "262143", 8), (lambda k: "-8388608", 8),
           (lambda k: "8388607", 8), (lambda k: "HP:DC", 80), (lambda k: num_sam, 8),
           (lambda k: "", 32)]
    for value, width in sig:
        hdr += b"".join(field(value(k), width) for k in range(num_chan))
    assert len(hdr) == 256 * (num_chan + 1)
    body = b""
    for r in range(num_rec):
        v = x[:, r * num_sam:(r + 1) * num_sam].astype(np.int64).ravel() % (1 << 24)
        body += np.stack([v & 0xFF, (v >> 8) & 0xFF, (v >> 16) & 0xFF], axis=1).astype(np.uint8).tobytes()
    with open(path, "wb") as fh:
        fh.write(hdr + body)


@pytest.mark.parametrize("rec_dur", [2, 1])
def test_eeg_read_bdf_record_duration(tmp_path, rec_dur):
    # each record holds numSam samples per channel (the header field is per record),
    # so fs = numSam / RecDur; RecDur * numSam was correct only for 1 s records
    num_sam, num_rec = 4, 3
    k = np.arange(num_rec * num_sam)
    x = np.vstack([k * 1000.0 - 5000, -(k + 1) * 37.0 + 8388000])  # 24-bit range
    f = str(tmp_path / "test.bdf")
    _write_test_bdf(f, x, rec_dur, num_sam)
    data, nchan, labels, _, fs, *_ = eeg_read_bdf(f, "all", "n")
    assert nchan == 2 and labels == ["A1", "A2"]
    assert fs == num_sam / rec_dur
    np.testing.assert_array_equal(data, x)
    # SecLoad: whole records of rec_dur seconds
    np.testing.assert_array_equal(eeg_read_bdf(f, rec_dur, "n")[0], x[:, :num_sam])
    np.testing.assert_array_equal(eeg_read_bdf(f, rec_dur + 0.5, "n")[0], x[:, :2 * num_sam])


def test_bdf2mat_main_detects_the_emg_bursts(capsys):
    eeg, _, fs, onset, onset_time = emg_trials_from_bdf(2, 4, 4, [1, 3], BDF)
    assert fs == 2048 and len(eeg) == 2 and eeg[0].shape == (2, 6 * 2048)
    assert np.allclose(onset_time, [3.5, 4.0], atol=0.35)  # bursts start at 3.5 s and 4 s
    np.testing.assert_array_equal(onset_time, (onset + 1) / fs)
    assert len(emg_trials_from_bdf(2, 4, 4, 1, BDF, "drift", 0)) == 3
    capsys.readouterr()
    onset_nd = emg_trials_from_bdf(2, 4, 4, [1, 3], BDF, "nodrift", 1)[3]  # detected once per trial
    np.testing.assert_array_equal(onset_nd, onset)
    txt = capsys.readouterr().out
    assert txt.count("Detected Movement Onset") == 2 and "Trial 2" in txt
    with pytest.raises(ValueError):
        emg_trials_from_bdf(2, 4, 4, 1, BDF, "drfit")


def test_drift_removal_and_emg_onset():
    t = np.arange(4000) / 1000
    x = np.sin(2 * np.pi * 20 * t) + 5 * t  # oscillation on a ramp
    y = x - baseline_sliding_window_twice(x, 200, 200, "mn")[0]  # drift removal (was drift_reject)
    assert abs(np.mean(y[500:-500])) < 0.05
    rng = np.random.default_rng(0)
    emg = rng.standard_normal(8000) * np.where(np.arange(8000) > 5000, 10, 1)
    s, tt = emg_onset(emg, 1000, 20)
    assert 4500 < s < 5500 and tt == (s + 1) / 1000
    with pytest.warns(UserWarning, match="No movement onset"):
        s, tt = emg_onset(np.ones(100) + 1e-3 * rng.standard_normal(100), 1000, 10, 1, 100)
    assert np.isnan(s) and np.isnan(tt)  # no onset above 100 std (was empty arrays)


def test_single_trial_sampling_rate_and_no_onset():
    # open items 30-32
    rng = np.random.default_rng(4)
    x = rng.standard_normal(6000)  # a single trial is averaged over trials, not over time
    np.testing.assert_allclose(emg_quantification([x], 1000, 1999, 1)[0],
                               emg_quantification([x, x], 1000, [1999, 1999], 1)[0], atol=1e-12)
    np.testing.assert_allclose(trigger_avg_erp([x], 500, "alpha", 4, 2)[0],
                               trigger_avg_erp([x, x], 500, "alpha", [4, 4], 2)[0], atol=1e-12)
    eeg = [rng.standard_normal((3, 4 * 512))]  # pw_coherence at 512 Hz
    eeg[0][1] = eeg[0][0]
    with pytest.warns(UserWarning):
        C = pw_coherence(eeg, 512, 2, [8, 13], [-1, 1], "noplot")
    np.testing.assert_allclose(np.diag(C[0]), 1)
    assert C[0][0, 2] < 0.99  # several Welch segments: not the single-segment value 1
    _, _, fs, onset, onset_time = emg_trials_from_bdf(2, 4, 4, [1, 3], str(REF / "inputs" / "emg_trial_256hz_%d.bdf"))
    assert fs == 256 and np.allclose(onset_time, [3.5, 4.0], atol=0.35)  # windows scaled to fs
    np.testing.assert_array_equal(onset_time, (onset + 1) / fs)



def test_trigger_avg_erp_remove_mean():
    # a DC offset leaks through the band-pass start transient; remove_mean removes it, the default
    # filters the trials as given
    rng = np.random.default_rng(7)
    trials = [rng.standard_normal(2000) for _ in range(3)]  # 4 s: the synchronized trials are whole
    offset = [x + 100.0 for x in trials]
    centred = [x - x.mean() for x in offset]
    ref = trigger_avg_erp(centred, 500, "alpha", [2, 2, 2], 2)[0]
    np.testing.assert_allclose(trigger_avg_erp(offset, 500, "alpha", [2, 2, 2], 2, None, None, True)[0], ref,
                               rtol=1e-9, atol=1e-12)
    raw = trigger_avg_erp(offset, 500, "alpha", [2, 2, 2], 2)[0]
    assert raw[:250].max() > 100 * ref[:250].max()  # the transient of the offset, kept by default
    np.testing.assert_array_equal(trigger_avg_erp(offset, 500, "alpha", [2, 2, 2], 2, None, None, False)[0], raw)

def test_sig_trend_and_erp_quantification():
    x = np.sin(np.linspace(0, 20 * np.pi, 2001)) + 3
    tr, loc = sig_trend(x)
    np.testing.assert_allclose(tr, 3, atol=1e-3)
    np.testing.assert_allclose(x[loc], 2, atol=1e-6)
    erp = sio.loadmat(REF / "inputs" / "erp_curve.mat")["data"].ravel()
    erd, ers, q = erp_quantification(erp, 512, 2)
    assert len(erd) >= 1 and len(ers) >= 1 and all(a > 0 for a in erd + ers)
    np.testing.assert_allclose(np.median(q[512:870]), 100, rtol=0.02)
    n = np.arange(2560)  # no ERD event: empty ERD areas (was an error)
    erd, ers, _ = erp_quantification(5 + 0.01 * np.sin(n) + 3 * (n >= 1023) * (n - 1023) / 1536, 512, 2)
    assert erd == [] and len(ers) >= 1


def test_erp_quantification_events():
    # two ERS bumps (10 and 5 samples) and an ERD dip after the trigger (sample 200 at
    # 100 Hz); the reference period [-1.25, -0.25] s starts at sample round(0.75 * fs) = 75
    fs, n = 100, np.arange(500)
    erp = 10 + 0.1 * (-1.0) ** n
    erp[259:269] += 5
    erp[299:304] += 5
    erp[349:359] -= 5
    erd, ers, q = erp_quantification(erp, fs, 2, [-1.25, -0.25], 3)
    ref = erp[74:175]  # MATLAB samples 75..175
    ref_val, s = np.mean(ref), 3 * np.std(ref, ddof=1)  # band mean +/- 3 sigma
    np.testing.assert_allclose(erp[0] / q[0] * 100, ref_val, rtol=1e-12)
    expected = [(np.sum(erp[e]) - (ref_val + s) * len(e)) / (len(e) + 1) for e in (n[259:269], n[299:304])]
    np.testing.assert_allclose(ers, expected, rtol=1e-12)  # no sample of the next event included
    np.testing.assert_allclose(erd, [((ref_val - s) * 10 - np.sum(erp[349:359])) / 11], rtol=1e-12)
    flat = erp.copy()
    flat[349:359] += 5  # no ERD event
    erd, ers, _ = erp_quantification(flat, fs, 2, [-1.25, -0.25], 3)
    assert erd == [] and len(ers) == 2
    for trig, ref in ((1.25, [-1.25, -0.25]), (2, [-1.25, 3.5]), (0, [0.5, 1])):  # MATLAB index errors
        with pytest.raises(ValueError, match="within the ERP"):
            erp_quantification(erp, fs, trig, ref, 3)


def test_erp_quantification_band():
    # the band is mean +/- cof_intv*std (N - 1) of the reference period (was
    # cof_intv*sqrt(std)); one-sample events 1 above the upper edge and 0.5 below the lower edge
    # have areas (1 - 0)/2 and 0.5/2; a sample just inside the band is no event
    fs, n = 100, np.arange(500)
    erp = 10 + 0.1 * (-1.0) ** n
    ref = erp[74:175]  # MATLAB samples 75..175
    m = np.mean(ref)
    sd = np.sqrt(np.sum((ref - m) ** 2) / (len(ref) - 1))
    erp[259] = m + 3 * sd + 1
    erp[299] = m + 3 * sd - 1e-6
    erp[349] = m - 3 * sd - 0.5
    erd, ers, _ = erp_quantification(erp, fs, 2, [-1.25, -0.25], 3)
    np.testing.assert_allclose(ers, [0.5], atol=1e-12)
    np.testing.assert_allclose(erd, [0.25], atol=1e-12)


@pytest.mark.parametrize("c", [1e-6, 1e3])
def test_erp_quantification_scale_invariance(c):
    # scaling the ERP by c gives the same events and areas scaled by c (the old
    # sqrt(std) band found no event at c = 1e-6 and one per sample of the ripple at c = 1e3)
    fs, n = 100, np.arange(500)
    erp = 10 + 0.1 * (-1.0) ** n
    erp[259:269] += 5
    erp[299:304] += 5
    erp[349:359] -= 5
    erd, ers, q = erp_quantification(erp, fs, 2, [-1.25, -0.25], 3)
    erd_c, ers_c, q_c = erp_quantification(c * erp, fs, 2, [-1.25, -0.25], 3)
    assert (len(erd_c), len(ers_c)) == (1, 2)
    np.testing.assert_allclose(erd_c, c * np.asarray(erd), rtol=1e-9)
    np.testing.assert_allclose(ers_c, c * np.asarray(ers), rtol=1e-9)
    np.testing.assert_allclose(q_c, q, rtol=1e-12)


def test_column_vectors_channels_and_nan_onsets(capsys):
    # matlab_issues items 118, 123, 125
    # phase_est accepts a column vector (the result of the row); a matrix is rejected
    t = np.arange(2500) / 250
    x = 2 * np.cos(2 * np.pi * 10 * t)
    oset_rng(1)
    p_row, f_row, *_ = phase_est(x, 250, 10, 4, 2)
    oset_rng(1)
    p_col, f_col, *_ = phase_est(x[:, None], 250, 10, 4, 2)
    np.testing.assert_array_equal(p_col, p_row)
    np.testing.assert_array_equal(f_col, f_row)
    with pytest.raises(ValueError, match="single-channel vector"):
        phase_est(np.vstack([x, x]), 250, 10, 4, 2)
    # emg_onset takes one channel; emg_trials_from_bdf with a vector emg_ch detects the
    # onset on the first one
    rng = np.random.default_rng(0)
    emg = rng.standard_normal(8000) * np.where(np.arange(8000) > 5000, 10, 1)
    with pytest.raises(ValueError, match="one channel"):
        emg_onset(np.vstack([emg, emg]), 1000, 20)
    assert emg_onset(emg[:, None], 1000, 20) == emg_onset(emg, 1000, 20)
    _, emg2, fs, onset2, _ = emg_trials_from_bdf(2, 4, [4, 0], 1, BDF)
    onset1 = emg_trials_from_bdf(2, 4, 4, 1, BDF)[3]
    assert emg2[0].shape == (2, 6 * fs)
    np.testing.assert_array_equal(onset2, onset1)
    capsys.readouterr()
    # a trial with a NaN onset (from emg_onset) is skipped with a warning; none left: error
    rng = np.random.default_rng(4)
    a, b, c = (rng.standard_normal(6000) for _ in range(3))
    with pytest.warns(UserWarning, match="Trial 2 has no movement onset"):
        q3, s3, e3, t3 = emg_quantification([a, b, c], 1000, [1999, np.nan, 1799], 1)
    q2, s2, e2, t2 = emg_quantification([a, c], 1000, [1999, 1799], 1)
    for u, v in ((q3, q2), (s3, s2), (t3, t2), (e3[0], e2[0]), (e3[2], e2[1])):
        np.testing.assert_array_equal(u, v)
    assert len(e3) == 3
    with pytest.warns(UserWarning), pytest.raises(ValueError, match="no trial has a movement onset"):
        emg_quantification([a], 1000, np.nan, 1)
    tr = [a[:3000], b[:3000], c[:3000]]
    with pytest.warns(UserWarning, match="Trial 2 has no movement onset"):
        out3 = trigger_synch(tr, 500, [1, np.nan, 1.1], 2, tr)
    out2 = trigger_synch([tr[0], tr[2]], 500, [1, 1.1], 2, [tr[0], tr[2]])
    np.testing.assert_array_equal(out3[0], out2[0])
    assert out3[2] == out2[2]
    np.testing.assert_array_equal(out3[3], out2[3])
    for u, v in zip(out3[1] + out3[4], out2[1] + out2[4]):
        np.testing.assert_array_equal(u, v)
    assert len(out3[1]) == len(out3[4]) == 2
    with pytest.warns(UserWarning), pytest.raises(ValueError, match="no trial has a movement onset"):
        trigger_synch([tr[1]], 500, [np.nan])


def test_phase_est_tracks_a_sinusoid():
    oset_rng(1)
    t = np.arange(2500) / 250
    phase, freq, amp, z = phase_est(2 * np.cos(2 * np.pi * 10 * t), 250, 10, 4, 4)
    assert np.median(freq[200:-200]) == pytest.approx(10, abs=0.05)
    assert np.median(amp[200:-200]) == pytest.approx(2, rel=0.05)
    assert np.iscomplexobj(z) and phase.shape == t.shape


def test_plv_and_connectivity():
    rng = np.random.default_rng(1)
    p = np.cumsum(rng.standard_normal((3, 500)), axis=1)
    P = plv_phase_seq(p)
    np.testing.assert_allclose(np.diag(P), 1)
    assert plv_phase_seq(p[0], p[0] + 0.7) == pytest.approx(1)
    with pytest.raises(ValueError):
        plv_phase_seq(p[0])
    eeg = [rng.standard_normal((3, 4 * 2048)) for _ in range(2)]
    eeg[0][1] = eeg[0][0]  # identical channels are fully coherent
    with pytest.warns(UserWarning):
        C = pw_coherence(eeg, 2048, 2, [8, 13], [-1, 1], "noplot")
    assert len(C) == 2 and C[0].shape == (3, 3)
    np.testing.assert_allclose(np.diag(C[0]), 1)
    assert C[0][0, 1] > C[0][0, 2]
    oset_rng(2)
    tc = tc_plv(eeg, 2048, 2, [8, 13], [-1, 1], [0, 1], 2)
    assert tc.shape == (2,) and np.all((tc > 0) & (tc <= 1))
    # windows outside the trial are index errors in MATLAB (they wrapped around or were shortened)
    for f, extra in ((pw_plv, (2, "noplot")), (pw_coherence, ("noplot",)), (tc_plv, ([0, 1], 2))):
        with pytest.raises(ValueError, match="starts before the first sample"):
            f(eeg, 2048, 2, [8, 13], [-2, 1], *extra)
        with pytest.raises(ValueError, match="ends beyond the end of the trial"):
            f(eeg, 2048, 2, [8, 13], [-1, 3], *extra)


def test_tc_plv_refchan():
    # the reference channel of pairofint 'all' is an input (0-based, default 5)
    rng = np.random.default_rng(7)
    eeg = [rng.standard_normal((7, 4 * 256)) for _ in range(2)]

    def run(*refchan):
        oset_rng(2)
        return tc_plv(eeg, 256, 2, [8, 13], [-1, 1], "all", 2, *refchan)

    tcp_default, tcp_5, tcp_none, tcp_0 = run(), run(5), run(None), run(0)
    np.testing.assert_array_equal(tcp_5, tcp_default)
    np.testing.assert_array_equal(tcp_none, tcp_default)
    assert tcp_0.shape == (7, 2)
    np.testing.assert_allclose(tcp_default[5], 1, atol=1e-12)  # the reference with itself
    np.testing.assert_allclose(tcp_0[0], 1, atol=1e-12)
    assert np.max(np.abs(tcp_0 - tcp_default)) > 0.01
    for bad in (-1, 7, 2.5, [0, 1], True):
        with pytest.raises(ValueError, match="refchan"):
            run(bad)


def test_trigger_synch_and_tf_map():
    rng = np.random.default_rng(3)
    trials = [rng.standard_normal(2000) for _ in range(3)]  # 4 s: the synchronized trials are whole
    ens, _, trig, _, semg = trigger_synch(trials, 500, [1, 1.2, 1.1], 2, trials)
    assert trig == 1 and ens.shape == (3, 1500) and len(semg) == 3
    np.testing.assert_array_equal(ens[1], trials[1][100:1600])  # own trial per row
    tf, *_, f = trigger_avg_tf_erp(trials, 500, [1, 1.2, 1.1], 2, "NBCH")
    assert tf.shape == (40, 1500) and np.array_equal(f, np.arange(1, 41))
    with pytest.raises(ValueError):
        trigger_avg_tf_erp(trials, 500, [1, 1.2, 1.1], 2, "FFT")


# window lengths in seconds, STFT power, CWT (analytic Morlet filterbank)
def _burst(fs, f, T=6.0, c=3.5, s=0.3):
    """Tone of f Hz with a Gaussian amplitude burst (x5 at c seconds), sampled at fs."""
    t = np.arange(round(T * fs)) / fs
    return (1 + 4 * np.exp(-((t - c) / s) ** 2 / 2)) * np.cos(2 * np.pi * f * t)


def test_item58_defaults_at_2048_hz_are_the_former_sample_counts():
    from scipy.signal import ellip

    from oset._compat import filtfilt, spectrogram
    from oset.generic.filters import bp_filter_complex_ma
    fs = 2048.0
    rng = np.random.default_rng(58)
    trials = [rng.standard_normal(5 * 2048) for _ in range(3)]
    onset = [1, 1.2, 1.1]
    # trigger_avg_erp: the former 500-sample smoothing, bitwise
    ens = trigger_synch(trials, fs, onset, 2)[0]
    env = np.mean(bp_filter_complex_ma(ens, 10 / fs, 4 / fs, 5) ** 2, axis=0)
    assert np.array_equal(trigger_avg_erp(trials, fs, "alpha", onset, 2)[0],
                          np.ravel(baseline_sliding_window_twice(env, 500, 500, "mn")[0]))
    # emg_quantification: the former 20/40 and 200/200 samples, bitwise
    b, a = ellip(2, 0.1, 50, [1 / (fs / 2), 30 / (fs / 2)], btype="bandpass")
    pure = [x - np.ravel(baseline_sliding_window_twice(filtfilt(b, a, x), 20, 40, "mn")[0]) for x in trials]
    on = [3000, 3500, 3200]
    synch = np.vstack([p[o - 3000:o + 1 + 2048] for p, o in zip(pure, on)])
    expected = np.ravel(baseline_sliding_window_twice(np.mean(np.abs(synch), axis=0), 200, 200, "mn")[0])
    assert np.array_equal(emg_quantification(trials, fs, on, 1)[0], expected)
    # trigger_avg_tf_erp 'STFT': Hamming 1024, overlap 1020, 2048-point DFT (power average)
    tf, _, _, t, f = trigger_avg_tf_erp(trials, fs, onset, 2, "STFT")
    maps = [spectrogram(e, 1024, 1020, 2048, fs) for e in ens]
    assert np.array_equal(tf, sum(np.abs(m[0]) ** 2 for m in maps) / 3)
    assert np.array_equal(t, maps[0][2]) and np.array_equal(f, maps[0][1])


def test_item58_windows_cover_the_same_duration_at_256_hz():
    # trigger_avg_erp at 256 Hz agrees with the 2048-Hz result at the same times (the former
    # 500 samples smoothed over 1.95 s at 256 Hz: 52 % of the peak off)
    r = {fs: trigger_avg_erp([_burst(fs, 10)] * 2, fs, "alpha", [2, 2], 3) for fs in (2048.0, 256.0)}
    e2 = np.interp(r[256.0][3], r[2048.0][3], r[2048.0][0])
    assert np.max(np.abs(r[256.0][0] - e2)) < 0.02 * np.max(r[2048.0][0])
    # emg_quantification (interior; the former 200 samples: 26 % off)
    q = {fs: emg_quantification([_burst(fs, 100)] * 2, fs, [round(2 * fs) - 1] * 2, 3) for fs in (2048.0, 256.0)}
    t1 = q[256.0][3]
    e2 = np.interp(t1, q[2048.0][3], q[2048.0][0])
    inner = (t1 > 0.5) & (t1 < t1[-1] - 0.5)
    assert np.max(np.abs(q[256.0][0] - e2)[inner]) < 0.03 * np.max(q[2048.0][0])
    # STFT: a 0.5-s window (first center 0.25 s) and a 1-Hz DFT step at 256 Hz
    _, _, _, t, f = trigger_avg_tf_erp([_burst(256.0, 10)] * 2, 256.0, [2, 2], 3, "STFT")
    assert t[0] == 0.25 and t[1] - t[0] == 1 / 256 and np.allclose(np.diff(f), 1)
    # explicit windows (seconds): the sample counts round(w * fs)
    x = [_burst(256.0, 10)] * 2
    assert np.array_equal(trigger_avg_erp(x, 256.0, "alpha", [2, 2], 3)[0],
                          trigger_avg_erp(x, 256.0, "alpha", [2, 2], 3, None, np.array([63, 63]) / 256)[0])


def test_item58_stft_averages_the_power_of_non_phase_locked_bursts():
    fs = 256.0
    rng = np.random.default_rng(7)
    t = np.arange(round(4 * fs)) / fs
    env = np.exp(-((t - 2.5) / 0.2) ** 2 / 2)
    trials = [env * np.cos(2 * np.pi * 20 * t + rng.uniform(0, 2 * np.pi)) for _ in range(40)]
    tf, _, _, tv, fv = trigger_avg_tf_erp(trials, fs, [1] * 40, 3, "STFT")
    assert np.isrealobj(tf) and np.all(tf >= 0)
    i, j = np.unravel_index(np.argmax(tf), tf.shape)
    assert fv[i] == 20 and abs(tv[j] - 2.5) < 0.05  # the burst center (equal onsets: trial time)
    # the former complex average (the evoked map) nearly cancels the burst
    from oset._compat import spectrogram
    ens = trigger_synch(trials, fs, [1] * 40, 3)[0]
    S = sum(spectrogram(e, 128, 127, 256, fs)[0] for e in ens) / 40
    assert S.shape == tf.shape and np.max(np.abs(S) ** 2) < 0.1 * tf.max()


def test_item58_cwt_tone_burst_peak_and_amplitude():
    fs = 256.0
    t = np.arange(round(6 * fs)) / fs
    x = 3 * np.exp(-((t - 3) / 0.5) ** 2 / 2) * np.cos(2 * np.pi * 12 * t)
    tf, _, _, tv, fv = trigger_avg_tf_erp([x, x], fs, [1, 1], 4, "CWT")
    assert tf.shape == (len(fv), len(tv)) and np.isrealobj(tf)
    assert fv[0] == 1 and fv[-1] <= 40 and np.allclose(np.diff(np.log2(fv)), 0.1)  # 10 voices per octave
    i, j = np.unravel_index(np.argmax(tf), tf.shape)
    assert abs(np.log2(fv[i] / 12)) <= 0.05 and abs(tv[j] - 3) < 0.02  # the burst center (equal onsets: trial time)
    # L1 normalization: a steady tone of amplitude A at a center frequency gives |W|^2 = A^2
    y = 2 * np.cos(2 * np.pi * 16 * t)
    tf, *_ = trigger_avg_tf_erp([y], fs, 1, 4, "CWT", None, None, None, None, None, [16, 32], 1)
    assert abs(tf[0, round(2 * fs)] - 4) < 1e-6
    assert len(trigger_avg_tf_erp([y], fs, 1, 4, "CWT", None, None, None, None, None, [2, 40], 4)[4]) == 18


def test_item58_input_checks():
    x = [_burst(256.0, 10)] * 2
    with pytest.raises(ValueError, match="baseline_windows is shorter than one sample at fs = 256 Hz"):
        trigger_avg_erp(x, 256.0, "alpha", [2, 2], 3, None, 0.001)
    with pytest.raises(ValueError, match="must be one or two positive finite lengths"):
        trigger_avg_erp(x, 256.0, "alpha", [2, 2], 3, None, [0.1, np.inf])
    with pytest.raises(ValueError, match="ecg_baseline_windows must be one or two positive"):
        emg_quantification(x, 256.0, [511, 511], 1, -0.1)
    with pytest.raises(ValueError, match="envelope_baseline_windows is shorter than one sample"):
        emg_quantification(x, 256.0, [511, 511], 1, None, 0.002)
    with pytest.raises(ValueError, match="stft_window is shorter than one sample"):
        trigger_avg_tf_erp(x, 256.0, [2, 2], 3, "STFT", None, 0.001)
    with pytest.raises(ValueError, match="stft_overlap must be a finite length"):
        trigger_avg_tf_erp(x, 256.0, [2, 2], 3, "STFT", None, 0.5, 0.5)
    with pytest.raises(ValueError, match="stft_freq_step must be a positive"):
        trigger_avg_tf_erp(x, 256.0, [2, 2], 3, "STFT", None, None, None, 0)
    with pytest.raises(ValueError, match="cwt_freq_limits must be"):
        trigger_avg_tf_erp(x, 256.0, [2, 2], 3, "CWT", None, None, None, None, None, [1, 200])
    with pytest.raises(ValueError, match="cwt_voices_per_octave must be a positive integer"):
        trigger_avg_tf_erp(x, 256.0, [2, 2], 3, "CWT", None, None, None, None, None, None, 2.5)
    # a trial shorter than the STFT window: a clear error (MATLAB's spectrogram failed)
    with pytest.raises(ValueError, match=r"the synchronized trials \(90 samples\) are shorter than "
                       r"the STFT window \(128 samples\)"):
        trigger_avg_tf_erp(x, 256.0, [0.1, 0.1], 0.25, "STFT")
    # cwt_freq_limits above fs/2 is only an error for 'CWT'
    assert trigger_avg_tf_erp(x, 64.0, [1, 1], 1, "STFT")[0].shape[0] == 33


def test_task_separator(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    task = np.empty((1, 2), dtype=object)
    for i, name in enumerate(("rest.bdf", "grip.bdf")):
        task[0, i] = {"dataname": name, "x": np.arange(3.0) + i}
    sio.savemat("session.mat", {"data": task})
    names = task_separator("session")
    assert names == ["data_rest", "data_grip"]
    assert (tmp_path / "data_grip.mat").exists() and (tmp_path / "session-filenames.mat").exists()
    np.testing.assert_array_equal(sio.loadmat("data_grip.mat")["task"]["x"][0, 0].ravel(), [1, 2, 3])


def test_item117_time_vec_common_with_the_onset_at_trigger_time_sec():
    # time_vec was the sample numbers of the last trial / fs (51:1550 here)
    rng = np.random.default_rng(3)
    trials = [rng.standard_normal(2000) for _ in range(3)]  # 4 s: the synchronized trials are whole
    ens, _, trig, tv = trigger_synch(trials, 500, [1, 1.2, 1.1], 2)
    np.testing.assert_array_equal(tv, np.arange(1, 1501) / 500)
    assert tv.shape == (ens.shape[1],)
    assert tv[round(trig * 500) - 1] == trig  # the onsets sit at trigger_time_sec
    tv2 = trigger_synch([trials[k] for k in (1, 2, 0)], 500, [1.2, 1.1, 1], 2)[3]
    np.testing.assert_array_equal(tv2, tv)  # independent of the trial order
    np.testing.assert_array_equal(trigger_avg_erp(trials, 500, "alpha", [1, 1.2, 1.1], 2)[3], tv)
    np.testing.assert_array_equal(trigger_avg_tf_erp(trials, 500, [1, 1.2, 1.1], 2, "NBCH")[3], tv)


def test_item120_phase_est_scale_invariant():
    # the dither was absolute (1e-4): at a scale of 1e-5 the amplitude was 13 times too large
    from oset.eeg.phase import phase_est_tfp

    t = np.arange(2500) / 250
    x = np.cos(2 * np.pi * 10 * t) + 0.3 * np.cos(2 * np.pi * 3 * t)
    oset_rng(1)
    p1, f1, a1, _ = phase_est(x, 250, 10, 4, 5)
    oset_rng(1)
    q1, g1, b1 = phase_est_tfp(x, 250, 10, 4, None, None, None, 5)
    for c in (1e-5, 1e3):
        oset_rng(1)
        p, f, a, _ = phase_est(c * x, 250, 10, 4, 5)
        np.testing.assert_allclose(a / c, a1, rtol=1e-8)
        np.testing.assert_allclose(p, p1, rtol=0, atol=1e-8)
        np.testing.assert_allclose(f, f1, rtol=0, atol=1e-6)
        oset_rng(1)
        q, g, b = phase_est_tfp(c * x, 250, 10, 4, None, None, None, 5)
        np.testing.assert_allclose(b / c, b1, rtol=1e-8)
        np.testing.assert_allclose(q, q1, rtol=0, atol=1e-8)
        np.testing.assert_allclose(g, g1, rtol=0, atol=1e-6)
    oset_rng(1)
    p0, f0, a0, _ = phase_est(np.zeros(500), 250, 10, 4, 2)  # all-zero band signal: no dither
    assert not (p0.any() or f0.any() or a0.any())


def _msc(*args):
    """Mean MSC of channels 1 and 2 over the steps of pw_coherence (its 'noplot' warning silenced)."""
    import warnings

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        C = pw_coherence(*args)
    return np.mean([c[0, 1] for c in C])


def test_item121_pw_coherence_bias_and_band_bins():
    # two Welch segments per step and the mean over all the bins (about 0.54 for
    # independent noise, 0.80 for a coherent in-band sinusoid)
    fs = 512.0
    n = int(6 * fs)
    t = np.arange(n) / fs
    rng = np.random.default_rng(121)
    white = [rng.standard_normal((2, n)) for _ in range(5)]
    sines = [np.sin(2 * np.pi * 20 * t + rng.uniform(0, 2 * np.pi)) for _ in range(5)]
    coherent = [np.vstack([s, s]) + 0.1 * w for s, w in zip(sines, white)]
    oob = sum(np.cos(2 * np.pi * f * t) for f in np.arange(45.3, 250, 12.7))  # outside [12, 32]
    leak = [np.vstack([10 * oob, 10 * oob]) + w for w in white]
    # K = 9 segments of 0.2 s with 50% overlap in each 1-s step: about 1/K for (almost) white
    # band signals, higher for the narrow default band (correlated segments), far below 0.5
    k = (513 - 51) // (102 - 51)
    assert k == 9
    wide = _msc(white, fs, 3, [20, 230], [-2, 2], "noplot")
    assert 0.7 / k < wide < 1.5 / k
    base = _msc(white, fs, 3, [12, 32], [-2, 2], "noplot")
    assert 0.7 / k < base < 0.3
    assert _msc(coherent, fs, 3, [18, 22], [-2, 2], "noplot") > 0.99
    # strong coherent components outside freq_rng do not enter the band average
    assert _msc(leak, fs, 3, [12, 32], [-2, 2], "noplot") == pytest.approx(base, abs=0.01)
    # fewer segments, more bias: seg_len and overlap are inputs
    assert _msc(white, fs, 3, [12, 32], [-2, 2], "noplot", 0.5, 0) > base + 0.1
    with pytest.raises(ValueError, match="no frequency bin"):
        pw_coherence(white, fs, 3, [20.1, 20.2], [-2, 2], "noplot", 0.2, 0.5)
    with pytest.raises(ValueError, match="overlap"):
        pw_coherence(white, fs, 3, [12, 32], [-2, 2], "noplot", 0.2, 1)
    with pytest.raises(ValueError, match="seg_len"):
        pw_coherence(white, fs, 3, [12, 32], [-2, 2], "noplot", 2, 0.5)


def test_sig_trend_needs_three_samples():
    # audit 07-09 (v5.1.0): the help said two samples; a two-sample input raised inside findpeaks
    with pytest.raises(ValueError, match="sig_trend: sig must have at least three samples"):
        sig_trend([1.0, 2.0])
    tr, loc = sig_trend([1.0, 3.0, 2.0])
    assert tr.size == 0 and loc.size == 0
    tr, loc = sig_trend(np.array([1.0, 3.0, 2.0, 4.0])[:, None])
    np.testing.assert_array_equal(tr, [2.5])
    np.testing.assert_array_equal(loc, [2])
