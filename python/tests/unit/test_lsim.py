"""LSIM ECG delineation chain: fuzzy c-means, the chmm-lsim functions, the delineators and the
feature-extraction runners."""

import csv

import numpy as np
import pytest
import scipy.io as sio
from reference import REF

from oset._compat import rng as oset_rng
from oset.ecg.delineation import ecg_delineate_lsim, ecg_delineate_lsim_long, lsim_fit_detect
from oset.ecg.features import (
    ecg_angle_features,
    extract_ecg_features,
    extract_ecg_features_leadwise,
    extract_ecg_features_multileads,
    load_and_preprocess_ecg,
)
from oset.generic.machine_learning import (
    chmm_cartesian_product,
    em_lsim,
    fuzzy_c_means,
    gmm_pdf,
    gmm_pdf_fast,
    im_para_eqhmm,
    viterbi_chmm,
)

pytestmark = pytest.mark.unit
SAMPLES = REF.parents[1] / "datasets" / "sample-data"
LEADS = ["I", "II", "III", "aVR", "aVL", "aVF", "V1", "V2", "V3", "V4", "V5", "V6"]


def _model():
    tr = np.array([[0.9, 0.1], [0.0, 1.0]])
    gmm = [[{"P": np.array([1.0]), "sigma": [np.array([0.01])], "mu": [np.array([0.05])]},
            {"P": np.array([1.0]), "sigma": [np.array([0.1])], "mu": [np.array([1.5])]}],
           [{"P": np.array([1.0]), "sigma": [np.array([0.01])], "mu": [np.array([0.1])]},
            {"P": np.array([1.0]), "sigma": [np.array([0.1])], "mu": [np.array([2.5])]}]]
    return {"transition_matrices_IM_cell": [[tr, tr], [tr, tr]],
            "pi_0_lsim": [np.array([1.0, 0.0]), np.array([1.0, 0.0])],
            "coupling_tetha_IM": np.full((2, 2), 0.5), "gmm_para_lsim": gmm}


def _two_state(n=40, k=15, seed=0):
    r = np.random.default_rng(seed)
    d = np.r_[0.1 * r.random(k), 1 + r.random(n - k)]
    s = np.r_[0.2 * r.random(k), 2 + r.random(n - k)]
    return d, s


def test_fuzzy_c_means_separates_blobs():
    r = np.random.default_rng(1)
    X = np.vstack([r.standard_normal((40, 2)), r.standard_normal((40, 2)) + 6])
    oset_rng(0)
    _, U, obj = fuzzy_c_means(X, 2, 2.0, 100)
    np.testing.assert_allclose(U.sum(axis=0), 1)
    label = np.argmax(U, axis=0)
    assert len(set(label[:40])) == 1 and len(set(label[40:])) == 1 and label[0] != label[-1]
    assert np.all(np.diff(obj) <= 1e-9)  # the objective decreases
    with pytest.raises(ValueError):
        fuzzy_c_means(X, 2, 1.0)
    with pytest.raises(ValueError):
        fuzzy_c_means(X[:1], 2)


def _fcm(X, m, scale, max_iter=10, min_improvement=1e-5):
    """fuzzy_c_means of scale * X from the MATLAB stream state 0, the stopping threshold (units^2 at scale 1)
    scaled with the data, centers sorted; (centers / scale, memberships in the order of the sorted centers)."""
    oset_rng(0)
    centers, U, _ = fuzzy_c_means(scale * X, 2, m, max_iter, min_improvement * scale ** 2)
    order = np.argsort(centers[:, 0])
    return centers[order] / scale, U[order]


@pytest.mark.parametrize("m", [1.001, 1.01, 2.0])
def test_fuzzy_c_means_is_scale_invariant(m):
    # x and 1000 x (e.g. mV and uV): the same centers (relative) and memberships; with an exponent close to 1 the
    # terms dist^(-2/(m-1)) underflow at 1000 x, which made every center and membership NaN (pre-release review,
    # item 17); the default exponent 2 is the control
    X = np.array([[0.0], [10.0], [20.0], [30.0]])
    c1, U1 = _fcm(X, m, 1.0)
    for scale in (1e-3, 1e3, 1e6):
        c, U = _fcm(X, m, scale)
        assert np.all(np.isfinite(c)) and np.all(np.isfinite(U))
        np.testing.assert_allclose(U.sum(axis=0), 1, rtol=0, atol=1e-12)
        np.testing.assert_allclose(c, c1, rtol=1e-9, atol=0)
        np.testing.assert_allclose(U, U1, rtol=0, atol=1e-9)
    if m < 2:
        np.testing.assert_allclose(c1[:, 0], [5.0, 25.0], rtol=1e-9)


@pytest.mark.parametrize("scale", [1.0, 1e100])
def test_fuzzy_c_means_ties(scale):
    # an observation midway between two symmetric clusters has memberships 1/2 and 1/2 (exponent 1.5, where this
    # symmetric partition is stable); at 1e100 every dist^-4 underflows and the memberships come from the
    # distances relative to the nearest center. Iterated to a tight threshold (the tie is reached at convergence).
    X = np.array([[0.0], [1.0], [5.0], [9.0], [10.0]])
    tight = 1e-14                                    # units^2 at scale 1
    conv = 1e-6                                      # unitless: agreement reached at that threshold
    c, U = _fcm(X, 1.5, scale, 500, tight)
    assert np.all(np.isfinite(U)) and np.all(np.isfinite(c))
    np.testing.assert_allclose(U.sum(axis=0), 1, rtol=0, atol=1e-12)
    np.testing.assert_allclose(U[:, 2], [0.5, 0.5], rtol=0, atol=conv)
    np.testing.assert_allclose(c[0, 0] + c[1, 0], 10.0, rtol=conv)        # symmetric about 5
    c1, U1 = _fcm(X, 1.5, 1.0, 500, tight)
    np.testing.assert_allclose(c, c1, rtol=conv)
    np.testing.assert_allclose(U, U1, rtol=0, atol=conv)


@pytest.mark.parametrize("scale", [1.0, 1e3])
def test_fuzzy_c_means_observation_on_a_center(scale):
    # observations exactly on a center (repeated values) get full membership of it, at any scale
    X = np.array([[0.0], [0.0], [0.0], [10.0], [10.0], [10.0]])
    c, U = _fcm(X, 1.01, scale, max_iter=50)
    assert np.all(np.isfinite(U)) and np.all(np.isfinite(c))
    np.testing.assert_allclose(c[:, 0], [0.0, 10.0], rtol=0, atol=1e-9)
    np.testing.assert_allclose(U, [[1, 1, 1, 0, 0, 0], [0, 0, 0, 1, 1, 1]], rtol=0, atol=1e-12)


def test_gmm_pdfs_agree_and_marginalize_missing_values():
    P = np.array([[[0.3, 0.7], [1.0, 0.0]]])  # 1 channel, 2 states, 2 components
    mu = np.array([[[0.0, 1.0], [2.0, 0.0]], [[0.5, -1.0], [0.0, 0.0]]])  # D = 2
    var = np.array([[[1.0, 2.0], [0.5, 1.0]], [[0.4, 1.5], [1.0, 1.0]]])
    full = np.zeros((2, 2, 2, 2))
    for s in range(2):
        for k in range(2):
            full[:, :, s, k] = np.diag(var[:, s, k])
    Y = np.array([[0.1, 1.2, np.nan, 2.0], [0.4, -0.3, 0.2, np.nan]])
    a, ca = gmm_pdf_fast(P, mu, var, Y, [2], [0, 2], [2])
    b, cb = gmm_pdf(P, mu, full, Y, [2], [0, 2], [2])
    np.testing.assert_allclose(a, b, rtol=1e-12)
    np.testing.assert_allclose(ca, cb, rtol=1e-12)
    assert a.shape == (2, 4) and ca.shape == (2, 2, 4)


def test_gmm_pdf_all_missing_observation_errors():
    # matlab_issues item 107: an observation with all dimensions missing errors in MATLAB
    # (mvnpdf with no columns); the full-covariance port raises too, gmm_pdf_fast does not
    P = np.ones((1, 1, 1))
    mu = np.zeros((2, 1, 1))
    full = np.eye(2).reshape(2, 2, 1, 1)
    Y = np.array([[0.1, np.nan, 0.3], [0.4, np.nan, np.nan]])
    with pytest.raises(ValueError, match="at least one column"):
        gmm_pdf(P, mu, full, Y, [1], [0, 2], [1])
    b, _ = gmm_pdf_fast(P, mu, np.ones((2, 1, 1)), Y, [1], [0, 2], [1])
    assert np.all(np.isfinite(b))


def test_em_lsim_equivalent_hmm_and_viterbi():
    d, s = _two_state()
    res = em_lsim([[d[None]], [s[None]]], [2, 2], [1, 1], 5,
                  {"sigma_diag": 1, "plot": 0, "check_convergence": 1, "left2right": 1}, _model())
    pi0, coupling, trans, gmm, AIC, ll, BIC = res[:7]
    np.testing.assert_allclose(coupling.sum(axis=0), 1)
    assert ll[1] >= ll[0] and len(AIC) == len(BIC) == len(ll)
    pe, ce, te, ge, idx = im_para_eqhmm(pi0, gmm, coupling, trans)[:5]
    np.testing.assert_allclose(te[0].sum(axis=1), 1)
    assert idx.shape == (2, 4) and len(ge[0]) == 4
    _, X = viterbi_chmm(pe, ce, te, ge, [np.vstack([d, s])])
    assert X[0, 0] == 1 and X[0, -1] == 4 and np.flatnonzero(X[0] == 4)[0] == 15
    _, _, tc, _, _ = chmm_cartesian_product(pi0, im_para_eqhmm(pi0, gmm, coupling, trans)[6], gmm)
    np.testing.assert_allclose(tc[0], te[0])
    with pytest.raises(NotImplementedError):
        em_lsim([[d[None]], [s[None]]], [2, 2], [1, 1], 5, {})
    with pytest.raises(KeyError):  # extra.plot required, as in MATLAB (item 107)
        em_lsim([[d[None]], [s[None]]], [2, 2], [1, 1], 5,
                {"sigma_diag": 1, "check_convergence": 1, "left2right": 1}, _model())


def test_lsim_fit_detect_finds_transitions():
    beats, i1, i2 = [], [], []
    for k in range(12, 18):
        d, s = _two_state(30 + k - 12, k, seed=k)
        beats.append(np.vstack([d, s]))
        h = len(d) // 2
        i1.append(beats[-1][:, :h])
        i2.append(beats[-1][:, h - 1:])
    on = lsim_fit_detect(beats, "qrson", i1, i2)
    np.testing.assert_array_equal(on[:, 0], np.arange(13, 19))  # 1-based first active sample
    off = lsim_fit_detect(beats, "off", i1, i2)
    np.testing.assert_array_equal(off[:, 0], np.arange(12, 18))  # last silent sample


def _qtdb_segment():
    rec = sio.loadmat(SAMPLES / "ecg_0005.mat")
    fs = float(rec["fs"].ravel()[0])
    n0 = int(rec["ann_p_on"].min()) - int(fs)
    n1 = int(rec["ann_t_off"].max()) + int(fs)
    return rec, fs, n0, rec["data"][0, n0:n1]


def test_ecg_delineate_lsim_matches_the_expert_annotations():
    rec, fs, n0, x = _qtdb_segment()
    oset_rng(0)
    pos, ef = ecg_delineate_lsim(x, fs)
    assert ef["status"] == "succeeded"
    keys = {"QRSon": "ann_qrs_on", "R": "ann_r", "QRSoff": "ann_qrs_off", "T": "ann_t", "Toff": "ann_t_off"}
    for k, a in keys.items():
        ann = rec[a].ravel() - 1 - n0
        det = pos[k][np.argmin(np.abs(pos["R"][:, None] - (rec["ann_r"].ravel() - 1 - n0)), axis=0)]
        err_ms = 1000 * np.nanmedian(np.abs(det - ann)) / fs
        assert err_ms < 40, (k, err_ms)
    assert np.nanmin(pos["P_score"]) >= 0 and np.nanmax(pos["P_score"]) <= 1
    oset_rng(0)
    pos_long, _ = ecg_delineate_lsim_long(x, fs)
    np.testing.assert_array_equal(pos_long["QRSon"], pos["QRSon"])  # only the T-wave search differs


def test_ecg_delineate_lsim_few_beats_and_bad_options():
    x = np.sin(np.linspace(0, 10, 2000))
    pos, ef = ecg_delineate_lsim(x, 250, [100, 600, 1100])
    assert ef["status"] == "succeeded" and np.all(np.isnan(pos["QRSon"])) and len(pos["R"]) == 3
    with pytest.raises(ValueError):
        ecg_delineate_lsim(x, 250, [100, 600, 1100, 1600], time_prior_mode="bogus")


def test_noisy_cluster_p_blocks_are_averaged_across_beats_only():
    # matlab_issues item 78 (b): the P-wave blocks of a noisy cluster are averaged across its beats (MATLAB
    # movmean(..., [30 30], 1)); a one-beat cluster is unchanged, not smoothed along its samples.
    from oset.ecg.delineation._lsim_delineation import _smooth_cluster_blocks
    r = np.random.default_rng(0)
    blocks, blocks_std = r.random((5, 80)), r.random((5, 80))
    b0, s0 = blocks.copy(), blocks_std.copy()
    _smooth_cluster_blocks(blocks, blocks_std, np.array([3]), [30, 30])
    np.testing.assert_array_equal(blocks, b0)
    np.testing.assert_array_equal(blocks_std, s0)
    rows = np.array([0, 2, 4])  # three beats, all within the +-30-beat window: each row becomes their mean
    _smooth_cluster_blocks(blocks, blocks_std, rows, [30, 30])
    for k in rows:
        np.testing.assert_allclose(blocks[k], b0[rows].mean(axis=0), rtol=1e-12)
        np.testing.assert_allclose(blocks_std[k], s0[rows].mean(axis=0), rtol=1e-12)
    np.testing.assert_array_equal(blocks[[1, 3]], b0[[1, 3]])


def _stub_lsim_fit_detect(fail):
    """Deterministic lsim_fit_detect: the block midpoint, `fail` for the first beat of each 'qrsoff' call."""
    def stub(seg, type_det, init_1, init_2):
        v = np.array([[np.ceil(np.asarray(b).shape[1] / 2)] * 2 for b in seg], dtype=float).reshape(-1, 2)
        if type_det == "qrsoff" and len(v):
            v[0] = fail
        return v
    return stub


def test_failed_lsim_decoding_becomes_the_block_end(monkeypatch):
    # matlab_issues item 77 (kept, TODO in the help): a NaN decoding becomes the last sample of the
    # search block (MATLAB min(length(this_index), NaN)), as a decoding past the block end; no NaN, no flag.
    import oset.ecg.delineation._lsim_delineation as lsim
    _, fs, _, x = _qtdb_segment()
    pos = {}
    for name, fail in [("ok", 5.0), ("nan", np.nan), ("past_end", 1e6)]:
        monkeypatch.setattr(lsim, "lsim_fit_detect", _stub_lsim_fit_detect(fail))
        oset_rng(0)
        pos[name], _ = ecg_delineate_lsim(x, fs)
    for k in ["Pon", "P", "Poff", "QRSon", "QRSoff", "Ton", "T", "Toff"]:
        np.testing.assert_array_equal(pos["nan"][k], pos["past_end"][k])
    np.testing.assert_array_equal(np.isnan(pos["nan"]["QRSoff"]), np.isnan(pos["ok"]["QRSoff"]))
    assert not np.array_equal(pos["nan"]["QRSoff"], pos["ok"]["QRSoff"], equal_nan=True)


def test_delineation_follows_the_global_random_stream():
    # matlab_issues item 139 (kept, TODO in the help): the fuzzy c-means initialization draws from the
    # global stream (oset._compat, MATLAB's rand): the same seed gives the same delineation (also the
    # same as MATLAB), another seed can differ (ecg_0006 lead III, with post-processing: seeds 0 and 2).
    x = sio.loadmat(SAMPLES / "ecg_0006.mat")["data"][2] / 1000
    pos = []
    for seed in [0, 0, 2]:
        oset_rng(seed)
        pos.append(ecg_delineate_lsim(x, 500, None, 1, 1)[0])
    keys = ["Pon", "P", "Poff", "QRSon", "QRSoff", "Ton", "T", "Toff"]
    for k in keys:
        np.testing.assert_array_equal(pos[0][k], pos[1][k])
    assert any(not np.array_equal(pos[0][k], pos[2][k], equal_nan=True) for k in keys)


def test_load_and_preprocess_ecg_and_feature_runners(tmp_path):
    # the OSET MAT-file record ecg_0006 (int16 samples, adc_gain 1000 per mV, units mV)
    data, fs, name = load_and_preprocess_ecg(str(SAMPLES / "ecg_0006.mat"), LEADS)
    val = sio.loadmat(SAMPLES / "ecg_0006.mat")["data"]
    assert name == "ecg_0006" and fs == 500 and data.shape == (12, 5000)
    np.testing.assert_allclose(data, val)  # 1000/mV gain: microvolts
    d2, _, _ = load_and_preprocess_ecg({"name": "ecg_0006.mat", "folder": str(SAMPLES)},
                                       ["V6", "I"])
    np.testing.assert_allclose(d2, val[[11, 0]])
    with pytest.raises(ValueError):
        load_and_preprocess_ecg(str(SAMPLES / "ecg_0006.mat"), ["I", "X"])
    nan18 = np.full(18, np.nan)  # missing aVF, then no data row for aVF (open issue 12)
    np.testing.assert_array_equal(ecg_angle_features(data[:2], fs, 0.5, 40, 0.3, 0.15, ["I", "II"], 1)[0], nan18)
    np.testing.assert_array_equal(
        ecg_angle_features(data[:2], fs, 0.5, 40, 0.3, 0.15, ["I", "II", "aVF"], 1)[0], nan18)
    oset_rng(42)
    table = extract_ecg_features_leadwise("ecg_0006", data[:2] / 1000, fs, 1.2, 1, 0.3, 0.7, 50, 0,
                                          3, ["I", "II"], str(tmp_path))
    assert table["values"].shape == (2, 12 + 2 + 29 + 32 + 12 + 3 + 3 + 50)
    with open(tmp_path / "ecg_0006_features_leadwise.csv") as f:
        rows = list(csv.reader(f))
    assert [r[0] for r in rows] == ["Features", "Descriptions", "Units", "I", "II"]
    oset_rng(42)
    assert extract_ecg_features_multileads("ecg_0006", data, fs, 0.5, 40, 0.3, 0.15, LEADS, 1,
                                           str(tmp_path)) is None
    assert (tmp_path / "ecg_0006_features_multileads.csv").exists()
    with pytest.raises(ValueError):
        extract_ecg_features(str(SAMPLES / "ecg_0006.mat"), str(tmp_path / "out"), Pre_R_peak_segment=0.5)
    with pytest.raises(ValueError):
        extract_ecg_features(str(tmp_path / "missing"), str(tmp_path / "out"))


def test_load_and_preprocess_ecg_oset_record_needs_its_variables(tmp_path):
    rec = sio.loadmat(SAMPLES / "ecg_0006.mat")
    keep = {k: v for k, v in rec.items() if not k.startswith("__") and k != "units"}
    sio.savemat(tmp_path / "no_units.mat", keep, format="4")  # units are never assumed
    with pytest.raises(ValueError, match="units"):
        load_and_preprocess_ecg(str(tmp_path / "no_units.mat"), LEADS)
    one = dict(keep, units=np.array(["mV"]))  # one unit for all the channels
    sio.savemat(tmp_path / "one_unit.mat", one, format="4")
    np.testing.assert_array_equal(load_and_preprocess_ecg(str(tmp_path / "one_unit.mat"), LEADS)[0],
                                  load_and_preprocess_ecg(str(SAMPLES / "ecg_0006.mat"), LEADS)[0])


def test_load_and_preprocess_ecg_wfdb_record_equals_oset_record(tmp_path):
    # the same record written as a WFDB record (format 16, 1000 adu/mV) is read with WFDB-x: same samples
    wfdbx = pytest.importorskip("wfdbx")
    rec = sio.loadmat(SAMPLES / "ecg_0006.mat")
    names = str(rec["channel_names"][0]).split(",")
    wfdbx.write_record(str(tmp_path / "rec"), rec["data"].T.astype(float), 500.0, fmt=16, gains=1000.0,
                       adcres=16, units="mV", names=names)
    for entry in (str(tmp_path / "rec.hea"), {"name": "rec.dat", "folder": str(tmp_path)}):
        d, fs, name = load_and_preprocess_ecg(entry, LEADS)
        assert name == "rec" and fs == 500
        np.testing.assert_array_equal(d, load_and_preprocess_ecg(str(SAMPLES / "ecg_0006.mat"), LEADS)[0])


@pytest.mark.slow
def test_extract_ecg_features_reproduces_the_reference_tables(tmp_path):
    # tests/reference/data/extract_ecg_features/ecg_0006: the MATLAB output for the sample record (default
    # options); the Python CSV writer differs in line endings and writes NaN as "NaN"
    extract_ecg_features(str(SAMPLES / "ecg_0006.mat"), str(tmp_path))
    ref = REF / "data" / "extract_ecg_features" / "ecg_0006"

    def read(path):
        with open(path, newline="") as f:
            rows = list(csv.reader(f))
        values = [[float(v) if v not in ("", "NaN") else np.nan for v in r[1:]] for r in rows[3:]]
        return rows[:3], [r[0] for r in rows[3:]], np.array(values)

    for kind in ("leadwise", "multileads"):
        name = f"{kind}_features/ecg_0006_features_{kind}.csv"
        got, want = read(tmp_path / name), read(ref / name)
        assert got[:2] == want[:2]
        np.testing.assert_array_equal(got[2], want[2])  # exact, NaN at the same places
