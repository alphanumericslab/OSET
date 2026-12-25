"""
vcg_construction - Vectorcardiogram (VCG): the Frank X, Y, Z leads from a set of ECG leads, by least squares through
their lead vectors or by a published 12-lead transform.

Each ECG lead is modeled by a lead vector L (Burger and van Milaan 1948): its voltage is the projection of the heart
vector H on L, v = L . H. For the k leads used, v = L @ H with L the k x 3 matrix of their lead vectors, and the VCG
is the least-squares estimate of the heart vector, vcg = pinv(L) @ ecg. The lead vectors are expressed in the Frank
frame (Frank 1956): X toward the subject's left, Y toward the feet, Z toward the back. The default lead vectors are
those of Dower et al. (1980, Table I) for the 12 standard leads, and the orthogonal unit vectors [1, 0, 0],
[0, 1, 0], [0, 0, 1] for the Frank leads Vx, Vy, Vz; custom lead vectors replace them lead by lead.

Edenbrandt and Pahlm (1988) derived the inverse Dower matrix as the least-squares inverse (A'A)^-1 A' of the same
Dower lead vectors A of I, II, V1-V6. With these leads (or all 12, see Notes) the default method therefore equals
the "inverse_dower" method up to the three-decimal rounding of the published matrix (largest coefficient difference
4.9e-4), and it extends that reconstruction to any lead set whose lead vectors span three dimensions (e.g. V1-V6
with II and aVF, or Vx, Vy, Vz).

Methods:
    "lead_vectors"      (default) least-squares estimate of the heart vector through the lead vectors of the leads
                        given (see above).
    "inverse_dower"     inverse Dower matrix (Edenbrandt and Pahlm 1988).
    "kors"              Kors regression matrix (Kors et al. 1990; Kors 1992, Table 1C).
    "quasi_orthogonal"  Kors quasi-orthogonal leads: X = V6, Y = II, Z = -0.5 V2 (Kors et al. 1990; Kors 1992,
                        Table 1A).
    "matrix"            a custom 3 x k transform with the names of its k leads.
    The published matrices give each Frank lead as a weighted sum of the eight independent leads I, II, V1-V6,
    vcg = M @ ecg[leads], and need all eight ("quasi_orthogonal" included; use "matrix" for fewer leads). Their
    coefficients follow the same Frank frame: X positive to the left (+0.54 V6, +0.38 I in Kors), Y positive
    inferior (+0.93 II), Z positive posterior (-0.43 V1: the anterior forces that make V1 positive give a negative
    Z).

Notes:
    Lead selection ("lead_vectors"). III, aVR, aVL and aVF are linear combinations of I and II (Einthoven's law,
    Goldberger's equations), so the six limb leads carry two independent signals. At most two limb leads are used:
    the first two with linearly independent lead vectors in the order I, II, III, aVF, aVL, aVR; the other limb
    leads are ignored. Fitting all six would add no information and would weight the frontal plane more than the
    chest leads in the least-squares fit; with this rule the 12 leads give the same VCG as I, II, V1-V6. The chest
    leads and Vx, Vy, Vz are always used.

    Custom lead vectors are used as given, not normalized: since v = L . H, their scale sets the unit of the VCG
    relative to the leads. When a custom I or II is given, the default vectors of III, aVR, aVL and aVF are derived
    from the I and II in use (III = II - I, aVR = -(I + II)/2, aVL = (I - III)/2, aVF = (II + III)/2); otherwise
    they are the Table I values, which equal these derivations to three decimals.

    Legacy option. legacy=True runs the original (2023) "lead_vectors" method unchanged, with its plots: approximate
    unit lead vectors in its own frame (x anterior, y to the left, z up), and the sum of the leads weighted by
    their lead vectors divided by the sum of these lead vectors. This is not a projection: an axis that no lead
    vector touches gives NaN, and the result changes with the lead set. It is kept to reproduce earlier results
    and has no effect on the matrix methods.

    Input orientation. ecg is leads x samples. A 1-D array is one lead, and so is a single row; a single column
    is one lead when one lead name is given (k names make it k leads of one sample).

    Errors (ValueError): an unknown method or lead name, a lead name given twice, a number of lead names that
    differs from the number of leads, a malformed custom lead vector, lead vectors of the leads used that span
    fewer than three dimensions, a matrix of the wrong size, or a lead the transform reads that is not given.

References:
    H.C. Burger, J.B. van Milaan, Heart-vector and leads. Part III: geometrical representation, Br Heart J
    1948;10:229-233, doi:10.1136/hrt.10.4.229.
    E. Frank, An accurate, clinically practical system for spatial vectorcardiography, Circulation
    1956;13:737-749, doi:10.1161/01.cir.13.5.737.
    G.E. Dower, H.B. Machado, J.A. Osborne, On deriving the electrocardiogram from vectorcardiographic leads, Clin
    Cardiol 1980;3:87-95, doi:10.1002/clc.1980.3.2.87 (Table I).
    L. Edenbrandt, O. Pahlm, Vectorcardiogram synthesized from a 12-lead ECG: superiority of the inverse Dower
    matrix, J Electrocardiol 1988;21:361-367, doi:10.1016/0022-0736(88)90113-6.
    J.A. Kors, G. van Herpen, A.C. Sittig, J.H. van Bemmel, Reconstruction of the Frank vectorcardiogram from
    standard electrocardiographic leads: diagnostic comparison of different methods, Eur Heart J
    1990;11:1083-1092, doi:10.1093/oxfordjournals.eurheartj.a059647.
    J.A. Kors, PhD thesis, Erasmus University Rotterdam, 1992, Table 1.
    J. Vondrak, M. Penhaker, Statistical evaluation of transformation methods accuracy on derived pathological
    vectorcardiographic leads, IEEE J Transl Eng Health Med 2022;10:1900309, doi:10.1109/JTEHM.2022.3167009
    (secondary source of the Kors and inverse Dower coefficients, Tables 1 and 2).

Revision History:
    2023: First release.
    2026: Python implementation. Custom lead vectors are used when given; methods "inverse_dower", "kors",
          "quasi_orthogonal" and "matrix".
    2026: "lead_vectors" is the least-squares reconstruction through the Dower lead vectors in the Frank frame; the
          2023 method is kept under legacy=True.
    2026: The matrix methods find their leads by name with case and '_' ignored, as "lead_vectors" does (they
          required the exact name).

Authors:
    Reza Sameni, 2023
    Reza Sameni, 2026 (update)

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

METHODS = ("lead_vectors", "inverse_dower", "kors", "quasi_orthogonal", "matrix")
N_FRANK_LEADS = 3       # count: the rows X, Y, Z of a transform

#: the eight independent leads the published matrices read, in the order of their columns
INDEPENDENT_LEADS = ("I", "II", "V1", "V2", "V3", "V4", "V5", "V6")

#: Kors regression matrix (unitless weights; rows X, Y, Z; columns INDEPENDENT_LEADS)
KORS_MATRIX = np.array([
    [0.38, -0.07, -0.13, 0.05, -0.01, 0.14, 0.06, 0.54],
    [-0.07, 0.93, 0.06, -0.02, -0.05, 0.06, -0.17, 0.13],
    [0.11, -0.23, -0.43, -0.06, -0.14, -0.20, -0.11, 0.31],
])

#: inverse Dower matrix (unitless weights; rows X, Y, Z; columns INDEPENDENT_LEADS), Edenbrandt and Pahlm 1988.
#: Their appendix prints the X weight of II as 0.010; their text and pinv of the Dower lead vectors give -0.010.
INVERSE_DOWER_MATRIX = np.array([
    [0.156, -0.010, -0.172, -0.074, 0.122, 0.231, 0.239, 0.194],
    [-0.227, 0.887, 0.057, -0.019, -0.106, -0.022, 0.041, 0.048],
    [0.022, 0.102, -0.229, -0.310, -0.246, -0.063, 0.055, 0.108],
])

#: Kors quasi-orthogonal leads X = V6, Y = II, Z = -0.5 V2 as a matrix (rows X, Y, Z; columns INDEPENDENT_LEADS)
QUASI_ORTHOGONAL_MATRIX = np.array([
    [0, 0, 0, 0, 0, 0, 0, 1.0],
    [0, 1.0, 0, 0, 0, 0, 0, 0],
    [0, 0, 0, -0.5, 0, 0, 0, 0],
])

MATRICES = {"inverse_dower": INVERSE_DOWER_MATRIX, "kors": KORS_MATRIX,
            "quasi_orthogonal": QUASI_ORTHOGONAL_MATRIX}

#: the leads of the "lead_vectors" method
LEADS = ("I", "II", "III", "aVR", "aVL", "aVF", "V1", "V2", "V3", "V4", "V5", "V6", "Vx", "Vy", "Vz")

#: default lead vectors (rows [X, Y, Z], Frank frame) of LEADS. Dower, Machado and Osborne 1980, Table I: the
#: coefficients of the Frank X, Y, Z leads in each derived lead (electrodes at the level of the fourth interspace
#: at the sternum, subject supine). Vx, Vy, Vz: Frank 1956, orthogonal lead vectors of equal length.
DEFAULT_LEAD_VECTORS = np.array([
    [0.632, -0.235, 0.059],     # I
    [0.235, 1.066, -0.132],     # II
    [-0.397, 1.301, -0.191],    # III
    [-0.434, -0.415, 0.037],    # aVR
    [0.515, -0.768, 0.125],     # aVL
    [-0.081, 1.184, -0.162],    # aVF
    [-0.515, 0.157, -0.917],    # V1
    [0.044, 0.164, -1.387],     # V2
    [0.882, 0.098, -1.277],     # V3
    [1.213, 0.127, -0.601],     # V4
    [1.125, 0.127, -0.086],     # V5
    [0.831, 0.076, 0.230],      # V6
    [1.0, 0.0, 0.0],            # Vx
    [0.0, 1.0, 0.0],            # Vy
    [0.0, 0.0, 1.0],            # Vz
])

#: the limb leads in their order of preference (at most two, with independent lead vectors, are used)
LIMB_ORDER = ("I", "II", "III", "aVF", "aVL", "aVR")
N_LIMB_USED = 2         # count: independent signals in the six limb leads


def vcg_construction(ecg, lead_names, lead_vectors=None, plot_flag=None, method="lead_vectors", matrix=None,
                     matrix_leads=None, legacy=False):
    """Construct the VCG (Frank X, Y, Z) from ECG leads.

    Parameters
    ----------
    ecg : array_like
        ECG, leads x samples (see the module help, Notes, for 1-D and single-column input).
    lead_names : list of str
        The lead names, one per lead of ``ecg``. Method "lead_vectors": I, II, III, aVR, aVL, aVF, V1-V6, Vx, Vy,
        Vz, case-insensitive, '_' ignored, each at most once. The matrix methods find the leads they read by name
        (I, II, V1-V6, or ``matrix_leads``; case-insensitive, '_' ignored) and ignore the others.
    lead_vectors : dict, optional
        Custom lead vectors: key = lead name as written above (case-sensitive), value = 3-element [X, Y, Z] in
        the Frank frame, used as given, e.g. {'V1': [-0.5, 0.2, -0.9]}. Leads not given (or given an empty
        vector) keep their default vectors (see the module help, Notes). Default None. Method "lead_vectors" only.
    plot_flag : bool, optional
        True plots the lead vectors (method "lead_vectors") and the VCG loop. Default False (None also gives
        False).
    method : {"lead_vectors", "inverse_dower", "kors", "quasi_orthogonal", "matrix"}, optional
        Construction method (see the module help). Default "lead_vectors".
    matrix : array_like, optional
        Custom 3 x k transform (unitless weights), method "matrix".
    matrix_leads : sequence of str, optional
        The k lead names of the columns of ``matrix`` (required with method "matrix").
    legacy : bool, optional
        True runs the original (2023) "lead_vectors" method (see the module help, Notes). Default False. No
        effect on the matrix methods.

    Returns
    -------
    vcg : ndarray
        3 x samples: Frank X (left +), Y (inferior +), Z (posterior +), in the unit of ``ecg`` (the legacy
        method uses its own frame).

    Raises
    ------
    ValueError
        Invalid method, lead names, lead vectors or matrix (see the module help, Notes).
    TypeError
        ``lead_vectors`` neither None nor a dict.
    """
    if method not in METHODS:
        raise ValueError(f"unknown VCG method '{method}' ({', '.join(METHODS)})")
    if method == "lead_vectors" and legacy:
        return _vcg_lead_vectors_legacy(ecg, lead_names, lead_vectors, plot_flag)

    x, names = _leads_by_samples(ecg, lead_names)
    if method == "lead_vectors":
        lv = _lead_vector_table(lead_vectors)
        vcg = _vcg_lead_vectors(x, names, lv)
    else:
        vcg = _vcg_matrix(x, names, method, matrix, matrix_leads)

    if plot_flag:
        if method == "lead_vectors":
            _plot_lead_vectors(lv)
        _plot_vcg_loop(vcg)
    return vcg


def _leads_by_samples(ecg, lead_names):
    """The ECG as a leads x samples float array and the lead names as a list, one name per lead. A 1-D array or a
    single row is one lead; a single column is one lead when one name is given, as the samples of that lead."""
    x = np.atleast_2d(np.asarray(ecg, dtype=float))
    names = [lead_names] if isinstance(lead_names, str) else list(lead_names)
    if x.shape[1] == 1 and len(names) == 1:
        x = x.T
    if len(names) != x.shape[0]:
        raise ValueError(f"{len(names)} lead names for {x.shape[0]} rows")
    return x, names


def _lead_vector_table(lead_vectors):
    """The lead vectors of LEADS (rows [X, Y, Z], Frank frame): the defaults, replaced by the custom vectors given.
    A custom I or II also replaces the defaults of III, aVR, aVL and aVF that are not given, by their Einthoven and
    Goldberger combinations of the I and II in use, so that the limb leads stay consistent."""
    lv = DEFAULT_LEAD_VECTORS.copy()
    # None or an empty array (MATLAB []) means all defaults.
    if lead_vectors is None or (not isinstance(lead_vectors, dict) and np.size(lead_vectors) == 0):
        return lv
    if not isinstance(lead_vectors, dict):
        raise TypeError("lead_vectors must be a dict of 3-element lead vectors")
    given = [False] * len(LEADS)
    for name, v in lead_vectors.items():
        if name not in LEADS:
            raise ValueError(f"unknown lead in lead_vectors: {name}")
        if v is None or np.size(v) == 0:
            continue
        v = np.asarray(v)
        if not np.issubdtype(v.dtype, np.number) or v.size != N_FRANK_LEADS:
            raise ValueError(f"the lead vector of {name} must have 3 elements")
        k = LEADS.index(name)
        lv[k] = v.astype(float).ravel()
        given[k] = True
    # III = II - I (Einthoven); aVR, aVL, aVF from I, II, III (Goldberger).
    if given[0] or given[1]:
        I, II = lv[0].copy(), lv[1].copy()
        III = II - I
        derived = (III, -(I + II) / 2, (I - III) / 2, (II + III) / 2)  # III, aVR, aVL, aVF
        for j in range(4):
            if not given[2 + j]:
                lv[2 + j] = derived[j]
    return lv


def _vcg_lead_vectors(x, names, lv):
    """Least-squares heart vector of the leads x (rows named by names) through their lead vectors lv, after the
    selection of at most two limb leads."""
    lead_of_row = _lead_indices(names)
    used = _select_limb_leads(lv, lead_of_row)
    rows = [ch for ch in range(len(names)) if used[ch]]
    return _least_squares(lv[[lead_of_row[ch] for ch in rows]], x[rows], [LEADS[lead_of_row[ch]] for ch in rows])


def _lead_indices(names):
    """The index in LEADS of the lead of each row (case and '_' ignored); an unknown or repeated lead is an error."""
    lower = [lead.lower() for lead in LEADS]
    lead_of_row = []
    for name in names:
        key = name.replace("_", "").lower()
        if key not in lower:
            raise ValueError(f"undefined lead name: {name}")
        k = lower.index(key)
        if k in lead_of_row:
            raise ValueError(f"lead {LEADS[k]} is given more than once")
        lead_of_row.append(k)
    return lead_of_row


def _select_limb_leads(lv, lead_of_row):
    """Which rows enter the fit: every chest and Frank lead, and at most two limb leads, the first ones in LIMB_ORDER
    whose lead vectors are linearly independent. The six limb leads carry two independent signals, so further limb
    leads add no information and would only weight the frontal plane more in the fit."""
    used = [True] * len(lead_of_row)
    limb_rows = []
    for lead in LIMB_ORDER:
        if LEADS.index(lead) not in lead_of_row:
            continue
        ch = lead_of_row.index(LEADS.index(lead))
        # A limb lead is kept while fewer than two are kept and its lead vector raises their rank.
        if len(limb_rows) < N_LIMB_USED and _matrix_rank(lv[[lead_of_row[r] for r in limb_rows + [ch]]]) > len(limb_rows):
            limb_rows.append(ch)
        else:
            used[ch] = False
    return used


def _least_squares(L, x, leads):
    """The heart vector H that best explains the leads, x = L @ H in the least-squares sense: H = pinv(L) @ x. It is
    unique only when the lead vectors L span three dimensions; leads names the rows of L for the error message. With
    the Dower lead vectors of I, II, V1-V6, pinv(L) is the inverse Dower matrix (Edenbrandt and Pahlm 1988)."""
    r = _matrix_rank(L)
    if r < N_FRANK_LEADS:
        raise ValueError(f"the lead vectors of the leads used ({', '.join(leads)}) span {r} dimension(s); "
                         f"three independent lead vectors are needed")
    return np.linalg.pinv(L) @ x


def _matrix_rank(a):
    """Numerical rank, as MATLAB rank: the number of singular values above max(size) * eps(largest one)."""
    a = np.asarray(a, dtype=float)
    if a.size == 0:
        return 0
    s = np.linalg.svd(a, compute_uv=False)
    return int(np.sum(s > max(a.shape) * np.spacing(s.max())))


def _vcg_matrix(x, names, method, matrix, matrix_leads):
    """Frank X, Y, Z as a linear transform of named leads: a published matrix reads I, II, V1-V6, a custom matrix
    the leads of matrix_leads. Each Frank lead is the weighted sum of the leads in its row of the matrix."""
    if method != "matrix":
        m, leads = MATRICES[method], INDEPENDENT_LEADS
    else:
        if matrix is None or matrix_leads is None:
            raise ValueError("method 'matrix' needs matrix and matrix_leads")
        m = np.asarray(matrix, dtype=float)
        leads = (matrix_leads,) if isinstance(matrix_leads, str) else tuple(matrix_leads)
        if m.shape != (N_FRANK_LEADS, len(leads)):
            raise ValueError(f"the matrix must be {N_FRANK_LEADS} x {len(leads)}, got "
                             f"{' x '.join(str(n) for n in np.atleast_2d(m).shape)}")
    # Leads are found by name (case and '_' ignored), in the column order of the matrix.
    keys = [str(n).replace("_", "").lower() for n in names]
    missing = [lead for lead in leads if lead.replace("_", "").lower() not in keys]
    if missing:
        raise ValueError(f"the transform reads lead(s) {', '.join(missing)}, which are not given")
    rows = np.stack([x[keys.index(lead.replace("_", "").lower())] for lead in leads])
    return m @ rows


def _plot_lead_vectors(lv):
    """The lead vectors of LEADS as arrows from the origin, in the Frank frame."""
    import matplotlib.pyplot as plt

    ax = plt.figure().add_subplot(projection="3d")
    for k, lead in enumerate(LEADS):
        # Limb leads solid and thin, chest leads dashed, Frank leads dotted.
        style = "-" if k < 6 else ("--" if k < 12 else ":")
        ax.quiver(0, 0, 0, *lv[k], linestyle=style, linewidth=1 if k < 6 else 2, color=f"C{k % 10}", label=lead)
    ax.legend()
    ax.set_xlabel("X (left)")
    ax.set_ylabel("Y (foot)")
    ax.set_zlabel("Z (back)")
    ax.set_title("ECG lead vectors (Frank frame)")


def _plot_vcg_loop(vcg):
    """The VCG loop in the Frank frame."""
    import matplotlib.pyplot as plt

    ax = plt.figure().add_subplot(projection="3d")
    ax.plot(*vcg)
    ax.set_xlabel("X (left)")
    ax.set_ylabel("Y (foot)")
    ax.set_zlabel("Z (back)")
    ax.set_title("Reconstructed VCG")


def _legacy_unit(lead_vectors, name, default):
    """Legacy method: the custom lead vector of name if given (non-empty), else the default, scaled to unit length."""
    v = lead_vectors.get(name)
    v = np.asarray(v if v is not None and np.size(v) > 0 else default, dtype=float).ravel()
    return v / np.linalg.norm(v)


def _vcg_lead_vectors_legacy(ecg, lead_names, lead_vectors, plot_flag):
    """The original (2023) "lead_vectors" method (legacy=True), unchanged: approximate unit lead vectors in its own
    frame (x anterior, y to the left, z up), and the sum of the leads weighted by their lead vectors divided, axis
    by axis, by the sum of these lead vectors (NaN on an axis no lead vector touches)."""
    lv = lead_vectors or {}
    # Approximate electrode directions (https://www.3decgleads.com/ecg-leads; Eldridge et al. 2014, SCST ECG
    # recording guidelines; https://ecgwaves.com/topic/ekg-ecg-leads-electrodes-systems-limb-chest-precordial/).
    V = {
        "v1": _legacy_unit(lv, "V1", [10, -10, 60]), "v2": _legacy_unit(lv, "V2", [10, 10, 60]),
        "v3": _legacy_unit(lv, "V3", [15, 15, 60]), "v4": _legacy_unit(lv, "V4", [20, 25, 60]),
        "v5": _legacy_unit(lv, "V5", [20, 35, 60]), "v6": _legacy_unit(lv, "V6", [20, 45, 60]),
    }
    # Frontal plane: I along y, II at 60 degrees below it; III, aVL, aVR, aVF by Einthoven and Goldberger.
    I = _legacy_unit(lv, "I", [0, 1, 0])
    II = _legacy_unit(lv, "II", [0, np.cos(np.pi / 3), -np.sin(np.pi / 3)])
    III = _legacy_unit(lv, "III", II - I)
    V.update(i=I, ii=II, iii=III, avl=_legacy_unit(lv, "aVL", (I - III) / 2),
             avr=_legacy_unit(lv, "aVR", -(I + II) / 2), avf=_legacy_unit(lv, "aVF", (II + III) / 2),
             vx=_legacy_unit(lv, "Vx", [1, 0, 0]), vy=_legacy_unit(lv, "Vy", [0, 1, 0]),
             vz=_legacy_unit(lv, "Vz", [0, 0, 1]))
    # Sum of the leads weighted by their lead vectors, divided axis by axis by the sum of these lead vectors.
    ecg = np.atleast_2d(np.asarray(ecg, dtype=float))
    vcg = np.zeros((3, ecg.shape[1]))
    mean_lead = np.zeros(3)
    for ch, name in enumerate(list(lead_names)[:ecg.shape[0]]):
        key = name.replace("_", "").lower()
        if key not in V:
            raise ValueError(f"undefined lead name: {name}")
        vcg += np.outer(V[key], ecg[ch])
        mean_lead += V[key]
    vcg = vcg / mean_lead[:, None]
    if plot_flag:
        import matplotlib.pyplot as plt

        ax = plt.figure().add_subplot(projection="3d")
        for k in ("v1", "v2", "v3", "v4", "v5", "v6", "i", "ii", "iii", "avl", "avr", "avf", "vx", "vy", "vz"):
            ax.quiver(0, 0, 0, *V[k], label=k)
        ax.legend()
        ax.set_title("ECG lead vectors")
        ax = plt.figure().add_subplot(projection="3d")
        ax.plot(*vcg)
        ax.set_title("Reconstructed VCG")
    return vcg
