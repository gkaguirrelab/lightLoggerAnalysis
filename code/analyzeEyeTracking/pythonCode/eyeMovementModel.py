"""Eye-movement model: label gaze as fixation/VOR, pursuit or saccade, and model it.

Python port of the MATLAB reference implementation in
code/analyzeEyeTracking/matlabCode (fitEyeMovementModel.m, eyeModelParameters.m,
gazeNoiseDeg.m, cleanGazeTrace.m). The algorithm, its options and its outputs
are documented in the header of fitEyeMovementModel.m; this module follows it
step for step, and validatePythonEyeMovementModel.py checks it against the
MATLAB outputs in eyeModelParityFixture.mat. Its settings are read from
derived/eyeModelParameters.mat (written by defineEyeModelParameters.m), as
MATLAB's eyeModelParameters.m reads them.

Differences from MATLAB in form only:
    * sample indices are zero-based (saccade and blink-fill tables: iStart,
      iEnd), so they are one less than MATLAB's;
    * tables are dicts of numpy arrays;
    * least squares, sparse solves, filters and betainc come from numpy/scipy,
      so results agree with MATLAB to rounding, not bit for bit.

MATLAB conventions kept on purpose: round() rounds halves away from zero, max()
and min() skip NaN, median() does not (unless the MATLAB code says omitnan),
var() uses N - 1, and ranges built with ':' and linspace() follow MATLAB's
arithmetic.
"""
from __future__ import annotations

import warnings
from functools import lru_cache
from pathlib import Path

import numpy as np
import scipy.io
import scipy.linalg
import scipy.signal
import scipy.special
from numpy.lib.stride_tricks import sliding_window_view

# ---------------------------------------------------------------------------
# Settings per activity: derived/eyeModelParameters.mat
# ---------------------------------------------------------------------------

PARAMETERS_PATH = Path(__file__).resolve().parents[3] / "derived" / "eyeModelParameters.mat"

# options fitEyeMovementModel takes in addition to the derived settings
# (test and diagnostic options, not tuned)
_EXTRA = dict(
    cutoffGridHz=(1, 1.5, 2, 3, 4, 6, 8, 10, 15, 20, 30),
    vorGainScale=1.0,
    vorRowNorm=np.nan,
)

_BOOL = ("headInSaccade", "skewProfile", "fillObscured")
_INT = ("padSamples", "maxSpikeSamples")


@lru_cache(maxsize=4)
def load_eye_model_parameters(path: str | Path = PARAMETERS_PATH) -> dict:
    """The eyeModelParameters struct of derived/eyeModelParameters.mat as dicts.

    Written by defineEyeModelParameters.m (MATLAB), whose header says how each
    value was set. Keys: shared, activity (one dict per scripted activity),
    mask, lensDistanceM, fieldNotes, source, dateCreated.
    """
    S = scipy.io.loadmat(str(path), squeeze_me=True, struct_as_record=False)["eyeModelParameters"]

    def settings(s):
        d = {}
        for k in s._fieldnames:
            v = getattr(s, k)
            if k in _BOOL:
                v = bool(v)
            elif k in _INT:
                v = int(v)
            elif isinstance(v, np.ndarray):
                v = tuple(float(x) for x in v)
            elif not isinstance(v, str):
                v = float(v)
            d[k] = v
        return d

    act = S.activity
    return dict(
        shared=settings(S.shared),
        activity={name: settings(getattr(act, name)) for name in act._fieldnames},
        mask={k: float(getattr(S.mask, k)) for k in S.mask._fieldnames},
        lensDistanceM=float(S.lensDistanceM),
        fieldNotes=str(S.fieldNotes), source=str(S.source), dateCreated=str(S.dateCreated),
    )


def eye_model_parameters(activity: str, path: str | Path = PARAMETERS_PATH) -> dict:
    """Model settings for a scripted activity (eyeModelParameters.m).

    Read from derived/eyeModelParameters.mat. The MATLAB field "lambda" is
    lambda_ here and "class" is activity_class.
    """
    acts = load_eye_model_parameters(path)["activity"]
    if activity not in acts:
        raise ValueError(f"Unknown activity {activity}")
    P = dict(acts[activity])
    P["lambda_"] = P.pop("lambda")
    P["activity_class"] = P.pop("class")
    return P


# ---------------------------------------------------------------------------
# MATLAB-compatible helpers
# ---------------------------------------------------------------------------

def _mround(x):
    """MATLAB round: halves away from zero."""
    x = np.asarray(x, dtype=float)
    r = np.sign(x) * np.floor(np.abs(x) + 0.5)
    return int(r) if r.ndim == 0 else r.astype(int)


def _nanmax(x):
    x = np.asarray(x, dtype=float)
    return np.nan if np.all(np.isnan(x)) else float(np.nanmax(x))


def _nanmedian(x, axis=None):
    x = np.asarray(x, dtype=float)
    with np.errstate(all="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return np.nanmedian(x, axis=axis)


def _median(x, axis=None):
    """MATLAB median without omitnan: NaN if any NaN; NaN for empty."""
    x = np.asarray(x, dtype=float)
    if x.size == 0:
        shape = () if axis is None else tuple(s for i, s in enumerate(x.shape) if i != axis)
        return np.full(shape, np.nan) if shape else np.nan
    return np.median(x, axis=axis)


def _colon(a: float, d: float, b: float) -> np.ndarray:
    """MATLAB a:d:b for doubles (count with tolerance; built from both ends)."""
    if d == 0 or (b - a) / d < 0:
        return np.zeros(0)
    tol = 2.0 * np.finfo(float).eps * max(abs(a), abs(b))
    n = int(np.floor((b - a) / d + tol / abs(d)))
    k = np.arange(n + 1)
    bp = a + n * d
    half = n // 2
    y = np.where(k <= half, a + k * d, bp - (n - k) * d)
    return y


def _linspace(d1: float, d2: float, n: int) -> np.ndarray:
    """MATLAB linspace: d1 + (0:n-1).*(d2 - d1)./(n-1), last element d2."""
    n1 = n - 1
    y = d1 + np.arange(n) * (d2 - d1) / n1
    y[-1] = d1 if d1 == d2 else d2
    if d1 == d2:
        y[:] = d1
    return y


def _lstsq(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    """Least squares A \\ B (QR with column pivoting, as MATLAB)."""
    return scipy.linalg.lstsq(A, B, lapack_driver="gelsy")[0]


def _filtfilt(b, a, x):
    """MATLAB filtfilt: odd reflection of 3*(nfilt - 1) samples, along axis 0."""
    nfilt = max(len(a), len(b))
    return scipy.signal.filtfilt(b, a, x, axis=0, padtype="odd", padlen=3 * (nfilt - 1))


def _butter(order: int, wn: float):
    return scipy.signal.butter(order, wn)


def _run_edges(mask: np.ndarray):
    """Starts and ends (inclusive) of runs of True."""
    d = np.diff(np.concatenate(([0], mask.astype(np.int8), [0])))
    return np.flatnonzero(d == 1), np.flatnonzero(d == -1) - 1


def _run_ids(mask, key, brk):
    """Consecutive samples with mask true, the same key and no break share an id."""
    mask = np.asarray(mask, bool)
    key = np.asarray(key)
    same = np.zeros(mask.size, bool)
    same[1:] = mask[1:] & mask[:-1] & (key[1:] == key[:-1]) & ~brk[1:]
    start = mask & ~same
    rid = np.cumsum(start)
    rid[~mask] = 0
    return rid


def _run_bounds(mask, key, brk):
    rid = _run_ids(mask, key, brk)
    first = np.ones(rid.size, bool)
    first[1:] = rid[1:] != rid[:-1]
    last = np.ones(rid.size, bool)
    last[:-1] = rid[:-1] != rid[1:]
    return np.flatnonzero((rid > 0) & first), np.flatnonzero((rid > 0) & last)


def _movmedian5_omitnan(X: np.ndarray) -> np.ndarray:
    """movmedian(X, 5, 1, "omitnan") with shrinking end windows."""
    pad = np.full((2, X.shape[1]), np.nan)
    Xp = np.vstack([pad, X, pad])
    W = sliding_window_view(Xp, 5, axis=0)       # n x cols x 5
    return _nanmedian(W, axis=2)


def _vecnorm(X):
    return np.sqrt(np.sum(np.asarray(X, float) ** 2, axis=1))


def _atan2d(y, x):
    return float(np.degrees(np.arctan2(y, x)))


# ---------------------------------------------------------------------------
# cleanGazeTrace.m and gazeNoiseDeg.m
# ---------------------------------------------------------------------------

def clean_gaze_trace(x, fixation_id, fs, *, cutoff_hz=10.0, order=2, min_filter_s=0.06,
                     time_s=None, edge_fit_s=0.04):
    """Low-pass gaze within each fixation, keep the rest (cleanGazeTrace.m)."""
    x = np.asarray(x, float)
    b, a = _butter(order, cutoff_hz / (fs / 2))
    n_min_filt = max(_mround(min_filter_s * fs), 3 * (len(a) - 1) + 1)
    n_pad = _mround(3 * fs / cutoff_hz)
    n_fit_edge = max(_mround(edge_fit_s * fs), 3)

    rid = np.array(fixation_id, float)
    rid[~np.isfinite(rid)] = 0
    rid[np.any(~np.isfinite(x), axis=1)] = 0
    brk = np.zeros(rid.size, bool)
    if time_s is not None:
        brk[1:] = np.diff(time_s) > 1.5 / fs

    y = x.copy()
    n = rid.size
    i = 0
    while i < n:
        if rid[i] <= 0:
            i += 1
            continue
        j = i
        while j < n - 1 and rid[j + 1] == rid[i] and not brk[j + 1]:
            j += 1
        m = j - i + 1
        if m >= n_min_filt:
            y[i:j + 1] = _filt_padded(b, a, x[i:j + 1], n_pad, n_fit_edge)
        elif m >= 2:
            P = np.column_stack([np.arange(m, dtype=float), np.ones(m)])
            y[i:j + 1] = P @ _lstsq(P, x[i:j + 1])
        i = j + 1
    return y


def _filt_padded(b, a, x, n_pad, n_fit):
    n = x.shape[0]
    k = min(n_fit, n)
    P = np.column_stack([np.arange(k, dtype=float), np.ones(k)])
    c0 = _lstsq(P, x[:k])
    c1 = _lstsq(P, x[n - k:])
    pre = np.column_stack([np.arange(-n_pad, 0, dtype=float), np.ones(n_pad)]) @ c0
    post = np.column_stack([np.arange(k, k + n_pad, dtype=float), np.ones(n_pad)]) @ c1
    z = _filtfilt(b, a, np.vstack([pre, x, post]))
    return z[n_pad:n_pad + n]


def gaze_noise_deg(D: dict, window_s: float = 0.1):
    """Cyclopean gaze noise within Neon fixations, deg (gazeNoiseDeg.m).

    Returns (sigma, [sigma_az, sigma_el]).
    """
    C = np.asarray(D["C"], float)
    n = C.shape[0]
    fs = D["fs"]
    w = max(3, 2 * int(np.floor(window_s * fs / 2)) + 1)
    h = (w - 1) // 2
    fid = np.asarray(D["fid"], float)
    ok = np.isfinite(fid) & ~np.asarray(D["obscured"], bool) & np.all(np.isfinite(C), axis=1)
    brk = np.ones(n, bool)
    brk[1:] = np.diff(D["t"]) > 1.5 / fs
    same = np.zeros(n, bool)
    same[1:] = ok[1:] & ok[:-1] & (fid[1:] == fid[:-1]) & ~brk[1:]
    rid = np.cumsum(ok & ~same)
    rid[~ok] = 0
    R = np.full((n, 2), np.nan)
    if n > 2 * h:
        k = np.arange(h, n - h)
        m = sliding_window_view(C, w, axis=0).mean(axis=2)   # centred at k = h .. n-h-1
        use = (rid[k] > 0) & (rid[k - h] == rid[k]) & (rid[k + h] == rid[k])
        R[k[use]] = C[k[use]] - m[use]
    R = R[np.all(np.isfinite(R), axis=1)]
    if R.shape[0] < 200:
        axes = np.array([np.nan, np.nan])
    else:
        axes = 1.4826 * np.median(np.abs(R - np.median(R, axis=0)), axis=0)
    return float(np.linalg.norm(axes)), axes


# ---------------------------------------------------------------------------
# The model (fitEyeMovementModel.m)
# ---------------------------------------------------------------------------

def fit_eye_movement_model(D: dict, **overrides) -> dict:
    """Label and model gaze (fitEyeMovementModel.m).

    D: dict with t (s), fs, C, L, R (n x 2, deg), fid (Neon fixation id, NaN
    outside fixations and where obscured), obscured (bool), gyro (n x 3,
    deg/s, on the gaze clock), px (2 x 2: [slope intercept] per axis, Neon
    scene px to deg), activity.
    overrides: any option of eye_model_parameters / fitEyeMovementModel.
    Returns a dict with the fields of MATLAB's M (indices zero-based).
    """
    activity = overrides.pop("activity", None) or D["activity"]
    opt = eye_model_parameters(activity)
    opt.update(_EXTRA)
    for k, v in overrides.items():
        if k == "lambda":
            k = "lambda_"
        if k not in opt:
            raise ValueError(f"Unknown option {k}")
        opt[k] = v
    opt["activity"] = activity

    t = np.asarray(D["t"], float).ravel()
    fs = float(D["fs"])
    n = t.size
    brk = np.ones(n, bool)
    brk[1:] = np.diff(t) > 1.5 / fs
    obscured = np.asarray(D["obscured"], bool).ravel()
    C0 = np.asarray(D["C"], float)
    valid = ~obscured & np.all(np.isfinite(C0), axis=1)
    fid_in = np.asarray(D["fid"], float).ravel()

    # 0. Spikes
    C, n_spk, spike_mask = _despike(C0, valid, opt["spikeK"], opt["maxSpikeSamples"])
    L0 = np.asarray(D["L"], float)
    R0 = np.asarray(D["R"], float)
    Ld, _, _ = _despike(L0, np.all(np.isfinite(L0), axis=1), opt["spikeK"], opt["maxSpikeSamples"])
    Rd, _, _ = _despike(R0, np.all(np.isfinite(R0), axis=1), opt["spikeK"], opt["maxSpikeSamples"])
    Dm = dict(D, C=C, L=Ld, R=Rd)

    # 1. VOR
    fix_run = _run_ids(np.isfinite(fid_in), fid_in, brk)
    Y10 = clean_gaze_trace(C, fid_in, fs, time_s=t)
    vE = np.vstack([np.full((1, 2), np.nan), np.diff(Y10, axis=0) * fs])
    drop = np.ones(n, bool)
    drop[1:] = (fix_run[1:] != fix_run[:-1]) | (fix_run[1:] == 0)
    vE[drop] = np.nan
    G = np.asarray(D["gyro"], float)
    okG = np.all(np.isfinite(G), axis=1)
    Gf = G.copy()
    b, a = _butter(2, 10 / (fs / 2))
    Gf[okG] = _filtfilt(b, a, G[okG])
    best = -np.inf
    vor = None
    for lag in range(0, _mround(opt["maxVorLagS"] * fs) + 1):
        Gs = np.vstack([np.full((lag, 3), np.nan), Gf[:n - lag]])
        use = np.all(np.isfinite(np.hstack([vE, Gs])), axis=1)
        X = np.column_stack([Gs[use], np.ones(use.sum())])
        W = _lstsq(X, vE[use]).T
        with np.errstate(all="ignore"):     # spurious BLAS flags on macOS
            resid = vE[use] - X @ W.T
        r2 = 1 - np.sum(np.var(resid, axis=0, ddof=1)) / np.sum(np.var(vE[use], axis=0, ddof=1))
        if r2 > best:
            best = r2
            vor = dict(W=W[:, :3].copy(), bias=W[:, 3].copy(), lagS=lag / fs, R2=float(r2))
    vor["Wfitted"] = vor["W"].copy()
    if np.isfinite(opt["vorRowNorm"]):
        vor["W"] = vor["W"] / np.linalg.norm(vor["W"], axis=1, keepdims=True) * opt["vorRowNorm"]
    vor["W"] = vor["W"] * opt["vorGainScale"]
    lagN = _mround(vor["lagS"] * fs)
    Gs = np.vstack([np.full((lagN, 3), np.nan), G[:n - lagN]])
    with np.errstate(all="ignore"):         # NaN rows before the lag; spurious BLAS flags
        hv = Gs @ vor["W"].T
    hv[~np.isfinite(hv)] = 0

    # 2. Saccades
    vL = _ek_vel(Ld, fs) - hv
    vR = _ek_vel(Rd, fs) - hv
    vC = _ek_vel(C, fs) - hv
    in_fix = (fix_run > 0) & valid
    etaL = _ek_sigma(vL[in_fix]) * opt["lambda_"]
    etaR = _ek_sigma(vR[in_fix]) * opt["lambda_"]
    etaC = _ek_sigma(vC[in_fix]) * opt["lambda_"]
    minN = max(1, _mround(opt["minSaccadeS"] * fs))
    evL = _events(vL, etaL, valid, minN)
    evR = _events(vR, etaR, valid, minN)
    sac = np.zeros(n, bool)
    src_bino = np.zeros(n, bool)
    src_neon = np.zeros(n, bool)
    for e in range(evL.shape[0]):
        k = (evR[:, 0] <= evL[e, 1]) & (evR[:, 1] >= evL[e, 0])
        if not k.any():
            continue
        u = min(evL[e, 0], evR[k, 0].min())
        v = max(evL[e, 1], evR[k, 1].max())
        sac[u:v + 1] = True
        src_bino[u:v + 1] = True
    f0, f1 = _run_bounds(fix_run > 0, fix_run, brk)
    max_gap = _mround(opt["maxNeonGapS"] * fs)
    for k in range(f0.size - 1):
        a1 = f1[k] + 1
        b1 = f0[k + 1] - 1
        if b1 < a1 or b1 - a1 + 1 > max_gap or brk[a1:b1 + 2].any() or (~valid[a1:b1 + 1]).any():
            continue
        sac[a1:b1 + 1] = True
        src_neon[a1:b1 + 1] = True
    with np.errstate(invalid="ignore"):
        spd = (vC[:, 0] / etaC[0]) ** 2 + (vC[:, 1] / etaC[1]) ** 2
        sup = spd > 0.25
        core = spd > 1
    max_ext = _mround(opt["maxExtendS"] * fs)
    max_len = _mround(opt["maxSaccadeS"] * fs)
    pad = int(opt["padSamples"])
    ones = np.ones(n)
    s0, s1 = _run_bounds(sac, ones, brk)
    sac[:] = False
    n_trim = 0
    for k in range(s0.size):
        u, v = s0[k], s1[k]
        while u > 0 and s0[k] - u < max_ext and sup[u - 1] and valid[u - 1] and not brk[u]:
            u -= 1
        while v < n - 1 and v - s1[k] < max_ext and sup[v + 1] and valid[v + 1] and not brk[v + 1]:
            v += 1
        u = max(u - pad, 0)
        v = min(v + pad, n - 1)
        sac[u:v + 1] = True
    for pss in (1, 2, 3):
        s0, s1 = _run_bounds(sac, ones, brk)
        long_ = np.flatnonzero(s1 - s0 + 1 > max_len)
        if long_.size == 0:
            break
        pp = pad * (pss == 1)
        for k in long_:
            u, v = s0[k], s1[k]
            n_trim += pss == 1
            sac[u:v + 1] = False
            if pss == 3:
                continue
            ca, cb = _run_edges(core[u:v + 1])
            for r in range(ca.size):
                if cb[r] - ca[r] + 1 + 2 * pp <= max_len:
                    sac[max(u + ca[r] - pp, u):min(u + cb[r] + pp, v) + 1] = True
    sac &= valid
    # events too small to be resolved from noise go back to the interval
    n_small = 0
    noise_deg, _ = gaze_noise_deg(Dm)
    min_amp = float(opt["minSaccadeDeg"])
    if opt["minSaccadeNoiseK"] > 0 and np.isfinite(noise_deg):
        min_amp = opt["minSaccadeNoiseK"] * noise_deg
    if min_amp > 0:
        s0, s1 = _run_bounds(sac, ones, brk)
        for k in range(s0.size):
            u, v = s0[k], s1[k]
            pre = C[max(u - 5, 0):u]
            post = C[v + 1:min(v + 6, n)]
            if pre.shape[0] == 0 or post.shape[0] == 0:
                continue
            p0 = _nanmedian(pre, axis=0)
            amp = _nanmax(np.concatenate([[np.linalg.norm(_nanmedian(post, axis=0) - p0)],
                                          _vecnorm(C[u:v + 1] - p0)]))
            if amp < min_amp:
                sac[u:v + 1] = False
                n_small += 1
    # intervals too short for a fixation join the saccades on either side
    junc = np.zeros(n, bool)
    n_merged = 0
    min_gap = _mround(opt["minIntervalS"] * fs)
    if min_gap > 0:
        gap_id = _run_ids(~sac, ones, brk)
        g0, g1 = _run_bounds(gap_id > 0, gap_id, brk)
        for k in range(g0.size):
            u, v = g0[k], g1[k]
            if v - u + 1 >= min_gap or u == 0 or v == n - 1 or brk[u] or brk[v + 1]:
                continue
            if not sac[u - 1] or not sac[v + 1] or (~valid[u:v + 1]).any():
                continue
            sac[u:v + 1] = True
            junc[_mround((u + v + 2) / 2) - 1] = True
            n_merged += 1

    # 3. Intersaccadic intervals and pursuit
    isi_mask = valid & ~sac
    isi = _run_ids(isi_mask, ones, brk)
    fid_isi = isi.astype(float)
    fid_isi[isi == 0] = np.nan
    Hcum = np.cumsum(np.vstack([np.zeros((1, 2)), hv[:-1]]), axis=0) / fs
    Yisi = clean_gaze_trace(C - Hcum, fid_isi, fs, time_s=t, cutoff_hz=opt["classifyHz"]) + Hcum
    vW = np.vstack([np.full((1, 2), np.nan), np.diff(Yisi, axis=0) * fs]) - hv
    chg = np.ones(n, bool)
    chg[1:] = isi[1:] != isi[:-1]
    vW[chg] = np.nan
    pre_obs = np.zeros(n, bool)
    n_pre = _mround(opt["preBlinkS"] * fs)
    if n_pre > 0:
        prev_valid = np.zeros(n, bool)
        prev_valid[1:] = valid[:-1]
        for k in np.flatnonzero(~valid & prev_valid & ~brk):
            pre_obs[max(k - n_pre, 0):k] = True
    world_speed = _vecnorm(vW)
    with np.errstate(invalid="ignore"):
        fast = (world_speed > opt["pursuitDegS"]) & (isi > 0) & ~pre_obs
    p0, p1 = _run_bounds(fast, isi, brk)
    purs = np.zeros(n, bool)
    for k in range(p0.size):
        if (p1[k] - p0[k] + 1) / fs >= opt["minPursuitS"]:
            purs[p0[k]:p1[k] + 1] = True
    label = np.zeros(n, np.uint8)
    label[isi_mask] = 1
    label[purs] = 2
    label[sac] = 3

    # 4. ISI fits
    i0, i1 = _run_bounds(isi > 0, isi, brk)
    lam_of = lambda fc: (fs / (2 * np.pi * fc)) ** 4  # noqa: E731
    grid = np.asarray(opt["cutoffGridHz"], float)
    cvF, specF = _expected_error(Dm, hv, i0, i1, isi_mask & ~purs, grid, fs, 64)
    cvP, specP = _expected_error(Dm, hv, i0, i1, purs, grid, fs, 32)
    if opt["cutoffMethod"] == "binocular":
        cutF = grid[np.nanargmin(cvF)]
        cutP = cutF if np.all(np.isnan(cvP)) else grid[np.nanargmin(cvP)]
    elif opt["cutoffMethod"] == "fixed":
        cutF = float(opt["cutoffHz"][0])
        cutP = float(opt["cutoffHz"][-1])
    else:
        raise ValueError(f"Unknown cutoffMethod {opt['cutoffMethod']}")
    Mg = C.copy()
    for k in range(i0.size):
        j = np.arange(i0[k], i1[k] + 1)
        H = np.vstack([np.zeros((1, 2)), np.cumsum(hv[j[:-1]], axis=0) / fs])
        Mg[j] = H + _whit(C[j] - H, _penalty(purs[j], lam_of(cutF), lam_of(cutP)))

    # 5. Saccade fits
    s0, s1 = _run_bounds(sac, ones, brk)
    nS = s0.size
    T = dict(iStart=s0.copy(), iEnd=s1.copy(),
             onsetS=np.full(nS, np.nan), durS=np.full(nS, np.nan), ampDeg=np.full(nS, np.nan),
             peakVelDegS=np.full(nS, np.nan), dirDeg=np.full(nS, np.nan),
             fitted=np.zeros(nS, bool), binocular=np.zeros(nS, bool), neonGap=np.zeros(nS, bool),
             twoLeg=np.zeros(nS, bool), outAndBack=np.zeros(nS, bool),
             returnAmpDeg=np.full(nS, np.nan), nMerged=np.zeros(nS),
             leg2OnsetS=np.full(nS, np.nan), leg2DurS=np.full(nS, np.nan),
             leg2DirDeg=np.full(nS, np.nan), leg2PeakVelDegS=np.full(nS, np.nan))
    sig_axis = noise_deg / np.sqrt(2)
    prof = dict(skew=bool(opt["skewProfile"]), priorSD=float(opt["durationPriorSD"]), sig=sig_axis)
    if not np.isfinite(sig_axis):
        prof["priorSD"] = 0.0
    for k in range(nS):
        u, v = s0[k], s1[k]
        T["binocular"][k] = src_bino[u:v + 1].any()
        T["neonGap"][k] = src_neon[u:v + 1].any()
        T["nMerged"][k] = junc[u:v + 1].sum()
        if u == 0 or v == n - 1 or isi[u - 1] == 0 or isi[v + 1] == 0:
            continue
        Hs = np.vstack([np.zeros((1, 2)), np.cumsum(hv[u - 1:v + 1], axis=0) / fs])
        if not opt["headInSaccade"]:
            Hs[:] = 0
        xa = Mg[u - 1].copy()
        xb = Mg[v + 1] - Hs[-1]
        ta, tb = t[u - 1], t[v + 1]
        tt = t[u:v + 1]
        Hw = Hs[1:-1]
        y = C[u:v + 1] - Hw
        z1, e1, on1, dur1, pv1 = _fit_step(tt, y, xa, xb, ta, tb, prof)
        if np.isinf(e1):
            continue
        dv = _seg_dist(y, xa, xb)
        m_far = int(np.nanargmax(dv)) if not np.all(np.isnan(dv)) else 0
        dmax = _nanmax(dv)
        cand = list(np.flatnonzero(junc[u:v + 1]))
        if dmax > max(opt["outAndBackDeg"], 0.2 * np.linalg.norm(xb - xa)):
            cand = [m_far] + cand
        m_len = tt.size
        cand = sorted(set(c for c in cand if 1 <= c <= m_len - 2))
        two = False
        best_e = 0.5 * e1
        for m in cand:
            xp = _median(y[max(m - 1, 0):min(m + 1, m_len - 1) + 1], axis=0)
            za, ea, onA, durA, pvA = _fit_step(tt[:m + 1], y[:m + 1], xa, xp, ta, tt[m], prof)
            zb, eb, onB, durB, pvB = _fit_step(tt[m:], y[m:], xp, xb, tt[m], tb, prof)
            if za is None or zb is None:
                continue
            e2 = ea + eb - np.sum((za[-1] - y[m]) ** 2)
            if np.isfinite(e2) and e2 < best_e:
                best_e = e2
                two = True
                Mg[u:v + 1] = np.vstack([za, zb[1:]]) + Hw
                T["onsetS"][k] = onA
                T["durS"][k] = durA
                T["ampDeg"][k] = np.linalg.norm(xp - xa)
                T["peakVelDegS"][k] = pvA
                T["dirDeg"][k] = _atan2d(xp[1] - xa[1], xp[0] - xa[0])
                T["twoLeg"][k] = True
                T["returnAmpDeg"][k] = np.linalg.norm(xb - xp)
                T["leg2OnsetS"][k] = onB
                T["leg2DurS"][k] = durB
                T["leg2PeakVelDegS"][k] = pvB
                T["leg2DirDeg"][k] = _atan2d(xb[1] - xp[1], xb[0] - xp[0])
                T["outAndBack"][k] = abs(np.mod(T["leg2DirDeg"][k] - T["dirDeg"][k] + 180, 360) - 180) > 90
        if not two:
            Mg[u:v + 1] = z1 + Hw
            T["onsetS"][k] = on1
            T["durS"][k] = dur1
            T["ampDeg"][k] = np.linalg.norm(xb - xa)
            T["peakVelDegS"][k] = pv1
            T["dirDeg"][k] = _atan2d(xb[1] - xa[1], xb[0] - xa[0])
        T["fitted"][k] = True
    label[sac] = 3

    # 6. Gaze through obscured stretches
    BF = dict(iStart=[], iEnd=[], nObscured=[], ampDeg=[], step=[], onsetS=[], durS=[], nGazeSamples=[])
    if opt["fillObscured"]:
        is_fit = np.zeros(n, bool)
        for k in np.flatnonzero(T["fitted"]):
            is_fit[T["iStart"][k]:T["iEnd"][k] + 1] = True
        modelled = (isi > 0) | is_fit
        done = np.zeros(n, bool)
        o0, o1 = _run_bounds(~valid, ones, brk)
        max_fill = opt["maxFillS"] * fs
        for k in range(o0.size):
            a_, b_ = o0[k], o1[k]
            if b_ - a_ + 1 > max_fill:
                continue
            u, v = a_, b_
            while u > 0 and sac[u - 1] and not is_fit[u - 1] and not brk[u]:
                u -= 1
            while v < n - 1 and sac[v + 1] and not is_fit[v + 1] and not brk[v + 1]:
                v += 1
            if (u == 0 or v == n - 1 or brk[u:v + 2].any() or not modelled[u - 1]
                    or not modelled[v + 1] or done[u:v + 1].any()):
                continue
            if (~valid[u:a_]).any() or (~valid[b_ + 1:v + 1]).any():
                continue
            Hs = np.vstack([np.zeros((1, 2)), np.cumsum(hv[u - 1:v + 1], axis=0) / fs])
            if not opt["headInSaccade"]:
                Hs[:] = 0
            Hw = Hs[1:-1]
            xa = Mg[u - 1].copy()
            xb = Mg[v + 1] - Hs[-1]
            ta, tb = t[u - 1], t[v + 1]
            tt = t[u:v + 1]
            obs = valid[u:v + 1]
            y = C[u:v + 1] - Hw
            A = float(np.linalg.norm(xb - xa))
            on = np.nan
            dur = np.nan
            p, q = _sac_shape(A, opt["skewProfile"])
            if A < min_amp:
                z = xa + ((tt - ta) / (tb - ta))[:, None] * (xb - xa)
                kind = "spread"
            else:
                kind = "placed"
                if obs.sum() >= 3:
                    _, e, on, dur, _ = _fit_step(tt[obs], y[obs], xa, xb, ta, tb, prof)
                    if np.isfinite(e):
                        kind = "fitted"
                if kind == "placed":
                    dur = min((21 + 2.2 * A) / 1000, 0.8 * (b_ - a_ + 1) / fs)
                    on = (t[a_] + t[b_]) / 2 - dur / 2
                z = xa + _sac_pos((tt - on) / dur, p, q)[:, None] * (xb - xa)
            Mg[u:v + 1] = z + Hw
            label[a_:b_ + 1] = 4
            done[u:v + 1] = True
            for key, val in zip(BF, (u, v, b_ - a_ + 1, A, kind, on, dur, int(obs.sum()))):
                BF[key].append(val)
    BF = {k: np.array(v) for k, v in BF.items()}

    px = np.asarray(D["px"], float)
    M = dict(
        gaze=Mg,
        gazePx=(Mg - px[:, 1]) / px[:, 0],
        label=label,
        hv=hv,
        saccades=T,
        blinkFills=BF,
        vor=vor,
        cutoffHz=np.array([cutF, cutP]),
        cv=dict(gridHz=grid, fixation=cvF, pursuit=cvP, specFixation=specF, specPursuit=specP),
        eta=dict(left=etaL, right=etaR, cyclopean=etaC),
        nSpikes=n_spk,
        spike=spike_mask,
        nTrimmedSaccades=n_trim,
        nSmallSaccades=n_small,
        nMergedIntervals=n_merged,
        noiseDeg=noise_deg,
        minSaccadeDegUsed=min_amp,
        worldSpeedDegS=world_speed,
        fractions=dict(fixation=np.mean(label == 1), pursuit=np.mean(label == 2),
                       saccade=np.mean(label == 3), blinkFill=np.mean(label == 4),
                       other=np.mean(label == 0)),
        options=opt,
    )
    return M


def _ek_vel(x, fs):
    v = np.full(x.shape, np.nan)
    v[2:-2] = (x[4:] + x[3:-1] - x[1:-3] - x[:-4]) * fs / 6
    return v


def _ek_sigma(v):
    v = v[np.all(np.isfinite(v), axis=1)]
    return np.sqrt(_median(v ** 2, axis=0) - _median(v, axis=0) ** 2)


def _events(v, eta, valid, min_n):
    with np.errstate(invalid="ignore"):
        sup = (v[:, 0] / eta[0]) ** 2 + (v[:, 1] / eta[1]) ** 2 > 1
    sup &= valid
    a, b = _run_edges(sup)
    k = b - a + 1 >= min_n
    return np.column_stack([a[k], b[k]])


def _despike(X, ok, K, max_n):
    X = np.array(X, float)
    m = _movmedian5_omitnan(X)
    r = X - m
    dX = np.diff(X, axis=0)
    okd = ok[1:] & ok[:-1] & np.all(np.isfinite(dX), axis=1)
    s = 1.4826 * _median(np.abs(dX[okd]), axis=0) / np.sqrt(2)
    with np.errstate(invalid="ignore", divide="ignore"):
        out = (r[:, 0] / s[0]) ** 2 + (r[:, 1] / s[1]) ** 2 > K ** 2
    a, b = _run_edges(out)
    keep = b - a + 1 <= max_n
    a, b = a[keep], b[keep]
    spk = np.zeros(X.shape[0], bool)
    for i, j in zip(a, b):
        X[i:j + 1] = m[i:j + 1]
        spk[i:j + 1] = True
    return X, int(a.size), spk


def _sac_shape(A, skew):
    f = 0.5
    if skew:
        f = min(0.5, max(0.3, 0.5 - 0.2 * (A - 5) / 35))
    p = 1 + 4 * f
    return p, 6 - p


def _sac_pos(u, p, q):
    return scipy.special.betainc(p, q, np.clip(u, 0, 1))


def _fit_step(tt, y, xa, xb, ta, tb, prof):
    """Saccade step from xa to xb fitted to samples y at times tt (fitStep)."""
    A = float(np.linalg.norm(xb - xa))
    Dms = (21 + 2.2 * A) / 1000
    p, q = _sac_shape(A, prof["skew"])
    durs = _linspace(max(0.008, 0.5 * Dms), min(2 * Dms, tb - ta), 15)
    best_j = np.inf
    best_e = np.inf
    b_on = np.nan
    b_dur = np.nan
    d = xb - xa
    for dur in durs:
        pri = 0.0
        if prof["priorSD"] > 0:
            pri = np.log(dur / Dms) ** 2 / (2 * prof["priorSD"] ** 2)
        ons = _colon(ta, 0.001, tb - dur)
        if ons.size == 0:
            continue
        S = _sac_pos((tt[None, :] - ons[:, None]) / dur, p, q)          # nOn x nT
        r0 = y[None, :, 0] - (xa[0] + S * d[0])
        r1 = y[None, :, 1] - (xa[1] + S * d[1])
        e = np.sum(r0 ** 2, axis=1) + np.sum(r1 ** 2, axis=1)
        J = e / (2 * prof["sig"] ** 2) + pri if prof["priorSD"] > 0 else e
        if np.all(np.isnan(J)):
            continue
        i = int(np.nanargmin(J))
        if J[i] < best_j:
            best_j = J[i]
            best_e = e[i]
            b_on = ons[i]
            b_dur = dur
    if not np.isfinite(best_e):
        return None, np.inf, np.nan, np.nan, np.nan
    z = xa + _sac_pos((tt - b_on) / b_dur, p, q)[:, None] * d
    f = (p - 1) / (p + q - 2)
    pv = A / b_dur * f ** (p - 1) * (1 - f) ** (q - 1) / scipy.special.beta(p, q)
    return z, float(best_e), float(b_on), float(b_dur), float(pv)


def _seg_dist(y, a, b):
    ab = b - a
    L2 = np.sum(ab ** 2)
    if L2 == 0:
        return _vecnorm(y - a)
    u = np.clip(((y - a) @ ab) / L2, 0, 1)
    return _vecnorm(y - (a + u[:, None] * ab))


def _penalty(is_pursuit, lamF, lamP):
    m = is_pursuit.size
    if m < 3:
        return lamF
    lam = np.full(m - 2, lamF)
    lam[is_pursuit[1:-1]] = lamP
    return lam


def _whit(y, lam):
    """Whittaker smoother: min |w.*(y - z)|^2 + sum(lam .* diff(z, 2).^2)."""
    y = np.array(y, float)
    n = y.shape[0]
    w = np.all(np.isfinite(y), axis=1)
    if w.sum() < 4:
        with np.errstate(invalid="ignore"):
            mu = y[w].mean(axis=0) if w.any() else np.full(y.shape[1], np.nan)
        return np.tile(mu, (n, 1))
    y[~w] = 0
    lam = np.broadcast_to(np.asarray(lam, float), (n - 2,))
    # P = D' diag(lam) D for second differences D, as upper bands for solveh_banded
    d0 = np.zeros(n)
    d1 = np.zeros(n - 1)
    d2 = np.zeros(n - 2)
    # each row k of D is [1 -2 1] at columns k, k+1, k+2
    d0[:-2] += lam
    d0[1:-1] += 4 * lam
    d0[2:] += lam
    d1[:-1] += -2 * lam
    d1[1:] += -2 * lam
    d2 += lam
    d0 += w.astype(float)
    ab = np.zeros((3, n))
    ab[0, 2:] = d2
    ab[1, 1:] = d1
    ab[2, :] = d0
    return scipy.linalg.solveh_banded(ab, w[:, None] * y)


def _expected_error(D, hv, i0, i1, mask, grid_hz, fs, n_seg):
    """Expected squared error of the smoother per cutoff (expectedError)."""
    hop = n_seg // 2
    w = scipy.signal.get_window("hann", n_seg, fftbins=True)[:, None]
    nF = n_seg // 2
    PC = np.zeros(nF)
    PX = np.zeros(nF)
    cnt = 0
    Lx, Rx, Cx = D["L"], D["R"], D["C"]
    for k in range(i0.size):
        for s in range(i0[k], i1[k] - n_seg + 2, hop):
            j = np.arange(s, s + n_seg)
            if not mask[j].all():
                continue
            L, R, C = Lx[j], Rx[j], Cx[j]
            if not np.all(np.isfinite(np.hstack([L, R, C]))):
                continue
            H = np.vstack([np.zeros((1, 2)), np.cumsum(hv[j[:-1]], axis=0) / fs])
            fL = np.fft.fft(w * scipy.signal.detrend(L - H, axis=0), axis=0)
            fR = np.fft.fft(w * scipy.signal.detrend(R - H, axis=0), axis=0)
            fC = np.fft.fft(w * scipy.signal.detrend(C - H, axis=0), axis=0)
            PC += np.sum(np.abs(fC[1:nF + 1]) ** 2, axis=1)
            PX += np.sum(np.real(fL[1:nF + 1] * np.conj(fR[1:nF + 1])), axis=1)
            cnt += 1
    f = np.arange(1, nF + 1) * fs / n_seg
    S = np.maximum(PX, 0)
    N = np.maximum(PC - S, 0)
    mse = np.full(grid_hz.size, np.nan)
    if cnt < 10:
        return mse, dict(f=f, S=S, N=N, n=cnt)
    for g, fc in enumerate(grid_hz):
        lam = (fs / (2 * np.pi * fc)) ** 4
        Hf = 1 / (1 + lam * (2 * np.sin(np.pi * f / fs)) ** 4)
        mse[g] = np.sum((1 - Hf) ** 2 * S + Hf ** 2 * N) / cnt
    return mse, dict(f=f, S=S / cnt, N=N / cnt, n=cnt)
