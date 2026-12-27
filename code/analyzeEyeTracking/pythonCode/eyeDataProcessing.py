"""Clean Neon eye data and model gaze, on Neon's clock (processEyeData.m).

Python port of code/analyzeEyeTracking/matlabCode/processEyeData.m, which is
the reference: its header documents every step, option and output. In short,
for one recording's Neon export (gaze.csv, 3d_eye_states.csv, blinks.csv,
imu.csv) on the gaze timebase (200 Hz):

0. a uniform grid: Neon's dropped samples (gaps over 1.5 samples, up to
   max_insert_gap_s) inserted with NaN gaze, obscured (reasons "missing"
   and "inserted"), so the model fills gaze across them;
1. raw gaze (cyclopean deg; each eye's scene-camera px put in deg by a linear
   fit of the cyclopean azimuth on x and elevation on y);
2. spectacle-lens correction (each eye's angle from straight ahead scaled by
   1 - d*P; cyclopean with the mean power);
3. the model's mask (Neon and closed-lid blinks, each padded on both sides,
   not worn, missing) with each sample's reasons as a bitmask;
4. the eye-movement model (eyeMovementModel.fit_eye_movement_model) with the
   gyro put on the gaze clock by the roll-alignment IMU correction;
5. a blink table (Neon's blinks plus closed-lid blinks Neon missed);
6. pupil and eyelid aperture, cleaned as by the earlier processEyeData;
7. counter-roll torsion from the IMU.

Indices are zero-based. compareProcessEyeData.py checks this module against
MATLAB's processEyeData on full recordings.
"""
from __future__ import annotations

import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.interpolate
import scipy.linalg
import scipy.signal

try:
    from . import eyeMovementModel as em
except ImportError:  # run as a script or imported by name
    import eyeMovementModel as em

LENS_POWER_PATH = Path(__file__).resolve().parents[3] / "derived" / "neonLensPower.mat"


def neon_lens_power(subject: str, path: str | Path = LENS_POWER_PATH) -> np.ndarray:
    """Neon spectacle-lens power [left, right] in dioptres (neonLensPower.m).

    From derived/neonLensPower.mat (written by defineNeonLensPower.m); NaN
    for no spectacle lens. An unknown participant is an error.
    """
    import scipy.io
    S = scipy.io.loadmat(str(path), squeeze_me=True, struct_as_record=False)["neonLensPower"]
    subjects = [str(s) for s in np.atleast_1d(S.subject)]
    if subject not in subjects:
        raise ValueError(f"{subject} is not in {path}.")
    k = subjects.index(subject)
    return np.array([np.atleast_1d(S.leftD)[k], np.atleast_1d(S.rightD)[k]], float)


REASON_NAMES = ("neonBlink", "closedLid", "notWorn", "missing", "spike",
                "pupilTransient", "lidTransient", "inserted")

# Longest gap between Neon gaze samples filled with inserted samples (s);
# a longer gap stays a break in the eye-movement model.
MAX_INSERT_GAP_S = 0.05


def cleaning_defaults() -> dict:
    """Pupil, eyelid aperture and torsion settings (cleaningDefaults in processEyeData.m)."""
    return dict(
        pupil_bounds_mm=(1.5, 8.5),
        blink_pad_pre_ms=0.0,
        blink_pad_post_ms=50.0,
        baseline_win_s=3.0,
        vel_smooth_s=0.015,
        drop_thresh_mm=0.50,
        max_transient_s=1.5,
        vel_down_thresh_mms=-12.0,
        vel_up_thresh_mms=12.0,
        vel_pad_s=0.05,
        return_win_s=0.15,
        return_tol_mm=0.25,
        aperture_blink_thresh_mm=2.00,
        min_aperture_blink_dur_s=0.04,
        ap_baseline_win_s=2.0,
        ap_vel_smooth_s=0.015,
        ap_drop_thresh_mm=1.50,
        ap_cand_bridge_s=0.025,
        ap_min_transient_s=0.015,
        ap_max_transient_s=0.35,
        ap_vel_down_thresh_mms=-35.0,
        ap_vel_up_thresh_mms=25.0,
        ap_vel_pad_s=0.08,
        ap_return_win_s=0.20,
        ap_return_tol_mm=0.75,
        pupil_spike_thresh_mm=0.25,
        aperture_spike_thresh_mm=0.30,
        spike_dilation_samples=5,
        min_inter_blink_s=0.0,
        max_general_gap_s=0.50,
        max_blink_gap_s=5.0,
        smooth_window_samples=3,
        ocr_static_gain=0.1,
        ocr_dynamic_gain=0.5,
        ocr_crossover_hz=0.5,
        ocr_rolloff_hz=15.0,
        ocr_max_torsion_deg=8.0,
    )


# ---------------------------------------------------------------------------
# Main routine
# ---------------------------------------------------------------------------

def process_eye_data(neon_dir, activity: str, *, lens_power_d=(np.nan, np.nan),
                     lens_distance_m=np.nan, blink_pad_s=np.nan, aperture_mm=np.nan,
                     min_closed_s=np.nan, mask_rule: str = "events",
                     max_insert_gap_s: float = MAX_INSERT_GAP_S,
                     model_options: dict | None = None,
                     imu_time_correction=None, time_origin_ns=None,
                     cleaning: dict | None = None) -> dict:
    """Process one recording's Neon export (processEyeData.m).

    neon_dir: folder with gaze.csv, 3d_eye_states.csv, blinks.csv, imu.csv.
    activity: scripted activity, which picks the model's settings.
    mask_rule: "events" (default): blink events (Neon's plus closed-lid
        blinks with physiological edges) padded by blink_pad_s form the
        model's mask; "fixture": the parity fixture's mask (raw closed-lid
        stretch padded).
    max_insert_gap_s: gaps between Neon gaze samples longer than 1.5
        samples and up to this long (default 0.05 s) are filled with
        inserted samples (uniform_gaze_grid), so the output is on a uniform
        grid; inserted samples have NaN gaze, pupil and aperture and are
        obscured (reasons "missing" and "inserted"). 0: no insertion.
    imu_time_correction: per-sample IMU clock correction from
        alignClocksFromRoll (IMU commonTCorrected - commonTUncorrected), a
        DataFrame with "timestamp [ns]" and "correction [s]" or an n x 2
        array; None warns and uses the IMU times as recorded.
    The other options are those of processEyeData.m (NaN: from
    derived/eyeModelParameters.mat). Returns a dict with the fields of
    MATLAB's E (blinks as a DataFrame).
    """
    neon_dir = Path(neon_dir)
    if mask_rule not in ("events", "fixture"):
        raise ValueError(f"mask_rule must be 'events' or 'fixture', not {mask_rule!r}.")
    prm = em.load_eye_model_parameters()
    mask_p = prm["mask"]
    blink_pad_s = mask_p["blinkPadS"] if np.isnan(blink_pad_s) else float(blink_pad_s)
    aperture_mm = mask_p["apertureMm"] if np.isnan(aperture_mm) else float(aperture_mm)
    min_closed_s = mask_p["minClosedS"] if np.isnan(min_closed_s) else float(min_closed_s)
    if np.isnan(lens_distance_m):
        lens_distance_m = prm["lensDistanceM"]
    P = cleaning_defaults()
    for k, v in (cleaning or {}).items():
        if k not in P:
            raise ValueError(f"Unknown cleaning setting {k}.")
        P[k] = v

    # 1. Load and raw gaze
    gaze = _read_neon(neon_dir / "gaze.csv")
    eye = _read_neon(neon_dir / "3d_eye_states.csv")
    blinks = _read_neon(neon_dir / "blinks.csv")
    if not (neon_dir / "imu.csv").is_file():
        raise FileNotFoundError(f"{neon_dir}: imu.csv is needed for the model.")
    imu = _read_neon(neon_dir / "imu.csv")

    t_neon_ns = gaze["timestamp [ns]"].to_numpy(np.int64)
    if not np.all(np.diff(t_neon_ns) > 0):
        raise ValueError("gaze.csv timestamps are not increasing.")
    t0 = np.int64(t_neon_ns[0]) if time_origin_ns is None else np.int64(time_origin_ns)
    dt_neon = em._median(np.diff((t_neon_ns - t0).astype(float) / 1e9))
    fs = 1 / dt_neon

    # Uniform grid: Neon's dropped samples (gaps up to max_insert_gap_s) are
    # inserted with NaN gaze, eye states and worn; they are obscured (reason
    # "missing", also "inserted"), and longer gaps stay breaks in the model.
    t_ns, inserted = uniform_gaze_grid(t_neon_ns, fs, max_insert_gap_s)
    gaze = gaze.set_axis(np.flatnonzero(~inserted)).reindex(np.arange(t_ns.size))
    gaze["timestamp [ns]"] = t_ns
    tS = (t_ns - t0).astype(float) / 1e9
    n = tS.size

    C = gaze[["azimuth [deg]", "elevation [deg]"]].to_numpy(float)
    gx = gaze["gaze x [px]"].to_numpy(float)
    gy = gaze["gaze y [px]"].to_numpy(float)
    okS = np.all(np.isfinite(np.column_stack([C, gx, gy])), axis=1)
    one = np.ones(okS.sum())
    sx = _lsq(np.column_stack([gx[okS], one]), C[okS, 0])
    sy = _lsq(np.column_stack([gy[okS], one]), C[okS, 1])
    px_to_deg = np.vstack([sx, sy])
    L = np.column_stack([gaze["gaze mono left x [px]"].to_numpy(float) * sx[0] + sx[1],
                         gaze["gaze mono left y [px]"].to_numpy(float) * sy[0] + sy[1]])
    R = np.column_stack([gaze["gaze mono right x [px]"].to_numpy(float) * sx[0] + sx[1],
                         gaze["gaze mono right y [px]"].to_numpy(float) * sy[0] + sy[1]])
    worn = gaze["worn"].to_numpy(float) if "worn" in gaze else np.where(inserted, np.nan, 1.0)
    fixation_id = gaze["fixation id"].to_numpy(float)

    # eye states on the gaze timebase (Neon writes both at the same times)
    eye_ns = eye["timestamp [ns]"].to_numpy(np.int64)
    u_ns, first = np.unique(eye_ns, return_index=True)
    pos = np.clip(np.searchsorted(u_ns, t_ns), 0, max(u_ns.size - 1, 0))
    tf = (u_ns[pos] == t_ns) if u_ns.size else np.zeros(n, bool)
    loc = first[pos]
    if tf[~inserted].mean() < 0.99:
        warnings.warn(f"{neon_dir}: {100 * np.mean(~tf[~inserted]):.1f}% of gaze samples have no eye state.",
                      stacklevel=2)

    def on_gaze(col):
        v = np.full(n, np.nan)
        v[tf] = eye[col].to_numpy(float)[loc[tf]]
        return v

    pupil_l = on_gaze("pupil diameter left [mm]")
    pupil_r = on_gaze("pupil diameter right [mm]")
    ap_l = on_gaze("eyelid aperture left [mm]")
    ap_r = on_gaze("eyelid aperture right [mm]")
    ap_mean = _nanmean2(ap_l, ap_r)

    # 2. Spectacle lenses
    lens_p = np.asarray(lens_power_d, float).ravel()
    k_eye = 1 - lens_distance_m * lens_p
    k_eye[~np.isfinite(k_eye)] = 1
    k_c = 1 - lens_distance_m * np.mean(lens_p)
    if not np.isfinite(k_c):
        k_c = 1.0
    Lc = scale_eccentricity(L, k_eye[0])
    Rc = scale_eccentricity(R, k_eye[1])
    Cc = scale_eccentricity(C, k_c)

    # 3. Mask
    b_start_ns = blinks["start timestamp [ns]"].to_numpy(np.int64)
    b_end_ns = blinks["end timestamp [ns]"].to_numpy(np.int64)
    bS = (b_start_ns - t0).astype(float) / 1e9
    bE = (b_end_ns - t0).astype(float) / 1e9
    in_neon = np.zeros(n, bool)
    in_neon_raw = np.zeros(n, bool)
    for s, e in zip(bS, bE):
        in_neon[(tS >= s - blink_pad_s) & (tS <= e + blink_pad_s)] = True
        in_neon_raw[(tS >= s) & (tS <= e)] = True
    with np.errstate(invalid="ignore"):
        closed = bridge_inserted(ap_mean < aperture_mm, inserted)
    ca, cb = em._run_edges(closed)
    if mask_rule == "fixture":
        keep = tS[cb] - tS[ca] >= min_closed_s
    else:
        keep = tS[cb] - tS[ca] + dt_neon >= min_closed_s
    ca, cb = ca[keep], cb[keep]
    bt = _closed_lid_blinks(tS, ap_mean, closed, ca, cb, in_neon, bS, bE)

    # Mask for the model: every blink event padded by blink_pad_s on both
    # sides (the fixture instead padded the raw closed-lid stretch).
    in_lid = np.zeros(n, bool)
    if mask_rule == "fixture":
        for a, b in zip(ca, cb):
            in_lid[(tS >= tS[a] - blink_pad_s) & (tS <= tS[b] + blink_pad_s)] = True
    else:
        lid = bt["source"].to_numpy() == "lid"
        for s, e in zip(bt["startS"].to_numpy()[lid], bt["endS"].to_numpy()[lid]):
            in_lid[(tS >= s - blink_pad_s) & (tS <= e + blink_pad_s)] = True
    not_worn = worn == 0
    missing = np.any(~np.isfinite(Cc), axis=1)
    obscured = in_neon | in_lid | not_worn | missing

    # 4. Model
    fid = fixation_id.copy()
    with np.errstate(invalid="ignore"):
        fid[obscured | ~(fid > 0)] = np.nan
    imu_ns = imu["timestamp [ns]"].to_numpy(np.int64)
    imu_s, imu_corrected = _imu_times_on_gaze_clock(imu_ns, t0, imu_time_correction)
    ti, u = np.unique(imu_s, return_index=True)
    G = imu[["gyro x [deg/s]", "gyro y [deg/s]", "gyro z [deg/s]"]].to_numpy(float)[u]
    okI = np.all(np.isfinite(G), axis=1)
    gyro = np.column_stack([np.interp(tS, ti[okI], G[okI, j], left=np.nan, right=np.nan)
                            for j in range(3)])
    D = dict(t=tS, fs=fs, C=Cc, L=Lc, R=Rc, fid=fid, obscured=obscured, gyro=gyro,
             px=px_to_deg, activity=activity)
    M = em.fit_eye_movement_model(D, **(model_options or {}))
    model_gaze = M["gaze"].copy()
    model_gaze[M["label"] == 0] = np.nan

    # 5. Blink table (step 3's events, in Neon ns as well)
    start_ns = t0 + np.array([em._mround(x * 1e9) for x in bt["startS"]], dtype=np.int64)
    end_ns = t0 + np.array([em._mround(x * 1e9) for x in bt["endS"]], dtype=np.int64)
    is_neon = bt["source"].to_numpy() == "neon"
    for i in np.flatnonzero(is_neon):
        j = int(np.flatnonzero(bS == bt["startS"].iat[i])[0])
        start_ns[i] = b_start_ns[j]
        end_ns[i] = b_end_ns[j]
    blink_table = pd.DataFrame(dict(startNs=start_ns, endNs=end_ns, startS=bt["startS"].to_numpy(),
                                    endS=bt["endS"].to_numpy(), source=bt["source"].to_numpy()))

    # 6. Pupil and eyelid aperture
    Q = _clean_pupil_aperture(t_ns, tS, fs, pupil_l, pupil_r, ap_l, ap_r,
                              b_start_ns, b_end_ns, P, inserted)

    # 7. Counter-roll torsion
    torsion = np.zeros(n)
    if P["ocr_static_gain"] != 0 or P["ocr_dynamic_gain"] != 0:
        tu, series = _counter_roll_torsion(
            imu_s, imu["gyro y [deg/s]"].to_numpy(float), imu["roll [deg]"].to_numpy(float),
            P["ocr_static_gain"], P["ocr_dynamic_gain"], P["ocr_crossover_hz"],
            P["ocr_rolloff_hz"], P["ocr_max_torsion_deg"])
        torsion = np.interp(tS, tu, series, left=np.nan, right=np.nan)
        torsion[np.isnan(torsion)] = 0

    # Reasons and output
    bits = (in_neon, in_lid, not_worn, missing, M["spike"], Q["pupilTransient"], Q["lidTransient"],
            inserted)
    reason = np.zeros(n, np.uint8)
    for k, b in enumerate(bits):
        reason |= (np.asarray(b, bool).astype(np.uint8) << k)

    M = dict(M, gaze=model_gaze)
    return dict(
        timestampNs=t_ns, tS=tS, timeOriginNs=t0, fs=fs, activity=activity,
        inserted=inserted, nInserted=int(inserted.sum()),
        nInsertedGaps=int(em._run_edges(inserted)[0].size),
        raw=dict(C=C, L=L, R=R, gazePx=np.column_stack([gx, gy]), worn=worn,
                 fixationId=fixation_id, pxToDeg=px_to_deg),
        lens=dict(powerD=lens_p, distanceM=lens_distance_m,
                  factor=np.array([k_eye[0], k_eye[1], k_c]), C=Cc, L=Lc, R=Rc),
        mask=dict(obscured=obscured, reason=reason, reasonNames=REASON_NAMES),
        model=M, modelInput=D, blinks=blink_table,
        pupil=Q["pupil"], apertureMean=Q["apertureMean"], apertureDiff=Q["apertureDiff"],
        torsionDeg=torsion, blinkNeon=in_neon_raw, obscuredPhysio=Q["obscured"],
        imuTimeCorrected=imu_corrected,
        settings=dict(lensDistanceM=lens_distance_m, blinkPadS=blink_pad_s,
                      apertureMm=aperture_mm, minClosedS=min_closed_s, maskRule=mask_rule,
                      maxInsertGapS=max_insert_gap_s,
                      model=M["options"], cleaning=P),
    )


# ---------------------------------------------------------------------------
# Steps
# ---------------------------------------------------------------------------

def uniform_gaze_grid(t_ns: np.ndarray, fs: float, max_gap_s: float) -> tuple[np.ndarray, np.ndarray]:
    """Neon gaze times with dropped samples inserted (uniformGazeGrid in processEyeData.m).

    A gap between consecutive samples longer than 1.5 samples (the model's
    break rule) and at most max_gap_s gets round(gap * fs) - 1 samples,
    evenly spaced in it (ns, rounded). Returns the times (int64) and a mask
    of the inserted samples; the original samples keep their times.
    """
    t_ns = np.asarray(t_ns, np.int64)
    d_ns = np.diff(t_ns)
    d = d_ns.astype(float) / 1e9
    k = np.zeros(d.size, np.int64)
    fill = (d > 1.5 / fs) & (d <= max_gap_s)
    k[fill] = np.maximum(1, np.array([em._mround(x * fs) for x in d[fill]], np.int64) - 1)
    n = t_ns.size + int(k.sum())
    out = np.empty(n, np.int64)
    inserted = np.zeros(n, bool)
    pos = np.arange(t_ns.size) + np.concatenate([[0], np.cumsum(k)])
    out[pos] = t_ns
    for i in np.flatnonzero(k):
        for j in range(1, k[i] + 1):
            out[pos[i] + j] = t_ns[i] + np.int64(em._mround(float(d_ns[i]) * j / (k[i] + 1)))
            inserted[pos[i] + j] = True
    return out, inserted


def bridge_inserted(mask: np.ndarray, inserted: np.ndarray) -> np.ndarray:
    """mask at each run of inserted samples set to (sample before) & (sample after).

    Keeps a threshold run (closed lid, low aperture) whole across a dropout,
    as it was on Neon's own samples.
    """
    out = np.asarray(mask, bool).copy()
    for a, b in zip(*em._run_edges(inserted)):
        out[a:b + 1] = (out[a - 1] if a > 0 else False) and (out[b + 1] if b < out.size - 1 else False)
    return out


def _read_neon(f: Path) -> pd.DataFrame:
    if not f.is_file():
        raise FileNotFoundError(f"Missing {f}.")
    head = pd.read_csv(f, nrows=0).columns
    text = {"section id", "recording id", "name", "type"}
    dtypes = {c: ("Int64" if "timestamp [ns]" in c else (str if c in text else float))
              for c in head}
    T = pd.read_csv(f, dtype=dtypes, float_precision="round_trip")
    for c in head:
        if "timestamp [ns]" in c:
            if T[c].isna().any():
                raise ValueError(f"{f}: missing values in {c}.")
            T[c] = T[c].astype(np.int64)
    return T


def _lsq(A, y):
    return scipy.linalg.lstsq(A, y, lapack_driver="gelsy")[0]


def _nanmean2(a, b):
    X = np.column_stack([a, b])
    with np.errstate(invalid="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return np.nanmean(X, axis=1)


def scale_eccentricity(G: np.ndarray, k: float) -> np.ndarray:
    """Scale each gaze direction's angle from straight ahead by k, keeping its direction."""
    if k == 1:
        return G
    az = np.radians(G[:, 0])
    el = np.radians(G[:, 1])
    x = np.cos(el) * np.sin(az)
    y = np.sin(el)
    z = np.cos(el) * np.cos(az)
    ecc = np.radians(np.degrees(np.arccos(np.clip(z, -1, 1))) * k)
    mer = np.arctan2(y, x)
    r = np.sin(ecc)
    x = r * np.cos(mer)
    y = r * np.sin(mer)
    z = np.cos(ecc)
    return np.column_stack([np.degrees(np.arctan2(x, z)), np.degrees(np.arcsin(np.clip(y, -1, 1)))])


def _closed_lid_blinks(t, ap, closed, ca, cb, in_neon, bS, bE) -> pd.DataFrame:
    """Neon's blinks plus closed-lid blinks not overlapping a padded Neon blink."""
    baseline_frac, lead_s, lag_s = 0.75, 0.025, 0.045
    lid = []
    for a, b in zip(ca, cb):
        if np.any(in_neon[a:b + 1]):
            continue
        pre = (t >= t[a] - 1.0) & (t <= t[a] - 0.1) & ~in_neon & ~closed
        thr = baseline_frac * em._nanmedian(ap[pre]) if pre.any() else np.nan
        s0, s1 = t[a] - 0.075, t[b] + 0.1
        if np.isfinite(thr):
            win = np.flatnonzero((t >= t[a] - 0.4) & (t < t[a]))
            hit = win[ap[win] > thr]
            if hit.size:
                s0 = t[hit[-1]] - lead_s
            win = np.flatnonzero((t > t[b]) & (t <= t[b] + 0.4))
            hit = win[ap[win] > thr]
            if hit.size:
                s1 = t[hit[0]] + lag_s
        lid.append((s0, s1))
    lid = np.array(lid, float).reshape(-1, 2)
    if lid.shape[0] > 1:
        lid = lid[np.argsort(lid[:, 0], kind="stable")]
        m = [list(lid[0])]
        for s0, s1 in lid[1:]:
            if s0 <= m[-1][1]:
                m[-1][1] = max(m[-1][1], s1)
            else:
                m.append([s0, s1])
        lid = np.array(m)
    B = pd.DataFrame(dict(startS=np.concatenate([bS, lid[:, 0]]),
                          endS=np.concatenate([bE, lid[:, 1]]),
                          source=["neon"] * bS.size + ["lid"] * lid.shape[0]))
    return B.sort_values("startS", kind="stable").reset_index(drop=True)


def _imu_times_on_gaze_clock(imu_ns, t0, corr):
    """IMU times (s from t0) on the gaze clock by the roll-alignment correction."""
    imu_s = (imu_ns - t0).astype(float) / 1e9
    if corr is None or (hasattr(corr, "__len__") and len(corr) == 0):
        warnings.warn("No IMU clock correction given: the gyro and torsion lag the gaze "
                      "by about 30 ms.", stacklevel=3)
        return imu_s, False
    if isinstance(corr, pd.DataFrame):
        corr = corr[["timestamp [ns]", "correction [s]"]].to_numpy(float)
    corr = np.asarray(corr, float)
    c_ns, iu = np.unique(corr[:, 0], return_index=True)
    x = imu_ns.astype(float)
    # linear inside the correction's range, nearest endpoint outside it
    corr_s = np.interp(x, c_ns, corr[iu, 1])
    n_out = int(np.count_nonzero((x < c_ns[0]) | (x > c_ns[-1])))
    if n_out > 0.01 * imu_ns.size:
        warnings.warn(f"{n_out} IMU samples lie outside the correction's time range.", stacklevel=3)
    return imu_s + corr_s, True


def _movstat(x, w, how):
    """MATLAB movmean/movmedian(x, w, 'omitnan'), edges truncated.

    MATLAB's window is w//2 samples back and (w-1)//2 ahead, which is pandas'
    centred window for odd and even w alike (checked). NaN are skipped; a
    window with no values gives NaN.
    """
    s = pd.Series(x).rolling(w, center=True, min_periods=1)
    return (s.mean() if how == "mean" else s.median()).to_numpy()


def _gradient(f, t):
    g = np.empty_like(f)
    g[1:-1] = (f[2:] - f[:-2]) / (t[2:] - t[:-2])
    g[0] = (f[1] - f[0]) / (t[1] - t[0])
    g[-1] = (f[-1] - f[-2]) / (t[-1] - t[-2])
    return g


def _pad_events(mask, t_ns, pre_ns, post_ns):
    out = np.zeros(mask.size, bool)
    for a, b in zip(*em._run_edges(mask)):
        out |= (t_ns >= t_ns[a] - pre_ns) & (t_ns <= t_ns[b] + post_ns)
    return out


def _bridge_short_gaps(mask, max_gap):
    out = mask.copy()
    ga, gb = em._run_edges(~mask)
    for a, b in zip(ga, gb):
        if a > 0 and b < mask.size - 1 and b - a + 1 <= max_gap:
            out[a:b + 1] = True
    return out


def _clamp_edges(v):
    ok = np.flatnonzero(~np.isnan(v))
    if ok.size:
        v = v.copy()
        v[:ok[0]] = v[ok[0]]
        v[ok[-1] + 1:] = v[ok[-1]]
    return v


def _fillmissing_pchip(v, max_gap):
    """MATLAB fillmissing(v, 'pchip', 'MaxGap', max_gap)."""
    out = v.copy()
    known = np.flatnonzero(~np.isnan(v))
    if known.size < 2:
        return out
    f = None
    for a, b in zip(*em._run_edges(np.isnan(v))):
        inner = a > 0 and b < v.size - 1
        dist = b - a + 1 + (1 if inner else 0)
        if dist > max_gap:
            continue
        if f is None:
            f = scipy.interpolate.PchipInterpolator(known, v[known], extrapolate=True)
        idx = np.arange(a, b + 1)
        out[idx] = f(idx)
    return out


def _impute_with_blink_cap(v, blink, max_general, max_blink):
    filled = _fillmissing_pchip(v, max_blink)
    for a, b in zip(*em._run_edges(np.isnan(v))):
        if b - a + 1 > max_general and not blink[a:b + 1].any():
            filled[a:b + 1] = np.nan
    return filled


def _window_minmax(v, w0, w1):
    s = v[w0:w1 + 1]
    s = s[~np.isnan(s)]
    return (np.nan, np.nan) if s.size == 0 else (s.min(), s.max())


def _clean_pupil_aperture(t_ns, t_sec, fs, pupil_l, pupil_r, ap_l, ap_r, b_start_ns, b_end_ns, P,
                          inserted=None):
    """Pupil and eyelid aperture cleaning (cleanPupilAperture in processEyeData.m)."""
    r = em._mround
    n = t_ns.size
    lo, hi = P["pupil_bounds_mm"]
    pupil_l = pupil_l.copy()
    pupil_r = pupil_r.copy()
    with np.errstate(invalid="ignore"):
        pupil_l[(pupil_l < lo) | (pupil_l > hi)] = np.nan
        pupil_r[(pupil_r < lo) | (pupil_r > hi)] = np.nan
    pupil = _nanmean2(pupil_l, pupil_r)
    ap_raw = _nanmean2(ap_l, ap_r)
    pre = np.int64(r(P["blink_pad_pre_ms"] * 1e6))
    post = np.int64(r(P["blink_pad_post_ms"] * 1e6))

    is_blink = np.zeros(n, bool)
    for s, e in zip(b_start_ns, b_end_ns):
        is_blink |= (t_ns >= s - pre) & (t_ns <= e + post)

    # pupil transients
    p_nb = pupil.copy()
    p_nb[is_blink] = np.nan
    p_base = _movstat(p_nb, max(3, r(P["baseline_win_s"] * fs)), "median")
    p_vel = _gradient(_movstat(p_nb, max(3, r(P["vel_smooth_s"] * fs)), "mean"), t_sec)
    with np.errstate(invalid="ignore"):
        cand = ~is_blink & ((p_base - pupil) > P["drop_thresh_mm"])
    pupil_tr = np.zeros(n, bool)
    vpad, rwin = r(P["vel_pad_s"] * fs), r(P["return_win_s"] * fs)
    for a, b in zip(*em._run_edges(cand)):
        if t_sec[b] - t_sec[a] > P["max_transient_s"]:
            continue
        mn, mx = _window_minmax(p_vel, max(0, a - vpad), min(n - 1, b + vpad))
        post_peak = em._nanmax(p_nb[b:min(n, b + rwin + 1)])
        local = em._nanmedian(p_base[a:b + 1])
        if ((mn < P["vel_down_thresh_mms"]) or (mx > P["vel_up_thresh_mms"])) and \
                not np.isnan(post_peak) and (local - post_peak) < P["return_tol_mm"]:
            pupil_tr[a:b + 1] = True
    is_blink |= _pad_events(pupil_tr, t_ns, pre, post)

    # sustained low aperture
    with np.errstate(invalid="ignore"):
        low = ~is_blink & (ap_raw < P["aperture_blink_thresh_mm"])
    if inserted is not None:
        low = bridge_inserted(low, inserted) & ~is_blink
    low_ap = np.zeros(n, bool)
    for a, b in zip(*em._run_edges(low)):
        if (t_sec[b] - t_sec[a]) + 1 / fs >= P["min_aperture_blink_dur_s"]:
            low_ap[a:b + 1] = True
    is_blink |= _pad_events(low_ap, t_ns, pre, post)

    # partial-blink lid transients
    a_nb = ap_raw.copy()
    a_nb[is_blink] = np.nan
    a_base = _movstat(a_nb, max(3, r(P["ap_baseline_win_s"] * fs)), "median")
    a_vel = _gradient(_movstat(ap_raw, max(3, r(P["ap_vel_smooth_s"] * fs)), "mean"), t_sec)
    with np.errstate(invalid="ignore"):
        cand = ~is_blink & ((a_base - ap_raw) > P["ap_drop_thresh_mm"])
    cand = _bridge_short_gaps(cand, r(P["ap_cand_bridge_s"] * fs)) & ~is_blink
    lid_tr = np.zeros(n, bool)
    vpad, rwin = r(P["ap_vel_pad_s"] * fs), r(P["ap_return_win_s"] * fs)
    for a, b in zip(*em._run_edges(cand)):
        dur = (t_sec[b] - t_sec[a]) + 1 / fs
        if dur < P["ap_min_transient_s"] or dur > P["ap_max_transient_s"]:
            continue
        mn, mx = _window_minmax(a_vel, max(0, a - vpad), min(n - 1, b + vpad))
        post_peak = em._nanmax(ap_raw[b:min(n, b + rwin + 1)])
        local = em._nanmedian(a_base[a:b + 1])
        if (mn < P["ap_vel_down_thresh_mms"]) and (mx > P["ap_vel_up_thresh_mms"]) and \
                not np.isnan(post_peak) and (local - post_peak) < P["ap_return_tol_mm"]:
            lid_tr[a:b + 1] = True
    is_blink |= _pad_events(lid_tr, t_ns, pre, post)
    merged = _bridge_short_gaps(is_blink, r(P["min_inter_blink_s"] * fs))

    # frame-to-frame spikes
    with np.errstate(invalid="ignore"):
        dp = np.concatenate([[0.0], np.abs(np.diff(pupil))])
        da = np.concatenate([[0.0], np.abs(np.diff(ap_raw))])
        jump = ((dp > P["pupil_spike_thresh_mm"]) | (da > P["aperture_spike_thresh_mm"])).astype(float)
    w = int(P["spike_dilation_samples"])
    spike = _movstat_max(jump, w) > 0
    physio = merged | spike
    pupil = pupil.copy()
    ap_l = ap_l.copy()
    ap_r = ap_r.copy()
    pupil[physio] = np.nan
    ap_l[physio] = np.nan
    ap_r[physio] = np.nan
    pupil, ap_l, ap_r = _clamp_edges(pupil), _clamp_edges(ap_l), _clamp_edges(ap_r)

    mg, mb = r(P["max_general_gap_s"] * fs), r(P["max_blink_gap_s"] * fs)
    pupil_c = _impute_with_blink_cap(pupil, merged, mg, mb)
    ap_l_c = _impute_with_blink_cap(ap_l, merged, mg, mb)
    ap_r_c = _impute_with_blink_cap(ap_r, merged, mg, mb)
    sw = int(P["smooth_window_samples"])
    pupil_f = _movstat(pupil_c, sw, "median")
    ap_l_f = _movstat(ap_l_c, sw, "median")
    ap_r_f = _movstat(ap_r_c, sw, "median")
    return dict(pupil=pupil_f, apertureMean=_nanmean2(ap_l_f, ap_r_f), apertureDiff=ap_l_f - ap_r_f,
                obscured=merged, pupilTransient=pupil_tr, lidTransient=lid_tr,
                closedLowAperture=low_ap)


def _movstat_max(x, w):
    kb = w // 2
    kf = w // 2 if w % 2 else w // 2 - 1
    xp = np.concatenate([np.full(kb, -np.inf), x, np.full(kf, -np.inf)])
    return np.lib.stride_tricks.sliding_window_view(xp, kb + kf + 1).max(axis=1)


def _first_order(fc, fs, kind):
    K = np.tan(np.pi * fc / fs)
    a = np.array([1.0, (K - 1) / (K + 1)])
    b = np.array([K, K]) / (K + 1) if kind == "low" else np.array([1.0, -1.0]) / (K + 1)
    return b, a


def _counter_roll_torsion(imu_s, rate_all, roll_all, static_gain, dynamic_gain,
                          crossover_hz, rolloff_hz, max_torsion_deg):
    """Two-term ocular counter-roll model (counterRollTorsion in processEyeData.m)."""
    t, iu = np.unique(imu_s, return_index=True)
    rate = rate_all[iu]
    ok = np.isfinite(t) & np.isfinite(rate)
    fs = 1 / em._median(np.diff(t[ok]))
    first, last = np.flatnonzero(ok)[[0, -1]]
    tu = em._colon(t[first], 1 / fs, t[last])
    tok = t[ok]
    cum = np.concatenate([[0.0], np.cumsum(np.diff(tok) * (rate[ok][1:] + rate[ok][:-1]) / 2)])
    roll_gyro = np.interp(tu, tok, cum)
    roll_gyro = roll_gyro - roll_gyro[0]
    bL, aL = _first_order(crossover_hz, fs, "low")
    bH, aH = _first_order(crossover_hz, fs, "high")
    bR, aR = _first_order(min(rolloff_hz, 0.45 * fs), fs, "low")
    dynamic = scipy.signal.lfilter(bR, aR, scipy.signal.lfilter(bH, aH, roll_gyro))
    if static_gain != 0:
        tilt = roll_all[iu]
        okT = ok & np.isfinite(tilt)
        tilt = scipy.interpolate.interp1d(t[okT], tilt[okT], fill_value="extrapolate")(tu)
        tilt = tilt - em._median(tilt)
        static, _ = scipy.signal.lfilter(bL, aL, tilt, zi=[(bL[1] - aL[1]) * tilt[0]])
    else:
        static = np.zeros_like(tu)
    torsion = static_gain * static + dynamic_gain * dynamic
    return tu, np.clip(torsion, -max_torsion_deg, max_torsion_deg)
