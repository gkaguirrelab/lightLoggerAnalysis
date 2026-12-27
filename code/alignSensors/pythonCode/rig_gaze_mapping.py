"""Map Neon gaze into the world camera from the rig's fixed geometry.

The Neon scene camera and the world camera are held in a fixed relation by the
spectacle frame. This module maps each Neon gaze sample into the world camera
with that fixed geometry instead of image matching, which avoids the jitter
the egocentric video mapper adds within fixations. The mapper's output is
still used, but only for slow information: the seating of the clip-on housing
in this recording, how reliable vergence is for this participant, and a
second, noisy depth measurement per fixation.

Model, in unit vectors in the Neon scene-camera frame (x right, y down,
z forward, metres):

    d = normalize(s - q * b)      parallax: the gazed point seen from the world lens
    w = C(R d) + seating          rig rotation, a fixed angular correction, seating

    s   Neon gaze ray (azimuth, elevation)
    q   inverse distance of the gazed point (1/m), constant within a fixation
    b   world lens position relative to the Neon scene lens: direction from
        the drawings (data/dualCameraGeometry/), length from the parallax
        measured at each recording's opening AprilTag hold
        (derived/aprilTagParallax.mat)
    R   rig rotation, fitted once over recordings
    C   quadratic correction in (azimuth, elevation), in degrees, fitted once

q comes from the vergence of the two eyes' optical axes (3d_eye_states),
shrunk toward a prior depth, and combined with the mapper's per-fixation
vertical offset. Between fixations q is interpolated linearly in time.
Vergence is calibrated within each recording, at its opening AprilTag hold:
the tag's angular size gives its distance while the eyes are on it
(detect_tag_frames, tag_vergence_bias). A recording without a usable hold
falls back to the population's vergence bias (derived/vergenceBiasPrior.mat),
capped so its farthest fixations are no farther than infinity; this works for
any activity, and no recording depends on another.

World pixels are one-based (column x, row y), as in the rest of the
pipeline, and are read through derived/cameraToVisualAngles.mat.

The rig constants (b, R, C) are in derived/sceneToWorldCameraGeometry.mat.
The MATLAB generator defineSceneToWorldCameraGeometry.m writes that file;
fit_geometry here is the Python version of the same fit, used to check it.
measure_tag_hold is the Python version of defineAprilTagParallax.m, and
measure_tag_vergence of the per-recording step of defineVergenceBiasPrior.m.
mapGazeToWorldCamera.m is the MATLAB version of map_recording, and
detectTagFrames.m of detect_tag_frames.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io as sio
from scipy.ndimage import map_coordinates
from scipy.spatial import cKDTree

_PROJECT_ROOT: Path = Path(__file__).resolve().parents[3]
GEOMETRY_PATH: Path = _PROJECT_ROOT / "derived" / "sceneToWorldCameraGeometry.mat"
CAMERA_ANGLES_PATH: Path = _PROJECT_ROOT / "derived" / "cameraToVisualAngles.mat"

MIN_FIXATION_SAMPLES: int = 20      # samples a fixation needs to be used
CORR_LAG: int = 5                   # samples; divisor for the effective n within a fixation
MIN_DEPTH_SD_D: float = 0.05        # floor on depth spreads (1/m)
MIN_VERGENCE_NOISE_D: float = 0.02  # floor on per-fixation vergence noise (1/m)
MAPPER_DISAGREEMENT_DEG: float = 2.0

# Drawing dimensions, data/dualCameraGeometry/sideView.png (drawing frame:
# horizontal along the temple arms)
DRAWING_FORWARD_MM: float = 16.1      # world lens forward of the Neon scene lens
DRAWING_UP_MM: float = 19.4           # world lens above the Neon scene lens
DRAWING_WORLD_PITCH_DEG: float = 22.0 # world camera axis below the horizontal
DRAWING_FRAME_PITCH_DEG: float = 12.0 # frame line through the Neon lens
BINOCULAR_Z: float = 4.0

# AprilTag hold (measure_tag_hold, fit_lens_offset_scale)
TAG_SIZE_PATH: Path = _PROJECT_ROOT / "derived" / "aprilTagSize.mat"
TAG_PARALLAX_PATH: Path = _PROJECT_ROOT / "derived" / "aprilTagParallax.mat"
TAG_SEARCH_S: float = 240.0         # search the first part of the world recording
TAG_COARSE_STEP: int = 10           # scene frames between coarse searches
TAG_MATCH_S: float = 0.02           # scene-world frame pairing tolerance
TAG_CLOSEUP_FACTOR: float = 1.35    # drop detections this much larger than the median
TAG_FAR_FRAMES: int = 24            # frames over the hold searched for distant features
TAG_SIFT_SCALE: float = 0.45        # scene frame downsampling to the world camera's scale
TAG_FAR_MIN_EL_DEG: float = 25.0    # distant features: scene elevation above this
TAG_FAR_INLIER_DEG: float = 1.5     # distant features: within this of their median offset
TAG_FAR_MIN_FEATURES: int = 30      # holds with fewer distant features are skipped
TAG_SCALE_ITERS: int = 5
TAG_SCALE_TOL: float = 0.005

# Vergence calibration at each recording's own tag hold (detect_tag_frames,
# tag_vergence_bias) and its fallback (fallback_vergence_bias)
VERGENCE_PRIOR_PATH: Path = _PROJECT_ROOT / "derived" / "vergenceBiasPrior.mat"
FALLBACK_FAR_PERCENTILE: float = 5.0  # fallback cap: this percentile of fixations at infinity
TAG_VERGENCE_SEARCH_S: float = 300.0  # search the first part of the scene video
TAG_ON_TAG_DEG: float = 3.0           # gaze within this of the tag centre
TAG_VERGENCE_WINDOW_S: float = 0.05   # eye samples within this of a tag frame
TAG_VERGENCE_MIN_SAMPLES: int = 5     # on-tag eye samples a tag frame needs
TAG_VERGENCE_MIN_FRAMES: int = 20     # on-tag frames a usable hold needs
SCENE_MODEL_DEGREE: int = 5           # polynomial scene pixel -> angle map (scene_pixel_model)
SCENE_MODEL_CENTRE_PX: tuple[float, float] = (800.0, 600.0)  # Neon scene image centre
SCENE_MODEL_SCALE_PX: float = 800.0

OUTPUT_COLUMNS: tuple[str, ...] = (
    "timestamp [ns]", "gaze x [px]", "gaze y [px]",
    "azimuth [deg]", "elevation [deg]",
    "inverse distance [1/m]", "fixation id",
    "binocular disagreement", "mapper disagreement", "outside image",
)


# ---------------------------------------------------------------- geometry
@dataclass
class RigGeometry:
    """The fixed rig constants (see derived/sceneToWorldCameraGeometry.mat)."""

    lens_offset_m: np.ndarray                 # (3,), Neon scene-camera frame
    rotation: np.ndarray                      # (3, 3), scene -> world
    correction_az: np.ndarray                 # (6,), degrees
    correction_el: np.ndarray                 # (6,), degrees
    prior_inverse_distance_outdoor: float = 0.2
    seating_offset_flag_deg: float = 1.0
    version: str = ""
    extra: dict = field(default_factory=dict)


def load_geometry(path: str | Path = GEOMETRY_PATH) -> RigGeometry:
    """Read the rig constants written by defineSceneToWorldCameraGeometry.m."""
    m = sio.loadmat(str(path), squeeze_me=True)
    version = m.get("geometryVersion", "")
    return RigGeometry(
        lens_offset_m=np.asarray(m["lensOffsetMm"], float).reshape(3) / 1000,
        rotation=np.asarray(m["rotation"], float).reshape(3, 3),
        correction_az=np.asarray(m["correctionAz"], float).reshape(6),
        correction_el=np.asarray(m["correctionEl"], float).reshape(6),
        prior_inverse_distance_outdoor=float(m["priorInverseDistanceOutdoorD"]),
        seating_offset_flag_deg=float(m["seatingOffsetFlagDeg"]),
        version=str(version),
    )


# ---------------------------------------------------------------- small helpers
def _field(name: str) -> str:
    """CSV header -> camelCase field, the rule of sensors_utility.string_to_hdf5_field_name."""
    words = re.findall(r"[a-zA-Z0-9]+", name)
    first = words[0]
    out = first.lower() if first.isupper() else first[0].lower() + first[1:]
    return out + "".join(w[0].upper() + w[1:] for w in words[1:])


def _columns(table: pd.DataFrame) -> pd.DataFrame:
    """Accept Neon CSV headers or the intermediate file's camelCase fields."""
    return table.rename(columns=_field)


def unit(v: np.ndarray) -> np.ndarray:
    return v / np.linalg.norm(v, axis=-1, keepdims=True)


def angle_deg(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    return np.rad2deg(np.arccos(np.clip(np.sum(unit(a) * unit(b), -1), -1, 1)))


def robust_sd(x: np.ndarray) -> float:
    x = x[np.isfinite(x)]
    return 1.4826 * np.median(np.abs(x - np.median(x)))


def azel_to_vec(az: np.ndarray, el: np.ndarray) -> np.ndarray:
    """Neon convention: azimuth + right, elevation + up."""
    az, el = np.deg2rad(az), np.deg2rad(el)
    return np.stack([np.cos(el) * np.sin(az), -np.sin(el), np.cos(el) * np.cos(az)], -1)


def vec_to_azel(v: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    v = unit(v)
    return np.rad2deg(np.arctan2(v[..., 0], v[..., 2])), np.rad2deg(np.arcsin(-v[..., 1]))


def _kabsch(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Rotation R minimizing |R a - b|^2 over rows."""
    U, _, Vt = np.linalg.svd(a.T @ b)
    D = np.diag([1, 1, np.sign(np.linalg.det(Vt.T @ U.T))])
    return Vt.T @ D @ U.T


def _huber_fit(X: np.ndarray, y: np.ndarray, k: float = 1.345, iters: int = 30) -> np.ndarray:
    w = np.ones(len(y))
    for _ in range(iters):
        sw = np.sqrt(w)
        beta = np.linalg.lstsq(X * sw[:, None], y * sw, rcond=None)[0]
        r = y - X @ beta
        s = max(robust_sd(r), 1e-6)
        w = np.minimum(1.0, k * s / np.maximum(np.abs(r), 1e-12))
    return beta


def _quad_terms(az: np.ndarray, el: np.ndarray) -> np.ndarray:
    return np.stack([np.ones_like(az), az, el, az ** 2, az * el, el ** 2], -1)


# ---------------------------------------------------------------- world pixels
class WorldPixels:
    """World unit vector <-> one-based world pixel (x = column, y = row).

    Forward: bilinear interpolation of cameraToVisualAngles.mat unitDirections
    (MATLAB: interp2 'linear'). Inverse: Gauss-Newton on that same bilinear
    map, started from the nearest point of a coarse grid, so Python and MATLAB
    agree to numerical precision.
    """

    def __init__(self, path: str | Path = CAMERA_ANGLES_PATH, coarse_step: int = 4):
        self.U = np.asarray(sio.loadmat(str(path))["unitDirections"], float)
        self.n_rows, self.n_cols = self.U.shape[:2]
        rows = np.arange(0, self.n_rows, coarse_step)
        cols = np.arange(0, self.n_cols, coarse_step)
        cc, rr = np.meshgrid(cols, rows)
        az, el = vec_to_azel(self.U[rr, cc].reshape(-1, 3))
        good = np.isfinite(az) & np.isfinite(el)
        self._seed_xy = np.c_[cc.ravel() + 1, rr.ravel() + 1][good].astype(float)
        self._tree = cKDTree(np.c_[az, el][good])

    def to_vec(self, x: np.ndarray, y: np.ndarray) -> np.ndarray:
        x = np.asarray(x, float); y = np.asarray(y, float)
        ok = np.isfinite(x) & np.isfinite(y)
        out = np.full((x.size, 3), np.nan)
        c = np.stack([y[ok] - 1, x[ok] - 1])
        for k in range(3):
            out[ok, k] = map_coordinates(self.U[..., k], c, order=1, mode="constant", cval=np.nan)
        return unit(out)

    def _azel(self, x, y):
        return vec_to_azel(self.to_vec(x, y))

    def to_px(self, w: np.ndarray, iters: int = 8, h: float = 1e-3) -> np.ndarray:
        """(n, 2) one-based pixels; NaN where the ray falls outside the image."""
        ta, te = vec_to_azel(w)
        out = np.full((len(w), 2), np.nan)
        ok = np.isfinite(ta) & np.isfinite(te)
        if not ok.any():
            return out
        _, j = self._tree.query(np.c_[ta[ok], te[ok]])
        x, y = self._seed_xy[j, 0].copy(), self._seed_xy[j, 1].copy()
        ta, te = ta[ok], te[ok]
        for _ in range(iters):
            a0, e0 = self._azel(x, y)
            ax, ex = self._azel(x + h, y)
            ay, ey = self._azel(x, y + h)
            J11, J21 = (ax - a0) / h, (ex - e0) / h
            J12, J22 = (ay - a0) / h, (ey - e0) / h
            ra, re_ = ta - a0, te - e0
            det = J11 * J22 - J12 * J21
            x = x + (J22 * ra - J12 * re_) / det
            y = y + (-J21 * ra + J11 * re_) / det
            x = np.clip(x, 1, self.n_cols - 1 - h)
            y = np.clip(y, 1, self.n_rows - 1 - h)
        a0, e0 = self._azel(x, y)
        good = (np.hypot(a0 - ta, e0 - te) < 1e-3)
        x[~good] = np.nan; y[~good] = np.nan
        out[ok, 0], out[ok, 1] = x, y
        return out


# ---------------------------------------------------------------- recording arrays
def recording_arrays(gaze: pd.DataFrame, eye_states: pd.DataFrame,
                     mapper_gaze: pd.DataFrame, pixels: WorldPixels) -> dict:
    """Neon gaze, eye states and the mapper's (uncleaned) world gaze on the Neon gaze grid.

    Tables may use Neon CSV headers or the intermediate file's camelCase fields.
    "Unobscured" means worn, not in a Neon blink, and a finite gaze ray.
    """
    g, e, m = _columns(gaze), _columns(eye_states), _columns(mapper_gaze)
    ns = g["timestampNs"].to_numpy(np.int64)
    if not np.array_equal(ns, e["timestampNs"].to_numpy(np.int64)):
        raise ValueError("gaze.csv and 3d_eye_states.csv timestamps differ")
    # mapper rows onto the Neon gaze grid, by timestamp
    mns = m["timestampNs"].to_numpy(np.int64)
    idx = np.searchsorted(ns, mns)
    hit = (idx < ns.size) & (ns[np.minimum(idx, ns.size - 1)] == mns)
    if not hit.all():
        raise ValueError(f"{(~hit).sum()} mapper timestamps are not Neon gaze timestamps")
    wx = np.full(ns.size, np.nan); wy = np.full(ns.size, np.nan)
    wx[idx[hit]] = m["gazeXPx"].to_numpy(float)[hit]
    wy[idx[hit]] = m["gazeYPx"].to_numpy(float)[hit]

    s = azel_to_vec(g["azimuthDeg"].to_numpy(float), g["elevationDeg"].to_numpy(float))
    worn = pd.to_numeric(g["worn"], errors="coerce").to_numpy(float) > 0
    blink = np.isfinite(pd.to_numeric(g["blinkId"], errors="coerce").to_numpy(float))
    fid = pd.to_numeric(g["fixationId"], errors="coerce").to_numpy(float)
    xyz = lambda table, pre, suf="": np.stack(
        [table[f"{pre}{a}{suf}"].to_numpy(float) for a in "XYZ"], 1)
    return dict(
        ns=ns, t=(ns - ns[0]) / 1e9, fid=fid, s=s, mapper_rows=idx,
        obs=~(worn & ~blink & np.all(np.isfinite(s), 1)),
        w=pixels.to_vec(wx, wy),
        monoL=np.stack([g["gazeMonoLeftXPx"], g["gazeMonoLeftYPx"]], 1).astype(float),
        monoR=np.stack([g["gazeMonoRightXPx"], g["gazeMonoRightYPx"]], 1).astype(float),
        cL=xyz(e, "eyeballCenterLeft", "Mm"), cR=xyz(e, "eyeballCenterRight", "Mm"),
        aL=xyz(e, "opticalAxisLeft"), aR=xyz(e, "opticalAxisRight"),
    )


# ---------------------------------------------------------------- binocular signals
def vergence_deg(d: dict) -> np.ndarray:
    """Signed horizontal vergence of the eye-state optical axes (deg, + = convergent)."""
    u = unit(d["cR"] - d["cL"])
    return np.rad2deg(np.arcsin(np.clip(np.sum(d["aL"] * u, 1), -1, 1))
                      - np.arcsin(np.clip(np.sum(d["aR"] * u, 1), -1, 1)))


def ipd_m(d: dict) -> float:
    return float(np.nanmedian(np.linalg.norm(d["cR"] - d["cL"], axis=1)) / 1000)


# ---------------------------------------------------------------- fixations
def fixation_table(d: dict, min_samples: int = MIN_FIXATION_SAMPLES) -> list[dict]:
    """Per Neon fixation: sample indices, median scene ray, median mapper ray, vergence."""
    ok = ~d["obs"]
    hv = vergence_deg(d)
    fid = d["fid"]
    rows = []
    for i in np.unique(fid[ok & (fid > 0)]):
        idx = np.flatnonzero(ok & (fid == i))
        if idx.size < min_samples:
            continue
        w = d["w"][idx]
        wok = np.all(np.isfinite(w), 1)
        enough = wok.sum() >= min_samples
        rows.append(dict(
            fid=i, idx=idx, t0=d["t"][idx[0]], t1=d["t"][idx[-1]],
            s=unit(np.median(d["s"][idx], 0)),
            w=unit(np.median(w[wok], 0)) if enough else np.full(3, np.nan),
            verg=np.nanmedian(hv[idx]),
            verg_sem=robust_sd(hv[idx]) / np.sqrt(max(idx.size / CORR_LAG, 1)),
        ))
    return rows


# ---------------------------------------------------------------- depth
def vergence_depth(F: list[dict], ipd: float, q_prior: float,
                   vergence_bias_deg: float | None = None) -> tuple[np.ndarray, dict]:
    """Inverse distance per fixation from vergence (1/m), empirical-Bayes shrunk.

    vergence_bias_deg: the participant's vergence at infinity. None sets it so
    the median fixation is at q_prior.
    """
    v = np.array([f["verg"] for f in F]); vs = np.array([f["verg_sem"] for f in F])
    if vergence_bias_deg is None:
        vergence_bias_deg = float(np.nanmedian(v) - np.rad2deg(ipd * q_prior))
    m = np.deg2rad(v - vergence_bias_deg) / ipd
    sm = np.maximum(np.deg2rad(vs) / ipd, MIN_VERGENCE_NOISE_D)
    mu = float(np.nanmedian(m))
    sp2 = max(robust_sd(m) ** 2 - np.nanmedian(sm) ** 2, MIN_DEPTH_SD_D ** 2)
    fin = np.isfinite(m)
    num = mu / sp2 + np.where(fin, m / sm ** 2, 0)
    den = 1 / sp2 + np.where(fin, 1 / sm ** 2, 0)
    q = np.maximum(num / den, 0.0)
    return q, dict(vergence_bias_deg=vergence_bias_deg, prior_mean_d=mu,
                   prior_sd_d=float(np.sqrt(sp2)), vergence_noise_d=float(np.nanmedian(sm)))


def depth_per_sample(d: dict, F: list[dict], qF: np.ndarray, q_default: float) -> np.ndarray:
    """q at each sample: constant within fixations, linear in time between them."""
    t = d["t"]; q = np.full(t.size, np.nan)
    for f, qi in zip(F, qF):
        q[(t >= f["t0"]) & (t <= f["t1"])] = qi
    known = np.isfinite(q)
    if known.any():
        q[~known] = np.interp(t[~known], t[known], q[known])
    q[~np.isfinite(q)] = q_default
    return q


# ---------------------------------------------------------------- rig mapping
class Rig:
    def __init__(self, R, cx, cy, b):
        self.R = np.asarray(R, float)
        self.cx = np.asarray(cx, float).copy()
        self.cy = np.asarray(cy, float).copy()
        self.b = np.asarray(b, float)

    @classmethod
    def from_geometry(cls, geom: RigGeometry) -> "Rig":
        return cls(geom.rotation, geom.correction_az, geom.correction_el, geom.lens_offset_m)

    def world_azel(self, s: np.ndarray, q: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        dvec = unit(s - np.asarray(q)[..., None] * self.b)
        az, el = vec_to_azel(dvec @ self.R.T)
        X = _quad_terms(az, el)
        return az + X @ self.cx, el + X @ self.cy

    def world_dir(self, s: np.ndarray, q: np.ndarray) -> np.ndarray:
        return azel_to_vec(*self.world_azel(s, q))

    def parallax_deg_per_dioptre(self, s: np.ndarray) -> np.ndarray:
        """Vertical world shift (deg) per 1/m (positive = appears lower)."""
        n = len(s)
        return self.world_azel(s, np.zeros(n))[1] - self.world_azel(s, np.ones(n))[1]


def calibrate_recording(rig: Rig, F: list[dict], q_verg: np.ndarray, q_prior: float,
                        flag_deg: float) -> tuple[Rig, dict]:
    """Slow information from the mapper, over the whole recording.

    1. Seating offset: median (az, el) of mapper - rig over fixations.
    2. Vergence weight: slope of the mapper's vertical offset on the parallax
       vergence predicts, clipped to [0, 1].
    3. The mapper's per-fixation depth and its noise (from its horizontal
       scatter, which parallax cannot produce).
    """
    S = np.array([f["s"] for f in F]); Wm = np.array([f["w"] for f in F])
    a0, e0 = rig.world_azel(S, np.full(len(S), q_prior))
    am, em = vec_to_azel(Wm)
    dx, dy = am - a0, em - e0
    ok = np.isfinite(dx)
    off = np.array([np.median(dx[ok]), np.median(dy[ok])])
    r = Rig(rig.R, rig.cx, rig.cy, rig.b)
    r.cx[0] += off[0]; r.cy[0] += off[1]
    dx, dy = dx - off[0], dy - off[1]
    k = r.parallax_deg_per_dioptre(S)
    sd_h = robust_sd(dx)
    with np.errstate(invalid="ignore"):
        good = ok & (np.abs(dx) < 3 * sd_h) & (np.abs(dy) < 3 * max(robust_sd(dy), sd_h))
    pred = -(q_verg - q_prior) * k
    slope = float(np.polyfit(pred[good], dy[good], 1)[0]) \
        if good.sum() > 50 and pred[good].std() > 1e-6 else 0.0
    q_map = q_prior - dy / k
    q_map[~good] = np.nan
    return r, dict(seating_offset_deg=off, seating_flag=bool(np.hypot(*off) > flag_deg),
                   vergence_weight=float(np.clip(slope, 0, 1)), vergence_slope=slope,
                   q_map=q_map, q_map_sd=sd_h / k)


def fuse_depth(q_verg, q_prior, lam, q_map, q_map_sd) -> np.ndarray:
    """Vergence shrunk toward the prior by its weight, then combined with the
    mapper's depth by inverse variance."""
    qv = q_prior + lam * (q_verg - q_prior)
    var_v = max((1 - lam) * robust_sd(q_verg) ** 2, MIN_DEPTH_SD_D ** 2)
    okm = np.isfinite(q_map)
    w_m = np.where(okm, 1 / np.where(okm, q_map_sd, 1) ** 2, 0)
    q = (qv / var_v + np.where(okm, q_map, 0) * w_m) / (1 / var_v + w_m)
    return np.maximum(q, 0)


def binocular_disagreement(d: dict, F: list[dict], z: float = BINOCULAR_Z) -> tuple[np.ndarray, float]:
    """Samples whose left-right monocular gaze difference departs from its
    fixation's median by more than z robust SDs: one eye has likely failed."""
    disp = d["monoL"] - d["monoR"]
    dev = np.full(len(disp), np.nan)
    for f in F:
        dev[f["idx"]] = np.linalg.norm(disp[f["idx"]] - np.median(disp[f["idx"]], 0), axis=1)
    thr = z * robust_sd(dev)
    with np.errstate(invalid="ignore"):
        return dev > thr, float(thr)


# ---------------------------------------------------------------- public entry points
def map_recording(gaze: pd.DataFrame, eye_states: pd.DataFrame, mapper_gaze: pd.DataFrame,
                  geometry: RigGeometry | None = None, *, pixels: WorldPixels | None = None,
                  tag_frames: dict | None = None,
                  fallback_vergence_bias_deg: float | None = None,
                  tag_size_m: float | None = None) -> tuple[pd.DataFrame, dict]:
    """Map one recording's Neon gaze into the world camera.

    Args:
        gaze, eye_states: Neon gaze.csv and 3d_eye_states.csv (CSV headers or
            camelCase fields).
        mapper_gaze: the egocentric mapper's alternative_camera_gaze.csv.
        geometry: rig constants; default derived/sceneToWorldCameraGeometry.mat.
        tag_frames: this recording's scene frames showing the AprilTag
            (detect_tag_frames). They calibrate vergence (tag_vergence_bias).
        fallback_vergence_bias_deg: used when the tag hold is missing or
            unusable: the population's vergence bias (load_vergence_bias_prior),
            capped by fallback_vergence_bias. Required then.
        tag_size_m: default derived/aprilTagSize.mat.
        metadata["vergence_bias_source"] says which set the bias, and
        metadata["tag_status"] why the tag hold was not used.

    Returns:
        The table for rig_camera_gaze.csv (OUTPUT_COLUMNS) and a metadata
        dict. The table has one row per row of mapper_gaze, at the same
        timestamps, so eye cleaning keeps the same timeline whichever gaze
        it uses. The mapping itself uses every Neon gaze sample (fixations
        and depth may extend beyond the mapper's span).
    """
    geometry = geometry or load_geometry()
    pixels = pixels or WorldPixels()
    c = _calibrate(gaze, eye_states, mapper_gaze, geometry, pixels, tag_frames,
                   fallback_vergence_bias_deg, tag_size_m)
    d, F, rig, q_fix, q_prior = c["d"], c["F"], c["rig"], c["q_fix"], c["q_prior"]
    q = depth_per_sample(d, F, q_fix, q_prior)
    table, metadata = _mapped_output(c, q, pixels, geometry, fallback_vergence_bias_deg)
    return table, metadata


def _calibrate(gaze, eye_states, mapper_gaze, geometry, pixels, tag_frames,
               fallback_vergence_bias_deg, tag_size_m, s_override=None) -> dict:
    """Per-recording calibration of map_recording: fixations, vergence bias,
    seating offset and fused depth per fixation. s_override replaces the
    Neon gaze rays used for the fixations (e.g. lens-corrected gaze); the
    scene pixel model for the tag hold always uses gaze.csv as recorded."""
    d = recording_arrays(gaze, eye_states, mapper_gaze, pixels)
    if s_override is not None:
        d["s"] = np.asarray(s_override, float)
        d["obs"] = d["obs"] | ~np.all(np.isfinite(d["s"]), 1)
    F = fixation_table(d)
    if len(F) < 10:
        raise ValueError(f"Only {len(F)} usable fixations; cannot calibrate the rig mapping")
    ipd = ipd_m(d)
    if tag_frames is None:
        tag = dict(status="no tag frames given", vergence_bias_deg=np.nan, n_frames=0,
                   tag_distance_m=np.nan, bias_sd_deg=np.nan)
    else:
        tag = tag_vergence_bias(d, scene_pixel_model(gaze), tag_frames,
                                tag_size_m or load_tag_size_m())
    if tag["status"] == "measured":
        vergence_bias_deg, source = tag["vergence_bias_deg"], "tag hold"
    elif fallback_vergence_bias_deg is not None and np.isfinite(fallback_vergence_bias_deg):
        vergence_bias_deg, capped = fallback_vergence_bias(F, fallback_vergence_bias_deg)
        source = "population prior, capped" if capped else "population prior"
    else:
        raise ValueError(f"Tag hold unusable ({tag['status']}) and no fallback_vergence_bias_deg given")
    q_verg, vinfo = vergence_depth(F, ipd, np.nan, vergence_bias_deg)
    q_prior = vinfo["prior_mean_d"]
    rig, cal = calibrate_recording(Rig.from_geometry(geometry), F, q_verg, q_prior,
                                   geometry.seating_offset_flag_deg)
    q_fix = fuse_depth(q_verg, q_prior, cal["vergence_weight"], cal["q_map"], cal["q_map_sd"])
    return dict(d=d, F=F, ipd=ipd, tag=tag, source=source, vinfo=vinfo, q_prior=q_prior,
                rig=rig, cal=cal, q_fix=q_fix)


def depth_per_model_interval(t: np.ndarray, label: np.ndarray, F: list[dict], qF: np.ndarray,
                             q_default: float) -> np.ndarray:
    """q at each sample from the eye-movement model's intervals.

    Each run of samples between saccades (model label 1, 2 or 4) takes one
    depth: that of the Neon fixation sharing most samples with it. Depth
    changes only within saccades (label 3) and unmodelled stretches (label
    0), linearly in time; runs with no Neon fixation are interpolated the
    same way. A change of depth then cannot add a step to the mapped gaze
    outside a saccade.
    """
    n = t.size
    fix_of = np.full(n, -1)
    for k, f in enumerate(F):
        fix_of[f["idx"]] = k
    q = np.full(n, np.nan)
    run = np.isin(label, (1, 2, 4))
    d = np.diff(np.r_[0, run.astype(int), 0])
    for a, b in zip(np.flatnonzero(d == 1), np.flatnonzero(d == -1) - 1):
        ks = fix_of[a:b + 1]
        ks = ks[ks >= 0]
        if ks.size:
            q[a:b + 1] = qF[np.bincount(ks).argmax()]
    known = np.isfinite(q)
    if known.any():
        q[~known] = np.interp(t[~known], t[known], q[known])
    q[~np.isfinite(q)] = q_default
    return q


def map_model_gaze(gaze: pd.DataFrame, eye_states: pd.DataFrame, mapper_gaze: pd.DataFrame,
                   model_gaze_deg: np.ndarray, model_label: np.ndarray,
                   geometry: RigGeometry | None = None, *, pixels: WorldPixels | None = None,
                   tag_frames: dict | None = None, fallback_vergence_bias_deg: float | None = None,
                   tag_size_m: float | None = None, measured_gaze_deg: np.ndarray | None = None,
                   model_timestamps_ns: np.ndarray | None = None,
                   ) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    """Map the eye-movement model's gaze into the world camera.

    The calibration is map_recording's (vergence bias from the tag hold,
    seating offset, fused depth per Neon fixation), computed from the
    measured gaze (measured_gaze_deg, n x 2 azimuth/elevation on the Neon
    gaze grid, e.g. lens-corrected; default gaze.csv). The modelled gaze
    (model_gaze_deg, same grid, NaN where unmodelled) is then mapped with
    depth per model interval (depth_per_model_interval).

    model_timestamps_ns: the model's grid, when Neon's dropped samples were
    inserted (eyeDataProcessing.uniform_gaze_grid). It must hold every
    gaze.csv time; model_gaze_deg, model_label and model_table are then on
    this grid, while measured_gaze_deg stays on gaze.csv's rows.

    Returns:
        model_table: one row per model sample (default: per Neon gaze sample): timestamp [ns], gaze x/y
            [px] (one-based world pixels), azimuth/elevation [deg] in the
            world camera, inverse distance [1/m].
        measured_table: map_recording's table (mapper rows) for the measured
            gaze, with its quality flags.
        metadata: map_recording's metadata plus depth_source.
    """
    geometry = geometry or load_geometry()
    pixels = pixels or WorldPixels()
    s_meas = None if measured_gaze_deg is None else azel_to_vec(measured_gaze_deg[:, 0], measured_gaze_deg[:, 1])
    c = _calibrate(gaze, eye_states, mapper_gaze, geometry, pixels, tag_frames,
                   fallback_vergence_bias_deg, tag_size_m, s_override=s_meas)
    d, F, rig, q_fix, q_prior = c["d"], c["F"], c["rig"], c["q_fix"], c["q_prior"]
    measured_table, metadata = _mapped_output(
        c, depth_per_sample(d, F, q_fix, q_prior), pixels, geometry, fallback_vergence_bias_deg)
    model_gaze_deg = np.asarray(model_gaze_deg, float)
    if model_timestamps_ns is None:
        ns, t, F_model = d["ns"], d["t"], F
    else:
        ns = np.asarray(model_timestamps_ns, np.int64)
        pos = np.searchsorted(ns, d["ns"])
        if np.any(pos >= ns.size) or not np.array_equal(ns[np.minimum(pos, ns.size - 1)], d["ns"]):
            raise ValueError("model_timestamps_ns must contain every Neon gaze time")
        t = (ns - d["ns"][0]) / 1e9                       # as d["t"], on the model grid
        F_model = [dict(f, idx=pos[f["idx"]]) for f in F]  # fixation samples as grid rows
    if model_gaze_deg.shape != (ns.size, 2):
        raise ValueError("model_gaze_deg must have one row per model sample")
    q = depth_per_model_interval(t, np.asarray(model_label), F_model, q_fix, q_prior)
    s = azel_to_vec(model_gaze_deg[:, 0], model_gaze_deg[:, 1])
    az, el = rig.world_azel(s, q)
    px = pixels.to_px(azel_to_vec(az, el))
    model_table = pd.DataFrame({
        "timestamp [ns]": ns, "gaze x [px]": px[:, 0], "gaze y [px]": px[:, 1],
        "azimuth [deg]": az, "elevation [deg]": el, "inverse distance [1/m]": q,
    })
    metadata["depth_source"] = "fused depth per Neon fixation, held over each model interval"
    return model_table, measured_table, metadata


def _mapped_output(c: dict, q: np.ndarray, pixels: WorldPixels, geometry: RigGeometry,
                   fallback_vergence_bias_deg) -> tuple[pd.DataFrame, dict]:
    """map_recording's table and metadata from a calibration and per-sample depth."""
    d, F, rig, cal, vinfo, tag, source = (c[k] for k in ("d", "F", "rig", "cal", "vinfo", "tag", "source"))
    q_prior, ipd = c["q_prior"], c["ipd"]
    az, el = rig.world_azel(d["s"], q)
    W = azel_to_vec(az, el)
    px = pixels.to_px(W)

    flag_bin, bin_thr = binocular_disagreement(d, F)
    Wf = np.array([unit(np.nanmedian(W[f["idx"]], 0)) for f in F])
    Wm = np.array([f["w"] for f in F])
    fix_dist = angle_deg(Wf, Wm)
    flag_map = np.zeros(len(q), bool)
    for f, dist in zip(F, fix_dist):
        if dist > MAPPER_DISAGREEMENT_DEG:
            flag_map[f["idx"]] = True
    r = d["mapper_rows"]
    table = pd.DataFrame({
        "timestamp [ns]": d["ns"][r],
        "gaze x [px]": px[r, 0], "gaze y [px]": px[r, 1],
        "azimuth [deg]": az[r], "elevation [deg]": el[r],
        "inverse distance [1/m]": q[r], "fixation id": d["fid"][r],
        "binocular disagreement": flag_bin[r].astype(np.int8),
        "mapper disagreement": flag_map[r].astype(np.int8),
        "outside image": (~np.isfinite(px[r, 0])).astype(np.int8),
    }, columns=list(OUTPUT_COLUMNS))

    finite = np.isfinite(fix_dist)
    metadata = dict(
        geometry_version=geometry.version,
        seating_offset_az_deg=float(cal["seating_offset_deg"][0]),
        seating_offset_el_deg=float(cal["seating_offset_deg"][1]),
        seating_flag=cal["seating_flag"],
        vergence_bias_deg=vinfo["vergence_bias_deg"],
        vergence_bias_source=source,
        tag_status=tag["status"],
        tag_frames_used=int(tag["n_frames"]),
        tag_distance_m=float(tag["tag_distance_m"]),
        tag_bias_sd_deg=float(tag["bias_sd_deg"]),
        fallback_vergence_bias_deg=float(fallback_vergence_bias_deg)
        if source != "tag hold" else float("nan"),
        vergence_weight=cal["vergence_weight"],
        vergence_slope=cal["vergence_slope"],
        prior_inverse_distance_d=q_prior,
        prior_sd_d=vinfo["prior_sd_d"],
        vergence_noise_d=vinfo["vergence_noise_d"],
        interpupillary_distance_m=ipd,
        n_fixations=len(F),
        binocular_threshold_px=bin_thr,
        fixation_distance_to_mapper_median_deg=float(np.median(fix_dist[finite])),
        mapper_disagreement_fixation_fraction=float(np.mean(fix_dist[finite] > MAPPER_DISAGREEMENT_DEG)),
    )
    return table, metadata


def lens_offset_from_drawing(neon_pitch_deg: float) -> np.ndarray:
    """Drawing offset rotated into the Neon frame (metres), for a Neon axis
    pitched neon_pitch_deg below the drawing horizontal."""
    p = np.deg2rad(neon_pitch_deg)
    fwd = DRAWING_FORWARD_MM * np.cos(p) - DRAWING_UP_MM * np.sin(p)
    up = DRAWING_FORWARD_MM * np.sin(p) + DRAWING_UP_MM * np.cos(p)
    return np.array([0.0, -up, fwd]) / 1000


def _world_axis_azel(R: np.ndarray) -> tuple[float, float]:
    az, el = vec_to_azel((R.T @ np.array([0.0, 0.0, 1.0]))[None])
    return float(az[0]), float(el[0])


def _fit_rig(fixations: list[tuple[np.ndarray, np.ndarray, np.ndarray]], b: np.ndarray,
             reject_deg: float = 3.0) -> dict:
    """Kabsch rotation, then Huber quadratic correction, on pooled fixations."""
    S = np.vstack([f[0] for f in fixations]); W = np.vstack([f[1] for f in fixations])
    Q = np.concatenate([f[2] for f in fixations])
    ok = np.all(np.isfinite(W), 1)
    Dv = unit(S - Q[:, None] * b)
    use = ok.copy()
    for _ in range(6):
        R = _kabsch(Dv[use], W[use])
        r = angle_deg(Dv @ R.T, W)
        use = ok & (r < max(3 * 1.4826 * np.median(r[ok]), 1.0))
    pa, pe = vec_to_azel(Dv @ R.T); wa, we = vec_to_azel(W)
    use = ok & (np.hypot(wa - pa, we - pe) < reject_deg)
    X = _quad_terms(pa, pe)
    cx = _huber_fit(X[use], (wa - pa)[use]); cy = _huber_fit(X[use], (we - pe)[use])
    return dict(rotation=R, correction_az=cx, correction_el=cy,
                n_fixations=int(ok.sum()), n_used=int(use.sum()))


def fit_geometry(recordings: list[tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]],
                 *, pixels: WorldPixels | None = None, q_prior: float = 0.2,
                 tag_holds: list[dict] | None = None,
                 tag_size_m: float | None = None) -> dict:
    """Fit the rig constants as defineSceneToWorldCameraGeometry.m does.

    Python check of the MATLAB generator. Each recording is (gaze,
    eye_states, mapper_gaze). The lens offset's direction comes from the
    drawings, with the Neon pitch first taken from the frame line, then from
    the first fit (drawn world-camera pitch minus the fitted relative
    pitch). R and C are fitted on fixation medians pooled over recordings,
    with the mapper as target and depth from vergence.

    tag_holds set the offset's length: the drawn offset is scaled so the
    parallax it predicts at the AprilTag matches the measured parallax, as
    the mean ratio over usable holds (fit_lens_offset_scale). Scale and R, C
    are refitted in turn until the scale changes by less than TAG_SCALE_TOL.
    tag_holds default to derived/aprilTagParallax.mat (load_tag_holds), as
    in the MATLAB generator. With no usable hold this raises ValueError.
    """
    pixels = pixels or WorldPixels()
    fixations = []
    for gaze, eye_states, mapper_gaze in recordings:
        d = recording_arrays(gaze, eye_states, mapper_gaze, pixels)
        F = fixation_table(d)
        q, _ = vergence_depth(F, ipd_m(d), q_prior)
        fixations.append((np.array([f["s"] for f in F]), np.array([f["w"] for f in F]), q))
    neon_pitch = DRAWING_FRAME_PITCH_DEG
    for pass_ in range(2):
        b_drawn = lens_offset_from_drawing(neon_pitch)
        fit = _fit_rig(fixations, b_drawn)
        pitch_from_fit = DRAWING_WORLD_PITCH_DEG + _world_axis_azel(fit["rotation"])[1]
        if pass_ == 0:
            neon_pitch = pitch_from_fit
    if tag_holds is None:
        tag_holds = load_tag_holds()
    tag_size_m = tag_size_m or load_tag_size_m()
    scale, tag_table = 1.0, []
    for _ in range(TAG_SCALE_ITERS):
        rig = Rig(fit["rotation"], fit["correction_az"], fit["correction_el"], b_drawn)
        new_scale, tag_table = fit_lens_offset_scale(tag_holds, rig, tag_size_m)
        if not np.isfinite(new_scale):
            raise ValueError(f"No usable AprilTag hold among {len(tag_holds)} recordings "
                             "(none with a tag measurement and enough distant features)")
        done = abs(new_scale - scale) < TAG_SCALE_TOL
        scale = new_scale
        fit = _fit_rig(fixations, scale * b_drawn)
        if done:
            break
    fit.update(lens_offset_m=scale * b_drawn, lens_offset_drawn_m=b_drawn,
               lens_offset_scale=scale, tag_table=tag_table, neon_pitch_deg=neon_pitch,
               world_axis_az_deg=_world_axis_azel(fit["rotation"])[0],
               world_axis_el_deg=_world_axis_azel(fit["rotation"])[1])
    return fit


# ---------------------------------------------------------------- AprilTag hold
def load_tag_size_m(path: str | Path = TAG_SIZE_PATH) -> float:
    """Side of the AprilTag's black square (m), from derived/aprilTagSize.mat."""
    return float(np.squeeze(sio.loadmat(str(path))["tagSizeMm"])) / 1000


def load_tag_id(path: str | Path = TAG_SIZE_PATH) -> int:
    """ID of the AprilTag (tag36h11) shown at the start of every recording."""
    return int(np.squeeze(sio.loadmat(str(path))["tagId"]))


def load_tag_holds(path: str | Path = TAG_PARALLAX_PATH) -> list[dict]:
    """Tag holds measured by defineAprilTagParallax.m (derived/aprilTagParallax.mat),
    in the form measure_tag_hold returns."""
    m = sio.loadmat(str(path), squeeze_me=True, struct_as_record=False)
    rays = lambda a: np.asarray(a, float).reshape(-1, 3)
    vec = lambda a: np.atleast_1d(np.asarray(a, float)).reshape(-1)
    return [dict(path=str(h.file), subject=str(h.subject), activity=str(h.activity),
                 status=str(h.status), tag_scene=rays(h.tagScene), tag_world=rays(h.tagWorld),
                 tag_side_deg=vec(h.tagSideDeg), tag_time=vec(h.tagTime),
                 far_scene=rays(h.farScene), far_world=rays(h.farWorld))
            for h in np.atleast_1d(m["tagHolds"])]


def _tag_finder():
    """find(gray image) -> corners (4, 2) of the study's AprilTag in OpenCV
    (zero-based) pixels, or None."""
    import cv2
    params = cv2.aruco.DetectorParameters()
    params.cornerRefinementMethod = cv2.aruco.CORNER_REFINE_SUBPIX
    det = cv2.aruco.ArucoDetector(
        cv2.aruco.getPredefinedDictionary(cv2.aruco.DICT_APRILTAG_36h11), params)
    tag_id = load_tag_id()

    def find(im):
        c, ids, _ = det.detectMarkers(im)
        if ids is None or tag_id not in ids.ravel():
            return None
        return c[int(np.flatnonzero(ids.ravel() == tag_id)[0])][0].astype(float)
    return find


def _quad_centre(c: np.ndarray) -> np.ndarray:
    """Diagonal intersection of a quadrilateral (4, 2), corners in order."""
    p1, p2, p3, p4 = c
    t = np.linalg.solve(np.c_[p3 - p1, p2 - p4], p2 - p1)
    return p1 + t[0] * (p3 - p1)


def scene_pixel_rays(gaze: np.ndarray):
    """Scene pixel (zero-based, as Neon's gaze) -> unit ray, by linear
    interpolation of Neon's own gaze rows (pixel <-> azimuth, elevation)."""
    from scipy.interpolate import LinearNDInterpolator
    ok = np.isfinite(gaze["azimuthDeg"]) & np.isfinite(gaze["gazeXPx"])
    xy = np.c_[gaze["gazeXPx"][ok], gaze["gazeYPx"][ok]]
    Ia = LinearNDInterpolator(xy, gaze["azimuthDeg"][ok])
    Ie = LinearNDInterpolator(xy, gaze["elevationDeg"][ok])
    return lambda p: azel_to_vec(Ia(p[:, 0], p[:, 1]), Ie(p[:, 0], p[:, 1]))


def measure_tag_hold(path: str | Path, *, pixels: WorldPixels | None = None) -> dict:
    """Tag and distant-feature correspondences from a recording's opening tag hold.

    Every recording opens with an experimenter holding the AprilTag
    (derived/aprilTagSize.mat) at the end of a tape measure. Reads an
    intermediate.hdf5 (Neon scene video, world video, Neon gaze) read-only:

    1. The tag (tag36h11) is found in every TAG_COARSE_STEP-th scene frame
       within the first TAG_SEARCH_S of the world recording; the hold is the
       span of those detections, padded by 1 s, and is then searched frame
       by frame.
    2. For each scene detection, the world frame nearest in time (within
       TAG_MATCH_S) is searched, upsampled 2x. Each pair gives the tag
       centre's scene ray and world ray, and its angular size in the scene
       camera. Close-ups (larger than TAG_CLOSEUP_FACTOR x the median size)
       are dropped.
    3. In TAG_FAR_FRAMES frames over the hold, SIFT features are matched
       between the scene frame (downsampled to the world camera's scale)
       and the world frame. All matches are kept; fit_lens_offset_scale
       decides which count as distant.

    This is the Python version of defineAprilTagParallax.m, whose output
    (derived/aprilTagParallax.mat, read by load_tag_holds) the geometry fit
    uses. The detectors differ (OpenCV here, MATLAB Computer Vision Toolbox
    there), so the two give close but not identical measurements.

    Returns scene and world unit rays (n, 3) for the tag and for features,
    and the tag's angular side (deg) per pair.
    """
    import cv2
    import h5py
    pixels = pixels or WorldPixels()
    with h5py.File(path, "r") as f:
        completed = f.attrs.get("completed", True)
        if isinstance(completed, bytes):
            completed = completed.decode()
        empty = dict(path=str(path), tag_scene=np.empty((0, 3)), tag_world=np.empty((0, 3)),
                     tag_side_deg=np.empty(0), far_scene=np.empty((0, 3)),
                     far_world=np.empty((0, 3)), tag_time=np.empty(0))
        if str(completed).upper() not in ("TRUE", "1"):
            return dict(empty, status="file not marked completed")
        if "Neon/sceneVideo/frames" not in f or "GKA/worldVideo/frames" not in f:
            return dict(empty, status="no scene or world video in file")
        to_ray = scene_pixel_rays(f["Neon/eyeData/raw/gaze/data"][:])
        sv, st = f["Neon/sceneVideo/frames"], f["Neon/sceneVideo/commonTCorrected"][:]
        wv, wt = f["GKA/worldVideo/frames"], f["GKA/worldVideo/commonTCorrected"][:]
        find = _tag_finder()
        window = np.flatnonzero((st >= wt[0]) & (st <= wt[0] + TAG_SEARCH_S))
        coarse = [k for k in window[::TAG_COARSE_STEP]
                  if find(cv2.cvtColor(sv[k], cv2.COLOR_RGB2GRAY)) is not None]
        if not coarse:
            return dict(empty, status="tag not detected in scene video")
        t0, t1 = st[min(coarse)] - 1.0, st[max(coarse)] + 1.0
        ts, cs, side, cw = [], [], [], []
        for k in np.flatnonzero((st >= t0) & (st <= t1) & (st >= wt[0])):
            c = find(cv2.cvtColor(sv[k], cv2.COLOR_RGB2GRAY))
            if c is None:
                continue
            kw = int(np.argmin(np.abs(wt - st[k])))
            if abs(wt[kw] - st[k]) > TAG_MATCH_S:
                continue
            im = cv2.resize(wv[kw], None, fx=2, fy=2, interpolation=cv2.INTER_CUBIC)
            w = find(im)
            if w is None:
                continue
            v = to_ray(c)
            ts.append(st[k]); cs.append(_quad_centre(c))
            side.append(np.mean([angle_deg(v[i], v[(i + 1) % 4]) for i in range(4)]))
            cw.append(_quad_centre((w + 0.5) / 2 - 0.5) + 1)     # one-based world pixels
        if not ts:
            return dict(empty, status="tag not detected in a matching world frame")
        ts, cs, side, cw = np.array(ts), np.array(cs), np.array(side), np.array(cw)
        keep = np.isfinite(side)
        keep &= side < TAG_CLOSEUP_FACTOR * np.median(side[keep])
        tag_scene = to_ray(cs[keep]); tag_world = pixels.to_vec(cw[keep, 0], cw[keep, 1])
        good = np.all(np.isfinite(tag_scene), 1) & np.all(np.isfinite(tag_world), 1)
        tag_scene, tag_world = tag_scene[good], tag_world[good]
        tag_side, tag_time = side[keep][good], ts[keep][good]
        if tag_time.size == 0:
            return dict(empty, status="tag not detected in a matching world frame")

        sift, bf = cv2.SIFT_create(4000), cv2.BFMatcher()
        far_s, far_w = [], []
        for t in np.linspace(tag_time.min(), tag_time.max(), TAG_FAR_FRAMES):
            k = int(np.argmin(np.abs(st - t))); kw = int(np.argmin(np.abs(wt - st[k])))
            if abs(wt[kw] - st[k]) > TAG_MATCH_S:
                continue
            S = cv2.resize(cv2.cvtColor(sv[k], cv2.COLOR_RGB2GRAY), None, fx=TAG_SIFT_SCALE,
                           fy=TAG_SIFT_SCALE, interpolation=cv2.INTER_AREA)
            k1, d1 = sift.detectAndCompute(S, None)
            k2, d2 = sift.detectAndCompute(wv[kw], None)
            if d1 is None or d2 is None or len(k1) < 2 or len(k2) < 2:
                continue
            m = [a for a, b in bf.knnMatch(d1, d2, k=2) if a.distance < 0.75 * b.distance]
            if len(m) < 20:
                continue
            p1 = (np.array([k1[a.queryIdx].pt for a in m]) + 0.5) / TAG_SIFT_SCALE - 0.5
            p2 = np.array([k2[a.trainIdx].pt for a in m]) + 1
            far_s.append(to_ray(p1)); far_w.append(pixels.to_vec(p2[:, 0], p2[:, 1]))
    far_scene = np.vstack(far_s) if far_s else np.empty((0, 3))
    far_world = np.vstack(far_w) if far_w else np.empty((0, 3))
    good = np.all(np.isfinite(far_scene), 1) & np.all(np.isfinite(far_world), 1)
    return dict(path=str(path), tag_scene=tag_scene, tag_world=tag_world, tag_side_deg=tag_side,
                tag_time=tag_time, far_scene=far_scene[good], far_world=far_world[good],
                status="measured")


def fit_lens_offset_scale(holds: list[dict], rig: Rig, tag_size_m: float) -> tuple[float, list[dict]]:
    """Scale on rig.b that makes the predicted tag parallax match the measured.

    Per hold, offsets are taken against the rig at infinite distance:
    measured parallax = median tag elevation offset - median offset of
    distant features (scene elevation > TAG_FAR_MIN_EL_DEG, within
    TAG_FAR_INLIER_DEG of the median), which removes the housing's seating.
    The prediction is the rig's elevation shift at the tag's inverse distance
    (angular size / tag size). Holds with fewer than TAG_FAR_MIN_FEATURES
    distant features are skipped. The scale is the mean of the per-hold
    ratios measured / predicted; NaN when no hold is usable (each row's
    "status" says why it was skipped).
    """
    table = []
    for h in holds:
        row = dict(path=h["path"], n_tag=len(h["tag_side_deg"]), n_far=0, ratio=np.nan,
                   status=h.get("status", "measured"))
        if row["n_tag"] == 0:
            if row["status"] == "measured":
                row["status"] = "tag not detected"
            table.append(row); continue
        _, pe = rig.world_azel(h["tag_scene"], np.zeros(row["n_tag"]))
        _, we = vec_to_azel(h["tag_world"])
        q = np.deg2rad(h["tag_side_deg"]) / tag_size_m
        _, pe_q = rig.world_azel(h["tag_scene"], q)
        fa, fe = vec_to_azel(h["far_scene"])
        pa0, pe0 = rig.world_azel(h["far_scene"], np.zeros(len(fa)))
        wa0, we0 = vec_to_azel(h["far_world"])
        dx, dy = wa0 - pa0, we0 - pe0
        far = fe > TAG_FAR_MIN_EL_DEG
        if far.any():
            mx, my = np.median(dx[far]), np.median(dy[far])
            far &= np.hypot(dx - mx, dy - my) < TAG_FAR_INLIER_DEG
        row.update(n_far=int(far.sum()), tag_distance_m=float(1 / np.median(q)))
        if far.sum() >= TAG_FAR_MIN_FEATURES:
            measured = float(np.median(we - pe) - np.median(dy[far]))
            predicted = float(np.median(pe_q - pe))
            row.update(measured_deg=measured, predicted_deg=predicted, ratio=measured / predicted,
                       status="used")
        else:
            row["status"] = f"too few distant features ({int(far.sum())})"
        table.append(row)
    ratios = np.array([r["ratio"] for r in table], float)
    ratios = ratios[np.isfinite(ratios)]
    return (float(np.mean(ratios)) if ratios.size else float("nan")), table


# ---------------------------------------------------------------- vergence at the tag hold
def video_frames(path: str | Path):
    """read_frames for a video file: read_frames(indices) yields (index, gray
    frame) for ascending zero-based frame indices. Reads sequentially, without
    seeking, so the indices match the frame count exactly."""
    import cv2

    def read_frames(indices):
        cap = cv2.VideoCapture(str(path))
        try:
            pos = 0
            for k in indices:
                if k < pos:
                    raise ValueError("frame indices must ascend")
                while pos < k:
                    if not cap.grab():
                        return
                    pos += 1
                ok, frame = cap.read()
                pos += 1
                if not ok:
                    return
                yield int(k), cv2.cvtColor(frame, cv2.COLOR_BGR2GRAY)
        finally:
            cap.release()
    return read_frames


def scene_pixel_model(gaze: pd.DataFrame):
    """Scene pixel (zero-based, as Neon's gaze) -> unit ray, by a polynomial
    of degree SCENE_MODEL_DEGREE in (x, y) fitted by least squares to Neon's
    own gaze rows (pixel -> azimuth, elevation). Neon's map is smooth (about
    5e-4 deg RMS from this fit), and unlike interpolation the polynomial is
    defined near the image edge, outside the gaze samples. Used for the tag's
    corners; mapGazeToWorldCamera.m fits the same polynomial."""
    g = _columns(gaze)
    x, y, az, el = (pd.to_numeric(g[k], errors="coerce").to_numpy(float)
                    for k in ("gazeXPx", "gazeYPx", "azimuthDeg", "elevationDeg"))
    ok = np.isfinite(x) & np.isfinite(y) & np.isfinite(az) & np.isfinite(el)

    def terms(px, py):
        u = (px - SCENE_MODEL_CENTRE_PX[0]) / SCENE_MODEL_SCALE_PX
        v = (py - SCENE_MODEL_CENTRE_PX[1]) / SCENE_MODEL_SCALE_PX
        return np.column_stack([u ** i * v ** j for i in range(SCENE_MODEL_DEGREE + 1)
                                for j in range(SCENE_MODEL_DEGREE + 1 - i)])
    X = terms(x[ok], y[ok])
    with np.errstate(all="ignore"):
        coef = np.linalg.lstsq(X, np.column_stack([az[ok], el[ok]]), rcond=None)[0]

    def to_ray(p):
        p = np.atleast_2d(np.asarray(p, float))
        with np.errstate(all="ignore"):
            a = terms(p[:, 0], p[:, 1]) @ coef
        return azel_to_vec(a[:, 0], a[:, 1])
    return to_ray


def detect_tag_frames(read_frames, scene_ns: np.ndarray,
                      search_s: float = TAG_VERGENCE_SEARCH_S) -> dict:
    """Scene frames that show the AprilTag during the recording's opening hold.

    read_frames(indices) yields (index, gray frame), as video_frames does;
    scene_ns are the scene frames' Neon timestamps (world_timestamps.csv).
    The tag is searched for in every TAG_COARSE_STEP-th frame within the
    first search_s of the scene video; the hold is the span of those
    detections, padded by 1 s, and is then searched frame by frame. Only the
    scene camera is used.

    Returns ns (n,) and corners (n, 4, 2), zero-based scene pixels as in
    Neon's gaze, and a status: "detected" or "tag not detected in scene video".
    This is the Python version of detectTagFrames.m.
    """
    scene_ns = np.asarray(scene_ns, np.int64)
    find = _tag_finder()
    window = np.flatnonzero(scene_ns <= scene_ns[0] + search_s * 1e9)
    coarse = [k for k, im in read_frames(window[::TAG_COARSE_STEP]) if find(im) is not None]
    if not coarse:
        return dict(ns=np.empty(0, np.int64), corners=np.empty((0, 4, 2)),
                    status="tag not detected in scene video")
    t0, t1 = scene_ns[min(coarse)] - 1e9, scene_ns[max(coarse)] + 1e9
    ns, corners = [], []
    for k, im in read_frames(np.flatnonzero((scene_ns >= t0) & (scene_ns <= t1))):
        c = find(im)
        if c is not None:
            ns.append(scene_ns[k]); corners.append(c)
    return dict(ns=np.array(ns, np.int64), corners=np.array(corners, float).reshape(-1, 4, 2),
                status="detected")


def tag_vergence_bias(d: dict, to_ray, tag_frames: dict, tag_size_m: float) -> dict:
    """The participant's vergence at infinity, from this recording's tag hold.

    to_ray turns scene pixels into rays (scene_pixel_model). For each tag
    frame, the tag's inverse distance is its angular side (from the corners'
    rays) over its size, and the measured vergence is the median
    over the eye samples within TAG_VERGENCE_WINDOW_S whose gaze ray is within
    TAG_ON_TAG_DEG of the tag centre (at least TAG_VERGENCE_MIN_SAMPLES). The
    bias is the median over frames of measured vergence minus the vergence
    geometry predicts for that distance (interpupillary distance x inverse
    distance), assuming vergence follows distance with unit gain. A hold
    needs TAG_VERGENCE_MIN_FRAMES such frames.
    """
    out = dict(status=tag_frames.get("status", "detected"), vergence_bias_deg=np.nan,
               n_frames=0, tag_distance_m=np.nan, bias_sd_deg=np.nan)
    if len(tag_frames["ns"]) == 0:
        return out
    hv, ipd = vergence_deg(d), ipd_m(d)
    q, v = [], []
    for ns, c in zip(tag_frames["ns"], tag_frames["corners"]):
        rays = to_ray(c)
        side = np.mean([angle_deg(rays[i], rays[(i + 1) % 4]) for i in range(4)])
        centre = unit(to_ray(_quad_centre(c)[None])[0])
        if not (np.isfinite(side) and np.all(np.isfinite(centre))):
            continue
        lo, hi = np.searchsorted(d["ns"], [ns - TAG_VERGENCE_WINDOW_S * 1e9,
                                           ns + TAG_VERGENCE_WINDOW_S * 1e9 + 1])
        sel = np.arange(lo, hi)
        sel = sel[~d["obs"][sel]]
        on = sel[angle_deg(d["s"][sel], centre[None]) < TAG_ON_TAG_DEG]
        if on.size < TAG_VERGENCE_MIN_SAMPLES:
            continue
        q.append(np.deg2rad(side) / tag_size_m)
        v.append(np.nanmedian(hv[on]))
    q, v = np.array(q), np.array(v)
    ok = np.isfinite(v)
    q, v = q[ok], v[ok]
    out["n_frames"] = int(q.size)
    if q.size < TAG_VERGENCE_MIN_FRAMES:
        out["status"] = f"tag not fixated in enough frames ({q.size})"
        return out
    residual = v - np.rad2deg(ipd * q)
    out.update(status="measured", vergence_bias_deg=float(np.median(residual)),
               tag_distance_m=float(np.median(1 / q)), bias_sd_deg=robust_sd(residual))
    return out


def fallback_vergence_bias(F: list[dict], population_bias_deg: float) -> tuple[float, bool]:
    """Vergence bias for a recording without a usable tag hold: the
    population's bias, but no more than the vergence of the recording's
    FALLBACK_FAR_PERCENTILE-th percentile fixation, so that nearly all
    fixations lie no farther than infinity. Uses only this recording, and
    holds for any activity. Returns the bias and whether the cap applied."""
    cap = float(np.nanpercentile([f["verg"] for f in F], FALLBACK_FAR_PERCENTILE))
    return (cap, True) if cap < population_bias_deg else (float(population_bias_deg), False)


def load_vergence_bias_prior(path: str | Path = VERGENCE_PRIOR_PATH) -> float:
    """The population's vergence bias (deg), from derived/vergenceBiasPrior.mat
    (defineVergenceBiasPrior.m): the median over participants of each
    participant's median tag-hold bias."""
    return float(np.squeeze(sio.loadmat(str(path))["populationVergenceBiasDeg"]))


def measure_tag_vergence(path: str | Path, *, pixels: WorldPixels | None = None) -> dict:
    """One recording's vergence bias from its own tag hold. Reads an
    intermediate.hdf5 read-only. The Python version of the per-recording step
    of defineVergenceBiasPrior.m (whose detector differs, so the two are
    close but not identical)."""
    import h5py
    import cv2
    pixels = pixels or WorldPixels()
    row = dict(path=str(path), status="measured", vergence_bias_deg=np.nan, n_tag_frames=0,
               tag_distance_m=np.nan)
    with h5py.File(path, "r") as f:
        completed = f.attrs.get("completed", True)
        if isinstance(completed, bytes):
            completed = completed.decode()
        if str(completed).upper() not in ("TRUE", "1"):
            return dict(row, status="file not marked completed")
        if "Neon/sceneVideo/frames" not in f:
            return dict(row, status="no scene video in file")
        table = lambda key: pd.DataFrame(f[key][:])
        gaze, eyes = table("Neon/eyeData/raw/gaze/data"), table("Neon/eyeData/raw/3dEyeStates/data")
        frames = f["Neon/sceneVideo/frames"]
        read = lambda idx: ((int(k), cv2.cvtColor(frames[k], cv2.COLOR_RGB2GRAY)) for k in idx)
        tag_frames = detect_tag_frames(read, f["Neon/sceneVideo/timestampNs"][:])
    empty_mapper = pd.DataFrame(dict(timestampNs=np.empty(0, np.int64), gazeXPx=[], gazeYPx=[]))
    d = recording_arrays(gaze, eyes, empty_mapper, pixels)
    tag = tag_vergence_bias(d, scene_pixel_model(gaze), tag_frames, load_tag_size_m())
    row.update(status=tag["status"], vergence_bias_deg=tag["vergence_bias_deg"],
               n_tag_frames=tag["n_frames"], tag_distance_m=tag["tag_distance_m"])
    return row
