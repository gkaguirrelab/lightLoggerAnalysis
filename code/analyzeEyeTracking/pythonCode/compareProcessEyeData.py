"""Check eyeDataProcessing.process_eye_data against MATLAB's processEyeData.

    python compareProcessEyeData.py <folder with caseNN.mat and cases.txt>

Each caseNN.mat (written by exportProcessEyeData.m in upstreamAnalysis/eyeModel)
holds MATLAB's outputs for one full recording plus the inputs used (Neon
folder, activity, lens power, IMU clock correction). Python reruns the
recording and compares every output. Pass: masks, reasons, labels, saccade and
blink counts identical; numeric outputs equal to the tolerances below. Prints
one line per case and exits 1 on failure.
"""
from __future__ import annotations

import sys
import time
import warnings
from pathlib import Path

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import eyeDataProcessing as ep  # noqa: E402

TOL = dict(deg=1e-6, s=1e-9, mm=1e-9, rel=1e-6)


def _load(f: Path) -> dict:
    out = {}
    with h5py.File(f, "r") as h:
        for k, d in h.items():
            if not isinstance(d, h5py.Dataset):
                continue
            v = d[()]
            if d.attrs.get("MATLAB_class", b"") == b"char":
                out[k] = "".join(map(chr, v.ravel()))
            elif d.attrs.get("MATLAB_empty", 0):
                out[k] = np.zeros((0, 2))
            else:
                out[k] = np.squeeze(v.T) if v.ndim > 1 and min(v.shape) == 1 else v.T
    return out


def _maxdiff(a, b):
    a = np.asarray(a, float)
    b = np.asarray(b, float).reshape(a.shape)
    nan_a, nan_b = np.isnan(a), np.isnan(b)
    if not np.array_equal(nan_a, nan_b):
        return np.inf
    d = np.abs(a - b)[~nan_a]
    return float(d.max()) if d.size else 0.0


def main(folder: Path) -> int:
    names = (folder / "cases.txt").read_text().split()
    ok_all = True
    for name in names:
        m = _load(folder / f"{name}.mat")
        corr = m["corr"] if np.size(m["corr"]) else None
        lens = np.atleast_1d(m["lensPowerD"]).astype(float)
        t = time.perf_counter()
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            E = ep.process_eye_data(m["neonDir"], m["activity"], lens_power_d=lens,
                                    imu_time_correction=corr, mask_rule=m.get("maskRule", "events"))
        el = time.perf_counter() - t
        M = E["model"]
        fails = []

        def eq(label, a, b):
            if not np.array_equal(np.asarray(a).astype(float).ravel(), np.asarray(b).astype(float).ravel()):
                fails.append(label)

        def close(label, a, b, tol):
            d = _maxdiff(a, b)
            if not d <= tol:
                fails.append(f"{label} ({d:.2g})")
            return d

        eq("timestampNs", E["timestampNs"], m["timestampNs"])
        if "inserted" in m:
            eq("inserted", E["inserted"], m["inserted"].astype(bool))
        close("tS", E["tS"], m["tS"], TOL["s"])
        close("pxToDeg", E["raw"]["pxToDeg"], m["pxToDeg"], TOL["rel"])
        close("rawL", E["raw"]["L"], m["rawL"], TOL["deg"])
        close("lensFactor", E["lens"]["factor"], m["lensFactor"], 1e-12)
        dC = close("lensC", E["lens"]["C"], m["lensC"], TOL["deg"])
        close("lensL", E["lens"]["L"], m["lensL"], TOL["deg"])
        eq("obscured", E["mask"]["obscured"], m["obscured"])
        eq("reason", E["mask"]["reason"], m["reason"])
        close("fid", E["modelInput"]["fid"], m["fid"], 0)
        dG = close("gyro", E["modelInput"]["gyro"], m["gyro"], 1e-6)
        eq("label", M["label"], m["label"])
        dM = close("modelGaze", M["gaze"], m["modelGaze"], TOL["deg"])
        close("vorW", M["vor"]["W"], m["vorW"], TOL["rel"])
        close("vorLag", M["vor"]["lagS"], m["vorLagS"], 1e-12)
        nS = len(M["saccades"]["onsetS"])
        if nS != np.size(m["sacOnsetS"]):
            fails.append(f"nSaccades {nS} vs {np.size(m['sacOnsetS'])}")
        else:
            eq("sacIStart", np.asarray(M["saccades"]["iStart"]) + 1, m["sacIStart"])
            close("sacOnset", M["saccades"]["onsetS"], m["sacOnsetS"], TOL["s"])
        nB = len(E["blinks"])
        if nB != np.size(m["blinkStartS"]):
            fails.append(f"nBlinks {nB} vs {np.size(m['blinkStartS'])}")
        else:
            eq("blinkStartNs", E["blinks"]["startNs"], m["blinkStartNs"])
            eq("blinkEndNs", E["blinks"]["endNs"], m["blinkEndNs"])
            eq("blinkIsNeon", E["blinks"]["source"] == "neon", m["blinkIsNeon"])
        dP = close("pupil", E["pupil"], m["pupil"], TOL["mm"])
        dA = close("apertureMean", E["apertureMean"], m["apertureMean"], TOL["mm"])
        close("apertureDiff", E["apertureDiff"], m["apertureDiff"], TOL["mm"])
        dT = close("torsion", E["torsionDeg"], m["torsionDeg"], 1e-9)
        eq("obscuredPhysio", E["obscuredPhysio"], m["obscuredPhysio"])
        eq("blinkNeon", E["blinkNeon"], m["blinkNeon"])
        eq("imuTimeCorrected", E["imuTimeCorrected"], m["imuTimeCorrected"])

        status = "PASS" if not fails else "FAIL " + ", ".join(fails)
        ok_all &= not fails
        print(f"{name} {Path(m['neonDir']).parts[-3]} {m['activity']:<12} {m.get('maskRule', 'events'):<7} lens {lens} "
              f"corr {corr is not None:d}: {el:4.1f} s | max diff C {dC:.1g} gyro {dG:.1g} "
              f"model {dM:.1g} deg, pupil {dP:.1g} ap {dA:.1g} mm, torsion {dT:.1g} | "
              f"saccades {nS} blinks {nB} | {status}")
    print("ALL PASS" if ok_all else "FAILURES")
    return 0 if ok_all else 1


if __name__ == "__main__":
    sys.exit(main(Path(sys.argv[1])))
