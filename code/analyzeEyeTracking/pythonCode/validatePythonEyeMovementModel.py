"""Check the Python eye-movement model against the MATLAB parity fixture.

    python validatePythonEyeMovementModel.py <eyeModelParityFixturePlain.mat>

The fixture (eyeModelParityFixture.mat, from visualDietAnalysis) holds, for
one 90 s recording segment per activity, the exact inputs MATLAB's
fitEyeMovementModel received and its outputs. MATLAB tables and strings are
opaque to h5py, so the script reads the plain copy written by
exportFixtureForPython.m (same values; tables as groups of columns). That
copy also holds outputRepo, the outputs of this repository's
fitEyeMovementModel.m on the same inputs, which differ from the fixture's
only by a fix made on 27 Dec 2026 (in intersaccadic intervals of exactly two
samples the head-driven elevation summed the azimuth velocity: a cumsum along
the wrong dimension; 2 of the 7 cases, up to 0.05 deg). Python is compared with
outputRepo when present.

Pass: labels identical in every case and every other output equal to
rounding (tolerances below). Prints one line per case and exits 1 on failure.
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import eyeMovementModel as em  # noqa: E402

GAZE_TOL_DEG = 1e-6       # modelled gaze
TIME_TOL_S = 1e-9         # saccade and blink-fill onsets and durations
REL_TOL = 1e-6            # VOR matrix, noise, amplitudes, speeds


def _read(node):
    """MATLAB v7.3 group/dataset -> dict / numpy (transposed back to MATLAB order)."""
    if isinstance(node, h5py.Group):
        return {k: _read(node[k]) for k in node.keys()}
    cls = node.attrs.get("MATLAB_class", b"").decode()
    if node.attrs.get("MATLAB_empty", 0):
        return "" if cls == "char" else np.zeros(0)
    x = node[()]
    if cls == "char":
        return "".join(map(chr, np.asarray(x).ravel(order="F")))
    x = np.asarray(x).T
    if cls == "logical":
        x = x.astype(bool)
    if x.ndim == 2 and 1 in x.shape:
        x = x.ravel()
    if x.size == 1:
        return x.item()
    return x


def load_fixture(path):
    with h5py.File(path, "r") as f:
        n = int(_read(f["nCases"]))
        return [_read(f[f"c{c}"]) for c in range(1, n + 1)]


def _close(a, b, tol, rel=False):
    a = np.atleast_1d(np.asarray(a, float))
    b = np.atleast_1d(np.asarray(b, float))
    if a.shape != b.shape:
        return False, np.inf
    both_nan = np.isnan(a) & np.isnan(b)
    d = np.abs(a - b)
    d[both_nan] = 0
    if rel:
        d = d / np.fmax(np.abs(b), 1)
    if np.any(np.isnan(d)):
        return False, np.inf
    m = float(d.max()) if d.size else 0.0
    return m <= tol, m


def check_case(F):
    inp = F["input"]
    D = dict(t=inp["t"], fs=inp["fs"], C=inp["C"], L=inp["L"], R=inp["R"], fid=inp["fid"],
             obscured=inp["obscured"], gyro=inp["gyro"], px=inp["px"], activity=inp["activity"])
    t0 = time.time()
    M = em.fit_eye_movement_model(D)
    el = time.time() - t0
    O = F.get("outputRepo", F["output"])
    res = {}
    res["label"] = (np.array_equal(M["label"], np.asarray(O["label"]).astype(np.uint8)), 0)
    res["gaze"] = _close(M["gaze"], O["gaze"], GAZE_TOL_DEG)
    res["hv"] = _close(M["hv"], O["hv"], 1e-9, rel=True)
    res["vorW"] = _close(M["vor"]["W"], O["vor"]["W"], REL_TOL, rel=True)
    res["vorLag"] = (M["vor"]["lagS"] == O["vor"]["lagS"], 0)
    res["noise"] = _close(M["noiseDeg"], O["noiseDeg"], REL_TOL, rel=True)
    counts = all(M[k] == O[k] for k in ("nSpikes", "nTrimmedSaccades", "nSmallSaccades", "nMergedIntervals"))
    res["counts"] = (counts, 0)
    S, So = M["saccades"], O["saccades"]
    nS = int(So["nRows"])
    ok = S["iStart"].size == nS
    if ok and nS:
        ok = (np.array_equal(S["iStart"] + 1, np.atleast_1d(So["iStart"]).astype(int))
              and np.array_equal(S["iEnd"] + 1, np.atleast_1d(So["iEnd"]).astype(int))
              and all(np.array_equal(S[k], np.atleast_1d(So[k]).astype(bool))
                      for k in ("fitted", "binocular", "neonGap", "twoLeg", "outAndBack")))
    res["saccIdx"] = (ok, 0)
    if ok and nS:
        res["saccTime"] = max((_close(S[k], np.atleast_1d(So[k]), TIME_TOL_S) for k in
                               ("onsetS", "durS", "leg2OnsetS", "leg2DurS")), key=lambda r: (not r[0], r[1]))
        res["saccAmp"] = max((_close(S[k], np.atleast_1d(So[k]), REL_TOL, rel=True) for k in
                              ("ampDeg", "peakVelDegS", "dirDeg", "returnAmpDeg", "leg2DirDeg",
                               "leg2PeakVelDegS")), key=lambda r: (not r[0], r[1]))
    B, Bo = M["blinkFills"], O["blinkFills"]
    nB = int(Bo["nRows"])
    steps_o = Bo["step"].split("\n") if nB else []
    ok = B["iStart"].size == nB and (nB == 0 or (
        np.array_equal(B["iStart"] + 1, np.atleast_1d(Bo["iStart"]).astype(int))
        and np.array_equal(B["iEnd"] + 1, np.atleast_1d(Bo["iEnd"]).astype(int))
        and list(B["step"]) == steps_o))
    res["fillIdx"] = (ok, 0)
    if ok and nB:
        res["fillTime"] = max((_close(B[k], np.atleast_1d(Bo[k]), TIME_TOL_S) for k in ("onsetS", "durS")),
                              key=lambda r: (not r[0], r[1]))
    passed = all(r[0] for r in res.values())
    return passed, res, el, M


def main(argv):
    if len(argv) != 2:
        print(__doc__)
        return 2
    cases = load_fixture(argv[1])
    all_ok = True
    for F in cases:
        passed, res, el, M = check_case(F)
        all_ok &= passed
        bad = [f"{k} ({v[1]:.2g})" for k, v in res.items() if not v[0]]
        print(f"{F['subject']} {F['activity']:<12s} {'PASS' if passed else 'FAIL'}  "
              f"gaze max diff {res['gaze'][1]:.2g} deg  saccades {M['saccades']['iStart'].size}  "
              f"fills {M['blinkFills']['iStart'].size}  ({el:.1f} s)"
              + ("" if passed else "  failed: " + ", ".join(bad)))
    print("ALL PASS" if all_ok else "SOME FAILED")
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
