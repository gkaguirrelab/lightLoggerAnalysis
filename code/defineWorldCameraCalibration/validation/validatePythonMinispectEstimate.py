"""Check the Python minispect estimate against the MATLAB parity fixture.

ms_util.estimate_minispect_radiance_spectrum (Python) and
estimateMinispectRadianceSpectrum.m (MATLAB) implement the same estimator
and read the same derived files. minispectParityFixture.mat (beside this
file) holds 97 readings (the ColorChecker scenes, recorded walkOutdoor
readings, synthetic spectra) with the reference implementation's outputs;
validateMinispectByColorChecker.m checks MATLAB against it.

Run:  python validatePythonMinispectEstimate.py
Passes when lux and melanopic EDI agree within 0.5%, the class agrees
exactly, and the unfitted readings (NaN) are the same. Writes nothing.
"""

import sys
from pathlib import Path

import numpy as np
import scipy.io

_HERE: Path = Path(__file__).resolve().parent
sys.path.insert(0, str(_HERE.parents[1] / "library" / "sensor_utility"))

import ms_util  # noqa: E402


def main() -> int:
    fixture: dict = scipy.io.loadmat(_HERE / "minispectParityFixture.mat", simplify_cells=True)
    calibration: dict = ms_util.load_minispect_calibration()
    estimate: dict = ms_util.estimate_minispect_radiance_spectrum(fixture["counts"].T)

    fitted: np.ndarray = np.isfinite(fixture["expectedLux"])
    lux_diff: float = float(np.max(np.abs(estimate["lux"][fitted] / fixture["expectedLux"][fitted] - 1)))
    mel_diff: float = float(np.max(np.abs(estimate["melanopic_edi"][fitted] / fixture["expectedMelEDI"][fitted] - 1)))
    class_mismatches: int = int(np.sum(estimate["class_index"][fitted] != fixture["expectedClass"][fitted]))
    nan_equal: bool = bool(np.array_equal(np.isnan(estimate["lux"]), np.isnan(fixture["expectedLux"])))
    weights_diff: float = float(np.max(np.abs(calibration["weights"] - fixture["weights"])))

    print(f"weights max difference from the fixture: {weights_diff:.3g}")
    print(f"lux max relative difference: {lux_diff:.3g}")
    print(f"melanopic EDI max relative difference: {mel_diff:.3g}")
    print(f"class mismatches: {class_mismatches}; unfitted readings equal: {nan_equal}")
    passed: bool = lux_diff <= 0.005 and mel_diff <= 0.005 and class_mismatches == 0 and nan_equal
    print("PASS" if passed else "FAIL (if the weights or prior were rebuilt on purpose, regenerate the fixture)")
    return 0 if passed else 1


if __name__ == "__main__":
    sys.exit(main())
