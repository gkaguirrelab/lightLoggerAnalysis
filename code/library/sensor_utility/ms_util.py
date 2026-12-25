"""Utility functions for minispectrometer (MS) sensor data processing.

Provides constants, parsing, and plotting utilities for working with
minispectrometer readings including the AS, TS, LS (accelerometer), and
temperature sensors. Supports serial packet parsing, chunk-based data
loading, and accelerometer timestamp generation.
"""

import hashlib
import os
import sys
from functools import lru_cache
from pathlib import Path
from typing import Any, Iterable

import matplotlib.pyplot as plt
from matplotlib.axes import Axes
from matplotlib.figure import Figure
import numpy as np
import pandas as pd
import scipy.io
import scipy.linalg
import scipy.optimize
from natsort import natsorted
from tqdm.auto import tqdm


# Project folders holding the calibration data and the derived files.
_PROJECT_ROOT: Path = Path(__file__).resolve().parents[3]
_DATA_DIR: Path = _PROJECT_ROOT / "data"
_DERIVED_CALIBRATION_DIR: Path = _PROJECT_ROOT / "derived"


# Add this offset to MS timestamps to align them with the world camera.
# Units are milliseconds; divide by 1000 before adding to timestamps in seconds.
MS_TIME_OFFSET: float = -139.354

"""Define Characteristics of the minispectrometer device"""
MS_FPS: int = 2 # Capture at APPROXIMATELY 2 FPS. The MS is more variable than others and does not maintain as tight of an FPS
MS_COMPRESSED_FRAME_SHAPE: np.ndarray = np.array([1552], dtype=np.uint16) # MS data is read in packets of 148 bytes 
MS_COM_PORT: str = '/dev/ttyACM0' if sys.platform.startswith('linux') else '/dev/tty.usbmodem142201' # Port nomenclature changes between operating systems 
MS_BAUDRATE: int = 115200 # Baudrate for communication with the on-board Arduino 
MS_AS_CHANNELS: int = 10 # Number of channels in the MS AS sensor readings 
MS_AS_DTYPE: object = np.uint16 # Define the type of the AS sensor readings
MS_TS_CHANNELS: int = 2 # Number of channels in the MS TS sensor readings
MS_TS_DTYPE: object = np.uint16 # Define the type of the TS sensor readings 
MS_LS_CHANNELS: int = 6 # Number of channels from the LS chip (X, Y, R) for
                         # acceleration and (ΩP, ΩR, ΩY) for rotation 
MS_LS_DTYPE: object = np.int16 # Define the data type of the MS accelerometer readings
MS_LS_BUFFER_SIZE: int = 127  # Number of readings from all LS channels in a single MS packet/reading
MS_TEMP_CHANNELS: int = 1 # Number of channels in the MS temp sensor readings
MS_TEMP_DTYPE: object = np.float32 # Define the data type of the MS temperature readings
MS_UNCOMPRESSED_FRAME_SHAPE: np.ndarray = np.array([ MS_AS_CHANNELS + 
                                                     MS_TS_CHANNELS + 
                                                     (MS_LS_CHANNELS * MS_LS_BUFFER_SIZE) +
                                                     MS_TEMP_CHANNELS
                                                   ], 
                                                    dtype=np.uint16
                                                   ) # MS data is then uncompressed and parsed into numpy as 73 numbers
MS_MODE_DICT: dict[str, str] = {"wait": "W", # Define a mapping between semantic names for modes and their arduino names
                                "calibration": "C", 
                                "science": "S"
                                } 

# Define the list of the MS sensor names
MS_SENSOR_NAMES: list[str] = ["AS", "TS", "LS", "TEMP"]

# Define a mapping between names of sensor and the number of channels they have 
MS_NAMES_AND_CHANNELS: dict[str, int] = {sensor_name: num_channels
                                         for sensor_name, num_channels 
                                         in zip(MS_SENSOR_NAMES, (MS_AS_CHANNELS, MS_TS_CHANNELS, MS_LS_CHANNELS, MS_TEMP_CHANNELS))
                                        }


# Minispect-only spectral estimate under a two-class spectral prior. The
# MATLAB twin is estimateMinispectRadianceSpectrum.m; both read the same
# derived files, which only the MATLAB define* routines write:
#   derived/ASM7341_spectralSensitivity_numeric.mat  (defineMinispectSensitivity)
#   derived/minispectRadianceWeights.mat              (defineMinispectRadianceWeights)
#   derived/minispectSpectralPrior.mat                (defineMinispectSpectralPrior)
#   derived/sensorToPhotoreceptorMatrix.mat           (defineSensorToPhotoreceptorMatrix)
MS_SENSITIVITY_FILE: Path = _DERIVED_CALIBRATION_DIR / "ASM7341_spectralSensitivity_numeric.mat"
MS_WEIGHTS_FILE: Path = _DERIVED_CALIBRATION_DIR / "minispectRadianceWeights.mat"
MS_PRIOR_FILE: Path = _DERIVED_CALIBRATION_DIR / "minispectSpectralPrior.mat"
MS_PHOTORECEPTOR_FILE: Path = _DERIVED_CALIBRATION_DIR / "sensorToPhotoreceptorMatrix.mat"

# Version of the GKA/MSProcessed contents: 1 = joint minispect + camera fit
# (estimateJointRadianceSpectrum; files without the attribute), 2 = this estimator.
MS_PROCESSED_VERSION: int = 2
MS_ESTIMATOR_NAME: str = "minispectSpectralPrior"
MS_ESTIMATOR_RIDGE: float = 1e-3      # covariance ridge, as a fraction of its mean variance
MS_ESTIMATOR_SCALE_SD: float = 1.0    # prior SD of the overall level, relative to the level
MS_ESTIMATOR_MIN_CHANNELS: int = 3    # readings with fewer usable channels are NaN
MS_ESTIMATOR_PASSES: int = 2          # level updates per class
MS_CHANNEL_NAMES: tuple[str, ...] = ("F1", "F2", "F3", "F4", "F5", "F6", "F7", "F8", "Clear", "NIR")


def _mat_text(value: Any) -> str:
    """Return a MATLAB char array (as loaded by scipy) as a Python string."""
    return str(np.asarray(value).squeeze()) if np.size(value) else ""


def file_sha256(path: str | os.PathLike[str]) -> str:
    """Return the SHA-256 hex digest of a file's bytes."""
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


@lru_cache(maxsize=1)
def load_minispect_calibration() -> dict[str, Any]:
    """Load the derived files used by the minispect spectral estimate.

    Returns:
        A dictionary (shared: do not modify its arrays) with
        sensitivity_wl (801,), sensitivity (10, 801) peak-normalized,
        weights (10,) log10 counts per W/m^2/sr, rel_err (10,),
        saturation_count, wl (145,) prior grid in nm, mu (145, 2),
        sigma (145, 145, 2), classes, forward (10, 145) sensitivity times
        the grid step, ybar and smel (145,) photopic and melanopic weights
        times the step, km_photo, km_mel, and per-file provenance
        (weights_file, weights_created, weights_hash, prior_file,
        prior_created, prior_hash).

    Raises:
        FileNotFoundError: A derived file is missing; run the MATLAB define
            routines (defineAllScript).
    """
    for path in (MS_SENSITIVITY_FILE, MS_WEIGHTS_FILE, MS_PRIOR_FILE, MS_PHOTORECEPTOR_FILE):
        if not path.is_file():
            raise FileNotFoundError(f"{path} not found; create it with the MATLAB define routines (defineAllScript).")

    sensitivity_data: dict[str, Any] = scipy.io.loadmat(MS_SENSITIVITY_FILE)
    sensitivity_wl: np.ndarray = np.asarray(sensitivity_data["miniSpectWls"], dtype=np.float64).reshape(-1)
    sensitivity: np.ndarray = np.asarray(sensitivity_data["miniSpectT"], dtype=np.float64)
    sensitivity = sensitivity / sensitivity.max(axis=1, keepdims=True)

    weights_data: dict[str, Any] = scipy.io.loadmat(MS_WEIGHTS_FILE)
    prior_data: dict[str, Any] = scipy.io.loadmat(MS_PRIOR_FILE)
    photoreceptor: dict[str, Any] = scipy.io.loadmat(MS_PHOTORECEPTOR_FILE)

    wl: np.ndarray = np.asarray(prior_data["wl"], dtype=np.float64).reshape(-1)
    step: float = float(wl[1] - wl[0])

    def to_grid(values: np.ndarray) -> np.ndarray:
        # Linear interpolation, zero outside the table (as MATLAB interp1(..., "linear", 0)).
        return np.interp(wl, sensitivity_wl, values, left=0.0, right=0.0)

    forward: np.ndarray = np.vstack([to_grid(row) for row in sensitivity]) * step
    ybar: np.ndarray = to_grid(np.asarray(photoreceptor["T_xyz_minispect"], dtype=np.float64)[1]) * step
    smel: np.ndarray = to_grid(np.asarray(photoreceptor["T_mel_minispect"], dtype=np.float64).reshape(-1)) * step

    return {
        "sensitivity_wl": sensitivity_wl,
        "sensitivity": sensitivity,
        "weights": np.asarray(weights_data["weights"], dtype=np.float64).reshape(-1),
        "rel_err": np.asarray(weights_data["relErr"], dtype=np.float64).reshape(-1),
        "saturation_count": float(np.asarray(weights_data["saturationCount"]).item()),
        "wl": wl,
        "S": np.array([wl[0], step, wl.size], dtype=np.float64),
        "mu": np.asarray(prior_data["mu"], dtype=np.float64),
        "sigma": np.asarray(prior_data["Sigma"], dtype=np.float64),
        "classes": tuple(str(np.asarray(name).squeeze()) for name in np.asarray(prior_data["classes"]).reshape(-1)),
        "forward": forward,
        "ybar": ybar,
        "smel": smel,
        "km_photo": float(np.asarray(photoreceptor["Km_photo"]).item()),
        "km_mel": float(np.asarray(photoreceptor["Km_mel"]).item()),
        "weights_file": f"derived/{MS_WEIGHTS_FILE.name}",
        "weights_created": _mat_text(weights_data.get("created", "")),
        "weights_hash": file_sha256(MS_WEIGHTS_FILE),
        "prior_file": f"derived/{MS_PRIOR_FILE.name}",
        "prior_created": _mat_text(prior_data.get("created", "")),
        "prior_hash": file_sha256(MS_PRIOR_FILE),
    }


def estimate_minispect_radiance_spectrum(
    counts: np.ndarray,
    calibration: dict[str, Any] | None = None,
    channels: Iterable[str] = MS_CHANNEL_NAMES,
    rel_err: np.ndarray | None = None,
    ridge: float = MS_ESTIMATOR_RIDGE,
    scale_sd: float = MS_ESTIMATOR_SCALE_SD,
) -> dict[str, np.ndarray]:
    """Estimate each reading's radiance spectrum from the minispect counts alone.

    Python twin of estimateMinispectRadianceSpectrum.m (see its help for the
    model). Per reading and prior class c (daylight, electric), the spectrum
    L >= 0 on 380-1100 nm (5 nm) minimizes

        sum_i ((A_i L - y_i) / sigma_i)^2 + (L - s mu_c)' (s^2 S_c)^-1 (L - s mu_c),

    y = counts / 10**weights, sigma_i = y_i sqrt(rel_err_i^2 + 1 / counts_i),
    S_c = Sigma_c + scale_sd^2 mu_c mu_c' + ridge mean(diag(Sigma_c)) I, with
    the level s started from the least-squares scale of A mu_c on the used
    F1-F7 channels and updated twice to the solution's sum over 380-780 nm.
    The class with the larger Gaussian evidence is kept. Channels with
    0 < counts < saturation_count are used; readings with fewer than three
    usable channels are NaN.

    Args:
        counts: (n, >=10) raw counts; the first ten columns are F1-F8, Clear, NIR.
        calibration: From load_minispect_calibration (default), or a dictionary
            with the same keys (for example to test against a fixture).
        channels: Channels that may enter the fit (default all ten).
        rel_err: (10,) relative errors (default: the weights file's).
        ridge: Covariance ridge, as a fraction of the mean variance.
        scale_sd: Prior SD of the overall level, relative to the level.

    Returns:
        Dictionary of per-reading arrays: radiance (n, 145) W/m^2/sr/nm, lux,
        melanopic_edi, scale (radiance summed over 380-780 nm), class_index
        (1 daylight, 2 electric, 0 not fitted), class_prob (n, 2),
        predicted_counts (n, 10), used_channels (n, 10) bool,
        near_ir_fraction (radiance above 780 nm / total), prior_distance
        (Mahalanobis distance of the shape from its class); and S (3,).
    """
    cal: dict[str, Any] = load_minispect_calibration() if calibration is None else calibration
    # numpy with Apple's Accelerate BLAS raises spurious divide/overflow
    # warnings from ordinary matrix products, so floating-point warnings are
    # silenced here; unusable readings come out NaN by construction.
    with np.errstate(all="ignore"):
        return _estimate_minispect_radiance_spectrum(counts, cal, channels, rel_err, ridge, scale_sd)


def _estimate_minispect_radiance_spectrum(
    counts: np.ndarray,
    cal: dict[str, Any],
    channels: Iterable[str],
    rel_err: np.ndarray | None,
    ridge: float,
    scale_sd: float,
) -> dict[str, np.ndarray]:
    """Body of estimate_minispect_radiance_spectrum (see there)."""
    values: np.ndarray = np.atleast_2d(np.asarray(counts, dtype=np.float64))
    n_channels: int = len(MS_CHANNEL_NAMES)
    if values.shape[1] < n_channels:
        raise ValueError(f"Minispect counts need {n_channels} channels; got shape {values.shape}.")
    values = values[:, :n_channels]
    n_readings: int = len(values)

    weights: np.ndarray = np.asarray(cal["weights"], dtype=np.float64)
    errors: np.ndarray = np.asarray(cal["rel_err"] if rel_err is None else rel_err, dtype=np.float64)
    forward: np.ndarray = cal["forward"]
    mu: np.ndarray = cal["mu"]
    wl: np.ndarray = cal["wl"]
    n_wl: int = wl.size
    visible: np.ndarray = wl <= 780
    n_classes: int = mu.shape[1]

    # Per class: the level-free prior covariance and the inverse of its lower Cholesky factor.
    prior_cov: list[np.ndarray] = []
    prior_rows: list[np.ndarray] = []
    for class_index in range(n_classes):
        sigma: np.ndarray = cal["sigma"][:, :, class_index]
        cov: np.ndarray = (
            sigma + scale_sd ** 2 * np.outer(mu[:, class_index], mu[:, class_index])
            + ridge * np.mean(np.diag(sigma)) * np.eye(n_wl)
        )
        prior_cov.append(cov)
        prior_rows.append(scipy.linalg.solve_triangular(np.linalg.cholesky(cov), np.eye(n_wl), lower=True))

    y: np.ndarray = values / 10.0 ** weights
    allowed: np.ndarray = np.isin(np.array(MS_CHANNEL_NAMES), list(channels))
    used: np.ndarray = (
        (values < cal["saturation_count"]) & (values > 0) & np.isfinite(y) & allowed
    )
    narrow: np.ndarray = np.arange(7)   # F1-F7

    radiance: np.ndarray = np.full((n_readings, n_wl), np.nan)
    scale: np.ndarray = np.full(n_readings, np.nan)
    class_out: np.ndarray = np.zeros(n_readings, dtype=np.int8)
    class_prob: np.ndarray = np.full((n_readings, n_classes), np.nan)
    prior_distance: np.ndarray = np.full(n_readings, np.nan)

    for reading in range(n_readings):
        u: np.ndarray = used[reading]
        if np.count_nonzero(u) < MS_ESTIMATOR_MIN_CHANNELS:
            continue
        y_k: np.ndarray = y[reading]
        sig: np.ndarray = y_k * np.sqrt(errors ** 2 + 1.0 / np.maximum(values[reading], 1.0))
        u_narrow: np.ndarray = narrow[u[narrow]]
        if u_narrow.size == 0:
            u_narrow = np.flatnonzero(u)
        a_used: np.ndarray = forward[u]
        data_rows: np.ndarray = a_used / sig[u, None]
        data_target: np.ndarray = y_k[u] / sig[u]

        log_evidence: np.ndarray = np.full(n_classes, -np.inf)
        fits: list[np.ndarray | None] = [None] * n_classes
        levels: np.ndarray = np.full(n_classes, np.nan)
        for class_index in range(n_classes):
            mu_c: np.ndarray = mu[:, class_index]
            a_mu: np.ndarray = forward[u_narrow] @ mu_c
            level: float = float(a_mu @ y_k[u_narrow] / (a_mu @ a_mu))
            if not level > 0:
                continue
            rows: np.ndarray = prior_rows[class_index]
            prior_target: np.ndarray = rows @ mu_c
            spectrum: np.ndarray | None = None
            for _ in range(MS_ESTIMATOR_PASSES):
                system: np.ndarray = np.vstack((data_rows, rows / level))
                target: np.ndarray = np.concatenate((data_target, prior_target))
                spectrum, _ = scipy.optimize.nnls(system, target, maxiter=50 * n_wl)
                level = float(spectrum[visible].sum())
                if not level > 0:
                    break
            if not level > 0 or spectrum is None:
                continue
            fits[class_index] = spectrum
            levels[class_index] = level
            cov_y: np.ndarray = level ** 2 * (a_used @ prior_cov[class_index] @ a_used.T) + np.diag(sig[u] ** 2)
            residual: np.ndarray = y_k[u] - a_used @ (level * mu_c)
            chol: np.ndarray = np.linalg.cholesky(cov_y)
            whitened: np.ndarray = scipy.linalg.solve_triangular(chol, residual, lower=True)
            log_evidence[class_index] = -0.5 * (whitened @ whitened + 2.0 * np.sum(np.log(np.diag(chol))))

        if np.all(np.isinf(log_evidence)):
            continue
        best: int = int(np.argmax(log_evidence))
        prob: np.ndarray = np.exp(log_evidence - log_evidence[best])
        class_prob[reading] = prob / prob.sum()
        class_out[reading] = best + 1
        radiance[reading] = fits[best]
        scale[reading] = levels[best]
        prior_distance[reading] = np.linalg.norm(prior_rows[best] @ (radiance[reading] / scale[reading] - mu[:, best]))

    predicted: np.ndarray = radiance @ forward.T
    near_ir: np.ndarray = radiance[:, ~visible].sum(axis=1) / radiance.sum(axis=1)
    return {
        "radiance": radiance,
        "S": np.asarray(cal["S"], dtype=np.float64).copy(),
        "lux": cal["km_photo"] * np.pi * (radiance @ cal["ybar"]),
        "melanopic_edi": cal["km_mel"] * np.pi * (radiance @ cal["smel"]),
        "scale": scale,
        "class_index": class_out,
        "class_prob": class_prob,
        "predicted_y": predicted,
        "predicted_counts": predicted * 10.0 ** weights,
        "used_channels": used,
        "near_ir_fraction": near_ir,
        "prior_distance": prior_distance,
    }


def _write_illuminance_channel_diagnostics(output_path: str | os.PathLike[str], matlab_diagnostics: Any, timestamps: np.ndarray | None) -> None:
    """Write the eight- and nine-channel diagnostic calculations to an archive."""
    available: bool = bool(np.asarray(matlab_diagnostics["available"]).squeeze())
    if(not available):
        raise RuntimeError("MATLAB could not calculate the nine-channel illuminance diagnostics.")

    raw_counts: np.ndarray = np.asarray(matlab_diagnostics["raw_counts"], dtype=float)
    illuminance_by_channel: np.ndarray = np.asarray(matlab_diagnostics["illuminance_by_channel"], dtype=float)
    lux_8_channels: np.ndarray = np.asarray(matlab_diagnostics["lux_8_channels"], dtype=float).reshape(-1)
    lux_9_channels: np.ndarray = np.asarray(matlab_diagnostics["lux_9_channels"], dtype=float).reshape(-1)
    difference_lux: np.ndarray = np.asarray(matlab_diagnostics["difference_8_minus_9_lux"], dtype=float).reshape(-1)
    maximum_absolute_difference_lux: float = float(np.asarray(matlab_diagnostics["maximum_absolute_difference_lux"]).squeeze())
    maximum_relative_difference: float = float(np.asarray(matlab_diagnostics["maximum_relative_difference"]).squeeze())
    exactly_identical: bool = bool(np.asarray(matlab_diagnostics["exactly_identical"]).squeeze())
    numerically_identical: bool = bool(np.asarray(matlab_diagnostics["numerically_identical"]).squeeze())
    comparison_tolerance_lux: float = float(np.asarray(matlab_diagnostics["comparison_tolerance_lux"]).squeeze())

    timestamp_array: np.ndarray = np.full(lux_8_channels.shape, np.nan, dtype=float) if timestamps is None else np.asarray(timestamps, dtype=float).reshape(-1)
    if(timestamp_array.size != lux_8_channels.size):
        raise ValueError("Diagnostic timestamps and illuminance vectors must have the same length.")

    destination: Path = Path(output_path)
    destination.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(destination, timestamp=timestamp_array, raw_counts_8_channels=raw_counts[:, :8], converted_lux_per_channel_8_channels=illuminance_by_channel[:, :8], average_lux_8_channels=lux_8_channels, raw_counts_9_channels=raw_counts[:, :9], converted_lux_per_channel_9_channels=illuminance_by_channel[:, :9], average_lux_9_channels=lux_9_channels, difference_8_minus_9_lux=difference_lux, maximum_absolute_difference_lux=maximum_absolute_difference_lux, maximum_relative_difference=maximum_relative_difference, exactly_identical=exactly_identical, numerically_identical=numerically_identical, comparison_tolerance_lux=comparison_tolerance_lux)


def ms_counts_to_illuminance(ms_counts: np.ndarray, diagnostics: bool=False, diagnostics_output_path: str | os.PathLike[str] | None=None, timestamps: np.ndarray | None=None, matlab_engine: object | None=None) -> np.ndarray:
    """Convert minispect AS_0-AS_7 counts to illuminance using MATLAB."""
    import matlab

    # Validate and select the eight production spectral channels.
    ms_counts = np.asarray(ms_counts, dtype=float)
    if(ms_counts.ndim != 2 or ms_counts.shape[1] < 8):
        raise ValueError(f"Minispect counts must be a 2-D array with at least 8 channels. Got shape {ms_counts.shape}.")
    selected_counts: np.ndarray = ms_counts[:, :8]

    # Preserve the sample timeline while excluding values that cannot enter the logarithmic calibration.
    valid_samples: np.ndarray = np.all(np.isfinite(selected_counts) & (selected_counts > 0), axis=1)
    illuminance: np.ndarray = np.full(len(ms_counts), np.nan, dtype=float)
    if(not np.any(valid_samples)):
        return illuminance
    if(diagnostics and ms_counts.shape[1] < 9):
        raise ValueError("Nine-channel diagnostics require at least 9 minispect channels.")

    # Reuse a caller-owned MATLAB session when available, otherwise create one for this conversion.
    need_to_initialize_engine: bool = matlab_engine is None
    if(need_to_initialize_engine):
        import matlab.engine as matlab_engine_module
        matlab_engine = matlab_engine_module.start_matlab()
        matlab_engine.tbUseProject("lightLoggerAnalysis", nargout=0)

    # Diagnostics additionally require AS_8 for the legacy nine-channel comparison.
    matlab_input_counts: np.ndarray = ms_counts[valid_samples] if diagnostics else selected_counts[valid_samples]
    matlab_counts: matlab.double = matlab.double(matlab_input_counts.tolist())
    if(diagnostics):
        converted_illuminance: Any
        matlab_diagnostics: Any

        try:
            converted_illuminance, matlab_diagnostics = matlab_engine.msCounts2Illuminance(matlab_counts, "diagnostics", True, "verbose", False, nargout=2)

        finally:
            if(need_to_initialize_engine):
                matlab_engine.quit()

        if(diagnostics_output_path is not None):
            valid_timestamps: np.ndarray | None = None if timestamps is None else np.asarray(timestamps)[valid_samples]
            _write_illuminance_channel_diagnostics(diagnostics_output_path, matlab_diagnostics, valid_timestamps)

    else:
        try:
            converted_illuminance = matlab_engine.msCounts2Illuminance(matlab_counts, nargout=1)

        finally:
            if(need_to_initialize_engine):
                matlab_engine.quit()

    illuminance[valid_samples] = np.asarray(converted_illuminance, dtype=float).reshape(-1)
    return illuminance


""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

"""Define Characteristics of the sunglasses detector device"""
SUNGLASSES_SENSOR_ADDR: bytes = 0x6b # The address where the hall sunglasses sensor exists. This is what we will read from to get readings 
SUNGLASSES_UNCOMPRESSED_FRAME_SHAPE = np.array([1], dtype=np.uint16) # The sunglasses shape will be 2 bytes (as it is a 12 bit number). 
                                                                    # We will define nothing more in regards to this, as we will simply attach its readings to the MS 
                                                                    # readings. We will parse it first into its 16 bit form, so it takes up one slot
""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

"""Define Characteristics of the merged readings, that is, the datatype and shape"""
MS_SUNGLASSES_FRAME_DTYPE: object = np.float32  # Define the datatype of the saved readings from the MS and the sunglasses merged together 
MS_SUNGLASSES_FRAME_SHAPE: np.ndarray = MS_UNCOMPRESSED_FRAME_SHAPE + SUNGLASSES_UNCOMPRESSED_FRAME_SHAPE # Define the shape of the MS readings and the sunglasses readings merged 
MS_SUNGLASSES_METADATA_DTYPE: object = np.float64 # Define the datatype of the merged sensors' metadata (timestamps)
""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

def generate_accelerometer_t(t: np.ndarray | list | tuple) -> np.ndarray:
    """Generate a time vector for accelerometer readings.

    The default time vector associated with the MS buffer reading metadata
    cannot be used for accelerometer readings because they are sent as
    buffers of n readings. This function interpolates timestamps to produce
    a time vector with one entry per accelerometer sample.

    Args:
        t: Original timestamp vector from MS buffer metadata. Can be a
            numpy array, list, or tuple.

    Returns:
        A numpy array of interpolated timestamps with length
        ``MS_LS_BUFFER_SIZE * len(t)``.
    """
    # Convert to numpy array if passed in a list, for instance,
    # like from MATLAB
    if(isinstance(t, np.ndarray) is False):
        t = np.array(t)
    
    # If t is empty, just return t 
    if(len(t) == 0):
        return t

    # Ensure that the input vector is flattened 
    t = t.flatten()

    # Define an empty array that is MS_LS_BUFFER_SIZE times the original 
    LS_t: np.ndarray = np.empty(MS_LS_BUFFER_SIZE * len(t), dtype=MS_SUNGLASSES_METADATA_DTYPE)

    # Define a variable to keep track of where we should be inserting values 
    insertion_pointer: int = 0 

    # By the time the first timestamp arrives, there are already MS_LS_BUFFER_SIZE 
    # readings that all called that point in time. This is also true for every other timestamp
    # as well. That first start time is inherently impossible to know, so we can approximate it 
    # by taking the median of all the other ones 
    median_gap_length: float = np.median(np.diff(t))

    # We will fill in the first gap using the median gap length 
    gap_t: np.ndarray = np.linspace(start=t[0] - median_gap_length, stop=t[0],
                                    num=MS_LS_BUFFER_SIZE).flatten()
    
    # Save this filled gap into the newly built t vector 
    LS_t[insertion_pointer: insertion_pointer + MS_LS_BUFFER_SIZE ] = gap_t
    insertion_pointer += MS_LS_BUFFER_SIZE

    # Next, we will iterate over the timestamps we do have 
    for timestamp_num in range(1, len(t)):
        # We will retrieve the current and last reading timestamps. 
        # This will give us the gap that we will evenly fill in 
        current_timestamp: np.float64 = t[timestamp_num]
        previous_timestamp: np.float64 = t[timestamp_num - 1]

        # We will now generate evenly spaced timestamps to fill in this gap 
        gap_t: np.ndarray = np.linspace(start=previous_timestamp, stop=current_timestamp,
                                        num=MS_LS_BUFFER_SIZE).flatten()

        # Save this filled gap into the newly built t vector 
        LS_t[insertion_pointer: insertion_pointer + MS_LS_BUFFER_SIZE] = gap_t
        insertion_pointer += MS_LS_BUFFER_SIZE

    # Then return the correct timestamps 
    return LS_t


def plot_chunk_readings(
    t_vector: np.ndarray,
    readings_buffer: np.ndarray,
    axes: dict[str, Axes] | np.ndarray | None = None,
    verbose: bool = False,
) -> tuple[Figure, np.ndarray] | None:
    """Plot MS readings on the supplied sensor axes.

    Args:
        t_vector: One timestamp per reading, in seconds.
        readings_buffer: Combined MS readings, or AS-only counts when only AS is plotted.
        axes: Dictionary with any of AS_ax, TS_ax, LS_ax, and TEMP_ax.
            Omitted sensors are skipped. A legacy (2, 2) axes array is also
            accepted. None creates and displays all four panels.
        verbose: Show progress while plotting sensors and channels.

    Returns:
        Figure and axes array when creating a figure, otherwise None.
    """
    fig: Figure | None = None
    panel_axes: np.ndarray
    sensor_names: tuple[str, ...] = ("AS", "TS", "LS", "TEMP")

    # Create all panels by default, or map the legacy array to named axes.
    if axes is None:
        fig, panel_axes = plt.subplots(2, 2, figsize=(10, 10))
        axes = panel_axes
    if isinstance(axes, np.ndarray):
        axes = {
            f"{name}_ax": axes[index % 2, index // 2]
            for index, name in enumerate(sensor_names)
        }

    # Split the packed columns once. Only requested sensors are unpacked and labeled.
    sensor_readings: tuple = parse_SERIAL(readings_buffer)
    sensor_types: tuple = (MS_AS_DTYPE, MS_TS_DTYPE, MS_LS_DTYPE, MS_TEMP_DTYPE)
    prefixes: tuple[str, ...] = ("A", "T", "L", "c")

    for index, name in enumerate(tqdm(sensor_names, desc="Plotting MS sensors", disable=not verbose)):
        if f"{name}_ax" not in axes:
            continue

        ax: Axes = axes[f"{name}_ax"]
        channels: pd.DataFrame = reading_to_df(
            sensor_readings[index], sensor_types[index], sensor_name=prefixes[index],
        )

        # Accelerometer packets contain multiple samples per reading timestamp.
        time: np.ndarray = generate_accelerometer_t(t_vector) if name == "LS" else t_vector
        for label in tqdm(channels.columns, desc="Plotting MS channels", disable=not verbose):
            ax.plot(time, channels[label].to_numpy(), label=label)

        ax.set(title=name, xlabel="Time [s]", ylabel="Count")
        ax.legend(loc="upper right")

    if fig is not None:
        plt.show()
        return fig, panel_axes
    return None


def parse_packet(packet: bytes) -> tuple:
    """Parse a serial packet from the MS into raw sensor buffers.

    After receiving a packet of data from the MS over serial, splits it
    into separate numpy arrays for each sensor.

    Args:
        packet: Raw bytes received from the MS over serial.

    Returns:
        A tuple of ``(AS_channels, TS_channels, LS_channels, TEMP_channels)``
        as numpy arrays.
    """
    AS_channels: np.ndarray = np.frombuffer(packet[0:20], dtype=np.uint16)
    TS_channels: np.ndarray = np.frombuffer(packet[20:24], dtype=np.uint16)
    LS_channels: np.ndarray = np.frombuffer(packet[24 : len(packet) - 4 ], dtype=np.int16)
    TEMP_channels: np.ndarray = np.frombuffer(packet[-4:], dtype=np.float32)

    return AS_channels, TS_channels, LS_channels, TEMP_channels

def parse_readings(readings_buffer: np.ndarray) -> tuple:
    """Parse a recording buffer of MS readings into per-sensor DataFrames.

    Parses a single recording buffer shaped
    ``(nSeconds, MS_SUNGLASSES_FRAME_SHAPE)`` and returns the sensor data
    as DataFrames. Returning as numpy can sometimes help avoid crashes in
    MATLAB due to version mismatches with pandas.

    Args:
        readings_buffer: Array of MS readings with shape
            ``(nSeconds, MS_SUNGLASSES_FRAME_SHAPE)``.

    Returns:
        A tuple of ``(AS_df, TS_df, LS_df, LS_temp_df)`` as
        ``pd.DataFrame`` instances.
    """
    # First, we must parse the np.array of bytes into the respective sensors' bytes
    AS_channels, TS_channels, LS_channels, LS_temp = parse_SERIAL(readings_buffer)

    # Parse the readings into dataframes and return them
    AS_df: pd.DataFrame = reading_to_df(AS_channels, MS_AS_DTYPE, sensor_name='A')
    TS_df: pd.DataFrame = reading_to_df(TS_channels, MS_TS_DTYPE, sensor_name='T')
    LS_df: pd.DataFrame = reading_to_df(LS_channels, MS_LS_DTYPE, sensor_name='L')
    LS_temp_df: pd.DataFrame = reading_to_df(LS_temp, MS_TEMP_DTYPE, sensor_name='c')

    return AS_df, TS_df, LS_df, LS_temp_df

def parse_SERIAL(readings_buffer: np.ndarray) -> tuple:
    """Extract each sensor's data from the combined readings buffer.

    Splits the readings buffer by column ranges corresponding to each
    sensor and casts the data to the appropriate dtype.

    Args:
        readings_buffer: Combined readings array with all sensor channels
            along the column axis.

    Returns:
        A tuple of ``(AS_channels, TS_channels, LS_channels, LS_temp)``
        as numpy arrays with their respective dtypes.
    """
    # Define a variable to keep track of where we are in the buffer
    current_buffer_pos: int = 0 
    
    # Splice out the values and return them to their intended types 
    AS_channels: np.ndarray = np.ascontiguousarray(readings_buffer[:, current_buffer_pos:current_buffer_pos+MS_AS_CHANNELS])
    AS_channels = AS_channels.astype(MS_AS_DTYPE)
    current_buffer_pos += MS_AS_CHANNELS

    TS_channels: np.ndarray = np.ascontiguousarray(readings_buffer[:, current_buffer_pos:current_buffer_pos+MS_TS_CHANNELS])
    TS_channels = TS_channels.astype(MS_TS_DTYPE)
    current_buffer_pos += MS_TS_CHANNELS

    LS_channels: np.ndarray = np.ascontiguousarray(readings_buffer[:, current_buffer_pos: current_buffer_pos + (MS_LS_CHANNELS * MS_LS_BUFFER_SIZE)])
    LS_channels = LS_channels.astype(MS_LS_DTYPE)
    # Advance past the complete buffered accelerometer block, not just one
    # six-channel LS reading, so TEMP begins at the final MS value.
    current_buffer_pos += MS_LS_CHANNELS * MS_LS_BUFFER_SIZE

    LS_temp: np.ndarray = np.ascontiguousarray(readings_buffer[:, current_buffer_pos:current_buffer_pos+MS_TEMP_CHANNELS])
    LS_temp = LS_temp.astype(MS_TEMP_DTYPE)

    return AS_channels, TS_channels, LS_channels, LS_temp 


def reading_to_df(readings: np.ndarray,
                  channel_type : type,
                  sensor_name: str
                 ) -> pd.DataFrame:
    """Parse a reading buffer and return a DataFrame with labeled columns.

    Converts a raw numpy array of sensor readings into a pandas DataFrame
    with appropriately named columns and dtypes. For accelerometer (LS)
    data, unpacks the interleaved buffer format first.

    Args:
        readings: Raw numpy array of sensor readings.
        channel_type: The numpy dtype to cast each column to.
        sensor_name: Single-character sensor identifier (e.g., ``'A'``,
            ``'T'``, ``'L'``, ``'c'``). Prefix ``'L'`` triggers
            accelerometer unpacking.

    Returns:
        A ``pd.DataFrame`` with labeled columns and the specified dtype.
    """

    def unpack_accel_readings(buffer_of_buffers: np.ndarray) -> np.ndarray:
        """Unpack interleaved accelerometer buffer into a channel-separated array.

        Takes an array shaped ``(nRows, MS_LS_CHANNELS * MS_LS_BUFFER_SIZE)``
        where columns are interleaved accelerometer readings and reshapes
        it into ``(nRows * MS_LS_BUFFER_SIZE, MS_LS_CHANNELS)``.

        Args:
            buffer_of_buffers: Interleaved accelerometer data with shape
                ``(nRows, MS_LS_CHANNELS * MS_LS_BUFFER_SIZE)``.

        Returns:
            A numpy array with shape
            ``(nRows * MS_LS_BUFFER_SIZE, MS_LS_CHANNELS)``.
        """
        # Allocate a new array that is the correct shape 
        unpacked_buffer: np.ndarray = np.full((buffer_of_buffers.shape[0] * MS_LS_BUFFER_SIZE, MS_LS_CHANNELS), -1, dtype=np.int16)
        assert(buffer_of_buffers.shape[1] == MS_LS_CHANNELS * MS_LS_BUFFER_SIZE)

        # Iterate over the original buffer
        current_reading_num: int = 0 
        for packet_num in range(buffer_of_buffers.shape[0]):    
            # For a given packet, let's extract the 10 readings
            # from all the channels. They are stored in the format 
            # [r1a, r1b...r2a, r2b...]
            for channel_num in range(MS_LS_CHANNELS):
                # Assign 10 readings to the given channel by starting at the current channel num then counting by the number of channels in a reading until the end 
                unpacked_buffer[current_reading_num : current_reading_num + MS_LS_BUFFER_SIZE, channel_num] = buffer_of_buffers[packet_num, channel_num::MS_LS_CHANNELS]

            # Increment the current reading number by the number of readings we just filled in 
            current_reading_num += MS_LS_BUFFER_SIZE 

        return unpacked_buffer

    # Determine if this is the accelerometer readings or not 
    is_accelerometer: bool = sensor_name[0] == 'L'

    # Each packet from the MS included a buffer of accelerometer values, so if we are parsing 
    # the accelerometer, we need to unpack it first 
    readings = readings if is_accelerometer is False else unpack_accel_readings(readings)

    # Create a CSV from the numpy array of readings
    df: pd.DataFrame = pd.DataFrame(readings)
    
    # Form column names and their associated types for the readings   
    columns : list =  [ str(i) for i in range(df.shape[1]) ] if is_accelerometer is False else ['X', 'Y', 'Z', 'ΩP', 'ΩR', 'ΩY']
    types :list = [ channel_type for i in range(df.shape[1]) ]
    
    # Reformat the DataFrame with col names and types
    df.columns = columns 
    df = df.astype({col:type_ for col, type_ in zip(columns, types)})

    # Return the DF
    return df 

def ms_timestamps_from_chunks(
    raw_chunks_path: str | Path,
    verbose: bool = False,
) -> np.ndarray:
    """Load and concatenate MS timestamp chunks in natural filename order.

    Args:
        raw_chunks_path: Directory containing the MS metadata chunks.
        convert_to_seconds: Return stored seconds when True; return nanoseconds
            when False, matching the world timestamp helper's output units.
        verbose: Whether to display chunk-loading progress.

    Returns:
        One-dimensional NumPy array of MS timestamps in the requested units.

    Raises:
        FileNotFoundError: The recording path does not exist.
        NotADirectoryError: The recording path is not a directory.
        AssertionError: No MS metadata chunks are found.

    Notes:
        MS metadata stores seconds. Empty chunks contribute no samples, and
        gaps are preserved without inserting timestamps or applying offsets.
    """
    # Validate the directory before collecting its naturally sorted chunks.
    recording_path: Path = Path(raw_chunks_path).expanduser()
    if not recording_path.exists():
        raise FileNotFoundError(recording_path)
    if not recording_path.is_dir():
        raise NotADirectoryError(recording_path)

    chunks: list[Path] = natsorted([
        path for path in recording_path.iterdir()
        if path.is_file() and path.name.startswith("ms") and "metadata" in path.name
    ])
    assert chunks, f"0 MS metadata chunks found @ {recording_path}"

    # Flatten each stored chunk, preserving sample order and recording gaps.
    iterator: Iterable[Path] = tqdm(chunks, desc="Loading MS timestamps") if verbose else chunks
    timestamps: np.ndarray = np.concatenate([np.load(path).flatten() for path in iterator])

    # Stored timestamps already use seconds
    return timestamps


def ms_data_from_chunks(recording_path: str,
                        verbose: bool=False
                       ) -> tuple[np.ndarray, np.ndarray]:
    """Load and concatenate MS data and metadata chunks from a recording.

    Reads all minispectrometer chunk files from the given recording
    directory, parses them, and concatenates them into single arrays for
    data and metadata.

    Args:
        recording_path: Path to the directory containing MS chunk files.
        verbose: If True, display a progress bar while loading chunks.

    Returns:
        A tuple of ``(data, metadata)`` where ``data`` is a numpy array
        of shape ``(total_readings, n_channels)`` and ``metadata`` is a
        flattened numpy array of timestamps in seconds.

    Raises:
        AssertionError: If no MS chunks are found or if the number of data
            chunks does not match the number of metadata chunks.
        ValueError: Concatenated data and timestamps have different lengths.
        Exception: If chunk shapes are incompatible for concatenation.

    Notes:
        Timestamp loading is shared with ms_timestamps_from_chunks. No gaps
        are filled and no sensor timing offsets are applied.
    """
    # First, we need to find all of the MS chunks
    ms_data_chunks: list[str] = natsorted([os.path.join(recording_path, filename)
                                           for filename in os.listdir(recording_path)
                                           if filename.startswith("ms")
                                           and "metadata" not in filename
                                          ]
                                        )
    ms_metadata_chunks: list[str] = natsorted([os.path.join(recording_path, filename)
                                           for filename in os.listdir(recording_path)
                                           if filename.startswith("ms")
                                           and "metadata" in filename
                                          ]
                                        )
    assert len(ms_data_chunks) > 0, f"0 MS Chunks found @ {recording_path}"
    assert len(ms_data_chunks) == len(ms_metadata_chunks), f"Recording @ {recording_path} has different number of chunks/metadata"

    # Initialize the output variables 
    # that will have all the chunk data joined 
    data: list[np.ndarray] | np.ndarray = []

    # Once we have the paths to the MS chunks, we will simply read them in 
    path_iterator: Iterable = range(len(ms_data_chunks)) if verbose is False else tqdm(range(len(ms_data_chunks)), desc="Loading MS chunks")
    for chunk_num in path_iterator:
        # Retrieve the path to this chunk 
        data_chunk_path: str = ms_data_chunks[chunk_num]

        # Parse the buffer, selecting only the AS chip
        data_buffer: np.ndarray = np.load(data_chunk_path)
        data_chunk: np.ndarray = parse_readings(data_buffer)[0].to_numpy() 

        # The last chunk may be empty, so just skip it if so
        if(len(data_chunk) == 0):
            continue 

        # Save this data in the running ararys         
        data.append(data_chunk)

    # Convert to np.ndarray 
    # and flatten to 1 long table of N channels for 
    # data, 1 long vector for metadata
    try:
        data = np.vstack(data)
    except:
        for idx, chunk in enumerate(data):
            print(f"Chunk: {idx} | Shape: {chunk.shape}")
        raise Exception("Shape error when converting data to numpy array")
    
    # Use our already existing function even if this repeats work so as not to copy implementation
    metadata: np.ndarray = ms_timestamps_from_chunks(recording_path, verbose=verbose)
    if len(data) != len(metadata):
        raise ValueError(f"MS data and timestamps have different lengths @ {recording_path}")

    return data, metadata

def main():
    """Entry point placeholder."""
    pass

if(__name__ == "__main__"):
    main()
