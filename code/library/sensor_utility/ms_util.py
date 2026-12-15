"""Utility functions for minispectrometer (MS) sensor data processing.

Provides constants, parsing, and plotting utilities for working with
minispectrometer readings including the AS, TS, LS (accelerometer), and
temperature sensors. Supports serial packet parsing, chunk-based data
loading, and accelerometer timestamp generation.
"""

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
from natsort import natsorted
from scipy.interpolate import CubicSpline
from scipy.optimize import OptimizeResult, lsq_linear
from tqdm.auto import tqdm


# Define constants for the project calibration data used to reconstruct the
# environmental radiance spectrum from minispectrometer values.
_PROJECT_ROOT: Path = Path(__file__).resolve().parents[3]
_DATA_DIR: Path = _PROJECT_ROOT / "data"
_DERIVED_CALIBRATION_DIR: Path = _PROJECT_ROOT / "derived"

_MS_SPECTRAL_SENSITIVITY_DATA: dict[str, Any] = scipy.io.loadmat(
    _DATA_DIR / "ASM7341_spectralSensitivity_numeric.mat"
)
MS_SPECTRAL_WAVELENGTHS: np.ndarray = _MS_SPECTRAL_SENSITIVITY_DATA["miniSpectWls"].astype(np.float64, copy=False).reshape(-1)
MS_SPECTRAL_SENSITIVITY: np.ndarray = _MS_SPECTRAL_SENSITIVITY_DATA["miniSpectT"].astype(np.float64, copy=False)

_MS_RADIANCE_WEIGHT_DATA: dict[str, Any] = scipy.io.loadmat(
    _DERIVED_CALIBRATION_DIR / "minispectRadianceWeights.mat",
    simplify_cells=True,
)
MS_RADIANCE_WEIGHTS: np.ndarray = np.asarray(_MS_RADIANCE_WEIGHT_DATA["fitObj"]["coeff"], dtype=np.float64)[:MS_SPECTRAL_SENSITIVITY.shape[0], 1]
MS_SPECTRAL_SAMPLING: np.ndarray = np.array(
    [MS_SPECTRAL_WAVELENGTHS[0], np.diff(MS_SPECTRAL_WAVELENGTHS)[0], MS_SPECTRAL_WAVELENGTHS.size],
    dtype=np.float64,
)
MS_RADIANCE_SECOND_DERIVATIVE: np.ndarray = np.diff(
    np.eye(MS_SPECTRAL_WAVELENGTHS.size), n=2, axis=0
)
MS_RADIANCE_REGULARIZATION_BASE_ALPHA: float = 1e6
MS_RADIANCE_REGULARIZATION_REFERENCE_INTENSITY: float = 0.05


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


# Joint-fit defaults match estimateJointRadianceSpectrum.m. These are model
# choices, not measured calibration coefficients; callers may tune the fit defaults.
MS_JOINT_CHANNEL_COUNT: int = 7  # AS7341 F1-F7; combined with camera RGB.
MS_JOINT_WAVELENGTH_RANGE_NM: tuple[float, float] = (200.0, 1000.0)
MS_JOINT_BASE_ALPHA: float = 5e7
MS_JOINT_REFERENCE_INTENSITY: float = 0.05
MS_JOINT_BETA: float = 10.0
MS_JOINT_SOLVER_TOLERANCE: float = 1e-12
MS_JOINT_SOLVER_MAX_ITERATIONS: int = 5000


@lru_cache(maxsize=1)
def _joint_radiance_model(
    wavelength_range_nm: tuple[float, float] = MS_JOINT_WAVELENGTH_RANGE_NM,
) -> tuple[np.ndarray, np.ndarray]:
    """Return the joint sensitivity matrix and the fitted-wavelength mask.

    Args:
        wavelength_range_nm: Exclusive lower and upper fit limits in nanometers.

    Returns:
        A (10, n_wavelengths) sensitivity matrix, with seven MS rows followed
        by camera R, G, B, and a Boolean mask selecting wavelengths to fit.

    Notes:
        Each matrix row predicts one sensor reading from a candidate spectrum.
        Camera sensitivities are interpolated onto the MS wavelength grid,
        zeroed outside their measured range, and peak-normalized as in MATLAB.
        The result is cached; callers must not modify these shared arrays.
    """
    # Numeric export of the canonical MATLAB table (cameraWls=T{:,1},
    # cameraSens=[T.red,T.green,T.blue]); checked by the validation notebook.
    camera: dict[str, Any] = scipy.io.loadmat(
        _DATA_DIR / "IMX219_spectralSensitivity_numeric.mat"
    )

    # Interpolate each RGB sensitivity curve onto the same wavelengths as MS.
    # axis=0 means interpolation follows wavelength rows, preserving three columns.
    camera_t: np.ndarray = CubicSpline(
        camera["cameraWls"].ravel(), camera["cameraSens"], axis=0
    )(MS_SPECTRAL_WAVELENGTHS)

    # Do not extrapolate camera sensitivity beyond its calibrated wavelength range.
    camera_t[
        (MS_SPECTRAL_WAVELENGTHS < camera["cameraWls"].min())
        | (MS_SPECTRAL_WAVELENGTHS > camera["cameraWls"].max())
    ] = 0

    # Normalize each camera channel independently so its peak sensitivity is one.
    camera_t /= camera_t.max(axis=0)

    # Stack the sensor curves in exactly the order used for the observed readings.
    model: np.ndarray = np.vstack((
        MS_SPECTRAL_SENSITIVITY[:MS_JOINT_CHANNEL_COUNT], camera_t.T,
    ))

    # Fit only the wavelengths strictly inside the requested range.
    lower_nm, upper_nm = wavelength_range_nm
    active_wavelengths: np.ndarray = (MS_SPECTRAL_WAVELENGTHS > lower_nm) & (MS_SPECTRAL_WAVELENGTHS < upper_nm)
    if not np.any(active_wavelengths):
        raise ValueError(f"No calibrated wavelengths lie inside {wavelength_range_nm} nm.")

    return model, active_wavelengths


@lru_cache(maxsize=1)
def _load_photoreceptor_calibration() -> tuple[np.ndarray, np.ndarray, float, float]:
    """Load the photopic and melanopic calibration shared by all MS chunks.

    Returns:
        Photopic and melanopic wavelength weights, followed by their scale factors.
    """
    calibration: dict[str, Any] = scipy.io.loadmat(
        _DERIVED_CALIBRATION_DIR / "sensorToPhotoreceptorMatrix.mat"
    )
    photopic_weights: np.ndarray = np.asarray(calibration["T_xyz_minispect"], dtype=float)[1]
    melanopic_weights: np.ndarray = np.asarray(calibration["T_mel_minispect"], dtype=float).reshape(-1)
    assert photopic_weights.shape == (MS_SPECTRAL_WAVELENGTHS.size,), "Photopic calibration must match the spectrum wavelength grid."
    assert melanopic_weights.shape == photopic_weights.shape, "Melanopic calibration must match the spectrum wavelength grid."

    photopic_scale: float = float(calibration["Km_photo"].item())
    melanopic_scale: float = float(calibration["Km_mel"].item())
    return photopic_weights, melanopic_weights, photopic_scale, melanopic_scale


def estimate_joint_radiance_spectrum(
    minispect_values: np.ndarray,
    camera_rgb_radiance: np.ndarray,
    base_alpha: float = MS_JOINT_BASE_ALPHA,
    reference_intensity: float = MS_JOINT_REFERENCE_INTENSITY,
    beta: float = MS_JOINT_BETA,
    solver_tolerance: float = MS_JOINT_SOLVER_TOLERANCE,
    solver_max_iterations: int = MS_JOINT_SOLVER_MAX_ITERATIONS,
    wavelength_range_nm: tuple[float, float] = MS_JOINT_WAVELENGTH_RANGE_NM,
) -> tuple[np.ndarray, np.ndarray, float | np.ndarray, float | np.ndarray, float | np.ndarray, np.ndarray]:
    """Match estimateJointRadianceSpectrum using spatial/temporal RGB means.

    Args:
        minispect_values: One raw MS reading shaped (channels,) or a buffer
            shaped (readings, channels). The first seven channels enter the fit.
        camera_rgb_radiance: Calibrated camera RGB means shaped (3,) for one
            reading or (readings, 3) for a buffer, aligned with the MS readings.
        base_alpha: Base strength of the spectrum's smoothness penalty.
        reference_intensity: Reference signal used to increase smoothing for
            dimmer readings. Defaults match the MATLAB implementation.
        beta: Strength of the penalty on the spectrum's squared magnitude.
        solver_tolerance: Numerical convergence tolerance for bounded least squares.
        solver_max_iterations: Maximum iterations per reading. At the cap, use the solver's final spectrum.
        wavelength_range_nm: Exclusive fit limits in nanometers. Wavelengths outside
            the interval stay zero on the returned calibration grid.

    Returns:
        Six outputs in MATLAB order: spectrum, S, photopic illuminance in lux,
        melanopic EDI in lux, residual norm, and signed sensor residuals.
        S is [start_nm, step_nm, wavelength_count]. A single reading returns a
        one-dimensional spectrum, scalar lux/EDI/norm, and ten residuals.
        Buffered input adds a leading reading axis, except to the shared S array.

    Raises:
        ValueError: MS or RGB shapes are incompatible, or calibrated measurements
            are nonfinite or negative.
        RuntimeError: The solver fails for a reason other than reaching the iteration cap.
        AssertionError: Photoreceptor calibration does not match the wavelength grid.

    Notes:
        Spatial and temporal RGB means are sufficient; full camera images are
        not required. The solver balances measurement agreement, smoothness,
        and small spectral magnitude, subject to nonnegative spectral values.
        Lux and melanopic EDI are calculated from the resulting joint spectrum,
        using sensorToPhotoreceptorMatrix.mat. They are not independent MS-only
        estimates. A zero measurement vector returns a zero spectrum and outputs.
    """
    # Convert inputs once, retaining whether the caller supplied one reading.
    ms_counts: np.ndarray = np.asarray(minispect_values, dtype=np.float64)
    camera_rgb: np.ndarray = np.asarray(camera_rgb_radiance, dtype=np.float64)
    single_reading: bool = ms_counts.ndim == 1

    if ms_counts.ndim not in (1, 2):
        raise ValueError(f"MS readings must be one- or two-dimensional; got {ms_counts.shape}.")

    if ms_counts.shape[-1] < MS_JOINT_CHANNEL_COUNT:
        raise ValueError(f"MS readings need at least seven channels; got {ms_counts.shape}.")

    expected_rgb_shape: tuple[int, ...] = (3,) if single_reading else (len(ms_counts), 3)
    if camera_rgb.shape != expected_rgb_shape:
        raise ValueError(f"Camera RGB means must have shape {expected_rgb_shape}; got {camera_rgb.shape}.")

    # Give a single reading one row so the solver can process it like a buffer.
    if single_reading:
        ms_counts = ms_counts.reshape(1, -1)
        camera_rgb = camera_rgb.reshape(1, 3)

    # Convert the seven raw MS channels to integrated radiance, then append RGB.
    # Each row now contains the ten observations the spectrum must explain.
    calibrated_ms: np.ndarray = (
        ms_counts[:, :MS_JOINT_CHANNEL_COUNT]
        / 10 ** MS_RADIANCE_WEIGHTS[:MS_JOINT_CHANNEL_COUNT]
    )
    measurements: np.ndarray = np.concatenate((calibrated_ms, camera_rgb), axis=1)

    if not np.all(np.isfinite(measurements)):
        raise ValueError("Joint radiance measurements contain nonfinite values.")

    if np.any(measurements < 0):
        raise ValueError("Joint radiance measurements contain negative values.")

    # Reuse the calibrated model across readings and recording chunks.
    model: np.ndarray
    active_wavelengths: np.ndarray
    model, active_wavelengths = _joint_radiance_model(wavelength_range_nm)
    spectra: np.ndarray = np.zeros((len(ms_counts), model.shape[1]))
    channel_count: int = model.shape[0]
    errors: np.ndarray = np.empty((len(ms_counts), channel_count))

    # Eliminate fixed-zero variables: scipy requires strictly unequal bounds.
    forward: np.ndarray = model[:, active_wavelengths]
    derivative: np.ndarray = MS_RADIANCE_SECOND_DERIVATIVE[:, active_wavelengths]

    # The derivative rows penalize curvature; identity rows penalize magnitude.
    # Both penalties target zero, whereas sensor rows target the measured values.
    shrinkage: np.ndarray = np.sqrt(beta) * np.eye(np.count_nonzero(active_wavelengths))
    target: np.ndarray = np.zeros(
        forward.shape[0] + derivative.shape[0] + shrinkage.shape[0]
    )

    # Allocate the augmented system once per buffer; only smoothness changes.
    system: np.ndarray = np.vstack((forward, derivative, shrinkage))

    index: int
    observed: np.ndarray
    for index, observed in enumerate(measurements):
        # With no signal, the all-zero spectrum exactly satisfies all three goals.
        if not np.any(observed):
            errors[index] = 0
            continue

        # Dim readings receive stronger smoothing. Epsilon prevents division by zero.
        alpha: float = float(
            base_alpha * reference_intensity / (observed.mean() + np.finfo(float).eps)
        )

        # Update only the smoothness rows; sensor and shrinkage rows are unchanged.
        np.multiply(
            derivative, np.sqrt(alpha),
            out=system[channel_count:channel_count + len(derivative)],
        )
        target[:channel_count] = observed

        # Fit the active wavelengths with a nonnegative lower bound and no upper bound.
        fit: OptimizeResult = lsq_linear(
            system, target, bounds=(0, np.inf),
            tol=solver_tolerance, max_iter=solver_max_iterations,
        )
        # SciPy status 0 returns the final estimate at the iteration cap.
        if not fit.success and fit.status != 0:
            raise RuntimeError(
                f"Joint spectral fit failed at reading {index}: {fit.message}"
            )

        # Restore the complete spectrum, leaving excluded wavelengths at zero.
        # Residuals compare measurements with predictions, excluding penalty rows.
        spectra[index, active_wavelengths] = fit.x
        errors[index] = observed - model @ spectra[index]

    # Convert the fitted spectra using Geoff's wavelength-matched photoreceptor
    # sensitivities. These already share the MS sampling grid; pi converts the
    # scene radiance estimate to irradiance, matching the MATLAB implementation.
    photopic_weights, melanopic_weights, photopic_scale, melanopic_scale = _load_photoreceptor_calibration()
    illuminance_lux: np.ndarray = photopic_scale * (spectra @ photopic_weights * np.pi)
    melanopic_edi: np.ndarray = melanopic_scale * (spectra @ melanopic_weights * np.pi)

    # One Euclidean norm summarizes the ten measurement residuals for each reading.
    # This is not the solver's augmented objective, which also includes penalties.
    residual_norms: np.ndarray = np.linalg.norm(errors, axis=1)

    # Restore the caller's single-reading or buffer shape.
    if single_reading:
        return (
            spectra[0], MS_SPECTRAL_SAMPLING.copy(),
            float(illuminance_lux[0]), float(melanopic_edi[0]),
            float(residual_norms[0]), errors[0],
        )

    return (
        spectra, MS_SPECTRAL_SAMPLING.copy(), illuminance_lux,
        melanopic_edi, residual_norms, errors,
    )


def estimate_radiance_spectrum_form_ms(
    minispect_values: np.ndarray,
    visualize_results: bool = False,
    base_alpha: float = MS_RADIANCE_REGULARIZATION_BASE_ALPHA,
    reference_intensity: float = MS_RADIANCE_REGULARIZATION_REFERENCE_INTENSITY,
    solver_max_iterations: int = 5000,
) -> tuple[np.ndarray, np.ndarray, float | np.ndarray, np.ndarray]:
    """Estimate spectral radiance from the ten calibrated AS7341 channels.

    Args:
        minispect_values: Raw counts for one reading or a (readings, channels) buffer.
            The first ten columns contain F1-F8, Clear and NIR.
        visualize_results: Plot the reconstructed spectrum and fit for a single reading.
        base_alpha: Base strength of the smoothness penalty.
        reference_intensity: Reference signal for scaling the penalty by reading intensity.
        solver_max_iterations: Maximum bounded least-squares iterations per reading.

    Returns:
        Spectrum, wavelength sampling [start_nm, step_nm, count], residual norm and
        per-channel residuals. Buffered results have a leading reading axis except
        for the shared wavelength sampling.

    Raises:
        ValueError: The input dimensions or channel count are incompatible.
        RuntimeError: The spectral fit fails to converge.
    """
    # Retrieve the number of calibrated channels from the sensitivity matrix.
    n_channels: int = MS_SPECTRAL_SENSITIVITY.shape[0]

    # Convert the input to a floating-point array so that the same calculations
    # work for lists, integer sensor values, and floating-point sensor values.
    values: np.ndarray = np.asarray(minispect_values, dtype=np.float64)

    # A single reading has one dimension and a buffer of readings has two.
    # Reject other shapes because it is unclear which axis contains channels.
    if(values.ndim not in (1, 2)):
        raise ValueError(
            "Minispect values must be one reading shaped (n_channels,) or a "
            f"buffer shaped (n_readings, n_channels). Got shape {values.shape}."
        )

    # Record the original input form so that we can return the matching output
    # form after performing all calculations with a two-dimensional buffer.
    is_single_reading: bool = values.ndim == 1

    # As with the image transformations, visualization is only supported for
    # one reading so that each plotted line and marker has a clear meaning.
    if(visualize_results is True):
        assert is_single_reading, (
            "Radiance-spectrum visualization only supports a single reading "
            f"with shape (n_channels,). Got shape {values.shape}."
        )

    # Add a leading reading axis to a single reading. A supplied buffer already
    # has this shape and can pass through unchanged.
    values_buffer: np.ndarray = values
    if is_single_reading:
        values_buffer = values.reshape(1, -1)

    # Confirm that every reading contains all ten calibrated AS7341 channels.
    if(values_buffer.shape[1] < n_channels):
        raise ValueError(
            f"Each minispect reading must contain at least {n_channels} channels. "
            f"Got shape {values.shape}."
        )

    # Keep only the ten modeled channels. This also ignores any extra values in
    # each reading in the same way as the MATLAB implementation.
    selected_values: np.ndarray = values_buffer[:, :n_channels]

    # The NIR calibration measurement does not provide enough leverage to
    # estimate its channel weight reliably. Match the MATLAB implementation by
    # replacing it with the mean of the other nine channel weights.
    radiance_weights: np.ndarray = MS_RADIANCE_WEIGHTS.copy()
    radiance_weights[9] = np.mean(radiance_weights[:9])

    # Convert raw channel counts to calibrated integrated radiance by dividing
    # each channel by its fitted radiance calibration scale.
    calibrated_radiance_buffer: np.ndarray = (
        selected_values / np.power(10.0, radiance_weights)
    )

    # Retrieve the number of wavelength bins in each reconstructed spectrum.
    n_wavelengths: int = MS_SPECTRAL_WAVELENGTHS.size

    # Allocate one output spectrum for every input reading.
    spectral_radiance_buffer: np.ndarray = np.empty(
        (values_buffer.shape[0], n_wavelengths), dtype=np.float64
    )

    # Allocate one residual norm for every reconstructed input reading.
    f_val_buffer: np.ndarray = np.empty(values_buffer.shape[0], dtype=np.float64)

    # Allocate the signed per-channel residuals for every input reading.
    fit_errors_buffer: np.ndarray = np.empty(
        (values_buffer.shape[0], n_channels), dtype=np.float64
    )

    # The regularization rows target a second derivative of zero, which favors
    # a smoothly changing spectrum without forcing its absolute level to zero.
    regularization_target: np.ndarray = np.zeros(n_wavelengths - 2, dtype=np.float64)

    # Reconstruct each reading independently because its signal level controls
    # the amount of smoothing applied to that reading.
    for reading_idx, calibrated_radiance in enumerate(calibrated_radiance_buffer):
        # Apply stronger smoothing to dim, noisy readings and less smoothing to
        # bright readings. Epsilon prevents division by zero for a dark sample.
        alpha: float = base_alpha * (
            reference_intensity
            / (np.mean(calibrated_radiance) + np.finfo(np.float64).eps)
        )

        # Stack the sensor forward model above the weighted smoothness model so
        # that both requirements can be solved in one least-squares problem.
        system_matrix: np.ndarray = np.vstack(
            (
                MS_SPECTRAL_SENSITIVITY,
                np.sqrt(alpha) * MS_RADIANCE_SECOND_DERIVATIVE,
            )
        )

        # Pair the measured channel radiances with the zero-curvature targets.
        target: np.ndarray = np.concatenate(
            (calibrated_radiance, regularization_target)
        )

        # Solve for a nonnegative spectrum because physical radiance cannot be
        # negative. The larger iteration limit accommodates difficult samples.
        fit = lsq_linear(
            system_matrix,
            target,
            bounds=(0.0, np.inf),
            max_iter=solver_max_iterations,
        )

        # Stop with the reading index if the numerical solver cannot converge.
        if(not fit.success):
            raise RuntimeError(
                f"Spectral radiance reconstruction failed for reading "
                f"{reading_idx}: {fit.message}"
            )

        # Store this reconstructed spectrum in its corresponding buffer row.
        spectral_radiance_buffer[reading_idx] = fit.x

        # Pass the reconstructed spectrum through the sensor model and measure
        # the Euclidean distance from the calibrated observations, matching the
        # fVal calculation in the MATLAB implementation.
        predicted_radiance: np.ndarray = MS_SPECTRAL_SENSITIVITY @ fit.x
        fit_errors_buffer[reading_idx] = (
            calibrated_radiance - predicted_radiance
        )
        f_val_buffer[reading_idx] = np.linalg.norm(
            fit_errors_buffer[reading_idx]
        )

    # Remove the temporary reading axis for a single input while preserving it
    # for a buffer, matching the input/output convention of the image tools.
    spectral_radiance: np.ndarray = (
        spectral_radiance_buffer[0]
        if is_single_reading
        else spectral_radiance_buffer
    )

    # Return a scalar residual for one reading or one residual per buffer row.
    f_val: float | np.ndarray = (
        float(f_val_buffer[0])
        if is_single_reading
        else f_val_buffer
    )

    # Remove the temporary reading axis for a single input while preserving it
    # for a buffer, matching the spectral-radiance output convention.
    fit_errors: np.ndarray = (
        fit_errors_buffer[0]
        if is_single_reading
        else fit_errors_buffer
    )

    # Generate the two diagnostic plots from the MATLAB implementation when
    # visualization was requested for a single reading.
    if(visualize_results is True):
        # Select the only calibrated reading from the internal buffer.
        calibrated_radiance: np.ndarray = calibrated_radiance_buffer[0]

        # Create the first figure for the reconstructed continuous spectrum.
        _, spectrum_axis = plt.subplots()

        # Plot the estimated spectral radiance at every modeled wavelength.
        spectrum_axis.plot(
            MS_SPECTRAL_WAVELENGTHS,
            spectral_radiance,
            color="blue",
            linewidth=2,
            label="Reconstructed Spectrum",
        )

        # Convert each integrated channel measurement to an effective mean
        # radiance for display alongside the continuous reconstruction.
        effective_mean_radiance: np.ndarray = calibrated_radiance / np.sum(
            MS_SPECTRAL_SENSITIVITY, axis=1
        )

        # Locate the wavelength at which each sensor channel is most sensitive.
        peak_indices: np.ndarray = np.argmax(MS_SPECTRAL_SENSITIVITY, axis=1)

        # Plot each effective channel measurement at its peak wavelength.
        spectrum_axis.plot(
            MS_SPECTRAL_WAVELENGTHS[peak_indices],
            effective_mean_radiance,
            "ro",
            markersize=8,
            markerfacecolor="red",
            label="Effective Mean Measurement",
        )

        # Draw each normalized channel sensitivity behind the data to show the
        # wavelength region that contributed to each measurement.
        for sensitivity in MS_SPECTRAL_SENSITIVITY:
            spectrum_axis.plot(
                MS_SPECTRAL_WAVELENGTHS,
                sensitivity * np.max(effective_mean_radiance),
                linestyle="--",
                color=(0.7, 0.7, 0.7, 0.5),
            )

        # Match the limits, labels, title, grid, and legend of the MATLAB plot.
        spectrum_axis.set_xlim(400, 1000)
        spectrum_axis.set_xlabel("Wavelength (nm)")
        spectrum_axis.set_ylabel("Spectral Radiance")
        spectrum_axis.set_title("Environmental Spectrum Reconstruction")
        spectrum_axis.grid(True)
        spectrum_axis.legend(loc="best")

        # Create the second figure to check how closely the reconstruction
        # reproduces the calibrated channel measurements.
        _, verification_axis = plt.subplots()

        # Pass the estimated spectrum back through the sensor forward model.
        predicted_radiance: np.ndarray = MS_SPECTRAL_SENSITIVITY @ spectral_radiance

        # Use one-based channel numbers to match the MATLAB figure.
        channel_indices: np.ndarray = np.arange(1, n_channels + 1)

        # Place measured and predicted bars next to one another at each channel.
        bar_width: float = 0.4
        verification_axis.bar(
            channel_indices - bar_width / 2,
            calibrated_radiance,
            width=bar_width,
            label="Measured (y)",
        )
        verification_axis.bar(
            channel_indices + bar_width / 2,
            predicted_radiance,
            width=bar_width,
            label="Predicted (A*x_est)",
        )

        # Label and format the forward-model verification plot.
        verification_axis.set_xlabel("Sensor Channel (1-8 Narrow, 9 Clear, 10 NIR)")
        verification_axis.set_ylabel("Integrated Radiance (Dot Product)")
        verification_axis.set_title("Verification: Measured vs. Predicted Integrated Radiance")
        verification_axis.grid(True)
        verification_axis.legend(loc="upper left")

        # Display both completed diagnostic figures.
        plt.show()

    # Return a copy of the sampling descriptor so callers cannot accidentally
    # modify the module-level calibration constant.
    return spectral_radiance, MS_SPECTRAL_SAMPLING.copy(), f_val, fit_errors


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
