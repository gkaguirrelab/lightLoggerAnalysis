"""Utility functions and constants for the world camera sensor."""

from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager
from copy import deepcopy
from importlib import metadata
from functools import partial, lru_cache
import multiprocessing
from multiprocessing.pool import Pool
from multiprocessing.shared_memory import SharedMemory

import numpy as np
import h5py
from numpy.typing import NDArray
import matplotlib.pyplot as plt
from matplotlib.colors import Colormap
from matplotlib.figure import SubFigure
from matplotlib.image import AxesImage
from matplotlib.lines import Line2D
import cv2
import os 
import sys
import warnings
import pathlib
from typing import Literal
import pandas as pd
import mat73
from natsort import natsorted 
from tqdm.auto import tqdm
import matlab
from typing import Iterable, Iterator
import dill
import pandas as pd
from numba import njit, prange
import scipy.io
import scipy.ndimage
from scipy.interpolate import RegularGridInterpolator, LinearNDInterpolator
from scipy.spatial import Delaunay, QhullError, cKDTree
from scipy.special import ndtr
from scipy.sparse import csr_matrix

# Define constants for the project root and the derived calibration dir that we will consult later
_PROJECT_ROOT: pathlib.Path = pathlib.Path(__file__).resolve().parents[3]
_DERIVED_CALIBRATION_DIR: pathlib.Path = _PROJECT_ROOT / "derived"

 
def _load_pyagc() -> object | None:
    """Locate and import the optional ``PyAGC`` dependency.

    The world-camera utilities can run without ``PyAGC``, but when it is
    present we use it to populate AGC state tables and allowed setting
    ranges. This helper searches a small set of project-relative library
    locations, appends each candidate directory to ``sys.path`` if needed,
    and returns the first import that succeeds.

    Args:
        None.

    Returns:
        The imported ``PyAGC`` module, or ``None`` when the library is not
        available in any of the expected locations.
    """
    candidate_dirs = (
        pathlib.Path(__file__).resolve().parents[1] / "libraries_python" / "AGC_lib",
        pathlib.Path(__file__).resolve().parents[4] / "lightLogger" / "libraries_python" / "AGC_lib",
    )
    for candidate_dir in candidate_dirs:
        candidate_dir_str = str(candidate_dir)
        if candidate_dir.exists() and candidate_dir_str not in sys.path:
            sys.path.append(candidate_dir_str)
        try:
            import PyAGC  # type: ignore
            return PyAGC
        except ImportError:
            continue
    return None


PyAGC = _load_pyagc()


def _load_agc_lib() -> object | None:
    """Load the optional compiled AGC library through PyAGC.

    Args:
        None.

    Returns:
        The loaded library, or None if PyAGC is absent or loading fails.
    """
    if PyAGC is None:
        return None

    try:
        return PyAGC.import_AGC_lib()
    except Exception:
        return None


AGC_LIB = _load_agc_lib()

# Function to load in the fielding functions per dimension. Measured and saved in MATLAB.
def _import_fielding_functions() -> dict[tuple[int, int], np.ndarray]:
    """Load the measured spatial correction map from the derived calibration file.

    Args:
        None.

    Returns:
        A dictionary mapping (rows, cols) to the float64 fielding map.
    """
    fielding_functions: dict[tuple[int, int], np.ndarray] = {}
    fielding_function = scipy.io.loadmat(
        _DERIVED_CALIBRATION_DIR / "flatFieldingFunction.mat"
    )["correctionMap"].astype(np.float64, copy=False)

    fielding_functions[fielding_function.shape] = fielding_function

    return fielding_functions


def generate_RGB_mask(
    original_frame: np.ndarray,
    marker: Literal["str", "num"] = "str",
    visualize_results: bool = False,
    bayer_pattern: str = "BGGR",
) -> tuple[np.ndarray, object] | np.ndarray:
    """Build a Bayer-pattern lookup mask for the frame geometry.

    Args:
        original_frame: Example frame whose first two dimensions define the
            mask shape.
        marker: Output encoding for each pixel site. ``"str"`` stores the
            literal channel labels ``"R"``, ``"G"``, and ``"B"``; ``"num"``
            stores the RGB channel indices ``0``, ``1``, and ``2``.
        visualize_results: When ``True``, render a colorized depiction of
            the Bayer layout and return it alongside the mask.

        bayer_pattern: Channel order of the repeating two-by-two tile, read row by row.

    Returns:
        A 2-D mask array, or ``(mask, figure)`` when visualization is
        requested.
    """
    # Assign each site in the repeating sensor tile its channel label or RGB index.
    pattern: str = bayer_pattern.upper()
    if pattern not in ("BGGR", "RGGB", "GRBG", "GBRG"):
        raise ValueError(f"Unknown Bayer pattern: {bayer_pattern}")

    mask: np.ndarray = np.empty(original_frame.shape[:2], dtype="<U1" if marker == "str" else np.float64)
    for index, channel in enumerate(pattern):
        row, col = divmod(index, 2)
        mask[row::2, col::2] = channel if marker == "str" else "RGB".index(channel)

    if(visualize_results is True):
        # Give each Bayer site its display color using the same mask.
        colored_image: np.ndarray = np.zeros((*mask.shape, 3), dtype=np.uint8)
        for channel_index, channel_marker in enumerate("RGB" if marker == "str" else range(3)):
            colored_image[..., channel_index][mask == channel_marker] = 255

        # Show the Bayer layout on a single axis.
        fig, ax = plt.subplots(1, 1)

        ax.imshow(colored_image)
        ax.set_title(f"{original_frame.shape} Bayer RGB Pattern")
        ax.axis("off")

        # Show the plot
        plt.show()

        return mask, fig

    return mask


# World temporal offset relative to other sensors. The world is the target, 
# so this is 0 (ms)
WORLD_TIME_OFFSET: float = 0

WORLD_CAMERA_DEFAULT_MODES: list[dict] = [
    {'format': "SRGGB10_CSI2P", 'unpacked': 'SRGGB10', 'bit_depth': 10, 'size': (640, 480), 'fps': 195.77, 'crop_limits': (360, 272, 2560, 1920), 'exposure_limits': (39, 6210271, None)},
    {'format': "SRGGB10_CSI2P", 'unpacked': 'SRGGB10', 'bit_depth': 10, 'size': (1600, 1200), 'fps': 42.94, 'crop_limits': (0, 0, 3200, 2400), 'exposure_limits': (75, 11766829, None)},
    {'format': "SRGGB10_CSI2P", 'unpacked': 'SRGGB10', 'bit_depth': 10, 'size': (1640, 1232), 'fps': 41.85, 'crop_limits': (0, 0, 3280, 2464), 'exposure_limits': (75, 11766829, None)},
    {'format': "SRGGB10_CSI2P", 'unpacked': 'SRGGB10', 'bit_depth': 10, 'size': (1920, 1080), 'fps': 47.57, 'crop_limits': (680, 692, 1920, 1080), 'exposure_limits': (75, 11766829, None)},
    {'format': "SRGGB10_CSI2P", 'unpacked': 'SRGGB10', 'bit_depth': 10, 'size': (3280, 2464), 'fps': 21.19, 'crop_limits': (0, 0, 3280, 2464), 'exposure_limits': (75, 11766829, None)},
    {'format': "SRGGB8", 'unpacked': 'SRGGB8', 'bit_depth': 8, 'size': (640, 480), 'fps': 195.77, 'crop_limits': (360, 272, 2560, 1920), 'exposure_limits': (39, 6210271, None)},
    {'format': "SRGGB8", 'unpacked': 'SRGGB8', 'bit_depth': 8, 'size': (1600, 1200), 'fps': 85.88, 'crop_limits': (0, 0, 3200, 2400), 'exposure_limits': (37, 5883414, None)},
    {'format': "SRGGB8", 'unpacked': 'SRGGB8', 'bit_depth': 8, 'size': (1640, 1232), 'fps': 83.7, 'crop_limits': (0, 0, 3280, 2464), 'exposure_limits': (37, 5883414, None)},
    {'format': "SRGGB8", 'unpacked': 'SRGGB8', 'bit_depth': 8, 'size': (1920, 1080), 'fps': 47.57, 'crop_limits': (680, 692, 1920, 1080), 'exposure_limits': (75, 11766829, None)},
    {'format': "SRGGB8", 'unpacked': 'SRGGB8', 'bit_depth': 8, 'size': (3296, 2464), 'fps': 21.19, 'crop_limits': (0, 0, 3280, 2464), 'exposure_limits': (75, 11766829, None)},
]

WORLD_CAMERA_CUSTOM_MODES: list[dict] = [
    {'format': "SRGGB8", 'unpacked': 'SRGGB8', 'bit_depth': 8, 'size': (640, 480), 'fps': 120, 'crop_limits': (360, 272, 2560, 1920), 'exposure_limits': (39, 6210271, None)},
    {'format': "SRGGB8", 'unpacked': 'SRGGB8', 'bit_depth': 8, 'size': (640, 480), 'fps': 180, 'crop_limits': (360, 272, 2560, 1920), 'exposure_limits': (39, 6210271, None)},
    {'format': "SRGGB8", 'unpacked': 'SRGGB8', 'bit_depth': 8, 'size': (3296, 2464), 'fps': 20, 'crop_limits': (0, 0, 3280, 2464), 'exposure_limits': (75, 11766829, None)},
]

WORLD_AGC_DEFAULT_TARGET: int = 127

# These contrast tables currently contain settings measured for an AGC
# target of 127. Additional targets can be added as sibling keys.
WORLD_NDF_LEVEL_SETTINGS_CONTRAST_0x9: dict[int | float, dict[float, tuple[float, float, float]]] = {
    WORLD_AGC_DEFAULT_TARGET: {float(NDF_level):  # Define the fixed settings for this camera per NDF filter
                               (1.0, 1.0, 468.0) if NDF_level == 0
                               else (1.0, 1.0, 4599.0) if NDF_level == 1
                               else (7.757575988769531, 1.0, 8290.0) if NDF_level == 2
                               else (10.666, 3.5039764011458963, 8290.0) if NDF_level == 3
                               else (10.666, 7.2417770421497565, 8290.0) if NDF_level == 4
                               else (10.666, 10.0, 8333)
                               for NDF_level in range(7)}
}

WORLD_NDF_LEVEL_SETTINGS_CONTRAST_0x75: dict[int | float, dict[float, tuple[float, float, float]]] = {
    WORLD_AGC_DEFAULT_TARGET: {float(NDF_level):  # Define the fixed settings for this camera per NDF filter
                               (1.0, 1.0, 508.0) if NDF_level == 0
                               else (1.000e+00, 1.000e+00, 5.537e+03) if NDF_level == 1
                               else (8.82758617e+00, 1.00000000e+00, 8333) if NDF_level == 2
                               else (10.666, 3.89023162e+00, 8333) if NDF_level == 3
                               else (10.666, 7.62447626e+00, 8333) if NDF_level == 4
                               else (10.666, 10.0, 8333)
                               for NDF_level in range(7)}
}

WORLD_NDF_LEVEL_SETTINGS_CONTRAST_0x5: dict[int | float, dict[float, tuple[float, float, float]]] = {
    WORLD_AGC_DEFAULT_TARGET: {
        0.0: (1.000e+00, 1.000e+00, 7045),
        0.1: (1.000e+00, 1.000e+00, 7045),
        0.2: (1.000e+00, 1.000e+00, 7045),
        0.3: (1.000e+00, 1.000e+00, 7045),
        0.4: (1.000e+00, 1.000e+00, 7045),
        0.5: (1.000e+00, 1.000e+00, 7045),
        0.6: (1.000e+00, 1.000e+00, 7045),
        0.7: (1.000e+00, 1.000e+00, 7045),
        0.8: (1.000e+00, 1.000e+00, 7045),
        0.9: (1.000e+00, 1.000e+00, 7045),
        1.0: (1.000e+00, 1.000e+00, 7045),
        1.1: (1.000e+00, 1.000e+00, 7045),
        1.2: (1.000e+00, 1.000e+00, 7045),
        1.3: (1.000e+00, 1.000e+00, 7045),
        1.4: (1.000e+00, 1.000e+00, 7045),
        1.5: (1.000e+00, 1.000e+00, 7045),
        1.6: (1.000e+00, 1.000e+00, 7045),
        1.7: (1.000e+00, 1.000e+00, 7045),
        1.8: (1.000e+00, 1.000e+00, 7045),
    },
}

WORLD_NDF_LEVEL_SETTINGS_CONTRAST_0x25: dict[int | float, dict[float, tuple[float, float, float]]] = {
    WORLD_AGC_DEFAULT_TARGET: {float(NDF_level):  # Define the fixed settings for this camera per NDF filter
                               (1.000e+00, 1.000e+00, 1.466e+03) if NDF_level == 0  # TODO: Fill this in
                               else (1.80281687, 1.0, 8333) if NDF_level == 1
                               else (10.666, 1.58156674e+00, 8333) if NDF_level == 2
                               else (10.666, 5.96331605e+00, 8333) if NDF_level == 3
                               else (10.666, 7.97561560e+00, 8333) if NDF_level == 4
                               else (10.666, 10.0, 8333)
                               for NDF_level in range(7)}
}

WORLD_NDF_LEVEL_SETTINGS_CONTRAST_0x1: dict[int | float, dict[float, tuple[float, float, float]]] = {
    WORLD_AGC_DEFAULT_TARGET: {float(NDF_level):  # Define the fixed settings for this camera per NDF filter
                               (1.0, 1.0, 3711.0) if NDF_level == 0
                               else (4.338983058929443, 1.0, 8290.0) if NDF_level == 1
                               else (10.666, 2.9977685360728445, 8290.0) if NDF_level == 2
                               else (10.666, 7.119079983538314, 8290.0) if NDF_level == 3
                               else (10.666, 8.039178161297238, 8290.0) if NDF_level == 4
                               else (10.666, 10.0, 8333)
                               for NDF_level in range(7)}
}
# Fractional NDFs we later measured
WORLD_NDF_LEVEL_SETTINGS_CONTRAST_0x1[WORLD_AGC_DEFAULT_TARGET] |= {
    0.2: (1.0, 1.0, 3771.0),
    0.3: (1.0, 1.0, 5860.0),
    0.4: (1.0, 1.0, 5926.0),
    0.5: (1.0, 1.0, 7752.0),
    0.6: (1.14798212, 1.0, 8333),
    0.7: (3.32467532, 1.0, 8333),
    0.8: (3.08433723, 1.0, 8333),
    0.9: (5, 1.0, 8333), # TODO: Manually changed this to 5 because it was not monotonic? What happened? 
    1.1: (7.31428576, 1.0, 8333),
    1.2: (10.23999998, 1.09120502, 8333),
    1.3: (10.23999998, 1.60061024, 8333),
    1.4: (10.23999998, 1.97600036, 8333),
    1.5: (10.23999998, 2.23682353, 8333),
    1.6: (10.23999998, 3.06064632, 8333),
    1.7: (10.23999998, 4.71412073, 8333),
    1.8: (10.23999998, 3.95815762, 8333),
}

WORLD_NDF_LEVEL_SETTINGS_CONTRAST_1x0: dict[int | float, dict[float, tuple[float, float, float]]] = {
    254: {
        0.0: (1.000e+00, 1.000e+00, 3.461e+03), 
        0.1: (1.000e+00, 1.000e+00, 5.148e+03), 
        0.2: (1.92481208e+00, 1.00000000e+00, 8333),
        0.3: (2.84444451e+00, 1.00000000e+00, 8333), 
        0.4: (3.1219511e+00, 1.0000000e+00, 8333),
        0.5: (3.93846154e+00, 1.00000000e+00, 8333), 
        0.6: (4.83018875e+00, 1.00000000e+00, 8333), 
        0.7: (7.75757599e+00, 1.00000000e+00, 8333),
        0.8: (9.14285755e+00, 1.00000000e+00, 8333),
        0.9: (9.14285755e+00, 1.00000000e+00, 8333),
        1.0: (10.333, 1.3084874, 8333),
        1.1: (10.333, 1.53624698, 8333),
        1.2: (10.333, 1.4731802, 8333),
        1.3: (10.333, 1.56616807, 8333),
        1.4: (10.333, 1.61156318, 8333),
        1.5: (10.333, 1.83363244, 8333),
        1.6: (10.333, 2.30311563, 8333),
        1.7: (10.333, 3.17007629, 8333),
        1.8: (10.333, 3.8178041, 8333),
    },
}

# NDF settings by AGC contrast target
WORLD_CONTRAST_LEVEL_NDF_SETTINGS: dict[float, dict[int | float, dict[float, tuple[float, float, float]]]] = {
    0.1: WORLD_NDF_LEVEL_SETTINGS_CONTRAST_0x1,
    0.25: WORLD_NDF_LEVEL_SETTINGS_CONTRAST_0x25,
    0.5: WORLD_NDF_LEVEL_SETTINGS_CONTRAST_0x5,
    0.75: WORLD_NDF_LEVEL_SETTINGS_CONTRAST_0x75,
    0.9: WORLD_NDF_LEVEL_SETTINGS_CONTRAST_0x9,
    1.0: WORLD_NDF_LEVEL_SETTINGS_CONTRAST_1x0,
}

# Maintain the historical default settings table used elsewhere in the MATLAB
# calibration pipeline. The 0.5 contrast table is the legacy baseline.
WORLD_NDF_LEVEL_SETTINGS: dict[float, tuple[float, float, float]] = WORLD_NDF_LEVEL_SETTINGS_CONTRAST_0x5[WORLD_AGC_DEFAULT_TARGET]
WORLD_CAM_FPS: int = 120

# Default gaze-centered output coordinates, shared by reconstruction and display metadata.
# A tuple keeps the shared default immutable; each call creates its own numeric array.
WORLD_OPPONENT_ANGLES: tuple[float, ...] = tuple(np.linspace(-90.0, 90.0, 361))
WORLD_FRAME_SHAPE: np.ndarray = np.array([480, 640], dtype=np.uint16)
WORLD_FRAME_DTYPE: object = np.uint8
WORLD_METADATA_DTYPE: object = np.float64
WORLD_USE_AGC: int = 1
WORLD_AGC_MODES_INT_STR: dict[int, str] = {0: "off", 1: "custom", 2: "built-in"}
WORLD_AGC_MODES_STR_INT: dict[str, int] = {val: key for key, val in WORLD_AGC_MODES_INT_STR.items()}
WORLD_SAVE_AGC_METADATA: bool = True
WORLD_AGC_CHANGE_INTERVAL: float = 0.250
WORLD_AGC_SPEED_SETTING: float = 0.95
WORLD_AGC_SETTINGS_RANGES: dict[str, np.ndarray] = PyAGC.retrieve_settings_ranges('W', AGC_LIB) if AGC_LIB is not None else {}
WORLD_AGC_DISCRETE_STATES: dict[str, dict[str, int | float]] = PyAGC.retrieve_discrete_states('W', AGC_LIB) if AGC_LIB is not None else {}


# The labels of the cols of the world AGC metdata 
# The world metadata files contain these columns with a 
# timestamp column before it
WORLD_AGC_METADATA_COLS: tuple = ("cameraAgain", "AGCDgain", "cameraExposure", "AGCAgain", "AGCExposure")

WORLD_RGB_MASK: np.ndarray = np.zeros(WORLD_FRAME_SHAPE, dtype=np.uint8)
WORLD_R_PIXELS: np.ndarray = np.array([(r, c)
                                       for r in range(WORLD_FRAME_SHAPE[0])
                                       for c in range(WORLD_FRAME_SHAPE[1])
                                       if(r % 2 != 0 and c % 2 != 0)],
                                      dtype=np.uint64)
WORLD_G_PIXELS: np.ndarray = np.array([(r, c)
                                       for r in range(WORLD_FRAME_SHAPE[0])
                                       for c in range(WORLD_FRAME_SHAPE[1])
                                       if((r % 2 == 0 and c % 2 != 0) or (r % 2 != 0 and c % 2 == 0))],
                                      dtype=np.uint64)
WORLD_B_PIXELS: np.ndarray = np.array([(r, c)
                                       for r in range(WORLD_FRAME_SHAPE[0])
                                       for c in range(WORLD_FRAME_SHAPE[1])
                                       if(r % 2 == 0 and c % 2 == 0)],
                                      dtype=np.uint64)
for idx, pixel_indices in enumerate((WORLD_R_PIXELS, WORLD_G_PIXELS, WORLD_B_PIXELS)):
    WORLD_RGB_MASK[pixel_indices[:, 0], pixel_indices[:, 1]] = idx


# Processing calibration: see code/defineWorldCameraCalibration/README.md#python-calibration-constants.

# Sensor offset and response curve (stages 1–2).
# Full-well response exponent; see README.md#python-calibration-constants in code/defineWorldCameraCalibration.
WORLD_FULL_WELL_CLIPPING_EXPONENT: float = float(
    scipy.io.loadmat(_DERIVED_CALIBRATION_DIR / "nonLinearClippingExponent.mat")["clippingExponent"].item()
)

# Dark offset in 8-bit counts; see README.md#python-calibration-constants in code/defineWorldCameraCalibration.
WORLD_DARK_SIGNAL: float = float(
    scipy.io.loadmat(_DERIVED_CALIBRATION_DIR / "darkSignal.mat")["darkSignal"].item()
)

# Maximum trusted inverse-response slope; see README.md#python-calibration-constants in code/defineWorldCameraCalibration.
WORLD_MAX_ALLOWED_LINEARIZATION_DERIVATIVE: float = 4.0

# Spatial and Bayer-channel corrections (stages 4–5).
# Fielding maps indexed by frame shape; see README.md#python-calibration-constants in code/defineWorldCameraCalibration.
WORLD_FIELDING_FUNCTIONS: dict[tuple[int, int], np.ndarray] = _import_fielding_functions()

# Shared RGB calibration data loaded once; see README.md#python-calibration-constants in code/defineWorldCameraCalibration.
WORLD_RADIOMETRIC_CALIBRATION: dict[str, object] = scipy.io.loadmat(
    _DERIVED_CALIBRATION_DIR / "radiometricCorrectionRGB.mat"
)

# Channel weights in R, G, B order; see README.md#python-calibration-constants in code/defineWorldCameraCalibration.
WORLD_RGB_SCALARS: np.ndarray = WORLD_RADIOMETRIC_CALIBRATION["radiometricCorrectionRGB"].astype(
    np.float64, copy=False
).reshape(-1)

# MATLAB's full Bayer correction map; see README.md#python-calibration-constants in code/defineWorldCameraCalibration.
WORLD_RADIOMETRIC_CORRECTION_MAP: np.ndarray = WORLD_RADIOMETRIC_CALIBRATION["radiometricCorrectionMap"].astype(
    np.float64, copy=False
)


def generate_bayer_correction_matrix(image_shape: tuple[int, int], bayer_pattern: str = "BGGR") -> np.ndarray:
    """Assign the calibrated RGB weight to each site in the existing Bayer mask.

    Args:
        image_shape: Frame dimensions as ``(rows, cols)``.

        bayer_pattern: Channel order of the repeating sensor tile. Defaults to BGGR.

    Returns:
        A read-only float64 correction map with the requested shape. Its Bayer
        layout comes from ``generate_RGB_mask``, keeping one definition of
        which sensor sites measure red, green, and blue.
    """
    # We first create an empty image that is the shape we desire 
    frame_shape_template: np.ndarray = np.empty(image_shape, dtype=np.uint8)
    
    # Mark where the RGB pixels are in str format 
    rgb_mask: np.ndarray = generate_RGB_mask(frame_shape_template, marker="str", bayer_pattern=bayer_pattern)

    # Allocate a correction matrix that will store the associated weight 
    # for each of the pixels 
    correction: np.ndarray = np.empty(image_shape, dtype=np.float64)

    # Fill in the weights into the correction image
    for color, weight in zip("RGB", WORLD_RGB_SCALARS):
        correction[rgb_mask == color] = weight

    # Set this array to READ only so it cannot be further modified
    correction.setflags(write=False)
    return correction

# Cached BGGR weights for supported frames; see README.md#python-calibration-constants in code/defineWorldCameraCalibration.
WORLD_BAYER_CORRECTION_MATRICES: dict[tuple[int, int], np.ndarray] = {
    (480, 640): generate_bayer_correction_matrix((480, 640)),
}

# Absolute radiance calibration (stage 6).
# Loaded camera-score fit and metadata; see README.md#python-calibration-constants in code/defineWorldCameraCalibration.
WORLD_INTEGRATED_RADIANCE_CALIBRATION: dict[str, object] = scipy.io.loadmat(
    _DERIVED_CALIBRATION_DIR / "cameraScoreToIntegratedRadiance.mat"
)

# Log-space radiance slope and intercept; see README.md#python-calibration-constants in code/defineWorldCameraCalibration.
WORLD_AGC_TO_RADIANCE_P: np.ndarray = np.asarray(
    WORLD_INTEGRATED_RADIANCE_CALIBRATION["agcToRadianceP"], dtype=np.float64
).reshape(-1)
if(WORLD_AGC_TO_RADIANCE_P.shape != (2,)
   or not np.all(np.isfinite(WORLD_AGC_TO_RADIANCE_P))):
    raise ValueError("agcToRadianceP must contain a finite slope and intercept")

# Product of harmonic spatial means; see README.md#python-calibration-constants in code/defineWorldCameraCalibration.
WORLD_MEAN_SPATIAL_CORRECTIONS: dict[tuple[int, int], float] = {
    shape: float(1 / np.nanmean(1 / fielding)
                 / np.nanmean(1 / WORLD_RADIOMETRIC_CORRECTION_MAP))
    for shape, fielding in WORLD_FIELDING_FUNCTIONS.items()
}

# Imputation splits each buffer frame by frame across workers, so the count
# changes only the speed, never the values. Six was the measured baseline for
# 120-frame buffers (tmp/benchmark_imputation_workers.json), but with 3,600-frame
# chunks more workers keep helping: on an M4 Max, 6 workers took 319 ms per frame
# and 12 took 219. Use all but two logical CPUs, at most 18 (the Mac Studio's
# M3 Ultra has 20 performance cores).
WORLD_IMPUTATION_WORKERS: int = min(18, max(1, (os.cpu_count() or 1) - 2))

# Best measured demosaicing count for sequential 3,600-frame buffers.
# See tmp/benchmark_demosaic_large_buffers.json for startup and warmed timings.
WORLD_DEMOSAIC_WORKERS: int = 16


def get_world_contrast_level_ndf_settings(
    contrast_level: float,
    agc_target: int | float = WORLD_AGC_DEFAULT_TARGET,
) -> dict[float, tuple[float, float, float]]:
    """Retrieve NDF settings for a given contrast level and AGC target.

    Args:
        contrast_level: The contrast level to look up.
        agc_target: The AGC target value to look up within the contrast
            table.

    Returns:
        A dictionary mapping NDF values to tuples of calibration parameters
        for the requested contrast level and AGC target.

    Raises:
        ValueError: If ``contrast_level`` is not among the supported keys in
            ``WORLD_CONTRAST_LEVEL_NDF_SETTINGS``, or if ``agc_target`` is
            not available for that contrast level.
    """
    contrast_level = float(contrast_level)
    if contrast_level not in WORLD_CONTRAST_LEVEL_NDF_SETTINGS:
        raise ValueError(
            f"Unsupported world-camera contrast target {contrast_level}. "
            f"Expected one of {tuple(WORLD_CONTRAST_LEVEL_NDF_SETTINGS.keys())}."
        )

    agc_target_settings = WORLD_CONTRAST_LEVEL_NDF_SETTINGS[contrast_level]
    if agc_target not in agc_target_settings:
        raise ValueError(
            f"Unsupported world-camera AGC target {agc_target} for contrast {contrast_level}. "
            f"Expected one of {tuple(agc_target_settings.keys())}."
        )

    return agc_target_settings[agc_target]


def restore_settings_dict_types(sensor_mode: dict) -> None:
    """Restore the types of a sensor-mode dict after deserialization.

    Converts fields of ``sensor_mode`` back to their proper Python types
    in place (e.g. strings, ints, tuples, floats).

    Args:
        sensor_mode: A dictionary describing a camera sensor mode whose
            values may have been coerced to generic types during
            deserialization.

    Returns:
        None. The supplied sensor-mode dictionary is updated in place.
    """
    sensor_mode['format'] = str(sensor_mode['format'])
    sensor_mode['unpacked'] = str(sensor_mode['unpacked'])
    sensor_mode['bit_depth'] = int(sensor_mode['bit_depth'])
    for field in ('size', 'crop_limits'):
        sensor_mode[field] = tuple(int(val) for val in sensor_mode[field])
    sensor_mode['fps'] = float(sensor_mode['fps'])
    sensor_mode['exposure_limits'] = tuple([int(val) for val in sensor_mode['exposure_limits'][:2]] + [None])

@njit(parallel=True)
def _generate_debayered_provenance_map_numba(rows: int, cols: int) -> np.ndarray:
    """Compute raw Bayer-frame contributor coordinates for each debayered pixel.

    This is a Numba-compiled helper used by
    ``generate_debayered_provenance_map``. It fills a dense array with the
    ``(row, col)`` coordinates from the raw Bayer frame that contribute to
    each output pixel after bilinear demosaicing.

    Args:
        rows: Number of rows in the image.
        cols: Number of columns in the image.

    Returns:
        A ``np.ndarray`` of shape ``(rows, cols, 9, 2)`` with dtype
        ``uint16``, where the last two dimensions list up to 9
        ``(row, col)`` contributor coordinates per output pixel.
    """
    # Initialize the provenance map. We store a fixed-size list of 9 (row, col)
    # locations per debayered output pixel so downstream code can index the result
    # with a regular dense NumPy array.
    provenance_map: np.ndarray = np.empty((rows, cols, 9, 2), dtype=np.uint16)

    def clamp_row(row_num: int) -> int:
        """Clamp a candidate row index into valid image bounds.

        Args:
            row_num: Requested row index from a local interpolation
                neighborhood.

        Returns:
            The nearest valid row in the closed interval
            ``[0, rows - 1]``.
        """
        return min(max(row_num, 0), rows - 1)

    def clamp_col(col_num: int) -> int:
        """Clamp a candidate column index into valid image bounds.

        Args:
            col_num: Requested column index from a local interpolation
                neighborhood.

        Returns:
            The nearest valid column in the closed interval
            ``[0, cols - 1]``.
        """
        return min(max(col_num, 0), cols - 1)

    for r in prange(rows):
        for c in range(cols):
            # OpenCV's bilinear Bayer path computes interior pixels and then fills the
            # image borders by copying adjacent output pixels. To match that behavior,
            # map border output pixels back onto the interior output pixel whose
            # already-debayered value OpenCV would copy from.
            source_r: int = r
            source_c: int = c

            if(rows > 1):
                if(source_r == 0):
                    source_r = 1
                elif(source_r == rows - 1):
                    source_r = rows - 2

            if(cols > 1):
                if(source_c == 0):
                    source_c = 1
                elif(source_c == cols - 1):
                    source_c = cols - 2

            # Determine the Bayer site type according to the measured layout used
            # throughout this module:
            #   blue  at (even row, even col)
            #   green at mixed parity coordinates
            #   red   at (odd row, odd col)
            row_even: bool = (source_r % 2 == 0)
            col_even: bool = (source_c % 2 == 0)
            is_green_site: bool = row_even != col_even

            # Mirror OpenCV's bilinear demosaic support, which differs by Bayer
            # site:
            #   - Red/blue sites draw on the full local 3x3: the measured center,
            #     the four cross neighbors (green estimates), and the four diagonal
            #     neighbors (opposite-corner color estimate).
            #   - Green sites use only the cross-shaped support: the measured green
            #     center plus the two vertical and two horizontal neighbors, which
            #     carry the red and blue estimates. A green site has no diagonal
            #     contributors.
            if(is_green_site):
                # Green site: 5-tap cross support (center + up/down/left/right).
                provenance_map[r, c, 0, 0] = clamp_row(source_r)
                provenance_map[r, c, 0, 1] = clamp_col(source_c)

                provenance_map[r, c, 1, 0] = clamp_row(source_r - 1)
                provenance_map[r, c, 1, 1] = clamp_col(source_c)

                provenance_map[r, c, 2, 0] = clamp_row(source_r + 1)
                provenance_map[r, c, 2, 1] = clamp_col(source_c)

                provenance_map[r, c, 3, 0] = clamp_row(source_r)
                provenance_map[r, c, 3, 1] = clamp_col(source_c - 1)

                provenance_map[r, c, 4, 0] = clamp_row(source_r)
                provenance_map[r, c, 4, 1] = clamp_col(source_c + 1)

                # The provenance map stores a fixed 9 contributors per pixel, but a
                # green site has only 5. Pad the unused slots with the center
                # coordinate (already contributor 0) so any scan over all 9 slots
                # sees no taps beyond the true cross support.
                provenance_map[r, c, 5, 0] = clamp_row(source_r)
                provenance_map[r, c, 5, 1] = clamp_col(source_c)

                provenance_map[r, c, 6, 0] = clamp_row(source_r)
                provenance_map[r, c, 6, 1] = clamp_col(source_c)

                provenance_map[r, c, 7, 0] = clamp_row(source_r)
                provenance_map[r, c, 7, 1] = clamp_col(source_c)

                provenance_map[r, c, 8, 0] = clamp_row(source_r)
                provenance_map[r, c, 8, 1] = clamp_col(source_c)

            else:
                # Red/blue site: full 3x3 support (center + 4 cross + 4 diagonal).
                provenance_map[r, c, 0, 0] = clamp_row(source_r)
                provenance_map[r, c, 0, 1] = clamp_col(source_c)

                provenance_map[r, c, 1, 0] = clamp_row(source_r - 1)
                provenance_map[r, c, 1, 1] = clamp_col(source_c)

                provenance_map[r, c, 2, 0] = clamp_row(source_r + 1)
                provenance_map[r, c, 2, 1] = clamp_col(source_c)

                provenance_map[r, c, 3, 0] = clamp_row(source_r)
                provenance_map[r, c, 3, 1] = clamp_col(source_c - 1)

                provenance_map[r, c, 4, 0] = clamp_row(source_r)
                provenance_map[r, c, 4, 1] = clamp_col(source_c + 1)

                provenance_map[r, c, 5, 0] = clamp_row(source_r - 1)
                provenance_map[r, c, 5, 1] = clamp_col(source_c - 1)

                provenance_map[r, c, 6, 0] = clamp_row(source_r - 1)
                provenance_map[r, c, 6, 1] = clamp_col(source_c + 1)

                provenance_map[r, c, 7, 0] = clamp_row(source_r + 1)
                provenance_map[r, c, 7, 1] = clamp_col(source_c - 1)

                provenance_map[r, c, 8, 0] = clamp_row(source_r + 1)
                provenance_map[r, c, 8, 1] = clamp_col(source_c + 1)

    return provenance_map


def generate_debayered_provenance_map(debayered_image: np.ndarray,
                                      pattern: Literal["RGGB"] = "RGGB"
                                    ) -> np.ndarray:
    """Generate a provenance map for a debayered frame.

    Returns an array of shape ``(rows, cols, 9, 2)`` whose last two
    dimensions store the raw Bayer-frame ``(row, col)`` coordinates that
    contributed to each debayered output pixel.

    This implementation is designed to match the contributor layout implied
    by ``cv2.cvtColor(..., cv2.COLOR_BayerRG2RGB)`` more closely than a
    simple clamped 3x3 neighborhood model:

        - Border output pixels are mapped to the adjacent interior output
          pixel whose debayered value OpenCV copies onto the border.
        - Red and blue sites use the full 3x3 neighborhood (center + 4 cross
          + 4 diagonal). Green sites use only OpenCV's cross-shaped support
          (center + the 2 vertical and 2 horizontal neighbors) and have no
          diagonal contributors; the unused slots of the fixed-size 9-entry
          contributor list are padded with the center coordinate.

    For ``pattern="RGGB"``, this function intentionally follows the measured
    layout used elsewhere in this module:

        - blue  at ``(even row, even col)``
        - green at mixed parity coordinates
        - red   at ``(odd row, odd col)``

    Args:
        debayered_image: A debayered image array whose first two dimensions
            ``(rows, cols)`` define the output size.
        pattern: The Bayer pattern to use. Currently only ``"RGGB"`` is
            supported.

    Returns:
        A ``np.ndarray`` of shape ``(rows, cols, 9, 2)`` with dtype
        ``uint16`` mapping each output pixel to its raw-frame contributors.

    Raises:
        ValueError: If ``pattern`` is not ``"RGGB"``.
    """
    if(pattern != "RGGB"):
        raise ValueError(f"Unsupported Bayer pattern for provenance mapping: {pattern}")

    # Get the image size 
    rows, cols = debayered_image.shape[:2]

    # Generate the contributor map with a compiled helper. We cast to uint16 at the
    # boundary to preserve the previous compact storage format for typical world
    # camera frame sizes.
    provenance_map: np.ndarray = _generate_debayered_provenance_map_numba(rows, cols)

    return provenance_map.astype(np.uint16, copy=False)


def debayer(image_or_video: np.ndarray,
            visualize_results: bool=False
        ) -> np.ndarray | tuple[np.ndarray, object]:
    """Debayer raw world-camera Bayer data into RGB.

    Args:
        image_or_video: A single raw Bayer frame with shape ``(rows, cols)``
            or a raw Bayer frame buffer with shape ``(frames, rows, cols)``.
            The input must already be in a dtype accepted by OpenCV's Bayer
            conversion path.
        visualize_results: When ``True``, display a before/after figure and
            return it with the debayered result. Visualization supports only
            a single ``(rows, cols)`` frame and asserts otherwise.

    Returns:
        The RGB image or frame buffer. When ``visualize_results`` is
        ``True``, returns ``(debayered, figure)``.
    """
    unmodified_image_or_video: np.ndarray | None = None
    if(visualize_results is True):
        assert image_or_video.ndim == 2, (
            f"Debayer visualization only supports a single frame with shape "
            f"(rows, cols). Got shape {image_or_video.shape}."
        )
        unmodified_image_or_video = image_or_video.copy() 

    # Allocate the output buffer 
    # for the debayering. This is the same shame as the 
    # input buffer, but with RGB channels dimension        
    debayered: np.ndarray = np.empty(tuple(list(image_or_video.shape) + [3]), dtype=image_or_video.dtype)

    # If we passed in a single image, just generate that single image, 
    # otherwise, populate the buffer 
    if(image_or_video.ndim == 2):
        debayered = cv2.cvtColor(image_or_video, cv2.COLOR_BayerRG2RGB) 
    elif(image_or_video.ndim == 3):
        for frame_num, frame in enumerate(image_or_video):
           cv2.cvtColor(frame, cv2.COLOR_BayerRG2RGB, dst=debayered[frame_num])
    else:
        raise Exception(f"Unsupported N Dimensions: {image_or_video.ndim}. N dimensions must be 2 or 3")

    # Visualize the results if desired
    if(visualize_results is True):
        fig, axes = plt.subplots(1, 2, figsize=(12, 4))
        fig.suptitle("Debayering (Before / After)", fontweight='bold', fontsize=18)

        axes[0].imshow(unmodified_image_or_video, cmap="gray")
        axes[0].set_title("Before")
        axes[0].axis("off")

        axes[1].imshow(debayered)
        axes[1].set_title("After")
        axes[1].axis("off")

        plt.tight_layout()
        plt.show()

        return debayered, fig
        
    return debayered


def debayer_image(image: np.ndarray,
                  visualize_results: bool=False,
                  dst: np.ndarray | None=None
                  ) -> np.ndarray | tuple[np.ndarray, object] | None:
    """Backward-compatible wrapper for :func:`debayer`.

    Args:
        image: A single raw Bayer frame with shape ``(rows, cols)``.
        visualize_results: When ``True``, display a before/after figure and
            return it with the debayered image. Visualization supports only a
            single ``(rows, cols)`` frame and asserts otherwise.
        dst: Optional pre-allocated RGB output array. When provided, the
            debayered image is copied into ``dst`` and ``None`` is returned.

    Returns:
        The debayered image, ``(debayered, figure)`` when visualization is
        requested, or ``None`` when ``dst`` is provided and visualization is
        disabled.
    """
    if(dst is not None):
        assert visualize_results is False, "dst cannot be used with visualize_results=True"
        dst[:] = debayer(image)
        return None

    return debayer(image, visualize_results=visualize_results)


def calculate_world_saturation_threshold(
    original_bit_depth: int = 8,
    dark_noise: float = WORLD_DARK_SIGNAL,
    clipping_exponent: float = WORLD_FULL_WELL_CLIPPING_EXPONENT,
    max_allowed_derivative: float = WORLD_MAX_ALLOWED_LINEARIZATION_DERIVATIVE,
) -> int:
    """Return Geoff's raw-count threshold for unreliable response inversion.

    Args:
        original_bit_depth (int):
            Bit depth used to determine the largest raw count.

        dark_noise (float):
            Dark offset in the same count units as the raw input.

        clipping_exponent (float):
            Positive exponent of the fitted full-well response.

        max_allowed_derivative (float):
            Largest trusted inverse-response slope; must be greater than one.

    Returns:
        Integer raw-count threshold at which samples are marked as saturated.

    Notes:
        The threshold is the raw sensor value at which the derivative of the
        inverse full-well response reaches ``max_allowed_derivative``. Values at
        or above it are represented as ``Inf`` and subsequently imputed.

        The threshold is computed before dark subtraction and rounded down to an
        integer raw count. It controls where linearization marks unreliable
        samples as Inf.
    """
    if original_bit_depth <= 0:
        raise ValueError("original_bit_depth must be positive")
    if clipping_exponent <= 0:
        raise ValueError("clipping_exponent must be positive")
    if max_allowed_derivative <= 1:
        raise ValueError("max_allowed_derivative must be greater than one")

    # Compute the largest representable raw sensor count from its bit depth.
    sensor_max: float = float(2**original_bit_depth - 1)

    # Subtract the dark offset to obtain the usable sensor range.
    smax: float = sensor_max - float(dark_noise)
    if smax <= 0:
        raise ValueError(
            f"dark_noise={dark_noise} leaves no usable range for "
            f"original_bit_depth={original_bit_depth}."
        )

    # Rearrange the inverse-response derivative to solve for its count threshold.
    exponent_ratio: float = clipping_exponent / (clipping_exponent + 1)

    # Evaluate the largest dark-subtracted signal with a trusted inverse slope.
    threshold_above_dark: float = smax * (
        1 - max_allowed_derivative ** (-exponent_ratio)
    ) ** (1 / clipping_exponent)
    return int(np.floor(threshold_above_dark + dark_noise))


def linearize_camera_responsivity(
    image_or_video: np.ndarray,
    original_bit_depth: int = 8,
    dark_noise: float = WORLD_DARK_SIGNAL,
    clipping_exponent: float = WORLD_FULL_WELL_CLIPPING_EXPONENT,
    max_allowed_derivative: float = WORLD_MAX_ALLOWED_LINEARIZATION_DERIVATIVE,
    visualize_results: bool = False,
) -> None:
    """Linearize world-camera values using the fitted full-well model.

    Args:
        image_or_video (np.ndarray):
            Writable floating-point array of camera counts. The values are
            modified in place. Pass a copy if the original counts need to be
            retained, and convert integer arrays to float first.

        original_bit_depth (int):
            Bit depth of the input image values.

        dark_noise (float):
            The measured dark offset to remove before inversion.

        clipping_exponent (float):
            The fitted soft-clipping exponent from the full-well calibration.

        max_allowed_derivative (float):
            Maximum inverse-response derivative. Raw values at or above the
            resulting threshold are marked ``Inf``.

        visualize_results (bool):
            When ``True``, display a before/after figure. Visualization supports
            only a single ``(rows, cols)`` frame and asserts otherwise.

    Returns:
        None. The supplied array is modified in place. When visualization is
        enabled, the before/after figure is displayed without returning it.

    Raises:
        TypeError: If the input does not have a floating-point dtype.

    Notes:
        This uses the same equation as Stage 2 of ``reconstructionPipeline.m``.
        Negative dark-subtracted values retain their sign. Only the nonlinear
        gain uses a non-negative signal. Quantization correction belongs to Stage 1.

        This operation mutates floating-point input in place. Signed dark-
        subtracted values are retained, while the nonlinear gain uses only the
        nonnegative part of the signal. Apply quantization correction before
        this stage.
    """

    # Linearization always writes into the supplied array. Check its dtype
    # before changing any values; integer arrays cannot hold the result.
    if not np.issubdtype(image_or_video.dtype, np.floating):
        raise TypeError(
            f"In-place linearization requires a floating-point array; got {image_or_video.dtype}."
        )

    # Keep the original values only when a before/after figure is requested.
    unmodified_image_or_video: np.ndarray | None = None
    if visualize_results is True:
        assert image_or_video.ndim == 2, (
            f"Camera responsivity linearization visualization only supports "
            f"a single frame with shape (rows, cols). Got shape "
            f"{image_or_video.shape}."
        )

        # Reserve the original image only when a comparison plot is requested.
        unmodified_image_or_video = image_or_video.copy()

    # First, let's find the max sensor value based on the bit depth
    # and also correct this for the dark noise observed in the signal
    max_sensor_value: float = float(2**original_bit_depth - 1)

    # Normalize the calibrated dark offset to a scalar for subtraction.
    dark_signal: float = float(dark_noise)

    # Subtract the dark offset to obtain the usable sensor range.
    smax: float = max_sensor_value - dark_signal

    # If the dark noise is somehow so great it's larger than the signal
    # something has really gone wrong
    if smax <= 0:
        raise ValueError(
            f"dark_noise={dark_noise} leaves no usable range for "
            f"original_bit_depth={original_bit_depth}."
        )

    # Find the raw count where inverse-response amplification becomes unreliable.
    saturation_threshold: int = calculate_world_saturation_threshold(
        original_bit_depth=original_bit_depth,
        dark_noise=dark_noise,
        clipping_exponent=clipping_exponent,
        max_allowed_derivative=max_allowed_derivative,
    )

    # Identify unreliable samples before dark subtraction changes their counts.
    saturation_mask: np.ndarray = image_or_video >= saturation_threshold

    # Preserve signed dark-subtracted values, as in MATLAB.
    image_or_video -= dark_signal

    # Match MATLAB's yPrime ./ (1 - (yPrime ./ Smax).^n).^(1./n).
    with np.errstate(divide="ignore", invalid="ignore"):
        # Invert the fitted full-well response directly in the supplied array.
        image_or_video[:] = image_or_video / (
            1 - (np.maximum(image_or_video, 0) / smax) ** clipping_exponent
        ) ** (1 / clipping_exponent)

    # Match reconstructionPipeline.m: values in the unstable upper part of
    # the inverse response are treated as ceiling samples even if they have
    # not reached the integer sensor maximum.
    image_or_video[saturation_mask] = np.inf

    # If visualize results is true, we will print an output of what the image looks like
    if visualize_results is True:
        fig: plt.Figure
        axes: np.ndarray

        # Create aligned before/after panels for visual inspection of this stage.
        fig, axes = plt.subplots(1, 2, figsize=(12, 4))
        fig.suptitle(
            "Full Well Correction (Before / After)", fontweight="bold", fontsize=18
        )

        axes[0].imshow(unmodified_image_or_video, cmap="gray")
        axes[0].set_title("Before")
        axes[0].axis("off")

        axes[1].imshow(image_or_video, cmap="gray")
        axes[1].set_title("After")
        axes[1].axis("off")

        plt.tight_layout()
        plt.show()

        return None

    return None


@njit(cache=True)
def _bayer_triangle_weights(
    points: np.ndarray,
    triangles: np.ndarray,
    equations: np.ndarray,
    rows: int,
    cols: int,
) -> tuple[np.ndarray, np.ndarray]:
    """Find the three Bayer samples and interpolation weights for each image pixel."""

    # Pixels outside the sampled area have no triangle. We will fill those
    # separately using the nearest measurement in the original image.
    vertices = np.full((rows * cols, 3), -1, dtype=np.int32)
    weights = np.zeros((rows * cols, 3))

    # Four or more Bayer sites can lie on the same circle. Several diagonals
    # are then valid, but give different colors. Qhull reports the triangles
    # from one such polygon together with the same supporting plane equation.
    start = 0
    while start < len(triangles):
        stop = start + 1
        while stop < len(triangles) and np.all(equations[start] == equations[stop]):
            stop += 1

        # Keep each corner once and order the corners around the polygon.
        corners = list(triangles[start])
        for index in range(start + 1, stop):
            for vertex in triangles[index]:
                if vertex not in corners:
                    corners.append(vertex)

        if len(corners) > 3:
            center_x = sum([points[v, 0] for v in corners]) / len(corners)
            center_y = sum([points[v, 1] for v in corners]) / len(corners)
            angles = np.array([np.arctan2(points[v, 1] - center_y, points[v, 0] - center_x) for v in corners])
            corners = [corners[index] for index in np.argsort(angles)]

        # Match MATLAB by taking the rightmost corner and its two neighbors
        # first. For equal columns, take the larger row number first.
        while len(corners) >= 3:
            corner = 0
            for index in range(1, len(corners)):
                x, y = points[corners[index]]
                right_x, right_y = points[corners[corner]]
                if x > right_x or (x == right_x and y > right_y):
                    corner = index

            a = corners[corner - 1]
            b = corners[corner]
            c = corners[(corner + 1) % len(corners)]
            corners.pop(corner)
            ax, ay = points[a]
            bx, by = points[b]
            cx, cy = points[c]

            # Each weight is the fraction of the triangle opposite that
            # vertex. Test the signed areas before dividing so pixels on
            # an edge stay inside even at the last row or column.
            area = (bx - ax) * (cy - ay) - (by - ay) * (cx - ax)

            # Qhull can return a flat triangle (three collinear sites). It
            # covers no area, and its sites lie on edges of real triangles,
            # so skip it rather than divide by zero.
            if area == 0:
                continue
            for row in range(min(ay, by, cy), max(ay, by, cy) + 1):
                for col in range(min(ax, bx, cx), max(ax, bx, cx) + 1):
                    area_a = (bx - col) * (cy - row) - (by - row) * (cx - col)
                    area_b = (cx - col) * (ay - row) - (cy - row) * (ax - col)
                    area_c = area - area_a - area_b
                    if min(area_a, area_b, area_c) >= 0:
                        pixel = row * cols + col
                        vertices[pixel] = (a, b, c)
                        weights[pixel] = (area_a / area, area_b / area, area_c / area)
        start = stop

    return vertices, weights


def _bayer_interpolation_weights(points: np.ndarray, image_shape: tuple[int, int]) -> csr_matrix:
    """Map zero-based (column, row) Bayer sites to the full image grid."""

    rows, cols = image_shape
    try:
        triangulation: Delaunay = Delaunay(points)
        vertices, weights = _bayer_triangle_weights(
            points, triangulation.simplices, triangulation.equations, rows, cols,
        )
    except QhullError:
        # A single site or a line of samples has no triangles. Every
        # output pixel then uses its nearest sample.
        vertices = np.full((rows * cols, 3), -1, dtype=np.int32)
        weights = np.zeros((rows * cols, 3))

    return _bayer_weights_matrix(points, vertices, weights, image_shape)


def _bayer_weights_matrix(
    points: np.ndarray,
    vertices: np.ndarray,
    weights: np.ndarray,
    image_shape: tuple[int, int],
) -> csr_matrix:
    """Assemble triangle weights, with nearest-sample extrapolation, into a sparse map.

    Args:
        points (np.ndarray):
            Zero-based (column, row) sample sites, shaped (samples, 2).
        vertices (np.ndarray):
            Three sample indices per image pixel, shaped (rows * cols, 3); -1
            marks a pixel outside the triangulation.
        weights (np.ndarray):
            Matching barycentric weights, shaped (rows * cols, 3).
        image_shape (tuple[int, int]):
            The ``(rows, cols)`` output grid.

    Returns:
        A (rows * cols, samples) matrix mapping sample values to the grid.
    """

    rows, cols = image_shape
    inside: np.ndarray = np.flatnonzero(vertices[:, 0] >= 0)
    outside: np.ndarray = np.flatnonzero(vertices[:, 0] < 0)

    # Index the original sample coordinates for nearest-neighbor queries.
    tree: cKDTree = cKDTree(points)
    distances: np.ndarray

    # Measure the nearest-sample distance for each exterior query.
    outside_points: np.ndarray = np.column_stack((outside % cols, outside // cols))
    distances, _ = tree.query(outside_points)

    # Collect equally close samples before applying the deterministic rank rule.
    ties: list[list[int]] = tree.query_ball_point(
        outside_points, distances * (1 + 1e-9) + 1e-12
    )
    sample_rows: np.ndarray
    sample_cols: np.ndarray

    # Separate the zero-based coordinates used by the Bayer ordering rule.
    sample_cols, sample_rows = points.T

    # Build MATLAB-compatible ordering for resolving equally close sample choices.
    rank: np.ndarray = (
        ((sample_rows % 2) * 2 + sample_cols % 2) * rows * cols
        + sample_cols * rows
        + sample_rows
    )

    # Choose the highest-ranked sample among each exterior query's ties.
    nearest: np.ndarray = np.array(
        [indices[np.argmax(rank[indices])] for indices in ties], dtype=np.int64
    )
    return csr_matrix(
        (
            np.concatenate((weights[inside].ravel(), np.ones(outside.size))),
            (
                np.concatenate((np.repeat(inside, 3), outside)),
                np.concatenate((vertices[inside].ravel(), nearest)),
            ),
        ),
        shape=(rows * cols, len(points)),
    )


# Frames interpolated per call when a foveation view is the same in every frame.
FOVEATION_BATCH_FRAMES: int = 64

# Threads for foveation, which runs after imputation and can use every core.
FOVEATION_THREADS: int = min(16, os.cpu_count() or 1)

# Gaussian low-pass applied to the camera image before foveation, chosen by
# selectAntiAliasSigma.m. Detail finer than the 0.5-degree output grid
# otherwise aliases and flickers as gaze moves the sampling positions from
# frame to frame. WORLD_ANTI_ALIAS_SIGMA_DEG is the standard deviation in
# degrees (passing 0 to the functions below disables the filter);
# WORLD_ANTI_ALIAS_DEG_PER_PIXEL is the camera pixel spacing at the image
# centre used to convert it to pixels.
_ANTI_ALIAS_SIGMA: np.ndarray = scipy.io.loadmat(
    _DERIVED_CALIBRATION_DIR / "antiAliasSigma.mat", squeeze_me=True
)["antiAliasSigma"]
WORLD_ANTI_ALIAS_SIGMA_DEG: float = float(_ANTI_ALIAS_SIGMA["sigmaDeg"])
WORLD_ANTI_ALIAS_DEG_PER_PIXEL: float = float(_ANTI_ALIAS_SIGMA["degPerPixel"])

# Edge normalizers of the anti-alias filter for images without NaNs, keyed by
# image shape and sigma in pixels.
_ANTI_ALIAS_EDGE_WEIGHTS: dict[tuple, np.ndarray] = {}


def anti_alias_filter(image: np.ndarray, sigma_px: float) -> np.ndarray:
    """Gaussian low-pass of an image or frame buffer before resampling.

    Args:
        image: Shaped (rows, cols, channels) or (frames, rows, cols, channels).
        sigma_px: Standard deviation in pixels; 0 returns ``image`` itself.

    Returns:
        A new float64 array of the same shape, unless sigma_px is 0.

    Notes:
        Separable Gaussian truncated at ceil(3 * sigma_px) pixels, applied
        along rows and columns only. Edges and NaN pixels are handled by
        normalized convolution: each output is the weighted mean of the finite
        input pixels under the kernel, and NaN inputs stay NaN. This matches
        antiAliasFilter.m (conv2 with "same") up to floating-point rounding.
        SciPy's filters release the GIL, so frames can be filtered in threads.
    """
    if sigma_px == 0:
        return image
    radius: int = int(np.ceil(3 * sigma_px))
    offsets: np.ndarray = np.arange(-radius, radius + 1, dtype=np.float64)
    kernel: np.ndarray = np.exp(-offsets ** 2 / (2 * sigma_px ** 2))
    kernel /= kernel.sum()

    def blur(values: np.ndarray) -> np.ndarray:
        """Filter columns, then rows, padding with zeros as conv2 "same" does."""
        values = scipy.ndimage.correlate1d(values, kernel, axis=-3, mode="constant", cval=0.0)
        return scipy.ndimage.correlate1d(values, kernel, axis=-2, mode="constant", cval=0.0)

    image = np.asarray(image, dtype=np.float64)
    finite: np.ndarray = np.isfinite(image)
    if finite.all():
        key: tuple = (image.shape[-3:-1], float(sigma_px))
        weights: np.ndarray | None = _ANTI_ALIAS_EDGE_WEIGHTS.get(key)
        if weights is None:
            weights = blur(np.ones((*image.shape[-3:-1], 1)))
            _ANTI_ALIAS_EDGE_WEIGHTS[key] = weights
        return blur(image) / weights
    filtered: np.ndarray = blur(np.where(finite, image, 0.0)) / blur(finite.astype(np.float64))
    filtered[~finite] = np.nan
    return filtered

# Triangle weights of each complete Bayer channel lattice, keyed by geometry.
_FULL_LATTICE_TRIANGLES: dict[tuple, tuple[np.ndarray, np.ndarray]] = {}

# Pixels within this Chebyshev distance of a missing site may change triangle.
# Every cell of a complete Bayer lattice fits in a 2-pixel square, so 2 would
# suffice; 3 leaves a step in hand.
_LOCAL_AFFECTED_RADIUS: int = 3

# Valid sites this far beyond the affected pixels join the local triangulation.
# A wider band only makes a fallback to full triangulation rarer; each local
# triangle is checked either way. 2 was fastest on FLIC_0020 walkOutdoor.
_LOCAL_TRIANGULATION_MARGIN: int = 2

# Above this fraction of missing sites, triangulate the whole channel.
_LOCAL_MAX_MISSING_FRACTION: float = 0.5


def _full_lattice_triangles(
    lattice_points: np.ndarray, image_shape: tuple[int, int]
) -> tuple[np.ndarray, np.ndarray]:
    """Return cached per-pixel triangle vertices and weights for a complete lattice."""

    key = (image_shape, lattice_points.shape, hash(lattice_points.tobytes()))
    if key not in _FULL_LATTICE_TRIANGLES:
        rows, cols = image_shape
        triangulation: Delaunay = Delaunay(lattice_points)
        _FULL_LATTICE_TRIANGLES[key] = _bayer_triangle_weights(
            lattice_points, triangulation.simplices, triangulation.equations, rows, cols,
        )
    return _FULL_LATTICE_TRIANGLES[key]


def _inside_convex_hull(hull_points: np.ndarray, query: np.ndarray) -> np.ndarray:
    """Test integer (x, y) queries against the convex hull of integer points, boundary included."""

    # Only each row's outermost sites can lie on the hull.
    rows_present = np.unique(hull_points[:, 1])
    order = np.lexsort((hull_points[:, 0], hull_points[:, 1]))
    sorted_points = hull_points[order]
    first = np.searchsorted(sorted_points[:, 1], rows_present, side="left")
    last = np.searchsorted(sorted_points[:, 1], rows_present, side="right") - 1
    candidates = np.unique(np.concatenate((sorted_points[first], sorted_points[last])), axis=0)

    # Build the hull counterclockwise with the monotone-chain method, in exact integers.
    candidates = candidates[np.lexsort((candidates[:, 1], candidates[:, 0]))]

    def half(chain_points: np.ndarray) -> list[np.ndarray]:
        chain: list[np.ndarray] = []
        for point in chain_points:
            while len(chain) >= 2:
                ox, oy = chain[-2]
                ax, ay = chain[-1]
                if (ax - ox) * (point[1] - oy) - (ay - oy) * (point[0] - ox) <= 0:
                    chain.pop()
                else:
                    break
            chain.append(point)
        return chain

    lower = half(candidates)
    upper = half(candidates[::-1])
    hull = np.array(lower[:-1] + upper[:-1], dtype=np.int64)
    if len(hull) < 3:
        return np.zeros(len(query), dtype=bool)

    # A query is inside or on the hull when it is left of or on every edge.
    start = hull
    end = np.roll(hull, -1, axis=0)
    qx = query[:, 0].astype(np.int64)[:, None]
    qy = query[:, 1].astype(np.int64)[:, None]
    cross = (end[:, 0] - start[:, 0]) * (qy - start[:, 1]) - (end[:, 1] - start[:, 1]) * (qx - start[:, 0])
    return np.all(cross >= 0, axis=1)


def _local_bayer_triangles(
    lattice_points: np.ndarray,
    valid: np.ndarray,
    image_shape: tuple[int, int],
) -> tuple[np.ndarray, np.ndarray] | None:
    """Triangle vertices and weights for the valid sites of a Bayer lattice, built locally.

    The triangulation of the complete lattice is computed once. Away from
    missing sites it is also the triangulation of the valid sites, so only
    the pixels near missing sites are re-triangulated, from the valid sites
    in a band around them. A local triangle is used only when its
    circumscribed circle holds no valid site left out of the band, which
    makes it a triangle of the full triangulation.

    Args:
        lattice_points (np.ndarray):
            Zero-based (column, row) coordinates of every site of one channel.
        valid (np.ndarray):
            Boolean mask of the sites with a usable sample.
        image_shape (tuple[int, int]):
            The ``(rows, cols)`` output grid.

    Returns:
        Per-pixel vertices (indices into the valid sites, -1 outside) and
        weights, exactly as triangulating all valid sites would give, or None
        when a check fails and the whole channel must be triangulated.
    """

    rows, cols = image_shape
    n_valid = int(np.count_nonzero(valid))
    n_missing = len(valid) - n_valid
    if n_valid < 3 or n_missing > _LOCAL_MAX_MISSING_FRACTION * len(valid):
        return None

    full_vertices, full_weights = _full_lattice_triangles(lattice_points, image_shape)

    # Map lattice indices to positions among the valid sites.
    valid_index = np.full(len(valid), -1, dtype=np.int64)
    valid_index[valid] = np.arange(n_valid)
    vertices = np.where(full_vertices >= 0, valid_index[np.maximum(full_vertices, 0)], -1)
    weights = full_weights.copy()
    if n_missing == 0:
        return vertices, weights

    # Find the pixels whose triangle may change, and the band of sites to retriangulate.
    missing_points = lattice_points[~valid]
    missing_mask = np.zeros(image_shape, dtype=bool)
    missing_mask[missing_points[:, 1], missing_points[:, 0]] = True
    affected_mask = scipy.ndimage.maximum_filter(missing_mask, size=2 * _LOCAL_AFFECTED_RADIUS + 1)
    band_mask = scipy.ndimage.maximum_filter(
        missing_mask, size=2 * (_LOCAL_AFFECTED_RADIUS + _LOCAL_TRIANGULATION_MARGIN) + 1
    )
    affected = np.flatnonzero(affected_mask.ravel())

    # Pixels away from missing sites must keep triangles of valid sites.
    unaffected = ~affected_mask.ravel()
    if np.any((full_vertices[unaffected, 0] >= 0) & np.any(vertices[unaffected] < 0, axis=1)):
        return None

    valid_points = lattice_points[valid]
    in_band = band_mask[valid_points[:, 1], valid_points[:, 0]]
    band_sites = np.flatnonzero(in_band)
    band_points = valid_points[band_sites]
    # The band's ragged edge can give Qhull a flat (zero-area) triangle, which
    # the full triangulation never has; triangulate the whole channel instead.
    try:
        triangulation: Delaunay = Delaunay(band_points)
        local_vertices, local_weights = _bayer_triangle_weights(
            band_points, triangulation.simplices, triangulation.equations, rows, cols,
        )
    except (QhullError, ZeroDivisionError):
        return None

    # Check each local triangle used by an affected pixel against the left-out sites.
    covered = local_vertices[affected, 0] >= 0
    used = np.unique(local_vertices[affected[covered]], axis=0)
    if len(used):
        a, b, c = (band_points[used[:, k]].astype(np.float64) for k in range(3))
        d = 2 * (a[:, 0] * (b[:, 1] - c[:, 1]) + b[:, 0] * (c[:, 1] - a[:, 1]) + c[:, 0] * (a[:, 1] - b[:, 1]))
        if np.any(d == 0):
            return None
        a2, b2, c2 = (p[:, 0] ** 2 + p[:, 1] ** 2 for p in (a, b, c))
        center_x = (a2 * (b[:, 1] - c[:, 1]) + b2 * (c[:, 1] - a[:, 1]) + c2 * (a[:, 1] - b[:, 1])) / d
        center_y = (a2 * (c[:, 0] - b[:, 0]) + b2 * (a[:, 0] - c[:, 0]) + c2 * (b[:, 0] - a[:, 0])) / d
        radius = np.hypot(a[:, 0] - center_x, a[:, 1] - center_y)
        left_out = valid_points[~in_band]
        if len(left_out):
            counts = cKDTree(left_out).query_ball_point(
                np.column_stack((center_x, center_y)), radius * (1 + 1e-9) + 1e-6, return_length=True,
            )
            if np.any(counts > 0):
                return None

    # An affected pixel outside every local triangle must lie outside the valid sites' hull.
    uncovered = affected[~covered]
    if len(uncovered):
        query = np.column_stack((uncovered % cols, uncovered // cols))
        if np.any(_inside_convex_hull(valid_points, query)):
            return None

    vertices[affected] = np.where(
        local_vertices[affected] >= 0, band_sites[np.maximum(local_vertices[affected], 0)], -1
    )
    weights[affected] = local_weights[affected]
    return vertices, weights


def _scattered_interpolant_lattice(
    sample_x: np.ndarray,
    sample_y: np.ndarray,
    valid: np.ndarray,
    valid_values: np.ndarray,
    image_shape: tuple[int, int],
) -> np.ndarray:
    """Interpolate the valid samples of one Bayer channel, as `_scattered_interpolant` does.

    Args:
        sample_x (np.ndarray):
            One-based integer column coordinate of every site of the channel.
        sample_y (np.ndarray):
            One-based integer row coordinate of every site of the channel.
        valid (np.ndarray):
            Boolean mask of the sites with a usable sample.
        valid_values (np.ndarray):
            The values at the valid sites, in site order.
        image_shape (tuple[int, int]):
            The ``(rows, cols)`` grid to evaluate over.

    Returns:
        The interpolated grid, shaped ``image_shape``; identical to
        ``_scattered_interpolant`` on the valid sites. Only the triangles near
        missing sites are recomputed (see `_local_bayer_triangles`).
    """

    lattice_points: np.ndarray = np.column_stack((sample_x, sample_y)).astype(np.int64) - 1
    points: np.ndarray = lattice_points[valid]
    local = _local_bayer_triangles(lattice_points, valid, image_shape)
    if local is None:
        weights: csr_matrix = _bayer_interpolation_weights(points, image_shape)
    else:
        weights = _bayer_weights_matrix(points, local[0], local[1], image_shape)
    return (weights @ valid_values).reshape(image_shape)


def _scattered_interpolant(
    sample_x: np.ndarray,
    sample_y: np.ndarray,
    sample_values: np.ndarray,
    image_shape: tuple[int, int],
) -> np.ndarray:
    """Interpolate Bayer samples using linear interpolation and nearest extrapolation.

    Args:
        sample_x (np.ndarray):
            One-based integer column coordinate of each Bayer sample.

        sample_y (np.ndarray):
            One-based integer row coordinate of each Bayer sample. Samples must
            belong to one color channel. Input order may vary; nearest-neighbor
            ties use the MATLAB Bayer-coordinate rank.

        sample_values (np.ndarray):
            Value at each sample.

        image_shape (tuple[int, int]):
            The ``(rows, cols)`` grid to evaluate over.

    Returns:
        The interpolated grid, shaped ``image_shape``.

    """

    # Missing measurements change the triangulation for each frame.
    # Keep those weights separate from the intact grids cached for demosaicing.
    points: np.ndarray = np.column_stack((sample_x, sample_y)).astype(np.int64) - 1
    weights: csr_matrix = _bayer_interpolation_weights(points, image_shape)
    return (weights @ sample_values).reshape(image_shape)


def _impute_pixel_values_single(
    radiance_map: np.ndarray,
    bayer_pattern: str,
    dst: np.ndarray | None = None,
    *,
    radiometric_correction_map: np.ndarray | None = None,
    linearized_saturation_threshold: float | None = None,
    local_triangulation: bool = True,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Replace floor and ceiling samples in one Bayer frame.

    Args:
        radiance_map (np.ndarray):
            Two-dimensional linearized Bayer frame; non-positive and infinite
            values are imputation targets.

        bayer_pattern (str):
            Bayer layout: BGGR, RGGB, GRBG, or GBRG.

        dst (np.ndarray | None):
            Optional float64 output with the same shape. It must not share
            memory with the input.

        local_triangulation (bool):
            Re-triangulate only around missing sites (default), or triangulate
            every channel in full. Both give identical results; the local
            method is several times faster.

    Returns:
        The imputed frame (in dst when supplied), RGB floor counts, and RGB ceiling counts.
        The input frame is not modified.

    Notes:
        Fit the prior twice in equalized log-RGB space. Only the prior for
        the second pass incorporates first-pass estimates. Both passes use
        the original cross-channel observations to condition each estimate.
    """
    rows: int
    cols: int

    # Separate the spatial dimensions for coordinate generation and reshaping.
    rows, cols = radiance_map.shape

    # Normalize the Bayer layout name before validating or indexing its channels.
    pattern: str = str(bayer_pattern).upper()
    if pattern not in ("BGGR", "RGGB", "GRBG", "GBRG"):
        raise ValueError(f"Unknown Bayer pattern: {bayer_pattern}")

    # Initialize the output directly in its final storage. Buffered callers
    # supply a slice, avoiding a separate frame allocation and later stack copy.
    if dst is None:
        dst = np.empty(radiance_map.shape, dtype=np.float64)
    elif dst.shape != radiance_map.shape or dst.dtype != np.float64:
        raise ValueError(
            "Imputation destination must match the frame shape and have dtype float64."
        )
    elif np.shares_memory(dst, radiance_map):
        raise ValueError("Imputation destination must not overlap the input frame.")
    dst[:] = radiance_map
    n_floor: np.ndarray = np.zeros(3, dtype=np.int64)
    n_ceiling: np.ndarray = np.zeros(3, dtype=np.int64)

    # A finite, positive frame has no samples to impute. Skip interpolation
    # and prior fitting, but preserve the function's independent float64 output.
    if not np.any(~np.isfinite(radiance_map) | (radiance_map <= 0)):
        return dst, n_floor, n_ceiling

    if (rows, cols) == tuple(WORLD_FRAME_SHAPE) and pattern == "BGGR":
        # Reuse row-ordered coordinates directly for sequential image access.
        # The interpolant handles MATLAB nearest-neighbor ties explicitly.
        bayer_idx: tuple[np.ndarray, ...] | list[np.ndarray] = (
            WORLD_R_PIXELS,
            WORLD_G_PIXELS,
            WORLD_B_PIXELS,
        )
    else:
        # Preserve support for other Bayer patterns and frame dimensions.
        cell_positions: tuple[tuple[int, int], ...] = ((0, 0), (0, 1), (1, 0), (1, 1))

        # Collect the sensor coordinates belonging to each of the RGB channels.
        bayer_idx = [
            np.array(
                [
                    (r, c)
                    for position, (row_parity, col_parity) in enumerate(cell_positions)
                    if (pattern[position] == channel)
                    for c in range(col_parity, cols, 2)
                    for r in range(row_parity, rows, 2)
                ],
                dtype=np.intp,
            ).reshape(-1, 2)
            for channel in "RGB"
        ]

    # Interpolate to get cross-channel conditioning data. After this loop every
    # pixel carries an estimate of all three colours, not only the one its own
    # Bayer position measured.
    rgb_map: np.ndarray = np.zeros((rows, cols, 3), dtype=np.float64)
    for channel in range(3):
        # Extract the measured row positions for the selected color channel.
        channel_rows: np.ndarray = bayer_idx[channel][:, 0]

        # Extract the corresponding measured column positions.
        channel_cols: np.ndarray = bayer_idx[channel][:, 1]

        # Read this channel's own samples out of the raw map.
        sub_val: np.ndarray = radiance_map[channel_rows, channel_cols]

        if radiometric_correction_map is not None:
            sub_val = sub_val * radiometric_correction_map[channel_rows, channel_cols]

        # A ceiling sample is Inf and a floor sample is non-positive.
        inf_mask: np.ndarray = np.isinf(sub_val)

        # Identify samples that provide only an upper bound on the true signal.
        floor_mask: np.ndarray = sub_val <= 0

        valid_idx = np.isfinite(sub_val) & (sub_val > 0)

        # MATLAB works in one-based (x=column, y=row) coordinates.
        sub_x: np.ndarray = channel_cols.astype(np.float64) + 1

        # Convert measured rows to the one-based coordinates used by MATLAB.
        sub_y: np.ndarray = channel_rows.astype(np.float64) + 1

        # With no usable sample the channel plane is left at zero.
        if np.any(valid_idx):
            # Store this channel plane in the RGB evidence array.
            if local_triangulation:
                rgb_map[:, :, channel] = _scattered_interpolant_lattice(
                    sub_x, sub_y, valid_idx, sub_val[valid_idx], (rows, cols)
                )
            else:
                rgb_map[:, :, channel] = _scattered_interpolant(
                    sub_x[valid_idx], sub_y[valid_idx], sub_val[valid_idx], (rows, cols)
                )

        # Restore Inf and 0 at sub-grid locations so the imputation step can
        # find them again after the interpolation has smoothed over them.
        channel_grid: np.ndarray = rgb_map[:, :, channel]

        # Restore ceiling markers at their measured sensor positions.
        channel_grid[channel_rows[inf_mask], channel_cols[inf_mask]] = np.inf

        # Restore floor markers so later conditioning recognizes missing evidence.
        channel_grid[channel_rows[floor_mask], channel_cols[floor_mask]] = 0.0

        # Store this channel plane in the RGB evidence array.
        rgb_map[:, :, channel] = channel_grid

    # Work in equalized log units. Unobserved channels stay missing during conditioning.
    pixels: np.ndarray = rgb_map.reshape(-1, 3)
    log_pixels: np.ndarray = np.full_like(pixels, np.nan)
    np.log(pixels, out=log_pixels, where=np.isfinite(pixels) & (pixels > 0))
    log_work: np.ndarray = log_pixels.copy()
    raw: np.ndarray = radiance_map.ravel()
    correction: np.ndarray | None = None if radiometric_correction_map is None else radiometric_correction_map.ravel()

    # Record native Bayer targets and their bounds once for both model fits.
    targets: list[np.ndarray] = []
    floor_bounds: list[float] = []
    ceiling_bounds: list[float | np.ndarray] = []
    for channel, coordinates in enumerate(bayer_idx):
        sites: np.ndarray = np.ravel_multi_index(coordinates.T, radiance_map.shape)
        active: np.ndarray = sites[np.isinf(raw[sites]) | (raw[sites] <= 0)]
        targets.append(active)
        n_ceiling[channel] = np.count_nonzero(np.isinf(raw[active]))
        n_floor[channel] = active.size - n_ceiling[channel]

        observed: np.ndarray = pixels[:, channel]
        observed = observed[np.isfinite(observed) & (observed > 0)]
        floor_bounds.append(np.log(max(observed.min(), 1e-6) if observed.size else 1e-4))
        if linearized_saturation_threshold is None:
            ceiling_bounds.append(np.log(observed.max() if observed.size else 1.0))
        else:
            site_weights: float | np.ndarray = 1.0 if correction is None else correction[active]
            ceiling_bounds.append(np.log(linearized_saturation_threshold * site_weights))

    # On the first pass, fit complete observed RGB triples. On the second,
    # include the first-pass estimates so clipped regions also inform the fit.
    neutral_correlation: np.ndarray = 0.92 * np.ones((3, 3)) + 0.08 * np.eye(3)
    for pass_index in range(2):
        complete: np.ndarray = np.all(np.isfinite(log_work), axis=1)
        observations: np.ndarray = log_work[complete]
        if len(observations) < 10:
            # Too few complete RGB triples to estimate the scene covariance.
            mean: np.ndarray = np.zeros(3)
            covariance: np.ndarray = 0.5 * neutral_correlation
        else:
            # Give the neutral prior more weight when few sites have all three colors.
            observed_mean: np.ndarray = observations.mean(axis=0)
            observed_covariance: np.ndarray = np.cov(observations, rowvar=False)
            neutral_variance: float = max(observed_covariance.diagonal().mean(), 1e-4)
            complete_fraction: float = complete.mean()
            weight: float = complete_fraction / (complete_fraction + 0.10)
            mean = weight * observed_mean + (1 - weight) * observed_mean.mean()
            covariance = (
                weight * observed_covariance + (1 - weight) * neutral_variance * neutral_correlation
            )

        for channel, active in enumerate(targets):
            if not active.size:
                continue
            others: list[int] = [c for c in range(3) if c != channel]
            evidence: np.ndarray = log_pixels[active][:, others]
            available: np.ndarray = np.isfinite(evidence)
            patterns: np.ndarray = available[:, 0].astype(int) + 2 * available[:, 1]
            ceiling: np.ndarray = np.isinf(raw[active])
            bounds: np.ndarray = np.where(ceiling, ceiling_bounds[channel], floor_bounds[channel])
            # Each group shares the same set of observed conditioning channels.
            for evidence_pattern in np.unique(patterns):
                group: np.ndarray = patterns == evidence_pattern
                known: list[int] = [c for bit, c in enumerate(others) if evidence_pattern & (1 << bit)]
                conditional_mean: float | np.ndarray = mean[channel]
                variance: float = covariance[channel, channel]
                if known:
                    # Regress this channel on the observed colors at these sites.
                    cross: np.ndarray = covariance[channel, known]
                    weights: np.ndarray = np.linalg.solve(
                        covariance[np.ix_(known, known)] + 1e-6 * np.eye(len(known)), cross
                    )
                    deviations: np.ndarray = log_pixels[np.ix_(active[group], known)] - mean[known]
                    conditional_mean = mean[channel] + deviations @ weights
                    variance -= cross @ weights

                std: float = np.sqrt(max(variance, 1e-8))
                bound: np.ndarray = bounds[group]
                # Choose the upper tail for ceiling samples and the lower tail for floors.
                sign: np.ndarray = np.where(ceiling[group], 1.0, -1.0)
                z: np.ndarray = (bound - conditional_mean) / std
                tail: np.ndarray = ndtr(-sign * z)
                density: np.ndarray = std / np.sqrt(2 * np.pi) * np.exp(-0.5 * z**2)
                # For extremely small tail probabilities, use the censoring bound.
                adjustment: np.ndarray = np.divide(density, tail, out=np.zeros_like(tail), where=tail >= 1e-15)
                expected: np.ndarray = np.where(tail < 1e-15, bound, conditional_mean + sign * adjustment)
                sites = active[group]
                # Only pass two writes sensor counts back into the Bayer frame.
                if pass_index == 0:
                    log_work[sites, channel] = expected
                else:
                    values: np.ndarray = np.exp(expected)
                    if correction is not None:
                        values /= correction[sites]
                    dst.flat[sites] = values

    return dst, n_floor, n_ceiling


def _impute_pixel_values_shared_worker(
    frame_index: int,
    bayer_pattern: str,
    shared_name: str,
    output_shape: tuple[int, ...],
    has_correction: bool,
    linearized_saturation_threshold: float | None,
) -> tuple[np.ndarray, np.ndarray]:
    """Impute one frame in the shared buffer owned by the parent process.

    Args:
        frame_index (int):
            Index of the frame assigned to this worker.

        bayer_pattern (str):
            Bayer layout used to interpret the frame.

        shared_name (str):
            Name of the existing shared-memory allocation.

        output_shape (tuple[int, ...]):
            Shape of the shared (frames, rows, cols) float64 buffer.

    Returns:
        RGB floor and ceiling counts. The worker updates its shared frame slice;
        the parent remains responsible for releasing the shared allocation.

    Notes:
        The worker opens an existing allocation and modifies only its assigned
        frame. It closes its own handle; the parent owns unlinking the
        allocation after all workers finish.
    """

    # Attach to the shared allocation created and owned by the parent process.
    shared_memory: SharedMemory = SharedMemory(name=shared_name)
    try:
        # Map the shared output bytes to their float64 array shape without copying.
        output: np.ndarray = np.ndarray(
            output_shape, dtype=np.float64, buffer=shared_memory.buf
        )
        try:
            # Write this worker's reconstructed frame into its exclusive shared slice.
            n_floor: np.ndarray
            n_ceiling: np.ndarray
            correction = (
                np.ndarray(output_shape[1:], dtype=np.float64, buffer=shared_memory.buf, offset=output.nbytes)
                if has_correction else None
            )
            output[frame_index], n_floor, n_ceiling = _impute_pixel_values_single(
                output[frame_index], bayer_pattern, radiometric_correction_map=correction,
                linearized_saturation_threshold=linearized_saturation_threshold,
            )
        finally:
            del output
    finally:
        # The parent owns the allocation and unlinks it after the pool finishes.
        shared_memory.close()
    return n_floor, n_ceiling


def impute_pixel_values(
    linearized_image_or_buffer: np.ndarray,
    bayer_pattern: str = "BGGR",
    visualize_results: bool = False,
    n_workers: int = WORLD_IMPUTATION_WORKERS,
    *,
    radiometric_correction_map: np.ndarray | None = None,
    linearized_saturation_threshold: float | None = None,
    return_counts: bool = False,
) -> (
    np.ndarray
    | tuple[np.ndarray, plt.Figure]
    | tuple[np.ndarray, np.ndarray, np.ndarray]
    | tuple[np.ndarray, np.ndarray, np.ndarray, plt.Figure]
):
    """Impute floor and ceiling Bayer samples using Geoff's Bayesian model.

    Args:
        linearized_image_or_buffer (np.ndarray):
            Nonempty float64 NumPy frame or frame buffer whose ceiling samples
            are ``Inf`` and whose floor samples are non-positive. Callers supply
            this dtype; the function does not convert the input.

        bayer_pattern (str):
            Bayer layout of the sensor.

        visualize_results (bool):
            When ``True``, display a before/after figure and return it alongside
            the result. Supported for one frame only.

        n_workers (int):
            Positive integer number of processes for a frame buffer, default
            WORLD_IMPUTATION_WORKERS. Callers supply a valid value. Use 1
            for serial processing. Single frames are processed directly. Input
            and output use shared memory; only frame indices are sent. Script
            callers must guard their entry point with ``if __name__ ==
            "__main__":`` for multiprocessing spawn.

        radiometric_correction_map: Positive per-site sensitivity correction shared
            by every frame. Defaults to unit weights.
        linearized_saturation_threshold: Ceiling in linearized sensor counts.
            If omitted, use each channel's observed maximum in equalized units.

        return_counts (bool):
            Include the RGB floor and ceiling counts after the image and before
            any figure. Each count array has shape (3,) or (frames, 3).

    Returns:
        By default, the imputed frame or buffer, or ``(imputed, figure)`` when
        visualization is requested.

    Notes:
        This is the Python equivalent of MATLAB ``imputePixelValues``, which
        implements a Bayesian estimate of the linearized sensor value at pixels
        that sit at the ceiling (``Inf``) or on the floor (non-positive), following:

            Zhang X, Brainard DH. Estimation of saturated pixel values in digital
            color imaging. Journal of the Optical Society of America A. 2004 Dec
            1;21(12):2301-10.

        Both passes condition on the original interpolated channels in equalized
        log space. The second prior fit includes first-pass estimates. Final
        estimates are converted back to linearized sensor counts.

        MATLAB handles one frame. A ``(frames, rows, cols)`` buffer is accepted
        here and each frame is modeled independently, matching repeated calls to
        the MATLAB function.

        The earlier single-pass implementation was benchmarked on 2026-10-05 on a Mac Studio (Mac15,14), Apple M3 Ultra,
        28-core CPU (20 performance + 8 efficiency), 256 GB unified memory,
        macOS 15.3 (arm64).
        Timed complete calls on 120 real 480 x 640 indoor frames after
        quantization correction and linearization; all frames needed imputation
        (0.068% floor pixels, no ceiling pixels). Compared 1/2/4/6/8/12 workers,
        including spawned-process startup, shared-memory copies, and cleanup.
        Six took 48.2 s, eight 47.3 s, and twelve 59.7 s in the initial screen.
        Six was selected as the baseline despite eight being slightly faster.
        Every tested result matched serial exactly. This imputation benchmark
        used 120-frame buffers, not the 3,600-frame demosaicing workload.
        Measurements: tmp/benchmark_imputation_workers.json.
    """

    # Input must either be a single image or a buffer of images.
    assert linearized_image_or_buffer.ndim in (2, 3), (
        "Imputation requires a single frame with shape (rows, cols) "
        "or a frame buffer with shape (frames, rows, cols). Got shape "
        f"{linearized_image_or_buffer.shape}."
    )

    if radiometric_correction_map is not None:
        radiometric_correction_map = np.asarray(radiometric_correction_map, dtype=np.float64)
        if radiometric_correction_map.shape != linearized_image_or_buffer.shape[-2:]:
            raise ValueError("Radiometric correction map must match the Bayer frame shape.")
        if not np.all(np.isfinite(radiometric_correction_map) & (radiometric_correction_map > 0)):
            raise ValueError("Radiometric correction weights must be finite and positive.")
    if linearized_saturation_threshold is not None and not (
        np.isfinite(linearized_saturation_threshold) and linearized_saturation_threshold > 0
    ):
        raise ValueError("Linearized saturation threshold must be finite and positive.")

    # Visualization supports one frame. Keep its original values for the
    # before/after figure only when visualization is requested.
    unmodified_image_or_buffer: np.ndarray | None = None
    if visualize_results is True:
        assert linearized_image_or_buffer.ndim == 2, (
            "Imputation visualization only supports a single frame "
            f"with shape (rows, cols). Got shape {linearized_image_or_buffer.shape}."
        )

        # Preserve a separate input snapshot for the optional comparison plot.
        unmodified_image_or_buffer = linearized_image_or_buffer.copy()

    result: np.ndarray
    n_floor: np.ndarray
    n_ceiling: np.ndarray
    if linearized_image_or_buffer.ndim == 3:
        n_floor = np.zeros((len(linearized_image_or_buffer), 3), dtype=np.int64)
        n_ceiling = np.zeros_like(n_floor)

    # Case 1: a single (rows, cols) frame. Process it directly in this
    # process, regardless of n_workers, and return a separate output array.
    if linearized_image_or_buffer.ndim == 2:
        result, n_floor, n_ceiling = _impute_pixel_values_single(
            linearized_image_or_buffer, bayer_pattern, radiometric_correction_map=radiometric_correction_map,
            linearized_saturation_threshold=linearized_saturation_threshold,
        )

    # Case 2: a (frames, rows, cols) buffer with one worker.
    # Allocate the output once and process frames one at a time.
    elif n_workers == 1:
        result = np.empty(linearized_image_or_buffer.shape, dtype=np.float64)
        for frame_index, frame in enumerate(linearized_image_or_buffer):
            # Write directly into this frame's output slice instead of making
            # a separate result for every frame and stacking them afterward.
            _, n_floor[frame_index], n_ceiling[frame_index] = _impute_pixel_values_single(
                frame, bayer_pattern, dst=result[frame_index], radiometric_correction_map=radiometric_correction_map,
                linearized_saturation_threshold=linearized_saturation_threshold,
            )

    # Case 3: a frame buffer with multiple workers requested.
    else:
        # Find the frames containing at least one pixel that needs replacement.
        invalid_pixels: np.ndarray = ~np.isfinite(linearized_image_or_buffer) | (linearized_image_or_buffer <= 0)
        frames_to_impute: np.ndarray = np.where(np.any(invalid_pixels, axis=(1, 2)))[0]
        del invalid_pixels
        if not frames_to_impute.size:
            # There are frames in the buffer, but none need any values replaced.
            # Return a copy to keep the output independent of the caller's input.
            # No worker processes or shared memory are needed in this case.
            result = linearized_image_or_buffer.copy()
            return (result, n_floor, n_ceiling) if return_counts else result

        # Step 2: reserve a block of memory that all worker processes can access.
        # Ordinary NumPy arrays are not automatically shared between spawned
        # processes. SharedMemory provides the shared bytes; it does not yet
        # contain an image or know the shape of our frame buffer.
        # Store one shared copy of the calibration map after the frame buffer.
        output_bytes: int = linearized_image_or_buffer.size * np.dtype(np.float64).itemsize
        correction_bytes: int = 0 if radiometric_correction_map is None else radiometric_correction_map.nbytes
        shared_memory: SharedMemory = SharedMemory(
            create=True, size=output_bytes + correction_bytes
        )
        try:
            # Give those shared bytes a NumPy shape and dtype. This creates a
            # view of the shared memory, not another allocation of image data.
            shared_output: np.ndarray = np.ndarray(
                linearized_image_or_buffer.shape,
                dtype=np.float64,
                buffer=shared_memory.buf,
            )
            try:
                # Step 3: initialize the shared buffer with every input frame.
                # Workers will replace only the frames that need imputation.
                # All other frames are already correct and stay as copied here.
                # The caller's original array is separate and remains unchanged.
                shared_output[:] = linearized_image_or_buffer
                if radiometric_correction_map is not None:
                    shared_correction = np.ndarray(
                        radiometric_correction_map.shape, dtype=np.float64,
                        buffer=shared_memory.buf, offset=output_bytes,
                    )
                    shared_correction[:] = radiometric_correction_map
                    del shared_correction

                # Step 4: start the workers and assign one task per flagged frame.
                # For example, three flagged frames need at most three workers,
                # even if the caller requested twelve.
                worker_count: int = min(n_workers, len(frames_to_impute))
                with multiprocessing.get_context("spawn").Pool(
                    processes=worker_count
                ) as pool:
                    # Each tuple below supplies the arguments for one worker call.
                    # The worker uses the shared-memory name to open this buffer,
                    # reads its assigned frame, and writes the imputed frame back
                    # into that same slice. Workers use different frame indices,
                    # so they never write over one another's results.
                    # Only these small arguments are sent through the pool;
                    # the image data stay in shared memory. chunksize=1 assigns
                    # one frame per task, and starmap waits for all tasks to finish.
                    frame_counts: list[tuple[np.ndarray, np.ndarray]] = pool.starmap(
                        _impute_pixel_values_shared_worker,
                        (
                            (
                                index,
                                bayer_pattern,
                                shared_memory.name,
                                linearized_image_or_buffer.shape,
                                radiometric_correction_map is not None,
                                linearized_saturation_threshold,
                            )
                            for index in frames_to_impute
                        ),
                        chunksize=1,
                    )

                floor: np.ndarray
                ceiling: np.ndarray
                for index, (floor, ceiling) in zip(frames_to_impute, frame_counts):
                    n_floor[index] = floor
                    n_ceiling[index] = ceiling

                # Step 5: all frames are now ready. Copy the shared result into
                # an ordinary NumPy array that owns its memory. The caller can
                # keep this result after we release the temporary shared buffer.
                result = shared_output.copy()
            finally:
                # Step 6a: discard our NumPy view before closing the shared bytes
                # it refers to. The independent result copy is not affected.
                del shared_output
        finally:
            # Step 6b: release the temporary shared memory. These finally blocks
            # also run if a worker fails, so an error does not skip cleanup.
            # close() releases this process's handle; unlink() requests removal
            # of the shared allocation. Workers close their own handles.
            try:
                shared_memory.close()
            finally:
                # Attempt removal even if closing our handle raises an error.
                shared_memory.unlink()

    # If visualize results is true, we will print an output of what the image looks like
    if visualize_results is True:
        fig: plt.Figure
        axes: np.ndarray

        # Create aligned before/after panels for visual inspection of this stage.
        fig, axes = plt.subplots(1, 2, figsize=(12, 4))
        fig.suptitle(
            "Floor / Ceiling Imputation (Before / After)",
            fontweight="bold",
            fontsize=18,
        )

        axes[0].imshow(unmodified_image_or_buffer, cmap="gray")
        axes[0].set_title("Before")
        axes[0].axis("off")

        axes[1].imshow(result, cmap="gray")
        axes[1].set_title("After")
        axes[1].axis("off")

        plt.tight_layout()
        plt.show()

        if return_counts:
            return result, n_floor, n_ceiling, fig
        return result, fig

    return (result, n_floor, n_ceiling) if return_counts else result


@lru_cache(maxsize=12)
def _demosaic_interpolation_weights(
    image_shape: tuple[int, int], coordinate_bytes: bytes
) -> csr_matrix:
    """Cache linear interpolation and nearest-edge weights for an intact channel.

    Args:
        image_shape (tuple[int, int]):
            Output dimensions as (rows, cols).

        coordinate_bytes (bytes):
            Contiguous int64 (row, col) Bayer coordinates encoded as bytes, so
            channel geometry forms an immutable cache key.

    Returns:
        A sparse matrix mapping measured channel samples to all image pixels.
        At most twelve channel geometries are retained across calls.

    Notes:
        The cache key includes both image geometry and channel coordinates.
        Interior pixels use three barycentric weights; exterior pixels copy a
        single nearest sample with MATLAB-compatible tie ordering.
    """
    # Convert the cached (row, column) pairs to the same X/Y order used
    # for imputation. Each color channel can reuse these weights across frames.
    coordinates: np.ndarray = np.frombuffer(coordinate_bytes, dtype=np.int64).reshape(-1, 2)
    return _bayer_interpolation_weights(coordinates[:, ::-1].copy(), image_shape)


def _interpolate_demosaic_samples(
    channel_idx: np.ndarray, sample_values: np.ndarray, image_shape: tuple[int, int]
) -> np.ndarray:
    """Apply cached Bayer weights, falling back for missing or degenerate samples.

    Args:
        channel_idx (np.ndarray):
            Measured channel coordinates as (row, col) pairs.

        sample_values (np.ndarray):
            Channel values or color-to-green ratios at those sites.

        image_shape (tuple[int, int]):
            Output dimensions as (rows, cols).

    Returns:
        A float64 interpolated channel plane with nearest extrapolation.

    Notes:
        Finite samples use cached sparse interpolation weights. Missing samples
        or degenerate triangulations fall back to scattered interpolation with
        nearest extrapolation.
    """

    # Normal reconstructed frames are finite: triangulate only on the first call.
    if np.all(np.isfinite(sample_values)):
        # Encode channel geometry as an immutable key for cached interpolation weights.
        coordinate_bytes: bytes = np.asarray(channel_idx, dtype=np.int64).tobytes()
        try:
            # Retrieve cached sparse weights for this channel geometry.
            weights: csr_matrix = _demosaic_interpolation_weights(
                image_shape, coordinate_bytes
            )
            return (weights @ sample_values).reshape(image_shape)
        except QhullError:
            pass

    # Missing samples change the triangulation, so retain Geoff's scattered fit.
    valid: np.ndarray = ~np.isnan(sample_values)
    return _scattered_interpolant(
        channel_idx[valid, 1] + 1,
        channel_idx[valid, 0] + 1,
        sample_values[valid],
        image_shape,
    )


def _interpolate_channel(
    radiance_map: np.ndarray, channel_idx: np.ndarray, image_shape: tuple[int, int]
) -> np.ndarray:
    """Fill a channel plane from its Bayer samples using linear interpolation.

    Args:
        radiance_map (np.ndarray):
            Two-dimensional Bayer radiance frame.

        channel_idx (np.ndarray):
            Array of (row, col) positions belonging to this color channel.

        image_shape (tuple[int, int]):
            Output dimensions as (rows, cols).

    Returns:
        A float64 channel plane. With no usable samples, the plane contains NaN.

    Notes:
        Outside the sample region, use the nearest sample. Restore infinite
        values at their original sensor sites after interpolation.

        Interpolation uses measured channel sites only. Infinite measurements
        are excluded from fitting and restored at their original sites
        afterward. The input Bayer frame is preserved.
    """
    rows: int
    cols: int

    # Separate the spatial dimensions for coordinate generation and reshaping.
    rows, cols = image_shape

    # Extract the measured row positions for the selected color channel.
    channel_rows: np.ndarray = channel_idx[:, 0]

    # Extract the corresponding measured column positions.
    channel_cols: np.ndarray = channel_idx[:, 1]

    # Extract values for this channel from the raw radiance map.
    sub_val: np.ndarray = radiance_map[channel_rows, channel_cols]

    # Identify which specific sub-pixel locations are Inf in the raw map.
    inf_mask_sub: np.ndarray = np.isinf(sub_val)

    # Prepare work values by turning Inf and NaN into NaN for the interpolant.
    work_sub: np.ndarray = sub_val.copy()

    # Exclude infinite measurements from the interpolation fit.
    work_sub[np.isinf(work_sub)] = np.nan

    # Filter out NaN values for fitting.
    valid_idx: np.ndarray = ~np.isnan(work_sub)

    # Nothing to fit, so the whole plane is undefined.
    if not np.any(valid_idx):
        return np.full((rows, cols), np.nan, dtype=np.float64)

    # Perform piecewise-linear interpolation with nearest extrapolation for edge robustness.
    full_grid: np.ndarray = _interpolate_demosaic_samples(
        channel_idx, work_sub, (rows, cols)
    )

    # Restore Inf values at their original sub-grid locations.
    if np.any(inf_mask_sub):
        # Restore original infinite measurements in their reconstructed channel.
        full_grid[channel_rows[inf_mask_sub], channel_cols[inf_mask_sub]] = np.inf

    return full_grid


def _interpolate_ratio_channel(
    radiance_map: np.ndarray,
    channel_idx: np.ndarray,
    full_grid_g: np.ndarray,
    image_shape: tuple[int, int],
    ratio_epsilon: float = 1e-6,
) -> np.ndarray:
    """Interpolate a red or blue channel using green as a guide.

    Args:
        radiance_map (np.ndarray):
            Two-dimensional Bayer radiance frame.

        channel_idx (np.ndarray):
            Array of (row, col) positions for the red or blue channel.

        full_grid_g (np.ndarray):
            Interpolated green plane, with the same spatial shape.

        image_shape (tuple[int, int]):
            Output dimensions as (rows, cols).

        ratio_epsilon (float):
            Added to the green denominator, default 1e-6.

    Returns:
        The reconstructed color plane, with original infinite sites restored.
        If no ratios are usable, the plane contains NaN.

    Notes:
        Interpolate the measured color-to-green ratios, then multiply by the
        full green plane. This lets the color channel follow detail resolved
        by green while preserving its measured color ratios.

        Green supplies spatial detail, while the interpolated red/green or
        blue/green ratio supplies color. The denominator offset stabilizes
        ratios near zero green response. Original infinite sites are restored
        after reconstruction.
    """
    rows: int
    cols: int

    # Separate the spatial dimensions for coordinate generation and reshaping.
    rows, cols = image_shape

    # Extract the measured row positions for the selected color channel.
    channel_rows: np.ndarray = channel_idx[:, 0]

    # Extract the corresponding measured column positions.
    channel_cols: np.ndarray = channel_idx[:, 1]

    # Extract values for the target colour channel (R or B).
    sub_val: np.ndarray = radiance_map[channel_rows, channel_cols]

    # Identify which specific sub-pixel locations are Inf in the raw map.
    inf_mask_sub: np.ndarray = np.isinf(sub_val)

    # Prepare work values by turning Inf into NaN for the interpolant.
    work_sub: np.ndarray = sub_val.copy()

    # Exclude infinite measurements from the interpolation fit.
    work_sub[np.isinf(work_sub)] = np.nan

    # Extract corresponding Green guide values at these specific locations.
    guide_val: np.ndarray = full_grid_g[channel_rows, channel_cols]

    # Compute the colour ratio (R/G or B/G) using the NaN-masked working values.
    # Add a small epsilon to the denominator to prevent division by zero.
    with np.errstate(divide="ignore", invalid="ignore"):
        # Divide measured color by the green guide, adding the denominator offset.
        ratio_sub: np.ndarray = work_sub / (guide_val + ratio_epsilon)

    # Filter out NaN values for fitting.
    valid_idx: np.ndarray = ~np.isnan(ratio_sub)

    # Nothing to fit, so the whole plane is undefined.
    if not np.any(valid_idx):
        return np.full((rows, cols), np.nan, dtype=np.float64)

    # Perform piecewise-linear interpolation of the colour ratio.
    full_ratio_grid: np.ndarray = _interpolate_demosaic_samples(
        channel_idx, ratio_sub, (rows, cols)
    )

    # Calculate the final grid by multiplying the interpolated ratio by the full Green guide.
    full_grid: np.ndarray = full_ratio_grid * full_grid_g

    # Restore Inf values at their original sub-grid locations.
    if np.any(inf_mask_sub):
        # Restore original infinite measurements in their reconstructed channel.
        full_grid[channel_rows[inf_mask_sub], channel_cols[inf_mask_sub]] = np.inf

    return full_grid


# ---------------------------------------------------------------------------
# How the ratio-corrected demosaicing works, in plain terms
#
# The problem. Because of the Bayer filter each pixel measured only one colour.
# Demosaicing fills in the other two so that every pixel has a full RGB triple.
#
# The naive approach interpolates each channel on its own. That blurs edges,
# because red and blue are sampled at only a quarter of the pixels each and so
# carry very little spatial detail on their own.
#
# The RCD idea. Green is sampled at half of all pixels, twice as densely as red
# or blue, so green is the sharpest record of where the edges in the scene are.
# Meanwhile the RATIO of red to green varies slowly and smoothly across a
# scene, even across an edge, because an edge usually changes brightness rather
# than hue. So instead of interpolating red directly:
#
#   1. Interpolate green across the whole frame. This is the guide.
#   2. At each red sample, form the ratio red / green.
#   3. Interpolate that smooth ratio field across the whole frame.
#   4. Multiply back by the full green guide to recover red everywhere.
#
# Red inherits its detail from green, which actually resolved it, while the
# ratio supplies the colour. Blue is handled identically.
# ---------------------------------------------------------------------------
def _demosaic_radiance_map_rcd_single(
    radiance_map: np.ndarray, bayer_pattern: str, ratio_epsilon: float = 1e-6
) -> np.ndarray:
    """Reconstruct RGB radiance from one Bayer frame using green-guided ratios.

    Args:
        radiance_map (np.ndarray):
            Two-dimensional Bayer radiance frame.

        bayer_pattern (str):
            Bayer layout: BGGR, RGGB, GRBG, or GBRG.

        ratio_epsilon (float):
            Offset added to the green denominator when forming color ratios.

    Returns:
        A float64 array shaped (rows, cols, 3), in red, green, blue order.

    Notes:
        Green is reconstructed first because it is sampled twice as densely as
        red and blue. Red and blue are reconstructed from their ratios to that
        guide. The input is preserved.
    """
    rows: int
    cols: int

    # Separate the spatial dimensions for coordinate generation and reshaping.
    rows, cols = radiance_map.shape

    # Normalize the Bayer layout name before validating or indexing its channels.
    pattern: str = str(bayer_pattern).upper()
    if pattern not in ("BGGR", "RGGB", "GRBG", "GBRG"):
        raise ValueError(f"Unknown Bayer pattern: {bayer_pattern}")

    if (rows, cols) == tuple(WORLD_FRAME_SHAPE) and pattern == "BGGR":
        # Reuse row-ordered coordinates directly for sequential image access.
        # The interpolant handles MATLAB nearest-neighbor ties explicitly.
        rgb_idx: tuple[np.ndarray, ...] | list[np.ndarray] = (
            WORLD_R_PIXELS,
            WORLD_G_PIXELS,
            WORLD_B_PIXELS,
        )
    else:
        # Preserve support for other Bayer patterns and frame dimensions.
        cell_positions: tuple[tuple[int, int], ...] = ((0, 0), (0, 1), (1, 0), (1, 1))

        # Collect the sensor coordinates used to reconstruct each RGB channel.
        rgb_idx = [
            np.array(
                [
                    (r, c)
                    for position, (row_parity, col_parity) in enumerate(cell_positions)
                    if (pattern[position] == channel)
                    for c in range(col_parity, cols, 2)
                    for r in range(row_parity, rows, 2)
                ],
                dtype=np.uint64,
            )
            for channel in "RGB"
        ]

    # 1. Interpolate Green channel first to act as the spatial luminance guide.
    # Green is sampled twice as densely as red or blue, so it carries the most
    # spatial detail.
    full_grid_g: np.ndarray = _interpolate_channel(
        radiance_map, rgb_idx[1], (rows, cols)
    )

    # 2. Interpolate Red and Blue channels using the Ratio-Corrected approach.
    # This interpolates the R/G and B/G ratios, then multiplies by the full Green channel.
    full_grid_r: np.ndarray = _interpolate_ratio_channel(
        radiance_map, rgb_idx[0], full_grid_g, (rows, cols), ratio_epsilon
    )

    # Reconstruct blue using its interpolated ratio to the full green guide.
    full_grid_b: np.ndarray = _interpolate_ratio_channel(
        radiance_map, rgb_idx[2], full_grid_g, (rows, cols), ratio_epsilon
    )

    # Assemble into a rows x cols x 3 matrix (R, G, B).
    return np.stack((full_grid_r, full_grid_g, full_grid_b), axis=-1)


@contextmanager
def demosaic_worker_pool(
    n_workers: int = WORLD_DEMOSAIC_WORKERS,
) -> Iterator[Pool | None]:
    """Reuse demosaicing workers and their interpolation caches across buffers.

    Args:
        n_workers (int):
            Positive process count, default WORLD_DEMOSAIC_WORKERS (16).
            Selected from sequential 3,600-frame benchmarks including startup
            amortized over ten buffers. One yields None for serial processing.

    Yields:
        A spawned pool to pass as worker_pool to demosaic_radiance_map_rcd or
        as demosaic_pool to world_transformation_pipeline. The pool is closed
        on context exit, including when processing fails. Guard script entry
        points with ``if __name__ == "__main__":`` for multiprocessing spawn.
        Use one context around the entire chunk loop to amortize startup.

    Notes:
        Benchmarked on 2026-10-05 on a Mac Studio (Mac15,14), Apple M3 Ultra,
        28-core CPU (20 performance + 8 efficiency), 256 GB unified memory,
        macOS 15.3 (arm64).
        Timed one 3,600 x 480 x 640 float64 Bayer buffer at a time, using a
        120-frame seeded positive-radiance sequence repeated 30 times. Compared
        8/12/16/24/28 spawned workers with a persistent pool per configuration.
        Timed startup separately, then three warmed calls including shared-memory
        allocation, input/output copies, and cleanup. Sixteen was fastest tested:
        22.77 s for the first call and 10.39 s warmed median, versus 11.09 s
        warmed with twelve. Every configuration matched the serial reference
        exactly. One first call plus nine warmed medians estimates 116.3 s
        for ten buffers; this is not an end-to-end recording measurement and
        excludes file I/O and other stages. Direct calls without a pool stay
        serial to avoid repeatedly paying startup and cache-construction costs.
        Measurements: tmp/benchmark_demosaic_large_buffers.json.
    """
    if not isinstance(n_workers, int) or isinstance(n_workers, bool) or n_workers < 1:
        raise ValueError("n_workers must be a positive integer.")
    if n_workers == 1:
        yield None
    else:
        with multiprocessing.get_context("spawn").Pool(processes=n_workers) as pool:
            yield pool


def _demosaic_shared_worker(
    frame_index: int,
    bayer_pattern: str,
    input_name: str,
    output_name: str,
    input_shape: tuple[int, ...],
    ratio_epsilon: float = 1e-6,
) -> None:
    """Demosaic one frame into its exclusive shared RGB output slice.

    Args:
        frame_index (int):
            Frame assigned to this worker.

        bayer_pattern (str):
            Bayer layout used to interpret the input.

        input_name (str):
            Parent-owned shared float64 Bayer allocation.

        output_name (str):
            Parent-owned shared float64 RGB allocation.

        input_shape (tuple[int, ...]):
            Shape of the input (frames, rows, cols) buffer.

        ratio_epsilon (float):
            Offset added to the green denominator when forming color ratios.

    Returns:
        None. Only this frame's output slice is modified. The parent unlinks
        both allocations after all tasks finish; workers retain cached weights.

    Notes:
        Input and output allocations belong to the parent. Each worker writes a
        disjoint RGB frame, releases its NumPy views, and closes both handles
        without unlinking them.
    """

    # Open the shared Bayer input allocation for this operation.
    input_memory: SharedMemory = SharedMemory(name=input_name)
    try:
        # Open the shared RGB output allocation for this operation.
        output_memory: SharedMemory = SharedMemory(name=output_name)
        try:
            # View the shared Bayer bytes as the original frame-buffer shape.
            source: np.ndarray = np.ndarray(
                input_shape, dtype=np.float64, buffer=input_memory.buf
            )

            # Map the shared output bytes to their float64 array shape without copying.
            output: np.ndarray = np.ndarray(
                (*input_shape, 3), dtype=np.float64, buffer=output_memory.buf
            )
            try:
                # Write this worker's reconstructed frame into its exclusive shared slice.
                output[frame_index] = _demosaic_radiance_map_rcd_single(
                    source[frame_index], bayer_pattern, ratio_epsilon
                )
            finally:
                del source, output
        finally:
            output_memory.close()
    finally:
        input_memory.close()


def _demosaic_shared_buffer(
    values: np.ndarray,
    bayer_pattern: str,
    worker_pool: Pool,
    ratio_epsilon: float = 1e-6,
) -> np.ndarray:
    """Process a buffer with existing workers, transferring only task descriptors.

    Args:
        values (np.ndarray):
            Nonempty float64 Bayer buffer shaped (frames, rows, cols).

        bayer_pattern (str):
            Bayer layout used to interpret each frame.

        worker_pool (Pool):
            Persistent spawned pool owned by the caller.

        ratio_epsilon (float):
            Offset added to the green denominator when forming color ratios.

    Returns:
        An independent float64 RGB buffer. Shared allocations are released on
        success or failure, and no shared-memory handles escape to the caller.

    Notes:
        Only frame indices, geometry, and allocation names cross the task queue.
        Image data live in shared memory; the returned copy owns ordinary NumPy
        storage after cleanup.
    """

    # Allocate parent-owned shared storage for the Bayer input.
    input_memory: SharedMemory = SharedMemory(create=True, size=values.nbytes)
    try:
        # Allocate parent-owned shared storage for the three-channel RGB output.
        output_memory: SharedMemory = SharedMemory(create=True, size=values.nbytes * 3)
        try:
            # Expose shared input storage as a float64 Bayer buffer.
            shared_input: np.ndarray = np.ndarray(
                values.shape, dtype=np.float64, buffer=input_memory.buf
            )

            # Expose shared output storage with a trailing RGB channel axis.
            shared_output: np.ndarray = np.ndarray(
                (*values.shape, 3), dtype=np.float64, buffer=output_memory.buf
            )
            try:
                # Copy input once. Each worker writes a disjoint RGB frame.
                shared_input[:] = values
                worker_pool.starmap(
                    _demosaic_shared_worker,
                    (
                        (
                            index,
                            bayer_pattern,
                            input_memory.name,
                            output_memory.name,
                            values.shape,
                            ratio_epsilon,
                        )
                        for index in range(len(values))
                    ),
                    chunksize=1,
                )

                # Return ordinary NumPy storage before releasing shared memory.
                return shared_output.copy()
            finally:
                del shared_input, shared_output
        finally:
            output_memory.close()
            output_memory.unlink()
    finally:
        input_memory.close()
        input_memory.unlink()


def demosaic_radiance_map_rcd(
    radiance_map_or_buffer: np.ndarray,
    bayer_pattern: str = "BGGR",
    visualize_results: bool = False,
    worker_pool: Pool | None = None,
    ratio_epsilon: float = 1e-6,
) -> np.ndarray | tuple[np.ndarray, plt.Figure]:
    """Demosaic a Bayer-pattern radiance map into a 3-D RGB image.

    Args:
        radiance_map_or_buffer (np.ndarray):
            Bayer radiance map shaped ``(rows, cols)`` or a buffer shaped
            ``(frames, rows, cols)``.

        bayer_pattern (str):
            Bayer layout of the sensor.

        visualize_results (bool):
            When ``True``, display a before/after figure and return it alongside
            the result. Supported for one frame only.

        worker_pool (Pool | None):
            Optional persistent pool from demosaic_worker_pool(n_workers).
            Buffers use shared memory when supplied; None runs serially. Single
            frames run serially. Reuse the pool across chunks to amortize
            startup and interpolation-cache construction. Input and output are
            copied once across the shared-memory boundary.

        ratio_epsilon (float):
            Offset added to the green denominator when forming color ratios.

    Returns:
        ``(rows, cols, 3)`` for one map or ``(frames, rows, cols, 3)`` for a
        buffer, or that result paired with a figure when visualization is
        requested.

    Notes:
        This is the Python equivalent of MATLAB ``demosaicRadianceMap``. It
        takes a 2-D radiance map with a specified Bayer pattern and returns a
        ``rows x cols x 3`` array containing the interpolated Red, Green, and Blue
        channels using a Ratio-Corrected Demosaicing (RCD) algorithm.

        Pixels assigned an ``Inf`` value in the input retain their ``Inf`` value in
        their respective output channel after demosaicing when usable samples exist.
        A channel with no usable samples is NaN, matching MATLAB's early return.
        Input values are preserved and output uses float64 in the same radiance units.
        Green is interpolated first; red and blue use color / (green + ratio_epsilon).
        ratio_epsilon defaults to 1e-6 and is passed to serial and pooled workers.
        Intact channel geometry is cached to avoid triangulating every video frame.
        Missing samples use the scattered fallback, where SciPy and MATLAB may
        choose different valid triangles.

        MATLAB handles one map. A ``(frames, rows, cols)`` buffer is accepted here
        and each frame is demosaiced independently.

        Benchmarked on 2026-10-05 on a Mac Studio (Mac15,14), Apple M3 Ultra,
        28-core CPU (20 performance + 8 efficiency), 256 GB unified memory,
        macOS 15.3 (arm64).
        Timed one 3,600 x 480 x 640 float64 Bayer buffer at a time, using a
        120-frame seeded positive-radiance sequence repeated 30 times. Compared
        8/12/16/24/28 spawned workers with a persistent pool per configuration.
        Timed startup separately, then three warmed calls including shared-memory
        allocation, input/output copies, and cleanup. Sixteen was fastest tested:
        22.77 s for the first call and 10.39 s warmed median, versus 11.09 s
        warmed with twelve. Every configuration matched the serial reference
        exactly. One first call plus nine warmed medians estimates 116.3 s
        for ten buffers; this is not an end-to-end recording measurement and
        excludes file I/O and other stages. Direct calls without a pool stay
        serial to avoid repeatedly paying startup and cache-construction costs.
        Measurements: tmp/benchmark_demosaic_large_buffers.json.
    """

    # Normalize incoming Bayer radiance to double precision.
    values: np.ndarray = np.asarray(radiance_map_or_buffer, dtype=np.float64)

    # Accept one radiance map or a buffer of them, and nothing else.
    if values.ndim not in (2, 3):
        raise ValueError(
            "RCD demosaicing requires shape (rows, cols) or "
            f"(frames, rows, cols). Got {values.shape}."
        )
    if visualize_results is True and values.ndim != 2:
        raise AssertionError(
            "RCD demosaicing visualization supports a single frame only"
        )

    # Demosaic one map directly, or every frame of a buffer independently.
    if values.ndim == 2:
        result: np.ndarray = _demosaic_radiance_map_rcd_single(
            values, bayer_pattern, ratio_epsilon
        )
    elif worker_pool is not None and len(values) > 1:
        result = _demosaic_shared_buffer(
            values, bayer_pattern, worker_pool, ratio_epsilon
        )
    else:
        # Allocate the buffer once instead of retaining frames and stacking a copy.
        result = np.empty((*values.shape, 3), dtype=np.float64)
        for frame_index, frame in enumerate(values):
            # Write one reconstructed frame directly into the preallocated RGB buffer.
            result[frame_index] = _demosaic_radiance_map_rcd_single(
                frame, bayer_pattern, ratio_epsilon
            )

    # If visualize results is true, we will print an output of what the image looks like
    if visualize_results is True:
        # Radiance is unbounded, so stretch the middle 98% into the display range.
        finite_values: np.ndarray = result[np.isfinite(result)]

        # Copy RGB output for display scaling without altering returned radiance.
        display_result: np.ndarray = result.copy()
        if finite_values.size:
            lower: float
            upper: float

            # Use the finite first and ninety-ninth percentiles as display limits.
            lower, upper = np.percentile(finite_values, (1, 99))
            if upper > lower:
                # Stretch the selected percentile range to [0, 1] only in the display copy.
                display_result = np.clip(
                    (display_result - lower) / (upper - lower), 0, 1
                )

        fig: plt.Figure
        axes: np.ndarray

        # Create aligned before/after panels for visual inspection of this stage.
        fig, axes = plt.subplots(1, 2, figsize=(12, 4))
        fig.suptitle(
            "Radiance Demosaicing (Before / After)", fontweight="bold", fontsize=18
        )

        axes[0].imshow(values, cmap="gray")
        axes[0].set_title("Bayer radiance")
        axes[0].axis("off")

        axes[1].imshow(display_result)
        axes[1].set_title("RCD RGB radiance")
        axes[1].axis("off")

        plt.tight_layout()
        plt.show()

        return result, fig

    return result


def apply_fielding_function(
    image_or_video: np.ndarray,
    visualize_results: bool = False,
    fielding_function: np.ndarray | None = None,
) -> None:
    """Apply the registered fielding correction in place.

    Args:
        image_or_video (np.ndarray):
            A floating-point raw Bayer frame with shape ``(rows, cols)`` or
            frame buffer with shape ``(frames, rows, cols)``. The spatial frame
            size must exist in ``WORLD_FIELDING_FUNCTIONS``.

        visualize_results (bool):
            When ``True``, display a before/after figure. Visualization supports
            only a single ``(rows, cols)`` frame and asserts otherwise.

        fielding_function (np.ndarray | None):
            Optional two-dimensional correction map. If omitted, use the
            calibrated map for the frame shape.

    Returns:
        None. The supplied array is modified in place. When visualization is
        enabled, the before/after figure is displayed without returning it.

    Notes:
        The two-dimensional correction map broadcasts across a frame buffer.
        Multiplication is in place; pass a copy to preserve the input. The
        default map is selected by spatial image shape.
    """

    # Input must either be a single image or a buffer of images
    assert image_or_video.ndim in (2, 3), (
        f"Fielding function requires a single frame with shape (rows, cols) "
        f"or a frame buffer with shape (frames, rows, cols). Got shape "
        f"{image_or_video.shape}."
    )

    # If we want to visualize we need to copy an unmodified version of the input
    # as this is an in-place operation
    unmodified_image_or_video: np.ndarray | None = None
    if visualize_results is True:
        assert image_or_video.ndim == 2, (
            f"Fielding function visualization only supports a single frame "
            f"with shape (rows, cols). Got shape {image_or_video.shape}."
        )

        # Reserve the original image only when a comparison plot is requested.
        unmodified_image_or_video = image_or_video.copy()

    # If the fielding function was not passed in,
    # load it manually.
    image_shape: tuple[int, int] = image_or_video.shape[-2:]
    if fielding_function is None:
        # Select the calibrated correction map matching the input spatial dimensions.
        fielding_function: np.ndarray = WORLD_FIELDING_FUNCTIONS[image_shape]

    # Element wise multiply the two matrices together in place
    image_or_video *= fielding_function

    # Visualize the results if desired
    if visualize_results is True:
        fig: plt.Figure
        axes: np.ndarray

        # Create aligned before/after panels for visual inspection of this stage.
        fig, axes = plt.subplots(1, 2, figsize=(12, 4))
        fig.suptitle(
            "Fielding Function (Before / After)", fontweight="bold", fontsize=18
        )

        axes[0].imshow(unmodified_image_or_video, cmap="gray")
        axes[0].set_title("Before")
        axes[0].axis("off")

        axes[1].imshow(image_or_video, cmap="gray")
        axes[1].set_title("After")
        axes[1].axis("off")

        plt.tight_layout()
        plt.show()

        return None

    return None

# Apply the per-color weights to the color pixels of a frame.
def apply_color_correction(
    image_or_video: np.ndarray,
    visualize_results: bool = False,
    bayer_correction_matrix: np.ndarray | None = None,
) -> None:
    """Apply calibrated Bayer-site RGB scaling factors in place.

    Args:
        image_or_video (np.ndarray):
            A floating-point raw Bayer frame with shape ``(rows, cols)`` or
            frame buffer with shape ``(frames, rows, cols)``.

        visualize_results (bool):
            When ``True``, display a before/after figure. Visualization supports
            only a single ``(rows, cols)`` frame and asserts otherwise.

        bayer_correction_matrix (np.ndarray | None):
            Per-site RGB weights for the input layout. Defaults to the cached BGGR map.

    Returns:
        None. The supplied array is modified in place. When visualization is
        enabled, the before/after figure is displayed without returning it.

    Raises:
        ValueError: If no cached correction map exists for the frame shape.

    Notes:
        The same 2-D correction map broadcasts across every frame of a buffer.
    """

    # Input must either be a single image or a buffer of images
    assert image_or_video.ndim in (2, 3), (
        f"Color correction requires a single raw Bayer frame with shape "
        f"(rows, cols) or a raw Bayer frame buffer with shape "
        f"(frames, rows, cols). Got shape {image_or_video.shape}."
    )

    # If we want to do visualization we need do make a copy of the original image
    unmodified_image_or_video: np.ndarray | None = None
    if visualize_results is True:
        assert image_or_video.ndim == 2, (
            f"Color correction visualization only supports a single frame "
            f"with shape (rows, cols). Got shape {image_or_video.shape}."
        )

        # Reserve the original image only when a comparison plot is requested.
        unmodified_image_or_video = image_or_video.copy()

    # Use the spatial shape for either a single image or a frame buffer.
    image_shape: tuple[int, int] = image_or_video.shape[-2:]

    # Each supported shape has a correction map cached when the module loads.
    if image_shape not in WORLD_BAYER_CORRECTION_MATRICES:
        raise ValueError(
            f"Unsupported image shape for Bayer color correction: {image_shape}."
        )

    # Retrieve the cached per-site RGB correction weights for this geometry.
    if bayer_correction_matrix is None:
        bayer_correction_matrix = WORLD_BAYER_CORRECTION_MATRICES[image_shape]
    elif bayer_correction_matrix.shape != image_shape:
        raise ValueError(f"Bayer correction matrix must have shape {image_shape}.")

    # Elementwise multiplication writes directly to the input. Broadcasting
    # avoids creating a separate weight map for each frame in a buffer.
    image_or_video *= bayer_correction_matrix

    # Visualize the results if desired
    if visualize_results is True:
        fig: plt.Figure
        axes: np.ndarray

        # Create aligned before/after panels for visual inspection of this stage.
        fig, axes = plt.subplots(1, 2, figsize=(12, 4))
        fig.suptitle(
            "Color Correction (Before / After)", fontweight="bold", fontsize=18
        )

        axes[0].imshow(unmodified_image_or_video, cmap="gray")
        axes[0].set_title("Before")
        axes[0].axis("off")

        axes[1].imshow(image_or_video, cmap="gray")
        axes[1].set_title("After")
        axes[1].axis("off")

        plt.tight_layout()
        plt.show()

        return None

    # Return the modified frame
    return None


def apply_color_weights(original_frame: np.ndarray,
                        visualize_results: bool=False,
                        ) -> None:
    """Backward-compatible alias for :func:`apply_color_correction`.

    Older code in this project referred to the radiometric RGB correction
    factors as "color weights." The actual implementation lives in
    ``apply_color_correction``; this wrapper preserves the older public API
    and forwards the arguments unchanged.

    Args:
        original_frame: Raw Bayer frame to correct.
        visualize_results: Whether to request the optional before/after
            display from ``apply_color_correction``.

    Returns:
        None. The supplied array is modified in place. When visualization is
        enabled, the before/after figure is displayed without returning it.
    """
    apply_color_correction(original_frame, visualize_results=visualize_results)

def apply_digital_gain(image_or_video: np.ndarray, 
                       dgain: int | float | np.ndarray, 
                       visualize_results: bool=False
                    ) -> None | tuple[np.ndarray, object]:
    """Apply world-camera digital gain in place.

    Args:
        image_or_video: A floating-point raw Bayer frame with shape
            ``(rows, cols)`` or frame buffer with shape
            ``(frames, rows, cols)``.
        dgain: A scalar gain for a single frame, or a one-dimensional array
            with one scalar gain per frame for a frame buffer.
        visualize_results: When ``True``, display a before/after figure and
            return it with the gain-corrected input array. Visualization
            supports only a single ``(rows, cols)`` frame and asserts
            otherwise.

    Returns:
        ``None`` after in-place correction, or ``(image_or_video, figure)``
        when visualization is requested.
    """
    unmodified_image_or_video: np.ndarray | None = None
    if(visualize_results is True):
        assert image_or_video.ndim == 2, (
            f"Digital gain visualization only supports a single frame with "
            f"shape (rows, cols). Got shape {image_or_video.shape}."
        )
        unmodified_image_or_video = image_or_video.copy()

    # Multiply the frames by the dgains 
    # (Note: this does not do any allocation, so all of this stuff is very fast)
    if(image_or_video.ndim == 2):
        # When a single 2D RAW frame is passed, we expect a single 
        # numeric value for the digital gain 
        assert np.isscalar(dgain), f"When passing in a 2D image, Dgain must be a scalar"
        
        image_or_video *= dgain
    
    elif(image_or_video.ndim == 3):
        # when a frame buffer is passed we expect the dgain to 
        # be a 1D array of numeric values 
        dgain = np.asarray(dgain)
        assert dgain.ndim == 1, f"When passing in a frame buffer, Dgain must be a 1D array of numeric values, one per each frame"
        assert dgain.shape[0] == image_or_video.shape[0], (
            f"Dgain length {dgain.shape[0]} must equal the number of frames "
            f"{image_or_video.shape[0]}"
        )

        # Expand the dgain 
        dgain_expanded: np.ndarray = dgain[:, np.newaxis, np.newaxis]
        image_or_video *= dgain_expanded

    else:
        raise Exception(f"Unsupported N dimensions: {image_or_video.ndim}")

    if(visualize_results is True):
        fig, axes = plt.subplots(1, 2, figsize=(12, 4))
        fig.suptitle("Digital Gain (Before / After)", fontweight='bold', fontsize=18)

        axes[0].imshow(unmodified_image_or_video, cmap="gray")
        axes[0].set_title("Before")
        axes[0].axis("off")

        axes[1].imshow(image_or_video, cmap="gray")
        axes[1].set_title("After")
        axes[1].axis("off")

        plt.tight_layout()
        plt.show()

        return image_or_video, fig

    return None

@njit(parallel=True)
def _apply_floor_ceiling_compiled(debayered_frame_buffer: np.ndarray,
                                  raw_frame_buffer: np.ndarray,
                                  debayered_provenance_map: np.ndarray,
                                  floor: int | float,
                                  ceiling: int | float,
                                  clip_floor: int | float,
                                  clip_ceiling: int | float,
                                  ) -> None:
    """Propagate raw floor and ceiling samples into RGB frames in place.

    Each output pixel is checked against its raw contributors. A floor
    contributor takes precedence when a pixel has both floor and ceiling
    contributors. Numba processes independent output rows in parallel.

    Args:
        debayered_frame_buffer: RGB output buffer shaped (frames, rows, cols, 3), modified in place.
        raw_frame_buffer: Corresponding raw Bayer buffer shaped (frames, rows, cols).
        debayered_provenance_map: Raw (row, col) contributors for each output pixel.
        floor: Raw values at or below this level count as floor samples.
        ceiling: Raw values at or above this level count as ceiling samples.
        clip_floor: Value assigned to all RGB channels when a floor contributor is found.
        clip_ceiling: Value assigned when a ceiling contributor is found without a floor
            contributor.

    Returns:
        None. The supplied RGB buffer holds the corrected values.
    """
    debayered_height: int = debayered_provenance_map.shape[0]
    debayered_width: int = debayered_provenance_map.shape[1]

    n_frames: int = raw_frame_buffer.shape[0]
    n_contributors: int = debayered_provenance_map.shape[2]

    # Parallelize over rows since rows are independent
    for output_row in prange(debayered_height):
        for output_col in range(debayered_width):
            # Iterate over every frame for this output pixel
            for frame_index in range(n_frames):
                contains_saturated_contributor: bool = False
                contains_dark_contributor: bool = False

                # Iterate over RAW Bayer contributors for this debayered pixel
                for contributor_index in range(n_contributors):

                    contributor_row: int = debayered_provenance_map[output_row, output_col, contributor_index, 0]
                    contributor_col: int = debayered_provenance_map[output_row, output_col, contributor_index, 1]

                    # Directly read RAW Bayer value without advanced indexing allocation
                    raw_value = raw_frame_buffer[frame_index, contributor_row, contributor_col]

                    # Track whether any contributor is saturated/dark
                    if(raw_value >= ceiling):
                        contains_saturated_contributor = True

                    if(raw_value <= floor):
                        contains_dark_contributor = True

                # This ended up faster than the previous NumPy vectorization approach
                # because it avoids repeatedly allocating temporary arrays from:
                #
                # raw_frame_buffer[:, contributor_rows, contributor_cols]
                #
                # which uses advanced indexing and therefore creates copies.

                # Dark clipping takes precedence over saturation clipping
                if(contains_dark_contributor):
                    debayered_frame_buffer[frame_index, output_row, output_col, 0] = clip_floor
                    debayered_frame_buffer[frame_index, output_row, output_col, 1] = clip_floor
                    debayered_frame_buffer[frame_index, output_row, output_col, 2] = clip_floor

                elif(contains_saturated_contributor):
                    debayered_frame_buffer[frame_index, output_row, output_col, 0] = clip_ceiling
                    debayered_frame_buffer[frame_index, output_row, output_col, 1] = clip_ceiling
                    debayered_frame_buffer[frame_index, output_row, output_col, 2] = clip_ceiling

    return


def apply_floor_ceiling(debayered_image_or_video: np.ndarray,
                        raw_image_or_video: np.ndarray,
                        debayered_provenance_map: np.ndarray | None=None,
                        floor_ceiling: tuple[int | float, int | float] = (0, 255), 
                        clip_values: tuple[int | float, int | float] = (0, 255), 
                        visualize_results: bool=False,
                        ) -> None | tuple[np.ndarray, object]:
    """Propagate raw Bayer floor/ceiling hits into debayered RGB pixels.

    ``debayered_provenance_map`` records which raw Bayer samples contribute
    to each debayered output pixel. This function scans those raw
    contributors for every debayered pixel. If any contributor is at or below
    ``floor``, the entire RGB output pixel is set to ``clip_values[0]``.
    Otherwise, if any contributor is at or above ``ceiling``, the entire RGB
    output pixel is set to ``clip_values[1]``. The debayered input is
    modified in place.

    Args:
        debayered_image_or_video: Debayered RGB image with shape
            ``(height, width, 3)`` or debayered RGB frame buffer with shape
            ``(frames, height, width, 3)``.
        raw_image_or_video: Raw Bayer image with shape ``(height, width)``
            or raw Bayer frame buffer with shape ``(frames, height, width)``.
        debayered_provenance_map: Optional contributor map with shape
            ``(height, width, contributors, 2)``. When omitted, it is
            generated from ``debayered_image_or_video``.
        floor_ceiling: ``(floor, ceiling)`` raw-value sentinels. Floor
            propagation takes precedence if a pixel has both dark and
            saturated contributors.
        clip_values: Output values to write for floor and ceiling
            contributors, respectively. This can include ``np.nan`` when the
            debayered input is floating point.
        visualize_results: When ``True``, display a before/after figure and
            return it with the modified debayered image. Visualization
            supports only a single debayered image.

    Returns:
        ``None`` after in-place correction, or ``(debayered_image_or_video,
        figure)`` when visualization is requested.
    """

    assert len(floor_ceiling) == 2, f"floor_ceiling must contain exactly 2 values. Received: {floor_ceiling}"
    floor, ceiling = floor_ceiling
    assert floor <= ceiling, f"floor must be <= ceiling. Received floor={floor}, ceiling={ceiling}"
    assert len(clip_values) == 2, f"clip_values must contain exactly 2 values. Received: {clip_values}"
    clip_floor, clip_ceiling = clip_values

    unmodified_image_or_video: np.ndarray | None = None
    if(visualize_results is True):
        assert debayered_image_or_video.ndim == 3, (
            "Floor/ceiling visualization only supports a single debayered "
            f"image with shape (rows, cols, 3). Got shape {debayered_image_or_video.shape}."
        )
        unmodified_image_or_video = debayered_image_or_video.copy()


    # Normalize single-image and video inputs to the compiled buffer shapes:
    # raw:       (frames, rows, cols)
    # debayered: (frames, rows, cols, 3)
    if(debayered_image_or_video.ndim == 3):
        assert raw_image_or_video.ndim == 2, (
            "A single debayered image must be paired with a single raw Bayer "
            f"image. Got raw shape {raw_image_or_video.shape} and debayered "
            f"shape {debayered_image_or_video.shape}."
        )
        debayered_frame_buffer: np.ndarray = debayered_image_or_video[np.newaxis, ...]
        raw_frame_buffer: np.ndarray = raw_image_or_video[np.newaxis, ...]

    elif(debayered_image_or_video.ndim == 4):
        assert raw_image_or_video.ndim == 3, (
            "A debayered frame buffer must be paired with a raw Bayer frame "
            f"buffer. Got raw shape {raw_image_or_video.shape} and debayered "
            f"shape {debayered_image_or_video.shape}."
        )
        debayered_frame_buffer = debayered_image_or_video
        raw_frame_buffer = raw_image_or_video

    else:
        raise Exception(f"Unsupported debayered N dimensions: {debayered_image_or_video.ndim}")

    assert debayered_frame_buffer.shape[-1] == 3, (
        f"Debayered input must have 3 RGB channels. Got shape {debayered_image_or_video.shape}."
    )
    assert raw_frame_buffer.shape[0] == debayered_frame_buffer.shape[0], (
        f"Raw and debayered frame counts differ: {raw_frame_buffer.shape[0]} | "
        f"{debayered_frame_buffer.shape[0]}."
    )
    assert raw_frame_buffer.shape[1:3] == debayered_frame_buffer.shape[1:3], (
        f"Raw and debayered spatial shapes differ: {raw_frame_buffer.shape[1:3]} | "
        f"{debayered_frame_buffer.shape[1:3]}."
    )

    if(debayered_provenance_map is None):
        debayered_provenance_map = generate_debayered_provenance_map(debayered_frame_buffer[0])

    assert debayered_provenance_map.shape[:2] == debayered_frame_buffer.shape[1:3], (
        f"Debayered provenance map shape {debayered_provenance_map.shape[:2]} "
        f"does not match debayered frame shape {debayered_frame_buffer.shape[1:3]}."
    )
    assert debayered_provenance_map.ndim == 4 and debayered_provenance_map.shape[-1] == 2, (
        "debayered_provenance_map must have shape (rows, cols, contributors, 2). "
        f"Got shape {debayered_provenance_map.shape}."
    )

    clip_values_array: np.ndarray = np.array(clip_values, dtype=np.float64)
    if(np.any(np.isnan(clip_values_array))):
        assert np.issubdtype(debayered_frame_buffer.dtype, np.floating), (
            "clip_values contains NaN, so debayered_image_or_video must have "
            f"a floating dtype. Got {debayered_frame_buffer.dtype}."
        )

    _apply_floor_ceiling_compiled(
        debayered_frame_buffer,
        raw_frame_buffer,
        debayered_provenance_map,
        floor,
        ceiling,
        clip_floor,
        clip_ceiling,
    )

    if(visualize_results is True):
        fig, axes = plt.subplots(1, 2, figsize=(12, 4))
        fig.suptitle("Floor / Ceiling Propagation (Before / After)", fontweight='bold', fontsize=18)

        axes[0].imshow(unmodified_image_or_video)
        axes[0].set_title("Before")
        axes[0].axis("off")

        axes[1].imshow(debayered_image_or_video)
        axes[1].set_title("After")
        axes[1].axis("off")

        plt.tight_layout()
        plt.show()

        return debayered_image_or_video, fig

    return None


# Embed a world-frame timestamp into the 8-bit image itself.
def embed_timestamp(original_frame: np.ndarray, timestamp: np.float64, visualize_results: bool=False) -> tuple[np.ndarray, object] | np.ndarray:
    """Embed a ``float64`` timestamp into the first 8 bytes of a frame.

    The frame is flattened, the timestamp is converted into its little-endian
    8-byte representation, and those bytes overwrite the first 8 pixels of
    the flattened buffer. The result is then reshaped back to the original
    image shape. This preserves the frame container while intentionally
    sacrificing a small number of pixel values.

    Args:
        original_frame: ``uint8`` frame that will carry the embedded
            timestamp bytes.
        timestamp: ``np.float64`` timestamp value to encode.
        visualize_results: When ``True``, display the image before and after
            the byte overwrite and return the figure as well.

    Returns:
        The modified frame, or ``(frame, figure)`` when visualization is
        requested.
    """
    # Initialize a variable for the figure handle that 
    # will be used to visualize (if desired)
    fig: object | None = None
    assert original_frame.dtype == np.uint8, f"To do proper embedding, the frame must be uint8"
    assert type(timestamp) == np.float64, f"To do proper embedding, the timestamp must be float64"

    # Allocate a copy of the image we will edit and flatten it so we can directly 
    # edit the pixels 
    embedded_frame: np.ndarray = original_frame.copy().flatten() 

    # Let's convert the timestamp to its bytes representation 
    timestamp_as_u8: np.ndarray = np.frombuffer(np.array(timestamp, dtype='<f8').tobytes(), dtype=np.uint8) # little endian bytes
    embedded_frame[:len(timestamp_as_u8)] = timestamp_as_u8
    embedded_frame = embedded_frame.reshape(original_frame.shape)

    # Visualize the results if desired 
    if(visualize_results is True):
        # Initialize a figure with two axes 
        fig, axes = plt.subplots(1, 2, figsize=(12, 4))
        fig.suptitle("Timestamp Embedding (Before / After)", fontweight='bold', fontsize=18)
        
        # Left axis will be the "before"
        # image 
        axes[0].imshow(original_frame, cmap="gray")
        axes[0].set_title('Before')

        axes[1].imshow(embedded_frame.reshape(original_frame.shape))
        axes[1].set_title("After")

        # Show the plot 
        plt.show() 

        return embedded_frame, fig

    return embedded_frame 


# Extract a world-frame timestamp from an embedded 8-bit image.
def extract_timestamp(embedded_frame: np.ndarray) -> np.float64:
    """Decode a timestamp that was embedded by :func:`embed_timestamp`.

    Args:
        embedded_frame: ``uint8`` frame whose first 8 flattened bytes store
            a little-endian ``float64`` timestamp.

    Returns:
        The recovered timestamp as ``np.float64``.
    """
    assert embedded_frame.dtype == np.uint8, f"To extract a timestamp, the frame must be uint8"
    
    # First, let's flatten the image to get the bytes as a sequence 
    flattened_image: np.ndarray = embedded_frame.flatten() 

    # Next, we will take the first 8 bytes and view them as np.float64, 
    # interpreting them as little endian 
    timestamp_bytes: np.ndarray = flattened_image[:8]

    # Convert the timestamp back to np.float64, knowing they were assigned as little endian 
    timestamp: np.float64 = timestamp_bytes.view('<f8')[0]

    return timestamp

# Convert a Bayer image to LMS color space.
def bayer_to_lms(original_image: np.ndarray, 
                 camera: Literal["IMX219", "standard"]="IMX219",
                 path_to_spectral_sensitivities: str="", 
                 visualize_results: bool=False,
                 matlab_engine: object | None=None
                ) -> tuple[object, np.ndarray] | np.ndarray:  
    # We need a Psychtoobox function to complete this (sadge)
    # namely  WlsToS 
    """Prototype for mapping a raw Bayer image into LMS cone space.

    The current implementation performs only the setup stages of that
    pipeline. It optionally starts MATLAB, loads the camera spectral
    sensitivity table, converts the wavelength axis into Psychtoolbox's
    sampling format, and asks MATLAB for human cone sensitivities. The final
    numerical image projection has not been completed yet, so the function
    currently returns ``None`` after those preparations.

    Args:
        original_image: Raw Bayer image that will eventually be converted.
        camera: Camera model label reserved for the full conversion
            pipeline.
        path_to_spectral_sensitivities: Path to a ``.mat`` or spreadsheet
            file containing camera spectral sensitivity data.
        visualize_results: Reserved for future visualization of the LMS
            output.
        matlab_engine: Optional existing MATLAB engine session. If omitted,
            one is started and the ``lightLoggerAnalysis`` project is
            activated.

    Returns:
        Currently ``None`` because the Bayer-to-LMS projection is not yet
        implemented.
    """
    if(matlab_engine is None):
        import matlab.engine
        matlab_engine = matlab.engine.start_matlab()
        matlab_engine.tbUseProject('lightLoggerAnalysis', nargout=0)

    # First, let's make a copy of the original image
    modified_image: np.ndarray = original_image.copy() 

    # Load in the dataframe and then convert to numpy and not evil pandas (because i am less fluent in it ;-;)
    table: np.ndarray | None = None
    if(path_to_spectral_sensitivities.endswith(".mat")):
        table = pd.DataFrame(mat73.loadmat(path_to_spectral_sensitivities)["T"]).to_numpy()
    else:
        table = pd.read_excel(path_to_spectral_sensitivities).to_numpy() 

    # Extract the wavelengths from the table 
    wavelengths: np.ndarray = table[:, 0]
    rgb_values: np.ndarray = table[:, (-3, -2, -1)]

    # Convert wavelengths to sampling format
    samples: np.ndarray = np.array(matlab_engine.WlsToS(matlab.double(wavelengths), nargout=1), dtype=np.float64)
    
    # Get the sensitivities for the foveal cone classes
    field_size_degrees: int = 30
    observer_age_in_years: int = 30
    pupil_diameter_mm: int = 2
    t_receptors: np.ndarray = np.array(matlab_engine.GetHumanPhotoreceptorSS(matlab.double(samples),
                                                                    {'LConeTabulatedAbsorbance2Deg', 'MConeTabulatedAbsorbance2Deg','SConeTabulatedAbsorbance2Deg'},
                                                                    *[matlab.double(item) for item in (field_size_degrees, observer_age_in_years, pupil_diameter_mm)], [], [], [], [], 
                                                                    nargout=1
                                                                   ), dtype=np.float64)

    #Create the spectrum implied by the rgb camera weights, and then project
    # % that on the receptors

    # Splice the RGB pixels from the image into another matrix  [nPixels, [R, G, B] ]

    # Multiply the result below 
   #  cone_vec: np.ndarray = np.transpose(( t_receptors * np.transpose((rgbVec @ rgb_values)) ))

    # Then put them back in their place

    """
    % Convert RGB --> LMS contrast relative to background
    background_RGB = mean(rgbSignal, 1);
    modulation_RGB = rgbSignal - background_RGB;
    modulation_LMS = cameraToCones(modulation_RGB, options.camera);
    background_LMS = cameraToCones(background_RGB, options.camera);
    
    lmsSignal = modulation_LMS ./ background_LMS;
    
    % Select a post-receptoral channel
    switch options.postreceptoralChannel
        case {'LM'}
            signal = (lmsSignal(:,1)+lmsSignal(:,2))/2;
        case {'L-M'}
            signal = (lmsSignal(:,1)-lmsSignal(:,2));
        case {'S'}
            signal = ((lmsSignal(:,3)-lmsSignal(:,1))+lmsSignal(:,2))/2;
    end
    """


    return 

# Convert an RGB image to LMS color space.
def rgb_to_lms(original_image: np.ndarray, visualize_results: bool=False) -> tuple[object, np.ndarray] | np.ndarray:


    """Placeholder for converting an RGB image into LMS space.

    Args:
        original_image: Debayered RGB image to convert.
        visualize_results: Reserved for future visualization hooks.

    Returns:
        Currently ``None`` because the conversion has not been implemented.
    """
    return 


# Calculate per-color statistics used to derive color weights.
def calculate_color_weights(sorted_calibration_measurements: dict, visualize_results: bool=False) -> np.ndarray:
    # Let's generate the bayer pattern for a 480, 640 frame 
    """Measure raw Bayer-channel means from calibration recordings.

    Despite the historical name, this function does not normalize the
    outputs into multiplicative weights. Instead, it traverses the
    ``contrast_gamma`` calibration structure, averages a selected subset of
    repeated world-camera recordings for each contrast/frequency condition,
    extracts a square ROI centered in the frame, and computes the temporal
    mean intensity of the ROI separately for the Bayer ``R``, ``G``, and
    ``B`` pixel classes.

    Args:
        sorted_calibration_measurements: Nested calibration structure whose
            inner elements contain world-camera frame stacks at
            ``measurement['W']['v']``.
        visualize_results: When ``True``, plot the ROI time-series and the
            per-channel temporal means for each condition.

    Returns:
        Array of shape ``(n_contrast_levels, n_frequencies, 3)`` containing
        the raw temporal means for ``R``, ``G``, and ``B``.
    """
    bayer_pattern: np.ndarray = generate_RGB_mask(np.zeros((480, 640), dtype=np.uint8))
    R_pixel_locations: set[tuple] = set([(y, x) for (y, x) in zip(*np.where(bayer_pattern == 'R')) ])
    G_pixel_locations: set[tuple] = set([(y, x) for (y, x) in zip(*np.where(bayer_pattern == 'G')) ])
    B_pixel_locations: set[tuple] = set([(y, x) for (y, x) in zip(*np.where(bayer_pattern == 'B')) ])

    # Let's splice out only contrast gamma NDF 0 
    contrast_gamma_NDF0: list = sorted_calibration_measurements["contrast_gamma"][0]
    
    # Then, we will iterate over the contrast levels
    RGB_weights: np.ndarray | None = None
        
    num_contrast_levels: int = len(contrast_gamma_NDF0)
    for contrast_idx in range(num_contrast_levels):
        # Then, we will extract just the first frequency (there is only 1)
        num_frequencies: int = len(contrast_gamma_NDF0[contrast_idx])
        for frequency_idx in range(num_frequencies):
            frequency_measurement = contrast_gamma_NDF0[contrast_idx][frequency_idx]

            # Then, we will go over the 3 measurements 
            avg_world_camera_v: None | np.ndarray = None
            
            # Find the min length of the measurements, because they may not all be the same length
            min_world_v_length: float = float("inf")
            num_measurements: int = len(frequency_measurement)
            for measurement_idx in range(num_measurements):
                measurement = frequency_measurement[measurement_idx][0]
                
                # Next, let's take just the world camera V values 
                world_camera_v = measurement['W']['v']
                min_world_v_length = min(min_world_v_length, len(world_camera_v))

            # TODO: In a previous measurement, a measurement was 
            #       weird, so I am just using a single out of the 3 measurements 
            #       as this weird measurement messed with the averages 
            measurements_to_consider: tuple[int] = (1, 2) # exclusive range
            start, end = measurements_to_consider
            for measurement_idx in range(start, end):
                measurement = frequency_measurement[measurement_idx][0]
                
                # Next, let's take just the world camera V values 
                world_camera_v = measurement['W']['v']

                if(avg_world_camera_v is None):
                    avg_world_camera_v = world_camera_v[:min_world_v_length, :, :].astype(np.float64)
                else:
                    avg_world_camera_v += world_camera_v[:min_world_v_length, :, :].astype(np.float64)

            avg_world_camera_v /= (end - start)

            # Next, let's splice out the target region 
            [midpt_y, midpt_x] = np.array(avg_world_camera_v.shape[1:]) // 2

            # Let's record the ROI coords wrt to entire frame 
            roi_frame_coords = [ (midpt_y + dy, midpt_x + dx)
                                for dy in range(-20, 20)
                                for dx in range(-20, 20)
                                ]
            
            roi_R_pixels = np.array([coord for coord in roi_frame_coords 
                            if coord in R_pixel_locations
                        ])


            roi_B_pixels = np.array([coord for coord in roi_frame_coords 
                            if coord in B_pixel_locations
                        ])

            roi_G_pixels = np.array([coord for coord in roi_frame_coords 
                            if coord in G_pixel_locations
                        ])

            # Now, we calculate the temporal means 
            # for each of RGB 
            temporal_means: list = []
            for means_idx, (colorname, pixels) in enumerate(zip("RGB", (roi_R_pixels, roi_G_pixels, roi_B_pixels))):
                rows: np.ndarray = pixels[:, 0]
                cols: np.ndarray = pixels[:, 1]

                roi_color_intensity = np.mean(avg_world_camera_v[:, rows, cols], axis=1) 

                roi_color_temporal_mean = float(np.mean(roi_color_intensity))
                temporal_means.append((colorname, roi_color_intensity, roi_color_temporal_mean))

            # Save the weights for this combination of contrast + frequency 
            if(RGB_weights is None):
                RGB_weights = np.zeros((num_contrast_levels, num_frequencies, 3), dtype=np.float64)
            
            RGB_weights[contrast_idx][frequency_idx][:] = [m for (c, v, m) in temporal_means]


            # If we do not want to visualize, just continue
            if(visualize_results is False):
                continue

            # Now, plot them over time for this measurement
            fig, axes = plt.subplots(1, 2, figsize=(12, 6))
            ax_ts, ax_tm = axes  # time-series, temporal-mean

            frame_numbers: np.ndarray = np.arange(min_world_v_length)
            for (colorname, spatial_mean, temporal_mean) in temporal_means:
                ax_ts.plot(
                    frame_numbers,
                    spatial_mean,
                    color=colorname.lower(),
                    linewidth=2,
                    label=f"{colorname} ROI"
                )

            # ---- Left: time-series plot ----
            ax_ts.set_title(f"ContrastIdx: {contrast_idx} | ROI Pixel Intensities by Frame Number", fontsize=14)
            ax_ts.set_xlabel("Frame Number", fontsize=12)
            ax_ts.set_ylabel("Avg Intensity", fontsize=12)
            ax_ts.set_ylim(0, 255)
            ax_ts.set_xlim(0, min(100, min_world_v_length - 1))
            ax_ts.legend()
            ax_ts.grid(alpha=0.3)

            # ---- Right: temporal mean per channel ----
            x = np.arange(len(temporal_means))

            # make bars match RGB colors
            heights = [m for (c, v, m) in temporal_means]
            labels  = [c for (c, v, m) in temporal_means]
            bar_colors = [c.lower() for c in labels]

            bars = ax_tm.bar(x,
                            heights,
                            color=bar_colors,
                            edgecolor="black",
                            linewidth=1.2
                            )

            ax_tm.set_xticks(x)
            ax_tm.set_xticklabels(labels)

            ax_tm.set_title(f"ContrastIdx: {contrast_idx} | Temporal Mean (ROI)", fontsize=14)
            ax_tm.set_xlabel("Channel", fontsize=12)
            ax_tm.set_ylabel("Temporal Mean Intensity", fontsize=12)
            ax_tm.set_xticks(x)
            ax_tm.set_xticklabels([c.upper() for c in bar_colors])
            ax_tm.set_ylim(0, 255)
            ax_tm.grid(alpha=0.3, axis="y")

            # Optional: annotate bar values
            for xi, val in zip(x, heights):
                ax_tm.text(xi, val + 3, f"{val:.1f}", ha="center", va="bottom", fontsize=10)


            fig.tight_layout()
            plt.show()
            plt.close(fig)

    return RGB_weights

"""
Calculate the per-color weights to apply to each color in order to equalize them
to the R channel, but for a SINGLE measurement.

Expected `measurement` shape/format (same as your inner-loop usage):
    measurement['W']['v'] is a numpy array with shape (T, H, W)
"""

def calculate_color_weights_single_measurement(measurement: dict,
                                               visualize_results: bool = False,
                                               roi_half_size: int = 20 
                                               ) -> np.ndarray:
    # Generate the Bayer pattern for a 480x640 frame
    """Compute raw ROI means for one world-camera measurement.

    The function selects a square ROI around the frame center, partitions
    those ROI pixels by their Bayer color class, computes a per-frame mean
    trace for each class, and then collapses each trace to a single temporal
    mean. As with ``calculate_color_weights``, the return value is the raw
    ``[R, G, B]`` mean vector rather than a normalized set of gains.

    Args:
        measurement: Measurement dictionary containing
            ``measurement['W']['v']`` with shape ``(time, height, width)``.
        visualize_results: When ``True``, display the ROI time-series and
            temporal mean summary plots.
        roi_half_size: Half-width of the square ROI in pixels.

    Returns:
        Length-3 ``float64`` vector containing the ROI temporal means for
        the Bayer ``R``, ``G``, and ``B`` samples.
    """
    bayer_pattern: np.ndarray = generate_RGB_mask(np.zeros((480, 640), dtype=np.uint8))

    R_pixel_locations: set[tuple[int, int]] = set(zip(*np.where(bayer_pattern == "R")))
    G_pixel_locations: set[tuple[int, int]] = set(zip(*np.where(bayer_pattern == "G")))
    B_pixel_locations: set[tuple[int, int]] = set(zip(*np.where(bayer_pattern == "B")))

    # Extract world camera V values
    world_camera_v: np.ndarray = measurement["W"]["v"]

    # We'll treat this as the averaged signal 
    avg_world_camera_v: np.ndarray = world_camera_v.astype(np.float64)
    min_world_v_length: int = avg_world_camera_v.shape[0]

    # Splice out the target region (center ROI)
    midpt_y, midpt_x = np.array(avg_world_camera_v.shape[1:]) // 2

    roi_frame_coords: list[tuple] = [(midpt_y + dy, midpt_x + dx)
                                    for dy in range(-roi_half_size, roi_half_size)
                                    for dx in range(-roi_half_size, roi_half_size)
                                    ]

    roi_R_pixels: np.ndarray = np.array([coord for coord in roi_frame_coords if coord in R_pixel_locations])
    roi_G_pixels: np.ndarray = np.array([coord for coord in roi_frame_coords if coord in G_pixel_locations])
    roi_B_pixels: np.ndarray = np.array([coord for coord in roi_frame_coords if coord in B_pixel_locations])

    # Compute per-frame ROI mean (time-series) + temporal mean for each channel
    temporal_means: list[tuple[str, np.ndarray, float]] = []
    for colorname, pixels in zip("RGB", (roi_R_pixels, roi_G_pixels, roi_B_pixels)):
        rows: np.ndarray = pixels[:, 0]
        cols: np.ndarray = pixels[:, 1]

        # Per-frame mean across all ROI pixels in this channel -> shape (T,)
        roi_mean_by_frame: np.ndarray = np.mean(avg_world_camera_v[:, rows, cols], axis=1)
        roi_temporal_mean: float = float(np.mean(roi_mean_by_frame))

        temporal_means.append((colorname, roi_mean_by_frame, roi_temporal_mean))

    # Weights output: same idea as your RGB_weights[..., :] but just a single (3,) vector
    rgb_temporal_means: np.ndarray = np.array([m for (c, v, m) in temporal_means], dtype=np.float64)  # (3,)

    # If your intent is "weights to equalize to R", you typically want:
    #   wR = 1
    #   wG = meanR / meanG
    #   wB = meanR / meanB
    # But your original function returns raw per-channel means, so we keep that EXACT behavior.
    RGB_weights: np.ndarray = rgb_temporal_means

    if(visualize_results is True):
        fig, axes = plt.subplots(1, 2, figsize=(12, 6))
        ax_ts, ax_tm = axes

        frame_numbers = np.arange(min_world_v_length)

        # Left: time-series
        for (colorname, series, tmean) in temporal_means:
            ax_ts.plot(
                frame_numbers,
                series,
                color=colorname.lower(),
                linewidth=2,
                label=f"{colorname} ROI",
            )

        ax_ts.set_title("ROI Pixel Intensities by Frame Number", fontsize=14)
        ax_ts.set_xlabel("Frame Number", fontsize=12)
        ax_ts.set_ylabel("Avg Intensity", fontsize=12)
        ax_ts.set_ylim(0, 255)
        ax_ts.set_xlim(0, min(100, min_world_v_length - 1))
        ax_ts.legend()
        ax_ts.grid(alpha=0.3)

        # Right: temporal mean bars
        x = np.arange(3)
        heights = [m for (c, v, m) in temporal_means]
        labels = [c for (c, v, m) in temporal_means]
        bar_colors = [c.lower() for c in labels]

        ax_tm.bar(x, heights, color=bar_colors, edgecolor="black", linewidth=1.2)
        ax_tm.set_title("Temporal Mean (ROI)", fontsize=14)
        ax_tm.set_xlabel("Channel", fontsize=12)
        ax_tm.set_ylabel("Temporal Mean Intensity", fontsize=12)
        ax_tm.set_xticks(x)
        ax_tm.set_xticklabels(labels)
        ax_tm.set_ylim(0, 255)
        ax_tm.grid(alpha=0.3, axis="y")

        for xi, val in zip(x, heights):
            ax_tm.text(xi, val + 3, f"{val:.1f}", ha="center", va="bottom", fontsize=10)

        fig.tight_layout()
        plt.show()
        plt.close(fig)

    return RGB_weights

# Given a recording path, return all frame timestamps.
def world_timestamps_from_chunks(raw_chunks_path: str,
                                 convert_to_seconds: bool=True,
                                 verbose: bool=False,
                                 fill_missing_frames: bool=True
                                ) -> np.ndarray:
    """Return world-camera timestamps in frame order.

    For raw chunks, the default output has one timestamp per frame in the
    gap-filled video. Recorded frames keep their original timestamps.

    Args:
        raw_chunks_path: Directory containing config.pkl and world metadata chunks.
        convert_to_seconds: Return seconds if True or nanoseconds if False.
        verbose: Whether to display chunk-loading progress.
        fill_missing_frames: If True, use the video writer's frame distribution
            to locate gaps within and between chunks. Linearly interpolate each
            missing timestamp between the surrounding recorded frames. If False,
            return only timestamps of recorded frames.

    Returns:
        One-dimensional NumPy array of world-frame timestamps.
    """
    return world_metadata_from_chunks(
        raw_chunks_path,
        convert_to_seconds=convert_to_seconds,
        verbose=verbose,
        fill_missing_frames=fill_missing_frames,
    )["timestamp"].to_numpy()


def generate_real_dummy_frame_distribution(path_to_video: str) -> np.ndarray:
    """Identify the real and missing frames in a chunked world recording.

    The returned array describes the frame sequence that a constant-frame-rate video needs in order
    to preserve the timing of the captured world frames. Every captured frame is represented by
    ``True``. Timestamp gaps large enough to imply dropped frames insert one or more ``False``
    entries before the next captured frame.

    Args:
        path_to_video: Recording directory containing ``config.pkl`` and the world metadata chunks.

    Returns:
        One-dimensional Boolean array where ``True`` denotes a captured frame and ``False`` denotes
        a dummy frame needed to fill a timestamp gap.
    """
    # Accept either the GKA recording directory itself or its parent activity directory.
    gka_path: str = os.path.join(path_to_video, "GKA")
    if(not os.path.exists(os.path.join(path_to_video, "config.pkl")) and os.path.isdir(gka_path)):
        path_to_video = gka_path

    # Read the nominal frame rate from the recording config, or use the standard 120 FPS fallback when it is unavailable.
    config_filepath: str = os.path.join(path_to_video, "config.pkl")
    if(os.path.exists(config_filepath)):
        with open(config_filepath, "rb") as config_file:
            config_data: dict = dill.load(config_file)
        recording_fps: float = config_data["sensors"]["W"]["sensor_mode"]["fps"]
    else:
        warnings.warn(f"Config filepath does not exist: {config_filepath}. Assuming world-camera FPS is {WORLD_CAM_FPS}.", RuntimeWarning)
        recording_fps = WORLD_CAM_FPS

    assert recording_fps > 0, f"World camera FPS must be positive. Got: {recording_fps}"
    frame_period_seconds: float = 1 / recording_fps

    # Natural sorting keeps the timestamps in recording order when chunk numbers reach multiple digits.
    metadata_paths: list[str] = natsorted([os.path.join(path_to_video, filename) for filename in os.listdir(path_to_video) if filename.startswith("world") and "metadata" in filename])
    assert len(metadata_paths) > 0, f"0 world metadata chunks found @ {path_to_video}"

    # Load only the timestamp column from each nonempty chunk. The source timestamps are nanoseconds, so convert them to seconds to match the writer's original calculation.
    timestamp_chunks: list[np.ndarray] = []
    for metadata_path in metadata_paths:
        metadata: np.ndarray = np.load(metadata_path, mmap_mode="r")
        assert metadata.ndim == 2 and metadata.shape[1] > 0, f"World metadata must be a 2D array with a timestamp column. Path: {metadata_path}, shape: {metadata.shape}"
        if len(metadata) > 0:
            timestamp_chunks.append(np.asarray(metadata[:, 0], dtype=np.float64) / (10 ** 9)) # convert to seconds

    # An empty recording has no real or dummy frames to describe.
    if len(timestamp_chunks) == 0:
        return np.empty(0, dtype=bool)

    # Concatenating the timestamps lets the loop detect gaps both within chunks and across chunk boundaries.
    timestamps: np.ndarray = np.concatenate(timestamp_chunks)

    # Build the writing plan in timestamp order. False entries are inserted before the real frame whose timestamp revealed the gap.
    frame_distribution: list[bool] = []
    previous_timestamp: float | None = None
    for timestamp in timestamps:
        if previous_timestamp is not None:
            # Work out how many nominal frame periods fit between the two captured frames. Subtract one because the current timestamp belongs to a real frame that is appended below.
            time_between_frames: float = timestamp - previous_timestamp
            assert time_between_frames >= 0, f"World frame timestamps must be nondecreasing. Previous: {previous_timestamp}, current: {timestamp}"
            missing_frame_count: int = max(0, int((time_between_frames / frame_period_seconds) - 1))

            if missing_frame_count > 5 * recording_fps:
                warnings.warn(f"Missed {missing_frame_count} frames between world frames. This may be unnaturally large")

            # Every missing frame becomes a False entry immediately before the next real frame.
            frame_distribution.extend([False] * missing_frame_count)

        # Every timestamp came from captured metadata, so it always contributes one real frame.
        frame_distribution.append(True)
        previous_timestamp = timestamp

    return np.array(frame_distribution, dtype=bool)

def world_frame_to_visual_angle(world_frame: np.ndarray, matlab_engine: object | None=None) -> np.ndarray:
    """Map each raw world-camera pixel to azimuth and elevation in degrees.

    The frame values are not used; its spatial dimensions define the pixel
    coordinates evaluated with the calibrated fisheye model. The returned
    array has shape ``(rows, columns, 2)``, where the final axis contains
    ``[azimuth_degrees, elevation_degrees]`` for the corresponding input
    pixel.

    Args:
        world_frame: Raw Bayer ``(rows, columns)`` or spatially equivalent
            ``(rows, columns, channels)`` world-camera frame.
        matlab_engine: Optional running MATLAB Engine session. If omitted, the function starts its
            own session.

    Returns:
        A float64 array with shape ``(rows, columns, 2)`` containing the
        calibrated visual-angle coordinate at every spatial pixel.
    """
    # The calibration applies only to full-size raw world-camera coordinates.
    world_frame = np.asarray(world_frame)
    if(world_frame.ndim not in (2, 3)):
        raise ValueError(f"world_frame must have shape (rows, columns) or (rows, columns, channels). Got {world_frame.shape}.")

    rows: int = int(world_frame.shape[0])
    columns: int = int(world_frame.shape[1])
    expected_shape: tuple[int, int] = (480, 640)
    if((rows, columns) != expected_shape):
        raise ValueError(f"world_frame spatial shape must match the calibrated raw camera shape {expected_shape}. Got {(rows, columns)}.")

    # Match MATLAB's one-based [x, y] image coordinates at every pixel center.
    x_coordinates: np.ndarray | None = None
    y_coordinates: np.ndarray | None = None
    x_coordinates, y_coordinates = np.meshgrid(np.arange(1, columns + 1, dtype=np.float64), np.arange(1, rows + 1, dtype=np.float64))
    sensor_points: np.ndarray = np.column_stack((x_coordinates.reshape(-1), y_coordinates.reshape(-1)))

    # Resolve and validate the MATLAB function and calibration paths before starting MATLAB.
    project_root: pathlib.Path = pathlib.Path(__file__).resolve().parents[3]
    intrinsics_path: pathlib.Path = project_root / "derived" / "arducamB0392cameraIntrinsics.mat"
    if(not intrinsics_path.is_file()):
        raise FileNotFoundError(f"World-camera intrinsics calibration does not exist: {intrinsics_path}")

    # Load the calibrated fisheye object and call the shared MATLAB conversion.
    need_to_initialize_engine: bool = matlab_engine is None
    if(need_to_initialize_engine):
        import matlab.engine as matlab_engine_module
        matlab_engine = matlab_engine_module.start_matlab()
        matlab_engine.tbUseProject('lightLoggerAnalysis', nargout=0)

    # Generate the visual field points.
    try:
        calibration_data: dict = matlab_engine.load(os.fspath(intrinsics_path), "arducamB0392cameraIntrinsics", nargout=1)
        calibration_results: object = calibration_data["arducamB0392cameraIntrinsics"]["results"]
        fisheye_intrinsics: object = matlab_engine.getfield(calibration_results, "Intrinsics", nargout=1)
        visual_field_points: object = matlab_engine.anglesFromIntrinsics(matlab.double(sensor_points.tolist()), fisheye_intrinsics, nargout=1)
    finally:
        if(need_to_initialize_engine):
            matlab_engine.quit()

    # Reshape so they are the same shape as the world frame
    return np.asarray(visual_field_points, dtype=np.float64).reshape(rows, columns, 2)

def world_frame_visual_angle_to_steradians(world_frame_visual_angle: np.ndarray) -> np.ndarray:
    """Convert a visual-angle coordinate image into steradians per pixel.

    Args:
        world_frame_visual_angle: Float array shaped ``(rows, columns, 2)``.
            The final axis must contain ``[azimuth_degrees,
            elevation_degrees]`` as returned by
            :func:`world_frame_to_visual_angle`.

    Returns:
        A float64 array shaped ``(rows, columns)`` containing the local solid
        angle subtended by each spatial pixel in steradians.

    Notes:
        The input gives angular coordinates at pixel centers rather than
        pixel corners. Solid angle is therefore evaluated from finite
        differences of the corresponding unit-direction field. Summing the
        result approximates the full calibrated camera field of view.
    """
    # Validate the azimuth/elevation image before calculating spatial derivatives.
    visual_angle: np.ndarray = np.asarray(world_frame_visual_angle, dtype=np.float64)
    if(visual_angle.ndim != 3 or visual_angle.shape[2] != 2):
        raise ValueError(f"world_frame_visual_angle must have shape (rows, columns, 2). Got {visual_angle.shape}.")

    # Convert each azimuth/elevation coordinate into its 3-D unit viewing direction.
    azimuth: np.ndarray = np.deg2rad(visual_angle[:, :, 0])
    elevation: np.ndarray = np.deg2rad(visual_angle[:, :, 1])
    cos_elevation: np.ndarray = np.cos(elevation)
    unit_directions: np.ndarray = np.stack((cos_elevation * np.sin(azimuth), -np.sin(elevation), cos_elevation * np.cos(azimuth)), axis=-1)

    # The cross product of the row and column direction derivatives is the local spherical-area Jacobian.
    edge_order: int = 2 if visual_angle.shape[0] >= 3 and visual_angle.shape[1] >= 3 else 1
    direction_change_per_row: np.ndarray = np.gradient(unit_directions, axis=0, edge_order=edge_order)
    direction_change_per_column: np.ndarray = np.gradient(unit_directions, axis=1, edge_order=edge_order)
    steradians_per_pixel: np.ndarray = np.linalg.norm(np.cross(direction_change_per_column, direction_change_per_row), axis=-1)

    return steradians_per_pixel


def world_camera_field_of_view_steradians(matlab_engine: object | None=None) -> float:
    """Calculate the calibrated world camera's total field of view in steradians.

    This independently integrates the fisheye model over the rectangular
    sensor boundary. It does not use the per-pixel visual-angle or steradian
    maps, so it can validate their summed solid angle.

    Args:
        matlab_engine: Optional caller-owned MATLAB engine to reuse.

    Returns:
        Total calibrated camera field of view in steradians.
    """
    project_root: pathlib.Path = pathlib.Path(__file__).resolve().parents[3]
    intrinsics_path: pathlib.Path = project_root / "derived" / "arducamB0392cameraIntrinsics.mat"
    if(not intrinsics_path.is_file()):
        raise FileNotFoundError(f"World-camera intrinsics calibration does not exist: {intrinsics_path}")

    need_to_initialize_engine: bool = matlab_engine is None
    if(need_to_initialize_engine):
        import matlab.engine as matlab_engine_module
        matlab_engine = matlab_engine_module.start_matlab()
        matlab_engine.tbUseProject('lightLoggerAnalysis', nargout=0)

    try:
        calibration_data: dict = matlab_engine.load(os.fspath(intrinsics_path), "arducamB0392cameraIntrinsics", nargout=1)
        calibration_results: object = calibration_data["arducamB0392cameraIntrinsics"]["results"]
        fisheye_intrinsics: object = matlab_engine.getfield(calibration_results, "Intrinsics", nargout=1)
        solid_angle: object = matlab_engine.calculateFisheyeSolidAngle(fisheye_intrinsics, nargout=1)
    finally:
        if(need_to_initialize_engine):
            matlab_engine.quit()

    return float(solid_angle)


# Given a recording directory, HDF5 file, or dictionary, return all frame metadata.
def world_metadata_from_chunks(recording_source: str | dict[str, np.ndarray | float],
                                 convert_to_seconds: bool=True,
                                 verbose: bool=False,
                                 fill_missing_frames: bool=True
                                ) -> pd.DataFrame:
    """Assemble world timestamps and AGC settings from chunks or saved data.

    For a raw directory, concatenate nonempty chunks in natural filename
    order. When filling gaps, use the same real and dummy frame positions as
    the video writer. Interpolate timestamps linearly by frame index between
    adjacent recorded frames, leaving all settings for inserted rows as NaN.
    Recorded rows retain their timestamps and camera settings.

    Dictionary and HDF5 inputs use their nominal frame period to timestamp
    inserted rows.

    Args:
        recording_source: Directory containing ``config.pkl`` and world
            metadata chunks, a path to a world ``.hdf5`` file written by
            ``sensors_utility``, or a dictionary requiring ``data``, ``metadata``, and ``fps``. Dictionary ``data`` is a frame-first NumPy array.
            Its ``metadata`` must be an (N, 4) legacy or (N, 6) modern NumPy
            matrix with timestamps in the first column. Both arrays must
            contain the same number of frames. All input timestamps are
            in nanoseconds. FPS is required in the dictionary's ``fps`` field,
            HDF5 ``metadata/fps`` dataset, or raw config's
            ``sensors["W"]["sensor_mode"]["fps"]`` field.
        convert_to_seconds: Whether to convert timestamps from nanoseconds
            since boot into seconds.
        verbose: Whether to show progress while loading the metadata chunks.
        fill_missing_frames: If True, insert rows for missing frames, including
            gaps within chunks and across chunk boundaries. If False, return
            only stored rows in their original order.

    Returns:
        ``pandas.DataFrame`` in frame order with a zero-based index and a
        timestamp column followed by legacy ``Again``, ``Dgain``, ``exposure``
        or the modern ``WORLD_AGC_METADATA_COLS`` camera settings.
    """
    # Each input case will produce the same frame-by-column metadata matrix.
    metadata: np.ndarray
    
    # Saved inputs have a known frame count for checking metadata alignment.
    frame_count: int | None = None
    
    if not isinstance(recording_source, (str, dict)):
        raise TypeError("Input must be a directory path, .hdf5 path, or dictionary.")
    
    # Expand paths once so both file and directory inputs accept "~".
    if isinstance(recording_source, str):
        recording_source = os.path.abspath(os.path.expanduser(recording_source))

    # If the input is a dictionary, it must have certain fields, 
    # data, metadata,
    if isinstance(recording_source, dict):
        # If we don't have the required fields, throw an error
        if not {"data", "metadata", "fps"}.issubset(recording_source):
            raise ValueError("Dictionary input requires data, metadata, and fps keys.")

        # Grab the FPS of the recording
        # and ensure that is valid
        recording_fps: float = float(recording_source["fps"])
        if not np.isfinite(recording_fps) or recording_fps <= 0:
            raise ValueError("recording_fps must be finite and positive.")
               
        
        # Check the data buffer so we can verify one metadata row per frame.
        data: np.ndarray = recording_source["data"]
        if not isinstance(data, np.ndarray) or data.ndim not in (3, 4):
            raise TypeError(
                "Dictionary data must be a NumPy array with shape "
                "(nframes, y, x) or (nframes, y, x, channel)."
            )
            
        # Recordings must contain at least one frame before we assemble metadata.
        if len(data) == 0:
            raise ValueError("Dictionary data must contain at least one frame.")

        # Take the metadata field directly; copy it before changing timestamps below.
        metadata = recording_source["metadata"]
        frame_count = len(data)

        # Metadata must be an numpy array 
        if not isinstance(metadata, np.ndarray):
            raise TypeError("Metadata must be a NumPy matrix.")

        # Metadata must be of the shape (nFrames, 4) or (nFrames, 6) depending on 
        # if old or new metadata column setup 
        if metadata.ndim != 2 or metadata.shape[1] not in (4, 6):
            raise ValueError("Metadata must have shape (nframes, 4) or (nframes, 6).")

        # Metadata must have the same number of entries as there are frames 
        if len(metadata) != frame_count:
            raise ValueError("Data and metadata must contain the same number of frames.")

        # make a copy of the metadata so we don't edit the original in the input dictionary 
        metadata = np.array(metadata, dtype=np.float64, copy=True)

        # Get how long each frame lasts in ns
        frame_period_ns: float = 1e9 / recording_fps

        # Allocate an array to store chunks of metadata that we will later 
        # flatten into a continuous matrix 
        metadata_parts: list[np.ndarray] = []

        # Append each recorded row, filling any timestamp gap before it.
        for frame_index in range(frame_count):
            # If we want to fill missing frames, 
            # we should skip the first frame
            if fill_missing_frames and frame_index > 0:
                # Find the current and previosu timestamps 
                current_timestamp: float = metadata[frame_index, 0]
                previous_timestamp: float = metadata[frame_index - 1, 0]

                # Get the gap between this current timestamp 
                gap_ns: float =  current_timestamp - previous_timestamp
                
                # Find the number of missing frames
                num_missing_frames: int = (
                    max(0, int(gap_ns // frame_period_ns) - 1)
                    if np.isfinite(gap_ns) else 0
                )

                # If there were missing frames, add the number of missing entries 
                # between the previous and the current timestamp before 
                # appending the current timestamp
                if num_missing_frames > 0:
                    # Insert expected timestamps while leaving camera settings unknown.
                    downtime_timestamps: np.ndarray = (
                        previous_timestamp
                        + frame_period_ns * np.arange(1, num_missing_frames + 1)
                    )
                    
                    downtime_metadata: np.ndarray = np.full(
                        (num_missing_frames, metadata.shape[1]), np.nan
                    )
                    
                    downtime_metadata[:, 0] = downtime_timestamps
                    metadata_parts.append(downtime_metadata)

            # Append the recorded row after any inserted downtime rows.
            metadata_parts.append(metadata[frame_index:frame_index + 1])

        # Concatenate the metadata back together into a 1 matrix
        metadata = np.concatenate(metadata_parts)

    # If the input is an HDF5 file, read the saved recording settings
    # and metadata without loading the image buffers.
    elif recording_source.endswith(".hdf5"):
        # First, we load in the hdf5 file that contains the recording data
        dataset_pointer: h5py.File
        with h5py.File(recording_source, "r") as dataset_pointer:
            
            # Grab the FPS of the recording and ensure that it is valid.
            # The empty tuple reads the scalar value stored in the dataset.
            fps_dataset: h5py.Dataset = dataset_pointer["metadata/fps"]
            recording_fps = float(fps_dataset[()])
            
            if not np.isfinite(recording_fps) or recording_fps <= 0:
                raise ValueError("recording_fps must be finite and positive.")

            # Check the frame dimensions so we can verify one metadata row per frame.
            # Inspecting the dataset shape does not load the image data into memory.
            frames_dataset: h5py.Dataset = dataset_pointer["data/frames"]
            if frames_dataset.ndim not in (3, 4):
                raise ValueError(
                    "HDF5 frames must have shape "
                    "(nframes, y, x) or (nframes, y, x, channel)."
                )

            # Ensure there are some frames in this dataset
            frame_count = frames_dataset.shape[0]
            if frame_count == 0:
                raise ValueError("HDF5 data/frames must contain at least one frame.")

            # Load the timestamp and camera settings columns in their expected order.
            analog_gain_key = "analogGain" if "agcSettings/analogGain" in dataset_pointer else "Again"
            digital_gain_key = "digitalGain" if "agcSettings/digitalGain" in dataset_pointer else "Dgain"
            columns: list[np.ndarray] = [
                dataset_pointer[f"agcSettings/{name}"][:]
                for name in ("timestamps", analog_gain_key, digital_gain_key, "exposure")
            ]

            # Each metadata column must have one entry per recorded frame.
            if any(column.ndim != 1 or len(column) != frame_count for column in columns):
                raise ValueError("HDF5 metadata fields must have one value per frame.")

            # Combine the columns into the same matrix layout as dictionary metadata.
            metadata = np.column_stack(columns)

        # Metadata must be an numpy array 
        if not isinstance(metadata, np.ndarray):
            raise TypeError("Metadata must be a NumPy matrix.")

        # Metadata must be of the shape (nFrames, 4) or (nFrames, 6) depending on 
        # if old or new metadata column setup 
        if metadata.ndim != 2 or metadata.shape[1] not in (4, 6):
            raise ValueError("Metadata must have shape (nframes, 4) or (nframes, 6).")

        # Metadata must have the same number of entries as there are frames 
        if len(metadata) != frame_count:
            raise ValueError("Data and metadata must contain the same number of frames.")

        # Make a floating-point copy so inserted downtime rows can contain NaNs. 
        metadata = np.array(metadata, dtype=np.float64, copy=True)

        # Get how long each frame lasts in ns
        frame_period_ns: float = 1e9 / recording_fps

        # Allocate an array to store chunks of metadata that we will later 
        # flatten into a continuous matrix 
        metadata_parts: list[np.ndarray] = []

        # Append each recorded row, filling any timestamp gap before it.
        for frame_index in range(frame_count):
            # If we want to fill missing frames, 
            # we should skip the first frame
            if fill_missing_frames and frame_index > 0:
                # Find the current and previosu timestamps 
                current_timestamp: float = metadata[frame_index, 0]
                previous_timestamp: float = metadata[frame_index - 1, 0]

                # Get the gap between this current timestamp 
                gap_ns: float =  current_timestamp - previous_timestamp
                
                # Find the number of missing frames
                num_missing_frames: int = (
                    max(0, int(gap_ns // frame_period_ns) - 1)
                    if np.isfinite(gap_ns) else 0
                )

                # If there were missing frames, add the number of missing entries 
                # between the previous and the current timestamp before 
                # appending the current timestamp
                if num_missing_frames > 0:
                    # Insert expected timestamps while leaving camera settings unknown.
                    downtime_timestamps: np.ndarray = (
                        previous_timestamp
                        + frame_period_ns * np.arange(1, num_missing_frames + 1)
                    )
                    
                    downtime_metadata: np.ndarray = np.full(
                        (num_missing_frames, metadata.shape[1]), np.nan
                    )
                    
                    downtime_metadata[:, 0] = downtime_timestamps
                    metadata_parts.append(downtime_metadata)

            # Append the recorded row after any inserted downtime rows.
            metadata_parts.append(metadata[frame_index:frame_index + 1])

        # Concatenate the metadata back together into one matrix.
        metadata = np.concatenate(metadata_parts)

    # For a raw directory, assemble the recorded rows before filling gaps.
    else:
        chunks_path: str = recording_source
        if(not os.path.isdir(chunks_path)):
            raise FileNotFoundError(f"Raw chunks path does not exist: {chunks_path}")

        # Raw recordings must provide their camera rate in config.pkl.
        config_filepath: str = os.path.join(chunks_path, "config.pkl")
        with open(config_filepath, "rb") as config_file:
            config_data: dict = dill.load(config_file)
        recording_fps = float(config_data["sensors"]["W"]["sensor_mode"]["fps"])
        if not np.isfinite(recording_fps) or recording_fps <= 0:
            raise ValueError("recording_fps must be finite and positive.")

        # First, let's find the world metadata chunks
        world_metadata_chunks: list[str] = natsorted([os.path.join(chunks_path, filename)
                                                      for filename in os.listdir(chunks_path)
                                                      if filename.startswith("world")
                                                      and "metadata" in filename
                                                     ]
                                                )
        assert len(world_metadata_chunks) > 0, f"0 world metadata chunks found @ {chunks_path}"

        # Assemble all captured frames, including any that follow an empty chunk.
        metadata_chunks: list[np.ndarray] = []
        chunk_paths: Iterable[str] = (
            tqdm(world_metadata_chunks, desc="Loading world metadata chunks")
            if verbose else world_metadata_chunks
        )
        for metadata_chunk_path in chunk_paths:
            world_metadata: np.ndarray = np.asarray(np.load(metadata_chunk_path), dtype=np.float64)
            if len(world_metadata) == 0:
                continue
            metadata_chunks.append(world_metadata)

        if not metadata_chunks:
            raise ValueError(f"No recorded world frames in {chunks_path}")
        metadata = np.vstack(metadata_chunks)

        if fill_missing_frames:
            # Match the video writer's dummy frames within and between chunks.
            real_and_dummy_frames: np.ndarray = generate_real_dummy_frame_distribution(chunks_path)

            # True marks a recorded frame and False marks a dummy frame.
            real_frames: np.ndarray = np.argwhere(real_and_dummy_frames)[:, 0]
            dummy_frames: np.ndarray = np.argwhere(~real_and_dummy_frames)[:, 0]

            if len(real_frames) != len(metadata):
                raise ValueError(f"Video frame distribution and recorded metadata disagree in {chunks_path}")

            # Copy captured rows intact. Only the timestamp is known for a missing frame.
            if len(dummy_frames) > 0:
                filled_metadata: np.ndarray = np.full((len(real_and_dummy_frames), metadata.shape[1]), np.nan)
                filled_metadata[real_frames] = metadata
                filled_metadata[dummy_frames, 0] = np.interp(dummy_frames, real_frames, metadata[:, 0])
                metadata = filled_metadata

    # All input cases now share the same metadata matrix layout.
    if not isinstance(metadata, np.ndarray):
        raise TypeError("Metadata must be a NumPy matrix.")
    if metadata.ndim != 2 or metadata.shape[1] not in (4, 6):
        raise ValueError("Metadata must have shape (nframes, 4) or (nframes, 6).")
    
    # Copy before converting timestamps so input arrays retain their original units.
    metadata = np.array(metadata, dtype=np.float64, copy=True)

    # Convert the completed timestamp column to seconds if requested.
    if convert_to_seconds:
        metadata[:, 0] /= 10 ** 9

    # Choose the settings column names from the legacy or modern metadata layout.
    # Both layouts put the timestamp in the first column.
    column_names: list[str] = (
        list(WORLD_AGC_METADATA_COLS)
        if metadata.shape[1] == 6
        else ["Again", "Dgain", "exposure"]
    )
    table: pd.DataFrame = pd.DataFrame(metadata, columns=["timestamp", *column_names])

    return table


def plot_world_camera_channels(
    path_to_chunks: str,
    ax: plt.Axes | None = None,
    verbose: bool = False,
) -> tuple[plt.Figure, plt.Axes]:
    """Plot raw Bayer R, G, B and whole-frame means over time and frame number.

    Args:
        path_to_chunks: Directory containing paired world data and metadata
            .npy chunks. Metadata column zero contains nanosecond timestamps.
        ax: Optional axis; otherwise create a standalone figure.

        verbose: Show progress while loading world chunks and averaging frames.

    Returns:
        Figure and primary time axis. The top axis shows zero-based stored
        frame numbers. No synthetic frames are inserted and no figure is shown.

    Raises:
        ValueError: No frames exist, shapes change, or metadata rows do not align.
        OSError: Chunk files cannot be read.
    """
    path_to_chunks = os.path.abspath(os.path.expanduser(path_to_chunks))
    metadata_paths = natsorted([
        os.path.join(path_to_chunks, name) for name in os.listdir(path_to_chunks)
        if name.startswith("world") and "_metadata" in name and name.endswith(".npy")
    ])
    means_buffer: list[np.ndarray] = []
    timestamp_buffer: list[np.ndarray] = []
    masks: list[np.ndarray] | None = None
    frame_shape: tuple[int, ...] | None = None

    for metadata_path in tqdm(metadata_paths, desc="Loading world chunks", disable=not verbose):
        metadata = np.load(metadata_path, mmap_mode="r")
        data_path = os.path.join(path_to_chunks, os.path.basename(metadata_path).replace("_metadata", ""))
        frames = np.load(data_path, mmap_mode="r")
        if frames.ndim != 3 or metadata.ndim != 2 or metadata.shape[1] < 1 or len(metadata) != len(frames):
            raise ValueError(f"World data and metadata shapes disagree: {metadata_path}")
        if len(frames) == 0:
            continue

        # Resolve the Bayer pixels once, then reuse them for every frame.
        if masks is None:
            frame_shape = frames.shape[1:]
            rgb_mask = generate_RGB_mask(frames[0], marker="num")
            masks = [rgb_mask == channel for channel in range(3)]
        if frames.shape[1:] != frame_shape:
            raise ValueError("World frame dimensions changed between chunks.")

        means = np.empty((len(frames), 4), dtype=float)
        for index, frame in enumerate(tqdm(frames, desc="Averaging world frames", disable=not verbose, leave=False)):
            for channel, mask in enumerate(masks):
                means[index, channel] = np.mean(frame[mask])
            means[index, 3] = np.mean(frame)

        means_buffer.append(means)
        timestamp_buffer.append(metadata[:, 0].astype(float) * 1e-9)

    if not means_buffer:
        raise ValueError(f"No nonempty world chunks found: {path_to_chunks}")
    means = np.concatenate(means_buffer)
    timestamps = np.concatenate(timestamp_buffer)

    if ax is None:
        figure, ax = plt.subplots(figsize=(12, 5), constrained_layout=True)
    else:
        figure = ax.figure

    for channel, (label, color) in enumerate(zip(
        ("R", "G", "B", "FrameMean"), ("red", "green", "blue", "black")
    )):
        ax.plot(timestamps, means[:, channel], color=color, label=label)

    ax.set_title("Raw world: channel means")
    ax.set_xlabel("time [s]")
    ax.set_ylabel("Mean Channel Value")
    ax.legend(loc="upper right")
    ax.grid(True, alpha=0.25)
    frame_timestamps = np.asarray(timestamps, dtype=float)
    if (frame_timestamps.ndim != 1 or frame_timestamps.size == 0
            or not np.all(np.isfinite(frame_timestamps)) or np.any(np.diff(frame_timestamps) <= 0)):
        raise ValueError("Frame frame_timestamps must be finite, nonempty, and increasing.")

    # Interpolate frame positions so dropped frames do not distort the time scale.
    frame_indices: np.ndarray = np.arange(len(frame_timestamps), dtype=float)
    if len(frame_timestamps) == 1:
        frame_timestamps = np.array([frame_timestamps[0], frame_timestamps[0] + 1])
        frame_indices = np.array([0., 1.])

    def interpolate(values: np.ndarray, source: np.ndarray, target: np.ndarray) -> np.ndarray:
        """Interpolate positions, extending the end slopes into plot margins."""
        result = np.interp(values, source, target)
        result = np.where(
            values < source[0],
            target[0] + (values - source[0]) * (target[1] - target[0]) / (source[1] - source[0]),
            result,
        )
        return np.where(
            values > source[-1],
            target[-1] + (values - source[-1]) * (target[-1] - target[-2]) / (source[-1] - source[-2]),
            result,
        )

    frame_axis = ax.secondary_xaxis(
        "top", functions=(
            lambda times: interpolate(times, frame_timestamps, frame_indices),
            lambda frames: interpolate(frames, frame_indices, frame_timestamps),
        ),
    )
    frame_axis.set_xlabel("Frame number")
    frame_axis.xaxis.set_major_locator(plt.MaxNLocator(nbins=6, integer=True))
    return figure, ax


def camera_scores_to_mean_luminance(camera_scores: np.ndarray) -> np.ndarray:
    """Estimate mean scene luminance in cd/m² from empirical illuminance."""
    return camera_scores_to_illuminance(camera_scores) / np.pi


def camera_scores_to_illuminance(camera_scores: np.ndarray) -> np.ndarray:
    """Estimate lux from paired camera scores and minispectrometer measurements.

    Use median lux in 0.1-decade score bins to reduce scatter, then interpolate
    in log space. Use the nearest bin median at the measured range boundaries
    and return NaN outside the measured range.

    Args:
        camera_scores: Array of analog gain times digital gain times exposure.

    Returns:
        One-dimensional illuminance array in lux, in flattened input order.
        Invalid scores and scores outside the measured range produce NaN.

    Raises:
        ValueError: The calibration contains no finite, positive score/lux pairs.
        OSError: The calibration file cannot be read.
        KeyError: A required calibration field is missing.
    """
    # Load paired camera gain-times-exposure scores and measured illuminance.
    calibration: dict[str, np.ndarray] = scipy.io.loadmat(
        _PROJECT_ROOT / "data" / "empircalAGCAndIlluminance.mat",
        simplify_cells=True,
    )["empiralAGC"]
    scores: np.ndarray = np.asarray(calibration["cameraScoreLinear"]).reshape(-1)
    lux: np.ndarray = np.asarray(calibration["msIlluminance"]).reshape(-1)

    # Logarithms require finite, positive values in both calibration channels.
    valid: np.ndarray = (
        np.isfinite(scores) & (scores > 0)
        & np.isfinite(lux) & (lux > 0)
    )
    if not valid.any():
        raise ValueError("No valid camera-score and illuminance pairs.")

    # Group scores into 0.1-decade bins and use medians to reduce scatter.
    log_scores: np.ndarray = np.log10(scores[valid])
    log_lux: np.ndarray = np.log10(lux[valid])
    bins: np.ndarray = np.floor(log_scores * 10)
    centers: list[float] = []
    medians: list[float] = []

    bin_id: np.floating
    for bin_id in np.unique(bins):
        members: np.ndarray = bins == bin_id
        centers.append(float(np.median(log_scores[members])))
        medians.append(float(np.median(log_lux[members])))

    # Preserve NaN for requests outside the measured calibration range.
    requested: np.ndarray = np.asarray(camera_scores, dtype=float).reshape(-1)
    result: np.ndarray = np.full(requested.shape, np.nan)
    measured: np.ndarray = (
        (requested >= scores[valid].min())
        & (requested <= scores[valid].max())
    )

    # Interpolate log illuminance, then convert back to lux. Near the measured
    # boundaries, np.interp uses the nearest bin median without extrapolating.
    result[measured] = 10 ** np.interp(
        np.log10(requested[measured]), centers, medians,
    )
    return result



def plot_world_camera_settings(
    world_metadata: pd.DataFrame,
    events: Iterable[dict] | None = None,
    ax: plt.Axes | None = None,
    time_origin: float | None = None,
    verbose: bool = False,
) -> tuple[plt.Figure, tuple[plt.Axes, plt.Axes]]:
    """Plot world-camera gain and exposure settings over time and frame number.

    The modern metadata layout plots the camera and AGC-requested analog
    gains, the camera digital gain, and both camera and AGC-requested
    exposures. The legacy ``Again``, ``Dgain``, and ``exposure`` layout is
    also supported. Gain traces use shades of blue on the left axis, while
    exposure traces use shades of orange on the right axis so the two axis
    color families never overlap. The bottom X axis shows elapsed seconds and
    the top X axis maps timestamps to zero-based metadata row numbers.

    Args:
        world_metadata: DataFrame returned by ``world_metadata_from_chunks``
            with timestamps converted to seconds (the default behavior).
        events: Iterable of dictionaries with either ``timestamp`` (absolute
            seconds, on the metadata clock) or ``frame_num`` (zero-based row).
            If both are supplied, timestamp takes precedence. Optional ``label``
            overrides the default one-based "event i" annotation. Markers use
            green/purple/red colors and are excluded from the settings legend.
        ax: Optional gain axis to draw on; otherwise create a larger figure.
            The caller controls layout when supplying an axis.
        time_origin: Seconds to subtract from timestamps. None uses the first
            finite timestamp; zero preserves the recording clock.

        verbose: Show tqdm progress bars for loading and plotting loops.

    Returns:
        The figure and a ``(gain_axis, exposure_axis)`` tuple.

    Raises:
        TypeError: If ``world_metadata`` is not a pandas DataFrame.
        ValueError: If the DataFrame is empty, has no finite timestamps, or
            does not contain either a complete modern or legacy metadata
            layout.
    """
    # Fail early with a clear message instead of allowing plotting or column
    # lookup errors to surface later in the function.
    if(not isinstance(world_metadata, pd.DataFrame)):
        raise TypeError("world_metadata must be a pandas DataFrame")
    if(world_metadata.empty):
        raise ValueError("world_metadata must contain at least one row")
    if("timestamp" not in world_metadata.columns):
        raise ValueError("world_metadata must contain a 'timestamp' column")

    # Recordings can use one of two metadata layouts. Modern recordings store
    # the settings applied by the camera alongside the settings requested by
    # the custom AGC. Legacy recordings store only one value per setting.
    modern_gain_columns: tuple[str, ...] = ("cameraAgain", "AGCAgain", "AGCDgain")
    modern_exposure_columns: tuple[str, ...] = ("cameraExposure", "AGCExposure")
    legacy_gain_columns: tuple[str, ...] = ("Again", "Dgain")
    legacy_exposure_columns: tuple[str, ...] = ("exposure",)

    # Select a complete layout rather than plotting a misleading partial set
    # of camera settings when one or more expected columns are absent.
    modern_columns: set[str] = set(modern_gain_columns + modern_exposure_columns)
    legacy_columns: set[str] = set(legacy_gain_columns + legacy_exposure_columns)
    available_columns: set[str] = set(world_metadata.columns)
    if(modern_columns.issubset(available_columns)):
        gain_columns = modern_gain_columns
        exposure_columns = modern_exposure_columns
    elif(legacy_columns.issubset(available_columns)):
        gain_columns = legacy_gain_columns
        exposure_columns = legacy_exposure_columns
    else:
        raise ValueError(
            "world_metadata must contain either the modern setting columns "
            f"{sorted(modern_columns)} or legacy setting columns {sorted(legacy_columns)}"
        )

    # world_metadata_from_chunks returns timestamps in seconds by default.
    # Subtract the first valid timestamp so the plot begins at zero while
    # retaining NaNs in their original positions.
    timestamps: np.ndarray = world_metadata["timestamp"].to_numpy(dtype=np.float64)
    finite_timestamps: np.ndarray = timestamps[np.isfinite(timestamps)]
    if(finite_timestamps.size == 0):
        raise ValueError("world_metadata must contain at least one finite timestamp")
    origin: float = finite_timestamps[0] if time_origin is None else time_origin
    elapsed_seconds: np.ndarray = timestamps - origin

    # Keep every gain trace in the blue family and every exposure trace in the
    # orange family. Shades distinguish related camera and AGC values, while
    # the separate families make the two Y axes visually unambiguous.
    gain_colors: dict[str, str] = {
        "cameraAgain": "#08519c",
        "AGCAgain": "#6baed6",
        "AGCDgain": "#08306b",
        "Again": "#2171b5",
        "Dgain": "#6baed6",
    }
    exposure_colors: dict[str, str] = {
        "cameraExposure": "#d94801",
        "AGCExposure": "#fd8d3c",
        "exposure": "#e6550d",
    }
    display_names: dict[str, str] = {
        "cameraAgain": "Camera AGain",
        "AGCAgain": "AGC AGain",
        "AGCDgain": "Camera DGain",
        "cameraExposure": "Camera exposure",
        "AGCExposure": "AGC exposure",
        "Again": "AGain",
        "Dgain": "DGain",
        "exposure": "Exposure",
    }

    # twinx shares the elapsed-time X axis while allowing exposure, whose
    # numeric range is much larger than gain, to retain its own Y scale.
    if ax is None:
        figure, gain_axis = plt.subplots(figsize=(16, 7))
    else:
        gain_axis = ax
        figure = ax.figure
    exposure_axis: plt.Axes = gain_axis.twinx()

    # Collect lines from both axes so they can appear in one combined legend.
    lines: list[Line2D] = []

    # Draw gain values against the left-hand scale.
    for column_name in tqdm(gain_columns, desc="Plotting gains", disable=not verbose):
        lines.extend(gain_axis.plot(
            elapsed_seconds,
            world_metadata[column_name].to_numpy(dtype=np.float64),
            color=gain_colors[column_name],
            linewidth=1.5,
            label=display_names[column_name],
        ))

    # Draw exposure values against the independent right-hand scale.
    for column_name in tqdm(exposure_columns, desc="Plotting exposures", disable=not verbose):
        lines.extend(exposure_axis.plot(
            elapsed_seconds,
            world_metadata[column_name].to_numpy(dtype=np.float64),
            color=exposure_colors[column_name],
            linewidth=1.5,
            label=display_names[column_name],
        ))

    # Match frame numbers to the actual timestamp spacing.
    frame_timestamps = np.asarray(elapsed_seconds, dtype=float)
    if (frame_timestamps.ndim != 1 or frame_timestamps.size == 0
            or not np.all(np.isfinite(frame_timestamps)) or np.any(np.diff(frame_timestamps) <= 0)):
        raise ValueError("Frame frame_timestamps must be finite, nonempty, and increasing.")

    # Interpolate frame positions so dropped frames do not distort the time scale.
    frame_indices: np.ndarray = np.arange(len(frame_timestamps), dtype=float)
    if len(frame_timestamps) == 1:
        frame_timestamps = np.array([frame_timestamps[0], frame_timestamps[0] + 1])
        frame_indices = np.array([0., 1.])

    def interpolate(values: np.ndarray, source: np.ndarray, target: np.ndarray) -> np.ndarray:
        """Interpolate positions, extending the end slopes into plot margins."""
        result = np.interp(values, source, target)
        result = np.where(
            values < source[0],
            target[0] + (values - source[0]) * (target[1] - target[0]) / (source[1] - source[0]),
            result,
        )
        return np.where(
            values > source[-1],
            target[-1] + (values - source[-1]) * (target[-1] - target[-2]) / (source[-1] - source[-2]),
            result,
        )

    frame_axis = gain_axis.secondary_xaxis(
        "top", functions=(
            lambda times: interpolate(times, frame_timestamps, frame_indices),
            lambda frames: interpolate(frames, frame_indices, frame_timestamps),
        ),
    )
    frame_axis.set_xlabel("Frame number")
    frame_axis.xaxis.set_major_locator(plt.MaxNLocator(nbins=6, integer=True))

    # Resolve events against the same metadata clock/physical-row coordinates.
    event_colors = ("#238b45", "#7a0177", "#cb181d", "#525252")
    for event_number, event in enumerate(tqdm(events if events is not None else (), desc="Plotting events", disable=not verbose), 1):
        if not isinstance(event, dict):
            raise TypeError(f"Event {event_number} must be a dict")
        if "timestamp" in event:
            event_x = float(event["timestamp"]) - origin
        elif "frame_num" in event:
            frame_num = float(event["frame_num"])
            if not np.isfinite(frame_num) or not frame_num.is_integer() or not 0 <= frame_num < len(timestamps):
                raise ValueError(f"Event {event_number} frame_num must be an in-range integer")
            event_x = elapsed_seconds[int(frame_num)]
        else:
            raise ValueError(f"Event {event_number} requires timestamp or frame_num")
        if not np.isfinite(event_x):
            raise ValueError(f"Event {event_number} must have a finite timestamp")
        color = event_colors[(event_number - 1) % len(event_colors)]
        gain_axis.axvline(event_x, color=color, linestyle="--", linewidth=1,
                         label="_nolegend_")
        gain_axis.annotate(
            str(event.get("label", f"event {event_number}")),
            xy=(event_x, 0.98 - 0.08 * ((event_number - 1) % 3)),
            xycoords=gain_axis.get_xaxis_transform(), xytext=(3, 0),
            textcoords="offset points", rotation=90, fontsize=8,
            color=color, va="top", ha="left",
        )

    # Match each Y axis's labels, ticks, and visible spine to its line family.
    # This reinforces which scale belongs to which group of traces.
    gain_axis.set_xlabel("time [s]")
    gain_axis.set_ylabel("Gain", color="#08306b")
    exposure_axis.set_ylabel("Exposure", color="#d94801")
    gain_axis.set_ylim(0, 11)
    exposure_axis.set_ylim(0, 10000)
    gain_axis.tick_params(axis="y", colors="#08306b")
    exposure_axis.tick_params(axis="y", colors="#d94801")
    gain_axis.spines["left"].set_color("#08306b")
    exposure_axis.spines["right"].set_color("#d94801")
    gain_axis.grid(True, alpha=0.25)
    gain_axis.margins(x=0)
    gain_axis.set_title("World camera settings")

    # Matplotlib otherwise creates one legend per axis, so explicitly pass all
    # lines to the left axis to produce a single complete legend.
    gain_axis.legend(lines, [line.get_label() for line in lines],
                     loc="upper right")
    if ax is None:
        figure.tight_layout()

    return figure, (gain_axis, exposure_axis)


def world_raw_frames_from_chunks(path_to_recording: str, 
                                 use_mean_frame: bool=False,
                                 verbose: bool = False
                                ) -> np.ndarray:
    """Load raw world-camera frames in natural chunk order.

    Args:
        path_to_recording: Directory containing world frame .npy chunks and their metadata.
        use_mean_frame: If True, return the spatial mean of each frame instead of the full frame.
        verbose: Whether to show a progress bar while reading chunks.

    Returns:
        An array shaped (frames, rows, cols), or a one-dimensional array of
        per-frame means when use_mean_frame is True.
    """
    frame_chunk_paths: list[str] = [os.path.join(path_to_recording, folder_name) for folder_name in natsorted(os.listdir(path_to_recording)) if folder_name.startswith("world") and not folder_name.endswith("metadata.npy")]
    assert len(frame_chunk_paths) > 0, f"No frame chunks found in {path_to_recording}"
    
    frames: list[np.ndarray] = []
    chunk_iterator: Iterable = range(len(frame_chunk_paths)) if verbose is False else tqdm(range(len(frame_chunk_paths)), desc="Processing chunks")
    for chunk_num in chunk_iterator:
        chunk_path: str = frame_chunk_paths[chunk_num]

        frame_chunk: np.ndarray = np.load(chunk_path)
        if(use_mean_frame is False):
            frames.extend(frame_chunk)
            continue 
        frames.extend(np.mean(frame_chunk, axis=(1, 2)))

    return np.array(frames)

def world_counts_to_radiance(
    image_or_video: np.ndarray,
    agc_settings: dict[str, float | np.ndarray],
    visualize_results: bool = False,
    radiance_agc_target: float = 127.0,
    camera_bit_depth: int = 8,
) -> None:
    """Convert corrected world-camera counts to absolute radiance units.

    Args:
        image_or_video (np.ndarray):
            Flat-fielded and color-corrected world-camera counts with shape
            ``(rows, cols)`` or ``(frames, rows, cols)``. The input is scaled in
            place.

        agc_settings (dict[str, float | np.ndarray]):
            Camera settings containing either the legacy keys ``exposure``,
            ``Again``, and ``Dgain`` or the modern keys ``cameraExposure``,
            ``cameraAgain``, and ``AGCDgain``. Values may be scalars or one-
            dimensional arrays containing one value per frame.

        radiance_agc_target (float):
            AGC target in sensor counts, default 127.

        camera_bit_depth (int):
            Bit depth defining the maximum sensor count, default 8.

        visualize_results (bool):
            When ``True``, display the counts before and after conversion.
            Visualization supports a single frame only.

    Returns:
        None. The supplied array is modified in place. When visualization is
        enabled, the before/after figure is displayed without returning it.

    Notes:
        Digital gain enters through the AGC target rather than direct
        multiplication of pixels. The camera score predicts mean integrated
        radiance through the log-polynomial calibration. Scalar settings
        broadcast to all frames; per-frame scales are reshaped for spatial
        broadcasting.
    """

    # Reserve the original image only when a comparison plot is requested.
    unmodified_image_or_video: np.ndarray | None = None
    if visualize_results is True:
        assert (
            image_or_video.ndim == 2
        ), "Radiance visualization only supports a single frame"

        # Preserve counts for the before/after figure before scaling them in place.
        unmodified_image_or_video = image_or_video.copy()

    # Accept both generations of world-camera metadata names.
    exposure: float | np.ndarray = (
        agc_settings["exposure"]
        if "exposure" in agc_settings
        else agc_settings["cameraExposure"]
    )

    # Accept either legacy or modern metadata naming for analog gain.
    analog_gain: float | np.ndarray = (
        agc_settings["Again"]
        if "Again" in agc_settings
        else agc_settings["cameraAgain"]
    )

    # Accept either legacy or modern metadata naming for digital gain.
    digital_gain: float | np.ndarray = (
        agc_settings["Dgain"] if "Dgain" in agc_settings else agc_settings["AGCDgain"]
    )

    # Match reconstructionPipeline.m: undo digital gain at the AGC target,
    # subtract dark signal, then invert the sensor response for each frame.
    set_point: np.ndarray = (
        radiance_agc_target / np.asarray(digital_gain, dtype=np.float64)
        - WORLD_DARK_SIGNAL
    )

    # Subtract the dark offset to obtain the usable sensor range.
    usable_count_range: float = (2**camera_bit_depth - 1) - WORLD_DARK_SIGNAL

    # Use the calibrated full-well exponent when inverting the AGC target.
    exponent: float = WORLD_FULL_WELL_CLIPPING_EXPONENT

    # Invert the sensor response at the dark-subtracted AGC target.
    linearized_set_point: np.ndarray = set_point / (
        1 - (set_point / usable_count_range) ** exponent
    ) ** (1 / exponent)

    # Apply the mean spatial correction to express the target in corrected counts.
    effective_set_point: np.ndarray = (
        linearized_set_point * WORLD_MEAN_SPATIAL_CORRECTIONS[image_or_video.shape[-2:]]
    )

    # Match MATLAB: 10.^polyval(agcToRadianceP, log10(cameraScore)).
    # The fitted coefficients directly predict mean integrated radiance.
    camera_score: np.ndarray = np.asarray(
        np.asarray(exposure) * np.asarray(analog_gain) / effective_set_point,
        dtype=np.float64,
    )

    # Evaluate the fitted log-polynomial and convert back to linear radiance.
    mean_integrated_radiance: np.ndarray = np.power(
        10.0, np.polyval(WORLD_AGC_TO_RADIANCE_P, np.log10(camera_score))
    )

    # Give each buffered frame its own broadcastable radiance scale. Scalar
    # settings naturally apply the same scale to every frame.
    radiance_scale: np.ndarray = mean_integrated_radiance / effective_set_point
    if image_or_video.ndim == 3 and np.ndim(radiance_scale) > 0:

        # Add singleton spatial axes so each frame receives its own radiance multiplier.
        radiance_scale = radiance_scale.reshape(-1, 1, 1)

    # Apply one calibrated multiplier to all pixels in each frame. This preserves
    # their relative intensities while expressing them on the radiance scale.
    # The input must retain its floating-point storage; this operation is in place.
    image_or_video *= radiance_scale

    if visualize_results is True:
        fig: plt.Figure
        axes: np.ndarray

        # Create aligned before/after panels for visual inspection of this stage.
        fig, axes = plt.subplots(1, 2, figsize=(12, 4))
        fig.suptitle(
            "World Counts to Radiance (Before / After)", fontweight="bold", fontsize=18
        )
        axes[0].imshow(unmodified_image_or_video, cmap="gray")
        axes[0].set_title("Before")
        axes[0].axis("off")
        axes[1].imshow(image_or_video, cmap="gray")
        axes[1].set_title("After")
        axes[1].axis("off")
        plt.tight_layout()
        plt.show()
        return None

    return None


def compute_foveated_opponent_map(
    radiance: np.ndarray,
    gaze_xy: np.ndarray | tuple[float, float] | None = None,
    *,
    balance_neutral: bool = False,
    azimuth: np.ndarray | None = None,
    elevation: np.ndarray | None = None,
    torsion_deg: float | np.ndarray = 0.0,
    n_threads: int | None = None,
    anti_alias_sigma_deg: float = WORLD_ANTI_ALIAS_SIGMA_DEG,
) -> tuple[np.ndarray, np.ndarray]:
    """Project RGB radiance into gaze-centered Ach, RG, and BY channels.

    Args:
        radiance (np.ndarray):
            RGB radiance shaped (rows, cols, 3) or (frames, rows, cols, 3).

        gaze_xy (np.ndarray | tuple[float, float] | None):
            One-based camera pixel (X, Y), or one pair per frame. None uses the
            image center.

        torsion_deg (float | np.ndarray):
            Ocular torsion about the line of sight in degrees, shared or one
            value per frame. Use zero for missing or nonfinite torsion.

        balance_neutral (bool):
            Balance M and S weights using each frame's valid scene mean. False
            retains the fixed LMS weights (1.0, 1.33, 5.0), and is the default.

        azimuth (np.ndarray | None):
            Output azimuth coordinates in degrees; defaults to -90 to 90
            inclusive at 0.5-degree intervals.

        elevation (np.ndarray | None):
            Output elevation coordinates in degrees; defaults to -90 to 90
            inclusive at 0.5-degree intervals.

        n_threads (int | None):
            Threads that process frames in parallel; None uses
            FOVEATION_THREADS. The output does not depend on it.

        anti_alias_sigma_deg (float):
            Standard deviation in degrees of the Gaussian low-pass applied to
            each camera frame before resampling (anti_alias_filter), converted
            to pixels with WORLD_ANTI_ALIAS_DEG_PER_PIXEL. Defaults to
            WORLD_ANTI_ALIAS_SIGMA_DEG from derived/antiAliasSigma.mat; 0
            leaves frames unfiltered. The input array is not modified.

    Returns:
        Opponent maps and effective LMS weights. Single-frame maps have shape
        (azimuth, elevation, 3), with weights shaped (3,). Buffers add a leading
        frame axis to both outputs. Channel order is Ach, RG, BY.

    Raises:
        ValueError: Image geometry differs from calibration or gaze has an
            incompatible shape.

    Notes:
        Each missing gaze coordinate defaults to the image center. Gaze is clipped
        to the camera bounds. Coverage outside the camera remains NaN and signed opponent
        responses are never clipped. Center fixation follows the MATLAB demo's
        (320, 240) convention for 640-by-480 frames. Scene balancing preserves
        MATLAB's NaN/Inf behavior for degenerate scenes.
    """

    # Normalize input values to double precision before geometric interpolation.
    radiance = np.asarray(radiance, dtype=np.float64)

    # Remember whether the caller supplied one frame or a frame buffer.
    single: bool = radiance.ndim == 3

    # Add a temporary frame axis so both input forms share the same loop.
    frames: np.ndarray = radiance[None] if single else radiance

    # Read the calibrated viewing angles associated with every native camera pixel.
    angular_calibration: dict[str, object] = scipy.io.loadmat(
        _DERIVED_CALIBRATION_DIR / "cameraToVisualAngles.mat"
    )
    az: np.ndarray = np.asarray(angular_calibration["nativeAzimuthMap"], dtype=np.float64)
    el: np.ndarray = np.asarray(angular_calibration["nativeElevationMap"], dtype=np.float64)

    # Each row of this matrix converts calibrated RGB into one cone response.
    photoreceptor_calibration: dict[str, object] = scipy.io.loadmat(
        _DERIVED_CALIBRATION_DIR / "sensorToPhotoreceptorMatrix.mat"
    )
    matrix: np.ndarray = np.asarray(photoreceptor_calibration["rgb2lmsMatrix"], dtype=np.float64)

    # Triangulate the native angular locations once for this image or buffer.
    # All frames in the loop reuse this geometry when resampling around gaze.
    angular_positions: np.ndarray = np.column_stack((az.ravel(), el.ravel()))
    triangulation: Delaunay = Delaunay(angular_positions)

    # Reject inputs that cannot be mapped using the calibrated RGB geometry.
    if frames.ndim != 4 or frames.shape[1:] != (*az.shape, 3):
        raise ValueError("RGB radiance must match the calibrated camera geometry")

    # Read the sensor dimensions from the calibrated angular maps.
    height: int
    width: int
    height, width = az.shape

    # Use center fixation by default, then normalize gaze to a numeric array.
    gaze: np.ndarray = np.asarray(
        (width / 2, height / 2) if gaze_xy is None else gaze_xy, dtype=float
    )

    # Accept either a shared fixation or one fixation per frame.
    shared_fixation: bool = gaze.shape == (2,)
    if not shared_fixation and gaze.shape != (len(frames), 2):
        raise ValueError("Gaze must be an (X, Y) pair or one pixel pair per frame")

    # If either gaze coordinate is missing, use the center of the image for that coordinate.
    gaze = np.where(np.isnan(gaze), (width / 2, height / 2), gaze)

    # Construct the default horizontal angular grid when none was supplied.
    azimuth = np.asarray(WORLD_OPPONENT_ANGLES if azimuth is None else azimuth, dtype=float)

    # Construct the default vertical angular grid when none was supplied.
    elevation = (
        np.asarray(WORLD_OPPONENT_ANGLES if elevation is None else elevation, dtype=float)
    )

    # Turn each output direction into a unit vector relative to fixation.
    # The center of the map points straight ahead along the positive Z axis.
    az_grid, el_grid = np.meshgrid(np.deg2rad(azimuth), np.deg2rad(elevation), indexing="ij")
    gaze_vectors: np.ndarray = np.stack((
        np.cos(el_grid) * np.sin(az_grid),
        np.sin(el_grid),
        np.cos(el_grid) * np.cos(az_grid),
    ), axis=-1)

    # A single angle applies to the whole buffer. Missing roll measurements
    # leave the gaze rotation unchanged.
    torsion: np.ndarray = np.broadcast_to(np.asarray(torsion_deg, dtype=float), (len(frames),))
    torsion = np.deg2rad(np.where(np.isfinite(torsion), torsion, 0.0))

    # Build one-based row and column coordinates matching MATLAB camera pixels.
    axes: tuple[np.ndarray, np.ndarray] = (
        np.arange(1, height + 1),
        np.arange(1, width + 1),
    )

    # Interpolate camera angles at a possibly fractional gaze pixel.
    angle_at_pixel: RegularGridInterpolator = RegularGridInterpolator(
        axes, np.stack((az, el), axis=-1)
    )

    # Initialize all output maps as missing until a valid frame is processed.
    result: np.ndarray = np.full((len(frames), len(azimuth), len(elevation), 3), np.nan)

    # Reserve one set of effective LMS weights for each frame.
    weights: np.ndarray = np.full((len(frames), 3), np.nan)
    def query_angles(index: int) -> tuple[np.ndarray, np.ndarray]:
        """Camera azimuth and elevation sampled by each output position for one frame."""
        xy = gaze if shared_fixation else gaze[index]

        # Clamp gaze coordinates to the calibrated sensor bounds.
        gx: float
        gy: float
        gx, gy = np.clip(xy, (1, 1), (width, height))

        # Convert the gaze pixel to angles, passing row before column.
        gaze_az, gaze_el = np.deg2rad(angle_at_pixel([[gy, gx]])[0])

        # Express the measured fixation in the camera's coordinate system.
        gaze_x: float = np.cos(gaze_el) * np.sin(gaze_az)
        gaze_y: float = np.sin(gaze_el)
        gaze_z: float = np.cos(gaze_el) * np.cos(gaze_az)

        # Listing's law rotates straight ahead to fixation along the shortest
        # arc. The rotation axis is the cross product of +Z and the gaze vector.
        cross_product: np.ndarray = np.array([
            [0, 0, gaze_x],
            [0, 0, gaze_y],
            [-gaze_x, -gaze_y, 0],
        ])
        gaze_rotation: np.ndarray = np.eye(3) + cross_product + (cross_product @ cross_product) / (1 + gaze_z)

        # Apply ocular roll around the line of sight before pointing the
        # rotated grid toward fixation. Combine both rotations to sample once.
        cosine: float = np.cos(torsion[index])
        sine: float = np.sin(torsion[index])
        torsion_rotation: np.ndarray = np.array([
            [cosine, -sine, 0],
            [sine, cosine, 0],
            [0, 0, 1],
        ])
        camera_vectors: np.ndarray = gaze_vectors @ (gaze_rotation @ torsion_rotation).T

        # Convert camera directions back to degrees for RGB interpolation.
        # Roundoff near the poles can put Y just outside the range of arcsin.
        query_az: np.ndarray = np.rad2deg(np.arctan2(camera_vectors[..., 0], camera_vectors[..., 2]))
        query_el: np.ndarray = np.rad2deg(np.arcsin(np.clip(camera_vectors[..., 1], -1, 1)))
        return query_az, query_el

    def finish_frame(index: int, rgb: np.ndarray) -> None:
        """Convert one frame's interpolated RGB to opponent channels and store it."""

        # MATLAB defines coverage from red before replacing individual NaNs.
        coverage: np.ndarray = ~np.isnan(rgb[..., 0])

        # Replace missing RGB components with zero while preserving the coverage mask.
        rgb = np.where(np.isnan(rgb), 0.0, rgb)

        # Transform interpolated RGB vectors into calibrated cone responses.
        lms: np.ndarray = rgb @ matrix.T

        # Keep only covered positions with finite values in all three cone channels.
        valid: np.ndarray = np.all(np.isfinite(lms), axis=-1) & coverage

        # Start with the fixed L, M, and S channel weights.
        w: np.ndarray = np.array([1.0, 1.33, 5.0])

        # Optional balancing forces neutral scene means by changing weights per frame.
        # Analysis leaves this disabled and retains the fixed weights above.
        if balance_neutral:

            # Estimate scene means over valid locations for neutral balancing.
            mean_l: float
            mean_m: float
            mean_s: float
            mean_l, mean_m, mean_s = (
                lms[valid].mean(axis=0) if np.any(valid) else np.full(3, np.nan)
            )

            # Preserve MATLAB's per-channel NaN/Inf behavior for degenerate scenes.
            with np.errstate(divide="ignore", invalid="ignore"):

                # Scale M so its weighted mean equals the L mean.
                w[1] = mean_l / mean_m

                # Scale S so its weighted mean equals the combined L+M mean.
                w[2] = (mean_l + w[1] * mean_m) / mean_s
        with np.errstate(invalid="ignore"):

            # Apply the effective weights and separate the three cone response planes.
            L: np.ndarray
            M: np.ndarray
            S: np.ndarray
            L = lms[..., 0] * w[0]
            M = lms[..., 1] * w[1]
            S = lms[..., 2] * w[2]

        # Form the achromatic channel by summing weighted L and M responses.
        ach: np.ndarray = L + M

        # Store achromatic, red-green, and blue-yellow responses in that order.
        result[index] = np.stack((ach, L - M, S - ach), axis=-1)

        # Restore missing values wherever the calibrated scene has no valid coverage.
        result[index][~valid] = np.nan

        # Retain the exact weights used for this frame for downstream interpretation.
        weights[index] = w

    # A view whose gaze and torsion are the same in every frame samples the
    # same camera positions throughout. Interpolate a batch of frames per call
    # then: each value column is computed exactly as in a single-frame call.
    constant_view: bool = (
        len(frames) > 1
        and (shared_fixation or bool(np.all(gaze == gaze[0])))
        and bool(np.all(torsion == torsion[0]))
    )
    # Low-pass each frame (in the worker threads) to the output grid's resolution.
    sigma_px: float = float(anti_alias_sigma_deg) / WORLD_ANTI_ALIAS_DEG_PER_PIXEL

    def do_block(start: int) -> None:
        """Interpolate one batch of frames that share their sampling positions."""
        block: np.ndarray = anti_alias_filter(frames[start:start + FOVEATION_BATCH_FRAMES], sigma_px)
        n_block: int = len(block)
        values: np.ndarray = block.reshape(n_block, -1, 3).transpose(1, 0, 2).reshape(-1, n_block * 3)
        rgb_block: np.ndarray = LinearNDInterpolator(triangulation, values)(shared_query[0], shared_query[1])
        rgb_block = rgb_block.reshape(*shared_query[0].shape, n_block, 3)
        for offset in range(n_block):
            finish_frame(start + offset, np.ascontiguousarray(rgb_block[..., offset, :]))

    def do_frame(index: int) -> None:
        """Interpolate one frame at its own sampling positions."""
        query_az, query_el = query_angles(index)
        frame: np.ndarray = anti_alias_filter(frames[index], sigma_px)
        finish_frame(index, LinearNDInterpolator(triangulation, frame.reshape(-1, 3))(query_az, query_el))

    # Frames are independent and each writes only its own output rows. SciPy's
    # interpolation and most NumPy work release the GIL, so threads run in parallel.
    if constant_view:
        shared_query: tuple[np.ndarray, np.ndarray] = query_angles(0)
        task, items = do_block, range(0, len(frames), FOVEATION_BATCH_FRAMES)
    else:
        task, items = do_frame, range(len(frames))
    n_threads = max(1, min(int(FOVEATION_THREADS if n_threads is None else n_threads), len(items)))
    if n_threads == 1:
        for item in items:
            task(item)
    else:
        with ThreadPoolExecutor(max_workers=n_threads) as executor:
            for _ in executor.map(task, items):
                pass

    # Remove the temporary frame axis only when the caller supplied a single image.
    return (result[0], weights[0]) if single else (result, weights)


def compute_scene_illuminance(
    image_or_video: np.ndarray,
    verbose: bool = False,
) -> np.ndarray:
    """Compute camera scene illuminance from full-frame RGB radiance.

    Args:
        image_or_video: One demosaiced RGB image shaped (rows, columns, 3),
            or a buffer shaped (frames, rows, columns, 3). The input is preserved.
        verbose: Show a progress bar while calculating illuminance for the frames.
            Defaults to False; does not change the calculation or display a figure.

    Returns:
        Float64 illuminance in lux, as a zero-dimensional array for one image
        or an array shaped (frames,) for a buffer. An image without valid
        luminance samples returns NaN.

    Raises:
        ValueError: Input is not an RGB image or buffer with three channels.

    Notes:
        Matches the fifth output of MATLAB computeFoveatedOpponentMap:
        project each native RGB pixel with rgb2lumVector, omit NaN luminance
        samples, and multiply their spatial mean by pi. NaN red-channel
        pixels are excluded before projection. Infinities are not filtered.
        This uses full camera coverage before gaze resampling or balancing.
        Frames are processed separately to bound temporary memory usage.
    """

    # Normalize the numerical type without changing the caller's pixel values.
    images: np.ndarray = np.asarray(image_or_video, dtype=np.float64)

    if images.ndim not in (3, 4):
        raise ValueError(
            "image_or_video must be one RGB image shaped (rows, columns, 3) "
            "or a buffer shaped (frames, rows, columns, 3). "
            f"Received shape {images.shape} with {images.ndim} dimensions."
        )

    if images.shape[-1] != 3:
        raise ValueError(
            "image_or_video must have exactly three channels in its last dimension, "
            "ordered R, G, B. "
            f"Received shape {images.shape}, with {images.shape[-1]} channels."
        )

    # Remember the original input form so the return value can match it:
    # one image produces one scalar array; a buffer produces one value per frame.
    single_image: bool = images.ndim == 3
    frames: np.ndarray

    if single_image:
        # Change (rows, columns, 3) to (1, rows, columns, 3). This adds a frame
        # dimension without duplicating pixels, allowing the loop to process one frame.
        frames = images[None, ...]
    else:
        # A buffer already has its frame dimension first, so use it directly.
        frames = images

    # Reserve one output value per frame. Leave it NaN if that frame has no
    # usable luminance samples, rather than incorrectly reporting zero lux.
    frame_count: int = len(frames)
    illuminance: np.ndarray = np.full(frame_count, np.nan, dtype=np.float64)

    # Load the three coefficients for converting each RGB pixel to luminance.
    # The calibration already includes photopic efficacy; do not apply it again.
    photoreceptor_calibration: dict[str, object] = scipy.io.loadmat(
        _DERIVED_CALIBRATION_DIR / "sensorToPhotoreceptorMatrix.mat"
    )
    luminance_weights: np.ndarray = np.asarray(
        photoreceptor_calibration["rgb2lumVector"], dtype=np.float64,
    ).reshape(3)

    frame_index: int
    frame: np.ndarray

    # The same loop supports one image or a buffer. Report progress only on request.
    for frame_index, frame in enumerate(tqdm(
        frames, total=len(frames), desc="Computing scene illuminance", disable=not verbose,
    )):

        # Put each RGB triplet in one row, following MATLAB's column-major pixel order.
        pixels: np.ndarray = frame.reshape(-1, 3, order="F")

        # Match MATLAB's initial coverage mask: exclude pixels with a missing red
        # channel before projecting RGB radiance onto photopic luminance.
        red_channel_present: np.ndarray = ~np.isnan(pixels[:, 0])

        # Infinite input values can produce NaNs during projection. Suppress those
        # arithmetic warnings here, then omit NaN results explicitly below.
        with np.errstate(invalid="ignore"):
            luminance: np.ndarray = pixels[red_channel_present] @ luminance_weights
            non_nan_luminance: np.ndarray = luminance[~np.isnan(luminance)]

            # The calibration already includes the photopic efficacy factor.
            # Multiply mean luminance by pi to match MATLAB's scene-illuminance
            # estimate in lux. Retain infinities, matching its NaN-only exclusion.
            if non_nan_luminance.size > 0:
                illuminance[frame_index] = non_nan_luminance.mean() * np.pi

    # Restore the documented scalar-array result for a single input image.
    # Buffered input keeps one illuminance value per frame.
    if single_image:
        return illuminance[0].reshape(())

    return illuminance



def world_transformation_pipeline(
    raw_frame_or_buffer: np.ndarray,
    agc_settings: dict[str, float | np.ndarray],
    gaze_xy_px: np.ndarray | None = None,
    age: int | None = None,
    n_workers: int = WORLD_IMPUTATION_WORKERS,
    stagewise_output: list[np.ndarray] | None = None,
    demosaic_pool: Pool | None = None,
    quantization_correction: float = 0.375,
    camera_bit_depth: int = 8,
    radiance_agc_target: float = 127.0,
    demosaic_ratio_epsilon: float = 1e-6,
    balance_neutral: bool = False,
    bayer_pattern: str = "BGGR",
    torsion_deg: float | np.ndarray = 0.0,
    views: list[tuple[np.ndarray | None, float | np.ndarray]] | None = None,
    anti_alias_sigma_deg: float = WORLD_ANTI_ALIAS_SIGMA_DEG,
) -> dict[str, np.ndarray | dict[str, object]]:
    """Reconstruct RGB radiance and return foveated opponent cone radiance.

    Args:
        raw_frame_or_buffer (np.ndarray):
            Raw 8-bit counts shaped (rows, cols) or (frames, rows, cols). The
            input is preserved.

        agc_settings (dict[str, float | np.ndarray]):
            Exposure, analog gain, and digital gain as scalars or one value per
            frame. Accepts legacy or modern metadata keys.

        gaze_xy_px (np.ndarray | None):
            One-based camera pixel coordinates, as one X/Y pair or one pair per frame. None uses the image center.

        torsion_deg (float | np.ndarray):
            Ocular torsion about the line of sight in degrees, shared or one
            value per frame. Use zero for missing or nonfinite torsion.

        views (list[tuple[np.ndarray | None, float | np.ndarray]] | None):
            Optional (gaze_xy_px, torsion_deg) pairs. Stages 1-7 and the scene
            illuminance are computed once, and stage 8 (foveation) is run once
            per pair. This lets one pass produce, for example, both the
            measured-gaze and the median-gaze maps. None uses the single view
            (gaze_xy_px, torsion_deg).

        anti_alias_sigma_deg (float):
            Standard deviation in degrees of the Gaussian low-pass applied to
            the demosaiced frames before foveation; default
            WORLD_ANTI_ALIAS_SIGMA_DEG from derived/antiAliasSigma.mat (0
            disables it). Scene illuminance and
            average RGB use the unfiltered frames. Recorded in the metadata.

        age (int | None):
            Reserved for later processing; unused here.

        quantization_correction (float):
            Added sensor-count bias, default 0.375.

        camera_bit_depth (int):
            Sensor count bit depth, default 8 (maximum 255).

        radiance_agc_target (float):
            AGC target in sensor counts, default 127.

        demosaic_ratio_epsilon (float):
            Denominator offset for color/green ratios, default 1e-6.

        balance_neutral (bool):
            Use each frame's valid scene mean to balance the M and S cone weights.
            Defaults to False, which uses the fixed LMS weights (1.0, 1.33, 5.0).

        bayer_pattern (str):
            Sensor tile in row-major order: BGGR (default), RGGB, GRBG, or GBRG.

        n_workers (int):
            Maximum number of processes used for frame-wise imputation. Use 1
            for serial execution.

        stagewise_output (list[np.ndarray] | None):
            Optional empty list that receives ten independent float64
            snapshots: raw counts, quantization correction, linearization,
            imputation, fielding, RGB correction, Bayer radiance, and demosaiced
            RGB radiance, foveated Ach/RG/BY responses, and camera illuminance
            (scalar or one value per frame). RGB has a trailing
            color dimension; opponent maps use azimuth/elevation/channel axes. Omit
            this argument to avoid the snapshot copies.

        demosaic_pool (Pool | None):
            Optional persistent pool from demosaic_worker_pool(n_workers). Reuse
            it across recording chunks for shared-memory demosaicing. None keeps
            demosaicing serial, avoiding startup for one-off calls.

    Returns:
        Dictionary with "data", float64 opponent cone radiance shaped
        (azimuth, elevation, 3) or (frames, azimuth, elevation, 3), and "metadata", a dictionary
        containing the processing calibration constants under their module names,
        source calibration records, input AGC settings, and processing settings.
        Shape-indexed constants contain the selected frame's value. Metadata is
        copied once per call so editing it cannot change shared calibrations.
        "cone_weights" contains effective LMS weights, shaped (3,) or
        (frames, 3). "average_rgb" contains the spatial mean RGB radiance
        before opponent conversion, shaped (3,) or (frames, 3).
        "n_floor" and "n_ceiling" contain integer RGB imputation counts shaped
        (3,) or (frames, 3).
        "scene_illuminance" is a float64 scalar array or (frames,) array.

    Raises:
        ValueError: Input dimensions or calibrated image geometry are unsupported,
            stagewise_output is nonempty, or gaze has an incompatible shape.
        TypeError: stagewise_output is neither a list nor None.

    Notes:
        Raw input is preserved. Fielding, color correction, and radiance scaling
        reuse the imputed array in place. Digital gain enters through the AGC
        set point. Each standalone stage exposes its own visualization option.

    """

    # Accept one Bayer image or a leading frame axis containing Bayer images.
    if raw_frame_or_buffer.ndim not in (2, 3):
        raise ValueError(
            "World reconstruction requires shape (rows, cols) or "
            f"(frames, rows, cols). Got {raw_frame_or_buffer.shape}."
        )

    # Use the shared grid matching MATLAB's default -90:0.5:90 coordinates.
    # Pass these same arrays to resampling and metadata so they cannot disagree.
    azimuth: np.ndarray = np.asarray(WORLD_OPPONENT_ANGLES, dtype=float)
    elevation: np.ndarray = np.asarray(WORLD_OPPONENT_ANGLES, dtype=float)

    # Read row and column dimensions independently of the optional frame axis.
    image_shape: tuple[int, int] = raw_frame_or_buffer.shape[-2:]

    # We need to ensure we support this size of image
    # for the fielding functions and the bayer correction matrices.
    # These calibrations were made for specific image shapes
    if (
        image_shape not in WORLD_FIELDING_FUNCTIONS
        or image_shape not in WORLD_BAYER_CORRECTION_MATRICES
    ):
        raise ValueError(f"Unsupported calibrated image shape: {image_shape}.")

    # Match each site's color correction weight to the layout used for imputation and demosaicing.
    bayer_pattern = bayer_pattern.upper()
    if bayer_pattern == "BGGR":
        bayer_correction_matrix = WORLD_BAYER_CORRECTION_MATRICES[image_shape]
    else:
        bayer_correction_matrix = generate_bayer_correction_matrix(image_shape, bayer_pattern)

    # Enable independent stage snapshots only when the caller supplies a list.
    store_stagewise_output: bool = stagewise_output is not None
    if store_stagewise_output is True:
        if not isinstance(stagewise_output, list):
            raise TypeError("stagewise_output must be an empty list or None.")
        if stagewise_output:
            raise ValueError("stagewise_output must be empty before reconstruction.")

        # Stage 0 of this would be to supply the raw image / buffer
        stagewise_output.append(raw_frame_or_buffer.astype(np.float64, copy=True))

    # Stage 1: convert raw sensor counts to double precision and correct the
    # quantization bias. The camera's 10-to-8-bit shift discards an average of
    # 0.375 counts in 8-bit units.
    # We make a single copy at the start to not edit the input array
    quantization_corrected: np.ndarray = raw_frame_or_buffer.astype(
        np.float64, copy=True
    )
    quantization_corrected += quantization_correction

    # Store this stage in the stagewise output if desired
    if store_stagewise_output is True:
        stagewise_output.append(quantization_corrected.copy())

    # Stage 2: invert the fitted sensor response in place. Negative counts
    # remain signed after dark subtraction; only the nonlinear gain is clamped
    # to a non-negative input. Unreliable high-count samples become Inf.
    linearize_camera_responsivity(
        quantization_corrected,
        original_bit_depth=camera_bit_depth,
        dark_noise=WORLD_DARK_SIGNAL,
        clipping_exponent=WORLD_FULL_WELL_CLIPPING_EXPONENT,
        visualize_results=False,
    )

    # Rename the same array after the in-place operation; no data are copied.
    linearized: np.ndarray = quantization_corrected
    if store_stagewise_output is True:
        stagewise_output.append(linearized.copy())

    # Stage 3: linearize the same rounded raw cutoff used in stage 2 and
    # impute censored samples in sensitivity-corrected units.
    imputed: np.ndarray
    n_floor: np.ndarray
    n_ceiling: np.ndarray
    saturation_signal: float = calculate_world_saturation_threshold(camera_bit_depth) - WORLD_DARK_SIGNAL
    smax = 2**camera_bit_depth - 1 - WORLD_DARK_SIGNAL
    exponent = WORLD_FULL_WELL_CLIPPING_EXPONENT
    linearized_ceiling: float = saturation_signal / (1 - (saturation_signal / smax)**exponent)**(1 / exponent)
    imputed, n_floor, n_ceiling = impute_pixel_values(
        linearized,
        bayer_pattern=bayer_pattern,
        visualize_results=False,
        n_workers=n_workers,
        radiometric_correction_map=bayer_correction_matrix,
        linearized_saturation_threshold=linearized_ceiling,
        return_counts=True,
    )

    # Imputation allocates its output, so this stage uses the returned array.
    if store_stagewise_output is True:
        stagewise_output.append(imputed.copy())

    # Stage 4: correct spatial sensitivity with the calibrated fielding map.
    # The helper modifies the array in place. The new name below refers to the
    # same array, making the next stage clear without allocating another copy.
    apply_fielding_function(imputed, visualize_results=False)

    # Rename the same array after fielding; this alias does not copy data.
    fielding_corrected: np.ndarray = imputed
    if store_stagewise_output is True:
        stagewise_output.append(fielding_corrected.copy())

    # Stage 5: equalize the Bayer RGB channels with their calibrated weights.
    # This helper also operates in place and uses the cached correction map.
    apply_color_correction(
        fielding_corrected,
        visualize_results=False,
        bayer_correction_matrix=bayer_correction_matrix,
    )

    # Rename the same array after RGB correction; this alias does not copy data.
    color_corrected: np.ndarray = fielding_corrected
    if store_stagewise_output is True:
        stagewise_output.append(color_corrected.copy())

    # Stage 6: convert corrected counts to absolute integrated radiance.
    # The helper accounts for digital gain in the AGC set point, uses harmonic
    # spatial means, and applies Geoff's updated camera-score calibration.
    world_counts_to_radiance(
        color_corrected,
        agc_settings=agc_settings,
        radiance_agc_target=radiance_agc_target,
        camera_bit_depth=camera_bit_depth,
        visualize_results=False,
    )

    # Rename the same array after radiance scaling; this alias does not copy data.
    radiance_map: np.ndarray = color_corrected
    if store_stagewise_output is True:
        stagewise_output.append(radiance_map.copy())

    # Stage 7: use green-guided color ratios to reconstruct full RGB radiance.
    # The standalone helper reuses interpolation weights across buffered frames.
    demosaiced: np.ndarray = demosaic_radiance_map_rcd(
        radiance_map,
        bayer_pattern=bayer_pattern,
        worker_pool=demosaic_pool,
        ratio_epsilon=demosaic_ratio_epsilon,
    )
    if store_stagewise_output is True:
        stagewise_output.append(demosaiced.copy())

    # Stage 8: recenter on gaze and convert RGB into opponent cone channels,
    # once per requested view. Stages 1-7 above are shared by all views.
    if views is None:
        views = [(gaze_xy_px, torsion_deg)]
    view_results: list[dict[str, np.ndarray]] = []
    for view_gaze, view_torsion in views:
        view_opponent, view_weights = compute_foveated_opponent_map(
            demosaiced, view_gaze, torsion_deg=view_torsion, balance_neutral=balance_neutral,
            azimuth=azimuth, elevation=elevation, anti_alias_sigma_deg=anti_alias_sigma_deg,
        )
        view_results.append({"data": view_opponent, "cone_weights": view_weights})
    opponent: np.ndarray = view_results[0]["data"]
    cone_weights: np.ndarray = view_results[0]["cone_weights"]
    if store_stagewise_output is True:
        stagewise_output.append(opponent.copy())

    # Stage 9: measure illuminance from full native RGB coverage, before foveation.
    scene_illuminance: np.ndarray = compute_scene_illuminance(demosaiced)
    if store_stagewise_output is True:
        stagewise_output.append(scene_illuminance.copy())

    # Read the photoreceptor coefficients to retain them with the processed data.
    photoreceptor_calibration: dict[str, object] = scipy.io.loadmat(
        _DERIVED_CALIBRATION_DIR / "sensorToPhotoreceptorMatrix.mat"
    )

    # Assemble the complete metadata once, after all processing stages.
    # Describe the final opponent-map output and retain the calibrations needed
    # to interpret radiance and illuminance. Copy mutable calibration values so
    # callers receive independent calibration arrays in this dictionary.
    # Geometry-specific maps are stored once per buffer, not once per frame.
    calibration_metadata: dict[str, object] = deepcopy(
        {
            "WORLD_FULL_WELL_CLIPPING_EXPONENT": WORLD_FULL_WELL_CLIPPING_EXPONENT,
            "WORLD_DARK_SIGNAL": WORLD_DARK_SIGNAL,
            "WORLD_MAX_ALLOWED_LINEARIZATION_DERIVATIVE": WORLD_MAX_ALLOWED_LINEARIZATION_DERIVATIVE,
            "WORLD_FIELDING_FUNCTIONS": WORLD_FIELDING_FUNCTIONS[image_shape],
            "WORLD_RADIOMETRIC_CALIBRATION": WORLD_RADIOMETRIC_CALIBRATION,
            "WORLD_RGB_SCALARS": WORLD_RGB_SCALARS,
            "WORLD_RADIOMETRIC_CORRECTION_MAP": WORLD_RADIOMETRIC_CORRECTION_MAP,
            "WORLD_BAYER_CORRECTION_MATRICES": bayer_correction_matrix,
            "WORLD_INTEGRATED_RADIANCE_CALIBRATION": WORLD_INTEGRATED_RADIANCE_CALIBRATION,
            "WORLD_AGC_TO_RADIANCE_P": WORLD_AGC_TO_RADIANCE_P,
            "WORLD_MEAN_SPATIAL_CORRECTIONS": WORLD_MEAN_SPATIAL_CORRECTIONS[
                image_shape
            ],
            "agc_settings": agc_settings,
            "image_shape": image_shape,
            "bayer_pattern": bayer_pattern,
            "original_bit_depth": camera_bit_depth,
            "quantization_bias": quantization_correction,
            "radiance_agc_target": radiance_agc_target,
            "demosaic_ratio_epsilon": demosaic_ratio_epsilon,
            "units": "opponent cone integrated radiance",
            "dimensions": "azimuth,elevation,post_receptoral_channel",
            "channels": "Ach,RG,BY",
            "azimuth": azimuth,
            "elevation": elevation,
            "angle_units": "degrees",
            "gaze_coordinates": "one-based camera pixels (X,Y)",
            "balance_neutral": balance_neutral,
            "anti_alias_sigma_deg": float(anti_alias_sigma_deg),
            "anti_alias_deg_per_pixel": WORLD_ANTI_ALIAS_DEG_PER_PIXEL,
            "rgb2lmsMatrix": np.asarray(photoreceptor_calibration["rgb2lmsMatrix"], dtype=np.float64),
            "rgb2lumVector": np.asarray(photoreceptor_calibration["rgb2lumVector"], dtype=np.float64).reshape(3),
        }
    )

    # Return opponent maps and aligned per-frame measurements. "data" and
    # "cone_weights" are the first view; "views" holds every view in order.
    return {
        "data": opponent,
        "views": view_results,
        "scene_illuminance": scene_illuminance,
        "n_floor": n_floor,
        "n_ceiling": n_ceiling,
        "metadata": calibration_metadata,
        "cone_weights": cone_weights,
        "average_rgb": demosaiced.mean(axis=(-3, -2)),
    }


def plot_reconstruction_stages(
    stagewise_output: list[np.ndarray],
    title: str = "World-camera reconstruction",
) -> tuple[plt.Figure, np.ndarray]:
    """Display saved Bayer, RGB, and opponent stages.

    Each column shows one stage above its RGB-channel histogram. Images use
    their finite 85th percentile as a display scale, with ceiling samples in
    red and non-positive floor samples in blue. Histograms show the percentage
    of channel samples versus the percentage of that stage's finite maximum.
    Hover coordinates report the original values rather than display-scaled ones.

    Args:
        stagewise_output: Ten snapshots (seven Bayer planes, one RGB image,
            one azimuth-by-elevation-by-channel opponent map, and scalar lux) collected by
            world_transformation_pipeline for a single frame. For a buffer,
            select the same frame index from each snapshot before plotting.
        title: Title for the complete figure.

    Returns:
        The displayed figure and its (2, 12) axes array. Three opponent columns
        show Ach, RG, and BY with signed scales and finite-value histograms.
        Saved stages are not modified; display scaling operates on separate arrays.

    Raises:
        ValueError: If the Bayer/RGB shapes disagree or the opponent map lacks three channels.
    """
    stage_names: tuple[str, ...] = (
        "Raw", "Quantization", "Linearization", "Imputation",
        "Flat field", "RGB correction", "Radiance", "Demosaiced",
    )
    if len(stagewise_output) != 10:
        raise ValueError(
            "Expected ten snapshots: seven Bayer planes, demosaiced RGB, opponent map, "
            f"and scalar illuminance. Received {len(stagewise_output)} snapshots."
        )
    image_shape: tuple[int, ...] = stagewise_output[0].shape
    if len(image_shape) != 2:
        raise ValueError(f"The raw snapshot must be a 2-D Bayer image; got {image_shape}.")

    for stage_index, stage in enumerate(stagewise_output[:7]):
        if stage.shape != image_shape:
            raise ValueError(f"Bayer stage {stage_index} must have shape {image_shape}; got {stage.shape}.")

    if stagewise_output[7].shape != (*image_shape, 3):
        raise ValueError(f"Demosaiced RGB must have shape {(*image_shape, 3)}; got {stagewise_output[7].shape}.")

    opponent: np.ndarray = stagewise_output[8]
    if opponent.ndim != 3:
        raise ValueError(f"Opponent snapshot must have axes (azimuth, elevation, channels); got {opponent.shape}.")

    if opponent.shape[-1] != 3:
        raise ValueError(f"Opponent snapshot needs Ach, RG, and BY channels; got {opponent.shape[-1]} channels.")

    illuminance: np.ndarray = np.asarray(stagewise_output[9])
    if illuminance.ndim != 0:
        raise ValueError(f"Expected scalar illuminance for one frame; got {illuminance.shape}. Select one frame before plotting.")

    # Allocate the figure only after all snapshot shapes have been validated.
    figure: plt.Figure
    axes: np.ndarray
    figure, axes = plt.subplots(2, 12, figsize=(37, 7), constrained_layout=True)
    figure.suptitle(title, fontsize=15, fontweight="bold")

    def original_pixel_coordinates(x: float, y: float, stage: np.ndarray) -> str:
        """Format the unscaled stage value under the mouse pointer.

        Args:
            x: Horizontal image coordinate in pixels.
            y: Vertical image coordinate in pixels.
            stage: Original Bayer values for the selected axes.

        Returns:
            A coordinate/value label, or an empty string outside the image.
        """
        if not np.isfinite(x) or not np.isfinite(y):
            return ""
        row: int = int(np.floor(y + 0.5))
        col: int = int(np.floor(x + 0.5))
        if 0 <= row < stage.shape[0] and 0 <= col < stage.shape[1]:
            value: str = (f"{stage[row, col]:.8g}" if stage.ndim == 2
                          else np.array2string(stage[row, col], precision=8))
            return f"row={row}, col={col}, value={value}"
        return ""

    # Histogram bins express intensity as a fraction of the stage's finite maximum.
    edges: np.ndarray = np.linspace(0, 1, 256)

    stage_index: int
    stage_name: str
    stage: np.ndarray
    for stage_index, (stage_name, stage) in enumerate(zip(stage_names, stagewise_output)):

        # Display scaling never changes the saved numerical stage. Empty or
        # non-positive ranges use a scale of one so all-dark images still plot.
        finite_values: np.ndarray = stage[np.isfinite(stage)]
        display_scale: float = 1.0
        if finite_values.size > 0:
            display_scale = float(np.percentile(finite_values, 85))
        if display_scale <= 0:
            display_scale = 1.0
        normalized: np.ndarray = np.clip(
            np.nan_to_num(stage / display_scale, nan=0.0, posinf=1.0, neginf=0.0), 0, 1
        )

        # The final stage already has RGB channels; Bayer stages need replication.
        display_rgb: np.ndarray
        if stage.ndim == 2:
            display_rgb = np.repeat(normalized[..., None], 3, axis=-1)
        else:
            display_rgb = normalized.copy()
        ceiling: np.ndarray = np.isinf(stage)
        floor: np.ndarray = stage <= 0
        if(stage.ndim == 3):
            ceiling = np.any(ceiling, axis=-1)
            floor = np.any(floor, axis=-1)
        display_rgb[ceiling] = (1, 0, 0)
        display_rgb[floor] = (0, 0, 1)

        image_axis: plt.Axes = axes[0, stage_index]
        image_axis.imshow(display_rgb)
        image_axis.set_title(f"{stage_index}. {stage_name}", fontsize=11)
        image_axis.axis("off")

        # Bind this stage now so every axes reports its own original values.
        image_axis.format_coord = partial(original_pixel_coordinates, stage=stage)

        # Bayer samples belong to exactly one measured color. Combine both
        # green subgrids, keeping the channel denominators separate as in MATLAB.
        channel_values: tuple[np.ndarray, ...] = (
            stage[1::2, 1::2].ravel(),
            np.concatenate((stage[0::2, 1::2].ravel(), stage[1::2, 0::2].ravel())),
            stage[0::2, 0::2].ravel(),
        ) if stage.ndim == 2 else tuple(stage[..., channel].ravel() for channel in range(3))
        histogram_scale: float = float(np.max(finite_values)) if finite_values.size else 1.0
        if histogram_scale <= 0:
            histogram_scale = 1.0
        minimum_labels: list[str] = []
        maximum_labels: list[str] = []
        histogram_axis: plt.Axes = axes[1, stage_index]
        channel_name: str
        color: str
        values: np.ndarray
        for channel_name, color, values in zip("RGB", ("red", "green", "blue"), channel_values):
            finite_channel: np.ndarray = values[np.isfinite(values)]
            minimum_labels.append(f"{np.min(finite_channel):.3g}" if finite_channel.size else "n/a")
            maximum_labels.append(f"{np.max(finite_channel):.3g}" if finite_channel.size else "n/a")

            # MATLAB puts non-finite samples in the highest bin. Negative
            # finite samples fall outside [0, 1] but remain in the denominator.
            histogram_values: np.ndarray = np.where(np.isfinite(values), values, histogram_scale)
            counts: np.ndarray = np.histogram(histogram_values / histogram_scale, bins=edges)[0]
            percentages: np.ndarray = counts * (100.0 / values.size) if values.size else counts.astype(float)
            histogram_axis.plot(edges[:-1] * 100, percentages, color=color, linewidth=1, label=channel_name)

        histogram_axis.text(
            0.02, 0.98,
            "RGB min: " + ", ".join(minimum_labels)
            + "\nRGB max: " + ", ".join(maximum_labels)
            + f"\nCeiling: {np.count_nonzero(np.isinf(stage)):,}"
            + f"  Floor: {np.count_nonzero(stage <= 0):,}",
            transform=histogram_axis.transAxes, va="top", fontsize=7,
            bbox={"facecolor": "white", "alpha": 0.8, "edgecolor": "none"},
        )
        histogram_axis.set_xlim(0, 100)
        histogram_axis.set_ylim(bottom=0)
        histogram_axis.set_xlabel("% of stage maximum", fontsize=9)
        histogram_axis.tick_params(labelsize=8)
        histogram_axis.spines[["top", "right"]].set_visible(False)
        if stage_index == 0:
            histogram_axis.set_ylabel("% of channel pixels", fontsize=9)
            histogram_axis.legend(loc="lower right", fontsize=8)

    # Opponent responses can be negative; the RGB floor/ceiling display rules
    # would hide their sign. Give each channel its own zero-centered scale.
    channel_index: int
    channel_name: str
    for channel_index, channel_name in enumerate(("Ach", "RG", "BY")):
        channel_map: np.ndarray = opponent[:, :, channel_index].T
        finite_channel: np.ndarray = channel_map[np.isfinite(channel_map)]
        limit: float = float(np.max(np.abs(finite_channel))) if finite_channel.size else 1.0
        limit = limit if limit > 0 else 1.0
        image_axis: plt.Axes = axes[0, 8 + channel_index]
        image: AxesImage = image_axis.imshow(
            np.ma.masked_invalid(channel_map),
            cmap=plt.get_cmap("RdBu_r").with_extremes(bad="magenta"),
            vmin=-limit, vmax=limit,
        )
        image_axis.set_title(f"8. Opponent {channel_name}", fontsize=11)
        image_axis.axis("off")
        image_axis.format_coord = partial(original_pixel_coordinates, stage=channel_map)
        figure.colorbar(image, ax=image_axis, shrink=0.6)
        histogram_axis: plt.Axes = axes[1, 8 + channel_index]
        if finite_channel.size:
            histogram_axis.hist(
                finite_channel, bins=100,
                weights=np.full(finite_channel.size, 100.0 / finite_channel.size),
            )
        histogram_axis.set_xlabel("Opponent response", fontsize=9)
        histogram_axis.set_ylabel("% of finite samples", fontsize=9)
        histogram_axis.set_title(f"Invalid: {channel_map.size - finite_channel.size:,}", fontsize=9)
        histogram_axis.axvline(0, color="black", linewidth=0.5)

    # Illuminance is a scalar summary, so display its value instead of an image
    # or histogram. The unused lower tile is hidden to keep the layout clean.
    axes[0, 11].set_title("9. Camera illuminance", fontsize=11)
    axes[0, 11].text(0.5, 0.5, f"{float(illuminance):.6g} lux",
                     ha="center", va="center", transform=axes[0, 11].transAxes)
    axes[0, 11].axis("off")
    axes[1, 11].axis("off")
    plt.show()
    return figure, axes




def visualize_pipeline(
    recording_path: str,
    chunk_range: tuple[int | None, int | None] = (0, None),
) -> list[tuple[plt.Figure, np.ndarray]]:
    """Run the reconstruction once per selected chunk and plot its saved stages.

    The middle frame of each chunk is passed to world_transformation_pipeline
    with an empty stagewise_output list. The resulting snapshots are displayed
    by plot_reconstruction_stages, following Geoff's MATLAB image/histogram
    layout. This function does not implement a separate processing pipeline.

    Args:
        recording_path: Directory containing world-frame .npy chunks and their
            matching <chunk stem>_metadata.npy files. Metadata may use either
            timestamp/Again/Dgain/exposure or timestamp plus WORLD_AGC_METADATA_COLS.
        chunk_range: Half-open (start, end) slice of the naturally sorted chunk
            list. None uses the corresponding beginning or end of the list.

    Returns:
        One (figure, axes) tuple per selected chunk. Each axes array has shape
        (2, 8): stage images on top and RGB histograms underneath.

    Raises:
        FileNotFoundError: If no world chunks or a matching metadata file exists.
        ValueError: If a chunk is empty, has the wrong shape, or its metadata
            does not match the frame count or a supported column layout.
    """
    recording_directory: pathlib.Path = pathlib.Path(recording_path).expanduser()
    chunk_paths: list[pathlib.Path] = natsorted(
        [path for path in recording_directory.glob("*world*.npy") if "metadata" not in path.name],
        key=lambda path: path.name,
    )
    if not chunk_paths:
        raise FileNotFoundError(f"No world chunk files found in: {recording_directory}")

    figures: list[tuple[plt.Figure, np.ndarray]] = []
    start, end = chunk_range
    for chunk_path in chunk_paths[start:end]:
        # Match metadata by filename rather than zipping two independently
        # sorted lists, which could silently pair unrelated files.
        metadata_path: pathlib.Path = chunk_path.with_name(f"{chunk_path.stem}_metadata.npy")
        if not metadata_path.is_file():
            raise FileNotFoundError(f"Missing metadata for {chunk_path.name}: {metadata_path}")

        # Memory mapping reads only the chosen frame instead of loading the
        # entire recording chunk into memory for a single diagnostic image.
        chunk: np.ndarray = np.load(chunk_path, mmap_mode="r")
        metadata: np.ndarray = np.load(metadata_path, mmap_mode="r")
        if chunk.ndim != 3 or chunk.shape[0] == 0:
            raise ValueError(f"Expected a nonempty (frames, rows, cols) chunk: {chunk_path}")
        if metadata.ndim != 2 or metadata.shape[0] != chunk.shape[0]:
            raise ValueError(f"Metadata rows must match the frame count: {metadata_path}")

        selected_index: int = len(chunk) // 2
        settings_values: np.ndarray = metadata[selected_index, 1:]
        setting_names: tuple[str, ...]
        if settings_values.size == len(WORLD_AGC_METADATA_COLS):
            setting_names = WORLD_AGC_METADATA_COLS
        elif settings_values.size == 3:
            setting_names = ("Again", "Dgain", "exposure")
        else:
            raise ValueError(f"Unsupported world metadata columns: {metadata_path}")
        agc_settings: dict[str, float] = {
            name: float(value) for name, value in zip(setting_names, settings_values)
        }

        # Capture independent copies through the actual reconstruction path.
        # All display logic consumes these snapshots and cannot alter the result.
        stagewise_output: list[np.ndarray] = []
        world_transformation_pipeline(
            chunk[selected_index], agc_settings, n_workers=1,
            stagewise_output=stagewise_output,
        )
        title: str = f"{recording_directory.name} | {chunk_path.name} | frame {selected_index}"
        figures.append(plot_reconstruction_stages(stagewise_output, title=title))

    return figures


def opponentmap_to_videoframe(
    opponentmaps: np.ndarray,
    fps: float = WORLD_CAM_FPS,
    window_seconds: float = 1.0,
    verbose: bool = False,
) -> NDArray[np.uint8]:
    """Scale each opponent channel using a centered rolling mean and SD.

    Args:
        opponentmaps: Single (azi, ele, channel) image or a
            (nframes, azi, ele, channel) buffer. Input values are not changed.
        fps: Input sampling rate, used to convert the window duration to frames.
        window_seconds: Duration of the normalization window, default one second.
        verbose: Show a Before/After subplot for each opponent channel.
            For a buffer, display its middle frame. The figure is shown,
            not returned. Empty inputs do not create a plot.

    Returns:
        frame: uint8 video image (height, width, channel) or batch of images.
            Columns follow increasing azimuth and row zero is the highest elevation.
            Each channel's spatial/temporal mean maps to 127, mean minus two
            population SDs to 0, and mean plus two SDs to 255. Values outside
            this range are clipped. These are display-scaled opponent channels,
            not a conversion to RGB or BGR.

    Raises:
        AssertionError: Input is not an image/buffer array or timing parameters
            are nonfinite or nonpositive.

    Notes:
        Windows at the ends use the first/last full window. Short buffers use
        all available frames; a single image uses only its spatial statistics.
        Nonfinite samples are excluded from statistics and displayed as zero.
        Constant finite channels map to 127. Separate calls do not share window
        history, so independently converted chunks can differ at their edges.
    """
    assert isinstance(opponentmaps, np.ndarray), f"opponentmaps must be a NumPy array; got {type(opponentmaps).__name__}."
    assert opponentmaps.ndim in (3, 4), (
        "Expected (azimuth, elevation, channels) or (frames, azimuth, elevation, channels); "
        f"got {opponentmaps.shape}."
    )
    assert np.isfinite(fps), f"fps must be finite; got {fps}."
    assert fps > 0, f"fps must be positive; got {fps}."
    assert np.isfinite(window_seconds), f"window_seconds must be finite; got {window_seconds}."
    assert window_seconds > 0, f"window_seconds must be positive; got {window_seconds}."

    # Add a frame dimension for one image so the same loops handle both inputs.
    # Remember the original form so we can remove this dimension before returning.
    single_image: bool = opponentmaps.ndim == 3
    maps: np.ndarray
    if single_image:
        maps = opponentmaps[None, ...]
    else:
        maps = opponentmaps

    # Input axes are azimuth then elevation. Video axes are row then column,
    # with the highest elevation at the top, so swap axes and reverse the rows.
    video_maps: np.ndarray = maps.swapaxes(1, 2)[:, ::-1]
    frame: NDArray[np.uint8] = np.zeros(video_maps.shape, dtype=np.uint8)

    # Empty input has no statistics to calculate and no diagnostic image to show.
    if maps.size == 0:
        if single_image:
            return frame[0]
        return frame

    # Convert seconds into source frames, requiring at least one frame and never
    # requesting more frames than the supplied buffer contains.
    window_frames: int = min(len(maps), max(1, int(round(fps * window_seconds))))

    channel: int
    index: int
    for channel in range(maps.shape[-1]):

        # Spatial statistics let us pool the rolling window without repeatedly
        # scanning every pixel in its frames.
        counts: np.ndarray = np.zeros(len(maps))
        means: np.ndarray = np.zeros(len(maps))
        variances: np.ndarray = np.zeros(len(maps))
        for index in range(len(maps)):
            values: np.ndarray = maps[index, ..., channel]
            values = values[np.isfinite(values)].astype(np.float64)
            counts[index] = values.size
            if values.size:
                means[index] = np.mean(values)
                variances[index] = np.var(values)

        for index in range(len(maps)):

            # Center the window on this frame. At either buffer edge, shift the
            # whole window inward so it retains its intended number of frames.
            start: int = min(max(index - window_frames // 2, 0), len(maps) - window_frames)
            stop: int = start + window_frames
            weights: np.ndarray = counts[start:stop]
            if weights.sum() == 0:
                continue

            # Weight by valid pixel counts, so a partially missing frame contributes
            # only its available samples to the pooled mean and variance.
            mean: float = float(np.average(means[start:stop], weights=weights))

            # Pooled variance includes both within-frame variance and differences
            # between each frame's mean and the overall window mean.
            sd: float = float(np.sqrt(np.average(
                variances[start:stop] + (means[start:stop] - mean) ** 2, weights=weights
            )))

            # Map the window mean to gray (127), and two standard deviations
            # below/above it to black/white. The two sides span 127 and 128 levels.
            # Constant channels keep 127; missing pixels become black afterward.
            values = video_maps[index, ..., channel].astype(np.float64)
            valid: np.ndarray = np.isfinite(values)
            scaled: np.ndarray = np.full(values.shape, 127.0)
            if sd > 0:
                centered: np.ndarray = (values[valid] - mean) / (2 * sd)
                scaled[valid] = 127 + centered * np.where(centered >= 0, 128, 127)
            scaled[~valid] = 0
            frame[index, ..., channel] = np.rint(np.clip(scaled, 0, 255)).astype(np.uint8)

    if verbose:

        # Show the middle frame with its original coverage and converted values.
        display_index: int = len(maps) // 2
        before: np.ndarray = maps[display_index]
        after: np.ndarray = frame[display_index]
        names: tuple[str, ...] = ("L+M", "L−M", "S−(L+M)")
        n_channels: int = before.shape[-1]
        n_rows: int = n_channels + int(n_channels == 3)
        figure: plt.Figure = plt.figure(figsize=(10, 4 * n_rows), constrained_layout=True)
        rows: np.ndarray = figure.subfigures(n_rows, 1, squeeze=False)[:, 0]
        figure.suptitle("Opponent Map to Video Frame Conversion")
        figure.supxlabel("Blue = no finite sample", fontsize=10)
        gray: Colormap = plt.get_cmap("gray").with_extremes(bad="lightsteelblue")

        row: SubFigure
        left: plt.Axes
        right: plt.Axes
        axis: plt.Axes
        for channel, row in enumerate(rows[:n_channels]):
            row.suptitle(names[channel] if channel < len(names) else f"Channel {channel + 1}")
            left, right = row.subplots(1, 2, sharex=True, sharey=True)

            # Use the input coverage for both panels so missing samples stay blue.
            raw: np.ma.MaskedArray = np.ma.masked_invalid(before[..., channel].T)
            display: np.ma.MaskedArray = np.ma.array(after[::-1, :, channel], mask=np.ma.getmaskarray(raw))
            raw_image: AxesImage = left.imshow(raw, origin="lower", cmap=gray)
            byte_image: AxesImage = right.imshow(display, origin="lower", cmap=gray, vmin=0, vmax=255)
            left.set_title("Before")
            right.set_title("After")
            left.set_ylabel("Elevation sample")
            for axis in (left, right):
                axis.set_xlabel("Azimuth sample")
            row.colorbar(raw_image, ax=left, label="Opponent radiance")
            row.colorbar(byte_image, ax=right, label="Display value (uint8)")

        if n_channels == 3:

            # Display all three scaled channels together in the same spatial orientation.
            rgb: NDArray[np.uint8] = after[::-1].copy()
            rgb[~np.isfinite(before).all(axis=-1).T] = (176, 196, 222)  # lightsteelblue
            axis = rows[-1].subplots()
            axis.imshow(rgb, origin="lower")
            axis.set_title("Final image")
            axis.set_xlabel("Azimuth sample")
            axis.set_ylabel("Elevation sample")

        plt.show()

    # Return one image for single-image input, or retain the frame axis for a buffer.
    if single_image:
        return frame[0]

    return frame


def world_fps_from_chunks(input: str | pathlib.Path | np.ndarray) -> float:
    """Return average world-camera FPS from timestamps in seconds.

    Args:
        input: A raw recording directory, or a one-dimensional NumPy timestamp
            array in seconds. Directory inputs always use fill_missing_frames=True;
            all returned timestamps, including interpolated timestamps, are used.

    Returns:
        The reciprocal of the mean frame interval in seconds.

    Raises:
        ValueError: Fewer than two timestamps are provided, timestamps are not
            a finite one-dimensional array, or frame intervals are not positive
            and finite.
        OSError: Recording metadata cannot be read.
    """

    # Load in the timestamps either given the numpy array provided
    # or from the path to the recording chunks, filling in missing frames in this case
    timestamps: np.ndarray = (
        np.asarray(input, dtype=np.float64)
        if isinstance(input, np.ndarray)
        else world_timestamps_from_chunks(
            str(input), convert_to_seconds=True, fill_missing_frames=True
        )
    )

    # Validity checking the timestamps
    if(timestamps.ndim != 1 or timestamps.size < 2):
        raise ValueError("At least two timestamps in a one-dimensional array are required")
    if(not np.all(np.isfinite(timestamps))):
        raise ValueError("All timestamps must be finite")

    # Timestamps must be monotonic
    delta_t: np.ndarray = np.diff(timestamps)
    if(not np.all(np.isfinite(delta_t)) or np.any(delta_t <= 0)):
        raise ValueError("Frame intervals must be finite and positive")

    # Reciprocal seconds gives frames per second; no factor of 60 is needed.
    return float(1.0 / np.mean(delta_t))


def main() -> None:
    """Reserved entry point; no command-line processing is implemented yet.

    Args:
        None.

    Returns:
        None.
    """
    pass


if(__name__ == '__main__'):
    pass
