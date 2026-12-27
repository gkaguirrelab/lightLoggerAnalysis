"""Egocentric video mapping and sensor timestamp loading."""
import os
import sys
import subprocess
import pickle
import time
import warnings
from concurrent.futures import ThreadPoolExecutor
from queue import Queue
from threading import Event
from itertools import zip_longest
from pathlib import Path
from datetime import datetime, timezone
from typing import Literal

import cv2
import h5py
import numpy as np
from scipy.integrate import cumulative_trapezoid
import pandas as pd

from mapper_metadata import (
    MapperMetadata, ParsedMapperMetadata, capture_mapper_output, parse_mapper_output,
)

# Locate shared sensor helpers relative to this module.
library_path: Path = Path(__file__).resolve().parents[2] / "library"
sensor_utility_path: Path = library_path / "sensor_utility"
video_io_path: Path = library_path / "matlabIO" / "python_libraries"

for path in (sensor_utility_path, video_io_path):
    if str(path) not in sys.path:
        sys.path.append(str(path))

import world_util
import ms_util
import video_io


# Import the relocated checkout rather than relying on an old editable install.
egocentric_video_mapper_path: Path = Path(__file__).parent / "egocentric_video_mapper" / "src"
sys.path.insert(0, str(egocentric_video_mapper_path))


class Args:
    """Store mapper options using the attribute names expected by Pupil Labs."""

    def __init__(
        self,
        neon_timeseries_dir: str,
        alternative_vid_path: str,
        output_dir: str,
        mapping_choice: Literal["Fixations", "Gaze", "Both"],
        optic_flow_algorithm: Literal["Lucas-Kanade", "Gunnar Farneback"],
        image_matcher: Literal["Efficient_LOFTR", "LOFTR_indoor"],
        refresh_time_threshold_sec: float,
        render_video_comparison: bool,
        render_video: bool,
    ) -> None:
        """Collect input paths and options for one mapper run.

        Args:
            neon_timeseries_dir: Directory containing the Neon CSV exports.
            alternative_vid_path: World-camera video to map gaze onto.
            output_dir: Directory for mapper results.
            mapping_choice: Whether to map fixations, gaze, or both.
            optic_flow_algorithm: Algorithm for estimating motion between frames.
            image_matcher: Model used to match the two camera views.
            refresh_time_threshold_sec: Seconds between image-matching updates.
            render_video_comparison: Whether to render both camera views together.
            render_video: Whether to render gaze on the alternative video.

        Returns:
            None.

        Notes:
            Attribute names follow the mapper's command-line argument namespace.
        """
        self.neon_timeseries_dir: str = neon_timeseries_dir
        self.alternative_vid_path: str = alternative_vid_path
        self.output_dir: str = output_dir
        self.mapping_choice: Literal["Fixations", "Gaze", "Both"] = mapping_choice
        self.optic_flow_choice: Literal["Lucas-Kanade", "Gunnar Farneback"] = optic_flow_algorithm
        self.matcher: Literal["Efficient_LOFTR", "LOFTR_indoor"] = image_matcher
        try:
            self.refresh_time_thrshld: float | None = refresh_time_threshold_sec
        except NameError:
            self.refresh_time_thrshld = None
        try:
            self.render_comparison_video: bool = render_video_comparison
        except NameError:
            self.render_comparison_video = False
        try:
            self.render_video: bool = render_video
        except NameError:
            self.render_video = False


def convert_avi_to_mp4(input_path: str, output_path: str) -> None:
    """Convert an AVI video to an H.264 MP4 for the mapper.

    Args:
        input_path: Source AVI file.
        output_path: Destination MP4 file.

    Returns:
        None.

    Notes:
        Requires ffmpeg on PATH and overwrites an existing destination.
    """
    cmd: list[str] = [
        "ffmpeg",
        "-y",                     # force overwrite
        "-i", input_path,
        "-c:v", "libx264",
        "-crf", "18",
        "-preset", "slow",
        "-c:a", "aac",
        "-b:a", "192k",
        output_path
    ]

    try:
        result: subprocess.CompletedProcess[str] = subprocess.run(cmd, check=True, capture_output=True, text=True)
    except subprocess.CalledProcessError as e:
        print("FFMPEG FAILED")
        print("STDOUT:")
        print(e.stdout)
        print("STDERR:")
        print(e.stderr)

        raise Exception


def run_egocentric_video_mapper(
    neon_timeseries_dir: str,
    alternative_vid_path: str,
    output_dir: str,
    mapping_choice: Literal["Fixations", "Gaze", "Both"] = "Both",
    refresh_time_threshold_sec: float = 0.5,
    render_video: bool = False,
    render_video_comparison: bool = False,
    optic_flow_algorithm: Literal["Lucas-Kanade", "Gunnar Farneback"] = "Lucas-Kanade",
    image_matcher: Literal["Efficient_LOFTR", "LOFTR_indoor"] = "Efficient_LOFTR",
    show_video_preview: bool = False,
) -> None:
    """Run the egocentric mapper and save its alignment diagnostics.

    Args:
        neon_timeseries_dir: Directory containing the Neon CSV exports.
        alternative_vid_path: GKA world-camera AVI to map gaze onto.
        output_dir: Directory for CSVs, rendered videos, and metadata.
        mapping_choice: Whether to map fixations, gaze, or both.
        refresh_time_threshold_sec: Seconds between image-matching updates.
        render_video: Whether to render gaze on the alternative video.
        render_video_comparison: Whether to render both camera views together.
        optic_flow_algorithm: Algorithm for estimating motion between frames.
        image_matcher: Model used to match the two camera views.
        show_video_preview: Whether to preview the input videos before mapping.

    Returns:
        None.

    Notes:
        Console output remains visible and is captured for alignment diagnostics.
        Successful runs save egocentric_mapper_metadata.pkl beside the CSVs.
        The temporary transcript is always removed; the converted input video
        is removed after a successful run.
    """
    from pupil_labs.egocentric_video_mapper.utils import show_videos_preview
    import pupil_labs.egocentric_video_mapper.__main__ as egocentric_main

    # Show a video preview of the two videos if desired
    if(show_video_preview is True):
        show_videos_preview(neon_timeseries_dir, alternative_vid_path)

    # Convert the world video to MP4 for the Pupil Labs reader.
    temp_output_path: str = os.path.join(output_dir, "temp.mp4")
    os.makedirs(os.path.dirname(temp_output_path), exist_ok=True)
    convert_avi_to_mp4(alternative_vid_path, temp_output_path)

    # Package the args for the egocentric video mapper
    args: Args = Args(
        neon_timeseries_dir,
        temp_output_path,
        output_dir,
        mapping_choice,
        optic_flow_algorithm,
        image_matcher,
        refresh_time_threshold_sec,
        render_video_comparison,
        render_video,
    )

    # Capture console output to recover video alignment quality and timing.
    started_at: str = datetime.now(timezone.utc).isoformat()
    started: float = time.perf_counter()
    with capture_mapper_output() as transcript:

        egocentric_main.main(args)

        # Read while the temporary file is still open; leaving the context deletes it.
        parsed: ParsedMapperMetadata = parse_mapper_output(transcript)


    # Only successful mapper runs reach this point and receive completed metadata.
    metadata: MapperMetadata = {
        **parsed,
        "started_at_utc": started_at,
        "elapsed_seconds": time.perf_counter() - started,
        "status": "completed",
        "inputs": {
            "neon_timeseries_dir": os.fspath(neon_timeseries_dir),
            "alternative_vid_path": os.fspath(alternative_vid_path),
        },
        "settings": {
            "mapping_choice": mapping_choice,
            "refresh_time_threshold_sec": refresh_time_threshold_sec,
            "render_video": render_video,
            "render_video_comparison": render_video_comparison,
            "optic_flow_algorithm": optic_flow_algorithm,
            "image_matcher": image_matcher,
        },
    }
    # Save beside the CSVs so the preprocessing pipeline copies it with the results.
    with open(os.path.join(output_dir, "egocentric_mapper_metadata.pkl"), "wb") as f:
        pickle.dump(metadata, f, protocol=pickle.HIGHEST_PROTOCOL)

    # Remove the temporary video
    os.remove(temp_output_path)

    return


def _interpolate_timestamps(
    timestamps: np.ndarray,
    source: np.ndarray,
    target: np.ndarray,
) -> np.ndarray:
    """Convert timestamps using paired clock samples.

    Args:
        timestamps: Sample times on the source clock.
        source: Validated, increasing source times with at least two samples.
        target: Corresponding target times, one per source sample.

    Returns:
        Array of sample times on the target clock, with the same shape as the input.

    Notes:
        Samples inside the paired interval use linear interpolation. Samples
        outside it use the slope of the first or last pair of clock samples.
    """
    # First, interpolate each timestamp between its surrounding clock samples
    converted: np.ndarray = np.interp(timestamps, source, target)

    # For samples before the recording, extend the first clock interval
    before: np.ndarray = timestamps < source[0]
    first_slope: float = (target[1] - target[0]) / (source[1] - source[0])
    converted[before] = target[0] + (timestamps[before] - source[0]) * first_slope

    # For samples after the recording, extend the last clock interval
    after: np.ndarray = timestamps > source[-1]
    last_slope: float = (target[-1] - target[-2]) / (source[-1] - source[-2])
    converted[after] = target[-1] + (timestamps[after] - source[-1]) * last_slope

    return converted


def align_timestamps(
    gka: dict[str, str | Path | np.ndarray | None],
    neon: dict[str, dict[str, str | Path | np.ndarray]],
) -> dict[str, dict[str, np.ndarray | None] | dict[str, dict[str, np.ndarray]]]:
    """Load sensor timestamps and express every stream in GKA seconds.

    Args:
        gka: Both sensor keys are required. Each accepts a raw recording-number
            directory (str or Path) or a 1D NumPy array of GKA timestamps in seconds.

            - "world": World-camera frame timestamps, including missing-frame entries.
            - "ms": Minispectrometer timestamps before offset correction. Set the
              value to None to skip this stream.

        neon: Supply both groups below as dictionaries keyed by CSV filename stem
            (without the .csv extension). The required keys for each group are:

            - "raw": "3d_eye_states", "gaze", "blinks", "imu", and "world_timestamps".
            - "egocentric_video_mapper_results": "alternative_camera_timestamps"
              and "alternative_camera_gaze".

            Both groups also accept additional timestamp streams. For example,
            preprocessing supplies "cleaned_eye_data" in "egocentric_video_mapper_results".
            Each value is an explicit CSV file path (str or Path)
            or a 1D NumPy array of Neon timestamps in nanoseconds. The "blinks"
            key also accepts an (N, 2) array of start and end timestamps.

    Returns:
        Dictionary with gka and neon entries following the input structure.
        File and directory paths are replaced by NumPy arrays. gka contains world
        and offset-corrected ms timestamps in GKA seconds, with ms left as None when set to None.
        Each Neon CSV entry contains timestamps converted to GKA seconds.
        Single timestamp columns are returned as 1D arrays; blink CSVs return
        an (N, 2) array with start then end times. Other columns are not loaded.

    Raises:
        TypeError: Inputs or their contents have unsupported types.
        KeyError: A required sensor, group, or CSV key is missing.
        FileNotFoundError: A supplied file or directory does not exist.
        NotADirectoryError: A GKA recording path is not a directory.
        IsADirectoryError: A Neon stream points to a directory instead of a CSV file.
        ValueError: A Neon file lacks the .csv extension, an array has the
            wrong number of dimensions, or timestamps are empty or invalid.

    Notes:
        Each GKA world timestamp must correspond to the same video frame as
        its row in alternative_camera_timestamps.csv, including missing frames.
        At least two paired frames are required. Other streams are converted
        by linear interpolation between these clock pairs, with endpoint slopes
        used to extrapolate outside their coverage. MS_TIME_OFFSET from
        ms_util is converted from milliseconds to seconds and added to MS
        timestamps on the GKA clock. MS inputs should not already include
        this correction. Equal array lengths do not
        establish correspondence if either video was trimmed or reordered.
        CSV columns are selected by name and loaded as int64 nanoseconds.
        blinks.csv loads start timestamp [ns] and end timestamp [ns]; other
        CSVs load timestamp [ns]. Array inputs contain only those timestamps.
        All returned timestamps are absolute GKA seconds.
        Array inputs must not contain a header row. World timestamp arrays
        must include missing-frame entries,
        as inserted by world_timestamps_from_chunks for directory inputs.
        Inputs are copied so the caller's dictionaries and arrays are unchanged.
    """

    # First, let's validate the input. Both sensors should be recording dictionaries,
    # that contain either a numpy array that represents the given 
    # item or a path to read it in
    name: str
    value: object
    for name, value in (("gka", gka), ("neon", neon)):
        if(not isinstance(value, dict)):
            raise TypeError(f"{name} must be a dictionary.")


    # The world camera is required. MS should still have a key, but its value
    # can be None when we don't want to load its timestamps
    required_gka_keys: set[str] = {"world", "ms"}
    if(not required_gka_keys.issubset(gka)):
        raise KeyError(f"gka is missing required keys: {sorted(required_gka_keys - gka.keys())}")


    # Let's define a dictionary to store the GKA timestamps for
    # each sensor. This may already be the input if provided
    # as numpy arrays, otherwise, we will have to read them in
    gka_data: dict[str, np.ndarray | None] = {}

    # Let's define a dictionary of helper functions for the GKA case, 
    # this makes it so there is less branching 
    gka_helpers: dict = {'world': world_util.world_timestamps_from_chunks, 
                         "ms": ms_util.ms_timestamps_from_chunks}

    # Now, let's check each sensor and load its timestamps in the same loop
    sensor: str
    sensor_input: str | Path | np.ndarray | None
    timestamps: np.ndarray
    for sensor, sensor_input in gka.items():
        # The MS is optional
        if(sensor == "ms" and sensor_input is None):
            gka_data[sensor] = None
            continue

        # If the input is an array, the timestamps must be 1D
        if(isinstance(sensor_input, np.ndarray)):
            if(sensor_input.ndim != 1):
                raise ValueError(f"gka[{sensor!r}] must be a one-dimensional timestamp array.")

            # If it's a numpy array, we can just copy this right over
            # into the timestamps
            timestamps = sensor_input.copy()

        else:
            # If it's not a numpy array, it must be either a string or Path object
            if(not isinstance(sensor_input, (str, Path))):
                raise TypeError(f"gka[{sensor!r}] must be a directory string, Path, or NumPy array.")

            # If it's a string, convert it to a Path so we can check the directory
            if(isinstance(sensor_input, str)):
                sensor_input = Path(sensor_input)

            # Expand ~ in the path if it exists 
            recording_path: Path = sensor_input.expanduser()

            # Ensure the path exists and it is a directory 
            if(not recording_path.exists()):
                raise FileNotFoundError(f"GKA {sensor} directory does not exist: {recording_path}")

            if(not recording_path.is_dir()):
                raise NotADirectoryError(f"GKA {sensor} path must be a directory: {recording_path}")

            # Let's get the timestamps in seconds from the helper function 
            timestamps = gka_helpers[sensor](str(recording_path))

        # Check the timestamps now that we have copied or loaded this sensor
        if(not np.issubdtype(timestamps.dtype, np.number) or np.iscomplexobj(timestamps)):
            raise TypeError(f"GKA {sensor} timestamps must contain real numbers.")

        if(len(timestamps) == 0 or not np.all(np.isfinite(timestamps))):
            raise ValueError(f"GKA {sensor} timestamps must be nonempty and finite.")

        if(np.any(timestamps[1:] <= timestamps[:-1])):
            raise ValueError(f"GKA {sensor} timestamps must be strictly increasing.")

        # Save the timestamps after checking them
        gka_data[sensor] = timestamps

    # Let's define a dictionary to store the Neon timestamps under their
    # original group and CSV names, whether we copy arrays or read the files
    neon_data: dict[str, dict[str, np.ndarray]] = {}

    # Ensure that the required keys and values are supplied in Neon
    group: str
    filenames: tuple[str, ...]
    required_neon_files: dict[str, tuple[str, ...]] = {
        "raw": (
            "3d_eye_states", "gaze", "blinks", "imu", "world_timestamps",
        ),
        "egocentric_video_mapper_results": (
            "alternative_camera_timestamps", "alternative_camera_gaze",
        ),
    }
    for group, filenames in required_neon_files.items():
        if(group not in neon):
            raise KeyError(f"neon is missing the {group} dictionary.")

        if(not isinstance(neon[group], dict)):
            raise TypeError(f"neon[{group!r}] must be a dictionary.")

        missing_files: set[str] = set(filenames) - neon[group].keys()
        if(missing_files):
            raise KeyError(f"neon[{group!r}] is missing CSV keys: {sorted(missing_files)}")

        # Keep this group's loaded timestamps together in the output dictionary
        neon_data[group] = {}

        filename: str
        csv_input: str | Path | np.ndarray
        for filename, csv_input in neon[group].items():
            # If the input is an array, the timestamps must be 1D, except
            # for blink start/end pairs which can have two columns
            if(isinstance(csv_input, np.ndarray)):
                if(csv_input.ndim != 1 and not (
                    filename == "blinks" and csv_input.ndim == 2 and csv_input.shape[1] == 2
                )):
                    raise ValueError(f"neon[{group!r}][{filename!r}] must be 1D, or (N, 2) for blink start/end pairs.")

                # If the CSV is already a numpy array, just copy it over
                timestamps = csv_input.copy()

            else:
                if not isinstance(csv_input, (str, Path)):
                    raise TypeError(f"neon[{group!r}][{filename!r}] must be a CSV file path or NumPy array.")

                # Each Neon stream must point directly to its CSV file.
                csv_path: Path = Path(csv_input).expanduser()
                if csv_path.is_dir():
                    raise IsADirectoryError(f"Expected a CSV file for {filename}, got directory {csv_path}")
                if not csv_path.is_file():
                    raise FileNotFoundError(f"Missing Neon CSV for {filename} at {csv_path}")
                if csv_path.suffix.lower() != ".csv":
                    raise ValueError(f"Expected a .csv file for {filename}, got {csv_path}")

                # Read in the CSV and convert to numpy
                cols_to_use: list[str] = ["timestamp [ns]"] if filename != "blinks" else ["start timestamp [ns]", "end timestamp [ns]"]
                csv_table: pd.DataFrame = pd.read_csv(csv_path, usecols=cols_to_use, dtype=np.int64)
                timestamps = csv_table[cols_to_use].to_numpy()

                # Keep blink start and end together. Other files only need
                # a flat vector containing their timestamp column
                if(len(cols_to_use) == 1):
                    timestamps = timestamps.flatten()

            # Check the timestamps as soon as each CSV is loaded
            if(not np.issubdtype(timestamps.dtype, np.number) or np.iscomplexobj(timestamps)):
                raise TypeError(f"{filename} timestamps must contain real numbers.")

            if(not np.all(np.isfinite(timestamps))):
                raise ValueError(f"{filename} timestamps must be finite.")

            if(np.any(timestamps[1:] <= timestamps[:-1])):
                raise ValueError(f"{filename} timestamps must be strictly increasing.")

            # Each blink should end at or after its starting timestamp
            if(filename == "blinks" and timestamps.ndim == 2):
                if(np.any(timestamps[:, 1] < timestamps[:, 0])):
                    raise ValueError("Blink end timestamps must not precede their starts.")

            # The two world vectors must describe the same video frames
            if(filename == "alternative_camera_timestamps"):
                if(len(timestamps) != len(gka_data["world"])):
                    raise ValueError("GKA world and mapped world timestamps must have the same number of frames.")

                if(len(timestamps) < 2):
                    raise ValueError("Clock interpolation requires at least two paired world frames.")

            # Save the loaded in timestamps
            neon_data[group][filename] = timestamps


    # Now that we have the data, let's pair each world frame between
    # the GKA and Neon clocks
    world_timestamps_gka_s: np.ndarray = gka_data["world"]
    ms_timestamps_gka_s: np.ndarray | None = gka_data["ms"]
    world_timestamps_neon_ns: np.ndarray = neon_data["egocentric_video_mapper_results"]["alternative_camera_timestamps"]

    # Subtract the first timestamp on each clock so interpolation uses small
    # relative times. Subtract Neon nanoseconds before converting to seconds
    first_world_timestamp_gka_s: float = world_timestamps_gka_s[0]
    first_world_timestamp_neon_ns: int | float = world_timestamps_neon_ns[0]

    world_elapsed_gka_s: np.ndarray = world_timestamps_gka_s - first_world_timestamp_gka_s
    world_elapsed_neon_s: np.ndarray = (world_timestamps_neon_ns - first_world_timestamp_neon_ns) / 1e9

    # World is already on the GKA clock. MS shares that clock, so only its
    # calibration offset needs to be applied, once, in seconds
    if(ms_timestamps_gka_s is not None):
        gka_data["ms"] = ms_timestamps_gka_s + ms_util.MS_TIME_OFFSET / 1000


    # Then, iterate over each filename for the Neon and
    # express this in GKA time by getting first its relative
    # time, then interpolating between the paired world timestamps
    for group, files in neon_data.items():
        for filename, timestamps in files.items():

            # Subtract before converting to seconds so we keep the precision
            # of the original nanosecond timestamps
            elapsed_s: np.ndarray = (timestamps - first_world_timestamp_neon_ns) / 1e9
            
            # Interpolate each timestamp and keep the original CSV row shape,
            # including the two columns for blink start and end times.
            converted: np.ndarray = _interpolate_timestamps(elapsed_s, world_elapsed_neon_s, world_elapsed_gka_s)
            if converted.shape != timestamps.shape:
                raise ValueError(f"Aligned timestamps must match the source rows for {filename}.csv")
            timestamps = converted

            neon_data[group][filename] = first_world_timestamp_gka_s + timestamps

    # Return the loaded inputs using the same sensor and CSV names
    return {
        "gka": gka_data,
        "neon": neon_data,
    }


def adjust_alignment_from_roll(
    imu: pd.DataFrame | h5py.Group,
    neon_world_timestamps: np.ndarray,
    neon_world_frames: str | Path | np.ndarray | h5py.Dataset | None,
    gka_world_timestamps: np.ndarray,
    gka_world_frames: str | Path | np.ndarray | h5py.Dataset | None,
    verbose: bool=True,
    *,
    reference: Literal["scene", "imu"]="scene",
    scene_frame_step: int=1,
    world_frame_step: int=4,
    scene_scale: float=0.5,
    world_scale: float=1.0,
    num_features: int=2000,
    min_inliers: int=50,
    max_lag_s: float=0.2,
    block_duration: float=60.0,
    min_block_correlation: float=0.6,
    time_range_s: tuple[float, float]=(-np.inf, np.inf),
    num_bootstraps: int=200,
    segment_duration: float=2.0,
    good_se_ms: float=2.0,
    poor_se_ms: float=5.0,
    rotation: dict | None=None,
    buffer_size: int=100,
    random_seed: int=42,
) -> dict:
    """Adjust the alignment of the IMU and both world videos using head roll.

    Args:
        imu: DataFrame with gkaTime and gyro y [deg/s] columns, or an open
            Neon/IMU group with commonTUncorrected and the gyroYDegS field
            of its data dataset. Both inputs use aligned timestamps in seconds.
        neon_world_timestamps: One GKA timestamp in seconds per Neon scene frame.
        neon_world_frames: Path to the Neon scene MP4, a frame-first NumPy array, or an HDF5 dataset.
        gka_world_timestamps: One GKA timestamp in seconds per GKA world frame.
        gka_world_frames: Path to the GKA world AVI, a frame-first NumPy array, or an HDF5 dataset.
        verbose: Print the number of frames validated and the estimated clock corrections.
        reference: Clock to keep fixed, either the Neon scene camera or the IMU.
        scene_frame_step, world_frame_step: Compare frames this many indices apart.
        scene_scale, world_scale: Resize each camera's frames before finding features.
        num_features: Maximum number of ORB features to keep per frame.
        min_inliers: Minimum number of matches supporting a rotation estimate.
        max_lag_s: Search up to this many seconds in each direction.
        block_duration: Seconds per block used to estimate clock drift.
        min_block_correlation: Minimum absolute correlation for a usable block.
        time_range_s: Start and end of the analysis in GKA seconds, inclusive.
        num_bootstraps: Number of resamples used to estimate the lag uncertainty.
        segment_duration: Seconds of contiguous samples in a bootstrap segment.
        good_se_ms, poor_se_ms: Quality thresholds for the median standard error in ms.
        rotation: Reuse a previous result's rotation dictionary. Both videos can then be None.
        buffer_size: Maximum number of grayscale frames queued when decoding a video path.
        random_seed: Seed for frame matching and bootstrap resampling for this recording.

    Returns:
        A dictionary with the corrected timestamps (sceneTimeS, worldTimeS, imuTimeS),
        both camera fits (offsetScene, offsetWorld), the direct video comparison
        (worldMinusSceneS), rotation measurements, uncertainty and calculation settings.

    Notes:
        Keep HDF5 files open for the entire call. Datasets are indexed one
        frame at a time, with frame i corresponding to timestamp i.
        As in alignClocksFromRoll.m, scene refers to Neon and world refers to GKA.
        By default we keep the Neon scene timestamps fixed since gaze uses this clock.
    """

    assert reference in ("scene", "imu"), f"Expected scene or imu, got {reference=}"
    assert time_range_s[0] <= time_range_s[1], f"Expected increasing limits, got {time_range_s=}"
    for value in (scene_frame_step, world_frame_step, num_features, buffer_size, num_bootstraps):
        assert isinstance(value, (int, np.integer)) and value > 0, f"Expected a positive integer, got {value}"
    for value in (scene_scale, world_scale, max_lag_s, block_duration, segment_duration, good_se_ms, poor_se_ms):
        assert np.isfinite(value) and value > 0, f"Expected a positive finite value, got {value}"

    # Read only the timestamps and roll rate needed for each IMU sample.
    imu_timestamps: np.ndarray
    imu_roll_rate: np.ndarray
    if isinstance(imu, h5py.Group):
        for name in ("commonTUncorrected", "data"):
            if not isinstance(imu.get(name), h5py.Dataset):
                raise ValueError(f"Expected an IMU dataset at {imu.name}/{name}")
        data: h5py.Dataset = imu["data"]
        if "gyroYDegS" not in (data.dtype.names or ()):
            raise ValueError(f"Missing gyroYDegS field in {data.name}")
        imu_timestamps = imu["commonTUncorrected"][:].astype(float, copy=False)
        imu_roll_rate = data.fields("gyroYDegS")[:].astype(float, copy=False)
    elif isinstance(imu, pd.DataFrame):
        for column in ("gkaTime", "gyro y [deg/s]"):
            assert column in imu.columns, f"Missing {column} in IMU table with columns {imu.columns.tolist()}"
        imu_timestamps = imu["gkaTime"].to_numpy(dtype=float)
        imu_roll_rate = imu["gyro y [deg/s]"].to_numpy(dtype=float)
    else:
        raise TypeError(f"Expected imu to be a pandas DataFrame or HDF5 group, got {type(imu)}")

    if imu_roll_rate.ndim != 1 or imu_roll_rate.shape != imu_timestamps.shape:
        raise ValueError(f"Expected one IMU roll rate per timestamp, got {imu_roll_rate.shape} and {imu_timestamps.shape}")
    assert np.all(np.isfinite(imu_roll_rate)), "IMU roll rates must be finite"

    # Check the timestamps for all three sensors before loading the frame buffers.
    for sensor, timestamps, frames, extension in (
        ("IMU", imu_timestamps, None, None),
        ("Neon", neon_world_timestamps, neon_world_frames, ".mp4"),
        ("GKA", gka_world_timestamps, gka_world_frames, ".avi"),
    ):
        # Each sensor needs a nonempty, one-dimensional NumPy array of times.
        if not isinstance(timestamps, np.ndarray):
            raise TypeError(f"Expected a NumPy array for {sensor} timestamps, got {type(timestamps)}")

        assert timestamps.ndim == 1 and timestamps.size > 0, (
            f"Expected a nonempty {sensor} time vector, got {timestamps.shape=}"
        )

        # Check that each sensor's timestamps are finite and strictly increasing.
        assert np.all(np.isfinite(timestamps)), f"{sensor} timestamps must be finite"
        # Use Python integers for integer clocks to avoid overflow when subtracting.
        if np.issubdtype(timestamps.dtype, np.integer):
            timestamps = timestamps.astype(object)
        assert np.all(np.diff(timestamps) > 0), f"{sensor} timestamps must be strictly increasing"

        # Only the cameras need frames, and only when measuring new rotations.
        if sensor == "IMU" or rotation is not None:
            continue

        # Arrays and open HDF5 datasets expose the frame count without decoding the video.
        if not isinstance(frames, (str, Path, np.ndarray, h5py.Dataset)):
            raise TypeError(f"Expected a path, NumPy array or HDF5 dataset for {sensor} frames, got {type(frames)}")

        num_frames: int
        if isinstance(frames, (np.ndarray, h5py.Dataset)):
            assert frames.ndim > 0, f"Expected a frame axis for {sensor}, got {frames.shape=}"
            num_frames = len(frames)
        else:
            video_path: Path = Path(frames).expanduser()
            assert video_path.suffix.lower() == extension, f"Expected a {sensor} {extension} file, got {video_path}"
            assert video_path.is_file(), f"Expected a video file at {video_path}"

            num_frames = video_io.inspect_video_frame_count(str(video_path))

        assert num_frames == len(timestamps), (
            f"{sensor} has {num_frames} frames and {len(timestamps)} timestamps"
        )
        if verbose:
            print(f"Validated {num_frames} {sensor} world frames and timestamps.")

    # Let's go through one video at a time. At 30 Hz for Neon and 120 Hz
    # for GKA, the default steps give us about 30 comparisons per second.
    rng: np.random.Generator = np.random.default_rng(random_seed)
    start_time, end_time = time_range_s
    rotations: dict = {}

    for camera, timestamps, frames, frame_step, scale in (
        ("scene", neon_world_timestamps, neon_world_frames, scene_frame_step, scene_scale),
        ("world", gka_world_timestamps, gka_world_frames, world_frame_step, world_scale),
    ):
        # If we've already measured the rotations, skip decoding this video.
        if rotation is not None:
            rotations[camera] = rotation[camera]
            continue

        if verbose:
            print(f"Measuring rotation in the {camera} video")

        # Save the midpoint and duration of each pair so we can later
        # calculate how far the IMU rotated during that same interval.
        in_range = (timestamps >= start_time) & (timestamps <= end_time)
        frame_indices: np.ndarray = np.flatnonzero(in_range)[::frame_step]
        assert frame_indices.size, f"No {camera} frames in {time_range_s=}"
        times: np.ndarray = timestamps[frame_indices].astype(float)
        num_pairs: int = len(times) - 1
        roll: np.ndarray = np.full(num_pairs, np.nan)
        inliers: np.ndarray = np.zeros(num_pairs, dtype=int)

        # For arrays that aren't already 8-bit, use one brightness range
        # across the video so the same features stay visible between frames.
        limits: np.ndarray | None = None
        if isinstance(frames, (np.ndarray, h5py.Dataset)) and frames.dtype != np.uint8:
            limits = _video_brightness_limits(frames, frame_indices)

        detector = cv2.ORB_create(nfeatures=2 * num_features, nlevels=4)
        matcher = cv2.BFMatcher(cv2.NORM_HAMMING)
        previous_features = None
        with ThreadPoolExecutor(max_workers=1) as executor:
            producer = None
            if isinstance(frames, (str, Path)):
                # Decode from frame zero, even for a later time window, to avoid MP4 seeks.
                video_path = str(Path(frames).expanduser())
                frame_queue = Queue(maxsize=buffer_size)
                stop = Event()
                producer = executor.submit(
                    video_io.destruct_video, video_path, end_frame=int(frame_indices[-1]) + 1,
                    is_grayscale=True, q=frame_queue, stop_event=stop,
                )
                next_index = 0
                stream_ended = False

            try:
                for index, frame_index in enumerate(frame_indices):
                    if producer is None:
                        frame = frames[frame_index]
                    else:
                        while next_index <= frame_index:
                            frame = frame_queue.get()
                            if frame is None:
                                stream_ended = True
                                producer.result()
                                raise RuntimeError(f"Could not read frame {next_index} from {video_path}")
                            next_index += 1

                    # Keep the previous frame's features across buffer boundaries.
                    # This lets us compare the first frame in a new buffer with the
                    # last sampled frame in the previous one.
                    current_features = _frame_features(frame, scale, limits, detector, num_features)
                    del frame

                    if previous_features is not None and current_features is not None:
                        angle, num_inliers = _match_frame_rotation(previous_features, current_features, matcher, rng)
                        inliers[index - 1] = num_inliers

                        # Leave unreliable measurements as NaN.
                        if num_inliers >= min_inliers:
                            roll[index - 1] = angle

                    previous_features = current_features
                    if verbose and index and index % 1000 == 0:
                        print(f"  Measured {index} of {num_pairs} frame pairs")

            finally:
                if producer is not None and not stream_ended:
                    # Free queue space if feature extraction failed while decoding.
                    stop.set()
                    while frame_queue.get() is not None:
                        pass
                    producer.result()

        rotations[camera] = {
            "timeS": (times[1:] + times[:-1]) / 2,
            "dtS": np.diff(times),
            "dRollDeg": roll,
            "nInliers": inliers,
        }

    # Now let's integrate the IMU roll rate. Subtracting two cumulative
    # angles gives us the change in roll between those two timestamps.
    cumulative_roll: np.ndarray = cumulative_trapezoid(imu_roll_rate, imu_timestamps, initial=0)

    # For each camera, find the time shift that best matches the IMU roll.
    # Search both directions in 1 ms increments.
    lags: np.ndarray = np.arange(-max_lag_s, max_lag_s + 1e-12, 0.001)
    offsets: dict = {}
    for camera in ("scene", "world"):
        offsets[camera] = _lag_to_imu(
            rotations[camera], imu_timestamps, cumulative_roll, lags, block_duration,
            min_block_correlation, segment_duration, num_bootstraps, rng, time_range_s
        )

    # Check the result by comparing the two videos without using the IMU.
    scene_offset: dict = offsets["scene"]
    world_offset: dict = offsets["world"]
    direct_lag, direct_corr, direct_se = _direct_roll_lag(
        rotations["scene"], rotations["world"], lags, segment_duration, num_bootstraps, rng, time_range_s
    )

    # Apply the fit to every timestamp, including frames outside the analysis window.
    world_times = gka_world_timestamps + world_offset["fitFun"](gka_world_timestamps)
    if reference == "imu":
        scene_times = neon_world_timestamps + scene_offset["fitFun"](neon_world_timestamps)
        imu_times = imu_timestamps.copy()
    else:
        # Both offsets are relative to the IMU. Subtract the Neon offset
        # to put the GKA and IMU timestamps on the Neon scene clock.
        scene_times = neon_world_timestamps.copy()
        world_times -= scene_offset["fitFun"](gka_world_timestamps)
        imu_times = imu_timestamps - scene_offset["fitFun"](imu_timestamps)

    uncertainty: dict = _summarize_roll_uncertainty(
        scene_offset, world_offset, direct_lag, direct_corr, direct_se, gka_world_timestamps,
        block_duration, reference, good_se_ms, poor_se_ms
    )

    if verbose:
        for camera, offset in (("Neon", scene_offset), ("GKA", world_offset)):
            print(f"{camera} lag relative to IMU: {1000 * offset['intercept']:.2f} +/- "
                  f"{1000 * offset['seMidS']:.2f} ms, drift {60000 * offset['slope']:.2f} ms/min "
                  f"({offset['used'].sum()} of {len(offset['used'])} blocks)")
        print(f"GKA minus Neon: {1000 * uncertainty['worldMinusSceneViaImuS']:.2f} ms via IMU, "
              f"{1000 * direct_lag:.2f} ms direct (z = {uncertainty['consistencyZ']:.2f})")
        print(f"GKA correction SE: median {1000 * uncertainty['worldCorrectionSEMedianS']:.2f} ms, "
              f"max {1000 * uncertainty['worldCorrectionSEMaxS']:.2f} ms. Quality: {uncertainty['quality']}")

    return {
        "sceneTimeS": scene_times, "worldTimeS": world_times, "imuTimeS": imu_times,
        "offsetScene": scene_offset, "offsetWorld": world_offset,
        "worldMinusSceneS": direct_lag, "uncertainty": uncertainty, "rotation": rotations,
        "info": {
            "date": datetime.now(timezone.utc), "reference": reference, "blockS": block_duration,
            "sceneFrameStep": scene_frame_step, "worldFrameStep": world_frame_step,
            "sceneScale": scene_scale, "worldScale": world_scale, "timeRangeS": time_range_s,
            "goodSEms": good_se_ms, "poorSEms": poor_se_ms, "bufferSize": buffer_size,
            "maxLagS": max_lag_s, "minBlockCorr": min_block_correlation, "nBoot": num_bootstraps,
            "bootSegmentS": segment_duration, "nFeatures": num_features, "minInliers": min_inliers,
            "randomSeed": random_seed,
        },
    }


CLOCK_ALIGNMENT_PATH: Path = Path(__file__).resolve().parents[3] / "derived" / "cameraClockAlignment.mat"


def load_clock_alignment(path: str | Path = CLOCK_ALIGNMENT_PATH) -> dict:
    """Read the pooled walking-recording clock lag and drift made by defineCameraClockAlignment.m.

    Args:
        path: The derived .mat file.

    Returns:
        Dictionary with "Neon" and "GKA", each holding lagMs and driftMsPerMin
        (lag relative to the IMU at the first Neon scene frame), plus
        timeOrigin, dateCreated, nRecordings, nSubjects and the file path.

    Raises:
        FileNotFoundError: The file does not exist.
        ValueError: The file lacks the expected fields or values are not finite.
    """

    import scipy.io

    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"Missing clock alignment file: {path}")

    stored = scipy.io.loadmat(path, squeeze_me=True, struct_as_record=False)
    if "cameraClockAlignment" not in stored:
        raise ValueError(f"No cameraClockAlignment variable in {path}")
    source = stored["cameraClockAlignment"]
    if getattr(source, "timeOrigin", None) != "first Neon scene frame":
        raise ValueError(f"{path} was not made by defineCameraClockAlignment.m (no timeOrigin field)")

    alignment: dict = {"path": str(path)}
    for camera in ("Neon", "GKA"):
        fields = getattr(source, camera)
        values = {name: float(getattr(fields, name)) for name in ("lagMs", "driftMsPerMin")}
        if not all(np.isfinite(value) for value in values.values()):
            raise ValueError(f"Non-finite {camera} lag or drift in {path}: {values}")
        alignment[camera] = values
    alignment["timeOrigin"] = str(source.timeOrigin)
    alignment["dateCreated"] = str(source.dateCreated)
    alignment["nRecordings"] = int(source.nRecordings)
    alignment["nSubjects"] = int(source.nSubjects)
    return alignment


def clock_alignment_lag_s(alignment: dict, camera: Literal["Neon", "GKA"], times_s: np.ndarray, origin_s: float) -> np.ndarray:
    """Lag in seconds that puts a camera's timestamps on the IMU clock.

    lag(t) = lagMs + driftMsPerMin * (t - origin) / 60, converted to seconds,
    with t on the commonTUncorrected clock and origin the recording's first
    Neon scene frame. Matches defineCameraClockAlignment.m.
    """

    values: dict = alignment[camera]
    elapsed_s: np.ndarray = np.asarray(times_s, dtype=float) - origin_s
    return (values["lagMs"] + values["driftMsPerMin"] * elapsed_s / 60) / 1000


def apply_clock_alignment(
    alignment: dict,
    scene_times: np.ndarray,
    world_times: np.ndarray,
    imu_times: np.ndarray,
    ms_times: np.ndarray | None = None,
) -> dict:
    """Correct the world, IMU and MS clocks with the derived lag and drift.

    The Neon scene clock stays fixed, as in adjust_alignment_from_roll with
    reference="scene": IMU = t - lag_Neon(t); GKA world and MS =
    t + lag_GKA(t) - lag_Neon(t). The origin is scene_times[0].

    Returns:
        Dictionary with sceneTimeS, worldTimeS, imuTimeS, msTimeS (None
        without MS) and originS.
    """

    origin_s: float = float(scene_times[0])

    def on_scene_clock(times: np.ndarray, camera_lag: bool) -> np.ndarray:
        times = np.asarray(times, dtype=float)
        corrected = times - clock_alignment_lag_s(alignment, "Neon", times, origin_s)
        if camera_lag:
            corrected = corrected + clock_alignment_lag_s(alignment, "GKA", times, origin_s)
        return corrected

    return {
        "sceneTimeS": np.asarray(scene_times, dtype=float).copy(),
        "worldTimeS": on_scene_clock(world_times, True),
        "imuTimeS": on_scene_clock(imu_times, False),
        "msTimeS": None if ms_times is None else on_scene_clock(ms_times, True),
        "originS": origin_s,
    }


def _video_brightness_limits(frames: np.ndarray | h5py.Dataset, frame_indices: np.ndarray) -> np.ndarray:
    """Estimate the 1st and 99th percentiles using 25 frames spread across the video."""
    samples: list[np.ndarray] = []
    for index in np.floor(np.linspace(0, len(frame_indices) - 1, 25) + 0.5).astype(int):
        gray: np.ndarray = _grayscale(frames[frame_indices[index]]).ravel(order="F")
        pixels: np.ndarray = gray[np.isfinite(gray)]
        samples.append(pixels[::max(1, len(pixels) // 2000)])

    sample_pixels: np.ndarray = np.concatenate(samples)
    if not sample_pixels.size:
        return np.array([0, 0])
    return np.percentile(sample_pixels, [1, 99], method="hazen")


def _grayscale(frame: np.ndarray) -> np.ndarray:
    """Convert RGB frames to grayscale and leave single-channel frames alone."""
    if frame.ndim == 2:
        return frame
    if frame.shape[2] == 1:
        return frame[:, :, 0]
    if frame.dtype == np.uint8:
        return cv2.cvtColor(frame, cv2.COLOR_RGB2GRAY)
    return frame @ np.array([0.298936, 0.587043, 0.114021])


def _frame_features(
    frame: np.ndarray,
    scale: float,
    limits: np.ndarray | None,
    detector: cv2.ORB,
    num_features: int,
) -> tuple[np.ndarray, np.ndarray] | None:
    """Find ORB points and descriptors distributed across the camera image."""

    gray: np.ndarray = _grayscale(frame)
    if limits is not None:
        missing: np.ndarray = ~np.isfinite(gray)
        if missing.all() or limits[0] == limits[1]:
            return None

        # Fill uncovered pixels down each column, then across each row.
        # A hard black border would introduce features at the camera edge.
        if missing.any():
            gray = gray.astype(float)
            gray[missing] = np.nan
            for lines in (gray.T, gray):
                for line in lines:
                    valid = np.flatnonzero(np.isfinite(line))
                    if not valid.size or valid.size == len(line):
                        continue
                    missing_indices = np.flatnonzero(np.isnan(line))
                    # Halfway between two valid pixels, choose the next one.
                    midpoints = (valid[:-1] + valid[1:]) / 2
                    nearest = np.searchsorted(midpoints, missing_indices, side="right")
                    line[missing_indices] = line[valid[nearest]]

        gray = np.clip(np.round(255 * (gray - limits[0]) / (limits[1] - limits[0])), 0, 255).astype(np.uint8)

    if scale != 1:
        gray = cv2.resize(gray, None, fx=scale, fy=scale, interpolation=cv2.INTER_AREA)

    points = detector.detect(gray, None)
    if len(points) < 20:
        return None

    # Take the strongest point in each grid cell first, then the second
    # strongest, and so on. This keeps one textured object from dominating.
    if len(points) > num_features:
        cell_size: float = np.sqrt(gray.size / num_features)
        cells: dict = {}
        for point in sorted(points, key=lambda point: point.response, reverse=True):
            x, y = point.pt
            cell = (int(x / cell_size), int(y / cell_size))
            cells.setdefault(cell, []).append(point)
        points = [point for layer in zip_longest(*cells.values()) for point in layer if point is not None]
        points = points[:num_features]

    points, descriptors = detector.compute(gray, points)
    if descriptors is None or len(points) < 2:
        return None
    return cv2.KeyPoint_convert(points), descriptors


def _match_frame_rotation(
    previous: tuple[np.ndarray, np.ndarray],
    current: tuple[np.ndarray, np.ndarray],
    matcher: cv2.BFMatcher,
    rng: np.random.Generator,
) -> tuple[float, int]:
    """Fit a similarity transform to unique matches and return its rotation in degrees."""

    previous_points, previous_descriptors = previous
    current_points, current_descriptors = current

    # A match must be clearly better than the next closest descriptor.
    # If several points match the same target, keep the closest match.
    matches: dict[int, cv2.DMatch] = {}
    for best, second in matcher.knnMatch(previous_descriptors, current_descriptors, k=2):
        if best.distance >= 0.8 * second.distance:
            continue
        if best.trainIdx not in matches or best.distance < matches[best.trainIdx].distance:
            matches[best.trainIdx] = best

    if len(matches) < 20:
        return np.nan, 0

    # Represent a pixel as x + iy. Multiplying by a complex number rotates
    # and scales the image, and adding a constant translates it.
    source = previous_points[[match.queryIdx for match in matches.values()]] @ np.array([1, 1j])
    target = current_points[list(matches)] @ np.array([1, 1j])

    # MSAC fits a transform from two points at a time. Cap each error at
    # 1.5 pixels so a single bad match cannot dominate the fit.
    best_score: float = np.inf
    inliers: np.ndarray = np.zeros(len(source), dtype=bool)
    num_trials: int = 1000
    for trial, (first, second) in enumerate(rng.integers(len(source), size=(num_trials, 2))):
        if trial >= num_trials:
            break
        if source[first] == source[second] or target[first] == target[second]:
            continue

        factor = (target[second] - target[first]) / (source[second] - source[first])
        predicted = factor * (source - source[first]) + target[first]
        errors = np.abs(predicted - target)
        score = np.sum(np.minimum(errors, 1.5) ** 2)
        if score >= best_score:
            continue

        best_score = score
        inliers = errors <= 1.5
        # Stop once we have a 99% chance of drawing two inliers together.
        fraction: float = inliers.mean()
        if fraction == 1:
            break
        if fraction > 0:
            num_trials = min(num_trials, int(np.ceil(np.log(0.01) / np.log1p(-fraction ** 2))))

    # Remove translation and refit the rotation using all the inliers.
    num_inliers: int = int(inliers.sum())
    if num_inliers < 2:
        return np.nan, num_inliers
    source = source[inliers] - source[inliers].mean()
    target = target[inliers] - target[inliers].mean()
    return float(np.angle(np.vdot(source, target), deg=True)), num_inliers


def _lag_to_imu(
    rotation: dict,
    imu_times: np.ndarray,
    cumulative_roll: np.ndarray,
    lags: np.ndarray,
    block_duration: float,
    min_block_correlation: float,
    segment_duration: float,
    num_bootstraps: int,
    rng: np.random.Generator,
    time_range_s: tuple[float, float],
) -> dict:
    """Estimate one camera's lag relative to the IMU in successive time blocks."""

    # Ignore frame pairs without a reliable rotation measurement.
    valid = np.isfinite(rotation["dRollDeg"])
    valid &= (rotation["timeS"] >= time_range_s[0]) & (rotation["timeS"] <= time_range_s[1])
    times: np.ndarray = rotation["timeS"][valid]
    durations: np.ndarray = rotation["dtS"][valid]
    image_roll: np.ndarray = rotation["dRollDeg"][valid]

    # Keep a partial final block if it covers more than half a block,
    # or if the entire recording is shorter than one block.
    edges: np.ndarray = np.array([])
    if times.size:
        num_complete: int = int((times[-1] - times[0]) / block_duration)
        edges = times[0] + np.arange(num_complete + 1) * block_duration
        if num_complete == 0 or times[-1] - edges[-1] > block_duration / 2:
            edges = np.append(edges, times[-1])

    num_blocks: int = max(0, len(edges) - 1)
    block_times = np.full(num_blocks, np.nan)
    block_lags = np.full(num_blocks, np.nan)
    block_errors = np.full(num_blocks, np.nan)
    block_correlations = np.full(num_blocks, np.nan)
    block_roll_rms = np.full(num_blocks, np.nan)
    block_pair_counts = np.full(num_blocks, np.nan)

    def imu_rotation(midpoints: np.ndarray, intervals: np.ndarray) -> np.ndarray:
        """Subtract the IMU angle at the start of each frame pair from its ending angle."""
        start = np.interp(midpoints - intervals / 2, imu_times, cumulative_roll, left=np.nan, right=np.nan)
        end = np.interp(midpoints + intervals / 2, imu_times, cumulative_roll, left=np.nan, right=np.nan)
        return end - start

    for block in range(num_blocks):
        in_block = (times >= edges[block]) & (times < edges[block + 1])
        if in_block.sum() < 100:
            continue

        # Each row corresponds to a frame pair. Each column is the IMU
        # rotation we would expect for a different shift of the camera clock.
        shifted_times = times[in_block, None] + lags
        imu_roll = imu_rotation(shifted_times, durations[in_block, None])

        # Use the same pairs for every lag, even near the ends of the IMU trace.
        keep = np.all(np.isfinite(imu_roll), axis=1)
        if keep.sum() < 100:
            continue

        segment_length: int = int(np.floor(segment_duration / np.median(durations) + 0.5))
        block_lags[block], block_correlations[block], block_errors[block] = _lag_with_bootstrap(
            image_roll[in_block][keep], imu_roll[keep], lags, segment_length, num_bootstraps, rng
        )

        # Record how much motion we had in this block before any correction.
        zero_lag: int = np.argmin(np.abs(lags))
        roll_rate = imu_roll[keep, zero_lag] / durations[in_block][keep]
        block_roll_rms[block] = np.sqrt(np.mean(roll_rate ** 2))
        block_times[block] = times[in_block].mean()
        block_pair_counts[block] = keep.sum()

    # The two cameras may have different roll signs. A strong negative
    # correlation gives us just as much timing information as a positive one.
    used = (np.abs(block_correlations) >= min_block_correlation) & np.isfinite(block_errors)
    slope, intercept, covariance, midpoint = _weighted_line(block_times[used], block_lags[used], block_errors[used])

    def fitted_lag(time_s: float | np.ndarray) -> float | np.ndarray:
        """Return the correction in seconds at any time on the original clock."""
        return slope * (time_s - midpoint) + intercept

    def standard_error(time_s: float | np.ndarray) -> float | np.ndarray:
        """Propagate uncertainty in the offset and drift to each requested time."""
        elapsed = time_s - midpoint
        return np.sqrt(covariance[0, 0] * elapsed ** 2 + 2 * covariance[0, 1] * elapsed + covariance[1, 1])

    # Compare all measured image rotations with the IMU after applying the fit.
    predicted = imu_rotation(times + fitted_lag(times), durations)
    valid = np.isfinite(predicted)
    predicted = predicted[valid]
    measured = image_roll[valid]
    gain = correlation = np.nan
    if np.any(predicted):
        gain = np.dot(predicted, measured) / np.dot(predicted, predicted)
    if predicted.size and np.ptp(predicted) and np.ptp(measured):
        correlation = np.corrcoef(predicted, measured)[0, 1]

    return {
        "blockTimeS": block_times, "blockLagS": block_lags, "blockLagSE": block_errors,
        "blockCorr": block_correlations, "blockRollRmsDegS": block_roll_rms, "blockNPairs": block_pair_counts,
        "used": used, "intercept": intercept, "slope": slope, "tMidS": midpoint, "coefCov": covariance,
        "fitFun": fitted_lag, "seFun": standard_error, "seMidS": standard_error(midpoint),
        "gain": gain, "corr": correlation,
    }


def _weighted_line(times: np.ndarray, lags: np.ndarray, errors: np.ndarray) -> tuple[float, float, np.ndarray, float]:
    """Fit clock drift and offset, giving more weight to blocks with smaller errors."""

    # Without a reliable block we cannot correct this camera's clock.
    if not len(times):
        warnings.warn("No reliable roll blocks for this camera. Using zero lag.", stacklevel=3)
        return 0.0, 0.0, np.diag([0, np.inf]), 0.0

    # A single block tells us the offset but cannot tell us the drift.
    if len(times) == 1:
        return 0.0, lags[0], np.diag([0, errors[0] ** 2]), times[0]

    # Center the fit on the weighted mean time. The intercept is the lag
    # at this time, and the slope is the change in lag per second.
    weights = 1 / np.maximum(errors, 0.0001) ** 2
    midpoint = np.average(times, weights=weights)
    design = np.column_stack((times - midpoint, np.ones(len(times))))
    weighted_design = design.T * weights
    covariance = np.linalg.inv(weighted_design @ design)
    slope, intercept = covariance @ (weighted_design @ lags)

    # Increase the uncertainty if the fitted line does not explain the
    # variation between blocks as well as the bootstrap errors predict.
    if len(times) > 2:
        residuals = lags - (slope * (times - midpoint) + intercept)
        reduced_chi_squared = np.sum(weights * residuals ** 2) / (len(times) - 2)
        covariance *= max(1, reduced_chi_squared)

    return slope, intercept, covariance, midpoint


def _direct_roll_lag(
    scene: dict,
    world: dict,
    lags: np.ndarray,
    segment_duration: float,
    num_bootstraps: int,
    rng: np.random.Generator,
    time_range_s: tuple[float, float],
) -> tuple[float, float, float]:
    """Compare GKA and Neon roll rates directly as an independent check on the IMU fits."""

    # Both videos need valid samples for interpolation onto a shared 30 Hz grid.
    for camera in (scene, world):
        if np.isfinite(camera["dRollDeg"]).sum() < 2:
            return np.nan, np.nan, np.nan

    start = max(scene["timeS"][0], world["timeS"][0], time_range_s[0]) - lags[0]
    end = min(scene["timeS"][-1], world["timeS"][-1], time_range_s[1]) + lags[0]
    times = start + np.arange(0, end - start + 1e-12, 1 / 30)

    def roll_rate(camera: dict, sample_times: np.ndarray) -> np.ndarray:
        """Interpolate angular velocity only within the camera's measured time range."""
        rate = camera["dRollDeg"] / camera["dtS"]
        valid = np.isfinite(rate)
        return np.interp(sample_times, camera["timeS"][valid], rate[valid], left=np.nan, right=np.nan)

    world_rate = roll_rate(world, times)
    scene_rates = roll_rate(scene, times[:, None] + lags)
    keep = np.isfinite(world_rate) & np.all(np.isfinite(scene_rates), axis=1)
    segment_length = int(np.floor(segment_duration * 30 + 0.5))
    return _lag_with_bootstrap(world_rate[keep], scene_rates[keep], lags, segment_length, num_bootstraps, rng)


def _lag_with_bootstrap(
    signal: np.ndarray,
    shifted_signals: np.ndarray,
    lags: np.ndarray,
    segment_length: int,
    num_bootstraps: int,
    rng: np.random.Generator,
) -> tuple[float, float, float]:
    """Find the strongest correlation and estimate lag uncertainty by resampling segments."""

    num_pairs: int = len(signal)
    if num_pairs < 2 or np.ptp(signal) == 0:
        return np.nan, np.nan, np.nan

    # First measure the lag using all the pairs in the block.
    lag, correlation = _peak_lag(signal, shifted_signals, lags)
    if not np.isfinite(lag):
        return np.nan, np.nan, np.nan

    # Repeat the same calculation with randomly chosen segments. Drawing
    # neighbouring pairs together preserves the smoothness of the roll.
    segment_length = max(2, min(segment_length, num_pairs // 4))
    num_segments: int = int(np.ceil(num_pairs / segment_length))
    bootstrap_lags: np.ndarray = np.empty(num_bootstraps)

    for sample in range(num_bootstraps):
        starts = rng.integers(num_pairs - segment_length + 1, size=num_segments)
        indices = (starts[:, None] + np.arange(segment_length)).ravel()[:num_pairs]
        bootstrap_lags[sample], _ = _peak_lag(signal[indices], shifted_signals[indices], lags)

    # The spread of the resampled lags gives us the standard error in seconds.
    standard_error = np.std(bootstrap_lags, ddof=1 if num_bootstraps > 1 else 0)
    return lag, correlation, standard_error


def _peak_lag(signal: np.ndarray, shifted_signals: np.ndarray, lags: np.ndarray) -> tuple[float, float]:
    """Find the lag with the strongest absolute Pearson correlation."""

    # Compare our signal with each column, one column per candidate lag.
    centered = signal - signal.mean()
    shifted = shifted_signals - shifted_signals.mean(axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        correlations = (centered @ shifted) / (np.linalg.norm(centered) * np.linalg.norm(shifted, axis=0))

    if not np.isfinite(correlations).any():
        return np.nan, np.nan

    # Fit a parabola through the peak and its two neighbours to estimate
    # shifts smaller than the 1 ms spacing between candidate lags.
    peak = np.nanargmax(np.abs(correlations))
    lag = lags[peak]
    if 0 < peak < len(lags) - 1:
        left, center, right = np.abs(correlations[peak - 1:peak + 2])
        curvature = left - 2 * center + right
        if np.isfinite(curvature) and curvature != 0:
            lag += 0.5 * (left - right) / curvature * (lags[1] - lags[0])

    return lag, correlations[peak]


def _summarize_roll_uncertainty(
    scene: dict,
    world: dict,
    direct_lag: float,
    direct_corr: float,
    direct_se: float,
    world_times: np.ndarray,
    block_duration: float,
    reference: str,
    good_se_ms: float,
    poor_se_ms: float,
) -> dict:
    """Compare the two lag estimates and report the reliability of the GKA correction."""

    # The Neon fit contributes uncertainty only when it is our reference.
    errors = world["seFun"](world_times)
    if reference == "scene":
        errors = np.hypot(errors, scene["seFun"](world_times))

    # Compare the direct video estimate with the IMU estimate near the
    # middle of the recording, excluding long stretches without usable roll.
    centers = world["blockTimeS"][world["used"]]
    times = world_times
    if centers.size:
        start = centers.min() - block_duration / 2
        end = centers.max() + block_duration / 2
        times = world_times[(world_times >= start) & (world_times <= end)]

    midpoint = np.median(times if times.size else world_times)
    via_imu = world["fitFun"](midpoint) - scene["fitFun"](midpoint)
    via_imu_se = np.hypot(world["seFun"](midpoint), scene["seFun"](midpoint))
    combined_se = np.hypot(via_imu_se, direct_se)
    consistency = (direct_lag - via_imu) / combined_se if combined_se > 0 else np.nan

    # A good result needs at least two reliable blocks per camera and
    # agreement between the two estimates within three standard errors.
    median_error = np.nanmedian(errors)
    num_blocks = min(scene["used"].sum(), world["used"].sum())
    if not num_blocks or not np.isfinite(median_error) or median_error > poor_se_ms / 1000:
        quality = "poor"
    elif median_error <= good_se_ms / 1000 and num_blocks >= 2 and abs(consistency) < 3:
        quality = "good"
    else:
        quality = "marginal"

    return {
        "worldCorrectionSES": errors, "worldCorrectionSEMedianS": median_error,
        "worldCorrectionSEMaxS": errors.max(), "worldMinusSceneViaImuS": via_imu,
        "worldMinusSceneViaImuSE": via_imu_se, "worldMinusSceneDirectS": direct_lag,
        "worldMinusSceneDirectSE": direct_se, "directCorr": direct_corr, "consistencyZ": consistency,
        "blocksUsedScene": scene["used"].sum(), "blocksUsedWorld": world["used"].sum(), "quality": quality,
    }
