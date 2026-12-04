"""Egocentric video mapping and sensor timestamp loading."""
import os
import sys
import subprocess
import pickle
import time
from pathlib import Path
from datetime import datetime, timezone
from typing import Literal

import numpy as np
import pandas as pd

from mapper_metadata import (
    MapperMetadata, ParsedMapperMetadata, capture_mapper_output, parse_mapper_output,
)

# Locate shared sensor helpers relative to this module.
sensor_utility_path: Path = Path(__file__).resolve().parents[2] / "library" / "sensor_utility"

if str(sensor_utility_path) not in sys.path:
    sys.path.append(str(sensor_utility_path))

import world_util
import ms_util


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
        gka: Dictionary with world and ms keys. Each value is either a string or Path
            pointing to a raw recording-number directory or a one-dimensional
            NumPy array of timestamps in seconds. ms may also be None.
        neon: Dictionary with raw and egocentric_video_mapper_results keys.
            Each contains a dictionary keyed by the filename stem, such as "gaze" for gaze.csv.
            Values are directory strings or Paths containing those exports, or
            one-dimensional NumPy arrays of timestamps in Neon nanoseconds.
            blinks.csv also accepts an (N, 2) array of start/end timestamps.

    Returns:
        Dictionary with gka and neon entries following the input structure.
        Directory strings and Paths are replaced by NumPy arrays. gka contains world
        and offset-corrected ms timestamps in GKA seconds, with ms left as None when omitted.
        Each Neon CSV entry contains timestamps converted to GKA seconds.
        Single timestamp columns are returned as 1D arrays; blink CSVs return
        an (N, 2) array with start then end times. Other columns are not loaded.

    Raises:
        TypeError: Inputs or their contents have unsupported types.
        KeyError: A required sensor, group, or CSV key is missing.
        FileNotFoundError: A supplied directory does not exist.
        NotADirectoryError: A supplied path does not point to a directory.
        ValueError: A CSV cannot be uniquely located or an array has the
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
        All returned timestamps are absolute GKA seconds. The raw dictionary
        requires 3d_eye_states, gaze, blinks, and world_timestamps. Mapper results
        require alternative_camera_timestamps and alternative_camera_gaze.
        Both groups accept additional named timestamp streams.
        CSVs may be nested beneath their supplied directories. Array inputs
        must not contain a header row. World timestamp arrays must include missing-frame entries,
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
            "3d_eye_states", "gaze", "blinks", "world_timestamps",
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
                # If it's not a numpy array, it must be either a string or Path object
                if(not isinstance(csv_input, (str, Path))):
                    raise TypeError(f"neon[{group!r}][{filename!r}] must be a directory string, Path, or NumPy array.")

                # If it's a string, convert it to a Path so we can check the directory
                if(isinstance(csv_input, str)):
                    csv_input = Path(csv_input)

                # Expand ~ in the path if it exists
                csv_directory: Path = csv_input.expanduser()

                # Ensure the path exists and it is a directory
                if(not csv_directory.exists()):
                    raise FileNotFoundError(f"Neon CSV directory does not exist: {csv_directory}")

                if(not csv_directory.is_dir()):
                    raise NotADirectoryError(f"Neon CSV path must be a directory: {csv_directory}")

                # There should only be one matching export beneath this directory
                matches: list[Path] = [path for path in csv_directory.rglob(f"{filename}.csv") if path.is_file()]

                if(len(matches) != 1):
                    raise ValueError(f"Expected one {filename} beneath {csv_directory}; found {len(matches)}.")

                # Read in the CSV and convert to numpy
                cols_to_use: list[str] = ["timestamp [ns]"] if filename != "blinks" else ["start timestamp [ns]", "end timestamp [ns]"]
                csv_table: pd.DataFrame = pd.read_csv(matches[0], usecols=cols_to_use, dtype=np.int64)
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
