"""Utilities that operate on complete light-logger recordings."""

import hashlib
import os
import platform
import re
import shutil
import stat
import subprocess
import sys
import time
from concurrent.futures import Future, ThreadPoolExecutor
from datetime import datetime
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Literal, TextIO
from collections.abc import Iterable, Sequence
from contextlib import ExitStack

import dill
import scipy.io
import pandas as pd
import h5py
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.lines import Line2D
from matplotlib.axes import Axes
from matplotlib.axes._secondary_axes import SecondaryAxis
from matplotlib.collections import QuadMesh
from matplotlib.figure import Figure
from PIL import Image
from natsort import natsorted
from tqdm.auto import tqdm

light_logger_analysis_path: Path = Path(__file__).resolve().parents[3]

sys.path.append(str(light_logger_analysis_path / "code" / "library" / "sensor_utility"))
import ms_util
import world_util

# Resolve the video helpers independently of the caller's working directory.
video_library: Path = light_logger_analysis_path / "code" / "library" / "matlabIO" / "python_libraries"
if str(video_library) not in sys.path:
    sys.path.append(str(video_library))

import video_io

# Resolve the shared clock conversion independently of the working directory.
alignment_library: Path = light_logger_analysis_path / "code" / "alignSensors" / "pythonCode"
if str(alignment_library) not in sys.path:
    sys.path.append(str(alignment_library))

import align_sensors

# Raw world timestamps use nanoseconds; MS timestamps use seconds.
WORLD_NANOSECONDS_TO_SECONDS: float = 1e-9

# Local staging. FLIC_raw and FLIC_data are reached through the NAS mount, where
# each HDF5 operation is a network operation, and a file that has arrived on the
# NAS cannot be edited or renamed while it is synced to the cloud. Output files
# are therefore built on the local disk and sent to the NAS in one copy under
# their final name. These folders are on the local Desktop, as in process_subjects.
DEFAULT_LOCAL_STAGING_DIR: Path = Path.home() / "Desktop"
DEFAULT_TIMING_LOG_DIR: Path = Path.home() / "Desktop" / "FLIC_processing_logs"
COPY_FAILED_DIR: Path = Path.home() / "Desktop" / "FLIC_copy_failed"

# Upper estimate of one processed file's size per world frame, for the free-space
# check (FLIC_0020 walkOutdoor: 11.9 GB for 46,689 frames, about 254 kB per frame).
PROCESSED_BYTES_PER_FRAME_ESTIMATE: int = 400_000


class TimingLog:
    """Timestamped progress and timing lines, printed and optionally saved to a file.

    The log is kept outside the HDF5 outputs so that timing never changes them.
    """

    def __init__(self, path: str | Path | None = None, echo: bool = True) -> None:
        """Open the log.

        Args:
            path: Text file to append to; its folder is created. None keeps no file.
            echo: Also print each line (through tqdm, so progress bars stay intact).
        """
        self.path: Path | None = None if path is None else Path(path)
        self.echo: bool = echo
        self.lines: list[str] = []
        self._file: TextIO | None = None
        if self.path is not None:
            self.path.parent.mkdir(parents=True, exist_ok=True)
            self._file = open(self.path, "a", buffering=1)

    def __call__(self, message: str) -> None:
        """Record one line, prefixed with the local date and time."""
        line: str = f"{datetime.now():%Y-%m-%d %H:%M:%S} {message}"
        self.lines.append(line)
        if self._file is not None:
            self._file.write(line + "\n")
        if self.echo:
            tqdm.write(line)

    def mark(self) -> int:
        """Return the number of lines so far, to save a later section with save_copy."""
        return len(self.lines)

    def save_copy(self, final_path: str | Path, start: int = 0, header_lines: int = 0) -> None:
        """Write the log, or one section of it, to final_path in a single write.

        Used to place a finished log beside the recording's files on the NAS,
        where a file must arrive complete and is never edited again. A failure
        is recorded in this log but not raised: the log is a record, not an output.

        Args:
            final_path: Destination file; its folder must exist.
            start: First line to include (from mark()).
            header_lines: Number of opening lines (e.g. the machine description)
                to include before the section when start is past them.
        """
        lines: list[str] = self.lines[:min(header_lines, start)] + self.lines[start:]
        try:
            Path(final_path).write_text("\n".join(lines) + "\n")
        except OSError as error:
            self(f"could not save the log to {final_path}: {error}")

    def close(self) -> None:
        """Close the log file, if any."""
        if self._file is not None:
            self._file.close()
            self._file = None

    def __enter__(self) -> "TimingLog":
        return self

    def __exit__(self, *exc_info: object) -> None:
        self.close()


def describe_machine() -> str:
    """Return the host name, CPU model and logical CPU count, for timing logs."""
    cpu: str = platform.processor() or platform.machine()
    if sys.platform == "darwin":
        try:
            brand: str = subprocess.run(
                ["sysctl", "-n", "machdep.cpu.brand_string"], capture_output=True, text=True, timeout=5,
            ).stdout.strip()
            cpu = brand or cpu
        except (OSError, subprocess.SubprocessError):
            pass
    return f"{platform.node()} | {cpu} | {os.cpu_count()} logical CPUs | Python {platform.python_version()}"


def check_free_space(directory: str | Path, needed_bytes: int, purpose: str) -> None:
    """Raise OSError if directory's disk has less than needed_bytes free."""
    free: int = shutil.disk_usage(directory).free
    if free < needed_bytes:
        raise OSError(
            f"{purpose} needs about {needed_bytes / 1e9:.0f} GB in {directory}, "
            f"but only {free / 1e9:.0f} GB is free."
        )


def copy_to_nas(
    local_path: str | Path,
    final_path: str | Path,
    keep_local: bool = False,
    log: TimingLog | None = None,
) -> None:
    """Send a finished local file to its final path in one sequential copy.

    The destination is written once, under its final name, and is never
    reopened, renamed or edited afterwards: the NAS makes files unavailable
    while it syncs them to the cloud. Only its size is checked, with stat.

    Args:
        local_path: The finished, closed file on the local disk.
        final_path: Destination, e.g. on /Volumes/FLIC_data. Its folder is created.
        keep_local: Keep the local file after a successful copy (for example so
            later steps can read it locally). Otherwise it is deleted.
        log: Where to report the copy time.

    Raises:
        OSError: The copy failed or the sizes differ. The local file is then moved
            to COPY_FAILED_DIR (so a temporary folder's cleanup cannot remove it),
            and the message names it. A partial file may remain at final_path and
            may need removing by hand.
    """
    local_path = Path(local_path)
    final_path = Path(final_path)
    size: int = local_path.stat().st_size
    start: float = time.perf_counter()
    try:
        final_path.parent.mkdir(parents=True, exist_ok=True)
        # copyfile writes contents only: no metadata or permission changes after the data.
        shutil.copyfile(local_path, final_path)
        copied_size: int = os.stat(final_path).st_size
        if copied_size != size:
            raise OSError(f"copied {copied_size} of {size} bytes")
    except BaseException as error:
        rescue_path: Path = COPY_FAILED_DIR.joinpath(*final_path.parts[-4:])
        rescue_path.parent.mkdir(parents=True, exist_ok=True)
        shutil.move(local_path, rescue_path)
        raise OSError(
            f"Copying {local_path} to {final_path} failed ({error}). The finished file was kept at "
            f"{rescue_path}. A partial file may remain at {final_path} and may need removing by hand."
        ) from error

    elapsed: float = time.perf_counter() - start
    if log is not None:
        log(f"copied {final_path.name} to {final_path.parent} ({size / 1e9:.1f} GB) in {elapsed:.0f} s "
            f"({size / 1e6 / max(elapsed, 1e-9):.0f} MB/s)")
    if not keep_local:
        local_path.unlink()


def group_sensors_files(recording_path: str | Path) -> dict[str, list[tuple[str, str]]]:
    """Return naturally sorted raw metadata/data path pairs for each sensor.

    Args:
        recording_path: String or Path. Directory to scan for world, pupil, and ms filenames.

    Returns:
        Dictionary with W, P, and M keys, each containing a list of
        (metadata_path, data_path) pairs. Missing sensors have empty lists.
        Data names are derived by removing "_metadata" from metadata names;
        this function does not check that the corresponding data files exist.

    Raises:
        OSError: If the recording directory cannot be listed.
    """

    def group_sensor_files(sensor_name: str) -> list[tuple[str, str]]:
        """Find metadata files for one sensor in the enclosing recording directory.

        Args:
            sensor_name: Filename substring to match, such as "world" or "ms".

        Returns:
            Naturally sorted (metadata_path, data_path) pairs. Matching names
            must contain both sensor_name and "metadata".
        """

        # Find each sensor's metadata file and pair it with the data file that
        # has the same name without the "_metadata" suffix.
        return [
            (
                os.path.join(recording_path, filename),
                os.path.join(recording_path, filename.replace("_metadata", "")),
            )
            for filename in natsorted(os.listdir(recording_path))
            if sensor_name in filename and "metadata" in filename
        ]

    # Group all three sensor types by their single-letter sensor identifier.
    return {
        sensor[0].upper(): group_sensor_files(sensor)
        for sensor in ("world", "pupil", "ms")
    }


def string_to_hdf5_field_name(name: str) -> str:
    """Convert a CSV header or metadata key to a camelCase HDF5 field name.

    Args:
        name: Source string, including any units or separators.

    Returns:
        The field name with units retained and separators removed. For example,
        "gyro y [deg/s]" becomes "gyroYDegS". Numeric keys keep their digits.

    Raises:
        ValueError: The string contains no ASCII letters or digits.
    """
    # Split on punctuation and whitespace so a slash in a unit cannot create
    # an unintended HDF5 subgroup. For example, "deg/s" gives ["deg", "s"].
    words: list[str] = re.findall(r"[a-zA-Z0-9]+", name)
    if not words:
        raise ValueError(f"Empty HDF5 field name for {name!r}")

    # Lowercase leading acronyms such as IMU, but preserve internal capitals
    # in existing field names such as commonTCorrected.
    first: str = words[0]
    result: str = first.lower() if first.isupper() else first[0].lower() + first[1:]

    # Capitalize subsequent words, treating acronyms as words (RGB becomes Rgb).
    for word in words[1:]:
        if word.isupper():
            word = word.lower()
        result += word[0].upper() + word[1:]
    return result


def _write_hdf5_metadata(group: h5py.Group, values: dict[str, object]) -> None:
    """Recursively store this run's calibration metadata beneath an HDF5 group.

    Args:
        group: Open destination group; entry names must not already exist.
        values: Dictionary of scalars, arrays, nested dictionaries, or None.
            MATLAB structured/object arrays from scipy.loadmat are supported.

    Returns:
        None. Writes directly into group. Dictionaries and MATLAB structs
        become subgroups; object arrays become numbered entries with a shape
        attribute. Source keys become camelCase HDF5 names. None becomes a
           group with isNone=True. Strings are UTF-8
        datasets; ordinary numeric values keep their NumPy shape and dtype.
        These one-time metadata datasets are not compressed.

    Raises:
        TypeError: A value cannot be represented by the supported HDF5 types.
        ValueError: A name conflicts with an existing group or dataset.
        OSError: HDF5 cannot write to the output file.
    """

    # Examples below assume group is the file's /metadata group.
    # Handle one named dictionary entry at a time.
    for source_name, value in values.items():
        name: str = string_to_hdf5_field_name(source_name)
        # Nested dictionaries need a container rather than an array dataset.
        # {"calibration": {"gain": 2.0}} -> /metadata/calibration/gain = 2.0
        if isinstance(value, dict):
            # Create that container and repeat these same steps for its entries.
            _write_hdf5_metadata(group.create_group(name), value)

        # HDF5 has no direct equivalent of Python's None value.
        # {"optional": None} -> empty /metadata/optional group, isNone=True attribute.
        elif value is None:
            # Mark an empty group so None is distinguishable from missing metadata.
            group.create_group(name).attrs["isNone"] = True
        else:
            # Normalize scalars/lists/arrays so we can inspect their NumPy dtype.
            array: np.ndarray = np.asarray(value)

            # Named fields identify a structured array, often a MATLAB struct.
            # {"fit": np.array([(2.0,)], dtype=[("gain", "f8")])}
            # -> /metadata/fit/gain is the one-element dataset [2.0].
            if array.dtype.names:
                # Turn its fields into dictionary entries and write them recursively.
                _write_hdf5_metadata(group.create_group(name), {
                    field: array[field] for field in array.dtype.names
                })

            # Object arrays may contain cells with different shapes and types.
            # A two-cell object array named "cells", containing [1, 2] and [3],
            # -> /metadata/cells/0 = [1, 2], /metadata/cells/1 = [3];
            # the /metadata/cells group has shape=(2,) as an attribute.
            elif array.dtype.kind == "O":
                # Give this collection its own subgroup.
                child: h5py.Group = group.create_group(name)

                # Preserve the original dimensions before flattening its elements.
                child.attrs["shape"] = array.shape

                # Number the cells in NumPy row-major order; recurse on each value.
                _write_hdf5_metadata(child, {
                    str(index): item for index, item in enumerate(array.flat)
                })

            # NumPy Unicode strings need an explicit HDF5 string encoding.
            # {"units": "W/m²/sr"} -> /metadata/units is a scalar UTF-8 dataset.
            elif array.dtype.kind == "U":
                # Use UTF-8 to preserve characters such as the squared sign in units.
                group.create_dataset(name, data=array.astype(object), dtype=h5py.string_dtype("utf-8"))
            else:
                # Numeric scalars/arrays and byte strings can be written directly.
                # {"bit_depth": 8} -> /metadata/bitDepth has scalar shape ().
                # {"weights": [1.0, 2.0]} -> /metadata/weights has shape (2,).
                # {"map": np.ones((2, 3))} -> /metadata/map has shape (2, 3).
                # {"tag": b"RGB"} -> /metadata/tag is a scalar byte-string dataset.
                group.create_dataset(name, data=array)


def _process_raw_world_helper(
    processed_filepath: str | Path | Sequence[str | Path],
    recording_metadata: dict,
    files: list[tuple[str | Path, str | Path]],
    gaze_xy_px: np.ndarray | Sequence[np.ndarray],
    world_times: dict[str, np.ndarray],
    age: int | None = None,
    chunk_range: tuple[int | None, int | None] = (0, None),
    overwrite_existing: bool = False,
    verbose: bool = False,
    n_workers: int = world_util.WORLD_IMPUTATION_WORKERS,
    demosaic_n_workers: int = world_util.WORLD_DEMOSAIC_WORKERS,
    torsion_deg: np.ndarray | None | Sequence[np.ndarray | None] = None,
    timing_log: "TimingLog | None" = None,
    anti_alias_sigma_deg: float = world_util.WORLD_ANTI_ALIAS_SIGMA_DEG,
) -> None:
    """Transform the full world recording into one or more compressed native HDF5 files.

    Args:
        processed_filepath: Destination HDF5 filename for the processed world recording, or a
            list of filenames. Parent directories are created. With a list, gaze_xy_px and
            torsion_deg are lists of the same length, one entry per file. The raw frames are
            reconstructed (stages 1-7: linearization, imputation, fielding, radiance,
            demosaicing) once, and only the foveation is repeated for each file, so writing
            the measured-gaze and the median-gaze files together costs little more than one.
        recording_metadata: Configuration from config.pkl; requires a finite positive world FPS
            at ["sensors"]["W"]["sensor_mode"]["fps"].
        files: Pairs of string or Path filenames. Ordered (metadata .npy path, frame-buffer .npy path) pairs.
        age: Optional participant age forwarded to the transformation, currently unused.
        gaze_xy_px: One row of one-based camera pixel X/Y coordinates per world frame
            in the full recording, in chunk and frame order.
        world_times: Common timestamps from the intermediate video, including blank frames.
        torsion_deg: One ocular torsion angle in degrees per world frame, in
            the same order as gaze. None uses zero torsion throughout.
        chunk_range: Zero-based (start, stop) chunk indices; stop is exclusive.
            None means the beginning/end. The range must cover all world chunks.
        overwrite_existing: Rebuild the processed world groups even if the recording is complete.
        verbose: Show progress over input chunk pairs.
        n_workers: Imputation worker count, default WORLD_IMPUTATION_WORKERS.
        demosaic_n_workers: Independent demosaicing worker count, default
            WORLD_DEMOSAIC_WORKERS (16). Workers are reused across chunks.
            Set both worker counts to 1 for fully serial processing.
        anti_alias_sigma_deg: Gaussian low-pass (degrees) applied to the camera
            frames before foveation, default world_util.WORLD_ANTI_ALIAS_SIGMA_DEG
            (0 disables it); recorded in the processed files' metadata.
        timing_log: Where to report per-chunk load, compute and write times.
            None prints them only when verbose.

    Returns:
        None. Writes the following layout, where N is the number of stored world frames.

        GKA/worldProcessed/
        |-- commonTUncorrected            (N,) seconds
        |-- commonTCorrected              (N,) seconds
        |-- frames                         (N, azimuth, elevation, post-receptoral channel)
        |-- averageFrames                 (N, 3) spatial RGB means
        |-- coneWeights                   (N, 3)
        |-- sceneIlluminance              (N,) lux
        |-- nFloor                        (N, 3) imputed floor counts in RGB order
        `-- nCeiling                      (N, 3) imputed ceiling counts in RGB order

        metadata/GKA/worldProcessed/
        |-- agcSettings/
        |   |-- analogGain                          (N,) analog gain
        |   |-- digitalGain                          (N,) digital gain
        |   |-- exposure                       (N,)
        |   `-- timestamps                     (N,) raw nanoseconds
        |-- fps                            scalar from config.pkl
        `-- ...                            calibration and settings from chunk zero

        Frames are stored as float16 with signed values and NaNs.

    Raises:
        AssertionError: World metadata has neither 4 legacy nor 6 modern columns,
            or the final row counts or saved FPS do not match the recording.
        NotImplementedError: The requested range excludes world chunks.
        KeyError: Required world FPS configuration fields are missing.
        ValueError: FPS is invalid, frame counts disagree, or
            no nonempty chunks are selected.
        OSError: Input arrays cannot be read or the HDF5 file cannot be written.

    Notes:
        Rebuild only the processed world groups on retry. Each chunk is flushed after it is written.
        Reading, computing and writing overlap: one background thread reads raw
        chunk k+1 while chunk k is reconstructed, and another writes chunk k-1
        to the output files meanwhile. Only the writer thread touches the
        output files inside the chunk loop, and writes keep chunk order, so
        the stored values are the same as with serial processing. The overlap
        holds one extra chunk's results in memory (about 11 GB per output
        file for 3,600 frames).
        Script callers using worker processes need an if __name__ == "__main__"
        guard. Worker benchmarks are recorded in tmp/benchmark_imputation_workers.json
        and tmp/benchmark_demosaic_large_buffers.json.
    """

    # Accept one output file or several. Each output has its own gaze and torsion;
    # everything else (reconstruction, illuminance, counts, AGC) is shared.
    if isinstance(processed_filepath, (str, Path)):
        processed_filepaths: list[Path] = [Path(processed_filepath)]
        gaze_list: list[np.ndarray] = [gaze_xy_px]
        torsion_list: list[np.ndarray | None] = [torsion_deg]
    else:
        processed_filepaths = [Path(path) for path in processed_filepath]
        gaze_list = list(gaze_xy_px)
        torsion_list = [None] * len(processed_filepaths) if torsion_deg is None else list(torsion_deg)
    if not (len(processed_filepaths) == len(gaze_list) == len(torsion_list)) or not processed_filepaths:
        raise ValueError("Give one gaze array and one torsion array (or None) per processed file.")

    # Skip outputs that are already complete unless asked to rebuild them.
    keep: list[int] = [
        index for index, path in enumerate(processed_filepaths)
        if overwrite_existing or not _is_hdf5_complete(path)
    ]
    if not keep:
        return
    processed_filepaths = [processed_filepaths[index] for index in keep]
    gaze_list = [gaze_list[index] for index in keep]
    torsion_list = [torsion_list[index] for index in keep]

    # Get the FPS the world captured at. We get this from the metadata file saved with the recording
    world_fps: float = float(recording_metadata["sensors"]["W"]["sensor_mode"]["fps"])
    if not np.isfinite(world_fps) or world_fps <= 0:
        raise ValueError("World camera FPS in config.pkl must be finite and positive.")

    # Only count the real frames since we don't process the dummy frames.
    recording_path: Path = Path(files[0][0]).parent
    real_frames: np.ndarray = world_util.generate_real_dummy_frame_distribution(str(recording_path))
    total_frames: int = int(real_frames.sum())

    # Each world frame in the full recording needs its own X/Y gaze pair, per output.
    gazes: list[np.ndarray] = []
    torsions: list[np.ndarray] = []
    for view_gaze, view_torsion in zip(gaze_list, torsion_list):
        gaze: np.ndarray = np.asarray(view_gaze, dtype=float)
        if gaze.shape != (total_frames, 2):
            raise ValueError(
                f"Expected gaze shape {(total_frames, 2)} for the full world recording, got {gaze.shape}."
            )

        # Slice torsion and gaze together below so the angles stay aligned across chunks.
        torsion: np.ndarray = np.zeros(total_frames) if view_torsion is None else np.asarray(view_torsion, dtype=float)
        if torsion.shape != (total_frames,):
            raise ValueError(f"Expected one torsion angle per world frame, got {torsion.shape} for {total_frames} frames.")
        gazes.append(gaze)
        torsions.append(torsion)

    # TODO: Select the corresponding gaze rows when processing a subset of the world chunks.
    start_chunk, end_chunk = chunk_range
    if (start_chunk is not None and start_chunk > 0) or (end_chunk is not None and end_chunk < len(files)):
        raise NotImplementedError("World processing currently requires the full recording.")

    # Make the paths to the output files if they do not already exist
    for path in processed_filepaths:
        path.parent.mkdir(parents=True, exist_ok=True)

    # Report per-chunk timings to the caller's log, or to stdout when verbose.
    log: TimingLog = timing_log if timing_log is not None else TimingLog(echo=verbose)

    # Chunk numbers in recording order, with a progress bar when verbose.
    chunk_iterator: Iterable[int] = range(len(files))
    if verbose:
        chunk_iterator = tqdm(chunk_iterator, total=len(files), desc="Processing world chunks")

    def load_chunk(chunk_files: tuple[str | Path, str | Path]) -> tuple[np.ndarray, np.ndarray, float]:
        """Load one chunk's metadata and frame buffer; runs in the reader thread."""
        start: float = time.perf_counter()
        metadata_path, data_path = chunk_files
        metadata_buffer: np.ndarray = np.load(metadata_path)
        frame_buffer: np.ndarray = np.load(data_path)
        return metadata_buffer, frame_buffer, time.perf_counter() - start

    with ExitStack() as stack:
        processed_files: list[h5py.File] = [
            stack.enter_context(h5py.File(path, "a")) for path in processed_filepaths
        ]
        data_groups: list[h5py.Group] = []
        metadata_groups: list[h5py.Group] = []
        agc_groups: list[h5py.Group] = []
        for processed_file in processed_files:
            processed_file.attrs["completed"] = False

            # Rebuild only the world data if a previous run was interrupted.
            for path in ("W", "GKA/worldProcessed", "metadata/GKA/worldProcessed"):
                if path in processed_file:
                    del processed_file[path]

            data_groups.append(processed_file.create_group("GKA/worldProcessed"))
            metadata_groups.append(processed_file.create_group("metadata/GKA/worldProcessed"))
            agc_groups.append(metadata_groups[-1].create_group("agcSettings"))

        def write_chunk(
            chunk_number: int,
            frames_written: int,
            end_frame: int,
            data_and_processing_metadata: dict[str, object],
            agc_settings: dict[str, np.ndarray],
            metadata_buffer: np.ndarray,
        ) -> float:
            """Append one reconstructed chunk to every output file; runs in the writer thread.

            Only frames and cone weights differ between outputs; the other
            per-frame values are shared. Returns the time taken in seconds.
            """
            start: float = time.perf_counter()
            for processed_file, data_group, metadata_group, agc_group, view in zip(
                processed_files, data_groups, metadata_groups, agc_groups, data_and_processing_metadata["views"],
            ):
                transformed_data: np.ndarray = view["data"]
                # Save calibration/settings from the first processed chunk only because it's the
                # same for all processed chunks
                # Exclude AGC here because its per-frame values are appended separately.
                if chunk_number == 0:
                    processing_metadata: dict[str, object] = {
                        key: value for key, value in data_and_processing_metadata["metadata"].items()
                        if key != "agc_settings"
                    }

                    # Add the FPS to the metadata that we will store
                    processing_metadata["fps"] = world_fps

                    # Write all the metadata to the HDF5
                    _write_hdf5_metadata(metadata_group, processing_metadata)

                # If we have not yet created the frames dataset, create it now
                # HDF5 compresses each storage chunk independently; shuffle improves
                # compression of numeric arrays without changing their values.
                if "frames" not in data_group:
                    data_group.create_dataset(
                        "frames", shape=(0, *transformed_data.shape[1:]),
                        maxshape=(None, *transformed_data.shape[1:]),
                        chunks=True, dtype=np.float16,
                        compression="gzip", compression_opts=4, shuffle=True,
                    )

                # Append this data buffer
                data_dataset: h5py.Dataset = data_group["frames"]

                # Reset the dataset to accomodate the new frames we are going to put in
                data_dataset.resize(end_frame, axis=0)

                # Preserve fractional, signed radiance and NaNs outside camera coverage.
                data_dataset[frames_written:end_frame] = transformed_data

                # Scene balancing varies per frame, so save these weights alongside maps.
                if "coneWeights" not in data_group:
                    data_group.create_dataset("coneWeights", shape=(0, 3), maxshape=(None, 3),
                                              chunks=True, dtype=np.float64)

                weights_dataset: h5py.Dataset = data_group["coneWeights"]
                weights_dataset.resize(end_frame, axis=0)
                weights_dataset[frames_written:end_frame] = view["cone_weights"]

                # Save full-frame camera illuminance alongside the same frame timestamps.
                if "sceneIlluminance" not in data_group:
                    data_group.create_dataset(
                        "sceneIlluminance", shape=(0,), maxshape=(None,),
                        chunks=True, dtype=np.float64,
                        compression="gzip", compression_opts=4, shuffle=True,
                    ).attrs["units"] = "lux"

                illuminance_dataset: h5py.Dataset = data_group["sceneIlluminance"]
                illuminance_dataset.resize(end_frame, axis=0)
                illuminance_dataset[frames_written:end_frame] = data_and_processing_metadata["scene_illuminance"]

                # MS fitting still requires camera RGB radiance, not opponent channels.
                mean_rgb: np.ndarray = data_and_processing_metadata["average_rgb"]
                if "averageFrames" not in data_group:
                    data_group.create_dataset(
                        "averageFrames", shape=(0, 3), maxshape=(None, 3),
                        chunks=True, dtype=mean_rgb.dtype,
                        compression="gzip", compression_opts=4, shuffle=True,
                    )
                averages_dataset: h5py.Dataset = data_group["averageFrames"]
                averages_dataset.resize(end_frame, axis=0)
                averages_dataset[frames_written:end_frame] = mean_rgb

                # Each row counts the linearized Bayer samples imputed in one frame.
                name: str
                key: str
                counts_dataset: h5py.Dataset
                for name, key in (("nFloor", "n_floor"), ("nCeiling", "n_ceiling")):
                    if name not in data_group:
                        counts_dataset = data_group.create_dataset(
                            name, shape=(0, 3), maxshape=(None, 3), chunks=True,
                            dtype=np.int64, compression="gzip", compression_opts=4, shuffle=True,
                        )
                        counts_dataset.attrs["columns"] = ["R", "G", "B"]
                    counts_dataset = data_group[name]
                    counts_dataset.resize(end_frame, axis=0)
                    counts_dataset[frames_written:end_frame] = data_and_processing_metadata[key]

                # Append this AGC buffer
                for name, values in {
                    "analogGain": agc_settings["Again"], "digitalGain": agc_settings["Dgain"],
                    "exposure": agc_settings["exposure"], "timestamps": metadata_buffer[:, 0],
                }.items():
                    # If this dataset does not already exist, create it
                    if name not in agc_group:
                        agc_group.create_dataset(
                            name, shape=(0,), maxshape=(None,), chunks=True,
                            dtype=values.dtype,
                            compression="gzip", compression_opts=4, shuffle=True,
                        )

                    # Get this dataset, resize, and write to it
                    dataset: h5py.Dataset = agc_group[name]
                    dataset.resize(end_frame, axis=0)
                    dataset[frames_written:end_frame] = values

            # Flush HDF5 buffers to the files without closing them; the OS may still cache writes.
            for processed_file in processed_files:
                processed_file.flush()
            return time.perf_counter() - start

        # Keep track of how many frames we have written
        frames_written: int = 0

        # Executors are entered after the files, so on exit (normal or not) the
        # pending write and read finish before the files close.
        reader: ThreadPoolExecutor = stack.enter_context(ThreadPoolExecutor(max_workers=1, thread_name_prefix="world-read"))
        writer: ThreadPoolExecutor = stack.enter_context(ThreadPoolExecutor(max_workers=1, thread_name_prefix="world-write"))
        demosaic_pool = stack.enter_context(world_util.demosaic_worker_pool(n_workers=demosaic_n_workers))

        # Start reading the first chunk; each iteration starts reading the next.
        next_read: Future | None = reader.submit(load_chunk, files[0]) if files else None
        pending_write: tuple[int, Future] | None = None
        world_start: float = time.perf_counter()

        for chunk_number in chunk_iterator:
            # Take this chunk from the reader and start reading the next one.
            wait_start: float = time.perf_counter()
            metadata_buffer, frame_buffer, read_s = next_read.result()
            read_wait_s: float = time.perf_counter() - wait_start
            next_read = reader.submit(load_chunk, files[chunk_number + 1]) if chunk_number + 1 < len(files) else None
            data_path: str | Path = files[chunk_number][1]

            # The last chunk of the recording may be empty.
            if len(frame_buffer) == 0:
                continue

            if len(metadata_buffer) != len(frame_buffer):
                raise ValueError(f"Frame/metadata length mismatch: {data_path}")

            # The metadata is either legacy shaped or modern shaped
            # Legacy shape is timestamp, Again, DGain, Exposure
            # Modern shape is timestamp, "cameraAgain", "AGCDgain", "cameraExposure", "AGCAgain", "AGCExposure"
            analog_gain_idx: int
            digital_gain_idx: int
            exposure_idx: int

            # First check to see if the metadata is properly shaped
            assert metadata_buffer.shape[1] in (4, 6), f"Metadata buffer must have cols: (timestamp, Again, DGain, Exposure) or timestamp, cameraAgain, AGCDgain, cameraExposure, AGCAgain, AGCExposure"

            # Check to see if the metadata buffer is of the old format
            if(metadata_buffer.shape[1] == 4):
                analog_gain_idx = 1
                digital_gain_idx = 2
                exposure_idx = 3

            # or the NEW format
            else:
                # Add the timestamp column to the modern AGC column names so the
                # resulting indices match the complete metadata buffer.
                modern_metadata_columns: tuple[str, ...] = (
                    "timestamp",
                    *world_util.WORLD_AGC_METADATA_COLS,
                )
                analog_gain_idx = modern_metadata_columns.index("cameraAgain")
                digital_gain_idx = modern_metadata_columns.index("AGCDgain")
                exposure_idx = modern_metadata_columns.index("cameraExposure")

            # Repackage the AGC settings specifically into the shape required for the pipeline
            agc_settings: dict[str, np.ndarray] = {
                "Again": metadata_buffer[:, analog_gain_idx],
                "Dgain": metadata_buffer[:, digital_gain_idx],
                "exposure": metadata_buffer[:, exposure_idx],
            }

            assert frame_buffer.ndim == 3, (
                f"Raw Bayer frames must have shape (N, height, width); got {frame_buffer.shape}."
            )

            # Pass the aligned gaze rows with this frame buffer so the opponent maps
            # are centered on the corresponding gaze position for each world frame.
            frame_slice: slice = slice(frames_written, frames_written + len(frame_buffer))

            # Reconstruct this chunk once and foveate it once per output file.
            compute_start: float = time.perf_counter()
            data_and_processing_metadata: dict[str, object] = world_util.world_transformation_pipeline(
                frame_buffer, agc_settings, gazes[0][frame_slice], age, n_workers=n_workers, demosaic_pool=demosaic_pool,
                torsion_deg=torsions[0][frame_slice],
                views=[(gaze[frame_slice], torsion[frame_slice]) for gaze, torsion in zip(gazes, torsions)],
                anti_alias_sigma_deg=anti_alias_sigma_deg,
            )
            compute_s: float = time.perf_counter() - compute_start

            # If the shapes are not matching anymore, that means something has gone wayyy out of wack
            for view in data_and_processing_metadata["views"]:
                if len(view["data"]) != len(frame_buffer):
                    raise ValueError("Transformation must return one output per input frame")
            end_frame: int = frames_written + len(frame_buffer)

            # Let the previous chunk's write finish before queuing this one, so
            # writes stay in chunk order and at most one result waits in memory.
            write_wait_s: float = 0.0
            if pending_write is not None:
                wait_start = time.perf_counter()
                previous_chunk, previous_write = pending_write
                previous_write_s: float = previous_write.result()
                write_wait_s = time.perf_counter() - wait_start
                log(f"world chunk {previous_chunk}: write {previous_write_s:.1f} s")
            pending_write = (chunk_number, writer.submit(
                write_chunk, chunk_number, frames_written, end_frame,
                data_and_processing_metadata, agc_settings, metadata_buffer,
            ))

            n_frames: int = len(frame_buffer)
            log(
                f"world chunk {chunk_number}: {n_frames} frames; read {read_s:.1f} s "
                f"(waited {read_wait_s:.1f} s); compute {compute_s:.1f} s "
                f"({1000 * compute_s / n_frames:.0f} ms/frame); waited {write_wait_s:.1f} s for previous write"
            )

            # Update the number of frames written
            frames_written = end_frame

            # Drop this thread's references to the large result; the writer holds its own.
            del view, data_and_processing_metadata, frame_buffer, metadata_buffer, agc_settings

        # Finish the last write before checking the outputs.
        if pending_write is not None:
            previous_chunk, previous_write = pending_write
            log(f"world chunk {previous_chunk}: write {previous_write.result():.1f} s")
        log(f"world reconstruction: {frames_written} frames in {time.perf_counter() - world_start:.0f} s")

        # Ensure that frames were written.
        if frames_written == 0:
            raise ValueError("No nonempty world chunks selected; no transformed data written")

        # Assert that we wrote the total number of target frames to the hdf5
        assert frames_written == total_frames, f"Wrote {frames_written} of {total_frames} world frames."

        for processed_file, data_group, metadata_group, agc_group in zip(
            processed_files, data_groups, metadata_groups, agc_groups,
        ):
            # Check that each expected group exists in the output file.
            for group_name in ("GKA/worldProcessed", "metadata/GKA/worldProcessed", "metadata/GKA/worldProcessed/agcSettings"):
                assert isinstance(processed_file.get(group_name), h5py.Group), f"Expected an HDF5 group at /{group_name}."

            # Use the same frames we matched to gaze, skipping the blank frames in the intermediate video.
            for name in ("commonTUncorrected", "commonTCorrected"):
                data_group.create_dataset(name, data=world_times[name][real_frames])

            # Ensure all of the data that uses this number have the correct number of values too
            for name in ("frames", "averageFrames", "coneWeights", "sceneIlluminance", "nFloor", "nCeiling",
                         "commonTUncorrected", "commonTCorrected"):
                assert len(data_group[name]) == total_frames, f"Expected {total_frames} rows in {data_group.name}/{name}."
            for name in ("analogGain", "digitalGain", "exposure", "timestamps"):
                assert agc_group[name].shape == (total_frames,), f"Expected {total_frames} values in {agc_group.name}/{name}."

            # Check the FPS saved with the first chunk.
            assert metadata_group["fps"][()] == world_fps, "Saved world FPS differs from the recording FPS."

    return


def _process_raw_ms_helper(
    processed_filepath: str | Path,
    recording_metadata: dict,
    ms_files: list[tuple[str | Path, str | Path]],
    world_files: list[tuple[str | Path, str | Path]],
    chunk_range: tuple[int | None, int | None] = (0, None),
    overwrite_existing: bool = False,
    verbose: bool = False,
    compression_level: int = 4,
) -> None:
    """Estimate each MS reading's spectrum, lux and melanopic EDI and write the MS groups.

    Args:
        processed_filepath: Processed HDF5 file already holding the world timestamps
            and per-frame RGB averages from the world helper.
        recording_metadata: Configuration from config.pkl, accepted for parity with world
            processing; currently unused.
        ms_files: Ordered (timestamp .npy path, reading-buffer .npy path) pairs. Each
            timestamp array flattens to (N,) in seconds on the world recording clock.
            Each reading buffer has shape (N, channels); the first ten columns are the
            AS7341 channels F1-F8, Clear and NIR.
        world_files: Raw world metadata/data pairs (must not be empty).
        chunk_range: Zero-based (start, stop) MS chunk indices, stop exclusive;
            None means beginning/end. Defaults to all chunks.
        overwrite_existing: Rebuild the MS groups even if the file is complete.
        verbose: Show progress over input chunk pairs.
        compression_level: Gzip compression level (0-9), default 4.

    Returns:
        None. Writes the layout of _write_ms_groups. Every reading is fitted
        (ms_util.estimate_minispect_radiance_spectrum, from the counts alone).
        The camera averaging windows (meanCameraRgb, worldFrameIndexBounds,
        worldFrameCounts, msReadingBounds) are kept for comparison only.

    Raises:
        AssertionError: A covered MS window has nonfinite averaged RGB.
        ValueError: World input list is empty, timestamp/reading counts differ,
            or no nonempty MS chunk is selected.
        OSError: A required input cannot be read or an output cannot be written.

    Notes:
        Window boundaries use neighboring readings even across chunk boundaries:
        for MS times [5, 15, 25], midpoint boundaries are 10 and 20, so world
        times 1..30 form windows 1..10, 11..20 and 21..30. The first and last
        windows extend to the recording edges; the calibrated MS offset is
        applied before matching world frames. Only the MS groups are rebuilt on retry.
    """

    if not overwrite_existing and _is_hdf5_complete(processed_filepath):
        return

    # Get the range of MS chunks to process.
    start_chunk: int | None
    end_chunk: int | None
    start_chunk, end_chunk = chunk_range
    start_chunk = 0 if start_chunk is None else start_chunk
    end_chunk = len(ms_files) if end_chunk is None else min(end_chunk, len(ms_files))
    desired_chunk_range: range = range(start_chunk, end_chunk)

    # Convert the MS calibration offset from milliseconds to seconds.
    ms_offset_s: float = ms_util.MS_TIME_OFFSET / 1000

    Path(processed_filepath).parent.mkdir(parents=True, exist_ok=True)

    # Add a progress bar to the chunk iterator when verbose output is enabled.
    file_iterator: Iterable[tuple[str | Path, str | Path]] = ms_files
    if verbose:
        file_iterator = tqdm(
            file_iterator,
            total=len(ms_files),
            desc="Processing MS chunks",
        )

    if not world_files:
        raise ValueError("MS processing requires world files (for the camera windows)")

    with h5py.File(processed_filepath, "a") as processed_file:
        processed_file.attrs["completed"] = False

        # Find the world frames that overlap each MS reading.
        timestamp_path: str = "metadata/GKA/worldProcessed/agcSettings/timestamps"
        average_path: str = "GKA/worldProcessed/averageFrames"
        if timestamp_path not in processed_file or average_path not in processed_file:
            raise ValueError(f"Missing world timestamps or RGB averages in {processed_filepath}")

        world_timestamps: np.ndarray = processed_file[timestamp_path][:] * WORLD_NANOSECONDS_TO_SECONDS

        # Ensure nothing weird is happening with the world tiemstamps
        if not np.all(np.isfinite(world_timestamps)) or np.any(np.diff(world_timestamps) <= 0):
            raise ValueError("World timestamps must be finite and strictly increasing")

        # We will only load in the precomputed averages so processing is faster
        average_frames: h5py.Dataset = processed_file[average_path]

        # Ensure the sahpe is NFrames, color1, color2, color3
        if average_frames.shape != (len(world_timestamps), 3):
            raise ValueError("World averages must have one RGB row per timestamp")

        # Per-reading arrays, collected over the selected chunks and fitted together.
        collected: dict[str, list[np.ndarray]] = {name: [] for _, name in _MS_KEPT_DATASETS}
        n_collected: int = 0

        # If we skipped any MS chunks, skip those same readings in the intermediate timestamps.
        first_reading: int = sum(
            np.load(path, mmap_mode="r").size for path, _ in ms_files[:max(0, start_chunk)]
        )
        ms: h5py.Group = processed_file["GKA/MS"]

        # Carry the last processed timestamp across readings and chunk boundaries.
        # None means there is no earlier reading; zero is a valid timestamp.
        previous_timestamp: float | None = None

        # When starting partway through a recording, use the last timestamp
        # from the immediately preceding chunk.
        if 0 < start_chunk < len(ms_files):
            previous_path = ms_files[start_chunk - 1][0]
            previous_chunk_timestamps: np.ndarray = np.load(
                previous_path
            ).reshape(-1)
            if len(previous_chunk_timestamps) == 0:
                raise ValueError("The chunk preceding start_chunk has no MS timestamps")

            if not np.all(np.isfinite(previous_chunk_timestamps)) or np.any(np.diff(previous_chunk_timestamps) <= 0):
                raise ValueError(f"MS timestamps must be finite and increasing: {previous_path}")

            previous_timestamp = float(previous_chunk_timestamps[-1]) + ms_offset_s
            del previous_chunk_timestamps

        # Load, fit, and save one MS chunk at a time to keep memory use bounded.
        for chunk_number, (metadata_path, data_path) in enumerate(file_iterator):

            # Skip ms_files not in the desired range
            if chunk_number not in desired_chunk_range:
                continue

            # Load the timestamps and their associated minispectrometer readings.
            timestamps: np.ndarray = np.load(metadata_path).reshape(-1).astype(np.float64) + ms_offset_s
            reading_buffer: np.ndarray = np.load(data_path)

            # Every reading must have a timestamp, including in empty chunks.
            if len(timestamps) != len(reading_buffer):
                raise ValueError(f"MS timestamp/reading count mismatch: {data_path}")

            # Skip an empty chunk
            if len(timestamps) == 0:
                continue

            # Ensure nothing weird is going on with the timestamps of the MS
            if not np.all(np.isfinite(timestamps)) or np.any(np.diff(timestamps) <= 0):
                raise ValueError(f"MS timestamps must be finite and increasing: {metadata_path}")

            # Preserve every raw channel for fitting and later inspection.
            assert reading_buffer.ndim == 2, (
                f"MS readings must be two-dimensional; got {reading_buffer.shape}: {data_path}"
            )
            assert reading_buffer.shape[1] >= ms_util.MS_AS_CHANNELS, (
                f"MS readings require at least {ms_util.MS_AS_CHANNELS} AS channels; "
                f"got {reading_buffer.shape[1]}: {data_path}"
            )

            # For each reading in this buffer, find its first world frame and the index just
            # after its last frame. world_frame_index_bounds is (N, 2), using global world row indices.
            world_frame_index_bounds: np.ndarray = np.empty((len(timestamps), 2), dtype=np.int64)
            ms_reading_bounds: np.ndarray = np.empty((len(timestamps), 2), dtype=float)

            # Iterate over the reading num and current time for this reading
            for reading_index, current_time in enumerate(timestamps):

                next_time: float | None = None

                # At the last reading, we have to read into the next chunk to get the timestamp
                if reading_index == len(timestamps) - 1:
                    # Read only the immediately following chunk, if one exists.
                    if chunk_number + 1 < len(ms_files):
                        next_chunk_timestamps: np.ndarray = np.load(
                            ms_files[chunk_number + 1][0]
                        ).reshape(-1)

                        # Make sure nothing weird has gone on with them
                        if len(next_chunk_timestamps) > 0:
                            if not np.all(np.isfinite(next_chunk_timestamps)) or np.any(np.diff(next_chunk_timestamps) <= 0):
                                raise ValueError(f"MS timestamps must be finite and increasing: {ms_files[chunk_number + 1][0]}")
                            next_time = float(next_chunk_timestamps[0]) + ms_offset_s
                        elif chunk_number + 1 != len(ms_files) - 1:
                            raise ValueError("Only the final MS chunk can be empty")

                        del next_chunk_timestamps

                # Otherwise, inside the chunk we just look at the next timestamp
                else:
                    # Inside the chunk, the next timestamp is already in memory.
                    next_time = float(timestamps[reading_index + 1])

                # Define the camera averaging window associated with this MS reading.
                # The camera samples more frequently than the MS sensor, so several
                # world frames contribute to the RGB average paired with one MS row.
                # We assign frames using the halfway points between neighboring MS
                # timestamps: these separate frames nearest to this reading from
                # frames nearest to the previous or next reading.
                #
                # Example: for MS timestamps [5, 15, 25] seconds, the reading at
                # 15 seconds gets a window from 10 to 20 seconds. Our searches below
                # use (10, 20]: exclude a world frame at 10, include one at 20.
                # This assigns a frame exactly at a shared midpoint to the earlier
                # MS reading, avoiding double-counting it in adjacent windows.
                #
                # Each reading gets its own window; there is no fixed window width.
                # For irregular MS times [5, 15, 35], the reading at 15 instead
                # uses (10, 25]. Neighbors can come from adjacent chunk files;
                # splitting a recording into files must not change these windows.
                #
                # At the recording edges, there may be no previous or next reading.
                # We use -inf or +inf for that missing boundary so the search includes
                # the available world frames at that edge; it creates no extra frames.
                # This is a nearest-timestamp averaging convention, not a measurement
                # of the MS sensor's actual integration/exposure interval.
                #
                # First calculate these time bounds in seconds, save them in
                # ms_reading_bounds, then search the sorted world timestamps to get
                # world_frame_index_bounds. Those indices select the saved RGB rows
                # that will be averaged before fitting this reading's spectrum.

                # The lower bound is halfway between the previous and current MS times.
                # Example: previous=5 s and current=15 s gives a lower bound of 10 s.
                left_time: float
                if previous_timestamp is None:
                    # This is the first MS reading: impose no lower time limit.
                    # The world timestamp search will therefore start at frame index 0.
                    left_time = -np.inf
                else:
                    # A previous reading must have a finite, earlier timestamp.
                    if not np.isfinite(previous_timestamp) or previous_timestamp >= current_time:
                        raise ValueError("The previous MS timestamp must be finite and earlier than the current timestamp")

                    # Move halfway forward from the previous reading toward this one.
                    previous_gap: float = float(current_time - previous_timestamp)
                    left_time = previous_timestamp + previous_gap / 2

                # The upper bound is halfway between the current and next MS times.
                # Example: current=15 s and next=25 s gives an upper bound of 20 s.
                right_time: float
                if next_time is None:
                    # This is the last MS reading: impose no upper time limit.
                    # The world timestamp search will include all remaining frames.
                    right_time = np.inf
                else:
                    # A next reading must have a finite, later timestamp.
                    if not np.isfinite(next_time) or next_time <= current_time:
                        raise ValueError("The next MS timestamp must be finite and later than the current timestamp")

                    # Move halfway forward from this reading toward the next one.
                    next_gap: float = float(next_time - current_time)
                    right_time = current_time + next_gap / 2

                # Save this MS reading's averaging window in seconds, e.g. [10, 20].
                # These are midpoint boundaries, not the sensor's exposure start/end.
                ms_reading_bounds[reading_index] = (left_time, right_time)

                # side="right" preserves (left, right] time windows: a frame
                # exactly at a midpoint belongs to the earlier MS reading.
                world_frame_index_bounds[reading_index, 0] = np.searchsorted(
                    world_timestamps, left_time, side="right"
                )
                world_frame_index_bounds[reading_index, 1] = np.searchsorted(
                    world_timestamps, right_time, side="right"
                )

                # The next iteration reuses this value, even if it starts a new chunk.
                previous_timestamp = float(current_time)

            # Average each range of saved RGB rows. For world_frame_index_bounds [0, 10],
            # average_frames[0:10] includes rows 0 through 9 (ten camera frames).
            frame_counts: np.ndarray = world_frame_index_bounds[:, 1] - world_frame_index_bounds[:, 0]
            has_world_frames: np.ndarray = frame_counts > 0

            # Preserve missing windows as NaN without averaging an empty slice.
            rgb: np.ndarray = np.full((len(timestamps), 3), np.nan, dtype=float)
            for reading_index in np.where(has_world_frames)[0]:
                first, stop = world_frame_index_bounds[reading_index]
                window: np.ndarray = average_frames[first:stop]

                # A frame whose radiance conversion failed is NaN. This happens
                # for the saturated start-up frames some recordings begin with
                # (digital gain 10, beyond the set-point inversion's range).
                # Average the remaining frames; a window with none stays NaN.
                finite_rows: np.ndarray = np.all(np.isfinite(window), axis=1)
                if finite_rows.all():
                    rgb[reading_index] = window.mean(axis=0)
                elif finite_rows.any():
                    rgb[reading_index] = window[finite_rows].mean(axis=0)

            # Windows with no usable frame are left out of the fit, like uncovered ones.
            has_world_frames &= np.all(np.isfinite(rgb), axis=1)

            assert np.all(np.isfinite(rgb[has_world_frames])), "Nonfinite camera RGB averages in MS windows"

            # Collect this chunk's per-reading arrays; all readings are fitted together below.
            ms_start: int = first_reading + n_collected
            ms_stop: int = ms_start + len(timestamps)
            chunk_arrays: dict[str, np.ndarray] = {
                "commonTUncorrected": ms["commonTUncorrected"][ms_start:ms_stop],
                "commonTCorrected": ms["commonTCorrected"][ms_start:ms_stop],
                "timestamps": timestamps,
                "counts": reading_buffer,
                "worldFrameIndexBounds": world_frame_index_bounds,
                "meanCameraRgb": rgb,
                "worldFrameCounts": frame_counts,
                "msReadingBounds": ms_reading_bounds,
            }
            for name, values in chunk_arrays.items():
                if len(values) != len(timestamps):
                    raise ValueError(f"Expected {len(timestamps)} rows of {name} for {data_path}")
                collected[name].append(values)
            n_collected += len(timestamps)

        if n_collected == 0:
            raise ValueError("No nonempty MS chunks selected")

        kept: dict[str, np.ndarray] = {name: np.concatenate(values) for name, values in collected.items()}
        estimate: dict[str, np.ndarray] = ms_util.estimate_minispect_radiance_spectrum(kept["counts"])

        # Keep the world data while rebuilding the MS results.
        for path in ("M", MS_PROCESSED_GROUP, MS_PROCESSED_METADATA_GROUP):
            if path in processed_file:
                del processed_file[path]
        _write_ms_groups(
            processed_file, kept, estimate, ms_offset_s=ms_offset_s,
            compression_level=compression_level, updated_by="full",
        )

    return


# Locations of the processed minispect results, and the version of the whole
# processed-file layout (1: up to the joint minispect + camera fit; 2: the
# minispect-only estimate, ms_util.MS_PROCESSED_VERSION 2). An in-place MS
# update brings a version 1 file to version 2: the MS groups were the only change.
MS_PROCESSED_GROUP: str = "GKA/MSProcessed"
MS_PROCESSED_METADATA_GROUP: str = "metadata/GKA/MSProcessed"
PROCESSED_FORMAT_VERSION: int = 2

# Per-reading datasets kept unchanged by an in-place update: (group, name).
_MS_KEPT_DATASETS: tuple[tuple[str, str], ...] = (
    (MS_PROCESSED_GROUP, "commonTUncorrected"),
    (MS_PROCESSED_GROUP, "commonTCorrected"),
    (MS_PROCESSED_GROUP, "timestamps"),
    (MS_PROCESSED_GROUP, "counts"),
    (MS_PROCESSED_METADATA_GROUP, "worldFrameIndexBounds"),
    (MS_PROCESSED_METADATA_GROUP, "meanCameraRgb"),
    (MS_PROCESSED_METADATA_GROUP, "worldFrameCounts"),
    (MS_PROCESSED_METADATA_GROUP, "msReadingBounds"),
)


def _write_ms_groups(
    processed_file: h5py.File,
    kept: dict[str, np.ndarray],
    estimate: dict[str, np.ndarray],
    ms_offset_s: float,
    compression_level: int = 4,
    updated_by: Literal["full", "inPlace"] = "full",
    data_path: str = MS_PROCESSED_GROUP,
    metadata_path: str = MS_PROCESSED_METADATA_GROUP,
) -> None:
    """Write the processed MS groups, the same way for a full build and an in-place update.

    Args:
        processed_file: Open, writable processed file; data_path and metadata_path
            must not exist yet.
        kept: Per-reading arrays that do not depend on the estimator (names as in
            _MS_KEPT_DATASETS).
        estimate: Output of ms_util.estimate_minispect_radiance_spectrum for kept["counts"].
        ms_offset_s: MS clock offset applied to the timestamps (seconds).
        compression_level: Gzip level for the array datasets.
        updated_by: "full" (written with the world data) or "inPlace" (update_ms_processed).
        data_path, metadata_path: Where to write (temporary names during an update).

    Layout (N readings, 145 wavelengths):

        GKA/MSProcessed/   [attributes: msProcessedVersion, msEstimator, msWeightsFile,
        |                   msWeightsCreated, msWeightsHash, msPriorFile, msPriorCreated,
        |                   msPriorHash, msUpdated, msUpdatedBy]
        |-- commonTUncorrected, commonTCorrected, timestamps   (N,) seconds
        |-- counts                     (N, channels) raw MS reading buffer
        |-- spectrum/radiance          (N, 145) W/m^2/sr/nm;  spectrum/S (3,) [380 5 145]
        |-- illuminance/lux            (N,) photopic illuminance
        |-- illuminance/melanopicEdi   (N,) melanopic EDI (lux)
        `-- fit/class                  (N,) 1 daylight, 2 electric, 0 not fitted
            fit/classProb              (N, 2)
            fit/scale                  (N,) radiance summed over 380-780 nm (W/m^2/sr)
            fit/predictedCounts        (N, 10) counts predicted from the spectrum
            fit/usedChannels           (N, 10) 1 where the channel entered the fit
            fit/nearIRFraction         (N,) radiance above 780 nm / total
            fit/priorDistance          (N,) Mahalanobis distance of the shape from its class
        metadata/GKA/MSProcessed/  [attribute: msTimeOffsetS]
        |-- meanCameraRgb (N, 3), worldFrameIndexBounds (N, 2), worldFrameCounts (N,),
        |   msReadingBounds (N, 2): camera windows, kept for comparison only
        `-- estimator settings and provenance (strings and numbers)

    Unfitted readings (fewer than three usable channels) are NaN. The root
    attribute processedFormatVersion is set to PROCESSED_FORMAT_VERSION.
    """
    cal: dict = ms_util.load_minispect_calibration()
    n_readings: int = len(kept["timestamps"])

    def put(group: h5py.Group, name: str, values: object) -> None:
        if isinstance(values, str):
            group.create_dataset(name, data=values, dtype=h5py.string_dtype("utf-8"))
            return
        array: np.ndarray = np.asarray(values)
        if array.dtype.kind in "US":
            group.create_dataset(name, data=array.astype(object), dtype=h5py.string_dtype("utf-8"))
            return
        options: dict[str, object] = {}
        if array.ndim > 0 and array.size > 0:
            options = dict(chunks=True, compression="gzip", compression_opts=compression_level, shuffle=True)
        group.create_dataset(name, data=array, **options)

    per_reading: dict[str, np.ndarray] = {
        "spectrum/radiance": estimate["radiance"],
        "illuminance/lux": estimate["lux"],
        "illuminance/melanopicEdi": estimate["melanopic_edi"],
        "fit/class": estimate["class_index"].astype(np.int8),
        "fit/classProb": estimate["class_prob"],
        "fit/scale": estimate["scale"],
        "fit/predictedCounts": estimate["predicted_counts"],
        "fit/usedChannels": estimate["used_channels"].astype(np.uint8),
        "fit/nearIRFraction": estimate["near_ir_fraction"],
        "fit/priorDistance": estimate["prior_distance"],
    }
    for name, values in list(per_reading.items()) + [(k, v) for k, v in kept.items()]:
        if len(values) != n_readings:
            raise ValueError(f"Expected {n_readings} rows in {name}; got {len(values)}.")

    data_group: h5py.Group = processed_file.create_group(data_path)
    metadata_group: h5py.Group = processed_file.create_group(metadata_path)
    metadata_group.attrs["msTimeOffsetS"] = ms_offset_s

    for group_path, name in _MS_KEPT_DATASETS:
        put(data_group if group_path == MS_PROCESSED_GROUP else metadata_group, name, kept[name])
    for name, values in per_reading.items():
        put(data_group, name, values)
    put(data_group, "spectrum/S", estimate["S"])
    data_group["illuminance"].attrs["units"] = "lux"
    data_group["fit/class"].attrs["classes"] = "0 not fitted, " + ", ".join(
        f"{index + 1} {name}" for index, name in enumerate(cal["classes"])
    )

    settings: dict[str, object] = {
        "worldFrameIndexBoundsConvention": "zero-based world row indices, start inclusive, stop exclusive",
        "windowConvention": "left-open, right-closed; outer time bounds extend to recording edges",
        "windowTimeUnits": "seconds",
        "worldTimestampScale": WORLD_NANOSECONDS_TO_SECONDS,
        "estimator": ms_util.MS_ESTIMATOR_NAME,
        "illuminanceMethod": "minispect-only spectrum (two-class spectral prior) projected through photoreceptor sensitivities",
        "photoreceptorCalibration": "derived/sensorToPhotoreceptorMatrix.mat",
        "radianceUnits": "W/m^2/sr/nm",
        "channels": np.array(ms_util.MS_CHANNEL_NAMES),
        "fittedChannels": np.array(ms_util.MS_CHANNEL_NAMES),
        "classNames": np.array(cal["classes"]),
        "minispectRadianceWeights": cal["weights"],
        "relErr": cal["rel_err"],
        "saturationCount": cal["saturation_count"],
        "ridge": ms_util.MS_ESTIMATOR_RIDGE,
        "scaleSD": ms_util.MS_ESTIMATOR_SCALE_SD,
        "minimumChannels": ms_util.MS_ESTIMATOR_MIN_CHANNELS,
        "weightsFile": cal["weights_file"],
        "weightsCreated": cal["weights_created"],
        "weightsHash": cal["weights_hash"],
        "priorFile": cal["prior_file"],
        "priorCreated": cal["prior_created"],
        "priorHash": cal["prior_hash"],
    }
    for name, value in settings.items():
        put(metadata_group, name, value)

    data_group.attrs.update({
        "msProcessedVersion": ms_util.MS_PROCESSED_VERSION,
        "msEstimator": ms_util.MS_ESTIMATOR_NAME,
        "msWeightsFile": cal["weights_file"],
        "msWeightsCreated": cal["weights_created"],
        "msWeightsHash": cal["weights_hash"],
        "msPriorFile": cal["prior_file"],
        "msPriorCreated": cal["prior_created"],
        "msPriorHash": cal["prior_hash"],
        "msUpdated": f"{datetime.now():%Y-%m-%d %H:%M:%S}",
        "msUpdatedBy": updated_by,
    })
    processed_file.attrs["processedFormatVersion"] = PROCESSED_FORMAT_VERSION


def ms_processed_status(processed_filepath: str | Path) -> tuple[bool, str]:
    """Report whether a processed file's MS results are current.

    Current means: GKA/MSProcessed exists, its msProcessedVersion (missing = 1,
    the joint fit) equals ms_util.MS_PROCESSED_VERSION, and its weights and
    prior hashes equal those of the derived files in use.

    Returns:
        (current, reason): reason is "current" or says what differs.
    """
    cal: dict = ms_util.load_minispect_calibration()
    with h5py.File(processed_filepath, "r") as processed_file:
        group = processed_file.get(MS_PROCESSED_GROUP)
        if not isinstance(group, h5py.Group):
            return False, "no MS group"
        version: int = int(group.attrs.get("msProcessedVersion", 1))
        if version != ms_util.MS_PROCESSED_VERSION:
            return False, f"MS version {version} (code {ms_util.MS_PROCESSED_VERSION})"
        if group.attrs.get("msWeightsHash", "") != cal["weights_hash"]:
            return False, "minispect weights changed"
        if group.attrs.get("msPriorHash", "") != cal["prior_hash"]:
            return False, "spectral prior changed"
    return True, "current"


def update_ms_processed(
    processed_filepaths: str | Path | Sequence[str | Path],
    force: bool = False,
    compression_level: int = 4,
    log: "TimingLog | None" = None,
    local_staging_dir: str | Path | None = DEFAULT_LOCAL_STAGING_DIR,
) -> list[Path]:
    """Recompute the MS results of finished processed files.

    For each file that is not current (ms_processed_status), or every file with
    force=True: read GKA/MSProcessed/counts, run the minispect estimate, and
    replace only GKA/MSProcessed and metadata/GKA/MSProcessed. Counts, time
    vectors and the camera-window bookkeeping are copied unchanged; every other
    group (world frames, eye data, IMU) is untouched. Files that share their
    counts (processed_foveated.hdf5 and processed_median.hdf5 of one recording)
    are fitted once.

    With a local_staging_dir (the default), the file is never opened for
    writing at its own path, which on the NAS may be locked by cloud sync:
    it is copied into a temporary folder there, updated, and sent back with
    copy_to_nas in one sequential copy over the original. If that copy fails,
    the updated local file (complete, world data included) is kept in
    COPY_FAILED_DIR and the error names it; the file at the final path may
    then be partial and needs replacing from there. With local_staging_dir
    None, the file is updated where it is.

    Safety while updating: the root completed attribute is FALSE while the file
    is changed and TRUE again at the end, and the new groups are written under
    temporary names and then renamed.

    Args:
        processed_filepaths: One processed file or several.
        force: Update even if current.
        compression_level: Gzip level of the rewritten datasets.
        log: Optional TimingLog for one line per file (and the copy times).
        local_staging_dir: Local folder for the working copy (default the
            Desktop, as for processing), or None to update in place.

    Returns:
        The files that were updated.

    Raises:
        ValueError: A file is incomplete or lacks the MS groups to update from.
        OSError: A copy fails, local space is short, or a file cannot be written.
    """
    paths: list[Path] = (
        [Path(processed_filepaths)] if isinstance(processed_filepaths, (str, Path))
        else [Path(path) for path in processed_filepaths]
    )
    updated: list[Path] = []
    estimates: dict[str, dict[str, np.ndarray]] = {}
    for path in paths:
        current, reason = ms_processed_status(path)
        if current and not force:
            continue
        if not _is_hdf5_complete(path):
            raise ValueError(f"{path} is incomplete; rebuild it instead of updating it.")
        start: float = time.perf_counter()
        if local_staging_dir is None:
            n_readings: int = _update_ms_groups_in_file(path, estimates, compression_level)
        else:
            with TemporaryDirectory(dir=local_staging_dir, prefix="temp_FLIC_msUpdate_") as staging:
                local_path: Path = Path(staging) / path.name
                size: int = path.stat().st_size
                check_free_space(staging, int(size * 1.05), "Updating the MS results")
                copy_start: float = time.perf_counter()
                shutil.copyfile(path, local_path)
                if local_path.stat().st_size != size:
                    raise OSError(f"Copying {path} to {local_path} gave {local_path.stat().st_size} of {size} bytes")
                if log is not None:
                    elapsed: float = time.perf_counter() - copy_start
                    log(f"copied {path.name} from {path.parent} ({size / 1e9:.1f} GB) in {elapsed:.0f} s "
                        f"({size / 1e6 / max(elapsed, 1e-9):.0f} MB/s)")
                n_readings = _update_ms_groups_in_file(local_path, estimates, compression_level)
                copy_to_nas(local_path, path, log=log)
        updated.append(path)
        if log is not None:
            log(f"MS updated: {path} ({reason}; {n_readings} readings, "
                f"{time.perf_counter() - start:.0f} s)")
    return updated


def _update_ms_groups_in_file(
    path: Path,
    estimates: dict[str, dict[str, np.ndarray]],
    compression_level: int,
) -> int:
    """Replace the MS groups of one processed file where it is (see update_ms_processed).

    estimates caches the fit per distinct set of counts (keyed by their hash),
    so the files of one recording are fitted once. Returns the reading count.
    """
    with h5py.File(path, "r+") as processed_file:
        if not bool(processed_file.attrs.get("completed", False)):
            raise ValueError(f"{path} is incomplete; rebuild it instead of updating it.")
        for group_path, name in _MS_KEPT_DATASETS:
            if f"{group_path}/{name}" not in processed_file:
                raise ValueError(f"{path} lacks /{group_path}/{name}; cannot update the MS results.")
        kept: dict[str, np.ndarray] = {
            name: processed_file[f"{group_path}/{name}"][()] for group_path, name in _MS_KEPT_DATASETS
        }
        ms_offset_s: float = float(processed_file[MS_PROCESSED_METADATA_GROUP].attrs.get(
            "msTimeOffsetS", ms_util.MS_TIME_OFFSET / 1000
        ))

        # Fit once per distinct set of counts.
        key: str = hashlib.sha256(np.ascontiguousarray(kept["counts"]).tobytes()).hexdigest()
        if key not in estimates:
            estimates[key] = ms_util.estimate_minispect_radiance_spectrum(kept["counts"])
        estimate: dict[str, np.ndarray] = estimates[key]

        temporary_data: str = MS_PROCESSED_GROUP + "_updating"
        temporary_metadata: str = MS_PROCESSED_METADATA_GROUP + "_updating"
        processed_file.attrs["completed"] = False
        processed_file.flush()
        for temporary in (temporary_data, temporary_metadata):
            if temporary in processed_file:
                del processed_file[temporary]
        _write_ms_groups(
            processed_file, kept, estimate, ms_offset_s=ms_offset_s,
            compression_level=compression_level, updated_by="inPlace",
            data_path=temporary_data, metadata_path=temporary_metadata,
        )
        processed_file.flush()
        del processed_file[MS_PROCESSED_GROUP]
        del processed_file[MS_PROCESSED_METADATA_GROUP]
        processed_file.move(temporary_data, MS_PROCESSED_GROUP)
        processed_file.move(temporary_metadata, MS_PROCESSED_METADATA_GROUP)
        processed_file.attrs["completed"] = True
    return len(kept["counts"])


def _is_online_only(path: Path) -> bool:
    """Return True for a cloud placeholder whose contents are not on the local disk."""
    info: os.stat_result = path.stat()
    dataless: int = getattr(stat, "SF_DATALESS", 0x40000000)
    return bool(getattr(info, "st_flags", 0) & dataless) or (info.st_size > 0 and info.st_blocks == 0)


def update_ms_processed_tree(
    data_root: str | Path,
    force: bool = False,
    log_path: str | Path | None = None,
    dry_run: bool = False,
    verbose: bool = True,
    local_staging_dir: str | Path | None = DEFAULT_LOCAL_STAGING_DIR,
) -> dict[str, list[Path]]:
    """Bring the MS results of every finished processed file under data_root up to date.

    Looks for processed_foveated.hdf5 and processed_median.hdf5 in each
    recording folder (FLIC_<id>/<activity>/<n>/) and calls update_ms_processed
    on those that are complete and not current. Skips cloud placeholders
    (online-only files) and incomplete files (the batch rebuilds those), and
    logs what it changed.

    Args:
        data_root: For example /Volumes/FLIC_data/lightLogger/scriptedIndoorOutdoor_2026_photophobia.
        force: Update current files too.
        log_path: Optional text log (appended).
        dry_run: Only report what would be updated.
        verbose: Print each line.
        local_staging_dir: Where each file is updated before it is copied back
            (see update_ms_processed); None updates the files where they are.

    Returns:
        Lists of paths keyed "updated" (or "would update" in a dry run),
        "current", "online-only", "incomplete" and "failed".
    """
    outcome: dict[str, list[Path]] = {
        key: [] for key in ("would update" if dry_run else "updated", "current", "online-only", "incomplete", "failed")
    }
    with TimingLog(log_path, echo=verbose) as log:
        log(f"MS update over {data_root} (force={force}, dry_run={dry_run})")
        folders: list[Path] = natsorted({
            path.parent for name in ("processed_foveated.hdf5", "processed_median.hdf5")
            for path in Path(data_root).glob(f"FLIC_*/*/*/{name}")
        })
        for folder in folders:
            candidates: list[Path] = []
            for name in ("processed_foveated.hdf5", "processed_median.hdf5"):
                path: Path = folder / name
                if not path.is_file():
                    continue
                if _is_online_only(path):
                    outcome["online-only"].append(path)
                    log(f"skipped (online-only): {path}")
                elif not _is_hdf5_complete(path):
                    outcome["incomplete"].append(path)
                    log(f"skipped (incomplete): {path}")
                elif not force and ms_processed_status(path)[0]:
                    outcome["current"].append(path)
                else:
                    candidates.append(path)
            if not candidates:
                continue
            if dry_run:
                for path in candidates:
                    outcome["would update"].append(path)
                    log(f"would update: {path} ({ms_processed_status(path)[1]})")
                continue
            try:
                outcome["updated"].extend(update_ms_processed(
                    candidates, force=force, log=log, local_staging_dir=local_staging_dir,
                ))
            except Exception as error:
                outcome["failed"].extend(candidates)
                log(f"FAILED {folder}: {error}")
        log("; ".join(f"{key} {len(paths)}" for key, paths in outcome.items()))
    return outcome



def _copy_ms_results(
    source_filepath: str | Path,
    target_filepath: str | Path,
    overwrite_existing: bool = False,
) -> bool:
    """Copy the processed MS groups from one processed file to another.

    Args:
        source_filepath: A processed file whose MS groups are finished.
        target_filepath: A processed file with the same world reconstruction.
        overwrite_existing: Replace the MS groups even if the target is complete.

    Returns:
        True if the groups were copied (or the target was already complete),
        False if the target's world timestamps or RGB averages differ from the
        source's, in which case nothing was changed.

    Notes:
        The MS fit reads only the world timestamps and RGB averages, so equal
        inputs give the same results; HDF5 object copies keep every stored
        value, attribute and storage setting.
    """
    if not overwrite_existing and _is_hdf5_complete(target_filepath):
        return True

    inputs: tuple[str, ...] = (
        "metadata/GKA/worldProcessed/agcSettings/timestamps", "GKA/worldProcessed/averageFrames",
    )
    with h5py.File(source_filepath, "r") as source, h5py.File(target_filepath, "a") as target:
        for path in inputs:
            if path not in target or not np.array_equal(source[path][:], target[path][:], equal_nan=True):
                return False

        target.attrs["completed"] = False
        for path in ("M", "GKA/MSProcessed", "metadata/GKA/MSProcessed"):
            if path in target:
                del target[path]
        source.copy(source["GKA/MSProcessed"], target["GKA"], name="MSProcessed")
        source.copy(source["metadata/GKA/MSProcessed"], target["metadata/GKA"], name="MSProcessed")
    return True


def _is_hdf5_complete(hdf5_path: str | Path) -> bool:
    """Return False if the file is missing or its root completed flag is unset."""
    if not os.path.isfile(hdf5_path):
        return False

    with h5py.File(hdf5_path, "r") as hdf5_file:
        return bool(hdf5_file.attrs.get("completed", False))


def _align_gaze_to_raw_world_frames(
    recording_path: str | Path,
    intermediate: h5py.File,
) -> tuple[np.ndarray, np.ndarray]:
    """Find the closest cleaned gaze sample for each recorded world frame.

    Args:
        recording_path: Raw GKA recording directory containing the world chunks and config.pkl.
        intermediate: Open intermediate.hdf5 file for the same recording.

    Returns:
        An (N, 2) array of gaze x and y in world camera pixels and an (N,) array
        of ocular torsion in degrees. Both follow the order of the N frames
        stored in the raw chunks and retain any NaNs in the selected samples.

    Raises:
        ValueError: The recorded timestamps do not match the intermediate video,
            the corrected timestamps are invalid, or the number of cleaned gaze
            samples differs from the number of gaze timestamps.

    Notes:
        Frames outside the gaze recording use the first or last gaze sample.
        If a frame falls halfway between two samples, use the earlier one.
    """

    # First, let's get the timestamps for the frames we actually recorded.
    # The intermediate video includes blank frames to fill gaps between recorded frames.
    world: h5py.Group = intermediate["GKA/worldVideo"]
    real_frames: np.ndarray = world_util.generate_real_dummy_frame_distribution(str(recording_path))
    world_time_s: np.ndarray = world["timestampS"][:]
    recorded_time_s: np.ndarray = world_util.world_timestamps_from_chunks(
        str(recording_path), fill_missing_frames=False
    )

    # Check that the real frames still match the raw camera timestamps.
    if (
        not len(recorded_time_s)
        or len(real_frames) != len(world_time_s)
        or not np.array_equal(world_time_s[real_frames], recorded_time_s)
    ):
        raise ValueError(f"Recorded world timestamps do not match {intermediate.filename}")

    # Now we can use the corrected timestamps to compare world frames and gaze
    # samples on the same clock. Both are in seconds relative to the Neon scene camera.
    frame_time_s: np.ndarray = world["commonTCorrected"][:][real_frames]
    cleaned: h5py.Group = intermediate["Neon/eyeData/cleaned"]
    gaze_time_s: np.ndarray = cleaned["commonTCorrected"][:]
    gaze: np.ndarray = cleaned["data"][:]

    if not np.all(np.isfinite(frame_time_s)) or np.any(np.diff(frame_time_s) <= 0):
        raise ValueError(f"Invalid corrected world timestamps in {intermediate.filename}")

    if (
        not len(gaze)
        or len(gaze_time_s) != len(gaze)
        or not np.all(np.isfinite(gaze_time_s))
        or np.any(np.diff(gaze_time_s) <= 0)
    ):
        raise ValueError(f"Invalid cleaned gaze timestamps in {intermediate.filename}")

    # Find the gaze samples on either side of each frame. If the frame falls
    # outside the gaze recording, both indices point to the nearest endpoint.
    right: np.ndarray = np.searchsorted(gaze_time_s, frame_time_s)
    left: np.ndarray = np.maximum(right - 1, 0)
    right = np.minimum(right, len(gaze_time_s) - 1)

    # Use the closer of the two samples for both gaze and torsion.
    nearest_indices: np.ndarray = np.where(
        frame_time_s - gaze_time_s[left] <= gaze_time_s[right] - frame_time_s,
        left,
        right,
    )

    gaze_xy_px: np.ndarray = np.column_stack((gaze["gazeXPx"], gaze["gazeYPx"]))
    return gaze_xy_px[nearest_indices], gaze["torsionDeg"][nearest_indices]


def process_raw_recording(
    path_to_raw: str | Path,
    intermediate_filepath: str | Path,
    processed_filepath: str | Path | Sequence[str | Path],
    age: int,
    overwrite_existing: bool = False,
    verbose: bool = False,
    chunk_ranges: dict[Literal["W", "M"], tuple[int | None]] = {sensor_name: (0, None) for sensor_name in "WM"},
    n_workers: int = world_util.WORLD_IMPUTATION_WORKERS,
    demosaic_n_workers: int = world_util.WORLD_DEMOSAIC_WORKERS,
    median_gaze: bool | Sequence[bool] = False,
    local_staging_dir: str | Path | None = DEFAULT_LOCAL_STAGING_DIR,
    timing_log_dir: str | Path | None = DEFAULT_TIMING_LOG_DIR,
    anti_alias_sigma_deg: float = world_util.WORLD_ANTI_ALIAS_SIGMA_DEG,
) -> None:
    """Process world-camera data first, then the minispectrometer spectra.

    Args:
        path_to_raw: String or Path. Existing nonempty directory of raw world/MS chunks and config.pkl.
            The configuration must be a dictionary with world FPS at
            ["sensors"]["W"]["sensor_mode"]["fps"]; it is passed to both processors.
        intermediate_filepath: Completed intermediate.hdf5. Source video groups are excluded from the copy.
        processed_filepath: Full path to the processed HDF5 file, or a list of paths. With a
            list, median_gaze gives one flag per path, and the world frames are reconstructed
            once and foveated once per file (for example processed_foveated.hdf5 and
            processed_median.hdf5 in one pass).
        overwrite_existing: Rebuild the recording even if the processed file is complete.
        verbose: Display chunk progress bars.
        chunk_ranges: W and M keys mapped to zero-based (start, stop) chunk ranges,
            stop exclusive. None means beginning/end. W must cover all chunks.
        n_workers: World imputation workers, default WORLD_IMPUTATION_WORKERS.
        demosaic_n_workers: Independent world demosaicing workers, default
            WORLD_DEMOSAIC_WORKERS (16). Set both counts to 1 for serial execution.
        anti_alias_sigma_deg: Gaussian low-pass (degrees) applied to the camera
            frames before foveation, default world_util.WORLD_ANTI_ALIAS_SIGMA_DEG
            (0 disables it); recorded in the processed files' metadata.

        age: Required participant age forwarded to world reconstruction.
        median_gaze: Use the median aligned X and Y gaze coordinates and the median
            torsion for every world frame, or one such flag per processed file.
        local_staging_dir: Local folder in which a temporary folder is made to build
            the processed files. Each finished file is then copied once to its final
            path and the local copy deleted (see copy_to_nas). Default: the Desktop.
            None builds the files in place at their final paths.
        timing_log_dir: Local folder for a per-recording timing log
            (<subject>_<activity>_<recording>_<date>_<time>.log). Once the run has
            finished, the log is also written beside the processed files as
            processed_<date>_<time>.log. None keeps no file.

    Returns:
        None. Writes world and MS data under GKA and their settings under metadata/GKA in the processed file.
        Pupil files may be discovered but are not processed by this function.

    Raises:
        AssertionError: The input directory is missing/empty or world metadata
            has an unsupported column count.
        ValueError: World output is incomplete, selected world chunks are empty,
            or data validation/alignment fails in either processing helper.
        TypeError: config.pkl does not contain a dictionary.
        KeyError: Required configuration fields or chunk-range keys are missing.
        NotImplementedError: The requested range excludes world chunks.
        OSError: Input or output files cannot be accessed.

    Notes:
        Selected world chunks must cover the requested MS windows. MS uses saved
        per-frame RGB averages when available. Script callers using worker
        processes need an if __name__ == "__main__" guard.
        With local staging, the final paths are only checked (completed flag)
        before processing and written once at the end by a plain file copy.
        Local space of about PROCESSED_BYTES_PER_FRAME_ESTIMATE per frame and
        file is checked before starting.
    """

    # Accept one processed file or several that share the same reconstruction.
    if isinstance(processed_filepath, (str, Path)):
        processed_filepaths: list[Path] = [Path(processed_filepath)]
        median_flags: list[bool] = [bool(median_gaze)]
    else:
        processed_filepaths = [Path(path) for path in processed_filepath]
        median_flags = (
            [bool(median_gaze)] * len(processed_filepaths) if isinstance(median_gaze, (bool, np.bool_))
            else [bool(flag) for flag in median_gaze]
        )
    if len(median_flags) != len(processed_filepaths) or not processed_filepaths:
        raise ValueError("Give one median_gaze flag per processed file.")

    # Only build the outputs that are missing or incomplete, unless asked to rebuild.
    todo: list[int] = [
        index for index, path in enumerate(processed_filepaths)
        if overwrite_existing or not _is_hdf5_complete(path)
    ]

    # Finished files whose MS results predate the current estimator, weights or
    # prior get new MS groups (minutes: copied to local_staging_dir, updated, and
    # copied back; see update_ms_processed) instead of being rebuilt (hours).
    finished: list[Path] = [path for index, path in enumerate(processed_filepaths) if index not in todo]
    outdated: list[Path] = [path for path in finished if not ms_processed_status(path)[0]]
    if outdated:
        update_label: str = "_".join(outdated[0].parts[-4:-1])
        update_stamp: str = f"{datetime.now():%Y%m%d_%H%M%S}"
        with TimingLog(
            None if timing_log_dir is None else Path(timing_log_dir) / f"{update_label}_msUpdate_{update_stamp}.log",
            echo=verbose,
        ) as update_log:
            update_ms_processed(outdated, log=update_log, local_staging_dir=local_staging_dir)
            update_log.save_copy(outdated[0].parent / f"msUpdate_{update_stamp}.log")

    if not todo:
        return
    processed_filepaths = [processed_filepaths[index] for index in todo]
    median_flags = [median_flags[index] for index in todo]

    # Ensure the raw recording is an existing, non-empty directory.
    assert (
        os.path.isdir(path_to_raw) and len(os.listdir(path_to_raw)) > 0
    ), f"{path_to_raw} must be an existing, non-empty directory"

    # Both sensor processors receive the same recording-level configuration.
    config_path: str = os.path.join(path_to_raw, "config.pkl")
    assert os.path.isfile(config_path), f"Recording: {path_to_raw} missing config.pkl"

    recording_metadata: dict | None = None
    with open(config_path, 'rb') as f:
        recording_metadata = dill.load(f)
    assert isinstance(recording_metadata, dict), f"Recording: {path_to_raw} config.pkl is not a dict"

    # Find the raw chunk files for each sensor.
    files_by_sensor: dict[str, list[tuple[str, str]]] = group_sensors_files(
        path_to_raw
    )
    assert files_by_sensor["W"], f"No world-camera chunks found in: {path_to_raw}"
    assert files_by_sensor["M"], f"No minispectrometer chunks found in: {path_to_raw}"

    # Ensure that the intermediate file exists and 
    # we didn't pass in the same hdf5 file for the intermediate filepath 
    # and the output filepath
    if not _is_hdf5_complete(intermediate_filepath):
        raise ValueError(f"Missing or incomplete intermediate file: {intermediate_filepath}")
    
    for path in processed_filepaths:
        if path.exists() and path.samefile(intermediate_filepath):
            raise ValueError("The intermediate and processed files must be different.")
    if len(set(path.resolve() for path in processed_filepaths)) != len(processed_filepaths):
        raise ValueError("The processed files must be different from each other.")

    # Name the timing log after the recording folder, e.g. FLIC_0020_walkOutdoor_1.
    label: str = "_".join(processed_filepaths[0].parts[-4:-1])
    log_stamp: str = f"{datetime.now():%Y%m%d_%H%M%S}"
    log_path: Path | None = (
        None if timing_log_dir is None else Path(timing_log_dir) / f"{label}_{log_stamp}.log"
    )

    with ExitStack() as stack:
        log: TimingLog = stack.enter_context(TimingLog(log_path, echo=verbose))
        log(f"processing {label} on {describe_machine()}")
        log(f"imputation workers {n_workers}, demosaic workers {demosaic_n_workers}, anti-alias sigma {anti_alias_sigma_deg:g} deg")
        log(f"raw chunks {path_to_raw}")
        log(f"intermediate {intermediate_filepath}")
        recording_start: float = time.perf_counter()

        # Build every output on the local disk, then send each to its final path in
        # one copy (see copy_to_nas). Without a staging folder, build in place.
        build_paths: list[Path]
        if local_staging_dir is None:
            build_paths = list(processed_filepaths)
        else:
            staging_dir: Path = Path(stack.enter_context(
                TemporaryDirectory(dir=local_staging_dir, prefix="temp_FLIC_processing_")
            ))
            build_paths = [staging_dir / path.name for path in processed_filepaths]
            n_real_frames: int = int(world_util.generate_real_dummy_frame_distribution(str(path_to_raw)).sum())
            check_free_space(
                staging_dir, len(build_paths) * n_real_frames * PROCESSED_BYTES_PER_FRAME_ESTIMATE,
                "Building the processed files",
            )
            log(f"building locally in {staging_dir}")

        # Cleaned X and Y gaze coordinates in pixels for each recorded world frame.
        gaze_xy_px: np.ndarray | None = None

        # Ocular torsion in degrees from the same eye sample used for each frame's gaze.
        torsion_deg: np.ndarray | None = None

        # Start each output with the intermediate recording, excluding the three source videos.
        gaze_per_file: list[np.ndarray] = []
        torsion_per_file: list[np.ndarray | None] = []
        for processed_filepath, use_median in zip(build_paths, median_flags):
            processed_filepath.parent.mkdir(parents=True, exist_ok=True)
            with h5py.File(processed_filepath, "w") as output:
                output.attrs["completed"] = False

                with h5py.File(intermediate_filepath, "r") as intermediate:
                    # Keep both timelines in memory so world processing can remove blank frames
                    # even though GKA/worldVideo will be absent from the processed file.
                    world_times: dict[str, np.ndarray] = {
                        name: intermediate["GKA/worldVideo"][name][:]
                        for name in ("commonTUncorrected", "commonTCorrected")
                    }
                    gaze_xy_px, torsion_deg = _align_gaze_to_raw_world_frames(path_to_raw, intermediate)

                    # For the median gaze video, use the same gaze position and the same
                    # torsion for every frame, so the eye holds one fixed orientation.
                    if use_median:
                        gaze_xy_px[:] = np.nanmedian(gaze_xy_px, axis=0)
                        if torsion_deg is not None:
                            torsion_deg = np.full_like(
                                np.asarray(torsion_deg, dtype=float),
                                np.nanmedian(torsion_deg),
                            )
                    gaze_per_file.append(gaze_xy_px)
                    torsion_per_file.append(torsion_deg)

                    # Exclude the intermediate videos from the processed file.
                    videos_to_skip: dict[str, set[str]] = {
                        "GKA": {"worldVideo"},
                        "Neon": {"sceneVideo", "eyeVideo"},
                    }

                    for group in intermediate:
                        # Copy metadata and egocentricMapper in full, including all their
                        # subgroups, because they contain no intermediate videos.
                        if group not in videos_to_skip:
                            intermediate.copy(group, output)
                            continue

                        # GKA and Neon contain intermediate videos. Copy their streams
                        # individually so we can skip just the video subgroups listed above.
                        source: h5py.Group = intermediate[group]
                        destination: h5py.Group = output.create_group(group)
                        for stream in source:
                            if stream not in videos_to_skip[group]:
                                source.copy(stream, destination)

                    # Share the corrected IMU timestamps with the alignment metadata.
                    del output["metadata/timestampAlignment/imuTimeS"]
                    output["metadata/timestampAlignment/imuTimeS"] = output["Neon/IMU/commonTCorrected"]

        # Process the world data first: one reconstruction pass, one foveation per file.
        _process_raw_world_helper(
            build_paths, recording_metadata,
            files=files_by_sensor["W"],
            age=age, gaze_xy_px=gaze_per_file, torsion_deg=torsion_per_file, world_times=world_times,
            chunk_range=chunk_ranges["W"],
            overwrite_existing=overwrite_existing, verbose=verbose,
            n_workers=n_workers, demosaic_n_workers=demosaic_n_workers,
            anti_alias_sigma_deg=anti_alias_sigma_deg,
            timing_log=log,
        )

        # The MS fit depends only on world timestamps and RGB averages, which
        # are the same in every file: fit once, then copy the results.
        ms_start: float = time.perf_counter()
        _process_raw_ms_helper(
            build_paths[0], recording_metadata,
            ms_files=files_by_sensor["M"], world_files=files_by_sensor["W"],
            chunk_range=chunk_ranges["M"], overwrite_existing=overwrite_existing,
            verbose=verbose,
        )
        for processed_filepath in build_paths[1:]:
            if not _copy_ms_results(build_paths[0], processed_filepath, overwrite_existing=overwrite_existing):
                # The world inputs differ (not expected), so fit this file too.
                _process_raw_ms_helper(
                    processed_filepath, recording_metadata,
                    ms_files=files_by_sensor["M"], world_files=files_by_sensor["W"],
                    chunk_range=chunk_ranges["M"], overwrite_existing=overwrite_existing,
                    verbose=verbose,
                )
        log(f"MS: {time.perf_counter() - ms_start:.0f} s")

        # Mark each processed file as completely finished
        for processed_filepath in build_paths:
            with h5py.File(processed_filepath, "r+") as output:
                output.attrs["processedFormatVersion"] = PROCESSED_FORMAT_VERSION
                output.attrs["completed"] = True

        # Send the finished files to their final paths. If one copy fails, keep the
        # files not yet sent (copy_to_nas keeps the failed one) before the
        # temporary folder is removed.
        if local_staging_dir is not None:
            for index, (build_path, final_path) in enumerate(zip(build_paths, processed_filepaths)):
                try:
                    copy_to_nas(build_path, final_path, log=log)
                except OSError:
                    for unsent_path, unsent_final in zip(build_paths[index + 1:], processed_filepaths[index + 1:]):
                        rescue_path: Path = COPY_FAILED_DIR.joinpath(*unsent_final.parts[-4:])
                        rescue_path.parent.mkdir(parents=True, exist_ok=True)
                        shutil.move(unsent_path, rescue_path)
                        log(f"not sent; kept at {rescue_path}")
                    raise

        log(f"finished {label} in {(time.perf_counter() - recording_start) / 3600:.2f} h")

        # Place a copy of the finished log beside the processed files.
        if log_path is not None:
            log.save_copy(processed_filepaths[0].parent / f"processed_{log_stamp}.log")


def _plot_raw_world_helper(
    path_to_raw: str | Path,
    axes: np.ndarray | None = None,
    verbose: bool = False,
) -> tuple[Figure, np.ndarray]:
    """Plot raw world channels and camera settings in a 2-by-1 layout.

    Args:
        path_to_raw: String or Path to raw world chunks and config.pkl.
        axes: Two primary axes in panel order, or None to create a 2-by-1 figure.
        verbose: Show loading and plotting progress bars.


    Returns:
        Figure and primary axes array of shape (2,). Tile 0 shows raw Bayer
        R, G, B and whole-frame means. Tile 1 shows analog/digital gains on
        the left (0-11) and exposure on the right (0-10000 microseconds), with
        a combined legend. All world tiles use time in seconds and frame numbers
        above. The exposure twin axis is not included in the returned array.
        Does not show or save the figure.

    Raises:
        ValueError: The axes count, frame data, or metadata are incompatible.
        KeyError: Required recording configuration fields are missing.
        OSError: Raw chunks or config.pkl cannot be read.
    """

    # The world metadata reader expects a string rather than a Path object.
    path_to_raw = os.fspath(path_to_raw)

    # Validate supplied axes before setting up the figure.
    if axes is not None:
        axes = np.asarray(axes, dtype=object).reshape(-1)
        assert axes.size == 2, f"Raw world plotting requires two axes; got {axes.size}." f" Recording: {path_to_raw}"

    # If we didn't receive axes to plot on, we will create our own figure now
    figure: Figure
    if axes is None:
        figure, axes = plt.subplots(2, 1, figsize=(12, 8), constrained_layout=True)

    # Otherwise, use the figure belonging to the supplied axes.
    else:
        figure = axes[0].figure

    # First, we get the world metadata from the chunks. This would include things
    # such as the timestamp and AGC settings. We do not fill missing frames here
    # with NaN, as it's unneeded
    metadata: pd.DataFrame = world_util.world_metadata_from_chunks(
        path_to_raw, fill_missing_frames=False, verbose=verbose,
    )

    # Then, we plot the raw RGB channels of the camera sensor
    world_util.plot_world_camera_channels(path_to_raw, ax=axes[0], verbose=verbose)


    # The settings plot handles both value scales and their combined legend.
    world_util.plot_world_camera_settings(
        metadata, ax=axes[1], time_origin=0, verbose=verbose,
    )
    return figure, axes


def _plot_raw_ms_helper(
    path_to_raw: str | Path,
    ax: Axes | None = None,
    verbose: bool = False,
) -> tuple[Figure, Axes]:
    """Plot raw AS spectral channel counts in a single tile.

    Args:
        path_to_raw: String or Path to paired raw MS timestamp and reading chunks.
        ax: Destination axis, or None to create a 1-by-1 figure.
        verbose: Show chunk loading and plotting progress bars.

    Returns:
        Figure and primary Axes. The single tile shows each AS channel's counts
        against its recorded time in seconds, with a channel legend. TS, LS,
        and temperature are omitted. Does not show or save the figure.

    Raises:
        ValueError: No nonempty chunks exist or readings and timestamps disagree.
        OSError: The directory or chunk files cannot be read.
    """

    # If no ax provided, make a figure to plot on
    if ax is None:
        _, ax = plt.subplots(figsize=(12, 5), constrained_layout=True)

    # Create arrays to hold the timestamp buffer and the readings buffer as
    # we read them in
    timestamp_buffer: list[np.ndarray] = []
    reading_buffer: list[np.ndarray] = []

    # Use the MS timestamps directly; they are already in seconds.
    for metadata_path, data_path in tqdm(group_sensors_files(path_to_raw)["M"], desc="Loading raw MS chunks", disable=not verbose):
        # Read in the 1D timestamp buffer
        timestamps: np.ndarray = np.load(metadata_path).reshape(-1)

        # Read in the 2D (nReads, bufferSize) readings array
        readings: np.ndarray = np.load(data_path)

        # Readings buffer needs to be 2D and the number of readings and timestamps must agree
        if readings.ndim != 2 or len(readings) != len(timestamps):
            raise ValueError(f"MS readings and timestamps disagree: {data_path}")

        # Possible to have an empty chunk, in that case just skip
        if len(readings) == 0:
            continue

        # Otherwise, append this chunk's readings to the buffer
        timestamp_buffer.append(timestamps)
        reading_buffer.append(readings)

    # Make sure we have some chunk at all
    if not reading_buffer:
        raise ValueError(f"No nonempty MS chunks found: {path_to_raw}")

    # Join nonempty chunks in recording order, keeping counts aligned with time.
    timestamps = np.concatenate(timestamp_buffer)
    readings = np.concatenate(reading_buffer)

    # Only provide the AS panel so the shared plotter skips TS, LS, and TEMP.
    ms_util.plot_chunk_readings(
        timestamps, readings, axes={"AS_ax": ax}, verbose=verbose,
    )

    return ax.figure, ax


def _plot_raw_eye_helper(
    recording_path: str | Path,
    axes: np.ndarray | None = None,
    verbose: bool = False,
) -> tuple[Figure, np.ndarray]:
    """Plot raw eye summaries in a 6-by-1 layout.

    Args:
        recording_path: GKA/number recording directory. Raw and processed
            paths follow the FLIC_raw/FLIC_processing and sibling Neon/number layout.
        axes: 6 primary axes, or None to create a figure.
        verbose: Reserved for consistency with the other plotting helpers.

    Returns:
        Figure and primary axes array of shape (6,). Panels show pupil
        diameter, mean eyelid aperture, left-minus-right aperture, and gaze X/Y.
        Raw plots also show blink events. Gaze comes from the raw gaze.csv;
        all signals retain their native samples, outliers, and missing values.
        Times are Neon seconds relative to the first raw gaze sample.
        Does not show or save the figure.

    Raises:
        ValueError: Axes count, export selection, or timestamps are invalid.
        KeyError: A required CSV column is missing.
        OSError: A required recording file cannot be read.
    """
    # Check supplied axes before loading the recording.
    if axes is not None:
        axes = np.asarray(axes, dtype=object).reshape(-1)
        if axes.size != 6:
            raise ValueError(f"Raw eye plotting requires 6 axes; got {axes.size}." f" Recording: {recording_path}")

    # Locate the numbered recording's Neon export and, for cleaned data, its mapper output.
    recording_path = Path(recording_path)
    raw_recording_path: Path = Path(
        str(recording_path).replace("/FLIC_processing/", "/FLIC_raw/")
    )
    raw_neon_path: Path = (
        raw_recording_path.parent.parent / "Neon" / raw_recording_path.name
    )

    # Find one raw eye export for this recording.
    eye_state_paths: list[Path] = list(raw_neon_path.rglob("3d_eye_states.csv"))
    if len(eye_state_paths) != 1:
        raise ValueError(f"Expected one eye-state export in {raw_neon_path}; found {len(eye_state_paths)}.")

    eye_table: pd.DataFrame = pd.read_csv(eye_state_paths[0])
    eye_timestamps_ns: np.ndarray = eye_table["timestamp [ns]"].to_numpy()
    gaze_table: pd.DataFrame = pd.read_csv(eye_state_paths[0].parent / "gaze.csv")
    gaze_timestamps_ns: np.ndarray = gaze_table["timestamp [ns]"].to_numpy()

    # Validate the timelines before aligning their clocks.
    for name, timestamps in (
        ("Eye state", eye_timestamps_ns),
        ("Raw gaze", gaze_timestamps_ns),
    ):
        if (not len(timestamps) or not np.all(np.isfinite(timestamps))
                or np.any(timestamps[1:] <= timestamps[:-1])):
            raise ValueError(f"{name} timestamps must be finite and strictly increasing." f" Recording: {recording_path}")

    # Raw Neon signals share their own clock, independent of the GKA sensors.
    # Use the first gaze sample as zero for gaze, eye states, and blink events.
    neon_origin_ns: int | float = gaze_timestamps_ns[0]

    # Subtract the large epoch values before converting to seconds.
    eye_time_s: np.ndarray = (eye_timestamps_ns - neon_origin_ns).astype(float) * 1e-9
    gaze_time_s: np.ndarray = (gaze_timestamps_ns - neon_origin_ns).astype(float) * 1e-9
    panel_times_s: list[np.ndarray] = [eye_time_s] * 3 + [gaze_time_s] * 2
    panel_values: list[pd.Series] = [
        eye_table[["pupil diameter left [mm]", "pupil diameter right [mm]"]].mean(axis=1),
        eye_table[["eyelid aperture left [mm]", "eyelid aperture right [mm]"]].mean(axis=1),
        eye_table["eyelid aperture left [mm]"] - eye_table["eyelid aperture right [mm]"],
        gaze_table["gaze x [px]"], gaze_table["gaze y [px]"],
    ]

    blinks: pd.DataFrame = pd.read_csv(eye_state_paths[0].parent / "blinks.csv")
    blink_start_timestamps_ns: np.ndarray = blinks["start timestamp [ns]"].to_numpy()
    blink_end_timestamps_ns: np.ndarray = blinks["end timestamp [ns]"].to_numpy()
    if (not np.all(np.isfinite(blink_start_timestamps_ns)) or not np.all(np.isfinite(blink_end_timestamps_ns))
            or np.any(blink_end_timestamps_ns < blink_start_timestamps_ns)):
        raise ValueError("Blink events must have finite, ordered start/end times." f" Recording: {recording_path}")

    # Create the figure only after the input data have been validated.
    figure: Figure
    if axes is None:
        figure, axes = plt.subplots(6, 1, figsize=(14, 24), constrained_layout=True)
    else:
        figure = axes[0].figure

    titles: list[str] = ["Pupil Diameter", "Mean Eyelid Aperture (L/R Combined)",
              "Eyelid Aperture Difference (Left - Right)", "Gaze X", "Gaze Y"]
    labels: list[str] = ["Diameter [mm]", "Aperture [mm]", "Difference [mm]",
              "Position [px]", "Position [px]"]

    for axis, time, value, title, label in zip(axes, panel_times_s, panel_values, titles, labels):
        axis.plot(time, value, "k.", markersize=3, linewidth=1)
        axis.set_title(title, fontsize=12, fontweight="bold", pad=20)
        axis.set_ylabel(label)

    # Include every event edge, including blinks between gaze samples.
    blink_timestamps_ns: np.ndarray = np.unique(np.concatenate((gaze_timestamps_ns, blink_start_timestamps_ns, blink_end_timestamps_ns)))
    blink_active: np.ndarray = np.zeros(len(blink_timestamps_ns), dtype=float)
    for start, end in zip(blink_start_timestamps_ns, blink_end_timestamps_ns):
        blink_active[(blink_timestamps_ns >= start) & (blink_timestamps_ns < end)] = 1

    blink_time_s: np.ndarray = (blink_timestamps_ns - neon_origin_ns).astype(float) * 1e-9
    axes[5].step(blink_time_s, blink_active, where="post", color="black")
    axes[5].set_title("Raw Blink Events", fontsize=12, fontweight="bold", pad=20)
    axes[5].set_ylabel("Blink Active")
    axes[5].set_ylim(-0.1, 1.1)

    for axis in axes:
        axis.set_xlabel("Raw Neon time from first gaze [s]")
        axis.tick_params(axis="x", labelbottom=True)
        axis.grid(True, alpha=0.3)
        axis.margins(x=0)

    return figure, axes


def _read_hdf5_dataset(source: h5py.File, path: str, legacy_path: str) -> np.ndarray:
    """Read a dataset from a current or older transformed recording."""
    return source[path if path in source else legacy_path][:]


def _read_ms_timestamps_gka_s(saved_ms: h5py.File) -> np.ndarray:
    """Read transformed MS timestamps in GKA seconds, including older recordings."""
    timestamps: np.ndarray = saved_ms["timestamps"][:]

    # Older transformed files saved raw seconds and applied the offset at plot time.
    if "msTimeOffsetS" not in saved_ms.attrs and "ms_time_offset_s" not in saved_ms.attrs:
        timestamps = timestamps + ms_util.MS_TIME_OFFSET / 1000

    return timestamps


def _plot_processed_eye_helper(
    recording_path: str | Path,
    axes: np.ndarray | None = None,
    verbose: bool = False,
) -> tuple[Figure, np.ndarray, np.ndarray, np.ndarray]:
    """Plot cleaned eye summaries using the shared GKA clock.

    Args:
        recording_path: GKA/number recording directory. Raw and processed
            paths follow the FLIC_raw/FLIC_processing and sibling Neon/number layout.
        axes: 5 primary axes, or None to create a figure.
        verbose: Reserved for consistency with the other plotting helpers.

    Returns:
        Figure, primary axes array of shape (5,), original world timestamps
        in GKA seconds, and offset-corrected MS elapsed seconds relative to
        the first world frame. The caller reuses these times for the MS plots. Panels show pupil
        diameter, mean eyelid aperture, left-minus-right aperture, and gaze X/Y.
        Only saved cleaned signals are plotted; no blink channel is inferred.
        Times are GKA seconds relative to the first world frame.
        Does not show or save the figure.

    Raises:
        ValueError: Axes count, export selection, or timestamps are invalid.
        KeyError: A required CSV column is missing.
        OSError: A required recording file cannot be read.
    """
    # Check supplied axes before loading the recording.
    if axes is not None:
        axes = np.asarray(axes, dtype=object).reshape(-1)
        if axes.size != 5:
            raise ValueError(f"Cleaned eye plotting requires 5 axes; got {axes.size}." f" Recording: {recording_path}")

    recording_path = Path(recording_path)

    # Processed GKA and Neon attempts are siblings under the same activity.
    # Their raw inputs follow the same layout on the FLIC_raw volume.
    mapper_path: Path = (
        recording_path.parent.parent / "Neon" / recording_path.name / "egocentric_mapper_results"
    )
    raw_recording_path: Path = Path(
        str(recording_path).replace("/FLIC_processing/", "/FLIC_raw/")
    )
    raw_neon_path: Path = (
        raw_recording_path.parent.parent / "Neon" / raw_recording_path.name
    )

    # Load the original Neon timestamps by name. These source times are also
    # needed to identify the rows retained by the unchanged eye cleaner
    mapped_world_timestamp_table: pd.DataFrame = pd.read_csv(mapper_path / "alternative_camera_timestamps.csv")
    mapped_world_ns: np.ndarray = mapped_world_timestamp_table["timestamp [ns]"].to_numpy()

    eye_state_export_paths: list[Path] = list(raw_neon_path.rglob("3d_eye_states.csv"))
    if(len(eye_state_export_paths) != 1):
        raise ValueError(f"Expected one eye-state export in {raw_neon_path}; found {len(eye_state_export_paths)}.")

    eye_state_table: pd.DataFrame = pd.read_csv(eye_state_export_paths[0])
    mapped_gaze_table: pd.DataFrame = pd.read_csv(mapper_path / "alternative_camera_gaze.csv")
    eye_state_ns: np.ndarray = eye_state_table["timestamp [ns]"].to_numpy()
    mapped_gaze_ns: np.ndarray = mapped_gaze_table["timestamp [ns]"].to_numpy()

    # Use the saved MS samples so the aligned timestamps match the plotted rows
    with h5py.File(recording_path / "M" / "transformed.hdf5", "r") as saved_ms:
        ms_timestamps_s: np.ndarray = _read_ms_timestamps_gka_s(saved_ms)

    # Align the Neon streams to the world camera. MS is already in GKA seconds.
    neon_dir: Path = eye_state_export_paths[0].parent
    aligned: dict = align_sensors.align_timestamps(
        {"world": raw_recording_path, "ms": None},
        {"raw": {
             "3d_eye_states": eye_state_ns,
             "gaze": neon_dir / "gaze.csv",
             "blinks": neon_dir / "blinks.csv",
             "imu": neon_dir / "imu.csv",
             "world_timestamps": neon_dir / "world_timestamps.csv",
         },
         "egocentric_video_mapper_results": {
             "alternative_camera_timestamps": mapped_world_ns,
             "alternative_camera_gaze": mapped_gaze_ns,
         }},
    )
    raw_world_time_s: np.ndarray = aligned["gka"]["world"]
    ms_clock_s: np.ndarray = ms_timestamps_s - raw_world_time_s[0]

    # Verify the cleaner's elapsed times on its original Neon clock. Plotting
    # uses the corresponding aligned gaze rows, not these original times
    first_world_frame_neon_ns: int | float = mapped_world_ns[0]
    eye_state_time_s: np.ndarray = (eye_state_ns - first_world_frame_neon_ns) / 1e9
    mapped_gaze_time_s: np.ndarray = (mapped_gaze_ns - first_world_frame_neon_ns) / 1e9
    if(len(eye_state_time_s) == 0 or len(mapped_gaze_time_s) == 0):
        raise ValueError(f"Eye state and mapped gaze timestamps must be nonempty. Recording: {recording_path}")

    cleaned_eye_table: pd.DataFrame = pd.read_csv(mapper_path / "cleaned_eye_data.csv")

    # Reproduce the cleaner's sample selection to verify that this CSV belongs
    # to these source exports before recovering its absolute position in time.
    overlap_mask: np.ndarray = (
        (mapped_gaze_time_s >= max(mapped_gaze_time_s[0], eye_state_time_s[0]))
        & (mapped_gaze_time_s <= min(mapped_gaze_time_s[-1], eye_state_time_s[-1]))
    )
    overlapping_gaze_time_s: np.ndarray = mapped_gaze_time_s[overlap_mask]
    # The cleaner converts epoch nanoseconds to float before subtraction;
    # allow sub-microsecond rounding when comparing its elapsed seconds.
    if (not len(overlapping_gaze_time_s) or len(overlapping_gaze_time_s) != len(cleaned_eye_table)
            or not np.allclose(cleaned_eye_table["time [s]"],
                               (overlapping_gaze_time_s - overlapping_gaze_time_s[0]),
                               rtol=0, atol=1e-6)):
        raise ValueError("Cleaned eye time does not match the source gaze/eye overlap." f" Recording: {recording_path}")

    # Plot every saved cleaned row. The overlap above identifies the CSV's
    # time origin; it does not trim the saved signals or zero each sensor
    # independently. Preserve the delay relative to the first world frame.
    # Do not clip to the world-video interval: negative times and eye samples
    # after the last world frame remain visible on the shared time axis.
    cleaned_time_s: np.ndarray = (
        aligned["neon"]["egocentric_video_mapper_results"]["alternative_camera_gaze"][overlap_mask]
        - raw_world_time_s[0]
    )
    if not np.all(np.isfinite(cleaned_time_s)) or np.any(np.diff(cleaned_time_s) <= 0):
        raise ValueError(f"Cleaned eye times must be finite and strictly increasing. Recording: {recording_path}")
    panel_times_s: list[np.ndarray] = [cleaned_time_s] * 5
    panel_values: list[np.ndarray] = [cleaned_eye_table[column].to_numpy() for column in (
        "pupil diameter [mm]", "eyelid aperture [mm]",
        "eyelid aperture difference [mm]", "gaze x [px]", "gaze y [px]",
    )]

    # Create the figure only after the input data have been validated.
    figure: Figure
    if axes is None:
        figure, axes = plt.subplots(5, 1, figsize=(14, 20), constrained_layout=True)
    else:
        figure = axes[0].figure

    titles: list[str] = ["Pupil Diameter", "Mean Eyelid Aperture (L/R Combined)",
              "Eyelid Aperture Difference (Left - Right)", "Gaze X", "Gaze Y"]
    labels: list[str] = ["Diameter [mm]", "Aperture [mm]", "Difference [mm]",
              "Position [px]", "Position [px]"]

    for axis, time, value, title, label in zip(axes, panel_times_s, panel_values, titles, labels):
        axis.plot(time, value, "r-", markersize=3, linewidth=1)
        axis.set_title(title, fontsize=12, fontweight="bold", pad=20)
        axis.set_ylabel(label)

    for axis in axes:
        axis.set_xlabel("GKA time from first world frame [s]")
        axis.tick_params(axis="x", labelbottom=True)
        axis.grid(True, alpha=0.3)
        axis.margins(x=0)

    return figure, axes, raw_world_time_s, ms_clock_s


def plot_raw_recording(
    path_to_raw: str | Path,
    verbose: bool = False,
    plot_title: str | None = None,
    time_range: tuple[int | float, int | float] | None = None,
) -> tuple[Figure, np.ndarray]:
    """Plot raw sensors and uncleaned eye summaries in a 9-by-1 figure.

    Args:
        path_to_raw: String or Path to raw world/MS chunks and config.pkl.
        verbose: Show loading and plotting progress bars.
        plot_title: Figure title; None uses the recording directory basename.
        time_range: (start, end) in each panel's displayed seconds, including start
            and excluding end. None plots all saved samples, including cleaned
            eye samples outside the world-video interval. Frame numbers
            retain their original positions in the recording. Raw eyes use seconds
            since the first raw gaze sample, independently of the GKA clock.

    Returns:
        Figure and primary axes array of shape (9,). Top: raw Bayer R, G, B
        and whole-frame means. Middle: analog/digital gains on the left and
        exposure in microseconds on the right, with a combined legend.
        Third: AS spectral channel counts with a channel legend. All tiles
        use time in seconds; world tiles also show frame numbers above.
        The exposure twin axis is excluded from the array. The figure is
        neither shown nor saved, and is closed if plotting fails.

    Raises:
        ValueError: Data are empty, malformed, or misaligned.
        KeyError: Required recording configuration fields are missing.
        OSError: The recording directory, chunks, or config.pkl cannot be read.
    """

    # Time bounds use the displayed clock described above.
    if time_range is not None:
        assert len(time_range) == 2, f"time_range must contain (start, end); got {time_range}." f" Recording: {path_to_raw}"
        assert all(isinstance(value, (int, float, np.integer, np.floating)) for value in time_range), (
            f"time_range bounds must be numbers; got {time_range}." f" Recording: {path_to_raw}"
        )
        assert np.all(np.isfinite(time_range)), f"time_range bounds must be finite; got {time_range}." f" Recording: {path_to_raw}"
        assert time_range[0] < time_range[1], f"time_range requires start < end; got {time_range}." f" Recording: {path_to_raw}"

    path_to_raw = os.path.abspath(os.path.expanduser(path_to_raw))

    # Reserve two world panels, one MS panel, and six eye panels.
    # Keep independent horizontal axes because raw sensor clocks are not aligned.
    figure: Figure
    axes: np.ndarray
    figure, axes = plt.subplots(
        9, 1, figsize=(14, 36), constrained_layout=True,
    )

    # As in the processed plotter, load eyes, world, and MS through their helpers.
    # Raw eye data need no world-to-Neon clock conversion.
    try:
        _plot_raw_eye_helper(path_to_raw, axes[3:], verbose=verbose)
        _plot_raw_world_helper(path_to_raw, axes[:2], verbose=verbose)
        _plot_raw_ms_helper(path_to_raw, axes[2], verbose=verbose)

        for axis in axes:
            axis.set_xlabel("GKA time [s]" if axis in axes[:3] else "Raw Neon time from first gaze [s]")
            axis.tick_params(axis="x", labelbottom=True)
            axis.set_title(axis.get_title(), fontsize=12, fontweight="bold", pad=20)
            for child in axis.child_axes:
                if isinstance(child, SecondaryAxis):
                    child.set_xlabel(child.get_xlabel(), fontsize=9, labelpad=3)

    # If an error happens, close the figure
    except Exception:
        plt.close(figure)
        raise

    # Use the recording name unless the caller provides a custom title.
    if plot_title is None:
        plot_title = os.path.basename(path_to_raw)
    figure.suptitle(plot_title)

    # Apply the selected time display window after all panels and labels exist.
    # This changes the plotted data only; the raw sensor files remain unchanged.
    if time_range is not None:
        # Include samples at the start time, but exclude samples at the end time.
        start_time: int | float = time_range[0]
        end_time: int | float = time_range[1]

        # `axes` contains the primary time-series panels. `figure.axes` also
        # contains the exposure twin axis created by the camera-settings helper.
        # Include primary panels and any twin axes sharing their time coordinates
        # so exposure is masked along with the gain and raw sensor traces.
        time_axes: list[Axes] = [
            axis for axis in figure.axes
            if any(
                axis is primary or axis.get_shared_x_axes().joined(axis, primary)
                for primary in axes.flat
            )
        ]

        axis: Axes
        line: Line2D
        for axis in time_axes:
            # A panel may contain multiple lines, each with its own sensor timestamps.
            # For example, world-camera frames and MS readings have different sampling rates.
            for line in axis.lines:
                line_time: np.ndarray = np.asarray(line.get_xdata(), dtype=float)

                # Copy into floating-point storage so NaNs can be assigned safely,
                # even when the original plotted values were integer counts.
                line_values: np.ndarray = np.asarray(line.get_ydata(), dtype=float).copy()
                outside_range: np.ndarray = (line_time < start_time) | (line_time >= end_time)

                # Hide values outside the window without deleting their timestamps.
                # Keeping the time coordinates preserves the existing frame-number mapping.
                line_values[outside_range] = np.nan
                line.set_ydata(line_values)

            # Recalculate data limits from the modified lines. Autoscaled value axes
            # then fit the remaining finite samples; explicitly fixed scales stay fixed.
            axis.relim()
            axis.autoscale_view()

            # Set the requested horizontal window explicitly, including intervals
            # near the boundaries that contain no recorded samples.
            axis.set_xlim(start_time, end_time)

    return figure, axes


def _interpolate(values: np.ndarray, source: np.ndarray, target: np.ndarray) -> np.ndarray:
    """Interpolate coordinates and extend endpoint slopes into plot margins.

    Args:
        values: Coordinates to transform.
        source: Increasing source coordinates with at least two samples.
        target: Corresponding target coordinates, the same length as source.

    Returns:
        Array with the shape of values, linearly interpolated inside source
        bounds and linearly extrapolated using the endpoint slopes outside.
    """
    result: np.ndarray = np.interp(values, source, target)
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


def _plot_processed_world_helper(
    world_path: str | Path,
    axes: np.ndarray | None = None,
    verbose: bool = False,
    *,
    time_origin_s: float = 0.0,
) -> tuple[Figure, np.ndarray]:
    """Plot processed world data in a 4-by-1 layout.

    Args:
        world_path: String or Path to W, containing transformed.hdf5.
        axes: Four primary axes in panel order, or None to create a 4-by-1 figure.
        verbose: Show loading and averaging progress bars.


        time_origin_s: GKA timestamp to subtract for an elapsed-time axis.

    Returns:
        Figure and four primary axes: L+M, L-M, S-(L+M), and saved scene
        illuminance in lux. Each opponent channel has its own scale. Channel
        means are computed together in one pass and stored in an (N, 3)
        matrix before plotting. Twin axes are excluded. Does not show or save.

    Raises:
        AssertionError: Timestamp or frame shapes do not match the
            expected dimensions or frame counts.
        ValueError: Axes count or timestamp values are invalid.
        OSError: The HDF5 file or camera calibration cannot be read.
        KeyError: A required dataset is missing.
    """

    # Validate supplied axes before setting up the figure.
    if axes is not None:
        axes = np.asarray(axes, dtype=object).reshape(-1)
        assert len(axes) == 4, f"World plotting requires four axes; got {len(axes)}." f" Recording: {Path(world_path).parent}"

    # Create a local figure only when the caller has not supplied axes.
    figure: Figure
    if axes is None:
        figure, axes = plt.subplots(
            4, 1, figsize=(12, 14), sharex=True, constrained_layout=True
        )
    else:
        figure = axes[0].figure

    # First, let's open the hdf5 file
    with h5py.File(os.path.join(world_path, "transformed.hdf5"), "r") as hdf5_filepointer:
        # Let's first get the sensor timestamps, which are stored as nanoseconds.
        # These are all read into memory
        time: np.ndarray = hdf5_filepointer["agcSettings/timestamps"][:] * WORLD_NANOSECONDS_TO_SECONDS

        # World is already on the GKA clock; only shift the display origin.
        time = time - time_origin_s

        # Scene illuminance is stored in lux, with one value per world frame.
        scene_illuminance: np.ndarray = _read_hdf5_dataset(hdf5_filepointer, "data/sceneIlluminance", "data/scene_illuminance")
        assert scene_illuminance.shape == time.shape, (
            "data/scene_illuminance must have one value per world timestamp; "
            f"expected {time.shape}, got {scene_illuminance.shape}."
            f" Recording: {Path(world_path).parent}"
        )

        # Then, let's get the frames datagroup. These are not yet read into memory
        frames: h5py.Dataset = hdf5_filepointer["data/frames"]

        # Validate dimensions before indexing shapes or comparing frame counts.
        assert time.ndim == 1, (
            "agcSettings/timestamps must have shape (nFrames,); "
            f"got shape {time.shape} with {time.ndim} dimensions."
            f" Recording: {Path(world_path).parent}"
        )
        assert frames.ndim == 4, (
            "data/frames must have shape (nFrames, azimuth, elevation, channel); "
            f"got shape {frames.shape} with {frames.ndim} dimensions."
            f" Recording: {Path(world_path).parent}"
        )

        # Each image must have one timestamp and the three opponent channels.
        assert frames.shape[0] == len(time), (
            "data/frames and agcSettings/timestamps must have matching frame counts; "
            f"got {frames.shape[0]} frames and {len(time)} timestamps."
            f" Recording: {Path(world_path).parent}"
        )
        assert frames.shape[-1] == 3, (
            "data/frames must contain 3 channels (L+M, L-M, S-(L+M)); "
            f"got {frames.shape[-1]} channels in shape {frames.shape}."
            f" Recording: {Path(world_path).parent}"
        )

        # Define the size of chunks of frames we will read into memory
        chunk_size: int = 1000

        # Calculate the number of chunks the dataset contains
        num_chunks: int = (len(time) + chunk_size - 1) // chunk_size


        opponent_channel_means: np.ndarray = np.full((len(time), 3), np.nan)

        # Iterate over the chunks in the dataset
        for chunk_index in tqdm(
            range(num_chunks), desc="Loading world chunks", disable=not verbose,
        ):
            # Get the start stop of this chunk in the dataset, then load it into a
            # buffer in memory
            start: int = chunk_index * chunk_size
            stop: int = min(start + chunk_size, len(time))
            buffer: np.ndarray = frames[start:stop]

            # We are interested in storing the average opponent channel and plotting these
            # so average the finite locations in this frame and save it into the buffer
            for frame_index in tqdm(
                range(len(buffer)), desc="Averaging opponent frames",
                disable=not verbose, leave=False,
            ):
                frame: np.ndarray = buffer[frame_index]
                output_frame_index: int = start + frame_index

                # Average L+M, L-M, and S-(L+M) separately over their valid pixels.
                for channel_index in range(frame.shape[-1]):
                    channel: np.ndarray = frame[:, :, channel_index]
                    valid_pixels: np.ndarray = channel[np.isfinite(channel)]

                    # Leave the initialized NaN when this channel has no valid pixels.
                    if valid_pixels.size == 0:
                        continue

                    opponent_channel_means[output_frame_index, channel_index] = valid_pixels.mean()

    # First three panels: separate spatial means of each opponent channel.
    channel_labels: tuple[str, ...] = ("L+M", "L-M", "S-(L+M)")
    channel_colors: tuple[str, ...] = ("black", "darkorange", "purple")
    for channel_index, (label, color) in enumerate(zip(channel_labels, channel_colors)):
        axes[channel_index].plot(
            time, opponent_channel_means[:, channel_index], color=color,
        )
        axes[channel_index].set_title(f"Average {label} radiance")
        axes[channel_index].set_ylabel(f"Mean {label}")

    # Fourth panel: scene illuminance computed from the reconstructed RGB radiance.
    axes[3].plot(time, scene_illuminance, color="gray", label="Camera photopic illuminance")
    axes[3].set_title("Camera illuminance")
    axes[3].set_ylabel("Illuminance [lux]")

    # Add stored-frame coordinates above the world panels.
    for axis in axes:
        if not axis.get_visible():
            continue
        axis.set_xlabel("time [s]")
        axis.tick_params(axis="x", labelbottom=True)
        axis.set_title(axis.get_title(), fontsize=12, fontweight="bold", pad=20)
        axis.grid(True, alpha=0.25)
        frame_timestamps: np.ndarray = np.asarray(time, dtype=float)
        if (frame_timestamps.ndim != 1 or frame_timestamps.size == 0
                or not np.all(np.isfinite(frame_timestamps)) or np.any(np.diff(frame_timestamps) <= 0)):
            raise ValueError("Frame timestamps must be finite, nonempty, and increasing." f" Recording: {Path(world_path).parent}")

        # Interpolate frame positions so dropped frames do not distort the time scale.
        frame_indices: np.ndarray = np.arange(len(frame_timestamps), dtype=float)
        if len(frame_timestamps) == 1:
            frame_timestamps = np.array([frame_timestamps[0], frame_timestamps[0] + 1])
            frame_indices = np.array([0., 1.])

        frame_axis: SecondaryAxis = axis.secondary_xaxis(
            "top", functions=(
                lambda times: _interpolate(times, frame_timestamps, frame_indices),
                lambda frames: _interpolate(frames, frame_indices, frame_timestamps),
            ),
        )
        frame_axis.set_xlabel("Frame number", fontsize=9, labelpad=3)
        frame_axis.xaxis.set_major_locator(plt.MaxNLocator(nbins=6, integer=True))

    return figure, axes


def _plot_processed_ms_helper(
    ms_path: str | Path,
    axes: np.ndarray | None = None,
    verbose: bool = False,
    *,
    aligned_timestamps_s: np.ndarray | None = None,
) -> tuple[Figure, np.ndarray]:
    """Plot processed MS spectra and fit values in a 2-by-1 layout.

    Args:
        ms_path: String or Path to M, containing transformed.hdf5.
        axes: Two primary axes in panel order, or None to create a 2-by-1 figure.
        verbose: Reserved for consistency with the other plotting helpers.

        aligned_timestamps_s: Already corrected GKA times from align_timestamps,
            optionally relative to the plot origin. None uses saved GKA times
            with the MS calibration offset applied for a standalone plot.

    Returns:
        Figure and primary axes array of shape (2,). Tile 0 is a spectral
        radiance heatmap with time horizontally, wavelength vertically
        (400-900 nm), and a radiance colorbar. Tile 1 shows the overall fit
        value divided by the per-reading mean calibrated MS measurement over
        time. Supplied aligned times already include the MS calibration offset.
        The colorbar axis is excluded
        from the returned array. Does not show or save the figure.

    Raises:
        AssertionError: Axes count, timestamps, wavelength sampling, or dataset
            shapes are incompatible.
        OSError: The HDF5 file cannot be opened.
        KeyError: A required dataset is missing.
    """

    # Validate supplied axes before setting up the figure.
    if axes is not None:
        axes = np.asarray(axes, dtype=object).reshape(-1)
        assert len(axes) == 2, (
            "MS plotting requires two axes; "
            f"got {len(axes)} axes after flattening."
            f" Recording: {Path(ms_path).parent}"
        )

    # Create a local figure only when the caller has not supplied axes.
    figure: Figure
    if axes is None:
        figure, axes = plt.subplots(
            2, 1, figsize=(12, 7), sharex=True, constrained_layout=True
        )
    else:
        figure = axes[0].figure

    # Open the processed MS file and load one spectrum and fit value per reading.
    with h5py.File(
        os.path.join(ms_path, "transformed.hdf5"), "r"
    ) as hdf5_file:
        # MS timestamps are already stored in seconds.
        timestamps: np.ndarray = _read_ms_timestamps_gka_s(hdf5_file)

        # Older transformations kept spectra and fit diagnostics directly under data.
        data_group = hdf5_file["data"]
        if "spectrum" in data_group:
            spectrum_group = data_group["spectrum"]
            fit_group = data_group["fit"]
            raw_counts: np.ndarray = data_group["counts"][:]
        else:
            spectrum_group = data_group
            fit_group = data_group
            raw_counts = data_group["counts/readings"][:]

        spectral_radiance: np.ndarray = spectrum_group["radiance"][:]
        wavelength_sampling: np.ndarray = spectrum_group["S"][:].reshape(-1)
        fit_residual_norms: np.ndarray = fit_group["fVal"][:]
        radiance_weights: np.ndarray = _read_hdf5_dataset(hdf5_file, "metadata/minispectRadianceWeights", "metadata/minispect_radiance_weights")

    # The joint plots use seconds relative to the first world frame.
    if aligned_timestamps_s is not None:
        if(aligned_timestamps_s.shape != timestamps.shape):
            raise ValueError("Aligned MS timestamps must match the saved MS samples.")
        timestamps = aligned_timestamps_s

    # Validate timestamps before computing intervals or checking aligned shapes.
    assert timestamps.ndim == 1, (
        "MS timestamps must have shape (nReadings,); "
        f"got shape {timestamps.shape} with {timestamps.ndim} dimensions."
        f" Recording: {Path(ms_path).parent}"
    )
    assert timestamps.size > 0, (
        f"MS timestamps must be nonempty; got shape {timestamps.shape}." f" Recording: {Path(ms_path).parent}"
    )
    assert np.all(np.isfinite(timestamps)), (
        "MS timestamps must be finite; "
        f"nonfinite values at indices {np.flatnonzero(~np.isfinite(timestamps))[:10]}."
        f" Recording: {Path(ms_path).parent}"
    )

    timestamp_intervals: np.ndarray = np.diff(timestamps)
    assert np.all(timestamp_intervals > 0), (
        "MS timestamps must be strictly increasing; "
        f"nonpositive intervals start at indices "
        f"{np.flatnonzero(timestamp_intervals <= 0)[:10]}, with differences "
        f"{timestamp_intervals[timestamp_intervals <= 0][:10]}."
        f" Recording: {Path(ms_path).parent}"
    )

    # Validate the wavelength grid before indexing it or converting its count.
    assert wavelength_sampling.size == 3, (
        "MS wavelength sampling must contain [start, step, count]; "
        f"got {wavelength_sampling.size} values: {wavelength_sampling}."
        f" Recording: {Path(ms_path).parent}"
    )
    assert np.all(np.isfinite(wavelength_sampling)), (
        "MS wavelength sampling must be finite; "
        f"got {wavelength_sampling}."
        f" Recording: {Path(ms_path).parent}"
    )
    assert wavelength_sampling[1] > 0, (
        "MS wavelength step must be positive; "
        f"got {wavelength_sampling[1]} nm."
        f" Recording: {Path(ms_path).parent}"
    )
    assert wavelength_sampling[2] > 0, (
        "MS wavelength sample count must be positive; "
        f"got {wavelength_sampling[2]}."
        f" Recording: {Path(ms_path).parent}"
    )
    assert wavelength_sampling[2] == int(wavelength_sampling[2]), (
        "MS wavelength sample count must be an integer; "
        f"got {wavelength_sampling[2]}."
        f" Recording: {Path(ms_path).parent}"
    )

    # Require one spectrum and one fit residual norm per timestamp.
    assert spectral_radiance.shape == (len(timestamps), int(wavelength_sampling[2])), (
        "MS spectral radiance must have shape (nReadings, nWavelengths); "
        f"expected {(len(timestamps), int(wavelength_sampling[2]))}, "
        f"got {spectral_radiance.shape}."
        f" Recording: {Path(ms_path).parent}"
    )
    assert fit_residual_norms.shape == (len(timestamps),), (
        "MS fit residual norms must have shape (nReadings,); "
        f"expected {(len(timestamps),)}, got {fit_residual_norms.shape}."
        f" Recording: {Path(ms_path).parent}"
    )

    # The joint fit uses seven MS channels, calibrated into radiance units.
    assert raw_counts.ndim == 2, (
        f"MS counts must have shape (nReadings, channels); got {raw_counts.shape}." f" Recording: {Path(ms_path).parent}"
    )
    assert raw_counts.shape[0] == len(timestamps), (
        f"MS counts must have {len(timestamps)} rows; got {raw_counts.shape[0]}." f" Recording: {Path(ms_path).parent}"
    )
    assert radiance_weights.shape == (7,), (
        f"Expected seven saved MS calibration weights; got {radiance_weights.shape}." f" Recording: {Path(ms_path).parent}"
    )
    assert raw_counts.shape[1] >= len(radiance_weights), (
        f"MS counts need at least {len(radiance_weights)} channels; got {raw_counts.shape[1]}." f" Recording: {Path(ms_path).parent}"
    )
    assert np.all(np.isfinite(radiance_weights)), (
        f"MS calibration weights must be finite; got {radiance_weights}." f" Recording: {Path(ms_path).parent}"
    )

    # Match the count-to-radiance conversion used by the joint estimator.
    calibrated_ms_measurements: np.ndarray = (
        raw_counts[:, :len(radiance_weights)] / 10 ** radiance_weights
    )
    mean_ms_measurements: np.ndarray = calibrated_ms_measurements.mean(axis=1)

    # Normalize each residual independently; undefined ratios remain missing.
    valid_readings: np.ndarray = (
        np.isfinite(mean_ms_measurements)
        & (mean_ms_measurements > 0)
        & np.isfinite(fit_residual_norms)
    )
    normalized_fit_values: np.ndarray = np.full(fit_residual_norms.shape, np.nan)
    normalized_fit_values[valid_readings] = (
        fit_residual_norms[valid_readings] / mean_ms_measurements[valid_readings]
    )

    # S stores the starting wavelength, step size, and sample count.
    wavelengths: np.ndarray = (
        wavelength_sampling[0]
        + wavelength_sampling[1] * np.arange(int(wavelength_sampling[2]))
    )

    # Top panel: spectral radiance across wavelength and time.
    # Transpose spectra so rows represent wavelength and columns represent time.
    radiance_mesh: QuadMesh = axes[0].pcolormesh(
        timestamps,
        wavelengths,
        np.ma.masked_invalid(spectral_radiance.T),
        shading="auto",
        cmap="viridis",
    )
    figure.colorbar(radiance_mesh, ax=axes[0], label="Spectral radiance")
    axes[0].set_title("Spectral radiance over time")
    axes[0].set_ylabel("Wavelength [nm]")
    axes[0].set_ylim(400, 900)

    # Bottom panel: fit residual relative to mean calibrated MS signal over time.
    axes[1].plot(timestamps, normalized_fit_values, color="tab:blue")
    axes[1].set_title("Normalized fit value")
    axes[1].set_ylabel("Residual norm / mean MS measurement")

    # Label both time axes without reporting progress for routine formatting.
    axis: Axes
    for axis in axes:
        axis.set_xlabel("time [s]")
        axis.tick_params(axis="x", labelbottom=True)
        axis.set_title(axis.get_title(), fontsize=12, fontweight="bold", pad=20)

    # Add a grid to the fit panel; the heatmap already fills the spectral panel.
    axes[1].grid(True, alpha=0.25)

    return figure, axes


def plot_processed_recording(
    recording_directory: str | Path,
    verbose: bool = False,
    *,
    plot_title: str | None = None,
    time_range: tuple[int | float, int | float] | None = None,
) -> tuple[Figure, np.ndarray]:
    """Plot processed world, MS, and cleaned eye time series.

    Args:
        recording_directory: String or Path to the parent directory containing
            W/transformed.hdf5 and M/transformed.hdf5.
        verbose: Show loading and plotting progress bars.
        plot_title: Figure title; None uses the recording directory basename.
        time_range: (start, end) in GKA seconds since the first world
            frame, including start
            and excluding end. None plots all saved samples, including cleaned
            eye samples outside the world-video interval. Frame numbers
            retain their original positions in the recording.


    Returns:
        Figure and primary axes array of shape (6, 2).
        The final five panels contain cleaned eye summaries; the last tile is hidden.
        First three rows, left column: L+M,
        L-M, and S-(L+M) on the left; MS spectral radiance, normalized fit
        value, and photopic/melanopic illuminance on the right. Every subplot
        displays its own time labels. The colorbar axis is excluded.
        Does not show or save; closes the figure on failure.

    Raises:
        OSError: A sensor file or calibration cannot be read.
        KeyError: A required dataset is missing.
        AssertionError: Dataset shapes or timestamps are incompatible.
    """

    # Time bounds use the displayed clock described above.
    if time_range is not None:
        assert len(time_range) == 2, f"time_range must contain (start, end); got {time_range}." f" Recording: {recording_directory}"
        assert all(isinstance(value, (int, float, np.integer, np.floating)) for value in time_range), (
            f"time_range bounds must be numbers; got {time_range}." f" Recording: {recording_directory}"
        )
        assert np.all(np.isfinite(time_range)), f"time_range bounds must be finite; got {time_range}." f" Recording: {recording_directory}"
        assert time_range[0] < time_range[1], f"time_range requires start < end; got {time_range}." f" Recording: {recording_directory}"

    # First, we will get the recording directory that was input
    recording_directory = os.path.abspath(os.path.expanduser(recording_directory))

    world_clock_s: np.ndarray
    ms_clock_s: np.ndarray

    # Place world and MS panels side by side on one shared horizontal axis.
    figure: Figure
    axes: np.ndarray
    figure, axes = plt.subplots(
        6, 2, figsize=(18, 28.2),
        sharex=True, constrained_layout=True,
    )

    try:
        # We first load and plot the eye data. This is so that
        # we have a common clock for all of the other sensors and do not need
        # to update it later
        _, _, world_clock_s, ms_clock_s = _plot_processed_eye_helper(
            recording_directory, axes[3:].flat[:5], verbose=verbose,
        )
        axes[-1, -1].set_visible(False)

        # First, let's plot the world plots along the first column
        _plot_processed_world_helper(
            os.path.join(recording_directory, "W"),
            np.array([*axes[:3, 0], axes[2, 1]], dtype=object),
            verbose=verbose, time_origin_s=world_clock_s[0],
        )

        # Next, let's plot the MS plots along the second column
        _plot_processed_ms_helper(
            os.path.join(recording_directory, "M"), axes[:2, 1],
            verbose=verbose, aligned_timestamps_s=ms_clock_s,
        )

        # Compare saved illuminance values using each sensor's own timestamps.
        with h5py.File(
            os.path.join(recording_directory, "M", "transformed.hdf5"), "r"
        ) as hdf5_file:
            ms_timestamps: np.ndarray = hdf5_file["timestamps"][:]
            ms_illuminance: np.ndarray = hdf5_file["data/illuminance/lux"][:]
            ms_melanopic_edi: np.ndarray = _read_hdf5_dataset(hdf5_file, "data/illuminance/melanopicEdi", "data/illuminance/melanopic_edi")

        # Use exactly the same correction and clock mapping as the MS panels.
        if(ms_timestamps.shape != ms_clock_s.shape):
            raise ValueError("Aligned MS timestamps must match the saved illuminance samples.")
        ms_timestamps = ms_clock_s

        axes[2, 1].plot(
            ms_timestamps, ms_illuminance,
            color="black", label="MS photopic illuminance",
        )
        axes[2, 1].plot(
            ms_timestamps, ms_melanopic_edi,
            color="blue", label="MS melanopic EDI",
        )
        axes[2, 1].set_title("Photopic illuminance and melanopic EDI", fontsize=12, fontweight="bold", pad=20)
        axes[2, 1].legend(loc="upper right")

        for axis in axes.flat:
            if axis.get_visible():
                axis.set_xlabel("GKA time from first world frame [s]")

    # If any error occurs, we need to close the figure
    except Exception:
        # Avoid leaving a partially populated figure open if loading fails.
        plt.close(figure)
        raise

    # Use the recording name unless the caller provides a custom title.
    if plot_title is None:
        plot_title = os.path.basename(recording_directory)
    figure.suptitle(plot_title)

    # Apply the selected time display window after all panels and labels exist.
    # This changes the plotted data only; the saved sensor datasets remain unchanged.
    if time_range is not None:
        # Include samples at the start time, but exclude samples at the end time.
        start_time: int | float = time_range[0]
        end_time: int | float = time_range[1]

        # Select the time-series panels and exclude the spectral colorbar,
        # whose coordinates represent radiance rather than recording time.
        time_axes: list[Axes] = [
            axis for axis in figure.axes
            if any(
                axis is primary or axis.get_shared_x_axes().joined(axis, primary)
                for primary in axes.flat
            )
        ]

        axis: Axes
        line: Line2D
        for axis in time_axes:
            # A panel may contain multiple lines, each with its own sensor timestamps.
            # The world and MS panels have different sampling rates.
            for line in axis.lines:
                line_time: np.ndarray = np.asarray(line.get_xdata(), dtype=float)

                # Copy into floating-point storage so NaNs can be assigned safely,
                # even when the original plotted values were integer counts.
                line_values: np.ndarray = np.asarray(line.get_ydata(), dtype=float).copy()
                outside_range: np.ndarray = (line_time < start_time) | (line_time >= end_time)

                # Hide values outside the window without deleting their timestamps.
                # Keeping the time coordinates preserves the existing frame-number mapping.
                line_values[outside_range] = np.nan
                line.set_ydata(line_values)

            # Recalculate data limits from the modified lines. Autoscaled value axes
            # then fit the remaining finite samples; explicitly fixed scales stay fixed.
            axis.relim()
            axis.autoscale_view()

            # Set the requested horizontal window explicitly, including intervals
            # near the boundaries that contain no recorded samples.
            axis.set_xlim(start_time, end_time)

        # The spectral heatmap is a QuadMesh, not a line, so the loop above did not
        # mask its values. Each heatmap column corresponds to one MS reading.
        # The fit-value line retains the same complete MS timestamp array.
        ms_time: np.ndarray = np.asarray(axes[1, 1].lines[0].get_xdata(), dtype=float)
        outside_ms_range: np.ndarray = (ms_time < start_time) | (ms_time >= end_time)
        spectral_mesh: QuadMesh = axes[0, 1].collections[0]

        # Preserve existing missing spectra as NaNs and work on a separate copy.
        # Restore wavelength-by-time shape if Matplotlib exposes a flattened array.
        spectral_values: np.ndarray = np.asarray(spectral_mesh.get_array().filled(np.nan)).copy()
        spectral_values = spectral_values.reshape(-1, len(ms_time))

        # Hide every wavelength for excluded readings, using their timestamps rather
        # than the inferred left/right edges of the heatmap cells. The color scale stays unchanged.
        spectral_values[:, outside_ms_range] = np.nan
        spectral_mesh.set_array(np.ma.masked_invalid(spectral_values))

    return figure, axes


def animate_processed_recording(
    recording_directory: str | Path,
    verbose: bool = False,
    *,
    plot_title: str | None = None,
    time_range: tuple[int | float, int | float] | None = None,
    output_path: str | Path,
    gif_fps: float = 5.0,
    dpi: int = 60,
    overwrite_existing: bool = False,
) -> Path:
    """Save an L+M camera video above the processed plots as a lossless AVI.

    Eye data are always included. All sensor paths are derived from the recording directory.
    Reuse plot_processed_recording to draw the selected interval, then move red
    time bars across its panels alongside the corresponding camera frames.

    Args:
        recording_directory: String or Path to the parent directory containing
            W/transformed.hdf5 and M/transformed.hdf5.
        verbose: Show loading, plotting, and animation-rendering progress bars.
        plot_title: Figure title; None uses the recording directory basename.
        time_range: (start, end) on the same clock as plot_processed_recording,
            including start
            and excluding end. None animates the complete camera recording.
        output_path: Required destination string or Path ending in .avi.
            Parent directories are created if needed.
        gif_fps: Positive output sampling and playback rate in frames per second.
            Defaults to 5.0; playback preserves recording time.
        dpi: Positive integer resolution for rendering the processed plot.
            Defaults to 60 dots per inch.
        overwrite_existing: Allow replacing an existing output video.
            Defaults to False.

    Returns:
        Absolute Path to the saved AVI video.

    Raises:
        AssertionError: Animation settings, time bounds, or camera data are invalid.
        FileExistsError: The destination exists and overwrite_existing is False.
        OSError: Input data cannot be read or output files cannot be written.
        KeyError: A required sensor dataset is missing.
        RuntimeError: The video encoder cannot open its output file.

    Notes:
        The plots describe the selected interval while the red time bars move.
        Camera timestamp gaps appear black instead
        of holding an outdated frame. L+M display scaling uses a one-second
        source window, including neighboring frames outside the selected interval.

        Rendered PNGs are staged in a temporary directory and encoded through
        video_io.dir_to_video. Memory use does not grow with animation duration,
        but temporary disk usage does. The figure and temporary frames are cleaned
        up on completion or failure. The finished video is moved to the requested
        destination after encoding.
    """
    assert np.isfinite(gif_fps), f"Animation gif_fps must be finite; got {gif_fps}." f" Recording: {recording_directory}"
    assert gif_fps > 0, f"Animation gif_fps must be positive; got {gif_fps}." f" Recording: {recording_directory}"
    assert isinstance(dpi, int), f"dpi must be an integer; got {dpi}." f" Recording: {recording_directory}"
    assert dpi > 0, f"dpi must be positive; got {dpi}." f" Recording: {recording_directory}"

    # Resolve paths once so later file operations do not depend on the working directory.
    recording_directory = Path(recording_directory).expanduser().resolve()
    output_path = Path(output_path).expanduser().resolve()

    # Ensure that the output path is correctly a .avi path and that if it exists,
    # we will not overwrite it unless we intended to
    assert output_path.suffix.lower() == ".avi", f"Output must be an AVI file; got {output_path}."
    if output_path.exists() and not overwrite_existing:
        raise FileExistsError(f"Animation already exists: {output_path}")

    # Build the figure once without the video component for this time range
    figure: Figure
    axes: np.ndarray
    figure, axes = plot_processed_recording(
        recording_directory, verbose=verbose, plot_title=plot_title, time_range=time_range,
    )

    # Next, we will generate the animation on top of this plotted basis
    try:

        # Next, we will set the DPI of the figure, this lowers quality but increases speed
        figure.set_dpi(dpi)

        # Render directly to pixels without opening an interactive plotting window.
        canvas: FigureCanvasAgg = FigureCanvasAgg(figure)

        # Camera plot timestamps correspond directly to saved opponent-map frames.
        camera_time: np.ndarray = np.asarray(axes[2, 1].lines[0].get_xdata(), dtype=float)
        assert camera_time.size > 0, "Animation requires at least one camera frame." f" Recording: {recording_directory}"
        assert np.all(np.isfinite(camera_time)), "Camera timestamps contain nonfinite values." f" Recording: {recording_directory}"
        assert np.all(np.diff(camera_time) > 0), "Camera timestamps must be strictly increasing." f" Recording: {recording_directory}"

        # Open up the saved processed world camera information
        with h5py.File(recording_directory / "W" / "transformed.hdf5", "r") as saved:
            # Get the frames dataset and the saved FPS
            frames: h5py.Dataset = saved["data/frames"]
            camera_fps: float = float(saved["metadata/fps"][()])
            assert np.isfinite(camera_fps), f"Saved camera FPS must be finite; got {camera_fps}." f" Recording: {recording_directory}"
            assert camera_fps > 0, f"Saved camera FPS must be positive; got {camera_fps}." f" Recording: {recording_directory}"
            assert len(frames) == len(camera_time), "Camera timestamps and saved frames must have equal lengths." f" Recording: {recording_directory}"

            # Include the final stored frame for its nominal duration by default.
            start_time: float
            end_time: float

            # Define the range of the video to illustrate. The above plot already
            # took care of this, we just also need to do this for the video part
            # If if no specific time range, just take the first adn last timestamp
            if time_range is None:
                start_time = float(camera_time[0])

                # The end is exlusive, so need to add 1/camera_fps at the end
                end_time = float(camera_time[-1] + 1 / camera_fps)

            # Otherwise, use the specified time range
            else:
                start_time = float(time_range[0])
                end_time = float(time_range[1])

            # Each timestamp below becomes one output video frame. For example,
            # gif_fps=5 samples the recording every 0.2 seconds. Encoding those
            # images at 5 frames per second keeps playback at the recorded speed.
            # Stop before end_time to match the plotter's [start, end) selection.
            animation_times: np.ndarray = np.arange(start_time, end_time, 1 / gif_fps)

            # Add one red vertical line to each visible time-series panel.
            # Keep the line objects so we can move them instead of rebuilding plots.
            # The returned axes array excludes the colorbar.
            cursors: list[Line2D] = [
                axis.axvline(start_time, color="red", linewidth=1.5)
                for axis in axes.flat if axis.get_visible()
            ]

            # Render the figure before reading its pixel dimensions. These dimensions
            # determine the width of the video and the space reserved for the plot.
            canvas.draw()

            plot_width: int
            plot_height: int
            plot_width, plot_height = canvas.get_width_height()

            # Reserve a camera area above the plot, half as tall as the plot is wide.
            # The camera image will be resized and centered within this area.
            camera_height: int = plot_width // 2

            # Stack the camera area above the plot to get the total video height.
            # Adding dimension % 2 adds one pixel only when that dimension is odd.
            # Even dimensions avoid encoder cropping, and all frames use this same size.
            video_width: int = plot_width + plot_width % 2
            video_height: int = plot_height + camera_height
            video_height += video_height % 2

            # The display converter uses neighboring source frames to calculate
            # the mean and standard deviation used to scale L+M into display values.
            # Use one second at camera_fps, not gif_fps: these are camera frames,
            # not output video frames. A shorter recording uses all available frames.
            # The actual window position is chosen separately for each frame below.
            window_frames: int = min(len(frames), max(1, int(round(camera_fps))))
            output_path.parent.mkdir(parents=True, exist_ok=True)

            # Save rendered images on disk so we do not keep the entire video in RAM.
            # This directory and its PNGs are removed automatically when the block exits.
            with TemporaryDirectory(prefix="processed_animation_") as temporary_directory:
                image_directory: Path = Path(temporary_directory) / "frames"
                image_directory.mkdir()

                frame_number: int
                timestamp: np.floating
                cursor: Line2D

                # frame_number names the output PNG; timestamp selects the camera
                # image and positions every red time bar for that same instant.
                for frame_number, timestamp in enumerate(tqdm(
                    animation_times, desc="Rendering processed animation", disable=not verbose,
                )):
                    # Move both endpoints of each vertical line to the current time.
                    # The sensor curves still describe the full selected
                    # interval; only the red markers change from one frame to the next.
                    for cursor in cursors:
                        cursor.set_xdata([timestamp, timestamp])

                    canvas.draw()

                    # Capture the newly rendered plot as an image. Copy the pixel
                    # buffer because Matplotlib reuses it on the next canvas.draw().
                    # Convert RGBA to RGB so it matches the camera image and video.
                    plot_image: Image.Image = Image.fromarray(
                        np.asarray(canvas.buffer_rgba()).copy(),
                    ).convert("RGB")

                    # searchsorted(..., side="right") finds the first camera time
                    # strictly after this output time. Subtracting one selects the
                    # most recent camera frame at or before it, including exact matches.
                    # A result of -1 means the output time precedes the first camera frame.
                    source_index: int = int(np.searchsorted(camera_time, timestamp, side="right") - 1)
                    camera_image: Image.Image = Image.new("RGB", (plot_width, camera_height), "black")

                    # Start with a black camera area and replace it only if a recent
                    # source frame exists. One nominal camera frame lasts 1/camera_fps
                    # seconds; the 1.5 multiplier allows modest timestamp jitter.
                    # If the latest frame is older than that, leave the area black
                    # instead of holding an old image across a missing-frame gap.
                    if source_index >= 0 and timestamp - camera_time[source_index] < 1.5 / camera_fps:
                        # Center the normalization window on the selected source frame.
                        # max(..., 0) prevents starting before the recording; the outer
                        # min keeps the full window inside the end of the dataset.
                        # Near either end, shift the window inward without shortening it.
                        # This window may include frames outside the requested time range
                        # because those neighbors are used for display scaling only.
                        window_start: int = min(
                            max(source_index - window_frames // 2, 0),
                            len(frames) - window_frames,
                        )
                        opponent_frames: np.ndarray = frames[window_start:window_start + window_frames]
                        display_frames: np.ndarray = world_util.opponentmap_to_videoframe(
                            opponent_frames, fps=camera_fps, window_seconds=1.0,
                        )

                        # source_index refers to the full recording; subtract window_start
                        # to locate that frame within the small buffer we just converted.
                        # Select channel zero (L+M) and represent its grayscale values
                        # as RGB. The converter already handles the image orientation.
                        local_index: int = source_index - window_start
                        lm_image: Image.Image = Image.fromarray(
                            display_frames[local_index, ..., 0],
                        ).convert("RGB")

                        # Calculate the scale needed to fit each dimension, then choose
                        # the smaller scale so neither width nor height exceeds the area.
                        # Apply that same scale to both dimensions to preserve proportions.
                        # LANCZOS smooths the resized image; max(1, ...) avoids zero pixels.
                        image_scale: float = min(plot_width / lm_image.width, camera_height / lm_image.height)
                        lm_image = lm_image.resize(
                            (max(1, int(lm_image.width * image_scale)),
                             max(1, int(lm_image.height * image_scale))),
                            Image.Resampling.LANCZOS,
                        )

                        # Split the unused width and height equally on both sides.
                        # These offsets center the image within the black camera area.
                        camera_position: tuple[int, int] = (
                            (plot_width - lm_image.width) // 2,
                            (camera_height - lm_image.height) // 2,
                        )
                        camera_image.paste(lm_image, camera_position)

                    # Compose the final frame: camera at the top, plot directly below.
                    # PIL positions are (left, top), so the plot starts at camera_height.
                    # The white background also fills any one-pixel padding added above.
                    combined_image: Image.Image = Image.new(
                        "RGB", (video_width, video_height), "white",
                    )
                    combined_image.paste(camera_image, (0, 0))
                    combined_image.paste(plot_image, (0, camera_height))

                    # Save one PNG per output timestamp. Eight-digit numbering gives
                    # each frame a unique name in playback order (00000000.png, etc.).
                    # dir_to_video reads these images after the rendering loop finishes.
                    combined_image.save(image_directory / f"{frame_number:08d}.png")

                # Let's turn this directory of frames into a video, output at a temporary location for now
                temporary_video: Path = Path(temporary_directory) / "animation.avi"
                video_io.dir_to_video(str(image_directory), str(temporary_video), fps=gif_fps)

                # Move the finished video to the requested output location.
                shutil.move(str(temporary_video), str(output_path))

        return output_path

    finally:
        # Release the plot even if reading, rendering, or video encoding fails.
        plt.close(figure)


def main() -> None:
    """Provide a placeholder script entry point without processing data.

    Args:
        None.

    Returns:
        None.
    """
    pass


if __name__ == "__main__":
    main()
