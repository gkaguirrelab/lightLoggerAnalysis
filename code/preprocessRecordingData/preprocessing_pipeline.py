"""Preprocessing pipeline for FLIC light logger recording data."""

# How this file fits together
# ---------------------------
# process_subjects runs the notebook stages through transformation; importing does
# not run the pipeline. Python organizes files and recordings, the camera
# utilities handle world data, and MATLAB handles much of the SPD analysis.
#
# The main flow is: transfer/download -> verify_data_integrity -> world videos
# -> gaze mapping -> tag/task selection and virtual foveation -> SPD analysis.
# For raw checks and the measured camera FPS calculation, start at
# verify_data_integrity. display_integrity_issues formats its returned results.
#
# Current raw folders use FLIC_<ID>/<activity>/<GKA or Neon>/<attempt number>.
# Neon attempts contain timeseries_and_video_export and native_recording_data.
# Some older helpers below still use one unnumbered recording per activity;
# the comments at those functions point out the paths they expect.
#
# Subject/activity filters map numeric subject IDs to sets of activity names.
# None selects spreadsheet subjects and activities; an empty dict selects none.
# Pairs also present in the skip dictionary are warned about and excluded.
#
from email.policy import default
import os
from collections import defaultdict
import pickle
import shutil
from natsort import natsorted, natsort_keygen
import re
from tqdm.auto import tqdm
from typing import Any, BinaryIO, Iterable, Literal
import pathlib
import sys
import zipfile
import warnings
import math
from concurrent.futures import Future, ThreadPoolExecutor
from queue import Queue
from threading import Event
import tempfile
import time
import traceback
from datetime import datetime
import h5py
import matplotlib.pyplot as plt
import scipy.io
import numpy as np
import copy
import dill
import requests
import pandas as pd
from openpyxl import load_workbook
from openpyxl.styles import Alignment, Font
from openpyxl.workbook.workbook import Workbook
from openpyxl.worksheet.worksheet import Worksheet

# Construct the paths to our custom utility libraries
light_loger_analysis_dir: str = str(pathlib.Path(__file__).parents[2]) 
video_util_path: str = os.path.join(light_loger_analysis_dir, "code", "library", "matlabIO", "python_libraries")
align_sensors_util_path: str = os.path.join(light_loger_analysis_dir, "code", "alignSensors", "pythonCode")
spd_util_path: str = os.path.join(light_loger_analysis_dir, "code", "analyzeSPD", "pythonCode")
eye_tracking_util_path: str = os.path.join(light_loger_analysis_dir, "code", "analyzeEyeTracking", "pythonCode")
sensor_utility_path: str = os.path.join(light_loger_analysis_dir, "code", "library", "sensor_utility")
local_llm_util_path: str = os.path.join(light_loger_analysis_dir, "code", "library")

custom_library_paths: list[str] = (light_loger_analysis_dir, video_util_path, align_sensors_util_path, spd_util_path, sensor_utility_path, eye_tracking_util_path, local_llm_util_path)
assert all(os.path.exists(path) for path in custom_library_paths)

for path in custom_library_paths:
    sys.path.append(path)

# Import the custom libraries
import sensors_utility
import ms_util
import video_io 
import align_sensors
import rig_gaze_mapping
import spd_util
import world_util
import cleanEyeTracking
import local_llm_util

# Lossless gzip level for the three videos in intermediate.hdf5 (1 fastest, 9 smallest).
# On 300 real frames per video of FLIC_0020 walkOutdoor (M4 Max), level 1 projects
# the videos from 101.9 to 42.6 GB with about 14 min of compression for the
# recording; level 4 gives 42.3 GB but takes about 20 min.
INTERMEDIATE_VIDEO_GZIP_LEVEL: int = 1


def process_subjects(
    subjects_and_activities_to_process: dict[int, set[str] | dict[str, None]] | None=None,
    subjects_and_activities_to_skip: dict[int, set[str]] | None=None,
    overwrite_existing: dict[str, bool] | None=None,
    verbose: bool=True,
    *,
    raw_dir: str="/Volumes/FLIC_raw/NEWscriptedIndoorOutdoorVideos2026/usableSubjects",
    data_dir: str="/Volumes/FLIC_data/lightLogger/scriptedIndoorOutdoor_2026_photophobia",
    n_workers: int=world_util.WORLD_IMPUTATION_WORKERS,
    demosaic_n_workers: int=world_util.WORLD_DEMOSAIC_WORKERS,
    anti_alias_sigma_deg: float=world_util.WORLD_ANTI_ALIAS_SIGMA_DEG,
    gaze_source: Literal["mapper", "rig"]="rig",
    censor_binocular_disagreement: bool=False,
) -> None:
    """Run the notebook's processing stages through world/MS transformation.

    For each selected activity, stage Neon files in a temporary Desktop folder, generate
    world videos, map gaze, clean eye data and write intermediate.hdf5.
    Integrity checks and the later virtual-foveation/SPD stages are excluded.
    A stage failure prints its traceback, warns, and skips the rest of that activity.

    Args:
        subjects_and_activities_to_process: Numeric subject IDs mapped to activity
            sets or dictionaries keyed by activity name. Dictionary keys run in
            insertion order within each subject. Sets have no guaranteed order.
            None selects all subjects and activities from the spreadsheets.
        subjects_and_activities_to_skip: Subject/activity pairs to exclude.
            Skip pairs take precedence; neither input dictionary is modified.
        overwrite_existing: Per-stage overwrite flags keyed by function name:
            generate_world_videos, generate_egocentric_mapper_results,
            map_gaze_to_world, clean_eye_data, run_transformation_pipeline,
            generate_intermediate_hdf5, and populate_FLIC_data.
            Missing keys and False values preserve existing outputs for that
            stage. None defaults to False for every stage. If an intermediate
            file is missing or incomplete, run all stages through HDF5 generation.
            Generating an intermediate file also runs eye cleaning if needed.
            After cleanup, regenerate the staged inputs before rebuilding.
        verbose: Show subject and activity progress bars, stage messages, and eye-cleaning plots.
        raw_dir: Directory containing the already acquired raw recordings.
        data_dir: FLIC_data experiment root for intermediate.hdf5
            and both processed files, grouped by subject, activity and recording.
        n_workers: Number of workers for world-frame imputation.
        demosaic_n_workers: Number of workers for world-frame demosaicing.
        anti_alias_sigma_deg: Gaussian low-pass (degrees) applied to the camera
            frames before foveation; 0 disables it.
        gaze_source: World-camera gaze that cleaning uses: "rig" (rig geometry,
            map_gaze_to_world; the default) or "mapper" (egocentric mapper).
            Both are kept.
        censor_binocular_disagreement: Remove gaze samples where the two eyes
            disagree (rig mapping flag) before filling; see clean_eye_data.

    Returns:
        None.

    Raises:
        AssertionError: No subjects were supplied, a selected
            activity has no recordings for either sensor, or the GKA and Neon
            recording numbers differ.

    Notes:
        The Desktop and data_dir must already exist. Each activity gets its own
        temporary folder, removed when the activity finishes or fails.

        data_dir is on the NAS, where a file cannot be edited or renamed once it
        has arrived. intermediate.hdf5 and both processed files are therefore
        built in local temporary folders and copied once each to data_dir under
        their final names (sensors_utility.copy_to_nas). The transformation
        step reads the local copy of intermediate.hdf5 when this run built it.
        A failed copy leaves the finished file in
        sensors_utility.COPY_FAILED_DIR. Timing logs go to
        sensors_utility.DEFAULT_TIMING_LOG_DIR, and each finished log is also
        written once beside the recording's files (intermediate_<date>_<time>.log,
        processed_<date>_<time>.log).

    World-video settings match the notebook (digital gain and missing-frame
    filling enabled; calibration corrections and debayering disabled). The
    final transformation retains its world and joint MS processing. Set both
    worker counts to 1 for serial transformation.
    """
    # Default to preserving existing outputs for every stage.
    if(overwrite_existing is None):
        overwrite_existing = {}

    # First, resolve the requested subjects and activities for the entire pipeline.
    selected_subjects_and_activities: dict[int, dict[str, None]] = _get_desired_subjects_and_activities(
        subjects_and_activities_to_process, subjects_and_activities_to_skip
    )

    # Process all stages for one subject before moving on to the next subject.
    subject_ids: list[int] = natsorted(selected_subjects_and_activities.keys())
    subject_iterator: Iterable[int] = (
        tqdm(subject_ids, desc="Processing Subjects", leave=True)
        if verbose else subject_ids
    )

    for subject_id in subject_iterator:
        activities: dict[str, None] = selected_subjects_and_activities[subject_id]
        for activity in tqdm(activities, desc="Processing Activities", leave=False, disable=not verbose):
            with tempfile.TemporaryDirectory(dir=pathlib.Path.home() / "Desktop", prefix="temp_FLIC_processing_") as processing_dir:
                subject_and_activity: dict[int, set[str]] = {subject_id: {activity}}
                label: str = f"FLIC_{subject_id:04d}/{activity}"

                # Let's get the activity folder for the raw directory
                raw_activity_dir: pathlib.Path = pathlib.Path(raw_dir) / f"FLIC_{subject_id}" / activity

                # Let's get the Neon and GKA recording numbers
                gka_recording_numbers: set[str] = {
                    path.name for path in (raw_activity_dir / "GKA").glob("*")
                    if path.name.isdigit() and path.is_dir()
                }
                neon_recording_numbers: set[str] = {
                    path.name for path in (raw_activity_dir / "Neon").glob("*")
                    if path.name.isdigit() and path.is_dir()
                }

                # Assert that we have all valid recording numbers
                assert len(gka_recording_numbers) > 0
                assert len(neon_recording_numbers) > 0
                assert gka_recording_numbers == neon_recording_numbers

                # Check to see if the intermediate hdf5 files have been generated
                data_activity_dir: pathlib.Path = pathlib.Path(data_dir) / label
                intermediate_files_missing: bool = any(
                    not sensors_utility._is_hdf5_complete(data_activity_dir / number / "intermediate.hdf5")
                    for number in gka_recording_numbers
                )

                # Completed intermediates have their staged inputs removed. Recreate
                # missing inputs on an explicit rebuild, respecting each overwrite flag.
                rebuild_intermediate = intermediate_files_missing or overwrite_existing.get("generate_intermediate_hdf5", False)

                if rebuild_intermediate or overwrite_existing.get("populate_FLIC_data", False):
                    if verbose:
                        tqdm.write(f"{label} | Copying raw Neon eye data and videos")

                    try:
                        populate_FLIC_data(
                            raw_dir_path=raw_dir,
                            data_dir_path=processing_dir,
                            subjects_and_activities_to_process=subject_and_activity,
                            overwrite_existing=overwrite_existing.get("populate_FLIC_data", False),
                            verbose=verbose,
                        )
                    except Exception as error:
                        traceback.print_exc()
                        warnings.warn(
                            f"{label} | populate_FLIC_data failed: {error}. Skipping the remaining stages for this activity.",
                            RuntimeWarning,
                            stacklevel=2,
                        )
                        continue
            
                if rebuild_intermediate or overwrite_existing.get("generate_world_videos", False):
                    if verbose:
                        tqdm.write(f"{label} | Generating world videos")

                    try:
                        generate_world_videos(
                            src_dir=raw_dir,
                            dst_dir=processing_dir,
                            subjects_and_activities_to_process=subject_and_activity,
                            overwrite_existing=overwrite_existing.get("generate_world_videos", False),
                            verbose=verbose,
                            apply_digital_gain=True,
                            apply_color_weights=False,
                            debayer_images=False,
                            apply_floor_ceiling=False,
                            apply_fielding_function=False,
                            linearize_camera_responsivity=False,
                            fill_missing_frames=True,
                        )
                    except Exception as error:
                        traceback.print_exc()
                        warnings.warn(
                            f"{label} | generate_world_videos failed: {error}. Skipping the remaining stages for this activity.",
                            RuntimeWarning,
                            stacklevel=2,
                        )
                        continue
            
                if rebuild_intermediate or overwrite_existing.get("generate_egocentric_mapper_results", False):
                    if verbose:
                        tqdm.write(f"{label} | Mapping Neon gaze to world videos")

                    try:
                        generate_egocentric_mapper_results(
                            src_dir=raw_dir,
                            dst_dir=processing_dir,
                            subjects_and_activities_to_process=subject_and_activity,
                            overwrite_existing=overwrite_existing.get("generate_egocentric_mapper_results", False),
                            verbose=verbose,
                        )
                    except Exception as error:
                        traceback.print_exc()
                        warnings.warn(
                            f"{label} | generate_egocentric_mapper_results failed: {error}. Skipping the remaining stages for this activity.",
                            RuntimeWarning,
                            stacklevel=2,
                        )
                        continue
            

                if rebuild_intermediate or overwrite_existing.get("map_gaze_to_world", False):
                    # Map Neon gaze into the world camera from the rig geometry.
                    if verbose:
                        tqdm.write(f"{label} | Mapping gaze by rig geometry")

                    try:
                        map_gaze_to_world(
                            src_dir=raw_dir,
                            dst_dir=processing_dir,
                            subjects_and_activities_to_process=subject_and_activity,
                            overwrite_existing=overwrite_existing.get("map_gaze_to_world", False),
                            verbose=verbose,
                        )
                    except Exception as error:
                        traceback.print_exc()
                        warnings.warn(
                            f"{label} | map_gaze_to_world failed: {error}. Skipping the remaining stages for this activity.",
                            RuntimeWarning,
                            stacklevel=2,
                        )
                        continue

                if rebuild_intermediate or overwrite_existing.get("clean_eye_data", False):
                    # Clean the eye measurements and mapped gaze for each recording.
                    if verbose:
                        tqdm.write(f"{label} | Cleaning eye data")

                    try:
                        clean_eye_data(
                            src_dir=raw_dir,
                            dst_dir=processing_dir,
                            subjects_and_activities_to_process=subject_and_activity,
                            overwrite_existing=overwrite_existing.get("clean_eye_data", False),
                            verbose=verbose,
                            save_comparison_plot=False,
                            gaze_source=gaze_source,
                            censor_binocular_disagreement=censor_binocular_disagreement,
                        )
                    except Exception as error:
                        traceback.print_exc()
                        warnings.warn(
                            f"{label} | clean_eye_data failed: {error}. Skipping the remaining stages for this activity.",
                            RuntimeWarning,
                            stacklevel=2,
                        )
                        continue

                if rebuild_intermediate:
                    if verbose:
                        tqdm.write(f"{label} | Generating intermediate HDF5")

                    try:
                        generate_intermediate_hdf5(
                            raw_dir=raw_dir,
                            processing_dir=processing_dir,
                            data_dir=data_dir,
                            subjects_and_activities_to_process=subject_and_activity,
                            overwrite_existing=overwrite_existing.get("generate_intermediate_hdf5", False),
                            verbose=verbose,
                        )
                    except Exception as error:
                        traceback.print_exc()
                        warnings.warn(
                            f"{label} | generate_intermediate_hdf5 failed: {error}. Skipping the remaining stages for this activity.",
                            RuntimeWarning,
                            stacklevel=2,
                        )
                        continue

                # Then, run the world transformation pipeline on the world data
                if verbose:
                    tqdm.write(f"{label} | Transforming world and MS data")

                try:
                    run_transformation_pipeline(
                        src_dir=raw_dir,
                        data_dir=data_dir,
                        subjects_and_activities_to_process=subject_and_activity,
                        overwrite_existing=overwrite_existing.get("run_transformation_pipeline", False),
                        verbose=verbose,
                        n_workers=n_workers,
                        demosaic_n_workers=demosaic_n_workers,
                        anti_alias_sigma_deg=anti_alias_sigma_deg,
                        local_intermediate_dir=processing_dir,
                    )
                except Exception as error:
                    traceback.print_exc()
                    warnings.warn(
                        f"{label} | run_transformation_pipeline failed: {error}. Skipping the remaining stages for this activity.",
                        RuntimeWarning,
                        stacklevel=2,
                    )
                    continue

    return


def process_activities(
    activities_and_subjects_to_process: dict[str, set[int] | dict[int, None]] | None=None,
    activities_and_subjects_to_skip: dict[str, set[int]] | None=None,
    overwrite_existing: dict[str, bool] | None=None,
    verbose: bool=True,
    *,
    raw_dir: str="/Volumes/FLIC_raw/NEWscriptedIndoorOutdoorVideos2026/usableSubjects",
    data_dir: str="/Volumes/FLIC_data/lightLogger/scriptedIndoorOutdoor_2026_photophobia",
    n_workers: int=world_util.WORLD_IMPUTATION_WORKERS,
    demosaic_n_workers: int=world_util.WORLD_DEMOSAIC_WORKERS,
    anti_alias_sigma_deg: float=world_util.WORLD_ANTI_ALIAS_SIGMA_DEG,
    gaze_source: Literal["mapper", "rig"]="rig",
    censor_binocular_disagreement: bool=False,
) -> None:
    """Run the notebook's processing stages through world/MS transformation.

    For each selected subject and activity, stage Neon files in a temporary Desktop folder, generate
    world videos, map gaze, clean eye data and write intermediate.hdf5.
    Integrity checks and the later virtual-foveation/SPD stages are excluded.
    A stage failure prints its traceback, warns, and skips the rest of that activity.

    Args:
        activities_and_subjects_to_process: Activity names mapped to subject
            sets or dictionaries keyed by numeric subject ID. Activities run in
            insertion order, as do subject dictionaries. Sets have no guaranteed order.
            None selects all subjects and activities from the spreadsheets.
        activities_and_subjects_to_skip: Activity/subject pairs to exclude.
            Skip pairs take precedence; neither input dictionary is modified.
        overwrite_existing: Per-stage overwrite flags keyed by function name:
            generate_world_videos, generate_egocentric_mapper_results,
            map_gaze_to_world, clean_eye_data, run_transformation_pipeline,
            generate_intermediate_hdf5, and populate_FLIC_data.
            Missing keys and False values preserve existing outputs for that
            stage. None defaults to False for every stage. If an intermediate
            file is missing or incomplete, run all stages through HDF5 generation.
            Generating an intermediate file also runs eye cleaning if needed.
            After cleanup, regenerate the staged inputs before rebuilding.
        verbose: Show subject and activity progress bars, stage messages, and eye-cleaning plots.
        raw_dir: Directory containing the already acquired raw recordings.
        data_dir: FLIC_data experiment root for intermediate.hdf5
            and both processed files, grouped by subject, activity and recording.
        n_workers: Number of workers for world-frame imputation.
        demosaic_n_workers: Number of workers for world-frame demosaicing.
        anti_alias_sigma_deg: Gaussian low-pass (degrees) applied to the camera
            frames before foveation; 0 disables it.
        gaze_source: World-camera gaze that cleaning uses: "rig" (rig geometry,
            map_gaze_to_world; the default) or "mapper" (egocentric mapper).
            Both are kept.
        censor_binocular_disagreement: Remove gaze samples where the two eyes
            disagree (rig mapping flag) before filling; see clean_eye_data.

    Returns:
        None.

    Raises:
        AssertionError: No activities were supplied, a selected
            activity has no recordings for either sensor, or the GKA and Neon
            recording numbers differ.

    Notes:
        The Desktop and data_dir must already exist. Each activity gets its own
        temporary folder, removed when the activity finishes or fails.

        data_dir is on the NAS, where a file cannot be edited or renamed once it
        has arrived. intermediate.hdf5 and both processed files are therefore
        built in local temporary folders and copied once each to data_dir under
        their final names (sensors_utility.copy_to_nas). The transformation
        step reads the local copy of intermediate.hdf5 when this run built it.
        A failed copy leaves the finished file in
        sensors_utility.COPY_FAILED_DIR. Timing logs go to
        sensors_utility.DEFAULT_TIMING_LOG_DIR, and each finished log is also
        written once beside the recording's files (intermediate_<date>_<time>.log,
        processed_<date>_<time>.log).

    World-video settings match the notebook (digital gain and missing-frame
    filling enabled; calibration corrections and debayering disabled). The
    final transformation retains its world and joint MS processing. Set both
    worker counts to 1 for serial transformation.
    """
    # Default to preserving existing outputs for every stage.
    if(overwrite_existing is None):
        overwrite_existing = {}

    # First, resolve the requested activities and subjects for the entire pipeline.
    selected_activities_and_subjects: dict[str, dict[int, None]] = _get_desired_activities_and_subjects(
        activities_and_subjects_to_process, activities_and_subjects_to_skip
    )

    # Process all stages for one activity before moving on to the next activity.
    activity_names: list[str] = list(selected_activities_and_subjects.keys())
    activity_iterator: Iterable[str] = (
        tqdm(activity_names, desc="Processing Activities", leave=True)
        if verbose else activity_names
    )

    for activity in activity_iterator:
        subject_ids: dict[int, None] = selected_activities_and_subjects[activity]
        for subject_id in tqdm(subject_ids, desc="Processing Subjects", leave=False, disable=not verbose):
            with tempfile.TemporaryDirectory(dir=pathlib.Path.home() / "Desktop", prefix="temp_FLIC_processing_") as processing_dir:
                subject_and_activity: dict[int, set[str]] = {subject_id: {activity}}
                label: str = f"FLIC_{subject_id:04d}/{activity}"

                # Let's get the activity folder for the raw directory
                raw_activity_dir: pathlib.Path = pathlib.Path(raw_dir) / f"FLIC_{subject_id}" / activity

                # Let's get the Neon and GKA recording numbers
                gka_recording_numbers: set[str] = {
                    path.name for path in (raw_activity_dir / "GKA").glob("*")
                    if path.name.isdigit() and path.is_dir()
                }
                neon_recording_numbers: set[str] = {
                    path.name for path in (raw_activity_dir / "Neon").glob("*")
                    if path.name.isdigit() and path.is_dir()
                }

                # Assert that we have all valid recording numbers
                assert len(gka_recording_numbers) > 0
                assert len(neon_recording_numbers) > 0
                assert gka_recording_numbers == neon_recording_numbers

                # Check to see if the intermediate hdf5 files have been generated
                data_activity_dir: pathlib.Path = pathlib.Path(data_dir) / label
                intermediate_files_missing: bool = any(
                    not sensors_utility._is_hdf5_complete(data_activity_dir / number / "intermediate.hdf5")
                    for number in gka_recording_numbers
                )

                # Completed intermediates have their staged inputs removed. Recreate
                # missing inputs on an explicit rebuild, respecting each overwrite flag.
                rebuild_intermediate = intermediate_files_missing or overwrite_existing.get("generate_intermediate_hdf5", False)

                if rebuild_intermediate or overwrite_existing.get("populate_FLIC_data", False):
                    if verbose:
                        tqdm.write(f"{label} | Copying raw Neon eye data and videos")

                    try:
                        populate_FLIC_data(
                            raw_dir_path=raw_dir,
                            data_dir_path=processing_dir,
                            subjects_and_activities_to_process=subject_and_activity,
                            overwrite_existing=overwrite_existing.get("populate_FLIC_data", False),
                            verbose=verbose,
                        )
                    except Exception as error:
                        traceback.print_exc()
                        warnings.warn(
                            f"{label} | populate_FLIC_data failed: {error}. Skipping the remaining stages for this activity.",
                            RuntimeWarning,
                            stacklevel=2,
                        )
                        continue

                if rebuild_intermediate or overwrite_existing.get("generate_world_videos", False):
                    if verbose:
                        tqdm.write(f"{label} | Generating world videos")

                    try:
                        generate_world_videos(
                            src_dir=raw_dir,
                            dst_dir=processing_dir,
                            subjects_and_activities_to_process=subject_and_activity,
                            overwrite_existing=overwrite_existing.get("generate_world_videos", False),
                            verbose=verbose,
                            apply_digital_gain=True,
                            apply_color_weights=False,
                            debayer_images=False,
                            apply_floor_ceiling=False,
                            apply_fielding_function=False,
                            linearize_camera_responsivity=False,
                            fill_missing_frames=True,
                        )
                    except Exception as error:
                        traceback.print_exc()
                        warnings.warn(
                            f"{label} | generate_world_videos failed: {error}. Skipping the remaining stages for this activity.",
                            RuntimeWarning,
                            stacklevel=2,
                        )
                        continue

                if rebuild_intermediate or overwrite_existing.get("generate_egocentric_mapper_results", False):
                    if verbose:
                        tqdm.write(f"{label} | Mapping Neon gaze to world videos")

                    try:
                        generate_egocentric_mapper_results(
                            src_dir=raw_dir,
                            dst_dir=processing_dir,
                            subjects_and_activities_to_process=subject_and_activity,
                            overwrite_existing=overwrite_existing.get("generate_egocentric_mapper_results", False),
                            verbose=verbose,
                        )
                    except Exception as error:
                        traceback.print_exc()
                        warnings.warn(
                            f"{label} | generate_egocentric_mapper_results failed: {error}. Skipping the remaining stages for this activity.",
                            RuntimeWarning,
                            stacklevel=2,
                        )
                        continue


                if rebuild_intermediate or overwrite_existing.get("map_gaze_to_world", False):
                    # Map Neon gaze into the world camera from the rig geometry.
                    if verbose:
                        tqdm.write(f"{label} | Mapping gaze by rig geometry")

                    try:
                        map_gaze_to_world(
                            src_dir=raw_dir,
                            dst_dir=processing_dir,
                            subjects_and_activities_to_process=subject_and_activity,
                            overwrite_existing=overwrite_existing.get("map_gaze_to_world", False),
                            verbose=verbose,
                        )
                    except Exception as error:
                        traceback.print_exc()
                        warnings.warn(
                            f"{label} | map_gaze_to_world failed: {error}. Skipping the remaining stages for this activity.",
                            RuntimeWarning,
                            stacklevel=2,
                        )
                        continue

                if rebuild_intermediate or overwrite_existing.get("clean_eye_data", False):
                    # Clean the eye measurements and mapped gaze for each recording.
                    if verbose:
                        tqdm.write(f"{label} | Cleaning eye data")

                    try:
                        clean_eye_data(
                            src_dir=raw_dir,
                            dst_dir=processing_dir,
                            subjects_and_activities_to_process=subject_and_activity,
                            overwrite_existing=overwrite_existing.get("clean_eye_data", False),
                            verbose=verbose,
                            save_comparison_plot=False,
                            gaze_source=gaze_source,
                            censor_binocular_disagreement=censor_binocular_disagreement,
                        )
                    except Exception as error:
                        traceback.print_exc()
                        warnings.warn(
                            f"{label} | clean_eye_data failed: {error}. Skipping the remaining stages for this activity.",
                            RuntimeWarning,
                            stacklevel=2,
                        )
                        continue

                if rebuild_intermediate:
                    if verbose:
                        tqdm.write(f"{label} | Generating intermediate HDF5")

                    try:
                        generate_intermediate_hdf5(
                            raw_dir=raw_dir,
                            processing_dir=processing_dir,
                            data_dir=data_dir,
                            subjects_and_activities_to_process=subject_and_activity,
                            overwrite_existing=overwrite_existing.get("generate_intermediate_hdf5", False),
                            verbose=verbose,
                        )
                    except Exception as error:
                        traceback.print_exc()
                        warnings.warn(
                            f"{label} | generate_intermediate_hdf5 failed: {error}. Skipping the remaining stages for this activity.",
                            RuntimeWarning,
                            stacklevel=2,
                        )
                        continue

                # Then, run the world transformation pipeline on the world data
                if verbose:
                    tqdm.write(f"{label} | Transforming world and MS data")

                try:
                    run_transformation_pipeline(
                        src_dir=raw_dir,
                        data_dir=data_dir,
                        subjects_and_activities_to_process=subject_and_activity,
                        overwrite_existing=overwrite_existing.get("run_transformation_pipeline", False),
                        verbose=verbose,
                        n_workers=n_workers,
                        demosaic_n_workers=demosaic_n_workers,
                        anti_alias_sigma_deg=anti_alias_sigma_deg,
                        local_intermediate_dir=processing_dir,
                    )
                except Exception as error:
                    traceback.print_exc()
                    warnings.warn(
                        f"{label} | run_transformation_pipeline failed: {error}. Skipping the remaining stages for this activity.",
                        RuntimeWarning,
                        stacklevel=2,
                    )
                    continue

    return


def get_subject_ids(FLIC_subject_dir: str="/Users/zacharykelly/Library/CloudStorage/Dropbox-Aguirre-BrainardLab/Zachary Kelly/FLIC_subject/scriptedIndoorOutdoor_2026_photophobia") -> dict[int, int | None]:
    """Return {numeric subject ID: age in years} for usable experiment subjects.

    Duplicate IDs are allowed when ages agree;
    conflicting known ages raise ValueError. Invalid ages are stored as None;
    a known age takes precedence over None for duplicate IDs. Stop reading each
    dataframe at its first empty subject ID. Unusable subjects are skipped.
    """

    # Check that the top-level directories actually exist
    if(not os.path.exists(FLIC_subject_dir)):
        raise FileNotFoundError(f'FLIC subject dir path: {FLIC_subject_dir} does not exist')

    if(not os.path.isdir(FLIC_subject_dir)):
        raise NotADirectoryError(f"Expected a directory: {FLIC_subject_dir}")

    # Map each numeric subject ID to its age in years.
    subject_ids: dict[int, int | None] = {}


    # First, let's build the dataframe from the 2026 experiment
    # This requires 2 things. It requires the excel excel sheet with the participants 
    # and their age, as well as the session summary (usable or non usable)

    # Let's first load in the subject summary (information about this subject)
    # and select just the columns we want 
    non_test_subject_summary: pd.DataFrame = pd.read_excel(os.path.join(FLIC_subject_dir, "FLIC_SubjectSummary.xlsx"), 
                                                           header=0, usecols=["Subject ID", "Age"])
   
    # Drop missing IDs, clean surrounding whitespace and asterisks, then keep valid IDs.
    non_test_subject_summary = non_test_subject_summary.dropna(subset=["Subject ID"]).copy()
    non_test_subject_summary["Subject ID"] = non_test_subject_summary["Subject ID"].astype(str).str.replace(r"^[\s*]+|[\s*]+$", "", regex=True)
    non_test_subject_summary = non_test_subject_summary[non_test_subject_summary["Subject ID"].str.fullmatch(r"FLIC_\d+")].copy()
   
    # Then, lets load in the sheet with the information about the sessions that each subject did
    non_test_subject_sessions: pd.DataFrame = pd.read_excel(os.path.join(FLIC_subject_dir, "FLIC_Sessions.xlsx"), 
                                                            header=0, usecols=["Subject ID", "Usable"])

    # Drop missing IDs, clean surrounding whitespace and asterisks, then keep valid IDs.
    non_test_subject_sessions = non_test_subject_sessions.dropna(subset=["Subject ID"]).copy()
    non_test_subject_sessions["Subject ID"] = non_test_subject_sessions["Subject ID"].astype(str).str.replace(r"^[\s*]+|[\s*]+$", "", regex=True)
    non_test_subject_sessions = non_test_subject_sessions[non_test_subject_sessions["Subject ID"].str.fullmatch(r"FLIC_\d+")].copy()

    # Next, we need to join these two dataframes on the Subject ID column, then only select the usable ones 
    # We do an inner join because we only want subjects that actually had sessions
    non_test_subjects_joined: pd.DataFrame = pd.merge(non_test_subject_summary, non_test_subject_sessions, on="Subject ID", how="inner") 
    non_test_subjects_joined = non_test_subjects_joined[non_test_subjects_joined["Usable"].str.strip().str.lower() == "yes"]

    relevant_cols_df: pd.DataFrame = non_test_subjects_joined[["Subject ID", "Age", "Usable"]]

    for subject_name, age, usable in relevant_cols_df.itertuples(index=False, name=None):
        # An empty subject ID marks the end of this dataframe.
        if(pd.isna(subject_name) or str(subject_name).strip().lower() in ("", "nan")):
            break

        # Unusable subjects do not stop later subjects from being checked.
        if(str(usable).strip().lower() != "yes"):
            continue

        # Validate the subject ID separately so age errors are not mislabeled.
        try:
            subject_id: int = _extract_num_from_id(str(subject_name).strip().strip("*"))
        except (AssertionError, ValueError) as error:
            warnings.warn(f"Subject ID: {subject_name!r} must match FLIC_<digits>; skipping row. {error}")
            continue

        # Keep the subject even when its age is missing or invalid.
        validated_age: int | None = None
        try:
            # Try to convert the age to a number 
            # if there is a problem with this (e.g. age is not convertible)
            # then just fill in with None
            numeric_age: float = float(age)

            # If there was a convertible age, ensure that is a finite positive int
            if(not math.isfinite(numeric_age) or numeric_age < 0 or not numeric_age.is_integer()):
                raise ValueError("Age must be finite, nonnegative, and a whole number")

            # Finally convert to int
            validated_age = int(numeric_age)
        
        except (TypeError, ValueError, OverflowError) as error:
            warnings.warn(f"Subject: {subject_name!r} has invalid Age: {age!r}; expected a nonnegative whole number of years, using age = None by default. {error}")

        # If we somehow get repeated subject IDs (shouldn't, but just in case)
        # it's fine if the ages agree, but not fine if they do not agree
        if(subject_id in subject_ids and subject_ids[subject_id] != validated_age):
                raise ValueError(
                    f"Age mismatch for FLIC_{subject_id}: "
                    f"previous age {subject_ids[subject_id]}, new age {validated_age}"
                )
        else:
            subject_ids[subject_id] = validated_age

    return subject_ids

def get_activity_names(FLIC_subject_dir: str="/Users/zacharykelly/Library/CloudStorage/Dropbox-Aguirre-BrainardLab/Zachary Kelly/FLIC_subject/scriptedIndoorOutdoor_2026_photophobia",
                       group_by: list[str] | None=["Activity Name"]
                      ) -> set[str] | dict[tuple, str]:
    """Load activity names from the activities Excel spreadsheet.

    Reads ``FLIC_activitiesMigraine_LL.xlsx`` from the current experiment
    directory. Optionally groups activity names by one or more columns in the
    spreadsheet.

    Args:
        FLIC_subject_dir: Path to the directory containing the activities
            Excel file.
        group_by: Column name(s) to group activities by. When set to
            ``["Activity Name"]`` (the default), returns a flat set of
            activity names. Otherwise returns a dict mapping group keys
            to lists of activity names.

    Returns:
        A set of activity name strings when ``group_by`` is
        ``["Activity Name"]``, or a dict mapping group tuples to lists
        of activity name strings otherwise.
    """

    # Check that the top-level directories actually exist
    if(not os.path.exists(FLIC_subject_dir)):
        raise FileNotFoundError(f'FLIC subject dir path: {FLIC_subject_dir} does not exist')

    if(not os.path.isdir(FLIC_subject_dir)):
        raise NotADirectoryError(f"Expected a directory: {FLIC_subject_dir}")
    
    # Use the current activity workbook name exactly.
    # First, let's read the activity definitions for this experiment.
    # The default gives us just the names. Grouping by another column lets us
    # collect activities that share a property, such as an indoor/outdoor flag.
    activities_filepath: str = os.path.join(
        FLIC_subject_dir, "FLIC_Activities.xlsx"
    )
    if(not os.path.isfile(activities_filepath)):
        raise FileNotFoundError(
            f"Activity workbook does not exist or is not a file: "
            f"{activities_filepath}"
        )

    try:
        df: pd.DataFrame = pd.read_excel(activities_filepath, header=0)
    
    except ValueError as error:
        raise ValueError(
            f"Could not read the activity workbook at {activities_filepath}. "
            "Check that Dropbox has downloaded the file locally and that it "
            "contains a valid .xlsx workbook."
        ) from error
    
    
    df.columns = df.columns.astype(str).str.strip()
    if("Activity Name" not in df.columns):
        raise KeyError(
            f"Activity Name column not found in {activities_filepath}. "
            f"Columns: {list(df.columns)}"
        )

    # Convert the Y/N columns to bool
    # The workbook is assumed to have activity names first and Y/N flags
    # afterward. Only an exact 'Y' becomes True in those flag columns.
    for col in df.columns[1:]:
        df[col] = df[col] == 'Y'

    # If we just want to return activity names, no need to do complex operations
    if(tuple(group_by) == ("Activity Name",)):
        return {
            str(activity_name).strip()
            for activity_name in df["Activity Name"].dropna()
        }

    # Group by the desired columns, default is activity name
    # (primary key)
    df = df.groupby(by=group_by[0] if len(group_by) == 1 else group_by)

    groups: dict[tuple, list[str]] = {group: list(members["Activity Name"])
                                      for group, members in df
                                     }

    return groups


def _get_desired_subjects_and_activities(
    subjects_and_activities_to_process: dict[int, set[str] | dict[str, None]] | None,
    subjects_and_activities_to_skip: dict[int, set[str]] | None,
) -> dict[int, dict[str, None]]:
    """Return the requested subject/activity pairs after applying exclusions.

    Args:
        subjects_and_activities_to_process: Numeric subject IDs mapped to sets
            or dictionaries of activity names. None selects every subject from get_subject_ids()
            with every activity from get_activity_names(). An empty dictionary
            raises AssertionError because there is nothing to process.
        subjects_and_activities_to_skip: Numeric subject IDs mapped to sets of
            activity names to exclude. None means no exclusions. Pairs present
            in both dictionaries are skipped without a warning.

    Returns:
        Each requested subject maps to an independent dictionary of activity
        names in input iteration order. Subjects with no activities map to {}.
        Neither input is modified.

    Raises:
        AssertionError: No subjects were supplied or a default collection is empty.
    """

    # When we have no specific set of subjects / activities to process,
    # let's make the dictionary the default (all subjects and all activities)
    if subjects_and_activities_to_process is None:
        subject_ids: set[int] = set(get_subject_ids().keys())
        activity_names: set[str] = get_activity_names()

        assert len(subject_ids) > 0, f"Subject ids len is 0"
        assert len(activity_names) > 0, f"Activity names len is 0"

        subjects_and_activities_to_process = {subject: activity_names for subject in subject_ids}

    # If we did not specify subjects to skip, just set an empty dictionary
    if subjects_and_activities_to_skip is None:
        subjects_and_activities_to_skip = {}

    selected_subjects_and_activities: dict[int, dict[str, None]] = {}
    for subject, requested_activities in subjects_and_activities_to_process.items():
        selected_subjects_and_activities[subject] = {}
        skipped: set[str] = subjects_and_activities_to_skip.get(subject, set())
        for activity in requested_activities:
            if activity not in skipped:
                selected_subjects_and_activities[subject][activity] = None

    assert selected_subjects_and_activities, "No subjects supplied"
    return selected_subjects_and_activities


def _get_desired_activities_and_subjects(
    activities_and_subjects_to_process: dict[str, set[int] | dict[int, None]] | None,
    activities_and_subjects_to_skip: dict[str, set[int]] | None,
) -> dict[str, dict[int, None]]:
    """Return the requested activity/subject pairs after applying exclusions.

    Args:
        activities_and_subjects_to_process: Activity names mapped to sets
            or dictionaries of numeric subject IDs. None selects every activity from get_activity_names()
            with every subject from get_subject_ids(). An empty dictionary
            raises AssertionError because there is nothing to process.
        activities_and_subjects_to_skip: Activity names mapped to sets of
            subject IDs to exclude. None means no exclusions. Pairs present
            in both dictionaries are skipped without a warning.

    Returns:
        Each requested activity maps to an independent dictionary of subject
        IDs in input iteration order. Activities with no subjects map to {}.
        Neither input is modified.

    Raises:
        AssertionError: No activities were supplied or a default collection is empty.
    """

    # When we have no specific set of activities / subjects to process,
    # let's make the dictionary the default (all activities and all subjects)
    if activities_and_subjects_to_process is None:
        subject_ids: set[int] = set(get_subject_ids().keys())
        activity_names: set[str] = get_activity_names()

        assert len(subject_ids) > 0, f"Subject ids len is 0"
        assert len(activity_names) > 0, f"Activity names len is 0"

        activities_and_subjects_to_process = {activity: subject_ids for activity in activity_names}

    # If we did not specify activities to skip, just set an empty dictionary
    if activities_and_subjects_to_skip is None:
        activities_and_subjects_to_skip = {}

    selected_activities_and_subjects: dict[str, dict[int, None]] = {}
    for activity, requested_subjects in activities_and_subjects_to_process.items():
        selected_activities_and_subjects[activity] = {}
        skipped: set[int] = activities_and_subjects_to_skip.get(activity, set())
        for subject in requested_subjects:
            if subject not in skipped:
                selected_activities_and_subjects[activity][subject] = None

    assert selected_activities_and_subjects, "No activities supplied"
    return selected_activities_and_subjects


def get_pupil_cloud_apikey() -> str:
    """Read and return the Pupil Cloud API key from a local text file.

    Returns:
        The API key string with leading and trailing whitespace removed.
    """
    # Keep the credential in its separate local file. The caller passes the
    # returned key to Pupil Cloud; there is no need to print it in the notebook.
    api_key_path: str = os.path.join(light_loger_analysis_dir, "code", "apiTokens", "pupil_cloud.txt")
    with open(api_key_path, "r") as f:
        return f.readline().strip()

def _write_frames_to_dataset(
    video_path: pathlib.Path,
    output: h5py.File,
    dataset_path: str,
    *,
    timestamp_count: int | None = None,
    buffer_size: int = 1000,
) -> None:
    """Inspect an MP4 and stream its RGB frames into a compressed uint8 dataset."""
    frame_count = video_io.inspect_video_frame_count(str(video_path))
    if timestamp_count is not None and frame_count != timestamp_count:
        raise ValueError(f"{video_path} has {frame_count} frames and {timestamp_count} timestamps")
    height, width = video_io.inspect_video_framesize(str(video_path))
    frames = output.create_dataset(
        dataset_path, shape=(frame_count, height, width, 3), dtype=np.uint8,
        chunks=(1, height, width, 3), compression="gzip", compression_opts=1,
    )
    frame_queue = Queue(maxsize=buffer_size)
    stop = Event()
    written = 0
    with ThreadPoolExecutor(max_workers=1) as executor:
        producer = executor.submit(
            video_io.destruct_video, str(video_path), end_frame=frame_count, q=frame_queue, stop_event=stop
        )
        try:
            while (frame := frame_queue.get()) is not None:
                frames[written] = frame
                written += 1
        except BaseException:
            # Free queue space so the decoder can exit after a write failure.
            stop.set()
            while frame_queue.get() is not None:
                pass
            raise
        producer.result()
    if written != len(frames):
        raise RuntimeError(f"Decoded {written} of {len(frames)} expected frames from {video_path}")


def _get_neon_export_dir(export_root: pathlib.Path) -> pathlib.Path:
    """Find the single folder containing the Neon CSV files and scene video."""

    # The export may be nested inside a recording-specific subdirectory.
    neon_dirs: list[pathlib.Path] = [
        path.parent for path in export_root.rglob("world_timestamps.csv") if path.is_file()
    ]
    assert len(neon_dirs) == 1, f"Expected one Neon export in {export_root}, found {neon_dirs}"
    return neon_dirs[0]


def combine_and_align_processed_data(
    raw_dir_path: str="/Volumes/FLIC_raw/NEWscriptedIndoorOutdoorVideos2026/usableSubjects",
    processing_dir_path: str="/Volumes/FLIC_processing/NEWscriptedIndoorOutdoorVideos2026/usableSubjects",
    data_dir_path: str="/Volumes/FLIC_data/lightLogger/scriptedIndoorOutdoor_2026_photophobia",
    overwrite_existing: bool=False,
    subjects_and_activities_to_skip: dict[int, set[str]] | None=None,
    subjects_and_activities_to_process: dict[int, set[str]] | None=None,
    verbose: bool=True,
) -> None:
    """Align the world, MS, and eye timestamps for each selected recording.

    Args:
        raw_dir_path: Root directory for raw recordings.
        processing_dir_path: Root directory for processed recordings.
        data_dir_path: Root directory for the collected FLIC data.
        overwrite_existing: Whether to replace existing combined outputs.
        subjects_and_activities_to_skip: Subject IDs mapped to activities to exclude.
        subjects_and_activities_to_process: Subject IDs mapped to activities to include.
        verbose: Whether to show progress for the selected recordings.

    Returns:
        None. Creates processedFull.hdf5 in the processed GKA recording directory
        and processedLight.hdf5 in the corresponding FLIC data recording directory.

    Notes:
        Both files include the transformed minispectrometer timestamps, data, and metadata,
        the raw, mapped, and cleaned Neon eye tables, and their processing settings.
        The Neon sensors store their aligned timestamps in seconds under metadata/gkaTime.
        Both files include GKA world measurements, metadata, and camera settings,
        with times in seconds at gkaWorld/agcSettings/timestamps. Only the full
        file stores the transformed GKA frame array.
        The full file stores both videos as (frame, height, width, RGB channel)
        at neonWorld/data/frames and neonEye/frames. All camera frame arrays
        are stored exclusively in the full file.
        A recording is skipped when both outputs are marked completed and
        overwrite_existing is False.
    """
    # Get the subjects and activities we want to process
    subjects_and_activities_to_process = _get_desired_subjects_and_activities(
        subjects_and_activities_to_process, subjects_and_activities_to_skip
    )

    # Get the subject paths for the subjects we want to process
    subject_path: str
    subject_paths: list[str] = natsorted([
        subject_path
        for subject_name in os.listdir(raw_dir_path)
        if re.fullmatch(r"FLIC_\d+", subject_name)
        and os.path.isdir(subject_path := os.path.join(raw_dir_path, subject_name))
        and _extract_num_from_id(subject_name) in subjects_and_activities_to_process
    ])

    # Show subject progress when verbose is enabled
    subject_iterator: Iterable[str] = (
        tqdm(subject_paths, desc="Processing Subjects", leave=True) if verbose else subject_paths
    )

    for subject_path in subject_iterator:
        subject_name: str = os.path.basename(subject_path)
        subject_number: int = _extract_num_from_id(subject_name)

        # Get the desired activity paths for this subject
        activity_paths: list[str] = [
            os.path.join(subject_path, activity)
            for activity in natsorted(subjects_and_activities_to_process[subject_number])
            if os.path.isdir(os.path.join(subject_path, activity))
        ]

        # Show activity progress within the current subject
        activities_iterator: Iterable[str] = (
            tqdm(activity_paths, desc="Processing Activities", leave=False) if verbose else activity_paths
        )

        for activity_path in activities_iterator:
            activity_name: str = os.path.basename(activity_path)

            # Get the raw GKA and Neon directories for this activity
            raw_gka_dir: str = os.path.join(activity_path, "GKA")
            raw_neon_dir: str = os.path.join(activity_path, "Neon")

            assert os.path.isdir(raw_gka_dir), f"Expected a directory: {raw_gka_dir}"
            assert os.path.isdir(raw_neon_dir), f"Expected a directory: {raw_neon_dir}"

            # Check that GKA and Neon have the same number of recording subdirectories
            gka_subdirs: list[str] = [
                name for name in os.listdir(raw_gka_dir) if os.path.isdir(os.path.join(raw_gka_dir, name))
            ]
            neon_subdirs: list[str] = [
                name for name in os.listdir(raw_neon_dir) if os.path.isdir(os.path.join(raw_neon_dir, name))
            ]
            assert len(gka_subdirs) == len(neon_subdirs), (
                f"Expected the same number of recording subdirectories in {activity_path}: "
                f"found {len(gka_subdirs)} in GKA and {len(neon_subdirs)} in Neon"
            )

            # Get the numbered GKA recording directories for this activity
            recording_numbers: list[str] = natsorted([name for name in gka_subdirs if name.isdigit()])
            assert recording_numbers, f"No numerical recording directories found in: {raw_gka_dir}"

            # Iterate over each recording in this activity
            for recording_number in recording_numbers:
                # Let's define the paths where we will source and output the data
                raw_recording_path: str = os.path.join(raw_gka_dir, recording_number)
                processed_recording_path: str = os.path.join(
                    processing_dir_path, subject_name, activity_name, "GKA", recording_number
                )
                data_recording_path: str = os.path.join(
                    data_dir_path, f"FLIC_{subject_number:04d}", activity_name, recording_number
                )

                # Let's now create the output filepath from the data recording path and processed 
                # recording paths
                processed_output_filepath: str = os.path.join(processed_recording_path, "processedFull.hdf5")
                data_output_filepath: str = os.path.join(data_recording_path, "processedLight.hdf5")

                for recording_path in (raw_recording_path, processed_recording_path):
                    assert os.path.isdir(recording_path), f"Expected a recording directory: {recording_path}"

                # Skip this recording only if both output files were completed
                if not overwrite_existing and os.path.isfile(processed_output_filepath) and os.path.isfile(data_output_filepath):
                    with h5py.File(processed_output_filepath, "r") as existing_full:
                        full_completed: bool = bool(existing_full.attrs.get("completed", False))

                    with h5py.File(data_output_filepath, "r") as existing_light:
                        light_completed: bool = bool(existing_light.attrs.get("completed", False))

                    if full_completed and light_completed:
                        continue

                # Use the GKA world frames to align the Neon streams
                gka_files: dict[str, str | None] = {"world": raw_recording_path, "ms": None}

                # Get the raw Neon export and the mapper results for this recording
                neon_recording_dir: pathlib.Path = pathlib.Path(raw_neon_dir) / recording_number
                native_dir: pathlib.Path = neon_recording_dir / "native_recording_data"
                native_subdirs: list[pathlib.Path] = [path for path in native_dir.iterdir() if path.is_dir()]
                if len(native_subdirs) != 1:
                    raise ValueError(f"Expected one recording directory in {native_dir}, found {len(native_subdirs)}")
                eye_video_path: pathlib.Path = native_subdirs[0] / "Neon Sensor Module v1 ps1.mp4"
                if not eye_video_path.is_file():
                    raise FileNotFoundError(eye_video_path)

                export_dir: pathlib.Path = _get_neon_export_dir(neon_recording_dir / "timeseries_and_video_export")
                mapper_dir: str = os.path.join(
                    processing_dir_path, subject_name, activity_name, "Neon", recording_number,
                    "egocentric_mapper_results"
                )
                raw_files: tuple[str, ...] = ("3d_eye_states", "gaze", "blinks", "imu", "world_timestamps")
                mapper_files: tuple[str, ...] = (
                    "alternative_camera_timestamps", "alternative_camera_gaze", "cleaned_eye_data"
                )
                mapper_path: pathlib.Path = pathlib.Path(mapper_dir)
                neon_files: dict[str, dict[str, pathlib.Path]] = {
                    "raw": {filename: export_dir / f"{filename}.csv" for filename in raw_files},
                    "egocentric_video_mapper_results": {filename: mapper_path / f"{filename}.csv" for filename in mapper_files},
                }

                # Put all of the timestamps for this recording in GKA seconds
                aligned_timestamps_gka: dict = align_sensors.align_timestamps(gka=gka_files, neon=neon_files)

                # Create the data recording directory if this is the first run for this recording
                os.makedirs(data_recording_path, exist_ok=True)

                # Build both files on the Desktop before copying them to their final paths.
                desktop: pathlib.Path = pathlib.Path.home() / "Desktop"
                desktop.mkdir(exist_ok=True)
                with tempfile.TemporaryDirectory(dir=desktop) as full_temp_dir:
                    with tempfile.TemporaryDirectory(dir=desktop) as light_temp_dir:
                        full_temp_path: str = os.path.join(full_temp_dir, "processedFull.hdf5")
                        light_temp_path: str = os.path.join(light_temp_dir, "processedLight.hdf5")

                        with h5py.File(full_temp_path, "w") as full_output:
                            with h5py.File(light_temp_path, "w") as light_output:
                                full_output.attrs["completed"] = False
                                light_output.attrs["completed"] = False

                                # These hdf5 files should have 4 groups, one for each sensor,
                                #   1. gkaMinispect
                                #   2. gkaWorld
                                #   3. neonEye
                                #   4. neonWorld

                                # Below each group should be further segmentation into
                                #   1. data
                                #   2. metadata
                                # In this lowest level, we will create actual data arrays that store the data

                                # Make a data group for each sensor
                                for output in (full_output, light_output):
                                    for sensor in ("gkaMinispect", "gkaWorld", "neonEye", "neonWorld"):
                                        output.create_group(sensor)


                                # GKA minispectrometer: copy the transformed readings and metadata into both files.
                                transformed_m_path: str = os.path.join(processed_recording_path, "M", "transformed.hdf5")
                                with h5py.File(transformed_m_path, "r") as minispect_transformed:
                                    if "data/spectrum/S" not in minispect_transformed:
                                        raise ValueError(f"Run the transformation stage to update the MS layout in {transformed_m_path}")

                                    for group_name in ("timestamps", "data", "metadata"):
                                        minispect_transformed.copy(group_name, full_output["gkaMinispect"])
                                        minispect_transformed.copy(group_name, light_output["gkaMinispect"])

                                # GKA world camera: copy the measurements, camera settings, and metadata to both files.
                                # Only the full output needs the transformed frame array.
                                transformed_w_path: str = os.path.join(processed_recording_path, "W", "transformed.hdf5")
                                with h5py.File(transformed_w_path, "r") as world_transformed:
                                    if "data/averageFrames" not in world_transformed:
                                        raise ValueError(f"Run the transformation stage to update the world layout in {transformed_w_path}")

                                    world_time_ns: h5py.Dataset = world_transformed["agcSettings/timestamps"]
                                    if world_time_ns.shape != (len(world_transformed["data/frames"]),):
                                        raise ValueError(f"Expected one timestamp per stored world frame in {transformed_w_path}")

                                    # Convert the stored frame timestamps to GKA seconds for both outputs.
                                    world_time_s: np.ndarray = world_time_ns[:] * sensors_utility.WORLD_NANOSECONDS_TO_SECONDS
                                    for output in (full_output, light_output):
                                        world_group: h5py.Group = output["gkaWorld"]
                                        world_group.attrs.update(world_transformed.attrs)

                                        # Start with the top-level entries in W/transformed.hdf5.
                                        for name in world_transformed:
                                            # Copy metadata and any other entries as a whole, including nested datasets.
                                            # Only data and agcSettings need special handling below.
                                            if name not in ("data", "agcSettings"):
                                                world_transformed.copy(name, world_group)
                                                continue

                                            # Recreate this group with its original attributes so we can copy its fields individually.
                                            source_group: h5py.Group = world_transformed[name]
                                            destination_group: h5py.Group = world_group.create_group(name)
                                            destination_group.attrs.update(source_group.attrs)

                                            for field in source_group:
                                                # Skip the frame array in the light file. Per-frame summaries go into both files.
                                                if name == "data" and field == "frames" and output is light_output:
                                                    continue

                                                # Write the converted seconds and carry over the source timestamp attributes.
                                                # Set units last so the label describes the values we just wrote.
                                                if name == "agcSettings" and field == "timestamps":
                                                    timestamps: h5py.Dataset = destination_group.create_dataset(field, data=world_time_s)
                                                    timestamps.attrs.update(world_time_ns.attrs)
                                                    timestamps.attrs["units"] = "seconds"
                                                else:
                                                    # Copy every other field directly, preserving its values, attributes, and storage layout.
                                                    source_group.copy(field, destination_group)

                                # Neon eye: collect the raw and cleaned measurements and the settings used for this recording.

                                # Pair each source CSV with its table name under neonEye/data.
                                eye_tables: tuple[tuple[str, pathlib.Path], ...] = (
                                    ("raw/3dEyeStates", export_dir / "3d_eye_states.csv"),
                                    ("raw/gaze", export_dir / "gaze.csv"),
                                    ("raw/blinks", export_dir / "blinks.csv"),
                                    ("raw/imu", export_dir / "imu.csv"),
                                    ("mapper/alternativeCameraTimestamps", mapper_path / "alternative_camera_timestamps.csv"),
                                    ("mapper/alternativeCameraGaze", mapper_path / "alternative_camera_gaze.csv"),
                                    ("cleaned", mapper_path / "cleaned_eye_data.csv"),
                                )

                                # Ensure the paths exist
                                for _, csv_path in eye_tables:
                                    assert csv_path.is_file(), f"Expected a Neon eye CSV at {csv_path}"

                                # Read each CSV into a DataFrame and save one table with the same rows and columns.
                                eye_group: h5py.Group = full_output["neonEye"]
                                for table_name, csv_path in eye_tables:
                                    eye_table: pd.DataFrame = pd.read_csv(csv_path)

                                    # Use camelCase field names for the saved table.
                                    eye_table.columns = [sensors_utility.string_to_hdf5_field_name(column) for column in eye_table.columns]
                                    if not eye_table.columns.is_unique:
                                        raise ValueError(f"CSV headers map to duplicate HDF5 fields in {csv_path}")

                                    # Keep the NumPy storage type for each text column in this table.
                                    text_types: dict[str, str] = {}

                                    # Only text columns need encoding. For an all-numeric table like
                                    # cleaned_eye_data.csv, this loop has no columns to process.
                                    for column in eye_table.select_dtypes(include=["object", "string"]):
                                        # Store missing text as an empty string and encode each value as UTF-8.
                                        # For example, the ID "ID-007" becomes the six bytes b"ID-007".
                                        encoded: pd.Series = eye_table[column].fillna("").str.encode("utf-8")

                                        # Give every value in this column enough space for the longest encoded value.
                                        # The inner max returns 0 for no rows. The outer max reserves at least one
                                        # byte, even if the column is empty or every string has length zero.
                                        width: int = max(1, max(encoded.str.len(), default=0))

                                        # Put the encoded values back into the same rows of the DataFrame.
                                        eye_table[column] = encoded

                                        # If the longest ID is six bytes, "S6" tells NumPy to use six bytes per ID.
                                        text_types[column] = f"S{width}"

                                    # Make one record per row with a named field for each CSV column. Only the
                                    # text fields get new types, so an int64 timestamp keeps its precision.
                                    # Leave out the pandas index because it was generated when we read the CSV.
                                    records: np.recarray = eye_table.to_records(index=False, column_dtypes=text_types)

                                    # Write the whole table as one dataset, for example neonEye/data/raw/gaze.
                                    eye_group.create_dataset(f"data/{table_name}", data=records)

                                # Keep an empty array for the raw metadata and save the settings
                                # that produced the mapped gaze and the cleaned eye measurements.
                                eye_group.create_dataset("metadata/raw", data=np.empty(0))
                                for name, filename in (
                                    ("egocentricMapping", "egocentric_mapper_metadata.pkl"),
                                    ("eyeCleaning", "eye_cleaning_metadata.pkl"),
                                ):
                                    with open(os.path.join(mapper_dir, filename), "rb") as metadata_file:
                                        settings: dict = pickle.load(metadata_file)

                                    settings_group: h5py.Group = eye_group.create_group(f"metadata/cleaned/{name}")
                                    sensors_utility._write_hdf5_metadata(settings_group, settings)

                                # Both outputs use the same Neon eye measurements and settings
                                for group_name in ("data", "metadata"):
                                    eye_group.copy(group_name, light_output["neonEye"])

                                # Save the aligned sensor timelines returned by align_timestamps in GKA seconds.
                                raw_neon_times: dict[str, np.ndarray] = aligned_timestamps_gka["neon"]["raw"]
                                mapper_times: dict[str, np.ndarray] = aligned_timestamps_gka["neon"]["egocentric_video_mapper_results"]

                                # Check each saved eye table against its own temporal support.
                                for name in ("3d_eye_states", "gaze", "blinks", "imu"):
                                    if len(raw_neon_times[name]) != len(eye_group[f"data/raw/{sensors_utility.string_to_hdf5_field_name(name)}"]):
                                        raise ValueError(f"Aligned timestamps must match the saved {name} rows in {mapper_dir}")

                                for name in ("alternative_camera_timestamps", "alternative_camera_gaze"):
                                    if len(mapper_times[name]) != len(eye_group[f"data/mapper/{sensors_utility.string_to_hdf5_field_name(name)}"]):
                                        raise ValueError(f"Aligned timestamps must match the saved {name} rows in {mapper_dir}")

                                if len(mapper_times["cleaned_eye_data"]) != len(eye_group["data/cleaned"]):
                                    raise ValueError(f"Aligned timestamps must match the cleaned eye rows in {mapper_dir}")

                                for output in (full_output, light_output):
                                    # Neon eye: save GKA times in seconds for each raw table, including both blink start and end.
                                    eye_times: h5py.Group = output.create_group("neonEye/metadata/gkaTime")
                                    for name in ("3d_eye_states", "gaze", "blinks", "imu"):
                                        eye_times.create_dataset(f"raw/{sensors_utility.string_to_hdf5_field_name(name)}", data=raw_neon_times[name])

                                    # Save the GKA time in seconds for each mapper frame, mapped gaze sample, and cleaned gaze sample.
                                    for name in ("alternative_camera_timestamps", "alternative_camera_gaze"):
                                        eye_times.create_dataset(f"mapper/{sensors_utility.string_to_hdf5_field_name(name)}", data=mapper_times[name])

                                    eye_times.create_dataset("cleaned", data=mapper_times["cleaned_eye_data"])

                                # Neon world camera: find the one MP4 in this recording's raw Neon export.
                                video_paths: list[pathlib.Path] = [
                                    path for path in export_dir.iterdir() if path.is_file() and path.suffix.lower() == ".mp4"
                                ]
                                if len(video_paths) != 1:
                                    raise ValueError(f"Expected one Neon world MP4 in {export_dir}, found {len(video_paths)}")
                                neon_world_video_path: pathlib.Path = video_paths[0]

                                world_times: np.ndarray = raw_neon_times["world_timestamps"]
                                for output in (full_output, light_output):
                                    output.create_dataset("neonWorld/metadata/gkaTime", data=world_times)

                                _write_frames_to_dataset(
                                    neon_world_video_path, full_output, "neonWorld/data/frames", timestamp_count=len(world_times)
                                )
                                _write_frames_to_dataset(eye_video_path, full_output, "neonEye/frames")

                                # Both files are ready now that all sensor groups have been written
                                full_output.attrs["completed"] = True
                                light_output.attrs["completed"] = True

                        shutil.copy2(full_temp_path, processed_output_filepath)
                        shutil.copy2(light_temp_path, data_output_filepath)


            



def align_recording_sensors(
    raw_dir_path: str="/Volumes/FLIC_raw/NEWscriptedIndoorOutdoorVideos2026/usableSubjects",
    processing_dir_path: str="/Volumes/FLIC_processing/NEWscriptedIndoorOutdoorVideos2026/usableSubjects",
    data_dir_path: str="/Volumes/FLIC_data/lightLogger/scriptedIndoorOutdoor_2026_photophobia",
    overwrite_existing: bool=False,
    subjects_and_activities_to_skip: dict[int, set[str]] | None=None,
    subjects_and_activities_to_process: dict[int, set[str]] | None=None,
    verbose: bool=True,
) -> None:
    """Align timestamps and validate the IMU and world videos for each selected recording.

    Args:
        raw_dir_path: Root directory containing the numbered GKA recordings.
        processing_dir_path: Root directory for W.avi and the egocentric mapper results.
        data_dir_path: Reserved for future output. No files are written.
        overwrite_existing: Reserved for the alignment step.
        subjects_and_activities_to_skip: Subject IDs and activities to exclude.
        subjects_and_activities_to_process: Subject IDs and activities to include.
        verbose: Show subject, activity and video decoding progress.

    Returns:
        None. Only the initial clock conversion and input validation run at this stage.
    """
    # Get the subjects and activities we want to process
    subjects_and_activities_to_process = _get_desired_subjects_and_activities(
        subjects_and_activities_to_process, subjects_and_activities_to_skip
    )

    # Get the subject paths for the subjects we want to process
    subject_path: str
    subject_paths: list[str] = natsorted([
        subject_path
        for subject_name in os.listdir(raw_dir_path)
        if re.fullmatch(r"FLIC_\d+", subject_name)
        and os.path.isdir(subject_path := os.path.join(raw_dir_path, subject_name))
        and _extract_num_from_id(subject_name) in subjects_and_activities_to_process
    ])

    # Show subject progress when verbose is enabled
    subject_iterator: Iterable[str] = (
        tqdm(subject_paths, desc="Processing Subjects", leave=True) if verbose else subject_paths
    )

    for subject_path in subject_iterator:
        subject_name: str = os.path.basename(subject_path)
        subject_number: int = _extract_num_from_id(subject_name)

        # Get the desired activity paths for this subject
        activity_paths: list[str] = [
            os.path.join(subject_path, activity)
            for activity in natsorted(subjects_and_activities_to_process[subject_number])
            if os.path.isdir(os.path.join(subject_path, activity))
        ]

        # Show activity progress within the current subject
        activities_iterator: Iterable[str] = (
            tqdm(activity_paths, desc="Processing Activities", leave=False) if verbose else activity_paths
        )

        for activity_path in activities_iterator:
            activity_name: str = os.path.basename(activity_path)

            # Get the numbered recording attempts for this activity.
            gka_dir: str = os.path.join(activity_path, "GKA")
            assert os.path.isdir(gka_dir), f"Expected a directory: {gka_dir}"

            recording_numbers: list[str] = natsorted([
                name for name in os.listdir(gka_dir)
                if name.isdigit() and os.path.isdir(os.path.join(gka_dir, name))
            ])
            assert recording_numbers, f"No numerical recording directories found in: {gka_dir}"

            for recording_number in recording_numbers:
                # Let's first get the paths to all of the required directories.
                raw_recording_dir: pathlib.Path = pathlib.Path(gka_dir) / recording_number
                processed_activity_dir: pathlib.Path = pathlib.Path(processing_dir_path) / subject_name / activity_name
                mapper_dir: pathlib.Path = processed_activity_dir / "Neon" / recording_number / "egocentric_mapper_results"
                neon_export_dir: pathlib.Path = pathlib.Path(activity_path) / "Neon" / recording_number / "timeseries_and_video_export"
                neon_dir: pathlib.Path = _get_neon_export_dir(neon_export_dir)

                # First, let's make sure all of these directories exist.
                for directory in (raw_recording_dir, processed_activity_dir, mapper_dir, neon_dir):
                    assert directory.is_dir(), f"Expected a directory at {directory}"

                # Now, get the paths to the IMU table and both world videos.
                imu_path: pathlib.Path = neon_dir / "imu.csv"
                gka_world_video_path: pathlib.Path = processed_activity_dir / "GKA" / recording_number / "W.avi"
                neon_videos: list[pathlib.Path] = [
                    path for path in neon_dir.iterdir() if path.is_file() and path.suffix.lower() == ".mp4"
                ]
                assert len(neon_videos) == 1, f"Expected one scene video in {neon_dir}, found {neon_videos}"
                neon_world_video_path: pathlib.Path = neon_videos[0]

                # Check all three files before loading the timestamps.
                for file_path in (imu_path, gka_world_video_path, neon_world_video_path):
                    assert file_path.is_file(), f"Expected a file at {file_path}"

                # Give align_timestamps the exact CSV file for each Neon stream.
                neon_raw: dict[str, pathlib.Path] = {
                    "imu": imu_path,
                    "world_timestamps": neon_dir / "world_timestamps.csv",
                    "3d_eye_states": neon_dir / "3d_eye_states.csv",
                    "gaze": neon_dir / "gaze.csv",
                    "blinks": neon_dir / "blinks.csv",
                }
                mapper_files: dict[str, pathlib.Path] = {
                    "alternative_camera_timestamps": mapper_dir / "alternative_camera_timestamps.csv",
                    "alternative_camera_gaze": mapper_dir / "alternative_camera_gaze.csv",
                }

                # First, put the IMU and both cameras on the same time base.
                # W.avi and the GKA timestamps both include missing-frame entries.
                aligned_timestamps: dict = align_sensors.align_timestamps(
                    gka={"world": raw_recording_dir, "ms": raw_recording_dir},
                    neon={"raw": neon_raw, "egocentric_video_mapper_results": mapper_files},
                )

                # Let's now extract the timestamps of all of the sensors
                # we will need to do torsion correction in GKA time
                imu_gka_timestamps: np.ndarray = aligned_timestamps["neon"]["raw"]["imu"]
                neon_world_timestamps: np.ndarray = aligned_timestamps["neon"]["raw"]["world_timestamps"]
                gka_world_timestamps: np.ndarray = aligned_timestamps["gka"]["world"]

                # Next, let's load in the actual IMU table of data
                # and ensure we add the column to support
                # the common time base
                imu_table: pd.DataFrame = pd.read_csv(imu_path)
                imu_table["gkaTime"] = imu_gka_timestamps

                # Pass the video paths and their aligned timestamps together.
                # The alignment routine loads the frames in buffers as needed.
                align_sensors.adjust_alignment_from_roll(
                    imu=imu_table,
                    neon_world_timestamps=neon_world_timestamps,
                    neon_world_frames=neon_world_video_path,
                    gka_world_timestamps=gka_world_timestamps,
                    gka_world_frames=gka_world_video_path,
                    verbose=verbose,
                )


def populate_FLIC_data(raw_dir_path: str,
                       data_dir_path: str="/Volumes/FLIC_data/lightLogger/scriptedIndoorOutdoor_2026_photophobia",
                       subjects_and_activities_to_skip: dict[int, set[str]] | None=None,
                       subjects_and_activities_to_process: dict[int, set[str]] | None=None,
                       overwrite_existing: bool=False,
                       verbose: bool=False,
                       ) -> None:
    """Collect raw eye data and Neon videos for every recording in the selected subjects and activities.

    Args:
        subjects_and_activities_to_process: Subject IDs mapped to activity sets;
            None uses get_subject_ids() and get_activity_names(). Empty raises AssertionError.
        subjects_and_activities_to_skip: Subject/activity pairs to exclude;
            None skips nothing. Overlapping pairs are excluded.
        raw_dir_path: Experiment directory containing raw FLIC subject folders.
        data_dir_path: Destination experiment directory. Files are saved under
            FLIC_<four-digit ID>/<activity>/<recording number>/ in eyeData
            and playableVideos.
        overwrite_existing: Replace existing destination files when True.
        verbose: Show subject/activity progress.

    Returns:
        None.

    Notes:
        Raw and data experiment directories must already exist.
        Subject, activity, recording, eyeData and playableVideos directories
        are created as needed. Raw measurements retain their filenames.
        The two videos are copied as NeonsceneVideo.mp4 and NeoneyeVideo.mp4.
        The Neon info.json from the Pupil Cloud export (the folder holding
        the eye data) is copied to the recording folder as info.json.
        Existing files are skipped individually unless overwrite_existing=True.
    """

    subjects_and_activities_to_process = _get_desired_subjects_and_activities(
        subjects_and_activities_to_process, subjects_and_activities_to_skip
    )
    # Check that the raw and data directories actually exist
    if(not os.path.exists(raw_dir_path)):
        raise FileNotFoundError(f'Raw dir path: {raw_dir_path} does not exist')

    if(not os.path.isdir(raw_dir_path)):
        raise NotADirectoryError(f"Expected a directory: {raw_dir_path}")

    if(not os.path.exists(data_dir_path)):
        raise FileNotFoundError(f'Data dir path: {data_dir_path} does not exist')

    if(not os.path.isdir(data_dir_path)):
        raise NotADirectoryError(f"Expected a directory: {data_dir_path}")


    # Get the subject paths for the subjects we want to process
    subject_paths: list[str] = natsorted([
        subject_path
        for subject_name in os.listdir(raw_dir_path)
        if re.fullmatch(r"FLIC_\d+", subject_name)
        and os.path.isdir(subject_path := os.path.join(raw_dir_path, subject_name))
        and _extract_num_from_id(subject_name) in subjects_and_activities_to_process
    ])
    # Show subject progress when verbose is enabled
    subject_iterator: Iterable[str] = (
        subject_paths if not verbose else
        tqdm(subject_paths, desc="Processing Subjects", leave=True)
    )

    # Iterate over the selected subjects and their desired activities.
    for subject_path in subject_iterator:
        # Use the original folder name to locate raw inputs.
        # Standardize only the destination name (e.g. FLIC_21 -> FLIC_0021).
        subject_id: int = _extract_num_from_id(os.path.basename(subject_path))
        destination_subject_id: str = f"FLIC_{subject_id:04d}"

        # Get the desired activity paths for this subject
        activity_paths: list[str] = [os.path.join(subject_path, activity)
            for activity in natsorted(subjects_and_activities_to_process[subject_id])
            if os.path.isdir(os.path.join(subject_path, activity))]
        # Show activity progress within the current subject
        activities_iterator: Iterable[str] = (
            activity_paths if not verbose else
            tqdm(activity_paths, desc="Processing Activities", leave=False)
        )
        # Iterate over the selected activities
        for activity_path in activities_iterator:
            # Retrieve the activity name from its directory
            activity_name: str = os.path.basename(activity_path)

            # Get every numbered Neon recording directory for this activity.
            neon_dir: str = os.path.join(activity_path, "Neon")
            recording_numbers: list[str] = natsorted([
                filename
                for filename in os.listdir(neon_dir)
                if filename.isdigit()
                and os.path.isdir(os.path.join(neon_dir, filename))
            ])
            
            # Iterate over all recording numbers
            for recording_number in recording_numbers:
                recording_dir: pathlib.Path = pathlib.Path(data_dir_path) / destination_subject_id / activity_name / recording_number

                # Construct the raw export and native recording paths for this recording
                raw_recording: str = os.path.join(
                    neon_dir, recording_number, "timeseries_and_video_export"
                )
                native_recording: str = os.path.join(
                    neon_dir, recording_number, "native_recording_data"
                )

                # Exports can be nested inside a downloaded recording folder.
                # Require one source so duplicate exports cannot overwrite data.
                export_directories: list[str] = [
                    root for root, _, filenames in os.walk(raw_recording)
                    if "3d_eye_states.csv" in filenames
                ]
                if len(export_directories) != 1:
                    raise ValueError(
                        f"Expected exactly one 3d_eye_states.csv beneath {raw_recording}; "
                        f"found {export_directories}"
                    )

                # Collect the original eye measurements for this recording
                eye_data_paths: list[str] = [
                    os.path.join(export_directories[0], filename)
                    for filename in ("3d_eye_states.csv", "gaze.csv", "blinks.csv", "imu.csv", "world_timestamps.csv")
                ]
                
                # Get the Neon world video from the same export as the eye data
                world_video_paths: list[str] = [
                    os.path.join(export_directories[0], filename)
                    for filename in os.listdir(export_directories[0])
                    if filename.lower().endswith(".mp4")
                    and os.path.isfile(os.path.join(export_directories[0], filename))
                ]
                if len(world_video_paths) != 1:
                    raise ValueError(
                        f"Expected exactly one Neon world video in {export_directories[0]}; "
                        f"found {world_video_paths}"
                    )

                # Get the Neon eye video from the native recording
                eye_video_paths: list[str] = [
                    os.path.join(root, "Neon Sensor Module v1 ps1.mp4")
                    for root, _, filenames in os.walk(native_recording)
                    if "Neon Sensor Module v1 ps1.mp4" in filenames
                ]
                if len(eye_video_paths) != 1:
                    raise ValueError(
                        f"Expected exactly one Neon eye video beneath {native_recording}; "
                        f"found {eye_video_paths}"
                    )

                # Get the Neon recording's info.json from the Pupil Cloud
                # export that holds the eye data
                info_json_path: str = os.path.join(export_directories[0], "info.json")
                if not os.path.isfile(info_json_path):
                    raise FileNotFoundError(f"Expected a Neon info.json in {export_directories[0]}")

                # Assert that every eye-data file exists before transferring any
                # files for this recording, including when outputs already exist.
                for eye_data_path in eye_data_paths:
                    assert os.path.isfile(eye_data_path), f"Eye data path: {eye_data_path} does not exist"

                # Create one destination per attempt and fill missing files on
                # repeat calls. Copy metadata along with each file's contents.
                eye_data_dir: str = os.path.join(recording_dir, "eyeData")
                os.makedirs(eye_data_dir, exist_ok=True)
                
                # Copy each file into eyeData, keeping its original filename
                for eye_data_path in eye_data_paths:
                    # Create the destination path where this output will go (eye data dir location with same filename)
                    destination_path: str = os.path.join(eye_data_dir, os.path.basename(eye_data_path))
                    
                    # Preserve existing files unless we have requested an overwrite
                    if os.path.exists(destination_path) and not overwrite_existing:
                        continue

                    # Copy the file
                    shutil.copy2(eye_data_path, destination_path)

                # Copy both Neon videos into playableVideos for this recording
                playable_videos_dir: str = os.path.join(recording_dir, "playableVideos")
                os.makedirs(playable_videos_dir, exist_ok=True)

                for video_path, filename in (
                    (world_video_paths[0], "NeonsceneVideo.mp4"),
                    (eye_video_paths[0], "NeoneyeVideo.mp4"),
                ):
                    destination_path = os.path.join(playable_videos_dir, filename)

                    # Preserve existing files unless we have requested an overwrite
                    if os.path.exists(destination_path) and not overwrite_existing:
                        continue

                    # Copy the file
                    shutil.copy2(video_path, destination_path)

                # Copy the Neon info.json to the recording folder itself
                destination_path = os.path.join(recording_dir, "info.json")
                if not os.path.exists(destination_path) or overwrite_existing:
                    shutil.copy2(info_json_path, destination_path)

    return


def generate_world_videos(src_dir: str="/Volumes/FLIC_raw/NEWscriptedIndoorOutdoorVideos2026/usableSubjects", 
                          dst_dir: str="/Volumes/FLIC_data/lightLogger/scriptedIndoorOutdoor_2026_photophobia",
                          subjects_and_activities_to_skip: dict[int, set[str]] | None=None,
                          subjects_and_activities_to_process: dict[int, set[str]] | None=None,
                          overwrite_existing: bool=False,
                          linearize_camera_responsivity: bool=True, 
                          apply_color_weights: bool=True, 
                          apply_floor_ceiling: bool=True,
                          apply_fielding_function: bool=True, 
                          debayer_images: bool=True, 
                          apply_digital_gain: bool=True, 
                          fill_missing_frames: bool=True, 
                          verbose: bool=False,
                         ) -> None:
    """
    Build playable world-camera videos from raw chunk recordings.
    Iterates over all subjects and activities, then processes every numerical
    recording directory beneath GKA. Each ``GKA/<recording_number>`` chunk
    directory produces a corresponding
    ``<recording_number>/playableVideos/GKAworldVideo.avi`` in ``dst_dir``.

    Inputs:
      src_dir            root directory containing raw FLIC recordings
      dst_dir            destination directory for processed videos
      overwrite_existing regenerate videos even if output exists
      apply_color_weights apply camera color calibration
      debayer_images     perform Bayer demosaicing
      apply_digital_gain apply gain correction
      fill_missing_frames interpolate missing frames
      verbose            print progress information
    """

    subjects_and_activities_to_process = _get_desired_subjects_and_activities(
        subjects_and_activities_to_process, subjects_and_activities_to_skip
    )

    # Check that the top-level directories actually exist
    if(not os.path.exists(src_dir)):
        raise FileNotFoundError(f'Source dir path: {src_dir} does not exist')

    if(not os.path.isdir(src_dir)):
        raise NotADirectoryError(f"Expected a directory: {src_dir}")

    if(not os.path.exists(dst_dir)):
        raise FileNotFoundError(f'Destination dir path: {dst_dir} does not exist')

    if(not os.path.isdir(dst_dir)):
        raise NotADirectoryError(f"Expected a directory: {dst_dir}")

    # First, let's find all of the subjects in this experiment
    # First, let's select the raw recordings we want to convert. We keep the
    # subject, activity, and recording number in the output path so each video
    # can be traced back to the particular chunk directory that produced it.
    # The video utility below does the frame conversion and camera corrections.
    subject_paths: list[str] = natsorted([
        subject_path
        for subject_name in os.listdir(src_dir)
        if re.fullmatch(r"FLIC_\d+", subject_name)
        and os.path.isdir( (subject_path := os.path.join(src_dir, subject_name) ) )
        and _extract_num_from_id(subject_name) in subjects_and_activities_to_process
    ])
    assert len(subject_paths) > 0, f"No subject directories found in: {src_dir}" 

    # Now, let's iterate over all the subject paths
    subject_iterator: Iterable = range(len(subject_paths)) if verbose is False else tqdm(range(len(subject_paths)), desc="Processing Subjects", leave=True)
    for subject_num in subject_iterator:
        # Retrieve the subject path and subject name
        subject_path: str = subject_paths[subject_num]
        subject_id: int = _extract_num_from_id(os.path.basename(subject_path))
        destination_subject_id: str = f"FLIC_{subject_id:04d}"

        # Iterate over the activities for this subject
        activites_paths: list[str] = [os.path.join(subject_path, activity)
            for activity in natsorted(subjects_and_activities_to_process[subject_id])
            if os.path.isdir(os.path.join(subject_path, activity))]
        activities_iterator: Iterable = range(len(activites_paths)) if verbose is False else tqdm(range(len(activites_paths)), desc="Processing Activities", leave=False)
        for activity_num in activities_iterator:
            # Retrieve the activity path and activity name
            activity_path: str = activites_paths[activity_num]
            activity_name: str = os.path.basename(activity_path)

            # GKA now contains one numerical directory per recording attempt.
            # Ignore nonnumeric entries so ancillary files cannot be mistaken
            # for raw chunk directories.
            gka_input_dir: str = os.path.join(activity_path, "GKA")
            assert os.path.isdir(gka_input_dir), f"Problem with: {gka_input_dir}"
            recording_numbers: list[str] = natsorted([
                filename
                for filename in os.listdir(gka_input_dir)
                if filename.isdigit()
                and os.path.isdir(os.path.join(gka_input_dir, filename))
            ])
            assert len(recording_numbers) > 0, (
                f"No numerical recording directories found in: {gka_input_dir}"
            )

            # Generate every numbered recording independently. This preserves
            # the raw attempt number in the processed output hierarchy.
            for recording_number in recording_numbers:
                recording_dir: pathlib.Path = pathlib.Path(dst_dir) / destination_subject_id / activity_name / recording_number

                world_video_in: str = os.path.join(
                    gka_input_dir, recording_number
                )
                assert len(os.listdir(world_video_in)) > 0, (
                    f"World recording directory is empty: {world_video_in}"
                )

                world_video_out_dir: str = os.path.join(recording_dir, "playableVideos")
                world_video_out: str = os.path.join(world_video_out_dir, "GKAworldVideo.avi")

                # Skip or overwrite each attempt separately so one existing
                # video does not prevent other attempts from being generated.
                if(os.path.exists(world_video_out) and overwrite_existing is False):
                    continue

                os.makedirs(world_video_out_dir, exist_ok=True)

                if(verbose is True):
                    print(f"Input: {world_video_in}")
                    print(f"Output: {world_video_out}")

                # Now, pass the conversion choices through to the world-video utility.
                # Keeping them together here makes each camera correction explicit.
                video_io.world_chunks_to_video(
                    world_video_in,
                    world_video_out,
                    apply_color_weights=apply_color_weights,
                    apply_floor_ceiling=apply_floor_ceiling,
                    debayer_images=debayer_images,
                    apply_digital_gain=apply_digital_gain,
                    apply_fielding_function=apply_fielding_function,
                    fill_missing_frames=fill_missing_frames,
                    linearize_camera_responsivity=linearize_camera_responsivity,
                    convert_to_seconds=True,
                    verbose=verbose,
                )
            
    return 


def generate_egocentric_mapper_results(src_dir: str="/Volumes/FLIC_raw/NEWscriptedIndoorOutdoorVideos2026/usableSubjects", 
                                       dst_dir: str="/Volumes/FLIC_data/lightLogger/scriptedIndoorOutdoor_2026_photophobia",
                                       refresh_time_threshold_sec: float=0.5 ,
                                       render_video: bool= False,
                                       render_video_comparison: bool= True,
                                       optic_flow_algorithm: Literal["Lucas-Kanade", "Gunnar Farneback"] = "Lucas-Kanade", 
                                       image_matcher: Literal["Efficient_LOFTR", "LOFTR_indoor"] = "Efficient_LOFTR",
                                       show_video_preview: bool=False, 
                                       overwrite_existing: bool=False,
                                       subjects_and_activities_to_skip: dict[int, set[str]] | None=None,
                                       subjects_and_activities_to_process: dict[int, set[str]] | None=None,
                                       verbose: bool=False,
                                      ) -> None:
    """
    Runs the egocentric video mapper to align Neon gaze data with the world
    camera video. For every numerical ``GKA/<recording_number>`` directory in
    the raw dataset, the matching raw Neon timeseries and processed world video
    are used to produce gaze/fixation mappings beneath
    ``<recording_number>/egocentricMapperOutput`` alongside the mapper metadata
    in the subject's activity directory under ``dst_dir``.

    Inputs:
      src_dir                    raw dataset directory
      dst_dir                    processing output directory
      refresh_time_threshold_sec mapping refresh threshold
      render_video               render mapping visualization
      render_video_comparison    render comparison video
      optic_flow_algorithm       optical flow algorithm
      image_matcher              feature matcher used for alignment
      show_video_preview         show live preview
      overwrite_existing         overwrite existing results
      verbose                    print progress
    """

    # These are the mapper outputs we need to build the intermediate HDF5 file.
    mapper_files: tuple[str, ...] = (
        "alternative_camera_timestamps.csv",
        "alternative_camera_gaze.csv",
        "alternative_camera_fixations.csv",
        "neon_optic_flow.csv",
        "alternative_optic_flow.csv",
        "egocentric_mapper_metadata.pkl",
    )

    subjects_and_activities_to_process = _get_desired_subjects_and_activities(
        subjects_and_activities_to_process, subjects_and_activities_to_skip
    )

    # Check that the top-level directories actually exist
    if(not os.path.exists(src_dir)):
        raise FileNotFoundError(f'Source dir path: {src_dir} does not exist')

    if(not os.path.isdir(src_dir)):
        raise NotADirectoryError(f"Expected a directory: {src_dir}")

    if(not os.path.exists(dst_dir)):
        raise FileNotFoundError(f'Destination dir path: {dst_dir} does not exist')

    if(not os.path.isdir(dst_dir)):
        raise NotADirectoryError(f"Expected a directory: {dst_dir}")
    
    # First, let's find all of the subjects in this experiment
    # Here, we need two inputs for the SAME recording attempt: the raw Neon
    # timeseries and the world video we already generated. We find both before
    # starting the mapper, then move its entire output directory into place.
    # The mapper itself handles the image matching and gaze/fixation mapping.
    subject_paths: list[str] = natsorted([
        subject_path 
        for subject_name in os.listdir(src_dir)
        if re.fullmatch(r"FLIC_\d+", subject_name)
        and os.path.isdir( (subject_path := os.path.join(src_dir, subject_name)) )
        and _extract_num_from_id(subject_name) in subjects_and_activities_to_process
    ])
    assert len(subject_paths) > 0, f"No subject directories found in: {src_dir}" 


    # Now, let's iterate over all the subject paths
    subject_iterator: Iterable = range(len(subject_paths)) if verbose is False else tqdm(range(len(subject_paths)), desc="Processing Subjects", leave=True)
    for subject_num in subject_iterator:
        # Retrieve the subject path and subject name
        subject_path: str = subject_paths[subject_num]
        subject_id: int = _extract_num_from_id(os.path.basename(subject_path))
        destination_subject_id: str = f"FLIC_{subject_id:04d}"

        # Iterate over the activities for this subject
        activites_paths: list[str] = [os.path.join(subject_path, activity)
            for activity in natsorted(subjects_and_activities_to_process[subject_id])
            if os.path.isdir(os.path.join(subject_path, activity))]
        activities_iterator: Iterable = range(len(activites_paths)) if verbose is False else tqdm(range(len(activites_paths)), desc="Processing Activities", leave=False)
        for activity_num in activities_iterator:
            # Retrieve the activity path and activity name
            activity_path: str = activites_paths[activity_num]
            activity_name: str = os.path.basename(activity_path)

            # GKA defines which numbered recording attempts should be mapped.
            gka_raw_dir: str = os.path.join(activity_path, "GKA")
            assert os.path.isdir(gka_raw_dir), f"Problem with: {gka_raw_dir}"
            recording_numbers: list[str] = natsorted([
                filename
                for filename in os.listdir(gka_raw_dir)
                if filename.isdigit()
                and os.path.isdir(os.path.join(gka_raw_dir, filename))
            ])
            assert len(recording_numbers) > 0, (
                f"No numerical recording directories found in: {gka_raw_dir}"
            )

            neon_raw_dir: str = os.path.join(activity_path, "Neon")
            assert os.path.isdir(neon_raw_dir), f"Problem with: {neon_raw_dir}"

            for recording_number in recording_numbers:
                recording_dir: pathlib.Path = pathlib.Path(dst_dir) / destination_subject_id / activity_name / recording_number

                # Search only the timeseries export, preserving any enclosing
                # directory supplied by Cloud. Native data is a separate format.
                neon_recording_dir: str = os.path.join(
                    neon_raw_dir, recording_number, "timeseries_and_video_export"
                )
                assert os.path.isdir(neon_recording_dir), (
                    f"No matching Neon recording directory for GKA recording "
                    f"{recording_number}: {neon_recording_dir}"
                )
                neon_timestamp_paths: list[str] = [
                    os.path.join(root, "world_timestamps.csv")
                    for root, _, filenames in os.walk(neon_recording_dir)
                    if "world_timestamps.csv" in filenames
                ]
                assert len(neon_timestamp_paths) == 1, (
                    f"Expected exactly one world_timestamps.csv beneath "
                    f"{neon_recording_dir}; found {len(neon_timestamp_paths)}: "
                    f"{neon_timestamp_paths}"
                )
                neon_timeseries_dir: str = os.path.dirname(
                    neon_timestamp_paths[0]
                )        

                world_video_path: str = os.path.join(recording_dir, "playableVideos", "GKAworldVideo.avi")
                assert os.path.isfile(world_video_path), (
                    f"Problem with: {world_video_path}"
                )

                neon_output_dir: str = os.path.join(recording_dir, "egocentricMapperOutput")

                # Check to see if we should skip this file unless we want to overwrite it
                if(overwrite_existing is False and all(
                    os.path.isfile(os.path.join(neon_output_dir, filename))
                    for filename in mapper_files
                )):
                    continue

                # Keep the temporary directory on the same drive so we can move it without copying.
                with tempfile.TemporaryDirectory(
                    dir=recording_dir,
                    prefix=(
                        f"egocentric_mapper_{destination_subject_id}_{activity_name}_"
                        f"{recording_number}_"
                    ),
                    ignore_cleanup_errors=True,
                ) as temp_output_dir:
                    if(verbose is True):
                        print("Input:")
                        print(f"\tNeon: {neon_timeseries_dir}")
                        print(f"\tWorld: {world_video_path}")
                        print(f"\tRecording number: {recording_number}")
                        print(f"Temp: {temp_output_dir}")
                        print(f"Output: {neon_output_dir}")

                    align_sensors.run_egocentric_video_mapper(
                        neon_timeseries_dir=neon_timeseries_dir,
                        alternative_vid_path=world_video_path,
                        output_dir=temp_output_dir,
                        mapping_choice="Both",
                        refresh_time_threshold_sec=refresh_time_threshold_sec,
                        render_video=render_video,
                        render_video_comparison=render_video_comparison,
                        optic_flow_algorithm=optic_flow_algorithm,
                        image_matcher=image_matcher,
                        show_video_preview=show_video_preview,
                    )

                    # Make sure the mapper finished before replacing any previous results.
                    for filename in mapper_files:
                        if not os.path.isfile(os.path.join(temp_output_dir, filename)):
                            raise FileNotFoundError(f"Missing mapper output: {filename}")

                    # Move the entire directory, including any videos and logs.
                    if os.path.isdir(neon_output_dir):
                        shutil.rmtree(neon_output_dir)
                    shutil.move(temp_output_dir, neon_output_dir)

    return 


def _update_intermediate_torsion(neon_group: h5py.Group, imu_path: pathlib.Path, cleaning_settings: dict) -> None:
    """Recalculate only the cleaned torsion field once the IMU clock is aligned."""
    # The roll fit is available only after staging the videos. Apply
    # the per-sample change in common time to the original Neon IMU
    # timestamps. Re-evaluating the fit on gaze time would shift the drift.
    imu_group = neon_group["IMU"]
    correction = pd.DataFrame({
        "timestamp [ns]": imu_group["data"]["timestampNs"],
        "correction [s]": imu_group["commonTCorrected"][:] - imu_group["commonTUncorrected"][:],
    })
    cleaned = neon_group["eyeData/cleaned/data"]
    cleaned["torsionDeg"] = cleanEyeTracking._counter_roll_torsion(
        imu_path, cleaned["timestampNs"],
        cleaning_settings["ocr_static_gain"], cleaning_settings["ocr_dynamic_gain"],
        cleaning_settings["ocr_crossover_hz"], cleaning_settings["ocr_rolloff_hz"],
        imu_time_correction=correction,
        max_torsion_deg=cleaning_settings["ocr_max_torsion_deg"],
    )


def generate_intermediate_hdf5(processing_dir: str,
                               raw_dir: str="/Volumes/FLIC_raw/NEWscriptedIndoorOutdoorVideos2026/usableSubjects",
                               data_dir: str="/Volumes/FLIC_data/lightLogger/scriptedIndoorOutdoor_2026_photophobia",
                               subjects_and_activities_to_skip: dict[int, set[str]] | None=None,
                               subjects_and_activities_to_process: dict[int, set[str]] | None=None,
                               overwrite_existing: bool=False,
                               verbose: bool=False,
                               stage_locally: bool=True,
                               timing_log_dir: str | pathlib.Path | None=sensors_utility.DEFAULT_TIMING_LOG_DIR,
                               ) -> None:
    """Write one intermediate HDF5 file per selected recording attempt.

    Read GKA chunks, Neon measurements, mapper timestamps and playable videos.
    Align the sensor clocks in GKA seconds, then use camera and IMU roll to
    estimate the remaining clock offsets and drift relative to the Neon scene
    camera. Video frames are streamed to disk and sampled directly from HDF5
    during roll alignment.

    Args:
        processing_dir: Root containing eyeData/, egocentricMapperOutput/ and
            playableVideos/ under each FLIC_<four-digit ID>/<activity>/<recording_number>/.
        raw_dir: Root containing GKA world-camera and minispectrometer (MS)
            chunks under FLIC_<ID>/<activity>/GKA/<recording_number>/.
            Raw subject IDs are unpadded, e.g. FLIC_20.
        data_dir: Root containing FLIC_<ID>/<activity>/<recording_number>/.
            Subject IDs are padded to four digits, e.g. FLIC_0020.
            Each numbered directory receives its own intermediate.hdf5.
        subjects_and_activities_to_skip: Numeric subject IDs mapped to activity
            names to exclude. Exclusions take precedence. None excludes nothing.
        subjects_and_activities_to_process: Numeric subject IDs mapped to sets
            of activity names. None selects all subjects and activities from
            get_subject_ids() and get_activity_names(). Each selected activity
            includes all numbered recording directories present in processing_dir.
        overwrite_existing: If True, replace existing intermediate.hdf5 files.
            Otherwise skip only files marked completed=True. A rebuild requires
            the three input folders, which process_subjects recreates automatically.
        verbose: Show progress for subjects, activities, MS loading and roll
            alignment.
        stage_locally: Build each file on the local disk, in its recording folder
            under processing_dir, then copy it once to data_dir under its final
            name (sensors_utility.copy_to_nas). The local copy is kept so that
            run_transformation_pipeline can read it (local_intermediate_dir); it
            goes when processing_dir is removed. False writes to data_dir directly.
            Files on the NAS cannot be edited or renamed once they arrive, and
            roll alignment reads most frames back, so staging is the default.
        timing_log_dir: Local folder for a timing log (intermediate_<date>_<time>.log).
            Each recording's part of it is also written, once finished, beside its
            intermediate.hdf5 under the same name. None keeps no file.

    Returns:
        None. Writes the following layout for each recording. Braces list
        sibling entries. A trailing slash denotes a group.

        intermediate.hdf5
        ├── @completed
        ├── GKA/
        │   ├── worldVideo/  {frames, timestampS, commonTUncorrected, commonTCorrected}
        │   └── MS/          {data, commonTUncorrected, commonTCorrected}
        ├── Neon/
        │   ├── sceneVideo/  {frames, timestampNs, commonTUncorrected, commonTCorrected}
        │   ├── eyeVideo/    {frames, commonTUncorrected, commonTCorrected}
        │   ├── IMU/         {data, commonTUncorrected, commonTCorrected}
        │   └── eyeData/
        │       ├── raw/
        │       │   ├── 3dEyeStates/  {data, commonTUncorrected, commonTCorrected}
        │       │   ├── gaze/         {data, commonTUncorrected, commonTCorrected}
        │       │   └── blinks/       {data, commonTUncorrected, commonTCorrected}
        │       └── cleaned/          {data, commonTUncorrected, commonTCorrected}
        ├── egocentricMapper/
        │   ├── alternativeCameraTimestamps
        │   ├── alternativeCameraGaze
        │   ├── alternativeCameraFixations
        │   ├── neonOpticFlow
        │   └── alternativeOpticFlow
        ├── rigGazeMapping/  (when map_gaze_to_world ran)
        │   └── worldGaze    (rows match egocentricMapper/alternativeCameraGaze)
        └── metadata/
            ├── timestampAlignment/
            │   ├── worldTimeS, sceneTimeS, imuTimeS
            │   ├── worldMinusSceneS
            │   ├── offsetWorld/, offsetScene/
            │   ├── rotation/  {world/, scene/}
            │   ├── uncertainty/  (includes quality)
            │   └── info/
            ├── egocentricMapper/
            │   ├── inputs/, settings/
            │   ├── temporalAlignment/, temporalAlignmentEstimates/
            │   ├── schemaVersion, metricDescription
            │   └── startedAtUtc, elapsedSeconds, status
            ├── GKA/
            │   ├── config/
            │   └── worldVideo/  {timestampS, agcSettings/}
            ├── Neon/eyeCleaning/
            └── rigGazeMapping/  (seating offset, vergence bias and weight, geometry version)

    Notes:
        Write intermediate.hdf5 with completed=False. Set the
        root attribute to True only after saving all data and metadata.
        Missing or false completion flags trigger a rebuild on the next run.
        Opening the file for writing replaces any previous contents. Remove
        staged inputs only after the completed file closes successfully.
        Raw inputs are untouched.

        Each egocentricMapper dataset is a compound table with one record per
        CSV row. Column names use camelCase and values retain their original
        units. For example, read the horizontal gaze coordinates in pixels with::

            f["egocentricMapper/alternativeCameraGaze"]["gazeXPx"]

        The mapper metadata is stored only under metadata/egocentricMapper.
        Mapper videos are omitted. Neon/sceneVideo/timestampNs contains the
        original Neon scene timestamps in nanoseconds. The other Neon CSVs
        are stored as tables and the three camera videos as decoded frames.

        GKA/worldVideo/timestampS stores the original GKA timestamps in seconds
        with interpolated timestamps for missing frames within and between chunks.

        World and Eye store the first RGB channel as (N, H, W). Scene stores
        RGB as (N, H, W, 3). All three use uint8 and one frame per chunk.
        MS data has one row per reading and one
        column per channel. Neon data uses compound records with camelCase
        field names and one record per CSV row.

        Both commonT datasets use seconds and follow the stream's row or frame
        order. Their shape is (N,) except for blinks, where (N, 2) stores start
        and end times. commonTUncorrected includes the initial clock mapping
        and the MS calibration offset. commonTCorrected applies the roll fit
        to GKA world, MS and IMU times. Scene video, eye video and raw and
        cleaned eye data retain their initial times on the Neon scene clock.

        Under timestampAlignment, worldTimeS, sceneTimeS and imuTimeS link
        to the corresponding corrected datasets. The root attribute completed
        records a successful write. Check timestampAlignment/uncertainty/quality
        for fit reliability. metadata/egocentricMapper stores the contents of
        egocentric_mapper_metadata.pkl.

    Raises:
        AssertionError: No subjects were supplied or
            a required sensor input fails validation.
        FileNotFoundError: A required directory, CSV, mapper metadata file or video is missing.
        NotADirectoryError: An expected directory is a file.
        ValueError: Timestamps are invalid, sample or frame counts disagree,
            or CSV headers map to duplicate HDF5 fields.
        RuntimeError: A video cannot be opened or decoded as expected.
        OSError: A file cannot be read or written, or a staged
            file or directory cannot be removed.
    """

    subjects_and_activities_to_process = _get_desired_subjects_and_activities(
        subjects_and_activities_to_process, subjects_and_activities_to_skip
    )
    if not os.path.isdir(processing_dir):
        raise NotADirectoryError(f"Expected a processing directory: {processing_dir}")

    # Check that the data directory actually exists
    if(not os.path.exists(data_dir)):
        raise FileNotFoundError(f'Data dir path: {data_dir} does not exist')

    if(not os.path.isdir(data_dir)):
        raise NotADirectoryError(f"Expected a directory: {data_dir}")

    # Time each step, printed when verbose and saved to a local log file.
    log: sensors_utility.TimingLog = sensors_utility.TimingLog(
        None if timing_log_dir is None
        else pathlib.Path(timing_log_dir) / f"intermediate_{datetime.now():%Y%m%d_%H%M%S}.log",
        echo=verbose,
    )
    log(f"generate_intermediate_hdf5 on {sensors_utility.describe_machine()}; "
        f"gzip level {INTERMEDIATE_VIDEO_GZIP_LEVEL}; stage_locally={stage_locally}")
    try:
        _generate_intermediate_hdf5_files(
            processing_dir, raw_dir, data_dir, subjects_and_activities_to_process,
            overwrite_existing, verbose, stage_locally, log,
        )
    finally:
        log.close()


def _generate_intermediate_hdf5_files(
    processing_dir: str,
    raw_dir: str,
    data_dir: str,
    subjects_and_activities_to_process: dict[int, set[str]],
    overwrite_existing: bool,
    verbose: bool,
    stage_locally: bool,
    log: sensors_utility.TimingLog,
) -> None:
    """Loop over the selected recordings for generate_intermediate_hdf5, which documents the arguments."""

    # Get the subject IDs for the subjects we want to process
    subject_ids: list[int] = sorted(subjects_and_activities_to_process)
    # Show subject progress when verbose is enabled
    subject_iterator: Iterable[int] = (
        tqdm(subject_ids, desc="Processing Subjects", leave=True) if verbose else subject_ids
    )

    # Iterate over the selected subjects and their desired activities.
    for subject_id in subject_iterator:
        subject_label: str = f"FLIC_{subject_id:04d}"

        # Get the subject paths for the staged inputs and raw recordings
        # FLIC_data uses FLIC_0020, while the raw drive uses FLIC_20.
        subject_path: str = os.path.join(processing_dir, subject_label)
        raw_subject_dir: pathlib.Path = pathlib.Path(raw_dir) / f"FLIC_{subject_id}"

        # Get the desired activity paths for this subject
        activity_paths: list[str] = [os.path.join(subject_path, activity)
            for activity in natsorted(subjects_and_activities_to_process[subject_id])
            if os.path.isdir(os.path.join(subject_path, activity))]
        # Show activity progress within the current subject
        activities_iterator: Iterable[str] = (
            activity_paths if not verbose else
            tqdm(activity_paths, desc="Processing Activities", leave=False)
        )
        # Iterate over the selected activities
        for activity_path in activities_iterator:
            # Retrieve the activity name from its directory
            activity_name: str = os.path.basename(activity_path)

            # Get every numbered recording directory for this activity.
            recording_numbers: list[str] = natsorted([
                filename
                for filename in os.listdir(activity_path)
                if filename.isdigit()
                and os.path.isdir(os.path.join(activity_path, filename))
            ])

            # Iterate over all recording numbers
            for recording_number in recording_numbers:
                # Get the recording path and the intermediate HDF5 output path
                recording_path: pathlib.Path = pathlib.Path(activity_path) / recording_number
                hdf5_output_path: pathlib.Path = (
                    pathlib.Path(data_dir) / subject_label / activity_name / recording_number / "intermediate.hdf5"
                )

                # Only skip completed recordings when we are not overwriting existing files
                if not overwrite_existing and sensors_utility._is_hdf5_complete(hdf5_output_path):
                    continue

                # Both GKA sensors store timestamps in the same raw recording directory.
                gka_raw_dir: pathlib.Path = raw_subject_dir / activity_name / "GKA" / recording_number

                # Read the staged Neon CSVs, mapper outputs and videos.
                eye_data_data_dir: pathlib.Path = recording_path / "eyeData"
                mapper_data_dir: pathlib.Path = recording_path / "egocentricMapperOutput"

                video_data_dir: pathlib.Path = recording_path / "playableVideos"

                # Read the mapper run that produced the CSVs before replacing an existing file.
                mapper_metadata_path: pathlib.Path = mapper_data_dir / "egocentric_mapper_metadata.pkl"
                with mapper_metadata_path.open("rb") as metadata_file:
                    mapper_metadata: dict = pickle.load(metadata_file)

                # We need to load in the path to the timestamps for the native eye video. For some reason, 
                # these do not exactly align with the 3d eye states. 
                native_dir: pathlib.Path = raw_subject_dir / activity_name / "Neon" / recording_number / "native_recording_data"
                eye_time_paths: list[pathlib.Path] = list(native_dir.rglob("Neon Sensor Module v1 ps1.time"))
                if len(eye_time_paths) != 1:
                    raise ValueError(f"Expected exactly one eye video timestamp file beneath {native_dir}; found {eye_time_paths}")

                # Match the world video, including blank frames with unknown AGC settings.
                world_metadata: pd.DataFrame = world_util.world_metadata_from_chunks(
                    str(gka_raw_dir), fill_missing_frames=True, verbose=verbose
                )
                with (gka_raw_dir / "config.pkl").open("rb") as config_file:
                    gka_config: dict = dill.load(config_file)

                # Neon stream names match the CSV filenames without the extension.
                timestamp_paths: dict[str, dict] = {
                    "gka": {"world": world_metadata["timestamp"].to_numpy(), "ms": gka_raw_dir},
                    "neon": {
                        "raw": {
                            name: eye_data_data_dir / f"{name}.csv"
                            for name in ("3d_eye_states", "gaze", "blinks", "imu", "world_timestamps")
                        },
                        "egocentric_video_mapper_results": {
                            name: mapper_data_dir / f"{name}.csv"
                            for name in ("alternative_camera_timestamps", "alternative_camera_gaze", "cleaned_eye_data")
                        },
                    },
                }
                timestamp_paths["neon"]["raw"]["eye_video"] = np.fromfile(eye_time_paths[0], dtype=np.int64)

                # This will generate a common time base for all of the sensors before
                # we begin processing them.
                # It is possible that after this there still remains some offset between
                # the sensors. We will try to correct this once we have the videos
                # by comparing the roll measured in each video and the IMU.
                aligned_timestamps: dict = align_sensors.align_timestamps(**timestamp_paths)

                # Build the file on the local disk beside the staged inputs, then send it
                # to FLIC_data in one copy once it is complete (see stage_locally).
                build_path: pathlib.Path = (
                    recording_path / "intermediate.hdf5" if stage_locally else hdf5_output_path
                )
                if stage_locally:
                    # Uncompressed video bytes from the frame counts (one timestamp per
                    # frame) and frame sizes; gzip is expected to store about half.
                    video_bytes: int = 0
                    for filename, n_frames, channels in (
                        ("GKAworldVideo.avi", len(aligned_timestamps["gka"]["world"]), 1),
                        ("NeonsceneVideo.mp4", len(aligned_timestamps["neon"]["raw"]["world_timestamps"]), 3),
                        ("NeoneyeVideo.mp4", len(aligned_timestamps["neon"]["raw"]["eye_video"]), 1),
                    ):
                        height, width = video_io.inspect_video_framesize(str(video_data_dir / filename))
                        video_bytes += n_frames * height * width * channels
                    sensors_utility.check_free_space(
                        recording_path, video_bytes // 2 + 10 * 10**9, "Building intermediate.hdf5",
                    )
                recording_log_start: int = log.mark()
                log(f"{subject_label}/{activity_name}/{recording_number}: building {build_path}")
                build_start: float = time.perf_counter()

                # Create the intermediate HDF5 file and mark it as incomplete
                build_path.parent.mkdir(parents=True, exist_ok=True)
                with h5py.File(build_path, "w") as intermediate_output:
                    intermediate_output.attrs["completed"] = False

                    # First, let's create the overarching metadata group
                    metadata_group: h5py.Group = intermediate_output.create_group("metadata", track_order=True)
                    
                    # Then, below that, another group for timestampAlignment
                    metadata_alignment_group: h5py.Group = metadata_group.create_group("timestampAlignment", track_order=True)

                    # Write the mapper metadata from egocentric_mapper_metadata.pkl.
                    # Nested keys become HDF5 paths, e.g. egocentricMapper/settings/imageMatcher.
                    metadata_egocentric_mapper_group: h5py.Group = metadata_group.create_group("egocentricMapper")
                    sensors_utility._write_hdf5_metadata(metadata_egocentric_mapper_group, mapper_metadata)

                    # Save the recording configuration and the settings for each world frame.
                    metadata_gka_group: h5py.Group = metadata_group.create_group("GKA")
                    sensors_utility._write_hdf5_metadata(metadata_gka_group.create_group("config"), gka_config)
                    
                    metadata_world_group: h5py.Group = metadata_gka_group.create_group("worldVideo")
                    agc_group: h5py.Group = metadata_world_group.create_group("agcSettings")
                    for column in world_metadata.columns:
                        if column != "timestamp":
                            agc_group.create_dataset(column, data=world_metadata[column].to_numpy())

                    # Save the cleaning settings before removing the staged files.
                    metadata_cleaning_group: h5py.Group = metadata_group.create_group("Neon/eyeCleaning")
                    with (mapper_data_dir / "eye_cleaning_metadata.pkl").open("rb") as metadata_file:
                        cleaning_settings = pickle.load(metadata_file)
                    sensors_utility._write_hdf5_metadata(metadata_cleaning_group, cleaning_settings)

                    # Save the rig gaze mapping's per-recording calibration, when it ran.
                    rig_metadata_path: pathlib.Path = mapper_data_dir / "rig_gaze_mapping_metadata.pkl"
                    rig_gaze_path: pathlib.Path = mapper_data_dir / "rig_camera_gaze.csv"
                    if rig_gaze_path.is_file():
                        with rig_metadata_path.open("rb") as metadata_file:
                            rig_settings: dict = pickle.load(metadata_file)
                        sensors_utility._write_hdf5_metadata(metadata_group.create_group("rigGazeMapping"), rig_settings)

                    # Then, let's make the data groups, such as GKA and Neon
                    # Create groups and arrays for GKA data first
                    gka_group: h5py.Group = intermediate_output.create_group("GKA")
                    gka_world_video_group: h5py.Group = gka_group.create_group("worldVideo")
                    gka_ms_group: h5py.Group = gka_group.create_group("MS")

                    # Create the Neon video groups
                    neon_group: h5py.Group = intermediate_output.create_group("Neon")
                    neon_scene_video_group: h5py.Group = neon_group.create_group("sceneVideo")
                    neon_eye_video_group: h5py.Group = neon_group.create_group("eyeVideo")

                    # Create the group for the egocentric mapper outputs
                    egocentric_mapper_group: h5py.Group = intermediate_output.create_group("egocentricMapper")

                    # Gaze mapped by the rig geometry has the same rows as alternativeCameraGaze.
                    rig_gaze_group: h5py.Group | None = (
                        intermediate_output.create_group("rigGazeMapping") if rig_gaze_path.is_file() else None
                    )

                    # Load the MS channel readings in the same chunk order as the aligned timestamps.
                    ms_data, _ = ms_util.ms_data_from_chunks(str(timestamp_paths["gka"]["ms"]), verbose=verbose)
                    ms_times: np.ndarray = aligned_timestamps["gka"]["ms"]
                    if len(ms_data) != len(ms_times):
                        raise ValueError(f"{gka_raw_dir} has {len(ms_data)} MS readings but {len(ms_times)} timestamps")
                    gka_ms_group.create_dataset("data", data=ms_data)
                    gka_ms_group.create_dataset("commonTUncorrected", data=ms_times)
                    gka_ms_group.create_dataset("commonTCorrected", shape=ms_times.shape, dtype=np.float64, fillvalue=np.nan)
                    del ms_data

                    # Pair each mapper CSV with its dataset under egocentricMapper.
                    tables: list[tuple[pathlib.Path, h5py.Group, str]] = []
                    for name in (
                        "alternative_camera_timestamps",
                        "alternative_camera_gaze",
                        "alternative_camera_fixations",
                        "neon_optic_flow",
                        "alternative_optic_flow",
                    ):
                        csv_path: pathlib.Path = mapper_data_dir / f"{name}.csv"
                        tables.append((csv_path, egocentric_mapper_group, sensors_utility.string_to_hdf5_field_name(name)))
                    if rig_gaze_group is not None:
                        tables.append((rig_gaze_path, rig_gaze_group, "worldGaze"))

                    # Create the IMU and eye data groups relative to /Neon.
                    for source, name, group_path in (
                        ("raw", "imu", "IMU"),
                        ("raw", "3d_eye_states", "eyeData/raw/3dEyeStates"),
                        ("raw", "gaze", "eyeData/raw/gaze"),
                        ("raw", "blinks", "eyeData/raw/blinks"),
                        ("egocentric_video_mapper_results", "cleaned_eye_data", "eyeData/cleaned"),
                    ):
                        # Create the group under Neon
                        neon_stream_group: h5py.Group = neon_group.create_group(group_path)
                        tables.append((timestamp_paths["neon"][source][name], neon_stream_group, "data"))

                        # Create the timestamp datasets for this table
                        neon_stream_group.create_dataset("commonTUncorrected", data=aligned_timestamps["neon"][source][name])
                        # Only the IMU needs a roll correction relative to the Neon scene clock.
                        if name == "imu":
                            neon_stream_group.create_dataset(
                                "commonTCorrected", shape=aligned_timestamps["neon"][source][name].shape,
                                dtype=np.float64, fillvalue=np.nan,
                            )
                        else:
                            neon_stream_group.create_dataset("commonTCorrected", data=aligned_timestamps["neon"][source][name])

                    # Save the mapper and Neon tables in the same format.
                    for csv_path, group, dataset_name in tables:
                        table: pd.DataFrame = pd.read_csv(csv_path)
                        if group not in (egocentric_mapper_group, rig_gaze_group):
                            if len(table) != len(group["commonTUncorrected"]):
                                raise ValueError(f"Row count in {csv_path} does not match its aligned timestamps")

                        # We rename the columns of the table so it uses camelCase
                        table = table.rename(columns=sensors_utility.string_to_hdf5_field_name)
                        if not table.columns.is_unique:
                            raise ValueError(f"CSV headers map to duplicate HDF5 fields in {csv_path}")

                        # We have to do some ugly formatting about bitwidth and so on just to
                        # store strings
                        text_types: dict[str, str] = {}
                        for column in table.select_dtypes(include=["object", "string"]):
                            encoded: pd.Series = table[column].fillna("").str.encode("utf-8")
                            width: int = max(1, max(encoded.str.len(), default=0))
                            table[column] = encoded
                            text_types[column] = f"S{width}"

                        group.create_dataset(dataset_name, data=table.to_records(index=False, column_dtypes=text_types))

                    # GKA is the reference clock, so alignment leaves its world timestamps unchanged.
                    gka_world_video_group.create_dataset("timestampS", data=aligned_timestamps["gka"]["world"])
                    metadata_world_group["timestampS"] = gka_world_video_group["timestampS"]

                    # Keep the original Neon scene timestamps just as we do for the eye and IMU tables.
                    scene_timestamps: pd.DataFrame = pd.read_csv(
                        timestamp_paths["neon"]["raw"]["world_timestamps"], usecols=["timestamp [ns]"], dtype=np.int64
                    )
                    neon_scene_video_group.create_dataset("timestampNs", data=scene_timestamps["timestamp [ns]"].to_numpy())

                    # All video based datasets should have the same structure, frames,
                    # commonTUncorrected and commonTCorrected.
                    # We will iterate over the videos, load them into the hdf5 file,
                    # and place its uncorrected aligned and corrected aligned timestamps
                    for video_group in (gka_world_video_group, neon_scene_video_group, neon_eye_video_group):
                        # Let's get the path to this video by constructing it
                        # from the sensor name and video type
                        sensor_name: str = os.path.basename(video_group.parent.name)
                        video_type: str = os.path.basename(video_group.name)

                        extension: str = ".avi" if sensor_name == "GKA" else ".mp4"
                        filename: str = f"{sensor_name}{video_type}{extension}"

                        # Videos should be saved like:
                        #   playableVideos/GKAworldVideo.avi
                        #   playableVideos/NeonsceneVideo.mp4
                        #   playableVideos/NeoneyeVideo.mp4
                        video_path: str = os.path.join(recording_path, "playableVideos", filename)
                        if not os.path.isfile(video_path):
                            raise FileNotFoundError(f"Missing playable video: {video_path}")


                        # Then, let's get some information about the video, such as the frame
                        # size and the timestamps for each frame that we have
                        frame_count: int = video_io.inspect_video_frame_count(video_path)
                        frame_height, frame_width = video_io.inspect_video_framesize(video_path)
                        timestamps: np.ndarray | None = None
                        if(sensor_name == "GKA"):
                            timestamps = aligned_timestamps["gka"].get("world")
                        else:
                            if("eye" in video_type):
                                timestamps = aligned_timestamps["neon"]["raw"].get("eye_video")
                            else:
                                timestamps = aligned_timestamps["neon"]["raw"].get("world_timestamps")

                        # Each frame needs exactly one timestamp in the same order as the video.
                        if timestamps is None:
                            raise ValueError(f"Missing aligned timestamps for {video_group.name} in {recording_path}")
                        if timestamps.ndim != 1:
                            raise ValueError(f"Expected 1D timestamps for {video_path}, got shape {timestamps.shape}")

                        if len(timestamps) != frame_count:
                            raise ValueError(
                                f"{video_path} has {frame_count} frames but {len(timestamps)} aligned timestamps "
                                f"for {video_group.name}. Expected one timestamp per frame."
                            )

                        # Create one entry per video frame and its corresponding timestamp.
                        # Frames are stored with lossless gzip compression, one frame per
                        # chunk so that single frames still read quickly. gzip is built into
                        # every HDF5 reader (MATLAB h5read, h5py) and needs no plug-ins. In
                        # FLIC_0020 walkOutdoor this is projected to shrink the scene video
                        # from about 80 GB to 27 GB, the world video from 14.6 to 11.1 GB
                        # and the eye video from 6.8 to 4.2 GB (INTERMEDIATE_VIDEO_GZIP_LEVEL).
                        is_grayscale: bool = video_type in ("worldVideo", "eyeVideo")
                        frames: h5py.Dataset = video_group.create_dataset(
                            "frames", dtype=np.uint8,
                            shape=(frame_count, frame_height, frame_width, 3) if not is_grayscale else (frame_count, frame_height, frame_width),
                            chunks=(1, frame_height, frame_width, 3) if not is_grayscale else (1, frame_height, frame_width),
                            compression="gzip", compression_opts=INTERMEDIATE_VIDEO_GZIP_LEVEL,
                        )
                        video_start: float = time.perf_counter()
                        video_group.create_dataset("commonTUncorrected", data=timestamps, dtype=np.float64)

                        # Keep pending corrections distinct from valid timestamps at zero seconds.
                        video_group.create_dataset("commonTCorrected", shape=(frame_count,), dtype=np.float64, fillvalue=np.nan)

                        # Next, let's load the video into this dataset
                        # The decoder can read ahead while we write to HDF5. Once 1,000 frames
                        # are waiting in the queue, the decoder waits for us to make room.
                        frame_queue: Queue[np.ndarray | None] = Queue(maxsize=1000)
                        stop: Event = Event()
                        written: int = 0

                        # Run destruct_video in one background thread. The calling thread handles
                        # all HDF5 writes so only one thread ever touches the dataset.
                        with ThreadPoolExecutor(max_workers=1) as executor:
                            producer: Future[np.ndarray | None] = executor.submit(
                                video_io.destruct_video, video_path, end_frame=frame_count,
                                is_grayscale=is_grayscale, q=frame_queue, stop_event=stop
                            )

                            # get() waits for the next frame and returns frames in decode order.
                            # destruct_video puts None in the queue when it exits, even on error.
                            try:
                                while (frame := frame_queue.get()) is not None:
                                    frames[written] = frame
                                    written += 1
                            except BaseException:
                                # Ask the decoder to stop. It may already be blocked trying to
                                # put a frame into a full queue, so discard frames until we get
                                # None. Otherwise the executor could wait forever on exit.
                                stop.set()
                                while frame_queue.get() is not None:
                                    pass
                                raise

                            # Re-raise any exception from the decoder in the calling thread.
                            producer.result()

                        # A failed video read can end decoding early without raising an exception.
                        if written != len(frames):
                            raise RuntimeError(f"Decoded {written} of {len(frames)} expected frames from {video_path}")
                        log(f"  {filename}: {written} frames written in {time.perf_counter() - video_start:.0f} s")

                    # Now that we have the videos, let's try to get the corrected timestamps
                    # via torsion correction using the frames and IMU data in the HDF5 file.
                    roll_start: float = time.perf_counter()
                    roll_alignment: dict = align_sensors.adjust_alignment_from_roll(
                        imu=neon_group["IMU"],
                        neon_world_timestamps=aligned_timestamps["neon"]["raw"]["world_timestamps"],
                        neon_world_frames=neon_scene_video_group["frames"],
                        gka_world_timestamps=aligned_timestamps["gka"]["world"],
                        gka_world_frames=gka_world_video_group["frames"],
                        verbose=verbose,
                        reference="scene",
                    )
                    log(f"  roll alignment: {time.perf_counter() - roll_start:.0f} s")

                    # Save the corrected time for our sensors
                    neon_eye_video_group["commonTCorrected"][:] = aligned_timestamps["neon"]["raw"]["eye_video"]
                    gka_world_video_group["commonTCorrected"][:] = roll_alignment["worldTimeS"]
                    neon_scene_video_group["commonTCorrected"][:] = roll_alignment["sceneTimeS"]
                    neon_group["IMU"]["commonTCorrected"][:] = roll_alignment["imuTimeS"]

                    _update_intermediate_torsion(neon_group, timestamp_paths["neon"]["raw"]["imu"], cleaning_settings)

                    # MS shares the GKA clock. Its calibration offset was already applied by
                    # align_timestamps, so only apply the world-to-scene lag at each MS sample.
                    gka_ms_group["commonTCorrected"][:] = (
                        ms_times + roll_alignment["offsetWorld"]["fitFun"](ms_times)
                        - roll_alignment["offsetScene"]["fitFun"](ms_times)
                    )

                    # These HDF5 links expose the same corrected timestamps under timestampAlignment
                    # without storing a second copy of each array.
                    metadata_alignment_group["worldTimeS"] = gka_world_video_group["commonTCorrected"]
                    metadata_alignment_group["sceneTimeS"] = neon_scene_video_group["commonTCorrected"]
                    metadata_alignment_group["imuTimeS"] = neon_group["IMU"]["commonTCorrected"]

                    # Keep the fit coefficients and covariance. HDF5 cannot store the Python
                    # functions that use them to calculate lag and standard error.
                    roll_metadata: dict = {}
                    for camera in ("offsetWorld", "offsetScene"):
                        camera_fit: dict = roll_alignment[camera].copy()
                        camera_fit.pop("fitFun", None)
                        camera_fit.pop("seFun", None)
                        roll_metadata[camera] = camera_fit

                    # Save the measured rotations, direct camera lag and fit diagnostics.
                    roll_metadata["rotation"] = roll_alignment["rotation"]
                    roll_metadata["worldMinusSceneS"] = roll_alignment["worldMinusSceneS"]
                    roll_metadata["uncertainty"] = roll_alignment["uncertainty"]

                    # Store the run date as an ISO 8601 string alongside the alignment settings.
                    alignment_info: dict = roll_alignment["info"].copy()
                    alignment_info["date"] = alignment_info["date"].isoformat()
                    roll_metadata["info"] = alignment_info
                    sensors_utility._write_hdf5_metadata(metadata_alignment_group, roll_metadata)

                    intermediate_output.attrs["completed"] = True
                log(f"  built in {time.perf_counter() - build_start:.0f} s "
                    f"({build_path.stat().st_size / 1e9:.1f} GB)")

                # Send the closed, complete file to FLIC_data in one copy under its final
                # name. Keep the local copy: the transformation step reads it from there.
                if stage_locally:
                    sensors_utility.copy_to_nas(build_path, hdf5_output_path, keep_local=True, log=log)

                # Place this recording's part of the log beside its intermediate file,
                # after the machine description that opens the log.
                if log.path is not None:
                    log.save_copy(
                        hdf5_output_path.parent / f"intermediate_{log.path.stem.removeprefix('intermediate_')}.log",
                        start=recording_log_start, header_lines=1,
                    )

                # Remove staged inputs only after the completed HDF5 file has closed.
                for directory in (eye_data_data_dir, mapper_data_dir, video_data_dir):
                    shutil.rmtree(directory)

    return


def run_transformation_pipeline(src_dir: str="/Volumes/FLIC_raw/NEWscriptedIndoorOutdoorVideos2026/usableSubjects",
                                data_dir: str="/Volumes/FLIC_data/lightLogger/scriptedIndoorOutdoor_2026_photophobia",
                                overwrite_existing: bool=False,
                                subjects_and_activities_to_skip: dict[int, set[str]] | None=None,
                                subjects_and_activities_to_process: dict[int, set[str]] | None=None,
                                verbose: bool=False,
                                n_workers: int=world_util.WORLD_IMPUTATION_WORKERS,
                                demosaic_n_workers: int=world_util.WORLD_DEMOSAIC_WORKERS,
                                anti_alias_sigma_deg: float=world_util.WORLD_ANTI_ALIAS_SIGMA_DEG,
                                local_intermediate_dir: str | None=None,
                                local_staging_dir: str | pathlib.Path | None=sensors_utility.DEFAULT_LOCAL_STAGING_DIR,
                               ) -> None:
    """Run world reconstruction, then joint MS spectra, for each numbered recording.

    Pair the raw GKA chunks in src_dir with the numbered intermediate.hdf5
    under data_dir/FLIC_<four-digit ID>/<activity>/<recording_number>.
    Write processed_foveated.hdf5 and processed_median.hdf5 beside that file,
    in one pass that reconstructs the world frames once and foveates them twice.
    Skip completed files unless overwrite_existing=True.

    local_intermediate_dir: Root with the same FLIC_<four-digit ID>/<activity>/
    <recording_number>/intermediate.hdf5 layout on the local disk, such as the
    processing_dir of generate_intermediate_hdf5. A complete local copy is read
    instead of the one on the NAS. None always reads the NAS copy.
    local_staging_dir: Where the processed files are built before one copy each
    to data_dir; see sensors_utility.process_raw_recording. None builds in place.
    anti_alias_sigma_deg: Gaussian low-pass (degrees) applied to the camera
    frames before foveation; 0 disables it. See world_util.anti_alias_filter.
    """

    subjects_and_activities_to_process = _get_desired_subjects_and_activities(
        subjects_and_activities_to_process, subjects_and_activities_to_skip
    )

    # Check that the top-level directories actually exist
    if(not os.path.exists(src_dir)):
        raise FileNotFoundError(f'Source dir path: {src_dir} does not exist')

    if(not os.path.isdir(src_dir)):
        raise NotADirectoryError(f"Expected a directory: {src_dir}")

    if(not os.path.exists(data_dir)):
        raise FileNotFoundError(f'Destination dir path: {data_dir} does not exist')

    if(not os.path.isdir(data_dir)):
        raise NotADirectoryError(f"Expected a directory: {data_dir}")

    # Retrieve the ages of all subjects. We will need this for the transformation 
    # pipeline 
    subject_ages: dict[int, int] = get_subject_ids()

    # Gather the subject paths for the desired subjects
    subject_paths: list[str] = natsorted([
        subject_path
        for subject_name in os.listdir(src_dir)
        if re.fullmatch(r"FLIC_\d+", subject_name)
        and os.path.isdir( (subject_path := os.path.join(src_dir, subject_name) ) )
        and _extract_num_from_id(subject_name) in subjects_and_activities_to_process
    ])
    assert len(subject_paths) > 0, f"No subject directories found in: {src_dir}"

    # Now, let's iterate over all the subject paths
    subject_iterator: Iterable = range(len(subject_paths)) if verbose is False else tqdm(range(len(subject_paths)), desc="Processing Subjects", leave=True)
    for subject_num in subject_iterator:
        # Retrieve the subject path and subject name
        subject_path: str = subject_paths[subject_num]
        subject_id: str = os.path.basename(subject_path)
        subject_age: int = subject_ages[_extract_num_from_id(subject_id)]
        

        # Iterate over the activities for this subject
        activites_paths: list[str] = [os.path.join(subject_path, activity)
            for activity in natsorted(subjects_and_activities_to_process[_extract_num_from_id(os.path.basename(subject_path))])
            if os.path.isdir(os.path.join(subject_path, activity))]
        activities_iterator: Iterable = range(len(activites_paths)) if verbose is False else tqdm(range(len(activites_paths)), desc="Processing Activities", leave=False)
        for activity_num in activities_iterator:
            # Retrieve the activity path and activity name
            activity_path: str = activites_paths[activity_num]
            activity_name: str = os.path.basename(activity_path)

            # GKA now contains one numerical directory per recording attempt.
            # Ignore nonnumeric entries so ancillary files cannot be mistaken
            # for raw chunk directories.
            gka_input_dir: str = os.path.join(activity_path, "GKA")
            assert os.path.isdir(gka_input_dir), f"Problem with: {gka_input_dir}"
            
            # Get the number of recordings for this activity
            recording_numbers: list[str] = natsorted([
                filename
                for filename in os.listdir(gka_input_dir)
                if filename.isdigit()
                and os.path.isdir(os.path.join(gka_input_dir, filename))
            ])
            assert len(recording_numbers) > 0, (
                f"No numerical recording directories found in: {gka_input_dir}"
            )

            # Transform each recording independently, preserving its recording number.
            for recording_number in recording_numbers:
                world_recording_in: str = os.path.join(
                    gka_input_dir, recording_number
                )
                assert len(os.listdir(world_recording_in)) > 0, (
                    f"World recording directory is empty: {world_recording_in}"
                )

                # FLIC_data uses four-digit subject IDs, e.g. FLIC_0020 for FLIC_20.
                intermediate_filepath: pathlib.Path = (
                    pathlib.Path(data_dir) / f"FLIC_{_extract_num_from_id(subject_id):04d}"
                    / activity_name / recording_number / "intermediate.hdf5"
                )

                # Read the local copy left by generate_intermediate_hdf5 when there is one.
                intermediate_source: pathlib.Path = intermediate_filepath
                if local_intermediate_dir is not None:
                    local_intermediate: pathlib.Path = (
                        pathlib.Path(local_intermediate_dir) / intermediate_filepath.relative_to(data_dir)
                    )
                    if sensors_utility._is_hdf5_complete(local_intermediate):
                        intermediate_source = local_intermediate

                if verbose:
                    print(f"Input: {world_recording_in}")
                    print(f"Intermediate: {intermediate_source}")

                # Process the recording with the measured gaze and with the median gaze
                # in one pass: the raw frames are reconstructed once and foveated twice.
                outputs: tuple[tuple[str, bool], ...] = (
                    ("processed_foveated.hdf5", False), ("processed_median.hdf5", True),
                )
                processed_filepaths: list[pathlib.Path] = [
                    intermediate_filepath.with_name(filename) for filename, _ in outputs
                ]

                if verbose:
                    for processed_filepath in processed_filepaths:
                        print(f"Output: {processed_filepath}")

                sensors_utility.process_raw_recording(
                    path_to_raw=world_recording_in,
                    intermediate_filepath=intermediate_source,
                    processed_filepath=processed_filepaths,
                    median_gaze=[median_gaze for _, median_gaze in outputs],
                    age=subject_age,
                    overwrite_existing=overwrite_existing,
                    verbose=verbose,
                    n_workers=n_workers,
                    demosaic_n_workers=demosaic_n_workers,
                    anti_alias_sigma_deg=anti_alias_sigma_deg,
                    local_staging_dir=local_staging_dir,
                )


def map_gaze_to_world(src_dir: str="/Volumes/FLIC_raw/NEWscriptedIndoorOutdoorVideos2026/usableSubjects",
                      dst_dir: str="/Volumes/FLIC_data/lightLogger/scriptedIndoorOutdoor_2026_photophobia",
                      overwrite_existing: bool=False,
                      subjects_and_activities_to_skip: dict[int, set[str]] | None=None,
                      subjects_and_activities_to_process: dict[int, set[str]] | None=None,
                      verbose: bool=True,
                      geometry_path: str | pathlib.Path=rig_gaze_mapping.GEOMETRY_PATH,
                      vergence_prior_path: str | pathlib.Path=rig_gaze_mapping.VERGENCE_PRIOR_PATH,
                      ) -> None:
    """Map Neon gaze into the world camera from the rig geometry, for each recording.

    Runs after generate_egocentric_mapper_results and before clean_eye_data.
    Uses the Neon export (gaze.csv, 3d_eye_states.csv, the scene video and
    world_timestamps.csv), the mapper's alternative_camera_gaze.csv and
    derived/sceneToWorldCameraGeometry.mat; see rig_gaze_mapping.map_recording
    for the method. Each recording is mapped from its own files and the
    derived files only.

    Args:
        src_dir: Raw experiment directory containing the Neon recordings.
        dst_dir: Directory containing the mapper results (the processing directory).
        overwrite_existing: Remap recordings whose outputs already exist.
        subjects_and_activities_to_skip: Subject IDs mapped to activities to exclude.
        subjects_and_activities_to_process: Subject IDs mapped to activities to map.
            None selects all subjects and activities from the experiment spreadsheets.
        verbose: Show progress.
        geometry_path: Rig constants (derived/sceneToWorldCameraGeometry.mat).
        vergence_prior_path: The population's vergence bias, the fallback
            (derived/vergenceBiasPrior.mat).

    Returns:
        None. Writes under
        dst_dir/FLIC_<four-digit ID>/<activity>/<recording_number>/egocentricMapperOutput/:

            rig_camera_gaze.csv             One row per row of alternative_camera_gaze.csv:
                                            timestamp [ns], gaze x/y [px] (one-based world
                                            pixels), azimuth/elevation [deg], inverse distance
                                            [1/m], fixation id, and the quality flags
                                            binocular disagreement, mapper disagreement and
                                            outside image.
            rig_gaze_mapping_metadata.pkl   Per-recording calibration (seating offset,
                                            vergence bias and weight, ...) and the geometry
                                            version.

    Notes:
        Depth comes from eye vergence. Its bias (the vergence at infinity) is
        calibrated at the recording's opening AprilTag hold, found in the
        scene video (rig_gaze_mapping.detect_tag_frames). If the tag is not
        found or not fixated, the bias is the population's value from
        derived/vergenceBiasPrior.mat, capped so the recording's farthest
        fixations are no farther than infinity (any activity), with a
        warning; the metadata records which (vergence_bias_source, tag_status).
    """
    subjects_and_activities_to_process = _get_desired_subjects_and_activities(
        subjects_and_activities_to_process, subjects_and_activities_to_skip
    )
    for directory in (src_dir, dst_dir):
        if not os.path.exists(directory):
            raise FileNotFoundError(f"Directory does not exist: {directory}")
        if not os.path.isdir(directory):
            raise NotADirectoryError(f"Expected a directory: {directory}")

    geometry: rig_gaze_mapping.RigGeometry = rig_gaze_mapping.load_geometry(geometry_path)
    population_vergence_bias_deg: float = rig_gaze_mapping.load_vergence_bias_prior(vergence_prior_path)
    pixels: rig_gaze_mapping.WorldPixels = rig_gaze_mapping.WorldPixels()

    subject_paths: list[str] = natsorted([
        subject_path
        for subject_name in os.listdir(src_dir)
        if re.fullmatch(r"FLIC_\d+", subject_name)
        and os.path.isdir(subject_path := os.path.join(src_dir, subject_name))
        and _extract_num_from_id(subject_name) in subjects_and_activities_to_process
    ])
    assert len(subject_paths) > 0, f"No subject directories found in: {src_dir}"

    for subject_path in tqdm(subject_paths, desc="Processing Subjects", leave=True, disable=not verbose):
        subject_id: str = os.path.basename(subject_path)
        subject_label: str = f"FLIC_{_extract_num_from_id(subject_id):04d}"
        activities: list[str] = sorted(
            activity for activity in subjects_and_activities_to_process[_extract_num_from_id(subject_id)]
            if os.path.isdir(os.path.join(subject_path, activity))
        )
        for activity_name in tqdm(activities, desc="Processing Activities", leave=False, disable=not verbose):
            neon_dir: str = os.path.join(subject_path, activity_name, "Neon")
            assert os.path.isdir(neon_dir), f"Problem with: {neon_dir}"
            recording_numbers: list[str] = natsorted([
                filename for filename in os.listdir(neon_dir)
                if filename.isdigit() and os.path.isdir(os.path.join(neon_dir, filename))
            ])
            assert len(recording_numbers) > 0, f"No numerical recording directories found in: {neon_dir}"

            for recording_number in recording_numbers:
                mapper_dir: str = os.path.join(dst_dir, subject_label, activity_name,
                                               recording_number, "egocentricMapperOutput")
                output_path: str = os.path.join(mapper_dir, "rig_camera_gaze.csv")
                metadata_path: str = os.path.join(mapper_dir, "rig_gaze_mapping_metadata.pkl")
                if not overwrite_existing and os.path.isfile(output_path) and os.path.isfile(metadata_path):
                    continue

                raw_recording: str = os.path.join(neon_dir, recording_number, "timeseries_and_video_export")
                export_directories: list[str] = [
                    root for root, _, filenames in os.walk(raw_recording)
                    if "3d_eye_states.csv" in filenames
                ]
                assert len(export_directories) == 1, (
                    f"Expected exactly one 3d_eye_states.csv beneath {raw_recording}; "
                    f"found {export_directories}"
                )
                raw_neon_path: pathlib.Path = pathlib.Path(export_directories[0])
                scene_videos: list[pathlib.Path] = [
                    path for path in raw_neon_path.iterdir() if path.is_file() and path.suffix.lower() == ".mp4"
                ]
                assert len(scene_videos) == 1, f"Expected one scene video in {raw_neon_path}, found {scene_videos}"

                if verbose:
                    print(f"Mapping gaze by rig geometry {subject_label}/{activity_name}/{recording_number}: {output_path}")

                # The opening AprilTag hold calibrates this recording's vergence.
                tag_frames: dict = rig_gaze_mapping.detect_tag_frames(
                    rig_gaze_mapping.video_frames(scene_videos[0]),
                    pd.read_csv(raw_neon_path / "world_timestamps.csv")["timestamp [ns]"].to_numpy(np.int64),
                )
                rig_gaze, rig_metadata = rig_gaze_mapping.map_recording(
                    pd.read_csv(raw_neon_path / "gaze.csv"),
                    pd.read_csv(raw_neon_path / "3d_eye_states.csv"),
                    pd.read_csv(os.path.join(mapper_dir, "alternative_camera_gaze.csv")),
                    geometry, pixels=pixels, tag_frames=tag_frames,
                    fallback_vergence_bias_deg=population_vergence_bias_deg,
                )
                if rig_metadata["vergence_bias_source"] != "tag hold":
                    warnings.warn(
                        f"{subject_label}/{activity_name}/{recording_number}: AprilTag hold unusable "
                        f"({rig_metadata['tag_status']}); vergence bias {rig_metadata['vergence_bias_deg']:+.2f} deg "
                        f"from the {rig_metadata['vergence_bias_source']}.",
                        RuntimeWarning, stacklevel=2,
                    )
                if rig_metadata["seating_flag"]:
                    warnings.warn(
                        f"{subject_label}/{activity_name}/{recording_number}: housing seating offset "
                        f"({rig_metadata['seating_offset_az_deg']:+.2f}, {rig_metadata['seating_offset_el_deg']:+.2f}) deg "
                        f"exceeds {geometry.seating_offset_flag_deg} deg.",
                        RuntimeWarning, stacklevel=2,
                    )
                rig_metadata["date_generated"] = datetime.now().isoformat()
                rig_gaze.to_csv(output_path, index=False)
                with open(metadata_path, "wb") as metadata_file:
                    pickle.dump(rig_metadata, metadata_file)
    return


def clean_eye_data(src_dir: str="/Volumes/FLIC_raw/NEWscriptedIndoorOutdoorVideos2026/usableSubjects",
                   dst_dir: str="/Volumes/FLIC_data/lightLogger/scriptedIndoorOutdoor_2026_photophobia",
                   overwrite_existing: bool=False,
                   subjects_and_activities_to_skip: dict[int, set[str]] | None=None,
                   subjects_and_activities_to_process: dict[int, set[str]] | None=None,
                   verbose: bool=True,
                   save_comparison_plot: bool | None=None,
                   gaze_source: Literal["mapper", "rig"]="rig",
                   censor_binocular_disagreement: bool=False,
                   ) -> None:
    """Clean and save eye measurements and mapped gaze for each selected Neon recording.

    Args:
        src_dir: Raw experiment directory containing the Neon recordings.
        dst_dir: FLIC_data experiment directory containing the mapper results.
        overwrite_existing: Reprocess recordings even when all requested outputs exist.
        subjects_and_activities_to_skip: Subject IDs mapped to activities to exclude.
            None skips nothing. Exclusions take precedence over the process selection.
        subjects_and_activities_to_process: Subject IDs mapped to activities to clean.
            None selects all subjects and activities from the experiment spreadsheets.
        verbose: Show subject and activity progress and the raw/cleaned comparison plot.
        save_comparison_plot: Save the comparison as a PDF. None follows verbose.
        gaze_source: World-camera gaze that "gaze x/y [px]" is cleaned from:
            "rig" (rig geometry, rig_camera_gaze.csv from map_gaze_to_world;
            the default) or "mapper" (egocentric mapper,
            alternative_camera_gaze.csv).
        censor_binocular_disagreement: Treat samples flagged in
            rig_camera_gaze.csv as binocular disagreement like gaze outside the
            image (missing, then filled). Needs rig_camera_gaze.csv.

    Returns:
        None. Writes the following files under
        dst_dir/FLIC_<four-digit ID>/<activity>/<recording_number>/egocentricMapperOutput/:

            cleaned_eye_data.csv      Elapsed time [s], original Neon timestamp [ns],
                                      cleaned pupil, eyelid, and mapped gaze measurements.
                                      When rig_camera_gaze.csv exists, also the cleaned
                                      gaze of both sources ("mapper gaze x/y [px]",
                                      "rig gaze x/y [px]") and the rig mapping's quality
                                      flags (binocular disagreement, mapper disagreement,
                                      outside image). Both sources share the mapper's
                                      timestamps, so the timeline does not depend on
                                      gaze_source.
            eye_cleaning_metadata.pkl Settings used to clean this recording.
            eye_cleaned_vs_raw.pdf    Raw and cleaned measurements, when requested.

    Raises:
        FileNotFoundError: An experiment directory or required input file is missing.
        NotADirectoryError: An experiment path points to a file.
        AssertionError: The selection is empty, no matching subject directories exist,
            an activity lacks numbered Neon recordings, or a recording does not have
            exactly one raw export containing 3d_eye_states.csv.

    Notes:
        Elapsed time starts at the first retained gaze sample. The CSV stores its
        Neon timestamps as integer nanoseconds for alignment. With overwrite_existing
        set to False, a recording is skipped when all requested output files exist.
    """

    if save_comparison_plot is None:
        save_comparison_plot = verbose

    subjects_and_activities_to_process = _get_desired_subjects_and_activities(
        subjects_and_activities_to_process, subjects_and_activities_to_skip
    )

    # Check that the top-level directories actually exist
    if(not os.path.exists(src_dir)):
        raise FileNotFoundError(f'Source dir path: {src_dir} does not exist')

    if(not os.path.isdir(src_dir)):
        raise NotADirectoryError(f"Expected a directory: {src_dir}")

    if(not os.path.exists(dst_dir)):
        raise FileNotFoundError(f'Destination dir path: {dst_dir} does not exist')

    if(not os.path.isdir(dst_dir)):
        raise NotADirectoryError(f"Expected a directory: {dst_dir}")
    # Select subjects using the same filters and ordering as the mapper stage.
    subject_paths: list[str] = natsorted([
        subject_path
        for subject_name in os.listdir(src_dir)
        if re.fullmatch(r"FLIC_\d+", subject_name)
        and os.path.isdir(subject_path := os.path.join(src_dir, subject_name))
        and _extract_num_from_id(subject_name) in subjects_and_activities_to_process
    ])
    assert len(subject_paths) > 0, f"No subject directories found in: {src_dir}"

    subject_iterator: Iterable[int] = (
        range(len(subject_paths)) if not verbose else
        tqdm(range(len(subject_paths)), desc="Processing Subjects", leave=True)
    )

    # Iterate over the subjects
    for subject_num in subject_iterator:
        subject_path: str = subject_paths[subject_num]
        subject_id: str = os.path.basename(subject_path)

        # Find the desired activities for each subject 
        activity_paths: list[str] = [os.path.join(subject_path, activity)
            for activity in natsorted(subjects_and_activities_to_process[_extract_num_from_id(os.path.basename(subject_path))])
            if os.path.isdir(os.path.join(subject_path, activity))]
        activities_iterator: Iterable[int] = (
            range(len(activity_paths)) if not verbose else
            tqdm(range(len(activity_paths)), desc="Processing Activities", leave=False)
        )

        # Iterate over the activities
        for activity_num in activities_iterator:
            activity_path: str = activity_paths[activity_num]
            activity_name: str = os.path.basename(activity_path)

            # Clean each numbered Neon attempt using its matching mapper output.
            neon_dir: str = os.path.join(activity_path, "Neon")
            assert os.path.isdir(neon_dir), f"Problem with: {neon_dir}"
            
            # Find the number of recordings for the neon recording
            recording_numbers: list[str] = natsorted([
                filename
                for filename in os.listdir(neon_dir)
                if filename.isdigit()
                and os.path.isdir(os.path.join(neon_dir, filename))
            ])
            assert len(recording_numbers) > 0, (
                f"No numerical recording directories found in: {neon_dir}"
            )

            # Iterate over the number of recordings 
            for recording_number in recording_numbers:
                # Keep cleaned gaze beside this recording's mapper metadata/CSVs.
                mapper_dir: str = os.path.join(
                    dst_dir, f"FLIC_{_extract_num_from_id(subject_id):04d}", activity_name,
                    recording_number, "egocentricMapperOutput"
                )
                output_path: str = os.path.join(mapper_dir, "cleaned_eye_data.csv")
                metadata_path: str = os.path.join(mapper_dir, "eye_cleaning_metadata.pkl")
                plot_path: str = os.path.join(mapper_dir, "eye_cleaned_vs_raw.pdf")

                # Skip only when all requested outputs exist. Older recordings
                # with a CSV but no saved settings need to be cleaned again.
                required_output_paths: list[str] = [output_path, metadata_path]
                if save_comparison_plot:
                    required_output_paths.append(plot_path)

                if not overwrite_existing and all(os.path.isfile(path) for path in required_output_paths):
                    continue

                # Find the path to the raw recording and the single directory underneat it
                raw_recording: str = os.path.join(neon_dir, recording_number, "timeseries_and_video_export")
                export_directories: list[str] = [
                    root
                    for root, _, filenames in os.walk(raw_recording)
                    if "3d_eye_states.csv" in filenames
                ]

                assert len(export_directories) == 1, (
                    f"Expected exactly one 3d_eye_states.csv beneath {raw_recording}; "
                    f"found {export_directories}"
                )

                # Save the raw neon path as well as the path to the egocentric video mapper results
                raw_neon_path: str = export_directories[0]

                if verbose:
                    print(
                        f"Cleaning {subject_id}/{activity_name}/Neon/"
                        f"{recording_number}: {output_path}"
                    )

                # The rig mapping, when present, supplies a second gaze and quality flags.
                rig_path: str = os.path.join(mapper_dir, "rig_camera_gaze.csv")
                has_rig: bool = os.path.isfile(rig_path)
                if (gaze_source == "rig" or censor_binocular_disagreement) and not has_rig:
                    raise FileNotFoundError(f"{rig_path} is needed for gaze_source='rig' or censoring; run map_gaze_to_world")
                rig_gaze: pd.DataFrame | None = (
                    pd.read_csv(rig_path, dtype={"timestamp [ns]": np.int64}, float_precision="round_trip")
                    if has_rig else None
                )
                gaze_censor_ns: np.ndarray | None = None
                if censor_binocular_disagreement:
                    gaze_censor_ns = rig_gaze.loc[rig_gaze["binocular disagreement"] > 0, "timestamp [ns]"].to_numpy()
                gaze_files: dict[str, str] = {"mapper": "alternative_camera_gaze.csv", "rig": "rig_camera_gaze.csv"}

                # Clean the data 
                cleaned_data, cleaning_metadata = cleanEyeTracking.clean_eye_data(
                    raw_neon_path, mapper_dir,
                    verbose=verbose,
                    plot_output_path=plot_path if save_comparison_plot else None,
                    gaze_file=gaze_files[gaze_source],
                    gaze_censor_ns=gaze_censor_ns,
                )
                # Silent batch runs do not retain the in-memory comparison.
                # The browser keeps its own figure alive for interactive use.
                if not verbose:
                    plt.close(plt.gcf())
                cleaning_metadata["gaze_source"] = gaze_source
                cleaning_metadata["censor_binocular_disagreement"] = censor_binocular_disagreement

                if has_rig:
                    # Clean the other gaze the same way and keep both, plus the flags.
                    other_source: str = "rig" if gaze_source == "mapper" else "mapper"
                    other_data, _ = cleanEyeTracking.clean_eye_data(
                        raw_neon_path, mapper_dir, verbose=False, plot_output_path=None,
                        gaze_file=gaze_files[other_source], gaze_censor_ns=gaze_censor_ns,
                    )
                    plt.close(plt.gcf())
                    if not np.array_equal(other_data["timestamp [ns]"].to_numpy(), cleaned_data["timestamp [ns]"].to_numpy()):
                        raise ValueError(f"Mapper and rig gaze give different cleaned timelines in {mapper_dir}")
                    for source, table in ((gaze_source, cleaned_data), (other_source, other_data)):
                        cleaned_data[f"{source} gaze x [px]"] = table["gaze x [px]"].to_numpy()
                        cleaned_data[f"{source} gaze y [px]"] = table["gaze y [px]"].to_numpy()
                    flags: pd.DataFrame = rig_gaze.set_index("timestamp [ns]").loc[
                        cleaned_data["timestamp [ns]"].to_numpy(),
                        ["binocular disagreement", "mapper disagreement", "outside image"],
                    ]
                    for column in flags.columns:
                        cleaned_data[column] = flags[column].to_numpy()

                cleaned_data.to_csv(output_path, index=False)

                # Save the settings returned by this cleaning run beside its data.
                with open(metadata_path, "wb") as metadata_file:
                    pickle.dump(cleaning_metadata, metadata_file)
    return



def generate_virtually_foveated_videos(src_dir: str="/Volumes/FLIC_raw/NEWscriptedIndoorOutdoorVideos2026", 
                                       dst_dir: str="/Volumes/FLIC_processing/NEWscriptedIndoorOutdoorVideos2026",
                                       overwrite_existing: bool=False,
                                       verbose: bool=False,
                                       video_types: Iterable[Literal["tag", "task"]]= ("tag", "task"),
                                       subjects_and_activities_to_skip: dict[int, set[str]] | None=None,
                                       subjects_and_activities_to_process: dict[int, set[str]] | None=None,
                                       projection_types: Iterable[Literal["virtuallyFoveated", "justProjection"]] = set(["virtuallyFoveated", "justProjection"])
                                      ) -> None:
    """
    Generates retinally-centered (virtually foveated) videos using MATLAB
    routines. For each subject/activity, launches MATLAB, runs the virtual
    foveation pipeline, and moves the resulting video into the processing
    directory.

    Inputs:
      src_dir            raw dataset directory
      dst_dir            processed dataset directory
      overwrite_existing regenerate existing outputs
      verbose            print progress
    """

    subjects_and_activities_to_process = _get_desired_subjects_and_activities(
        subjects_and_activities_to_process, subjects_and_activities_to_skip
    )

    # Check that the top-level directories actually exist
    if(not os.path.exists(src_dir)):
        raise FileNotFoundError(f'Source dir path: {src_dir} does not exist')

    if(not os.path.isdir(src_dir)):
        raise NotADirectoryError(f"Expected a directory: {src_dir}")

    if(not os.path.exists(dst_dir)):
        raise FileNotFoundError(f'Destination dir path: {dst_dir} does not exist')

    if(not os.path.isdir(dst_dir)):
        raise NotADirectoryError(f"Expected a directory: {dst_dir}")
    
    # Here, Python selects the subject/activity and the requested video types.
    # MATLAB does the projection and virtual foveation. We start one MATLAB
    # engine for this call and reuse it for all selected activities.
    # The final videos are stored directly under each processed activity.
    import matlab.engine

    # Initialize the MATLAB engine to utilize the MATLAB function we have developed for this purpose
    eng: object = matlab.engine.start_matlab()  
    eng.pyenv('Version', '~/Documents/MATLAB/projects/lightLoggerAnalysis/analysis_env/bin/python', nargout=0)
    eng.tbUseProject('lightLoggerAnalysis', nargout=0)
    

    # First, let's find all of the subjects in this experiment
    subject_paths: list[str] = natsorted([
        os.path.join(src_dir, subject_name)
        for subject_name in os.listdir(src_dir)
        if re.fullmatch(r"FLIC_\d+", subject_name)
        and os.path.isdir(os.path.join(src_dir, subject_name))
        and _extract_num_from_id(subject_name) in subjects_and_activities_to_process
    ])
    assert len(subject_paths) > 0, f"No subject directories found in: {src_dir}" 

    # Now, let's iterate over all the subject paths
    subject_iterator: Iterable = range(len(subject_paths)) if verbose is False else tqdm(range(len(subject_paths)), desc="Processing Subjects", leave=True)
    for subject_num in subject_iterator:
        # Retrieve the subject path and subject name
        subject_path: str = subject_paths[subject_num]
        subject_id: str = os.path.basename(subject_path)
        subject_id_number: int = int(re.search("\d+", subject_id).group())
        
        # Iterate over the activities for this subject
        activites_paths: list[str] = [os.path.join(subject_path, activity)
            for activity in natsorted(subjects_and_activities_to_process[_extract_num_from_id(os.path.basename(subject_path))])
            if os.path.isdir(os.path.join(subject_path, activity))]
        activities_iterator: Iterable = range(len(activites_paths)) if verbose is False else tqdm(range(len(activites_paths)), desc="Processing Activities", leave=False)
        for activity_num in activities_iterator:
            # Retrieve the activity path and activity name
            activity_path: str = activites_paths[activity_num]
            activity_name: str = os.path.basename(activity_path)

            # Define a temporary output location (to guard against permission issues)
            temp_output_dir: str = os.path.join(os.path.expanduser("~/Desktop"), "temp_output_dir_foveation")
            output_dir: str = os.path.join(dst_dir, subject_id, activity_name)
            os.makedirs(output_dir, exist_ok=True) # Okay for this to exist 

            # Generate april tag and task for this subject/video
            for video_type in video_types:    
                # Determine if we should generate both with/without projection or not
                # We JUST virtually foveate the tag videos
                for projection_type in projection_types:
                    # justProjection keeps the projection step without gaze centering.
                    # Tag videos only use the virtuallyFoveated branch below.
                    projection_only_flag: bool = projection_type == "justProjection"

                    # We JUST want to foveate the tags
                    if(video_type == "tag" and projection_type == "justProjection"):
                        continue 

                    # This needs to be hardcoded here because the matlab routine will receive
                    # just the temp output, so if structure changes we will also need to change this
                    output_filepath: str = os.path.join(dst_dir, subject_id, activity_name, f"{subject_id}_{activity_name}_{video_type}_{projection_type}.avi")
                    if(os.path.exists(output_filepath) and overwrite_existing is False):
                        continue 

                    # Make the temp output dir if necessary
                    if(os.path.exists(temp_output_dir)):
                        shutil.rmtree(temp_output_dir)
                    os.makedirs(temp_output_dir)
                                
                    if(verbose is True):
                        print("Input: ")
                        print(f"\t Subject id: {subject_id}")
                        print(f"\t Subject id number: {subject_id_number}")
                        print(f"\t Activity: {activity_name}")
                        print(f"\t Video type: {video_type}")
                        print(f"\t Projection only: {projection_only_flag}")

                        print("Output: ")
                        print(f"\t Output dir: {output_dir}")

                    # Generate for just projection only
                    eng.generateVirtuallyFoveatedVideos([subject_id_number], 
                                                        "output_dir", temp_output_dir, 
                                                        "activity", activity_name, 
                                                        "video_type", video_type, 
                                                        "overwrite_existing", overwrite_existing,
                                                        "verbose", verbose,
                                                        "just_projection", projection_only_flag,
                                                        nargout=0
                                                    )

                    # Move the temp output to the target
                    temp_output_filenames: list[str] = [ filename for filename in os.listdir(temp_output_dir) 
                                                        if filename.endswith(".avi")
                                                    ] 
                
                    assert len(temp_output_filenames) == 1, f"Found {len(temp_output_filenames)} @ {temp_output_filenames} temp output files. There should only be 1"
                    temp_output_filepath: str = os.path.join(temp_output_dir, temp_output_filenames[0])

                    if(os.path.exists(output_filepath)):
                        os.remove(output_filepath)
                    shutil.move(temp_output_filepath, output_filepath)

                    # Delete the temporary dir
                    shutil.rmtree(temp_output_dir)

    # Close the MATLAB engine
    eng.quit() 
    
    return 

def generate_spds(src_dir: str="/Volumes/FLIC_processing/NEWscriptedIndoorOutdoorVideos2026", 
                  dst_dir: str="/Users/zacharykelly/Aguirre-Brainard Lab Dropbox/Zachary Kelly/FLIC_analysis/lightLogger/NEWscriptedIndoorOutdoorVideos2026",
                  overwrite_existing: bool=False,
                  subjects_and_activities_to_skip: dict[int, set[str]] | None=None,
                  subjects_and_activities_to_process: dict[int, set[str]] | None=None,
                  projection_types: Iterable[Literal["virtuallyFoveated", "justProjection"]] = set(["virtuallyFoveated", "justProjection"]), 
                  projection_types_for_bounds_calculations:  Iterable[Literal["virtuallyFoveated", "justProjection"]] = ["virtuallyFoveated", "justProjection"],
                  color_mode: Literal["L+M+S", "L-M", "GRAY", "a", "c_lm", "c_s"] = "L+M+S",
                  common_axes: bool=False, 
                  verbose: bool=False) -> None:
    """
    Computes temporal spatial power spectra (SPD) statistics from processed
    videos using MATLAB analysis functions. Generates exponent maps, variance
    maps, and spectral summaries for each subject/activity.

    Inputs:
      src_dir             directory containing processed videos
      dst_dir             directory for SPD outputs and figures
      overwrite_existing  recompute existing results
      subjects_and_activities_to_process  subject IDs mapped to activity sets
      subjects_and_activities_to_skip     pairs to exclude (empty by default)
      verbose             print progress
    """

    subjects_and_activities_to_process = _get_desired_subjects_and_activities(
        subjects_and_activities_to_process, subjects_and_activities_to_skip
    )

    # Check that the top-level directories actually exist
    if(not os.path.exists(src_dir)):
        raise FileNotFoundError(f'Source dir path: {src_dir} does not exist')

    if(not os.path.isdir(src_dir)):
        raise NotADirectoryError(f"Expected a directory: {src_dir}")

    if(not os.path.exists(dst_dir)):
        raise FileNotFoundError(f'Destination dir path: {dst_dir} does not exist')

    if(not os.path.isdir(dst_dir)):
        raise NotADirectoryError(f"Expected a directory: {dst_dir}")
    
    # Now, we will calculate SPDs from the processed videos. Python handles
    # selection and temporary copies; processSPDs in MATLAB does the analysis.
    # Each color mode gets its own output directory, and each projection type
    # gets its own results file within the subject/activity directory.
    import matlab.engine

    # Initialize the MATLAB engine to utilize the MATLAB function we have developed for this purpose
    eng: object = matlab.engine.start_matlab()  
    eng.pyenv('Version', '~/Documents/MATLAB/projects/lightLoggerAnalysis/analysis_env/bin/python', nargout=0)
    eng.tbUseProject('lightLoggerAnalysis', nargout=0)
    
    # First, let's find all of the subjects in this experiment
    subject_paths: list[str] = natsorted([
        os.path.join(src_dir, subject_name)
        for subject_name in os.listdir(src_dir)
        if re.fullmatch(r"FLIC_\d+", subject_name)
        and os.path.isdir(os.path.join(src_dir, subject_name))
        and _extract_num_from_id(subject_name) in subjects_and_activities_to_process
    ])
    assert len(subject_paths) > 0, f"No subject directories found in: {src_dir}" 

    # Now, let's iterate over all the subject paths
    subject_iterator: Iterable = range(len(subject_paths)) if verbose is False else tqdm(range(len(subject_paths)), desc="Processing Subjects", leave=True)
    for subject_num in subject_iterator:
        # Retrieve the subject path and subject name
        subject_path: str = subject_paths[subject_num]
        subject_id: str = os.path.basename(subject_path)
        subject_id_number: int = int(re.search("\d+", subject_id).group())
         
        # Iterate over the activities for this subject
        activites_paths: list[str] = [os.path.join(subject_path, activity)
            for activity in natsorted(subjects_and_activities_to_process[_extract_num_from_id(os.path.basename(subject_path))])
            if os.path.isdir(os.path.join(subject_path, activity))]
        activities_iterator: Iterable = range(len(activites_paths)) if verbose is False else tqdm(range(len(activites_paths)), desc="Processing Activities", leave=False)
        for activity_num in activities_iterator:
            # Retrieve the activity path and activity name
            activity_path: str = activites_paths[activity_num]
            activity_name: str = os.path.basename(activity_path)

            # Generate the output path
            output_dir: str = os.path.join(dst_dir, color_mode, subject_id, activity_name)
            os.makedirs(output_dir, exist_ok=True)

            # We will first skip directories that entirely exist
            # so we do not waste time copying them for further analysis
            if( all( os.path.exists(os.path.join(output_dir, f"{subject_id}_{activity_name}_{projection_type}_SPDResults.mat")) for projection_type in projection_types) and overwrite_existing is False):
                continue 

            # Generate the temp dir where we will
            # temporarily copy the src files to. This is to avoid network interrupts
            # reading large files over e.g. the NAS
            temp_output_dir: str = os.path.join(os.path.expanduser("~/Desktop"), "temp_output_dir_SPDs")
            if(os.path.exists(temp_output_dir)):
                shutil.rmtree(temp_output_dir)
            os.makedirs(temp_output_dir)

            # Copy the activity to the temporary directory
            temp_activity_path: str = os.path.join(temp_output_dir, subject_id, activity_name)

            # Copy the original data locally for faster reading
            # MATLAB will read this local copy repeatedly during analysis.
            # The output directory remains the final analysis destination.
            shutil.copytree(activity_path, temp_activity_path)

            # Generate SPDs for desired projection types (e.g. justProjection and virtuallyFoveated)
            for projection_type in projection_types:
                if(verbose is True):
                        print("Input: ")
                        print(f"\t Subject id: {subject_id}")
                        print(f"\t Subject id number: {subject_id_number}")
                        print(f"\t Activity: {activity_name}")
                        print(f"\t Projection Type: {projection_type}")

                        print("Output: ")
                        print(f"\t Output dir: {output_dir}")

                # Generate the SPDs and save at targeted output path
                eng.processSPDs(temp_output_dir, 
                                output_dir, 
                                "subjects", [subject_id_number], 
                                "activities", [activity_name],
                                "verbose", verbose,
                                "overwrite_existing", overwrite_existing,
                                "save_figures", True, 
                                "video_type", projection_type, 
                                "color_mode", color_mode,   
                                nargout=0
                            )
            
            # Remove the temporary directory for this activity
            shutil.rmtree(temp_output_dir)
    
    # Close the MATLAB engine
    eng.quit() 
    
    return 

def group_spds_per_subject(src_dir: str="/Users/zacharykelly/Aguirre-Brainard Lab Dropbox/Zachary Kelly/FLIC_analysis/lightLogger/NEWscriptedIndoorOutdoorVideos2026", 
                           dst_dir: str="/Users/zacharykelly/Aguirre-Brainard Lab Dropbox/Zachary Kelly/FLIC_analysis/lightLogger/NEWscriptedIndoorOutdoorVideos2026",
                           groups: dict[str, dict[str, str | None]] = {"indoor": {"work": None, "chat": None, "walkIndoor": None}, 
                                                                    "outdoor": {"walkOutdoor": None, "walkBiopond": None, "sitBiopond": None}
                                                                    }, 
                           overwrite_existing: bool=False,
                           subjects_and_activities_to_skip: dict[int, set[str]] | None=None,
                           subjects_and_activities_to_process: dict[int, set[str]] | None=None,
                            projection_types: Iterable[Literal["virtuallyFoveated", "justProjection"]] = set(["virtuallyFoveated", "justProjection"]), 
                           projection_types_for_bounds_calculations:  Iterable[Literal["virtuallyFoveated", "justProjection"]] = ["virtuallyFoveated", "justProjection"],
                           sort_by_experiment_ordering: bool=True, 
                           color_mode: Literal["L+M+S", "L-M", "GRAY"] = "L+M+S", 
                           verbose: bool=False
                         ) -> None:
    
    """Group spds per subject.

    Args:
        subjects_and_activities_to_process: Subject IDs mapped to activity sets;
            None uses get_subject_ids() and get_activity_names(). Empty selects none.
        subjects_and_activities_to_skip: Subject/activity pairs to exclude;
            None skips nothing. Overlapping pairs warn and are excluded.
        src_dir: Path-like input for src dir.
        dst_dir: Path-like input for dst dir.
        groups: Input value for groups.
        overwrite_existing: Input value for overwrite existing.
        projection_types: Input value for projection types.
        projection_types_for_bounds_calculations: Input value for projection types for bounds calculations.
        sort_by_experiment_ordering: Input value for sort by experiment ordering.
        color_mode: Input value for color mode.
        verbose: Input value for verbose.

    Returns:
        Return value produced by group spds per subject.
    """

    subjects_and_activities_to_process = _get_desired_subjects_and_activities(
        subjects_and_activities_to_process, subjects_and_activities_to_skip
    )

    # Check that the top-level directories actually exist
    if(not os.path.exists(src_dir)):
        raise FileNotFoundError(f'Source dir path: {src_dir} does not exist')

    if(not os.path.isdir(src_dir)):
        raise NotADirectoryError(f"Expected a directory: {src_dir}")

    if(not os.path.exists(dst_dir)):
        raise FileNotFoundError(f'Destination dir path: {dst_dir} does not exist')

    if(not os.path.isdir(dst_dir)):
        raise NotADirectoryError(f"Expected a directory: {dst_dir}")
    # Here, we collect existing SPD file paths into the requested activity groups
    # for ONE subject at a time. We are assembling inputs for groupSPDs, rather
    # than recalculating spectra from videos. The bounds come from the selected
    # subjects and activities so the resulting figures can share their scales.
    import matlab.engine

    # Now we will make an inverse mapping of activities to groups rather than groups to activities
    activites_to_groups: dict = {activity_name: group_name 
                                 for group_name, activity_dict in groups.items()
                                 for activity_name, _ in activity_dict.items()  
                                }



    # Initialize the MATLAB engine to utilize the MATLAB function we have developed for this purpose
    eng: object = matlab.engine.start_matlab()  
    eng.pyenv('Version', '~/Documents/MATLAB/projects/lightLoggerAnalysis/analysis_env/bin/python', nargout=0)
    eng.tbUseProject('lightLoggerAnalysis', nargout=0)

    # First, let's find all of the subjects in this experiment
    subject_paths: list[str] = natsorted([os.path.join(src_dir, color_mode, subject_name) 
                                          for subject_name in os.listdir(os.path.join(src_dir, color_mode) )
                                          if re.fullmatch(r"FLIC_\d+", subject_name) 
                                          and os.path.isdir(os.path.join(src_dir, color_mode, subject_name))
                                          if _extract_num_from_id(subject_name) in subjects_and_activities_to_process
                                         ]
                                        )
    assert len(subject_paths) > 0, f"No subject directories found in: {src_dir}" 

    # First, we will find the min/max axes across all activities.
    # This will let us build the power by freq graph
    across_all_axes_min_maxes: dict[str, np.ndarray[float]] = _find_spd_axes_across_all(subject_paths, 
                                                                        subjects_and_activities_to_skip,
                                                                        subjects_and_activities_to_process,
                                                                        projection_types_for_bounds_calculations,
                                                                        verbose=False
                                                                        )

    # Now, let's iterate over all the subject paths
    subject_iterator: Iterable = range(len(subject_paths)) if verbose is False else tqdm(range(len(subject_paths)), desc="Processing Subjects", leave=True)
    for subject_num in subject_iterator:
        # Retrieve the subject path and subject name
        subject_path: str = subject_paths[subject_num]
        subject_id: str = os.path.basename(subject_path)
        subject_id_number: int = int(re.search("\d+", subject_id).group())

         # Initialize per subject copy of the activity grouping
        per_subject_activity_grouping: dict = {group: 
                                                    {activity_name: 
                                                        {projection_type: ""
                                                         for projection_type in projection_types
                                                        }
                                                    for activity_name, _ in activity_dict.items()
                                                    if activity_name in subjects_and_activities_to_process[subject_id_number]
                                                    }
                                               for group, activity_dict in groups.items()
                                              }
        

        # Construct the min maxes for this subject
        axes_min_maxes: dict[str, np.ndarray] = copy.deepcopy(across_all_axes_min_maxes)
        axes_min_maxes["spdByRegion"]["bounds"] = across_all_axes_min_maxes["spdByRegion"]["bounds"]
        axes_min_maxes["spdByRegion"]["bounds"][0] = max(across_all_axes_min_maxes["spdByRegion"]["bounds"][0], 10e-9)
        axes_min_maxes["frq"]["bounds"] = across_all_axes_min_maxes["frq"]["bounds"]
        axes_min_maxes["frq"]["bounds"][0] = max(across_all_axes_min_maxes["frq"]["bounds"][0], 10e-9)

        # Iterate over the activities for this subject
        activites_paths: list[str] = [os.path.join(subject_path, activity)
            for activity in natsorted(subjects_and_activities_to_process[_extract_num_from_id(os.path.basename(subject_path))])
            if os.path.isdir(os.path.join(subject_path, activity))]
        activities_iterator: Iterable = range(len(activites_paths)) if verbose is False else tqdm(range(len(activites_paths)), desc="Processing Activities", leave=False)
        for activity_num in activities_iterator:
            # Retrieve the activity path and activity name
            activity_path: str = activites_paths[activity_num]
            activity_name: str = os.path.basename(activity_path)

            if(activity_name not in activites_to_groups):
                continue

            # Now, we will gather the path to the SPD
            for projection_type in projection_types:
                spd_results_mat_path: str = os.path.join(activity_path, f"{subject_id}_{activity_name}_{projection_type}_SPDResults.mat")
                assert os.path.exists(spd_results_mat_path), f"Problem with: {spd_results_mat_path}"    
                group_name: str = activites_to_groups[activity_name]
                per_subject_activity_grouping[group_name][activity_name][projection_type] = spd_results_mat_path
        
        # Assert there is no empty paths before sending to matlab
        for group, activities_dict in per_subject_activity_grouping.items():
            for activity, projection_dict in activities_dict.items():
                for projection_type in projection_dict:
                    assert projection_dict[projection_type] != "", f"{group} | {activity} | {projection_type} is not assigned a path"

        # Now that we have the activities grouped together for this subject, pass it over to MATLAB
        # to do the plotting
        # First, output to a temp .mat file to make transfer easier between the two languages
        temp_output_filepath: str = os.path.expanduser("~/Desktop/group_spds_temp.mat")
        scipy.io.savemat(temp_output_filepath, {"groupedActivityData": per_subject_activity_grouping})

        # Construct the output directory
        output_dir: str = os.path.join(dst_dir, color_mode, subject_id)
        eng.groupSPDs(temp_output_filepath, 
                      "exponent_clim", axes_min_maxes["exponentMap"]["bounds"], 
                      "variance_clim", axes_min_maxes["varianceMap"]["bounds"], 
                      "spd_xlim", axes_min_maxes["frq"]["bounds"], 
                      "spd_ylim", axes_min_maxes["spdByRegion"]["bounds"],
                      "title", str(subject_id_number),
                      "output_dir", output_dir, 
                      "overwrite_existing", overwrite_existing,
                      "sort_by_preferred_order", sort_by_experiment_ordering,
                      "n_participants", 1, 
                      nargout=0
                    )


        # Remove the temporary MAT file after plotting is finished
        os.remove(temp_output_filepath)

    # Close the matlab engine
    eng.quit()

    return 

def group_spds_across_subjects(src_dir: str="/Users/zacharykelly/Aguirre-Brainard Lab Dropbox/Zachary Kelly/FLIC_analysis/lightLogger/NEWscriptedIndoorOutdoorVideos2026", 
                                dst_dir: str="/Users/zacharykelly/Aguirre-Brainard Lab Dropbox/Zachary Kelly/FLIC_analysis/lightLogger/NEWscriptedIndoorOutdoorVideos2026",
                                groups: dict[str, dict[str, str | None]] = {"indoor": {"work": None, "chat": None, "walkIndoor": None}, 
                                                                            "outdoor": {"walkOutdoor": None, "walkBiopond": None, "sitBiopond": None}
                                                                            }, 
                                overwrite_existing: bool=False,
                                subjects_and_activities_to_skip: dict[int, set[str]] | None=None,
                                subjects_and_activities_to_process: dict[int, set[str]] | None=None,
                                 projection_types: Iterable[Literal["virtuallyFoveated", "justProjection"]] = set(["virtuallyFoveated", "justProjection"]), 
                                projection_types_for_bounds_calculations:  Iterable[Literal["virtuallyFoveated", "justProjection"]] = ["virtuallyFoveated", "justProjection"], 
                                sort_by_experiment_ordering: bool=True, 
                                color_mode: Literal["L+M+S", "L-M", "GRAY"] = "L+M+S", 
                                verbose: bool=False
                            ) -> None:
    
    """Group spds across subjects.

    Args:
        subjects_and_activities_to_process: Subject IDs mapped to activity sets;
            None uses get_subject_ids() and get_activity_names(). Empty selects none.
        subjects_and_activities_to_skip: Subject/activity pairs to exclude;
            None skips nothing. Overlapping pairs warn and are excluded.
        src_dir: Path-like input for src dir.
        dst_dir: Path-like input for dst dir.
        groups: Input value for groups.
        overwrite_existing: Input value for overwrite existing.
        projection_types: Input value for projection types.
        projection_types_for_bounds_calculations: Input value for projection types for bounds calculations.
        sort_by_experiment_ordering: Input value for sort by experiment ordering.
        color_mode: Input value for color mode.
        verbose: Input value for verbose.

    Returns:
        Return value produced by group spds across subjects.
    """

    subjects_and_activities_to_process = _get_desired_subjects_and_activities(
        subjects_and_activities_to_process, subjects_and_activities_to_skip
    )

    # Check that the top-level directories actually exist
    if(not os.path.exists(src_dir)):
        raise FileNotFoundError(f'Source dir path: {src_dir} does not exist')

    if(not os.path.isdir(src_dir)):
        raise NotADirectoryError(f"Expected a directory: {src_dir}")

    if(not os.path.exists(dst_dir)):
        raise FileNotFoundError(f'Destination dir path: {dst_dir} does not exist')

    if(not os.path.isdir(dst_dir)):
        raise NotADirectoryError(f"Expected a directory: {dst_dir}")
    # This version starts from the already averaged acrossSubjects results.
    # We collect those activity files into groups, then send the grouped paths
    # to MATLAB. The original subject directories are used to establish plot
    # bounds and the participant count.
    import matlab.engine
    
    # Initialize the MATLAB engine to utilize the MATLAB function we have developed for this purpose
    eng: object = matlab.engine.start_matlab()  
    eng.pyenv('Version', '~/Documents/MATLAB/projects/lightLoggerAnalysis/analysis_env/bin/python', nargout=0)
    eng.tbUseProject('lightLoggerAnalysis', nargout=0)

    # Now we will make an inverse mapping of activities to groups rather than groups to activities
    activities_to_groups: dict = {activity_name: group_name 
                                 for group_name, activity_dict in groups.items()
                                 for activity_name, _ in activity_dict.items()  
                                }

    # Let's find the bounds across all subjects and activities
    # First, let's find all of the subjects in this experiment
    subject_paths: list[str] = natsorted([os.path.join(src_dir, color_mode, subject_name) 
                                          for subject_name in os.listdir(os.path.join(src_dir, color_mode) )
                                          if re.fullmatch(r"FLIC_\d+", subject_name) 
                                          and os.path.isdir(os.path.join(src_dir, color_mode, subject_name))
                                          if _extract_num_from_id(subject_name) in subjects_and_activities_to_process
                                         ]
                                        )
    assert len(subject_paths) > 0, f"No subject directories found in: {src_dir}" 

    min_max_across_all: dict = _find_spd_axes_across_all(subject_paths,
                                                         subjects_and_activities_to_skip=subjects_and_activities_to_skip,
                                                         subjects_and_activities_to_process=subjects_and_activities_to_process,
                                                         projection_types=projection_types_for_bounds_calculations, 
                                                         verbose=False
                                                        )
    

    # Initialize dictionary to store average information across
    # subjects for a given activity
    averaged_groups: dict = {group: 
                                    {activity_name: 
                                        {projection_type: ""
                                            for projection_type in projection_types
                                        }
                                    for activity_name, _ in activity_dict.items()
                                    if activity_name in set().union(*subjects_and_activities_to_process.values())
                                    }
                                for group, activity_dict in groups.items()
                            }
    
    # First, let's find all of the activities that exist
    activities_paths: list[str] = [os.path.join(src_dir, color_mode, "acrossSubjects", activity) for activity in natsorted(set().union(*subjects_and_activities_to_process.values()))
                                   if os.path.isdir(os.path.join(src_dir, color_mode, "acrossSubjects", activity))
                                  ]

    activities_iterator: Iterable = range(len(activities_paths)) if verbose is False else tqdm(range(len(activities_paths)), desc="Processing Activities", leave=False)
    for activity_num in activities_iterator:
        # Retrieve the activity path and activity name
        activity_path: str = activities_paths[activity_num]
        activity_name: str = os.path.basename(activity_path)
    
        if(activity_name not in activities_to_groups):
            continue

        # Now, we will gather the path to the SPD
        for projection_type in projection_types:
            spd_results_mat_path: str = os.path.join(activity_path, f"{activity_name}_{projection_type}_SPDResultsAcrossSubjects.mat")
            assert os.path.exists(spd_results_mat_path), f"Problem with: {spd_results_mat_path}"    
            group_name: str = activities_to_groups[activity_name]
            averaged_groups[group_name][activity_name][projection_type] = spd_results_mat_path

    # Now that we have the activities grouped together for this subject, pass it over to MATLAB
    # to do the plotting
    # First, output to a temp .mat file to make transfer easier between the two languages
    temp_output_filepath: str = os.path.expanduser("~/Desktop/group_spds_across_subjects_temp.mat")
    scipy.io.savemat(temp_output_filepath, {"groupedActivityData": averaged_groups})

    # Construct the output directory
    output_dir: str = os.path.join(dst_dir, color_mode, "acrossSubjects")
    eng.groupSPDs(temp_output_filepath, 
                    "exponent_clim", min_max_across_all["exponentMap"]["bounds"], 
                    "variance_clim", min_max_across_all["varianceMap"]["bounds"], 
                    "spd_xlim", min_max_across_all["frq"]["bounds"], 
                    "spd_ylim", min_max_across_all["spdByRegion"]["bounds"],
                    "title", str("SubjectsAveraged"),
                    "output_dir", output_dir, 
                    "overwrite_existing", overwrite_existing,
                    "sort_by_preferred_order", sort_by_experiment_ordering,
                    "n_participants", len(subject_paths), 
                    nargout=0
                )

    # Remove the temporary MAT file after plotting is finished
    os.remove(temp_output_filepath)

    return 

def adjust_spd_axes_copy(src_dir: str="/Users/zacharykelly/Aguirre-Brainard Lab Dropbox/Zachary Kelly/FLIC_analysis/lightLogger/NEWscriptedIndoorOutdoorVideos2026",
                    dst_dir: str="/Users/zacharykelly/Aguirre-Brainard Lab Dropbox/Zachary Kelly/FLIC_analysis/lightLogger/NEWscriptedIndoorOutdoorVideos2026",
                    subjects_and_activities_to_skip: dict[int, set[str]] | None=None,
                    subjects_and_activities_to_process: dict[int, set[str]] | None=None,
                     projection_types: Iterable[Literal["virtuallyFoveated", "justProjection"]] = set(["virtuallyFoveated", "justProjection"]),
                    projection_types_for_bounds_calculations:  Iterable[Literal["virtuallyFoveated", "justProjection"]] = ["virtuallyFoveated", "justProjection"],  
                    combine_figures: bool=True,
                    overwrite_existing: bool=False, 
                    color_mode: Literal["L+M+S", "L-M", "GRAY"] = "L+M+S", 
                    verbose: bool=False
                   ) -> None:
    """Adjust spd axes copy.

    Args:
        subjects_and_activities_to_process: Subject IDs mapped to activity sets;
            None uses get_subject_ids() and get_activity_names(). Empty selects none.
        subjects_and_activities_to_skip: Subject/activity pairs to exclude;
            None skips nothing. Overlapping pairs warn and are excluded.
        src_dir: Path-like input for src dir.
        dst_dir: Path-like input for dst dir.
        projection_types: Input value for projection types.
        projection_types_for_bounds_calculations: Input value for projection types for bounds calculations.
        combine_figures: Input value for combine figures.
        overwrite_existing: Input value for overwrite existing.
        color_mode: Input value for color mode.
        verbose: Input value for verbose.

    Returns:
        Return value produced by adjust spd axes copy.
    """

    subjects_and_activities_to_process = _get_desired_subjects_and_activities(
        subjects_and_activities_to_process, subjects_and_activities_to_skip
    )

    # Check that the top-level directories actually exist
    if(not os.path.exists(src_dir)):
        raise FileNotFoundError(f'Source dir path: {src_dir} does not exist')

    if(not os.path.isdir(src_dir)):
        raise NotADirectoryError(f"Expected a directory: {src_dir}")

    if(not os.path.exists(dst_dir)):
        raise FileNotFoundError(f'Destination dir path: {dst_dir} does not exist')

    if(not os.path.isdir(dst_dir)):
        raise NotADirectoryError(f"Expected a directory: {dst_dir}")
    # Here, we redraw existing SPD results using the plotSPDs_copy routine.
    # The map color limits are found per subject, while frequency and spectral
    # power limits are shared across subjects. No video processing is repeated.
    import matlab.engine

    # Initialize the MATLAB engine to utilize the MATLAB function we have developed for this purpose
    eng: object = matlab.engine.start_matlab()  
    eng.pyenv('Version', '~/Documents/MATLAB/projects/lightLoggerAnalysis/analysis_env/bin/python', nargout=0)
    eng.tbUseProject('lightLoggerAnalysis', nargout=0)
    

     # First, let's find all of the subjects in this experiment
    subject_paths: list[str] = natsorted([os.path.join(src_dir, color_mode, subject_name) 
                                          for subject_name in os.listdir(os.path.join(src_dir, color_mode)) 
                                          if re.fullmatch(r"FLIC_\d+", subject_name) 
                                          and os.path.isdir(os.path.join(src_dir, color_mode, subject_name))
                                          if _extract_num_from_id(subject_name) in subjects_and_activities_to_process
                                         ]
                                        )
    assert len(subject_paths) > 0, f"No subject directories found in: {src_dir}" 

    # First, we will find the min/max axes across all activities.
    # This will let us build the power by freq graph
    across_all_axes_min_maxes: dict[str, np.ndarray[float]] = _find_spd_axes_across_all(subject_paths, 
                                                                        subjects_and_activities_to_skip,
                                                                        subjects_and_activities_to_process,
                                                                        projection_types_for_bounds_calculations,
                                                                        verbose=False
                                                                        )

    # Next we will find the colorbar min/maxs by subject
    per_subject_axes_min_maxes: dict[str, np.ndarray[float]] = _find_spd_axes_per_subject(subject_paths, 
                                                                        subjects_and_activities_to_skip,
                                                                        subjects_and_activities_to_process,
                                                                        projection_types_for_bounds_calculations,
                                                                        verbose=False
                                                                    )

    # Now, let's iterate over all the subject paths
    subject_iterator: Iterable = range(len(subject_paths)) if verbose is False else tqdm(range(len(subject_paths)), desc="Processing Subjects", leave=False)
    for subject_num in subject_iterator:
        # Retrieve the subject path and subject name
        subject_path: str = subject_paths[subject_num]
        subject_id: str = os.path.basename(subject_path)
        subject_id_number: int = int(re.search("\d+", subject_id).group())

        # Construct the min maxes for this subject
        axes_min_maxes: dict[str, np.ndarray] = per_subject_axes_min_maxes[subject_id_number]
        axes_min_maxes["spdByRegion"] = across_all_axes_min_maxes["spdByRegion"]
        axes_min_maxes["spdByRegion"]["bounds"][0] = max(axes_min_maxes["spdByRegion"]["bounds"][0], 10e-9)
        axes_min_maxes["frq"] = across_all_axes_min_maxes["frq"]
        axes_min_maxes["frq"]["bounds"][0] = max(axes_min_maxes["frq"]["bounds"][0], 10e-9)

        # We need to ensure x and y of the loglog spd plot are finite and > 0
        if( not (all(axes_min_maxes["spdByRegion"]["bounds"] > 0) and all(axes_min_maxes["frq"]["bounds"] > 0))):
            raise Exception(f"Zero or negative X or Y axis in Log SPD plot: {axes_min_maxes}")

        if( not (all(np.isfinite(axes_min_maxes["spdByRegion"]["bounds"]))) and not all(np.isfinite(axes_min_maxes["frq"]["bounds"]))):
            raise Exception(f"Infinite X or Y axis in Log SPD plot: {axes_min_maxes}")

        # Iterate over the activities for this subject
        activites_paths: list[str] = [os.path.join(subject_path, activity)
            for activity in natsorted(subjects_and_activities_to_process[_extract_num_from_id(os.path.basename(subject_path))])
            if os.path.isdir(os.path.join(subject_path, activity))]
        activities_iterator: Iterable = range(len(activites_paths)) if verbose is False else tqdm(range(len(activites_paths)), desc="Processing Activities", leave=False)
        for activity_num in activities_iterator:
            # Retrieve the activity path and activity name
            activity_path: str = activites_paths[activity_num]
            activity_name: str = os.path.basename(activity_path)



            # We will put both projection types onto the same graph
            # so make a temporary .mat file that contains the path to do this
            if(combine_figures is True):
                # Generate the path to the SPD results file
                temp_combined_dict: dict = {activity_name: {projection_type: os.path.join(activity_path, f"{subject_id}_{activity_name}_{projection_type}_SPDResults.mat")
                                                            for projection_type in projection_types}
                                            }
                
                # Assert that these paths exist
                assert all(os.path.exists(path) for projection_type, path in temp_combined_dict[activity_name].items())
                
            

                output_dir: str = os.path.join(dst_dir, color_mode, subject_id, activity_name)
                title: str = f"{subject_id}_{activity_name}_modesCombined"
                eng.plotSPDs_copy(temp_combined_dict[activity_name]["virtuallyFoveated"],
                                "exponent_clim", axes_min_maxes["exponentMap"]["bounds"], 
                                "variance_clim", axes_min_maxes["varianceMap"]["bounds"], 
                                "spd_xlim", axes_min_maxes["frq"]["bounds"], 
                                "spd_ylim", axes_min_maxes["spdByRegion"]["bounds"],
                                "overwrite_existing", overwrite_existing, 
                                "output_dir", output_dir,
                                "title", title,
                                "justProjectionActivityData", temp_combined_dict[activity_name]["justProjection"], 
                                nargout=0
                            ) 
                
            # Otherwise output separate figures
            else:
                # Iterate over the projection types
                for projection_type in projection_types:
                    # Generate the path to the SPD results file
                    spd_results_filepath: str = os.path.join(activity_path, f"{subject_id}_{activity_name}_{projection_type}_SPDResults.mat")
                    assert os.path.exists(spd_results_filepath), f"SPD Results path does not exist: {spd_results_filepath}"
                    
                    output_dir: str = os.path.join(dst_dir, color_mode, subject_id, activity_name)
                    title: str = f"{subject_id}_{activity_name}_{projection_type}"
                    eng.plotSPDs_copy(spd_results_filepath,
                                 "exponent_clim", axes_min_maxes["exponentMap"]["bounds"], 
                                 "variance_clim", axes_min_maxes["varianceMap"]["bounds"], 
                                 "spd_xlim", axes_min_maxes["frq"]["bounds"], 
                                 "spd_ylim", axes_min_maxes["spdByRegion"]["bounds"],
                                 "overwrite_existing", overwrite_existing, 
                                 "output_dir", output_dir,
                                 "title", title,
                                 nargout=0
                                ) 


    # Close the matlab engine
    eng.quit() 

    return 


def adjust_spd_axes(src_dir: str="/Users/zacharykelly/Aguirre-Brainard Lab Dropbox/Zachary Kelly/FLIC_analysis/lightLogger/NEWscriptedIndoorOutdoorVideos2026",
                    dst_dir: str="/Users/zacharykelly/Aguirre-Brainard Lab Dropbox/Zachary Kelly/FLIC_analysis/lightLogger/NEWscriptedIndoorOutdoorVideos2026",
                    subjects_and_activities_to_skip: dict[int, set[str]] | None=None,
                    subjects_and_activities_to_process: dict[int, set[str]] | None=None,
                     projection_types: Iterable[Literal["virtuallyFoveated", "justProjection"]] = set(["virtuallyFoveated", "justProjection"]),
                    projection_types_for_bounds_calculations:  Iterable[Literal["virtuallyFoveated", "justProjection"]] = ["virtuallyFoveated", "justProjection"],  
                    combine_figures: bool=True,
                    overwrite_existing: bool=False, 
                    color_mode: Literal["L+M+S", "L-M", "GRAY"] = "L+M+S", 
                    verbose: bool=False
                   ) -> None:
    """Adjust spd axes.

    Args:
        subjects_and_activities_to_process: Subject IDs mapped to activity sets;
            None uses get_subject_ids() and get_activity_names(). Empty selects none.
        subjects_and_activities_to_skip: Subject/activity pairs to exclude;
            None skips nothing. Overlapping pairs warn and are excluded.
        src_dir: Path-like input for src dir.
        dst_dir: Path-like input for dst dir.
        projection_types: Input value for projection types.
        projection_types_for_bounds_calculations: Input value for projection types for bounds calculations.
        combine_figures: Input value for combine figures.
        overwrite_existing: Input value for overwrite existing.
        color_mode: Input value for color mode.
        verbose: Input value for verbose.

    Returns:
        Return value produced by adjust spd axes.
    """

    subjects_and_activities_to_process = _get_desired_subjects_and_activities(
        subjects_and_activities_to_process, subjects_and_activities_to_skip
    )

    # Check that the top-level directories actually exist
    if(not os.path.exists(src_dir)):
        raise FileNotFoundError(f'Source dir path: {src_dir} does not exist')

    if(not os.path.isdir(src_dir)):
        raise NotADirectoryError(f"Expected a directory: {src_dir}")

    if(not os.path.exists(dst_dir)):
        raise FileNotFoundError(f'Destination dir path: {dst_dir} does not exist')

    if(not os.path.isdir(dst_dir)):
        raise NotADirectoryError(f"Expected a directory: {dst_dir}")
    # Here, we redraw existing SPD results using the plotSPDs routine.
    # The map color limits are found per subject, while frequency and spectral
    # power limits are shared across subjects. combine_figures chooses whether
    # the two projection types appear together or in separate figures.
    import matlab.engine

    # Initialize the MATLAB engine to utilize the MATLAB function we have developed for this purpose
    eng: object = matlab.engine.start_matlab()  
    eng.pyenv('Version', '~/Documents/MATLAB/projects/lightLoggerAnalysis/analysis_env/bin/python', nargout=0)
    eng.tbUseProject('lightLoggerAnalysis', nargout=0)
    

     # First, let's find all of the subjects in this experiment
    subject_paths: list[str] = natsorted([os.path.join(src_dir, color_mode, subject_name) 
                                          for subject_name in os.listdir(os.path.join(src_dir, color_mode)) 
                                          if re.fullmatch(r"FLIC_\d+", subject_name) 
                                          and os.path.isdir(os.path.join(src_dir, color_mode, subject_name))
                                          if _extract_num_from_id(subject_name) in subjects_and_activities_to_process
                                         ]
                                        )
    assert len(subject_paths) > 0, f"No subject directories found in: {src_dir}" 

    # First, we will find the min/max axes across all activities.
    # This will let us build the power by freq graph
    across_all_axes_min_maxes: dict[str, np.ndarray[float]] = _find_spd_axes_across_all(subject_paths, 
                                                                        subjects_and_activities_to_skip,
                                                                        subjects_and_activities_to_process,
                                                                        projection_types_for_bounds_calculations,
                                                                        verbose=False
                                                                        )

    # Next we will find the colorbar min/maxs by subject
    per_subject_axes_min_maxes: dict[str, np.ndarray[float]] = _find_spd_axes_per_subject(subject_paths, 
                                                                        subjects_and_activities_to_skip,
                                                                        subjects_and_activities_to_process,
                                                                        projection_types_for_bounds_calculations,
                                                                        verbose=False
                                                                    )

    # Now, let's iterate over all the subject paths
    subject_iterator: Iterable = range(len(subject_paths)) if verbose is False else tqdm(range(len(subject_paths)), desc="Processing Subjects", leave=False)
    for subject_num in subject_iterator:
        # Retrieve the subject path and subject name
        subject_path: str = subject_paths[subject_num]
        subject_id: str = os.path.basename(subject_path)
        subject_id_number: int = int(re.search("\d+", subject_id).group())

        # Construct the min maxes for this subject
        axes_min_maxes: dict[str, np.ndarray] = per_subject_axes_min_maxes[subject_id_number]
        axes_min_maxes["spdByRegion"] = across_all_axes_min_maxes["spdByRegion"]
        axes_min_maxes["spdByRegion"]["bounds"][0] = max(axes_min_maxes["spdByRegion"]["bounds"][0], 10e-9)
        axes_min_maxes["frq"] = across_all_axes_min_maxes["frq"]
        axes_min_maxes["frq"]["bounds"][0] = max(axes_min_maxes["frq"]["bounds"][0], 10e-9)

        # We need to ensure x and y of the loglog spd plot are finite and > 0
        if( not (all(axes_min_maxes["spdByRegion"]["bounds"] > 0) and all(axes_min_maxes["frq"]["bounds"] > 0))):
            raise Exception(f"Zero or negative X or Y axis in Log SPD plot: {axes_min_maxes}")

        if( not (all(np.isfinite(axes_min_maxes["spdByRegion"]["bounds"]))) and not all(np.isfinite(axes_min_maxes["frq"]["bounds"]))):
            raise Exception(f"Infinite X or Y axis in Log SPD plot: {axes_min_maxes}")

        # Iterate over the activities for this subject
        activites_paths: list[str] = [os.path.join(subject_path, activity)
            for activity in natsorted(subjects_and_activities_to_process[_extract_num_from_id(os.path.basename(subject_path))])
            if os.path.isdir(os.path.join(subject_path, activity))]
        activities_iterator: Iterable = range(len(activites_paths)) if verbose is False else tqdm(range(len(activites_paths)), desc="Processing Activities", leave=False)
        for activity_num in activities_iterator:
            # Retrieve the activity path and activity name
            activity_path: str = activites_paths[activity_num]
            activity_name: str = os.path.basename(activity_path)



            # We will put both projection types onto the same graph
            # so make a temporary .mat file that contains the path to do this
            if(combine_figures is True):
                # Generate the path to the SPD results file
                temp_combined_dict: dict = {activity_name: {projection_type: os.path.join(activity_path, f"{subject_id}_{activity_name}_{projection_type}_SPDResults.mat")
                                                            for projection_type in projection_types}
                                            }
                
                # Assert that these paths exist
                assert all(os.path.exists(path) for projection_type, path in temp_combined_dict[activity_name].items())
                
            

                output_dir: str = os.path.join(dst_dir, color_mode, subject_id, activity_name)
                title: str = f"{subject_id}_{activity_name}_modesCombined"
                eng.plotSPDs(temp_combined_dict[activity_name]["virtuallyFoveated"],
                                "exponent_clim", axes_min_maxes["exponentMap"]["bounds"], 
                                "variance_clim", axes_min_maxes["varianceMap"]["bounds"], 
                                "spd_xlim", axes_min_maxes["frq"]["bounds"], 
                                "spd_ylim", axes_min_maxes["spdByRegion"]["bounds"],
                                "overwrite_existing", overwrite_existing, 
                                "output_dir", output_dir,
                                "title", title,
                                "justProjectionActivityData", temp_combined_dict[activity_name]["justProjection"], 
                                nargout=0
                            ) 
                
            # Otherwise output separate figures
            else:
                # Iterate over the projection types
                for projection_type in projection_types:
                    # Generate the path to the SPD results file
                    spd_results_filepath: str = os.path.join(activity_path, f"{subject_id}_{activity_name}_{projection_type}_SPDResults.mat")
                    assert os.path.exists(spd_results_filepath), f"SPD Results path does not exist: {spd_results_filepath}"
                    
                    output_dir: str = os.path.join(dst_dir, color_mode, subject_id, activity_name)
                    title: str = f"{subject_id}_{activity_name}_{projection_type}"
                    eng.plotSPDs(spd_results_filepath,
                                 "exponent_clim", axes_min_maxes["exponentMap"]["bounds"], 
                                 "variance_clim", axes_min_maxes["varianceMap"]["bounds"], 
                                 "spd_xlim", axes_min_maxes["frq"]["bounds"], 
                                 "spd_ylim", axes_min_maxes["spdByRegion"]["bounds"],
                                 "overwrite_existing", overwrite_existing, 
                                 "output_dir", output_dir,
                                 "title", title,
                                 nargout=0
                                ) 


    # Close the matlab engine
    eng.quit() 

    return 

def _generate_ellipse_mask(height: int = 480,
                            width: int = 480,
                            center_x: float = 240.0,
                            center_y: float = 240.0,
                            ellipse_area: float = 120000.0,
                            aspect_ratio: float = 0.75,
                            rotation_radians: float = 0.0
                          ) -> np.ndarray:
    """
    Create a boolean mask for the same ellipse used later in MATLAB plotting.

    Assumptions:
    - aspect_ratio = semi_minor / semi_major
    - ellipse_area = pi * semi_major * semi_minor
    - rotation_radians = ellipse rotation in radians

    Returns
    -------
    mask : np.ndarray of shape (height, width), dtype=bool
        True inside the ellipse, False outside.
    """

    # Solve for semi-major (a) and semi-minor (b)
    # First, let's make the same pixel region that we use for MATLAB figures.
    # The result is a True/False array, not a cropped image. We use it later
    # to exclude pixels outside the eye region when choosing map color limits.
    semi_major: float = math.sqrt((ellipse_area / math.pi) / aspect_ratio)
    semi_minor: float = aspect_ratio * semi_major

    # Use coordinates starting at 1 to match MATLAB's pixel convention.
    # The resulting arrays still have shape (height, width) in Python.
    yy, xx = np.meshgrid(np.arange(1, height + 1), np.arange(1, width + 1), indexing="ij")

    # Shift to ellipse center
    x = xx - center_x
    y = yy - center_y

    # Rotate coordinates
    cos_t = math.cos(rotation_radians)
    sin_t = math.sin(rotation_radians)
    x_rot = cos_t * x + sin_t * y
    y_rot = -sin_t * x + cos_t * y

    # Standard ellipse equation
    mask: np.ndarray = ((x_rot ** 2) / (semi_major ** 2) + (y_rot ** 2) / (semi_minor ** 2)) <= 1.0
    return mask


def _find_spd_axes_across_all(subject_paths: list[str],
                                   subjects_and_activities_to_skip: dict[int, set[str]] | None=None,
                                   subjects_and_activities_to_process: dict[int, set[str]] | None=None,
                                   projection_types: Iterable[Literal["virtuallyFoveated", "justProjection"]] = set(["virtuallyFoveated", "justProjection"]), 
                                   verbose: bool=False
                                 ) -> None:
    # Initialize min max per type of graph
    """Internal helper to find spd axes across all.

    Args:
        subjects_and_activities_to_process: Subject IDs mapped to activity sets;
            None uses get_subject_ids() and get_activity_names(). Empty selects none.
        subjects_and_activities_to_skip: Subject/activity pairs to exclude;
            None skips nothing. Overlapping pairs warn and are excluded.
        subject_paths: Path-like input for subject paths.
        projection_types: Input value for projection types.
        verbose: Input value for verbose.

    Returns:
        Return value produced by find spd axes across all.
    """

    subjects_and_activities_to_process = _get_desired_subjects_and_activities(
        subjects_and_activities_to_process, subjects_and_activities_to_skip
    )

    subject_paths = sorted((path for subject in subjects_and_activities_to_process for path in subject_paths if _extract_num_from_id(os.path.basename(path)) == subject), key=lambda path: _extract_num_from_id(os.path.basename(path)))
    # Here, we keep one set of bounds for every selected subject and activity.
    # Each graph stores [minimum, maximum] plus the source file for each bound.
    # Starting at [+inf, -inf] lets the first usable graph set both values.
    min_maxes: dict[str, list[float]] = {"exponentMap": {"bounds": [float("inf"), float("-inf")], "src": ["", ""]},
        "varianceMap": {"bounds": [float("inf"), float("-inf")], "src": ["", ""]},
        "spdByRegion": {"bounds": [float("inf"), float("-inf")], "src": ["", ""]},
        "frq": {"bounds": [float("inf"), float("-inf")], "src": ["", ""]}
    }
    

    # Make an ellipse mask to only get the nanmin from certain
    # region we will later plot in MATLAB
    ellipse_mask: np.ndarray = _generate_ellipse_mask( height=480,
                                                       width=480,
                                                       center_x=240.0,
                                                       center_y=240.0,
                                                       ellipse_area=120000.0,
                                                       aspect_ratio=0.75,
                                                       rotation_radians=0.0
                                                    )
    

    # Now, let's iterate over all the subject paths
    subject_iterator: Iterable = range(len(subject_paths)) if verbose is False else tqdm(range(len(subject_paths)), desc="Processing Subjects", leave=False)
    for subject_num in subject_iterator:
        # Retrieve the subject path and subject name
        subject_path: str = subject_paths[subject_num]
        subject_id: str = os.path.basename(subject_path)
        subject_id_number: int = int(re.search("\d+", subject_id).group())

        # Iterate over the activities for this subject
        activites_paths: list[str] = [os.path.join(subject_path, activity)
            for activity in natsorted(subjects_and_activities_to_process[_extract_num_from_id(os.path.basename(subject_path))])
            if os.path.isdir(os.path.join(subject_path, activity))]
        activities_iterator: Iterable = range(len(activites_paths)) if verbose is False else tqdm(range(len(activites_paths)), desc="Processing Activities", leave=False)
        for activity_num in activities_iterator:
            # Retrieve the activity path and activity name
            activity_path: str = activites_paths[activity_num]
            activity_name: str = os.path.basename(activity_path)


            # Iterate over the projection types
            for projection_type in projection_types:
                # load the SPD results from this activity
                spd_results_filepath: str = os.path.join(activity_path, f"{subject_id}_{activity_name}_{projection_type}_SPDResults.mat")
                assert os.path.exists(spd_results_filepath), f"SPD Results path does not exist: {spd_results_filepath}"
                spd_results: object = scipy.io.loadmat(spd_results_filepath)['activityData'][0, 0][activity_name]

                # Extract the per graph info
                for graph_type in min_maxes.keys():
                    # The [0, 0] indexing unwraps the loaded MATLAB struct fields.
                    # We reverse the exponent sign to match the figures' convention.
                    graph_info: np.ndarray = ( spd_results[graph_type][0, 0].astype(np.float64) ) * (1 if graph_type != "exponentMap" else -1) # Exponents are plotted in - space

                    # NaN out completely BLACK pixels
                    graph_info[graph_info == 0] = np.nan

                    # In the maps specifically, just care about the eye ellipse
                    if("map" in graph_type.lower()):
                        graph_info[~ellipse_mask] = np.nan

                    if(np.all(np.isnan(graph_info))):
                        warnings.warn(f"All nans in target region for: {subject_id_number} | {activity_name} | {projection_type} | {graph_type}")
                        continue

                    # Find the min and max of this graph info
                    # For maps, use the 15th percentile as the lower display limit so a
                    # few very low pixels do not determine the entire color scale.
                    # For the frequency/power curves, keep the actual non-NaN minimum.
                    # The upper limit is the non-NaN maximum in both cases.
                    graph_min: float = np.nanpercentile(graph_info, 15) if "map" in graph_type.lower() else np.nanmin(graph_info)
                    graph_max: float = np.nanmax(graph_info)

                    # Compare to the global min/max and update if needed
                    global_min, global_max = min_maxes[graph_type]["bounds"]
                    if(graph_min < global_min):
                        min_maxes[graph_type]["bounds"][0] = graph_min
                        min_maxes[graph_type]["src"][0] = spd_results_filepath
                    if(graph_max > global_max):
                        min_maxes[graph_type]["bounds"][1] = graph_max
                        min_maxes[graph_type]["src"][1] = spd_results_filepath

    # convert min maxes to np.ndarray
    for graph_type in min_maxes:
        min_maxes[graph_type]["bounds"] = np.array( min_maxes[graph_type]["bounds"], dtype=np.float64)

        # The max of the frq should be 60. We hardcoded this value for the plots before VSS 2026
        if(graph_type == "frq"):
            min_maxes[graph_type]["bounds"][-1] = max(min_maxes[graph_type]["bounds"][-1], 60)

        # The min of the SPD by Region Y should be 0.000009. This is hardcoded for the plots before VSS 2026
        if(graph_type == "spdByRegion"):
            min_maxes[graph_type]["bounds"][0] = max(min_maxes[graph_type]["bounds"][0], 0.000009)


    return min_maxes


def _find_spd_axes_per_subject(subject_paths: list[str],
                                   subjects_and_activities_to_skip: dict[int, set[str]] | None=None,
                                   subjects_and_activities_to_process: dict[int, set[str]] | None=None,
                                   projection_types: Iterable[Literal["virtuallyFoveated", "justProjection"]] = set(["virtuallyFoveated", "justProjection"]),
                                   verbose: bool=False
                              ) -> None:
    
    # Initialize min max per type of graph
    """Internal helper to find spd axes per subject.

    Args:
        subjects_and_activities_to_process: Subject IDs mapped to activity sets;
            None uses get_subject_ids() and get_activity_names(). Empty selects none.
        subjects_and_activities_to_skip: Subject/activity pairs to exclude;
            None skips nothing. Overlapping pairs warn and are excluded.
        subject_paths: Path-like input for subject paths.
        projection_types: Input value for projection types.
        verbose: Input value for verbose.

    Returns:
        Return value produced by find spd axes per subject.
    """

    subjects_and_activities_to_process = _get_desired_subjects_and_activities(
        subjects_and_activities_to_process, subjects_and_activities_to_skip
    )

    subject_paths = sorted((path for subject in subjects_and_activities_to_process for path in subject_paths if _extract_num_from_id(os.path.basename(path)) == subject), key=lambda path: _extract_num_from_id(os.path.basename(path)))
    # Here, each subject gets a separate set of graph bounds. We combine that
    # subject's selected activities and projection types, without mixing in
    # other subjects. The source path records which file supplied each bound.
    min_maxes: dict[int, list[float]] = {}

    # Make an ellipse mask to only get the nanmin from certain
    # region we will later plot in MATLAB
    ellipse_mask: np.ndarray = _generate_ellipse_mask( height=480,
                                                       width=480,
                                                       center_x=240.0,
                                                       center_y=240.0,
                                                       ellipse_area=120000.0,
                                                       aspect_ratio=0.75,
                                                       rotation_radians=0.0
                                                    )


    # Now, let's iterate over all the subject paths
    subject_iterator: Iterable = range(len(subject_paths)) if verbose is False else tqdm(range(len(subject_paths)), desc="Processing Subjects", leave=False)
    for subject_num in subject_iterator:
        # Retrieve the subject path and subject name
        subject_path: str = subject_paths[subject_num]
        subject_id: str = os.path.basename(subject_path)
        subject_id_number: int = int(re.search("\d+", subject_id).group())

        # Insert this subject into the min-maxes dict
        min_maxes[subject_id_number] = {"exponentMap": {"bounds": [float("inf"), float("-inf")], "src": ["", ""]},
                                        "varianceMap": {"bounds": [float("inf"), float("-inf")], "src": ["", ""]},
                                        "spdByRegion": {"bounds": [float("inf"), float("-inf")], "src": ["", ""]},
                                        "frq": {"bounds": [float("inf"), float("-inf")], "src": ["", ""]}
                                       }

        # Iterate over the activities for this subject
        activites_paths: list[str] = [os.path.join(subject_path, activity)
            for activity in natsorted(subjects_and_activities_to_process[_extract_num_from_id(os.path.basename(subject_path))])
            if os.path.isdir(os.path.join(subject_path, activity))]
        activities_iterator: Iterable = range(len(activites_paths)) if verbose is False else tqdm(range(len(activites_paths)), desc="Processing Activities", leave=False)
        for activity_num in activities_iterator:
            # Retrieve the activity path and activity name
            activity_path: str = activites_paths[activity_num]
            activity_name: str = os.path.basename(activity_path)


            # Iterate over the projection types
            for projection_type in projection_types:
                # load the SPD results from this activity
                spd_results_filepath: str = os.path.join(activity_path, f"{subject_id}_{activity_name}_{projection_type}_SPDResults.mat")
                assert os.path.exists(spd_results_filepath), f"SPD Results path does not exist: {spd_results_filepath}"
                spd_results: object = scipy.io.loadmat(spd_results_filepath)['activityData'][0, 0][activity_name]

                # Extract the per graph info
                for graph_type in min_maxes[subject_id_number]:
                    # The [0, 0] indexing unwraps the loaded MATLAB struct fields.
                    # We reverse the exponent sign to match the figures' convention.
                    graph_info: np.ndarray = (spd_results[graph_type][0, 0].astype(np.float64)) * (1 if graph_type != "exponentMap" else -1) # Exponents are plotted in - space
                    
                    # NaN out completely BLACK pixels
                    graph_info[graph_info == 0] = np.nan

                    # In the maps specifically, just care about the eye ellipse
                    if("map" in graph_type.lower()):
                        graph_info[~ellipse_mask] = np.nan

                    if(np.all(np.isnan(graph_info))):
                        warnings.warn(f"All nans in target region for: {subject_id_number} | {activity_name} | {projection_type} | {graph_type}")
                        continue


                    # Find the min and max of this graph info
                    # For maps, use the 15th percentile as the lower display limit so a
                    # few very low pixels do not determine the entire color scale.
                    # For the frequency/power curves, keep the actual non-NaN minimum.
                    # The upper limit is the non-NaN maximum in both cases.
                    graph_min: float = np.nanpercentile(graph_info, 15) if "map" in graph_type.lower() else np.nanmin(graph_info)
                    graph_max: float = np.nanmax(graph_info)

                    # Compare to the global min/max and update if needed
                    global_min, global_max = min_maxes[subject_id_number][graph_type]["bounds"]
                    if(graph_min < global_min):
                        min_maxes[subject_id_number][graph_type]["bounds"][0] = graph_min
                        min_maxes[subject_id_number][graph_type]["src"][0] = spd_results_filepath
                    if(graph_max > global_max):
                        min_maxes[subject_id_number][graph_type]["bounds"][1] = graph_max
                        min_maxes[subject_id_number][graph_type]["src"][1] = spd_results_filepath
                   
    # convert min maxes to np.ndarray
    for subject_id_number in sorted(min_maxes):
        for graph_type in min_maxes[subject_id_number]:
            min_maxes[subject_id_number][graph_type]["bounds"] = np.array( min_maxes[subject_id_number][graph_type]["bounds"], dtype=np.float64)

            # The max of the frq should be 60
            if(graph_type == "frq"):
                min_maxes[subject_id_number][graph_type]["bounds"][-1] = max(min_maxes[subject_id_number][graph_type]["bounds"][-1], 60)

    return min_maxes


def _find_spd_axes_per_activity(subject_paths: list[str],
                                activities_list: list[str],
                                subjects_and_activities_to_skip: dict[int, set[str]] | None=None,
                                subjects_and_activities_to_process: dict[int, set[str]] | None=None,
                                projection_types: Iterable[Literal["virtuallyFoveated", "justProjection"]] = set(["virtuallyFoveated", "justProjection"]),
                                verbose: bool=False 
                              ) -> None:

    # Initialize min max per type of graph
    """Internal helper to find spd axes per activity.

    Args:
        subjects_and_activities_to_process: Subject IDs mapped to activity sets;
            None uses get_subject_ids() and get_activity_names(). Empty selects none.
        subjects_and_activities_to_skip: Subject/activity pairs to exclude;
            None skips nothing. Overlapping pairs warn and are excluded.
        subject_paths: Path-like input for subject paths.
        activities_list: Input value for activities list.
        projection_types: Input value for projection types.
        verbose: Input value for verbose.

    Returns:
        Return value produced by find spd axes per activity.
    """

    subjects_and_activities_to_process = _get_desired_subjects_and_activities(
        subjects_and_activities_to_process, subjects_and_activities_to_skip
    )

    subject_paths = sorted((path for subject in subjects_and_activities_to_process for path in subject_paths if _extract_num_from_id(os.path.basename(path)) == subject), key=lambda path: _extract_num_from_id(os.path.basename(path)))
    # Here, each activity gets a separate set of graph bounds. We combine
    # subjects within that activity, then move on to the next activity.
    # This lets figures for the same activity share scales across subjects.
    min_maxes: dict[str, list[float]] = {}

    # Make an ellipse mask to only get the nanmin from certain
    # region we will later plot in MATLAB
    ellipse_mask: np.ndarray = _generate_ellipse_mask( height=480,
                                                       width=480,
                                                       center_x=240.0,
                                                       center_y=240.0,
                                                       ellipse_area=120000.0,
                                                       aspect_ratio=0.75,
                                                       rotation_radians=0.0
                                                    )

    # First, let's go over all of the activities
    activities_iterator: Iterable = range(len(activities_list)) if verbose is False else tqdm(range(len(activities_list)), desc="Processing Activities", leave=False)
    for activity_num in activities_iterator:
        # Retrieve the activity path and activity name
        activity_name: str = activities_list[activity_num]
        if(activity_name not in set().union(*subjects_and_activities_to_process.values())):
            continue
        
        # Insert this subject into the min-maxes dict
        min_maxes[activity_name] = {"exponentMap": {"bounds": [float("inf"), float("-inf")], "src": ["", ""]},
                                        "varianceMap": {"bounds": [float("inf"), float("-inf")], "src": ["", ""]},
                                        "spdByRegion": {"bounds": [float("inf"), float("-inf")], "src": ["", ""]},
                                        "frq": {"bounds": [float("inf"), float("-inf")], "src": ["", ""]}
                                       }


        # Now, let's iterate over all the subject paths
        subject_iterator: Iterable = range(len(subject_paths)) if verbose is False else tqdm(range(len(subject_paths)), desc="Processing Subjects", leave=False)
        for subject_num in subject_iterator:
            # Retrieve the subject path and subject name
            subject_path: str = subject_paths[subject_num]
            subject_id: str = os.path.basename(subject_path)
            subject_id_number: int = int(re.search("\d+", subject_id).group())

            # Skip unwanted subjects
            if(activity_name not in subjects_and_activities_to_process.get(subject_id_number, set())):
                continue 
            
            # Construct the path to this subject's activity
            activity_path: str = os.path.join(subject_path, activity_name)
            assert os.path.exists(activity_path), f"Problem with: {activity_path}"

            # Iterate over the projection types
            for projection_type in projection_types:
                # load the SPD results from this activity
                spd_results_filepath: str = os.path.join(activity_path, f"{subject_id}_{activity_name}_{projection_type}_SPDResults.mat")
                assert os.path.exists(spd_results_filepath), f"SPD Results path does not exist: {spd_results_filepath}"
                spd_results: object = scipy.io.loadmat(spd_results_filepath)['activityData'][0, 0][activity_name]

                # Extract the per graph info
                for graph_type in min_maxes[activity_name]:
                    # The [0, 0] indexing unwraps the loaded MATLAB struct fields.
                    # We reverse the exponent sign to match the figures' convention.
                    graph_info: np.ndarray = (spd_results[graph_type][0, 0].astype(np.float64) ) * (1 if graph_type != "exponentMap" else -1 )# Exponents are plotted in negative space

                    # NaN out completely BLACK pixels
                    graph_info[graph_info == 0] = np.nan

                    # In the maps specifically, just care about the eye ellipse
                    if("map" in graph_type.lower()):
                        graph_info[~ellipse_mask] = np.nan

                    if(np.all(np.isnan(graph_info))):
                        warnings.warn(f"All nans in target region for: {subject_id_number} | {activity_name} | {projection_type} | {graph_type}")
                        continue

                    # Find the min and max of this graph info
                    # For maps, use the 15th percentile as the lower display limit so a
                    # few very low pixels do not determine the entire color scale.
                    # For the frequency/power curves, keep the actual non-NaN minimum.
                    # The upper limit is the non-NaN maximum in both cases.
                    graph_min: float = np.nanpercentile(graph_info, 15) if "map" in graph_type.lower() else np.nanmin(graph_info)
                    graph_max: float = np.nanmax(graph_info)

                    # Compare to the global min/max and update if needed
                    global_min, global_max = min_maxes[activity_name][graph_type]["bounds"]
                    if(graph_min < global_min):
                        min_maxes[activity_name][graph_type]["bounds"][0] = graph_min
                        min_maxes[activity_name][graph_type]["src"][0] = spd_results_filepath
                    if(graph_max > global_max):
                        min_maxes[activity_name][graph_type]["bounds"][1] = graph_max
                        min_maxes[activity_name][graph_type]["src"][1] = spd_results_filepath
                    
                    assert min_maxes[activity_name][graph_type]["bounds"][0] <= min_maxes[activity_name][graph_type]["bounds"][1]
    
        for graph_type in min_maxes[activity_name]:
                min_maxes[activity_name][graph_type]["bounds"] = np.array( min_maxes[activity_name][graph_type]["bounds"], dtype=np.float64)

                # The max of the frq should be 60
                if(graph_type == "frq"):
                    min_maxes[activity_name][graph_type]["bounds"][-1] = max(min_maxes[activity_name][graph_type]["bounds"][-1], 60)


    return min_maxes


def generate_spds_across_subject(src_dir: str="/Users/zacharykelly/Aguirre-Brainard Lab Dropbox/Zachary Kelly/FLIC_analysis/lightLogger/NEWscriptedIndoorOutdoorVideos2026", 
                                 dst_dir: str="/Users/zacharykelly/Aguirre-Brainard Lab Dropbox/Zachary Kelly/FLIC_analysis/lightLogger/NEWscriptedIndoorOutdoorVideos2026",
                                 overwrite_existing: bool=False,
                                 subjects_and_activities_to_skip: dict[int, set[str]] | None=None,
                                 subjects_and_activities_to_process: dict[int, set[str]] | None=None,
                                 projection_types: Iterable[Literal["virtuallyFoveated", "justProjection"]] = ["virtuallyFoveated", "justProjection"], 
                                 projection_types_for_bounds_calculations:  Iterable[Literal["virtuallyFoveated", "justProjection"]] = ["virtuallyFoveated", "justProjection"],
                                 common_axes: bool=False, 
                                 combine_figures: bool=False, 
                                 color_mode: Literal["L+M+S", "L-M", "GRAY"] = "L+M+S",
                                 verbose: bool=False
                                ) -> None:
    """Generate spds across subject.

    Args:
        subjects_and_activities_to_process: Subject IDs mapped to activity sets;
            None uses get_subject_ids() and get_activity_names(). Empty selects none.
        subjects_and_activities_to_skip: Subject/activity pairs to exclude;
            None skips nothing. Overlapping pairs warn and are excluded.
        src_dir: Path-like input for src dir.
        dst_dir: Path-like input for dst dir.
        overwrite_existing: Input value for overwrite existing.
        projection_types: Input value for projection types.
        projection_types_for_bounds_calculations: Input value for projection types for bounds calculations.
        common_axes: Input value for common axes.
        combine_figures: Input value for combine figures.
        color_mode: Input value for color mode.
        verbose: Input value for verbose.

    Returns:
        Return value produced by generate spds across subject.
    """

    subjects_and_activities_to_process = _get_desired_subjects_and_activities(
        subjects_and_activities_to_process, subjects_and_activities_to_skip
    )

    # Check that the top-level directories actually exist
    if(not os.path.exists(src_dir)):
        raise FileNotFoundError(f'Source dir path: {src_dir} does not exist')

    if(not os.path.isdir(src_dir)):
        raise NotADirectoryError(f"Expected a directory: {src_dir}")

    if(not os.path.exists(dst_dir)):
        raise FileNotFoundError(f'Destination dir path: {dst_dir} does not exist')

    if(not os.path.isdir(dst_dir)):
        raise NotADirectoryError(f"Expected a directory: {dst_dir}")
    # Now, we will combine subjects while keeping activities separate.
    # For each activity, we gather the contributing subject IDs and let MATLAB
    # process the existing SPD results. The older output convention here is
    # acrossSubjects, which differs from generate_mean_spds' acrossSubject.
    import matlab.engine

    # Initialize the MATLAB engine to utilize the MATLAB function we have developed for this purpose
    eng: object = matlab.engine.start_matlab()  
    eng.pyenv('Version', '~/Documents/MATLAB/projects/lightLoggerAnalysis/analysis_env/bin/python', nargout=0)
    eng.tbUseProject('lightLoggerAnalysis', nargout=0)
    

    # First, let's find all of the subjects in this experiment
    subject_paths: list[str] = natsorted([os.path.join(src_dir, color_mode, subject_name) 
                                          for subject_name in os.listdir(os.path.join(src_dir, color_mode)) 
                                          if (re.fullmatch(r"FLIC_\d+", subject_name) 
                                              and os.path.isdir(os.path.join(src_dir, color_mode, subject_name))
                                              and _extract_num_from_id(subject_name) in subjects_and_activities_to_process
                                          )
                                         ]
                                        )

    assert len(subject_paths) > 0, f"No subject directories found in: {src_dir}" 

    # First, let's get all of the activities  we will go over
    activities_list: list[str] = sorted(  set([filename
                                        for subject_path in subject_paths
                                        for filename in subjects_and_activities_to_process[_extract_num_from_id(os.path.basename(subject_path))]
                                        if os.path.isdir(os.path.join(subject_path, filename))
                                              ]
                                            )
                                        )


    # Define the axes limits (by default just automatically calculated, false)
    # or find the axes limits per activity for all graph types
    default_axes_min_maxes: dict[str, bool | list[float]] = {"exponentMap": False,
                                                         "varianceMap": False,
                                                         "spdByRegion": False,
                                                         "frq": False
                                                        }
    if(common_axes is True):
        # We want ONLY FRQ and SpdByRegion from over all subjects and all axes
        all_axes_min_maxes_across_all: dict = _find_spd_axes_across_all(subject_paths=subject_paths,
                                                                        subjects_and_activities_to_process=subjects_and_activities_to_process,
                                                                        subjects_and_activities_to_skip=subjects_and_activities_to_skip,
                                                                        verbose=False, 
                                                                        projection_types=projection_types_for_bounds_calculations
                                                                      )


        all_axes_min_maxes_per_activity: dict = _find_spd_axes_per_activity(subject_paths=subject_paths,
                                                        activities_list=activities_list, 
                                                        subjects_and_activities_to_process=subjects_and_activities_to_process,
                                                        subjects_and_activities_to_skip=subjects_and_activities_to_skip,
                                                        projection_types=projection_types_for_bounds_calculations,
                                                        verbose=False
                                                        )
        # Loglog  plots cannot have x or y <= 0
        # so fix that here
        for activity_name in activities_list:
            all_axes_min_maxes_per_activity[activity_name]["frq"] = all_axes_min_maxes_across_all["frq"] 
            all_axes_min_maxes_per_activity[activity_name]["frq"]["bounds"][0] = max(all_axes_min_maxes_per_activity[activity_name]["frq"]["bounds"][0], 10e-9)
            all_axes_min_maxes_per_activity[activity_name]["spdByRegion"] = all_axes_min_maxes_across_all["spdByRegion"]
            all_axes_min_maxes_per_activity[activity_name]["spdByRegion"]["bounds"][0] = max(all_axes_min_maxes_per_activity[activity_name]["spdByRegion"]["bounds"][0], 10e-9)

            # Make all of them numpy arrays for easy matlab conversion too
            for field in all_axes_min_maxes_per_activity[activity_name]:
                all_axes_min_maxes_per_activity[activity_name][field]["bounds"] = np.array(all_axes_min_maxes_per_activity[activity_name][field]["bounds"])

    # First, let's go over all of the activities
    activities_iterator: Iterable = range(len(activities_list)) if verbose is False else tqdm(range(len(activities_list)), desc="Processing Activities", leave=False)
    for activity_num in activities_iterator:
        # Retrieve the activity path and activity name
        activity_name: str = activities_list[activity_num]
        if(activity_name not in set().union(*subjects_and_activities_to_process.values())):
            continue

        activities_paths: list[str] = []
        subject_id_numbers: list[int] = []
        for subject_path in subject_paths:
            # Gather the subject ID number and skip this subject if we desired to do so
            subject_id_number: int = int(re.search(r"\d+", os.path.basename(subject_path)).group()) 
            if(activity_name not in subjects_and_activities_to_process.get(subject_id_number, set())):
                continue     
            subject_activity_path: str = os.path.join(subject_path, activity_name)
            assert os.path.exists(subject_activity_path), f"Problem with: {subject_activity_path}"
            
            # Save the subject activity path and its ID number
            activities_paths.append(subject_activity_path)
            subject_id_numbers.append(subject_id_number)

        # If common axes is true, we will find the limits of the plots
        # across all subjects for this activity
        
        # Initialize min max per type of graph
        axes_min_maxes = default_axes_min_maxes if common_axes is False else all_axes_min_maxes_per_activity[activity_name]
        
        # Generate the output dir
        output_dir: str = os.path.join(dst_dir, color_mode, "acrossSubjects", activity_name)
        os.makedirs(output_dir, exist_ok=True)

        # iterate over desired projection types
        for projection_type in projection_types:
            # Call the MATLAB function to do the processing
            eng.processSPDsAcrossSubjects(os.path.join(src_dir, color_mode), 
                                          output_dir, 
                                          "subjects", subject_id_numbers,
                                          "activities", [activity_name],
                                          "verbose", False, 
                                          "save_figures", True, 
                                          "overwrite_existing", overwrite_existing, 
                                          "projection_type", projection_type,
                                          "exponent_clim", axes_min_maxes["exponentMap"]["bounds"],
                                          "variance_clim", axes_min_maxes["varianceMap"]["bounds"], 
                                          "spd_xlim", axes_min_maxes["frq"]["bounds"],
                                          "spd_ylim", axes_min_maxes["spdByRegion"]["bounds"], 
                                          "combine_figures", combine_figures,
                                          "n_participants", len(subject_paths),
                                          nargout=0
                                        )
    # Close the matlab engine
    eng.quit()

    return 

def generate_spds_across_groups(src_dir: str="/Users/zacharykelly/Aguirre-Brainard Lab Dropbox/Zachary Kelly/FLIC_analysis/lightLogger/NEWscriptedIndoorOutdoorVideos2026", 
                            dst_dir: str="/Users/zacharykelly/Aguirre-Brainard Lab Dropbox/Zachary Kelly/FLIC_analysis/lightLogger/NEWscriptedIndoorOutdoorVideos2026",
                            overwrite_existing: bool=False,
                            subjects_and_activities_to_skip: dict[int, set[str]] | None=None,
                            subjects_and_activities_to_process: dict[int, set[str]] | None=None,
                            projection_types: Iterable[Literal["virtuallyFoveated", "justProjection"]] = ["virtuallyFoveated", "justProjection"], 
                            projection_types_for_bounds_calculations:  Iterable[Literal["virtuallyFoveated", "justProjection"]] = ["virtuallyFoveated", "justProjection"],
                            common_axes: bool=False, 
                            combine_figures: bool=False, 
                            verbose: bool=False,
                            color_mode: Literal["L+M+S", "L-M", "GRAY"] = "L+M+S", 
                            groups: dict[str, dict[str, str | None]] = {"indoor": {"work": None, "chat": None, "walkIndoor": None}, 
                                                                    "outdoor": {"walkOutdoor": None, "walkBiopond": None, "sitBiopond": None}
                                                                    }
                        ) -> None:
    
    """Generate spds across groups.

    Args:
        subjects_and_activities_to_process: Subject IDs mapped to activity sets;
            None uses get_subject_ids() and get_activity_names(). Empty selects none.
        subjects_and_activities_to_skip: Subject/activity pairs to exclude;
            None skips nothing. Overlapping pairs warn and are excluded.
        src_dir: Path-like input for src dir.
        dst_dir: Path-like input for dst dir.
        overwrite_existing: Input value for overwrite existing.
        projection_types: Input value for projection types.
        projection_types_for_bounds_calculations: Input value for projection types for bounds calculations.
        common_axes: Input value for common axes.
        combine_figures: Input value for combine figures.
        verbose: Input value for verbose.
        color_mode: Input value for color mode.
        groups: Input value for groups.

    Returns:
        Return value produced by generate spds across groups.
    """

    subjects_and_activities_to_process = _get_desired_subjects_and_activities(
        subjects_and_activities_to_process, subjects_and_activities_to_skip
    )

    # Check that the top-level directories actually exist
    if(not os.path.exists(src_dir)):
        raise FileNotFoundError(f'Source dir path: {src_dir} does not exist')

    if(not os.path.isdir(src_dir)):
        raise NotADirectoryError(f"Expected a directory: {src_dir}")

    if(not os.path.exists(dst_dir)):
        raise FileNotFoundError(f'Destination dir path: {dst_dir} does not exist')

    if(not os.path.isdir(dst_dir)):
        raise NotADirectoryError(f"Expected a directory: {dst_dir}")
    # Here, we start from the already averaged acrossSubjects activity files.
    # For each group and projection type, MATLAB combines the group's activities.
    # This is a second averaging stage, after the across-subject results exist.
    import matlab.engine
    
    # Initialize the MATLAB engine to utilize the MATLAB function we have developed for this purpose
    eng: object = matlab.engine.start_matlab()  
    eng.pyenv('Version', '~/Documents/MATLAB/projects/lightLoggerAnalysis/analysis_env/bin/python', nargout=0)
    eng.tbUseProject('lightLoggerAnalysis', nargout=0)

    # Let's find the bounds across all subjects and activities
    # First, let's find all of the subjects in this experiment
    subject_paths: list[str] = natsorted([os.path.join(src_dir, color_mode, subject_name) 
                                          for subject_name in os.listdir(os.path.join(src_dir, color_mode) )
                                          if re.fullmatch(r"FLIC_\d+", subject_name) 
                                          and os.path.isdir(os.path.join(src_dir, color_mode, subject_name))
                                          if(_extract_num_from_id(subject_name) in subjects_and_activities_to_process)
                                         ]
                                        )
    assert len(subject_paths) > 0, f"No subject directories found in: {src_dir}" 

    min_max_across_all: dict = _find_spd_axes_across_all(subject_paths,
                                                         subjects_and_activities_to_skip=subjects_and_activities_to_skip,
                                                         subjects_and_activities_to_process=subjects_and_activities_to_process,
                                                         projection_types=projection_types_for_bounds_calculations, 
                                                         verbose=False
                                                        )
    projection_types = list(projection_types)
    projection_iterator: Iterable = range(len(projection_types)) if verbose is False else tqdm(range(len(projection_types)), desc="Processing projection types")
    for projection_num in projection_iterator:
        # Retrieve the projection type
        projection_type: str = projection_types[projection_num]

        # Then iterate over groups
        group_names: list[str] = list(groups.keys())
        group_iterator: Iterable = range(len(groups)) if verbose is False else tqdm(range(len(groups)), desc=f"Processing groups")

        for group_number in group_iterator:
            # Retrieve the group name
            group_name: str = group_names[group_number]

            # Find all the activities in the group
            group_activities: list[str] = groups[group_name] if (isinstance(groups[group_name], list) or isinstance(groups[group_name], tuple)) else list(groups[group_name].keys())

            group_activities = [activity for activity in group_activities
                                if activity in set().union(*subjects_and_activities_to_process.values())]

            # Make the output dir
            output_dir: str = os.path.join(dst_dir, color_mode, group_name)
            os.makedirs(output_dir, exist_ok=True)

            # Iterate over activities
            for activity in group_activities:
                if(activity not in set().union(*subjects_and_activities_to_process.values())):
                    continue 

                # Assert the activity and projection paths exist
                activity_path: str = os.path.join(src_dir, color_mode, "acrossSubjects", activity)
                assert os.path.exists(activity_path), f"Problem with: {activity_path}"

                # Construct projection path
                projection_path: str = os.path.join(activity_path, f"{activity}_{projection_type}_SPDResultsAcrossSubjects.mat")
                assert os.path.exists(projection_path), f"Problem with: {projection_path}"
     
            # Call the MATLAB plotting function
            eng.processSPDAcrossActivities(os.path.join(src_dir, color_mode, "acrossSubjects"), 
                                            output_dir, 
                                            "activities", group_activities,
                                            "verbose", False, 
                                            "save_figures", True, 
                                            "overwrite_existing", overwrite_existing, 
                                            "projection_type", projection_type,
                                            "exponent_clim", min_max_across_all["exponentMap"]["bounds"],
                                            "variance_clim", min_max_across_all["varianceMap"]["bounds"], 
                                            "spd_xlim", min_max_across_all["frq"]["bounds"],
                                            "spd_ylim", min_max_across_all["spdByRegion"]["bounds"], 
                                            "combine_figures", combine_figures,
                                            "n_participants", len(subject_paths), 
                                            nargout=0
                                            )



    # Close the matlab engine
    eng.quit() 

    return 



def generate_spds_across_all(src_dir: str="/Users/zacharykelly/Aguirre-Brainard Lab Dropbox/Zachary Kelly/FLIC_analysis/lightLogger/NEWscriptedIndoorOutdoorVideos2026", 
                            dst_dir: str="/Users/zacharykelly/Aguirre-Brainard Lab Dropbox/Zachary Kelly/FLIC_analysis/lightLogger/NEWscriptedIndoorOutdoorVideos2026",
                            
                            overwrite_existing: bool=False,
                            subjects_and_activities_to_skip: dict[int, set[str]] | None=None,
                            subjects_and_activities_to_process: dict[int, set[str]] | None=None,
                            projection_types: Iterable[Literal["virtuallyFoveated", "justProjection"]] = ["virtuallyFoveated", "justProjection"], 
                            projection_types_for_bounds_calculations:  Iterable[Literal["virtuallyFoveated", "justProjection"]] = ["virtuallyFoveated", "justProjection"],
                            common_axes: bool=False, 
                            combine_figures: bool=False, 
                            color_mode: Literal["L+M+S", "L-M", "GRAY"] = "L+M+S", 
                            verbose: bool=False
                          ) -> None:
    """Generate spds across all.

    Args:
        subjects_and_activities_to_process: Subject IDs mapped to activity sets;
            None uses get_subject_ids() and get_activity_names(). Empty selects none.
        subjects_and_activities_to_skip: Subject/activity pairs to exclude;
            None skips nothing. Overlapping pairs warn and are excluded.
        src_dir: Path-like input for src dir.
        dst_dir: Path-like input for dst dir.
        overwrite_existing: Input value for overwrite existing.
        projection_types: Input value for projection types.
        projection_types_for_bounds_calculations: Input value for projection types for bounds calculations.
        common_axes: Input value for common axes.
        combine_figures: Input value for combine figures.
        color_mode: Input value for color mode.
        verbose: Input value for verbose.

    Returns:
        Return value produced by generate spds across all.
    """

    subjects_and_activities_to_process = _get_desired_subjects_and_activities(
        subjects_and_activities_to_process, subjects_and_activities_to_skip
    )

    # Check that the top-level directories actually exist
    if(not os.path.exists(src_dir)):
        raise FileNotFoundError(f'Source dir path: {src_dir} does not exist')

    if(not os.path.isdir(src_dir)):
        raise NotADirectoryError(f"Expected a directory: {src_dir}")

    if(not os.path.exists(dst_dir)):
        raise FileNotFoundError(f'Destination dir path: {dst_dir} does not exist')

    if(not os.path.isdir(dst_dir)):
        raise NotADirectoryError(f"Expected a directory: {dst_dir}")
    # Here, we combine all selected activities from the acrossSubjects folder.
    # MATLAB receives those existing results and writes an acrossAll output
    # for each projection type. The raw videos are not needed for this stage.
    import matlab.engine
    
    # Initialize the MATLAB engine to utilize the MATLAB function we have developed for this purpose
    eng: object = matlab.engine.start_matlab()  
    eng.pyenv('Version', '~/Documents/MATLAB/projects/lightLoggerAnalysis/analysis_env/bin/python', nargout=0)
    eng.tbUseProject('lightLoggerAnalysis', nargout=0)

    # Let's find the bounds across all subjects and activities
    # First, let's find all of the subjects in this experiment
    subject_paths: list[str] = natsorted([os.path.join(src_dir, color_mode, subject_name) 
                                          for subject_name in os.listdir(os.path.join(src_dir, color_mode)) 
                                          if re.fullmatch(r"FLIC_\d+", subject_name) 
                                          and os.path.isdir(os.path.join(src_dir, color_mode, subject_name))
                                          if _extract_num_from_id(subject_name) in subjects_and_activities_to_process
                                         ]
                                        )
    assert len(subject_paths) > 0, f"No subject directories found in: {src_dir}" 

    min_max_across_all: dict = _find_spd_axes_across_all(subject_paths,
                                                         subjects_and_activities_to_skip=subjects_and_activities_to_skip,
                                                         subjects_and_activities_to_process=subjects_and_activities_to_process,
                                                         projection_types=projection_types_for_bounds_calculations, 
                                                         verbose=False
                                                        )

    
    # Next, we will find all of the valid activities we will average over
    activity_names: list[str] = [activity for activity in natsorted(set().union(*subjects_and_activities_to_process.values()))
                                 if os.path.isdir(os.path.join(src_dir, color_mode, "acrossSubjects", activity))
                                  ]
    
    # Make the output dir if it does not exist already
    output_dir: str = os.path.join(dst_dir, color_mode, "acrossAll")
    os.makedirs(output_dir, exist_ok=True)

    # Now, we will gather the path to the SPD
    for projection_type in projection_types:
        # Call the MATLAB plotting function
        eng.processSPDAcrossActivities(os.path.join(src_dir, color_mode, "acrossSubjects"), 
                                          output_dir, 
                                          "activities", activity_names,
                                          "verbose", False, 
                                          "save_figures", True, 
                                          "overwrite_existing", overwrite_existing, 
                                          "projection_type", projection_type,
                                          "exponent_clim", min_max_across_all["exponentMap"]["bounds"],
                                          "variance_clim", min_max_across_all["varianceMap"]["bounds"], 
                                          "spd_xlim", min_max_across_all["frq"]["bounds"],
                                          "spd_ylim", min_max_across_all["spdByRegion"]["bounds"], 
                                          "combine_figures", combine_figures,
                                          "n_participants", len(subject_paths), 
                                          nargout=0
                                        )
    
    # Close the MATLAB engine
    eng.quit() 

    return



def generate_mean_spds(src_dir: str="/Users/zacharykelly/Aguirre-Brainard Lab Dropbox/Zachary Kelly/FLIC_analysis/lightLogger/NEWscriptedIndoorOutdoorVideos2026", 
                       dst_dir: str="/Users/zacharykelly/Aguirre-Brainard Lab Dropbox/Zachary Kelly/FLIC_analysis/lightLogger/NEWscriptedIndoorOutdoorVideos2026", 
                       overwrite_existing: bool=False, 
                       verbose: bool=False, 
                       subjects_and_activities_to_skip: dict[int, set[str]] | None=None,
                       subjects_and_activities_to_process: dict[int, set[str]] | None=None,
                       projection_types_to_skip: Iterable[Literal["justProjection", "virtuallyFoveated"]]=set(), 
                       projection_types_to_process: Iterable[Literal["justProjection", "virtuallyFoveated"]]=set(), 
                       color_modes_to_skip: Iterable[Literal["a", "c_lm", "c_s"]]=set(), 
                       color_modes_to_process: Iterable[Literal["a", "c_lm", "c_s"]]=set(), 
                       dimension: Literal["subject", "activity", "activity_then_subject"] = "subject"
                    ) -> None:

    """Generate mean spds.

    Args:
        subjects_and_activities_to_process: Subject IDs mapped to activity sets;
            None uses get_subject_ids() and get_activity_names(). Empty selects none.
        subjects_and_activities_to_skip: Subject/activity pairs to exclude;
            None skips nothing. Overlapping pairs warn and are excluded.
        src_dir: Path-like input for src dir.
        dst_dir: Path-like input for dst dir.
        overwrite_existing: Input value for overwrite existing.
        verbose: Input value for verbose.
        projection_types_to_skip: Input value for projection types to skip.
        projection_types_to_process: Input value for projection types to process.
        color_modes_to_skip: Input value for color modes to skip.
        color_modes_to_process: Input value for color modes to process.
        dimension: Input value for dimension.

    Returns:
        Return value produced by generate mean spds.
    """

    subjects_and_activities_to_process = _get_desired_subjects_and_activities(
        subjects_and_activities_to_process, subjects_and_activities_to_skip
    )

    # Check that the top-level directories actually exist
    if(not os.path.exists(src_dir)):
        raise FileNotFoundError(f'Source dir path: {src_dir} does not exist')

    if(not os.path.isdir(src_dir)):
        raise NotADirectoryError(f"Expected a directory: {src_dir}")

    if(not os.path.exists(dst_dir)):
        raise FileNotFoundError(f'Destination dir path: {dst_dir} does not exist')

    if(not os.path.isdir(dst_dir)):
        raise NotADirectoryError(f"Expected a directory: {dst_dir}")
    # First, let's gather the existing SPD paths, keeping color modes separate.
    # The dimension selects which level we collapse: subject gives one mean
    # per activity, and activity gives one mean per subject. The combined
    # activity_then_subject branch below is still unfinished and raises an error.
    import matlab.engine
    
    # Initialize the MATLAB engine to utilize the MATLAB function we have developed for this purpose
    eng: object = matlab.engine.start_matlab()  
    eng.pyenv('Version', '~/Documents/MATLAB/projects/lightLoggerAnalysis/analysis_env/bin/python', nargout=0)
    eng.tbUseProject('lightLoggerAnalysis', nargout=0)


    # First, let's load the paths to the SPDs that we want
    # returns a dict in the form:

    # color_mode, subject, activity, projection_type
    spd_paths: dict = {}
    for subject, activities in subjects_and_activities_to_process.items():
        subject_spds = spd_util.load_spds(
            src_dir, subjects_to_process={subject}, activities_to_process=activities,
            color_modes_to_skip=color_modes_to_skip,
            color_modes_to_process=color_modes_to_process,
            projection_types_to_skip=projection_types_to_skip,
            projection_types_to_process=projection_types_to_process,
            paths_only=True,
        )
        for color_mode, subjects in subject_spds.items():
            spd_paths.setdefault(color_mode, {}).update(subjects)
    color_modes: list = list(spd_paths.keys())
    
    # Now, let's iterate over the color modes we will process
    color_mode_iterator: Iterable = range(len(color_modes)) if verbose is False else tqdm(range(len(color_modes)), desc="Processing color modes")
    for color_mode_num in color_mode_iterator:
        # Retrieve the current color mode and its field in the dictionary
        color_mode: Literal["a", "c_lm", "c_s"] = color_modes[color_mode_num]
        color_mode_dict: dict = spd_paths[color_mode]

        # Next, let's determine the dimensions we want to mean over

        # Mean over all the subjects for a given activity
        if(dimension == "subject"):
            # If we want to mean on the subject dimension,
            # that means for each activity, there should be one "subject"
            # per activity in the end

            # First, let's gather the activities
            subjects: list[str] = sorted(color_mode_dict, key=_extract_num_from_id)

            activities: list[str] = sorted({activity for subject in subjects for activity in color_mode_dict[subject]})
            activities_iterator: Iterable = range(len(activities)) if verbose is False else tqdm(range(len(activities)), desc="Meaning across subjects dimension", leave=False)
            for activity_num in activities_iterator:
                # Retrieve the activity name
                activity: str = activities[activity_num]

                # Assemble a list of the form [ {projection_types: paths} ] for all the subjects of this activity
                # Each list entry is one subject's projection-to-file mapping.
                # MATLAB can therefore average corresponding projections separately.
                subjects_flattened: list[dict] = [color_mode_dict[subject][activity] for subject in subjects
                                                  if activity in color_mode_dict[subject]]

                # Generate the output path
                output_path: str = os.path.join(dst_dir, color_mode, "acrossSubject", activity, "meanSPDs.mat")
                if(os.path.exists(output_path) and overwrite_existing is False):
                    continue 
                os.makedirs(os.path.dirname(output_path), exist_ok=True)

                # Pass to MATLAB to calculate the mean
                eng.meanSPDs(subjects_flattened, "output_path", output_path)
        
        # Mean over all the activities for a given subject
        elif(dimension == "activity"):
            # If we want to mean over the activity dimension,
            # that means that each subject should have a single "activity" in the end

            # Let's iterate over the subjects
            subjects: list[str] = sorted(color_mode_dict, key=_extract_num_from_id) 
            subject_iterator: Iterable = range(len(subjects)) if verbose is False else tqdm(range(len(subjects)), desc='Meaning across activity dimension', leave=False)
            for subject_num in subject_iterator:
                # Retrieve the subject name
                subject: str = subjects[subject_num]
                    
                # Mean across activities here and get a single SPD back
                subject_dict: dict = color_mode_dict[subject]
                activities: list[str] = list(subject_dict.keys())

                # Assemble a list of the form [ {projection_types: paths} ] for all the activities of this subject
                activities_flattened: list[dict] = [ subject_dict[activity] for activity in activities ] 
                
                # Generate the output path
                output_path: str = os.path.join(dst_dir, color_mode, "acrossActivity", subject, "meanSPDs.mat")
                if(os.path.exists(output_path) and overwrite_existing is False):
                    continue 
                os.makedirs(os.path.dirname(output_path), exist_ok=True)

                # Pass to MATLAB to calculate the mean
                eng.meanSPDs(activities_flattened, "output_path", output_path)

        # Mean over all subjects and all activities
        elif(dimension == "activity_then_subject"):
            # If we want to mean over all, that means we
            # end up with 1 SPD for this color mode
            # First, let's gather the activities
            subjects: list[str] = sorted(color_mode_dict, key=_extract_num_from_id)
            activities: list[str] = sorted({activity for subject in subjects for activity in color_mode_dict[subject]})
            
            # First, average all activities for a given subject
            #generate_mean_spds(src_dir=src_dir,
            #                   dst_dir=,
            #                   )


            
            # Then average these averages. This is the STD that we care about.
            
            
            # Remove the temp dirs used along the way
            
            
            
            raise NotImplementedError()


        # Otherwise, unsupported mode that we should never reach
        else:
            raise RuntimeError(f"Unsupported mean dimension: {dimension}")


    # TODO: include standard deviation of the best fit lines


    # Close the MATLAB engine now that we are done
    eng.quit()


    return 



def combine_spds(src_dir: str="/Users/zacharykelly/Aguirre-Brainard Lab Dropbox/Zachary Kelly/FLIC_analysis/lightLogger/NEWscriptedIndoorOutdoorVideos2026", 
                 dst_dir: str="/Users/zacharykelly/Aguirre-Brainard Lab Dropbox/Zachary Kelly/FLIC_analysis/lightLogger/NEWscriptedIndoorOutdoorVideos2026", 
                 overwrite_existing: bool=False,
                 verbose: bool=False,  
                 subjects_and_activities_to_skip: dict[int, set[str]] | None=None,
                 subjects_and_activities_to_process: dict[int, set[str]] | None=None,
                 projection_types: Iterable[Literal["virtuallyFoveated", "justProjection"]] = ["virtuallyFoveated", "justProjection"],
                 color_modes_to_skip: Iterable[Literal["a", "c_lm", "c_s", "L-M", "L+M+S"]] = set(),
                 color_modes_to_process: Iterable[Literal["a", "c_lm", "c_s", "L-M", "L+M+S"]] = set()
                ) -> None:
    """
    Give an iterable of desired color modes
       and desired subjects/activites,
       generate a plot for each subject/activity
       with them all on it
    """

    subjects_and_activities_to_process = _get_desired_subjects_and_activities(
        subjects_and_activities_to_process, subjects_and_activities_to_skip
    )

    # Check that the top-level directories actually exist
    if(not os.path.exists(src_dir)):
        raise FileNotFoundError(f'Source dir path: {src_dir} does not exist')

    if(not os.path.isdir(src_dir)):
        raise NotADirectoryError(f"Expected a directory: {src_dir}")

    if(not os.path.exists(dst_dir)):
        raise FileNotFoundError(f'Destination dir path: {dst_dir} does not exist')

    if(not os.path.isdir(dst_dir)):
        raise NotADirectoryError(f"Expected a directory: {dst_dir}")
    # Here, we put multiple color modes into comparison figures. Before handing
    # anything to MATLAB, we require the selected modes to have matching subjects,
    # activities, and projection files. This prevents a comparison from silently
    # using different recordings for different color modes.
    import matlab.engine
    
    # Initialize the MATLAB engine to utilize the MATLAB function we have developed for this purpose
    eng: object = matlab.engine.start_matlab()  
    eng.pyenv('Version', '~/Documents/MATLAB/projects/lightLoggerAnalysis/analysis_env/bin/python', nargout=0)
    eng.tbUseProject('lightLoggerAnalysis', nargout=0)



    # First, let's get the desired color modes from the source directory
    # that we will combine
    color_mode_paths: list[str] = natsorted([
        os.path.join(src_dir, color_mode)
        for color_mode in os.listdir(src_dir)
        if not color_mode.startswith(".")
        and os.path.isdir(os.path.join(src_dir, color_mode))
        and (color_mode in color_modes_to_process if color_modes_to_process else color_mode not in color_modes_to_skip)
        and "#" not in color_mode
        and not color_mode.startswith("actigraphy")
    ]) 
    assert len(color_mode_paths) > 0, f"No colormode directories found in: {src_dir}" 
    color_modes_list: list[str] = [ os.path.basename(path) for path in color_mode_paths ]

    # Resolve the selected subjects in the first color mode.
    subject_ids: set[str] = set( subject_id
                                  for subject_id in os.listdir(color_mode_paths[0])
                                  if os.path.isdir(os.path.join(color_mode_paths[0], subject_id))
                                  if not subject_id.startswith(".")
                                  and subject_id.startswith("FLIC")
                                  and _extract_num_from_id(subject_id) in subjects_and_activities_to_process
                                 )
    assert {_extract_num_from_id(subject) for subject in subject_ids} == set(subjects_and_activities_to_process), "Requested subjects are missing"

    # Ending dictionary should be of form
    # {subject: {activity:
    #               {color_mode:
    #                           {projection_type: path}
    #                }
    #           }
    # }
    spds_to_process: dict = {}

    # Now we need to go through every color mode, subject. and activity and make sure they have the same
    # set of requested items
    for color_mode_path in color_mode_paths:
        # Extract the given color_mode
        color_mode: str = os.path.basename(color_mode_path)
        
        # Find the subjects of this color mode
        color_mode_subjects: set[str] = set( subject_id
                                               for subject_id in os.listdir(color_mode_path)
                                               if os.path.isdir(os.path.join(color_mode_path, subject_id))
                                               and subject_id.startswith("FLIC")
                                               and _extract_num_from_id(subject_id) in subjects_and_activities_to_process
                                            )

        # Assert that this is all of the same subjects we are supposed to process
        assert color_mode_subjects == subject_ids, f"Colormode: {color_mode} has subjects: {color_mode_subjects} but {subject_ids} were requested"

        # Now, per subject, we need to make sure it has all of the activities we want
        for subject_id in sorted(color_mode_subjects, key=_extract_num_from_id):
            # Create the path to this subject folder
            subject_path: str = os.path.join(color_mode_path, subject_id)
            assert os.path.exists(subject_path), f"Subject path: {subject_path} does not exist"

            # Each subject may request a different set of activities.
            subject_activities: set[str] = subjects_and_activities_to_process[_extract_num_from_id(subject_id)]

            # If this is all true, let's make sure we have the projection files we want to include
            # per activity
            for activity_name in subject_activities:
                # Construct the path to this activity
                activity_path: str = os.path.join(subject_path, activity_name)
                assert os.path.exists(activity_path), f"Activity path: {activity_path} does not exist"

                for projection_type in projection_types:
                    # Construct the path to this SPD file
                    spd_results_path: str = os.path.join(activity_path, f"{subject_id}_{activity_name}_{projection_type}_SPDResults.mat")
                    assert os.path.exists(spd_results_path), f"Path: {spd_results_path} does not exist when projection types: {projection_types} were requested"

                    # Build the dictionary that tracks these paths
                    
                    # If we have never seen this subject before,
                    # we need to build the entire dictionary structure
                    if(subject_id not in spds_to_process):
                        spds_to_process[subject_id] = {activity_name: 
                                                                {color_mode: 
                                                                        {projection_type: spd_results_path}
                                                                }
                                                       }

                    # Otherwise, let's see what we have seen before
                    else:
                        # If we have seen the subject but not the activity for this subject before
                        if(activity_name not in spds_to_process[subject_id]):
                            spds_to_process[subject_id][activity_name] = {color_mode: 
                                                                                {projection_type: spd_results_path}
                                                                        }

                        # Otherwise, let's see what we have seen before
                        else:
                            # Otherwise, if we have seen this subject_id and activity name but not this color mode before
                            if(color_mode not in spds_to_process[subject_id][activity_name]):
                                spds_to_process[subject_id][activity_name][color_mode] = { projection_type: spd_results_path }


                            # Otherwise, we simply have not seen this projection type before. Let's just add it to the dict
                            else:
                                spds_to_process[subject_id][activity_name][color_mode][projection_type] = spd_results_path

    # Save this information out to a temp file to feed into matlab
    temp_output_path: str = os.path.join(os.path.expanduser("~/Desktop"), 'temp_combining_spds.mat')
    # The temporary MAT file carries the nested PATH dictionary across
    # the Python/MATLAB boundary; MATLAB opens the referenced SPD files.
    scipy.io.savemat(temp_output_path, {"spds": spds_to_process})

    # Generate the real output path that we will tell MATLAB to output to
    output_path: str = os.path.join(dst_dir, '#'.join(color_modes_list))
    os.makedirs(output_path, exist_ok=True)

    # Call the MATLAB plotting function
    # to generate and output the plots
    eng.combineSPDs(temp_output_path, 
                    output_path, 
                    "overwrite_existing", overwrite_existing, 
                    "verbose", verbose,
                    nargout=0
                    )
    
    # Remove the temp file
    os.remove(temp_output_path)

    # Close the MATLAB engine
    eng.quit() 

    return


def plot_mean_spds(src_dir: str="/Users/zacharykelly/Aguirre-Brainard Lab Dropbox/Zachary Kelly/FLIC_analysis/lightLogger/NEWscriptedIndoorOutdoorVideos2026", 
                 dst_dir: str="/Users/zacharykelly/Aguirre-Brainard Lab Dropbox/Zachary Kelly/FLIC_analysis/lightLogger/NEWscriptedIndoorOutdoorVideos2026", 
                 overwrite_existing: bool=False,
                 verbose: bool=False,  
                 dimension: Literal["acrossActivityThenSubject", "acrossSubject", "acrossActivity"]="acrossActivity", 
                 subjects_and_activities_to_skip: dict[int, set[str]] | None=None,
                 subjects_and_activities_to_process: dict[int, set[str]] | None=None,
                 projection_types: Iterable[Literal["virtuallyFoveated", "justProjection"]] = ["virtuallyFoveated", "justProjection"],
                 color_modes_to_skip: Iterable[Literal["a", "c_lm", "c_s", "L-M", "L+M+S"]] = set(),
                 color_modes_to_process: Iterable[Literal["a", "c_lm", "c_s", "L-M", "L+M+S"]] = set()
                ) -> None:
    """Plot mean spds.

    Args:
        subjects_and_activities_to_process: Subject IDs mapped to activity sets;
            None uses get_subject_ids() and get_activity_names(). Empty selects none.
        subjects_and_activities_to_skip: Subject/activity pairs to exclude;
            None skips nothing. Overlapping pairs warn and are excluded.
        src_dir: Path-like input for src dir.
        dst_dir: Path-like input for dst dir.
        overwrite_existing: Input value for overwrite existing.
        verbose: Input value for verbose.
        dimension: Input value for dimension.
        projection_types: Input value for projection types.
        color_modes_to_skip: Input value for color modes to skip.
        color_modes_to_process: Input value for color modes to process.

    Returns:
        Return value produced by plot mean spds.
    """

    subjects_and_activities_to_process = _get_desired_subjects_and_activities(
        subjects_and_activities_to_process, subjects_and_activities_to_skip
    )

    # Check that the top-level directories actually exist
    if(not os.path.exists(src_dir)):
        raise FileNotFoundError(f'Source dir path: {src_dir} does not exist')

    if(not os.path.isdir(src_dir)):
        raise NotADirectoryError(f"Expected a directory: {src_dir}")

    if(not os.path.exists(dst_dir)):
        raise FileNotFoundError(f'Destination dir path: {dst_dir} does not exist')

    if(not os.path.isdir(dst_dir)):
        raise NotADirectoryError(f"Expected a directory: {dst_dir}")
    # Here, we plot means that generate_mean_spds has already saved.
    # Only acrossSubject is implemented below; the other named dimensions
    # raise NotImplementedError. The nested dictionary carries file paths
    # to MATLAB, where the actual figures are made.
    import matlab.engine

    # Initialize the MATLAB engine to utilize the MATLAB function we have developed for this purpose
    eng: object = matlab.engine.start_matlab()  
    eng.pyenv('Version', '~/Documents/MATLAB/projects/lightLoggerAnalysis/analysis_env/bin/python', nargout=0)
    eng.tbUseProject('lightLoggerAnalysis', nargout=0)

    # First, let's get the path to the valid color modes
    color_mode_paths: list[str] = [ os.path.join(src_dir, filename)
                                    for filename in natsorted(os.listdir(src_dir))
                                    if not filename.startswith("actigraphy")
                                    and not filename.startswith(".")
                                    and (filename in color_modes_to_process if color_modes_to_process else filename not in color_modes_to_skip)
                                  ]
    color_modes_list: list[str] = [os.path.basename(path) for path in color_mode_paths]


    # Let's initialize the plotting dict
    # This dict will be of the form
    # {color_mode:
    #               activity_name: avg_spd_path if acrossSubject
    #               subject_id: {activity_name: avg_spd_path} if acrossActivity
    #               TODO: what about acrossActivityThenSubject
    # }
    spds_to_process: dict = {}

    color_mode_iterator: Iterable = range(len(color_mode_paths)) if verbose is False else tqdm(range(len(color_mode_paths)), desc="Processing color modes")
    for color_mode_num in color_mode_iterator:
        # Retrieve the current color mode
        color_mode_path: str = color_mode_paths[color_mode_num]
        color_mode: str = os.path.basename(color_mode_path)
        spds_to_process[color_mode] = {}

        # Get the path to this dimension
        dimension_path: str = os.path.join(color_mode_path, dimension)
        assert os.path.exists(dimension_path), f"Path does not exist: {dimension_path}"

        # If the dimension is across activity,
        # that means that we have 1 average activity for each subject
        if(dimension == "acrossActivity"):
            raise NotImplementedError() 

            # Let's get the subjects in this dimension
            subject_paths: list[str] = [ os.path.join(dimension_path, filename)
                                        for filename in natsorted(os.listdir(dimension_path))
                                        if not filename.startswith(".")
                                        and os.path.isdir(os.path.join(dimension_path, filename))
                                        and _extract_num_from_id(filename) in subjects_and_activities_to_process
                                        ]
            
            # Iterate over these subjects and plot their results
            subject_iterator: Iterable = range(len(subject_paths)) if verbose is False else tqdm(range(len(subject_paths)))
            for subject_num in subject_iterator:
                # Retrieve the current subject
                subject_path: str = subject_paths[subject_num]
                subject_id: str = os.path.basename(subject_path)

                # Find the average SPD file here
                avg_spd_path: str = os.path.join(subject_path, f"meanSPDs.mat")
                assert os.path.exists(avg_spd_path), f"Path does not exist: {avg_spd_path}"

        
        # If dimension is across subject that means that
        # we have 1 subject for each activity
        elif(dimension == "acrossSubject"):
            # Let's get the activity paths
            activity_paths: list[str] = [ os.path.join(dimension_path, filename) 
                                            for filename in natsorted(set().union(*subjects_and_activities_to_process.values()))
                                            if not filename.startswith(".")
                                            and os.path.isdir(os.path.join(dimension_path, filename))
                                        ]
            activity_iterator: Iterable = range(len(activity_paths)) if verbose is False else tqdm(range(len(activity_paths)))
            for activity_num in activity_iterator:
                # Retrieve the activity path and name
                activity_path: str = activity_paths[activity_num]
                activity_name: str = os.path.basename(activity_path)

                # Find the SPD file here
                avg_spd_path: str = os.path.join(activity_path, f"meanSPDs.mat")
                assert os.path.exists(avg_spd_path), f"Path does not exist: {avg_spd_path}"

                # Now save it to the dictionary to be plotted
                spds_to_process[color_mode][activity_name] = avg_spd_path

        # If dimension is across activity then subject
        # that means we have 1 SPD output
        elif(dimension == "acrossActivityThenSubject"):
            raise NotImplementedError() 

            raise NotImplementedError()
        
        # Otherwise, we have an unsupported mode
        else:
            raise RuntimeError(f"Unsupported dimension: {dimension}")

    # Generate the real output path that we will tell MATLAB to output to
    output_path: str = os.path.join(dst_dir, "#".join(color_modes_list), dimension)
    # This skip is based on the whole output directory, not individual
    # figures. An existing directory skips this plotting call by default.
    if(os.path.exists(output_path) and overwrite_existing is False):
        return
    
    # Save this information out to a temp file to feed into matlab
    temp_output_path: str = os.path.join(os.path.expanduser("~/Desktop"), 'temp_plotting_mean_spds.mat')
    scipy.io.savemat(temp_output_path, {"spds": spds_to_process})
    os.makedirs(output_path, exist_ok=True)

    # Call the MATLAB plotting function
    eng.plotMeanSPDs(temp_output_path,
                     "output_dir", output_path,
                     nargout=0
                    )

    # Remove the temp file
    os.remove(temp_output_path)

    # Close the MATLAB engine
    eng.quit() 

    return 





def rename_world_recordings(src_dir: str="/Volumes/FLIC_raw/NEWscriptedIndoorOutdoorVideos2026",
                            overwrite_existing: bool=False,
                            verbose: bool=False
                           ) -> None:
    """
    Normalizes naming of raw world-camera recordings by renaming the original
    recording directory to "GKA". Ensures the dataset follows the expected
    structure used by downstream processing scripts.

    Inputs:
      src_dir            raw dataset directory
      overwrite_existing rename even if destination exists
      verbose            print progress
    """

    # Check that the top-level directories actually exist
    if(not os.path.exists(src_dir)):
        raise FileNotFoundError(f'Source dir path: {src_dir} does not exist')

    if(not os.path.isdir(src_dir)):
        raise NotADirectoryError(f"Expected a directory: {src_dir}")
    
    # First, let's find all of the subjects in this experiment
    # This is a layout conversion for older recordings. We rename the matching
    # world recording folder to GKA within its activity. This does not create
    # numbered attempt directories or merge multiple recordings together.
    subject_paths: list[str] = natsorted([os.path.join(src_dir, subject_name) 
                                          for subject_name in os.listdir(src_dir) 
                                          if re.fullmatch(r"FLIC_\d+", subject_name) 
                                          and os.path.isdir(os.path.join(src_dir, subject_name))
                                         ]
                                        ) 
    assert len(subject_paths) > 0, f"No subject directories found in: {src_dir}" 


    # Now, let's iterate over all the subject paths
    subject_iterator: Iterable = range(len(subject_paths)) if verbose is False else tqdm(range(len(subject_paths)), desc="Processing Subjects", leave=True)
    for subject_num in subject_iterator:
        # Retrieve the subject path and subject name
        subject_path: str = subject_paths[subject_num]
        subject_id: str = os.path.basename(subject_path)

        # Iterate over the activities for this subject
        activites_paths: list[str] = [os.path.join(subject_path, filename) for filename in natsorted(os.listdir(subject_path))
                                      if os.path.isdir(os.path.join(subject_path, filename))
                                     ]
        activities_iterator: Iterable = range(len(activites_paths)) if verbose is False else tqdm(range(len(activites_paths)), desc="Processing Activities", leave=False)
        for activity_num in activities_iterator:
            # Retrieve the activity path and activity name
            activity_path: str = activites_paths[activity_num]
            activity_name: str = os.path.basename(activity_path)

            # Define the output location of this world video
            world_recording_output_dir: str = os.path.join(activity_path, "GKA")

            # Skip files we do not want to overwrite
            if(os.path.exists(world_recording_output_dir) and len(os.listdir(world_recording_output_dir)) > 0 and overwrite_existing is False):
               continue

            # Try to find the world recording dir
            try:
                world_recording_filename: str = [filename for filename in os.listdir(activity_path)
                                                 if subject_id in filename and activity_name in filename
                                           ][0]
            except: 
                raise Exception(f"No world recording file in {activity_path}")    

            # Rename the file
            os.rename(os.path.join(activity_path, world_recording_filename), world_recording_output_dir)

    return 


def verify_data_integrity(src_dir: str = "/Volumes/FLIC_raw/NEWscriptedIndoorOutdoorVideos2026/usableSubjects",
                          output_path: str | None="/Users/zacharykelly/Library/CloudStorage/Dropbox-Aguirre-BrainardLab/Zachary Kelly/FLIC_subject/scriptedIndoorOutdoor_2026_photophobia/FLIC_DataCuration.xlsx",
                          subjects_and_activities_to_skip: dict[int, set[str]] | None=None,
                          subjects_and_activities_to_process: dict[int, set[str]] | None=None,
                          verbose: bool = False,
                          target_fps: int = 120,
                          target_world_size: tuple[int, int] = (480, 640),
                          target_sensors: set[Literal["M", "W"]] = set("MW"),
                         ) -> dict:
    """Collect integrity issues for selected raw GKA and Neon recordings.

    Check folder structure, matching recording numbers, GKA configuration,
    sensor chunk files and ordering, measured world-camera FPS, and nonempty
    Neon export folders for the selected subject/activity pairs.
    Measured FPS includes filled timestamps
    and must be within 5 FPS of the target; configured FPS must match exactly.

    Args:
        subjects_and_activities_to_process: Subject IDs mapped to activity sets;
            None uses get_subject_ids() and get_activity_names(). Empty selects none.
        subjects_and_activities_to_skip: Subject/activity pairs to exclude;
            None skips nothing. Overlapping pairs warn and are excluded.
        src_dir: Directory containing FLIC_<ID> subject folders.
        output_path: Optional .xlsx report path. Errors for selected subject/activity
            pairs and their subject Fixes are replaced; unselected error cells are preserved.
            None disables saving.
            The .pkl and .json formats are not yet implemented.
        verbose: Show subject and activity progress bars.
        target_fps: Expected configured and measured world-camera frame rate.
        target_world_size: Expected frame size as (height, width).
        target_sensors: Expected GKA sensor identifiers, usually M and W.

    Returns:
        A dictionary keyed by numeric subject ID. Each subject has meta_problems
        and activities; each activity has meta_problems, GKA, and Neon issue lists.
        Clean entries have empty lists. Recording issues include the recording number.

    Raises:
        AssertionError: The source path does not exist or the output format is invalid.
        ValueError: target_fps is not finite and positive.
        OSError: A directory cannot be read. Config and FPS errors are collected
            in the issue lists instead.
    """

    # Check the LLM dependency before processing recordings.
    from llama_cpp import Llama

    def _parse_manual_edit_readme(contents: str) -> dict[str, str]:
        """Extract author, date, and description from a manual-edit README.

        Keep the date as written and preserve paragraph breaks in the
        description. Missing fields are returned as empty strings.
        """
        fields: dict[str, str] = {}
        for field in ("author", "date"):
            match = re.search(
                rf"^\s*\*\*{field}:\*\*[^\S\r\n]*([^\r\n]*)",
                contents,
                flags=re.MULTILINE | re.IGNORECASE,
            )
            fields[field] = match.group(1).strip() if match else ""

        description = re.search(
            r"^##[^\S\r\n]+Description[^\S\r\n]*\r?\n(.*)",
            contents,
            flags=re.MULTILINE | re.IGNORECASE | re.DOTALL,
        )
        
        fields["description"] = description.group(1).strip() if description else ""
        return fields

    # Check that the top-level directories actually exist
    if(not os.path.exists(src_dir)):
        raise FileNotFoundError(f'Source dir path: {src_dir} does not exist')

    if(not os.path.isdir(src_dir)):
        raise NotADirectoryError(f"Expected a directory: {src_dir}")

    # If we desire an output path, we need to check it's a supported variety 
    if(output_path is not None):
        assert isinstance(output_path, str), f"Output path: {output_path} must be a string"
        assert any(output_path.endswith(filetype) for filetype in (".xlsx", ".pkl", ".json"))


    # First, let's check the expected folder structure, then each recording.
    # We collect problems instead of stopping at the first bad recording.
    # The config tells us what the camera was ASKED to do; the timestamps
    # provide the measured frame rate after filling missing frames.
    # Reject invalid comparison settings before reading any recordings.
    if(not np.isfinite(target_fps) or target_fps <= 0):
        raise ValueError("target_fps must be finite and positive")


    # Get the subjects and activities we actually desire to process 
    subjects_and_activities_to_process = _get_desired_subjects_and_activities(
        subjects_and_activities_to_process, subjects_and_activities_to_skip
    )

    # Let's grab just the subject IDs first to easily iterate over them in sorted order
    subject_ids_to_check: list[int] = sorted(subjects_and_activities_to_process)

    # Save a dictionary that stores integrity issues
    # meta_problems describe a missing/invalid subject or activity folder.
    # GKA and Neon lists contain the recording-specific problems beneath it.
    integrity_issues: dict = {}

    # Also save a dictionary that details manual fixes that have been applied to the data 
    manual_fixes: dict = {}

    # Now, let's iterate over all the subject paths
    subject_iterator: Iterable[int] = (
        subject_ids_to_check if verbose is False else
        tqdm(subject_ids_to_check, desc="Processing Subjects", leave=True)
    )
    for subject_id_number in subject_iterator:
        activity_names_to_check: list[str] = natsorted(subjects_and_activities_to_process[subject_id_number])
        
        # Get the subject ID path to this subject and save some information about meta problems
        # for the entire subject as well as for each activity
        subject_id: str = f"FLIC_{subject_id_number}"
        subject_path: str = os.path.join(src_dir, subject_id)
        integrity_issues[subject_id_number] = {"meta_problems": [], "activities": {}}

        # Initialize a dictionary entry also for the manual fixes of this subject 
        manual_fixes[subject_id_number] = {"activities": {}}

        # Ensure the path exists and it is a directory
        if(not os.path.exists(subject_path)):
            integrity_issues[subject_id_number]["meta_problems"].append("Subject path does not exist")
        if(not os.path.isdir(subject_path)):
            integrity_issues[subject_id_number]["meta_problems"].append("Subject path is not a directory")

        # If this subject folder is unusable, keep its reported problems and
        # move on. Trying to inspect activities below it would only add noise.
        if(len(integrity_issues[subject_id_number]["meta_problems"]) > 0):
            continue

        # Now, let's iterate over the activities for this subject
        activities_iterator: Iterable[str] = (
            activity_names_to_check if verbose is False else
            tqdm(activity_names_to_check, desc="Processing Activities", leave=False)
        )
        for activity_name in activities_iterator:
            # Initialize an entry for this activity
            integrity_issues[subject_id_number]["activities"][activity_name] = {"meta_problems": [], "GKA": [], "Neon": []}
            manual_fixes[subject_id_number]["activities"][activity_name] = {"gka": None, "neon": None}


            # Get the path to this activity
            activity_path: str = os.path.join(subject_path, activity_name)

            # Ensure the path to the activity exists and it is a directory
            if(not os.path.exists(activity_path)):
                integrity_issues[subject_id_number]["activities"][activity_name]["meta_problems"].append(
                    "Activity path does not exist"
                )

            if(not os.path.isdir(activity_path)):
                integrity_issues[subject_id_number]["activities"][activity_name]["meta_problems"].append(
                    "Activity path is not a directory"
                )

            if(len(integrity_issues[subject_id_number]["activities"][activity_name]["meta_problems"]) > 0):
                continue

            # Let's get a pointer to the problems dict for this subject and activity
            activity_issues: dict = integrity_issues[subject_id_number]["activities"][activity_name]

            # Firstly, let's make sure both the Neon and GKA dirs exist
            activity_gka_path: str = os.path.join(activity_path, "GKA")
            activity_neon_path: str = os.path.join(activity_path, "Neon")

            for device_path in (activity_gka_path, activity_neon_path):
                # Grab the device name from the end of the path
                device_name: str = os.path.basename(device_path)

                # If the path doesn't exist for this device, save it as a problem
                if(not os.path.isdir(device_path) or len(os.listdir(device_path)) == 0):
                    activity_issues[device_name].append(
                        f"Path: {device_path} is missing, is not a directory, or is empty"
                    )

            # Skip this activity when a device folder cannot be inspected.
            if(activity_issues["GKA"] or activity_issues["Neon"]):
                continue

            # Now, we know that both device dirs exist and are not empty
            # Let's make sure now that they have the matching numbers of recordings
            # Skip README files and x-prefixed folders left by manual data curation.
            gka_recording_paths: list[str] = natsorted([
                os.path.join(activity_gka_path, recording_num)
                for recording_num in os.listdir(activity_gka_path)
                if not recording_num.startswith(".")
                and not recording_num.startswith("x")
                and os.path.isdir(os.path.join(activity_gka_path, recording_num))
                
            ])
            neon_recording_paths: list[str] = natsorted([
                os.path.join(activity_neon_path, recording_num)
                for recording_num in os.listdir(activity_neon_path)
                if not recording_num.startswith(".")
                and not recording_num.startswith("x")
                and os.path.isdir(os.path.join(activity_neon_path, recording_num))
            ])

            # Let's now also see if there have been manual changes applied to 
            # this subject's activity. If this is true, there will be a README.md file 
            # at that location 
            gka_readme_files: list[str] = [os.path.join(activity_gka_path, filename) for filename in os.listdir(activity_gka_path) if filename.endswith(".md")]
            neon_readme_files: list[str] = [os.path.join(activity_neon_path, filename) for filename in os.listdir(activity_neon_path) if filename.endswith(".md")]

            gka_readme_filepath: str | None = None if not gka_readme_files else gka_readme_files[0]
            neon_readme_filepath: str | None = None if not neon_readme_files else neon_readme_files[0]

            # If either of the READMEs exist, read their contents in 
            for device_name, readme_path in (("gka", gka_readme_filepath), ("neon", neon_readme_filepath)):

                readme_contents: str = ""
                if(readme_path is not None):
                    with open(readme_path, "r") as f:
                        readme_contents = f.read()
                
                manual_fixes[subject_id_number]["activities"][activity_name][device_name] = _parse_manual_edit_readme(readme_contents) if readme_contents != "" else {}

            for device_name, device_recordings in (("GKA", gka_recording_paths), ("Neon", neon_recording_paths)):
                # Iterate over each recording path for each device
                # and ensure it is non empty
                recordings_iterator = (
                    device_recordings if verbose is False else
                    tqdm(device_recordings, desc="Processing Recordings", leave=False)
                )
                for idx, recording_path in enumerate(recordings_iterator, start=1):
                    # Grab the number of recording this is
                    recording_number: str = os.path.basename(recording_path)

                    # Recording names must be numerical directories before inspection.
                    if(not recording_number.isdigit() or not os.path.isdir(recording_path)):
                        activity_issues[device_name].append(f"Invalid recording directory: {recording_path}")
                        continue

                    # If the idx is not equal to the recording number,
                    # when starting at 1 and after sorting,
                    # that means something has gone out of order (e.g. a recording was mislabeled or not transfered)
                    if(idx != int(recording_number)):
                        activity_issues[device_name].append(
                            f"Recording index (1 indexed): {idx} Number: {recording_number} index and number do not match"
                        )

                    # If the recording dir is empty, that is a problem
                    if(len(os.listdir(recording_path)) == 0):
                        activity_issues[device_name].append(
                            f"Recording Idx (1 indexed): {idx} Number: {recording_number} is empty"
                        )

            # Keep invalid entries in the report, but exclude them from later checks.
            gka_recording_paths = [path for path in gka_recording_paths
                                   if os.path.basename(path).isdigit() and os.path.isdir(path)]
            neon_recording_paths = [path for path in neon_recording_paths
                                    if os.path.basename(path).isdigit() and os.path.isdir(path)]

            # Now, let's ensure that the numbers of recordings (and their numbers)
            # match between GKA and neon
            gka_recording_numbers: set[int] = set([int(os.path.basename(path)) for path in gka_recording_paths])
            neon_recording_numbers: set[int] = set([int(os.path.basename(path)) for path in neon_recording_paths])

            if(gka_recording_numbers != neon_recording_numbers):
                activity_issues["meta_problems"].append(
                    f"GKA and Neon recording numbers do not match. GKA has {gka_recording_numbers} "
                    f"and Neon has: {neon_recording_numbers}"
                )

            # We allocate a dictionary to hold the total amount of chunks per sensor 
            # for all of the sub recordings summed up. We do this to ensure 
            # that for start, stop recordings there are a sufficient number for the task
            total_chunks_across_recordings: defaultdict[str, int] = defaultdict(int)

            # Let's also create a dictionary to store any chunks that are corrupted (cannot be loaded in by numpy)
            # for each recording number and for each sensor in that recording number
            recordings_with_errored_chunks: defaultdict[str, defaultdict[str, list[int]]] = defaultdict(
                lambda: defaultdict(list)
            )

            # Next, let's check a bit about the GKA world camera specifically, like with some of its metadata
            recordings_iterator = (
                gka_recording_paths if verbose is False else
                tqdm(gka_recording_paths, desc="Processing Recordings", leave=False)
            )
            for idx, recording_path in enumerate(recordings_iterator, start=1):
                # Grab the recording number from the path like we did above
                recording_number: str = os.path.basename(recording_path)

                # Each recording should have a config file, so make sure this is true
                config_path: str = os.path.join(recording_path, "config.pkl")
                if(not os.path.isfile(config_path)):
                    activity_issues["GKA"].append(
                        f"Recording Idx (1 indexed): {idx} Number: {recording_number} has no config path"
                    )

                # If the config path exists, let's load it in and check the reported FPS and
                # that it has both sensors
                if(os.path.isfile(config_path)):
                    try:
                        with open(config_path, "rb") as config_file:
                            config_data: dict | None = dill.load(config_file)
                    except Exception as error:
                        activity_issues["GKA"].append(
                            f"Recording {recording_number}: config could not be loaded: {error}"
                        )
                        config_data = None

                    if(config_data is not None):
                        try:
                            # First check to make sure it has both sensors
                            if(set(config_data["sensors"]) != target_sensors):
                                activity_issues["GKA"].append(
                                    f"Recording Idx (1 indexed): {idx} Number: {recording_number} has the wrong sensors. "
                                    f"Should have: {target_sensors} but has: {set(config_data['sensors'])}"
                                )

                            # Now let's check the world FPS and size
                            if("W" in config_data["sensors"]):
                                world: dict = config_data["sensors"]["W"]

                                recording_fps: float | int = world["sensor_mode"]["fps"]
                                if(recording_fps != target_fps):
                                    activity_issues["GKA"].append(
                                        f"Recording Idx (1 indexed): {idx} Number: {recording_number} GKA W "
                                        f"has the wrong requested FPS. Should have: {target_fps} but has: {recording_fps}"
                                    )

                                # The function takes (height, width), but the config stores
                                # (width, height), so reverse the requested tuple for comparison.
                                recording_size: tuple[int, int] = world["sensor_mode"]["size"]
                                if(recording_size != tuple(target_world_size[::-1])):
                                    activity_issues["GKA"].append(
                                        f"Recording Idx (1 indexed): {idx} Number: {recording_number} GKA W "
                                        f"has the wrong frame size (width, height). Should have: {target_world_size[::-1]} but has: {recording_size}"
                                    )

                                # Now let's check the AGC mode and its target setting
                                agc: str | dict = world["agc"]

                                # Very old recordings only supported the string method, but later
                                # we updated it to support a target value too. So if it's a very old recording
                                # set it to the default at that time, 127
                                if(isinstance(agc, str)):
                                    agc_mode: str = agc
                                    agc_target: float = 127
                                else:
                                    agc_mode = list(agc.keys())[0]
                                    agc_target = agc[agc_mode]

                                if(agc_mode != "custom" or agc_target != 127):
                                    activity_issues["GKA"].append(
                                        f"Recording {recording_number}: AGC configured incorrectly. Mode: {agc_mode} | Target: {agc_target}"
                                    )
                        except Exception as error:
                            activity_issues["GKA"].append(
                                f"Recording {recording_number}: config could not be validated: {error}"
                            )

                # Now, let's ensure that there are both actually chunks for the world and the MS
                # and that they are monotonic
                sensor_files: dict = sensors_utility.group_sensors_files(recording_path)
                sensors_iterator = (
                    target_sensors if verbose is False else
                    tqdm(target_sensors, desc="Processing Sensors", leave=False)
                )
                for sensor in sensors_iterator:
                    # Let's now save the number of chunks for this recording
                    total_chunks_across_recordings[sensor] += len(sensor_files.get(sensor, []))
                    
                    # Ensure that the sensors actually exist
                    if(sensor not in sensor_files or len(sensor_files[sensor]) == 0):
                        activity_issues["GKA"].append(
                            f"Recording Idx (1 indexed): {idx} Number: {recording_number} "
                            f"Sensor: {sensor} has no chunk files"
                        )
                        continue

                    # Then we will check for monotonicity
                    chunk_numbers: np.ndarray = np.full(
                        (len(sensor_files[sensor]),), np.nan, dtype=np.float64
                    )

                    # group_sensors_files returns naturally sorted (metadata, data) pairs.
                    chunks_iterator = (
                        sensor_files[sensor] if verbose is False else
                        tqdm(sensor_files[sensor], desc="Processing Chunks", leave=False)
                    )
                    for chunk_idx, (metadata_path, data_path) in enumerate(chunks_iterator):
                        # Try to load in each of the files of this chunk and see if it has any issues 
                        for chunk_path in (metadata_path, data_path):
                            try:
                                test_read: np.ndarray = np.load(chunk_path)
                                del test_read
                            except Exception as e:
                                recordings_with_errored_chunks[recording_number][sensor].append(chunk_idx)
                                break

                        # Regex the chunk number out of the path
                        match: re.Match[str] | None = re.search(r"chunk_(\d+)", os.path.basename(data_path))
                        chunk_number: int = int(match.group(1))

                        # Save it in the list of numbers
                        chunk_numbers[chunk_idx] = chunk_number

                    # Throw an error if there is a problem with consecutive chunk numbers 
                    # (likely due to 2 recordings in the same folder)
                    if(not np.all(np.diff(chunk_numbers) == 1)):
                        activity_issues["GKA"].append(
                            f"Recording Idx (1 indexed): {idx} Number: {recording_number} "
                            f"Sensor: {sensor} chunk numbers are not consecutive "
                            f"and increasing: {chunk_numbers}"
                        )

                # Then, let's check that the observed FPS matched the requested FPS, with a +-5 FPS tolerance
                if("W" in target_sensors and "W" in sensor_files and len(sensor_files["W"]) > 0):
                    
                    try:
                        observed_fps: float = world_util.world_fps_from_chunks(recording_path)
                        if(not np.isclose(observed_fps, target_fps, rtol=0, atol=5)):                    
                            activity_issues["GKA"].append(
                                f"Recording Idx (1 indexed): {idx} Number: {recording_number} "
                                f"observed FPS: {observed_fps:.6g} is outside "
                                f"target FPS: {target_fps} +/- 5 FPS"
                            )

                    except Exception as e:
                        activity_issues["GKA"].append(
                                                        f"Recording Idx (1 indexed): {idx} Number: {recording_number} "
                                                        f"Could not calculate observed FPS (timestamps are either not monotonic or not finite)"
                                                    )


            # Define the minimum number of chunks that we would expect for a 
            # recording (9 * 30 = 270 seconds which is a bit between 4 minutes and 5)
            minimum_chunks: int = 9
            if(any(total_chunks_across_recordings[sensor] < minimum_chunks for sensor in target_sensors)):
                chunk_counts = ", ".join(
                    f"{sensor}: {total_chunks_across_recordings[sensor]}"
                    for sensor in target_sensors
                )
                activity_issues["GKA"].append(
                    f"Insufficient total chunks across recordings. Counts per sensor: {chunk_counts}. "
                    f"Expected at least {minimum_chunks} chunks per target sensor."
                )


            # Now report any errored chunks, grouped by recording and sensor.
            for recording_num, sensors_with_errored_chunks in recordings_with_errored_chunks.items():
                for sensor, errored_chunks in sensors_with_errored_chunks.items():
                    # If no errored chunks, just continue
                    if(len(errored_chunks) == 0):
                        continue 

                    # Otherwise, if errored chunks, # store an error message 
                    activity_issues["GKA"].append(f"Recording Number: {recording_num} Sensor: {sensor} has corrupted chunk idxs: {errored_chunks}")

            # Finally, let's check the neon stuff. This is much much simpler
            recordings_iterator = (
                neon_recording_paths if verbose is False else
                tqdm(neon_recording_paths, desc="Processing Recordings", leave=False)
            )
            for idx, recording_path in enumerate(recordings_iterator, start=1):
                # Grab the recording number from the path like we did above
                recording_number: str = os.path.basename(recording_path)

                # A neon directory should have below it two folders, timeseries_and_video_export and
                # native_recording_data
                native_recording_path: str = os.path.join(recording_path, "native_recording_data")
                timeseries_and_video_export_path: str = os.path.join(recording_path, "timeseries_and_video_export")

                if(not os.path.isdir(native_recording_path) or len(os.listdir(native_recording_path)) == 0):
                    activity_issues["Neon"].append(
                        f"Recording Idx (1 indexed): {idx} Number: {recording_number} "
                        f"native_recording_data is missing, is not a directory, or is empty"
                    )

                if(not os.path.isdir(timeseries_and_video_export_path) or len(os.listdir(timeseries_and_video_export_path)) == 0):
                    activity_issues["Neon"].append(
                        f"Recording Idx (1 indexed): {idx} Number: {recording_number} "
                        f"timeseries_and_video_export is missing, is not a directory, or is empty"
                    )


    # If we want to output this somewhere, we should support a few types of output paths 
    if(output_path is not None):
        
        # If we want to output to a spreadsheet
        if(output_path.endswith('.xlsx')):
            # The cols should be labeled with 1st column Subject ID, then the actiivty names 
            # from get_activity_names(). Then at the end, there should be a column called "Fixes"
            # This will be empty for all rows at first
            report_activities: list[str] = natsorted(get_activity_names())
            spreadsheet_columns: list[str] = ["Subject ID"] + report_activities + ["Fixes"]
            sheet_name: str = "Sheet1"

            # If the spreadsheet does not already exist, let's just create it 
            # Schema will be rows = subject, cols = activity. Within each col, 
            # each separate error should be on its own line
            # e.g. error on the first line, error2 on the next
            if(not os.path.exists(output_path)):    
                # Initialie a dataframe with the intended columns
                spreadsheet: pd.DataFrame = pd.DataFrame(columns=spreadsheet_columns) 

                # Let's initialize the subject ID column as the sorted subjects we have 
                # and then everything else as ""
                subjects_sorted: list[int] = natsorted(list(integrity_issues.keys()))
                spreadsheet["Subject ID"] = [f"FLIC_{subject:04d}" for subject in subjects_sorted]
                spreadsheet = spreadsheet.fillna("")

                # Now, let's iterate over the subjects 
                # and populate the data frame 
                for subject in subjects_sorted:
                    # Iterate over the activities for this subject 
                    for activity in integrity_issues[subject]["activities"]:
                        # Find the cell for this subject / activity pair 
                        row_idx: int = spreadsheet.index[spreadsheet["Subject ID"] == f"FLIC_{subject:04d}"][0]

                        # Then, populate errors into this cell as strings 
                        # using one line for each error
                        cell_errors: list[str] = []

                        # first, meta issues
                        cell_errors.extend(integrity_issues[subject]["meta_problems"])
                        activity_errors: dict = integrity_issues[subject]["activities"][activity]
                        cell_errors.extend(activity_errors["meta_problems"])

                        # then GKA
                        for error in activity_errors["GKA"]:
                            cell_errors.append(f"GKA: {error}")

                        # then Neon 
                        for error in activity_errors["Neon"]:
                            cell_errors.append(f"Neon: {error}")

                        spreadsheet.at[row_idx, activity] = "\n".join(cell_errors)


            # Replace selected cells with current errors, preserving other error cells.
            else:
                # Load in the spreadsheet from disk, filling na with ""
                spreadsheet: pd.DataFrame = pd.read_excel(output_path, dtype=object).fillna("")
                assert "Subject ID" in spreadsheet.columns, "Spreadsheet must contain a Subject ID column"

                # Standardize existing IDs before matching subjects to their rows.
                for row_idx in spreadsheet.index:
                    subject_label: str = str(spreadsheet.at[row_idx, "Subject ID"]).strip().removeprefix("FLIC_")
                    if(subject_label.endswith(".0")):
                        subject_label = subject_label[:-2]
                    if(subject_label.isdigit()):
                        spreadsheet.at[row_idx, "Subject ID"] = f"FLIC_{int(subject_label):04d}"

                # Add missing columns if they don't exist already 
                for activity in report_activities:
                    if(activity not in spreadsheet.columns):
                        spreadsheet[activity] = ""
                if("Fixes" not in spreadsheet.columns):
                    spreadsheet["Fixes"] = ""

                # Ensure the expected order is consistent (should always be true, but let's double check)
                spreadsheet_activities: list[str] = [column for column in spreadsheet.columns
                                                     if column not in ("Subject ID", "Fixes")]
                spreadsheet = spreadsheet[["Subject ID"] + natsorted(spreadsheet_activities) + ["Fixes"]]

                # Iterate over the subjects in our integrity issues 
                for subject in integrity_issues:
                    # Add a blank row if this subject is not already in the spreadsheet.
                    row_idx: int
                    if(f"FLIC_{subject:04d}" not in spreadsheet["Subject ID"].values):
                        row_idx = len(spreadsheet)
                        spreadsheet.loc[row_idx] = [""] * len(spreadsheet.columns)
                        spreadsheet.at[row_idx, "Subject ID"] = f"FLIC_{subject:04d}"

                    # Otherwise, get the row index where this subject is at 
                    else:
                        row_idx = spreadsheet.index[spreadsheet["Subject ID"] == f"FLIC_{subject:04d}"][0]

                    # Iterate over the activities for this subject 
                    for activity in integrity_issues[subject]["activities"]:

                        # Then, populate errors into this cell as strings 
                        # using one line for each error
                        current_errors: list[str] = []

                        # first, meta issues
                        current_errors.extend(integrity_issues[subject]["meta_problems"])
                        activity_errors: dict = integrity_issues[subject]["activities"][activity]
                        current_errors.extend(activity_errors["meta_problems"])

                        # then GKA
                        for error in activity_errors["GKA"]:
                            current_errors.append(f"GKA: {error}")

                        # then Neon
                        for error in activity_errors["Neon"]:
                            current_errors.append(f"Neon: {error}")

                        # Save all errors for this item
                        spreadsheet.at[row_idx, activity] = "\n".join(current_errors)

            # We initialize a local LLM to summarize the manual fixes
            summary_word_count: int = 15
            model: object = local_llm_util.initialize_model()
            try:
                # Summarize manual fixes for each selected subject in either spreadsheet path.
                for subject, subject_fixes in manual_fixes.items():
                    # Get the row for this subject 
                    row_idx = spreadsheet.index[spreadsheet["Subject ID"] == f"FLIC_{subject:04d}"][0]

                    # Create a list to hold well formatted fixes 
                    # so that we can join them together in the end into a 1-cell format. 
                    cell_fixes: list[str] = []

                    # Iterate over the activities in natsorted order 
                    for activity in natsorted(subject_fixes["activities"]):
                        fixes: dict = subject_fixes["activities"][activity]
                        gka: dict = fixes["gka"] or {}
                        neon: dict = fixes["neon"] or {}
                        
                        # If there are no fixes at all, we can just skip
                        if not gka and not neon:
                            continue

                        gka_author: str = gka.get("author", "")
                        gka_date: str = gka.get("date", "")
                        gka_description: str = " ".join(gka.get("description", "").split())
                        gka_description_summarized: str = local_llm_util.summarize_text(
                            gka_description, word_count=summary_word_count, model=model
                        )

                        neon_author: str = neon.get("author", "")
                        neon_date: str = neon.get("date", "")
                        neon_description: str = " ".join(neon.get("description", "").split())
                        neon_description_summarized: str = local_llm_util.summarize_text(
                            neon_description, word_count=summary_word_count, model=model
                        )

                        # Append a new fix to the cell. 
                        cell_fixes.append(
                            f"Activity: {activity} | "
                            f"GKA (Author: {gka_author}, Date: {gka_date}): {gka_description_summarized} | "
                            f"Neon (Author: {neon_author}, Date: {neon_date}): {neon_description_summarized}"
                        )

                    # Join all of the activity fixes for this subject together with new lines at the end 
                    # so it can be inputted into the cell 
                    spreadsheet.at[row_idx, "Fixes"] = "\n".join(cell_fixes)
            finally:
                # Release the model even if summarization or cell formatting fails.
                model.close()

            # Write the completed dataframe back to disk, but first ensure that we sort 
            # by the subjectID column in natsorted order
            spreadsheet = spreadsheet.sort_values("Subject ID", key=natsort_keygen())
            spreadsheet.to_excel(output_path, sheet_name=sheet_name, index=False)


            # Now, we do some formatting stuff 

            # Size each column from its header, regardless of how long the errors are.
            workbook: Workbook = load_workbook(output_path)
            worksheet: Worksheet = workbook[sheet_name]
            for column_idx, column in enumerate(spreadsheet.columns, start=1):
                column_letter: str = worksheet.cell(row=1, column=column_idx).column_letter
                worksheet.column_dimensions[column_letter].width = len(str(column)) + 2

            # Use Calibri for all cells and make the header row bold.
            for row in worksheet.iter_rows():
                for cell in row:
                    cell_font: Font = copy.copy(cell.font)
                    cell_font.name = "Calibri"
                    if(cell.row == 1):
                        cell_font.bold = True
                    cell.font = cell_font

            # Keep text inside each cell without expanding the rows to show every error.
            for row_idx in range(2, worksheet.max_row + 1):
                worksheet.row_dimensions[row_idx].height = 15
                for cell in worksheet[row_idx]:
                    cell.alignment = Alignment(wrap_text=True, vertical="top")

            workbook.save(output_path)
            workbook.close()

        elif(output_path.endswith(".pkl")):
            raise NotImplementedError("This method is not yet implemented")

        elif(output_path.endswith(".json")):
            raise NotImplementedError("this method is not yet implemented")


    return integrity_issues

def verify_processed_integrity(raw_dir: str= "/Volumes/FLIC_raw/NEWscriptedIndoorOutdoorVideos2026", 
                               processing_dir: str = "/Volumes/FLIC_processing/NEWscriptedIndoorOutdoorVideos2026",
                               output_path: str | None="/Users/zacharykelly/Library/CloudStorage/Dropbox-Aguirre-BrainardLab/Zachary Kelly/FLIC_subject/scriptedIndoorOutdoor_2026_photophobia/FLIC_dataCuration_LL.xlsx",
                               subjects_and_activities_to_skip: dict[int, set[str]] | None=None,
                               subjects_and_activities_to_process: dict[int, set[str]] | None=None,
                              verbose: bool = False,
                              target_frame_size: tuple[int, int] = (480, 640),
                              target_fps: float = 120) -> dict:

    # First, let's get the actual  
    subjects_and_activities_to_process = _get_desired_subjects_and_activities(
            subjects_and_activities_to_process, subjects_and_activities_to_skip
        )
    
    # Let's first assert that the raw and processing dirs do exist
    if(not os.path.exists(raw_dir)):
        raise FileNotFoundError(f'Raw dir path: {raw_dir} does not exist')

    if(not os.path.isdir(raw_dir)):
        raise NotADirectoryError(f"Expected a directory: {raw_dir}")

    if(not os.path.exists(processing_dir)):
        raise FileNotFoundError(f'Processing dir path: {processing_dir} does not exist')

    if(not os.path.isdir(processing_dir)):
        raise NotADirectoryError(f"Expected a directory: {processing_dir}")


    # If we desire an output path, we need to check it's a support  ed variety 
    if(output_path is not None):
        assert isinstance(output_path, str), f"Output path: {output_path} must be a string"
        assert any(output_path.endswith(filetype) for filetype in (".xlsx", ".pkl", ".json"))


    # Next, we will iterate over the subjects, activities, recordings of the raw recordings 
    # and ensure that they have proper contents in the processed directory (world videos, eye data)
    subject_ids_to_check: list[int] = sorted(subjects_and_activities_to_process)

    # Save a dictionary that stores integrity issues
    # meta_problems describe a missing/invalid subject or activity folder.
    # GKA and Neon lists contain the recording-specific problems beneath it.
    integrity_issues: dict = {}

    # Now, let's iterate over all the subject paths in the RAW directory first 
    # this is so that we know how many recording attempts each of them had
    subject_iterator: Iterable[int] = (
        subject_ids_to_check if verbose is False else
        tqdm(subject_ids_to_check, desc="Processing Subjects", leave=True)
    )
    for subject_id_number in subject_iterator:
        # Get the activities for this subject
        activity_names_to_check: list[str] = natsorted(subjects_and_activities_to_process[subject_id_number])
        
        # Get the subject ID path to this subject and save some information about meta problems
        # for the entire subject as well as for each activity
        subject_id: str = f"FLIC_{subject_id_number}"

        raw_subject_path: str = os.path.join(raw_dir, subject_id)
        processing_subject_path: str = os.path.join(processing_dir, subject_id)
        
        integrity_issues[subject_id_number] = {"meta_problems": [], "activities": {}}

        # Now, let's iterate over the activities for this subject
        activities_iterator: Iterable[str] = (
            activity_names_to_check if verbose is False else
            tqdm(activity_names_to_check, desc="Processing Activities", leave=False)
        )
        for activity_name in activities_iterator:
            # Initialize an entry for this activity
            integrity_issues[subject_id_number]["activities"][activity_name] = {"meta_problems": [], "GKA": [], "Neon": []}

            # Get the path to this activity, and make the paths for the GKA and Neon subfolders here 
            raw_activity_path: str = os.path.join(raw_subject_path, activity_name)

            # Firstly, let's make sure both the Neon and GKA dirs exist
            raw_activity_gka_path: str = os.path.join(raw_activity_path, "GKA")
            raw_activity_neon_path: str = os.path.join(raw_activity_path, "Neon")

            processing_activity_gka_path: str = os.path.join(processing_subject_path, activity_name, "GKA")
            processing_activity_neon_path: str = os.path.join(processing_subject_path, activity_name, "Neon")

            activity_issues: dict = integrity_issues[subject_id_number]["activities"][activity_name]
            for device_name, raw_device_path, processing_device_path in (
                ("GKA", raw_activity_gka_path, processing_activity_gka_path),
                ("Neon", raw_activity_neon_path, processing_activity_neon_path),
            ):
                if(not os.path.isdir(raw_device_path)):
                    activity_issues[device_name].append(f"Raw device directory is missing or invalid: {raw_device_path}")
                if(not os.path.isdir(processing_device_path)):
                    activity_issues[device_name].append(f"Processed device directory is missing or invalid: {processing_device_path}")

            # Let's now get the recording paths for both the GKA and Neon devices 
            # Crucially, they should be definitely matched so that each GKA recording 
            # corresponds to a single Neon recording at this stage (after raw data has been curated)
            # Skip README files and x-prefixed folders left by manual data curation
            # in both the raw and processing directories.
            raw_gka_recording_paths: list[str] = natsorted([
                os.path.join(raw_activity_gka_path, recording_num)
                for recording_num in (os.listdir(raw_activity_gka_path) if os.path.isdir(raw_activity_gka_path) else [])
                if not recording_num.startswith(".")
                and not recording_num.startswith("x")
                and os.path.isdir(os.path.join(raw_activity_gka_path, recording_num))
            ])
            raw_neon_recording_paths: list[str] = natsorted([
                os.path.join(raw_activity_neon_path, recording_num)
                for recording_num in (os.listdir(raw_activity_neon_path) if os.path.isdir(raw_activity_neon_path) else [])
                if not recording_num.startswith(".")
                and not recording_num.startswith("x")
                and os.path.isdir(os.path.join(raw_activity_neon_path, recording_num))
            ])

            # Now, let's get the recording paths for the processing dir 
            processing_gka_recording_paths: list[str] = natsorted([
                            os.path.join(processing_activity_gka_path, recording_num)
                            for recording_num in (os.listdir(processing_activity_gka_path) if os.path.isdir(processing_activity_gka_path) else [])
                            if not recording_num.startswith(".")
                            and not recording_num.startswith("x")
                            and os.path.isdir(os.path.join(processing_activity_gka_path, recording_num))
                        ])
            processing_neon_recording_paths: list[str] = natsorted([
                os.path.join(processing_activity_neon_path, recording_num)
                for recording_num in (os.listdir(processing_activity_neon_path) if os.path.isdir(processing_activity_neon_path) else [])
                if not recording_num.startswith(".")
                and not recording_num.startswith("x")
                and os.path.isdir(os.path.join(processing_activity_neon_path, recording_num))
            ])
            

            # Now, let's iterate over the device recordings in each raw directory 
            # TODO: I need to add a total duration thing here like we did with the chunks in the raw
            for device_name, raw_device_recordings, processing_device_recordings in (("GKA", raw_gka_recording_paths, processing_gka_recording_paths), 
                                                                                     ("Neon", raw_neon_recording_paths, processing_neon_recording_paths)):
                # Iterate over each recording path for each device
                recordings_iterator = (
                    raw_device_recordings if verbose is False else
                    tqdm(raw_device_recordings, desc="Processing Recordings", leave=False)
                )

                # First, let's make sure the raw device recordings and the procesisng device recordings have the same nunber 
                # of recordings 
                if(len(raw_device_recordings) != len(processing_device_recordings)):
                    activity_issues[device_name].append(f"Raw/processed recording counts differ: {len(raw_device_recordings)} raw, {len(processing_device_recordings)} processed") 

                # Next, iterate over the raw recording paths 
                for idx, raw_recording_path in enumerate(recordings_iterator, start=1):
                    # Grab the number of recording this is
                    raw_recording_number: str = os.path.basename(raw_recording_path)
                    if(not raw_recording_number.isdigit() or not os.path.isdir(raw_recording_path)):
                        activity_issues[device_name].append(f"Invalid raw recording directory: {raw_recording_path}")
                        continue

                    # Let's first make sure this processed recording path exists 
                    processed_recording_path: str = os.path.join(processing_subject_path, activity_name, device_name, raw_recording_number)
                    if(not os.path.isdir(processed_recording_path)):
                        activity_issues[device_name].append(f"Recording {raw_recording_number}: processed recording directory is missing or invalid: {processed_recording_path}")
                        continue 

                    # If the path does exist, make sure it is in the same order 
                    if(os.path.exists(processed_recording_path)):
                        processed_recording_path_index: int = processing_device_recordings.index(processed_recording_path) + 1

                        if(idx != processed_recording_path_index):
                            activity_issues[device_name].append(f"Recording {raw_recording_number}: raw index {idx} differs from processed index {processed_recording_path_index}") 


                        pass 


                    # Next, we need to make sure that the desired files for neon and GKA exist 
                    if(device_name == "GKA"):
                        # Firstly, there should contain a processed world .avi video that is non corrupted 
                        world_video_path: str = os.path.join(processed_recording_path, "W.avi")
                        if(not os.path.exists(world_video_path)):
                            activity_issues["GKA"].append(f"Recording {raw_recording_number}: missing world video: {world_video_path}") 
                        
                        # Next, if it does exist, make sure it's not corrupted and we can open it 
                        if(os.path.exists(world_video_path)):
                            try:
                                video_frame_count: int = video_io.inspect_video_frame_count(world_video_path)

                                if(video_frame_count <= 0):
                                    activity_issues["GKA"].append(f"Recording {raw_recording_number}: world video has no frames") 

                            except Exception as e:
                                activity_issues["GKA"].append(f"Recording {raw_recording_number}: could not inspect world video frame count: {e}") 
                                
                            try:
                                video_frame_size: tuple[int] = video_io.inspect_video_framesize(world_video_path)

                                if(video_frame_size != target_frame_size):
                                    activity_issues["GKA"].append(f"Recording {raw_recording_number}: world video frame size {video_frame_size} differs from target {target_frame_size}")

                            except Exception as e:
                                activity_issues["GKA"].append(f"Recording {raw_recording_number}: could not inspect world video frame size: {e}") 

                            try:
                                video_fps: float = video_io.inspect_video_FPS(world_video_path)
                                
                                if(video_fps != target_fps):
                                    activity_issues["GKA"].append(f"Recording {raw_recording_number}: world video FPS {video_fps} differs from target {target_fps}") 
                            
                            except Exception as e:
                                activity_issues["GKA"].append(f"Recording {raw_recording_number}: could not inspect world video FPS: {e}") 

                    elif(device_name == "Neon"):
                        # First, we need to make sure the egocenric video mapper output exists and is non empty
                        processing_egocentric_video_mapper_path: str = os.path.join(processed_recording_path, "egocentric_video_mapper_results")
                        if(not os.path.isdir(processing_egocentric_video_mapper_path) or len(os.listdir(processing_egocentric_video_mapper_path)) == 0):
                            activity_issues["Neon"].append(f"Recording {raw_recording_number}: mapper results directory is missing, invalid, or empty: {processing_egocentric_video_mapper_path}") 
                        
                        # If the path exists and is non empty, let's just make sure all of the required files exist
                        required_filenames: list[str] = (
                            "alternative_camera_fixations.csv",
                            "alternative_camera_gaze.csv",
                            "alternative_camera_timestamps.csv",
                            "alternative_camera-neon_comparison.mp4",
                            "alternative_optic_flow.csv",
                            "cleaned_eye_data.csv",
                            "egocentric_mapper_metadata.pkl",
                            "eye_cleaned_vs_raw.pdf",
                            "eye_cleaning_metadata.pkl",
                            "neon_optic_flow.csv",
                        )
                        
                        for filename in required_filenames:
                            required_file_path = os.path.join(processing_egocentric_video_mapper_path, filename)
                            if(not os.path.isfile(required_file_path)):
                                activity_issues["Neon"].append(f"Recording {raw_recording_number}: missing required file: {required_file_path}") 
                    else:
                        raise Exception(f"Unsuported device name: {device_name}")

    return integrity_issues


def display_integrity_issues(integrity_issues: dict,
                             show_clean: bool=False,
                             print_output: bool=True
                            ) -> str:
    """Format the subject and activity results from verify_data_integrity.

    Show subject folder problems, activity folder and recording-number problems,
    and GKA and Neon recording issues. Preserve each message, including its
    recording number. This function only displays the supplied results; it does
    not read the activity workbooks or check recordings again.

    Args:
        integrity_issues: Dictionary keyed by numeric subject ID. Each subject
            has meta_problems and activities; each activity has meta_problems,
            GKA, and Neon issue lists, as returned by verify_data_integrity.
        show_clean: Include subjects and activities with empty issue lists.
        print_output: Print the formatted report when True.

    Returns:
        A formatted string report. Totals count individual issue messages and
        subjects and activities with issues. Activities skipped because a subject
        folder is unusable are not included in the activity totals.
    """

    # First, collect the report lines and counts for the supplied results.
    # Subject folder problems are counted once, rather than for every activity.
    lines: list[str] = []
    total_subjects: int = len(integrity_issues)
    total_activities: int = 0
    subjects_with_issues: int = 0
    activities_with_issues: int = 0
    total_issues: int = 0

    # Now, let's iterate over the subjects in numerical order, as in verification.
    subject_ids_to_display: list[int] = sorted(integrity_issues)
    for subject_id_number in subject_ids_to_display:
        subject_id: str = f"FLIC_{subject_id_number}"
        subject_issues: dict = integrity_issues[subject_id_number]
        subject_issue_count: int = len(subject_issues["meta_problems"])
        subject_lines: list[str] = []

        for problem in subject_issues["meta_problems"]:
            subject_lines.append(f"  Subject: {problem}")

        # Use the activities saved by verification. An unusable subject folder
        # has an empty activities dictionary because its checks were skipped.
        activity_names_to_display: list[str] = natsorted(subject_issues["activities"])
        for activity_name in activity_names_to_display:
            activity_issues: dict = subject_issues["activities"][activity_name]
            activity_lines: list[str] = []
            total_activities += 1

            # Folder and recording-number mismatches belong to the activity.
            for problem in activity_issues["meta_problems"]:
                activity_lines.append(f"    Activity: {problem}")

            # Keep device names and the original recording details together.
            for device_name in ("GKA", "Neon"):
                for problem in activity_issues[device_name]:
                    activity_lines.append(f"    {device_name}: {problem}")

            activity_issue_count: int = len(activity_lines)
            subject_issue_count += activity_issue_count
            if(activity_issue_count > 0):
                activities_with_issues += 1
                subject_lines.append(f"  {activity_name}:")
                subject_lines.extend(activity_lines)
            elif(show_clean is True):
                subject_lines.append(f"  {activity_name}: OK")

        # Omit clean subjects by default, but always include them in the totals.
        if(subject_issue_count > 0):
            subjects_with_issues += 1
            total_issues += subject_issue_count

        if(subject_issue_count > 0 or show_clean is True):
            status_label: str = "PROBLEMS" if subject_issue_count > 0 else "OK"
            lines.append(f"{subject_id}: {status_label}")
            lines.extend(subject_lines)
            lines.append("")

    # Put the totals above the details, distinguishing an empty input from a
    # completed check with no issues. No missing activities are assumed clean.
    summary_lines: list[str] = []
    if(total_subjects == 0):
        summary_lines.append("No integrity results to display.")
    elif(total_issues == 0):
        summary_lines.append("No integrity issues detected.")
    else:
        summary_lines.append(f"Integrity issues detected: {total_issues}")

    summary_lines.append(f"Subjects with issues: {subjects_with_issues} / {total_subjects}")
    summary_lines.append(f"Activities with issues: {activities_with_issues} / {total_activities}")
    summary_lines.append("")

    report: str = "\n".join(summary_lines + lines).rstrip()
    if(print_output is True):
        print(report)

    return report

def verify_neon_integrity(src_dir: str="/Volumes/FLIC_raw/NEWscriptedIndoorOutdoorVideos2026",
                          verbose: bool=False
                         ) -> None:
    """
    Performs sanity checks on extracted Neon eye-tracking recordings. Ensures
    required files exist (gaze, blink, fixation, timestamps, etc.) and that
    the recording directory contains the expected video and metadata files.
    Missing items generate warnings.

    Inputs:
      src_dir   raw dataset directory
      verbose   print additional diagnostics
    """

    # Check that the top-level directories actually exist
    if(not os.path.exists(src_dir)):
        raise FileNotFoundError(f'Source dir path: {src_dir} does not exist')

    if(not os.path.isdir(src_dir)):
        raise NotADirectoryError(f"Expected a directory: {src_dir}")
    
    # First, let's find all of the subjects in this experiment
    # Check the timeseries export of each numbered Neon attempt, including
    # export-level summary files and the directory
    # for the timeseries and video. For every numbered recording attempt,
    # use verify_data_integrity instead. This helper reports through warnings.
    subject_paths: list[str] = natsorted([os.path.join(src_dir, subject_name) 
                                          for subject_name in os.listdir(src_dir) 
                                          if re.fullmatch(r"FLIC_\d+", subject_name) 
                                          and os.path.isdir(os.path.join(src_dir, subject_name))
                                         ]
                                        ) 
    assert len(subject_paths) > 0, f"No subject directories found in: {src_dir}" 


    # Now, let's iterate over all the subject paths
    subject_iterator: Iterable = range(len(subject_paths)) if verbose is False else tqdm(range(len(subject_paths)), desc="Processing Subjects", leave=True)
    for subject_num in subject_iterator:
        # Retrieve the subject path and subject name
        subject_path: str = subject_paths[subject_num]
        subject_id: str = os.path.basename(subject_path)

        # Iterate over the activities for this subject
        activites_paths: list[str] = [os.path.join(subject_path, filename) for filename in natsorted(os.listdir(subject_path))
                                      if os.path.isdir(os.path.join(subject_path, filename))
                                     ]
        activities_iterator: Iterable = range(len(activites_paths)) if verbose is False else tqdm(range(len(activites_paths)), desc="Processing Activities", leave=False)
        for activity_num in activities_iterator:
            # Retrieve the activity path and activity name
            activity_path: str = activites_paths[activity_num]
            activity_name: str = os.path.basename(activity_path)
        
            # Construct the path to the Neon folder
            neon_folder_path: str = os.path.join(activity_path, "Neon")
            folder_exists: bool = os.path.exists(neon_folder_path)
            if(not folder_exists or len(os.listdir(neon_folder_path)) == 0):
                warnings.warn(f"{neon_folder_path} does not exist or is empty")
                continue 
                
            # Check every numbered attempt, excluding the native format.
            for number in natsorted(name for name in os.listdir(neon_folder_path)
                                    if name.isdigit()):
                export_root = os.path.join(neon_folder_path, number, "timeseries_and_video_export")
                try:
                    export_directories = []
                    for root, directories, filenames in os.walk(export_root):
                        directories[:] = [name for name in directories if name != "native_recording_data"
                                          and not name.startswith(".pupil-download-")]
                        if "world_timestamps.csv" in filenames:
                            export_directories.append(root)
                    if len(export_directories) != 1:
                        raise ValueError(f"Expected one timeseries export beneath {export_root}; found {export_directories}")
                    neon_recording_folder = export_directories[0]
                except ValueError as error:
                    warnings.warn(str(error))
                    continue
                for filename in ("enrichment_info.txt", "sections.csv", "3d_eye_states.csv",
                                 "blinks.csv", "events.csv", "fixations.csv", "gaze.csv",
                                 "imu.csv", "world_timestamps.csv", "saccades.csv", "template.csv"):
                    directories = (export_root, neon_recording_folder) if filename in (
                        "enrichment_info.txt", "sections.csv") else (neon_recording_folder,)
                    if not any(os.path.isfile(os.path.join(d, filename)) for d in directories):
                        warnings.warn(f"{export_root}: missing {filename}")
                if not any(name.lower().endswith(".mp4") for name in os.listdir(neon_recording_folder)):
                    warnings.warn(f"{neon_recording_folder} does not have an .mp4 video")



    return 

def verify_world_neon_pairing(raw_dir: str="/Volumes/FLIC_raw/NEWscriptedIndoorOutdoorVideos2026",
                              processing_dir: str="/Volumes/FLIC_processing/NEWscriptedIndoorOutdoorVideos2026",
                              subjects_and_activities_to_skip: dict[int, set[str]] | None=None,
                              subjects_and_activities_to_process: dict[int, set[str]] | None=None,
                              verbose: bool=False 
                             ) -> dict[str, str]:
    
    # First, let's find all of the subjects in this experiment
    """Verify world neon pairing.

    Args:
        subjects_and_activities_to_process: Subject IDs mapped to activity sets;
            None uses get_subject_ids() and get_activity_names(). Empty selects none.
        subjects_and_activities_to_skip: Subject/activity pairs to exclude;
            None skips nothing. Overlapping pairs warn and are excluded.
        raw_dir: Path-like input for raw dir.
        processing_dir: Path-like input for processing dir.
        verbose: Input value for verbose.

    Returns:
        Return value produced by verify world neon pairing.
    """

    subjects_and_activities_to_process = _get_desired_subjects_and_activities(
        subjects_and_activities_to_process, subjects_and_activities_to_skip
    )

    # Check that the top-level directories actually exist
    if(not os.path.exists(raw_dir)):
        raise FileNotFoundError(f'Raw dir path: {raw_dir} does not exist')

    if(not os.path.isdir(raw_dir)):
        raise NotADirectoryError(f"Expected a directory: {raw_dir}")

    if(not os.path.exists(processing_dir)):
        raise FileNotFoundError(f'Processing dir path: {processing_dir} does not exist')

    if(not os.path.isdir(processing_dir)):
        raise NotADirectoryError(f"Expected a directory: {processing_dir}")
    # Here, we show the opening scene from both cameras for visual inspection.
    # The returned True values mark visited activities; there is no automatic
    # image comparison or pass/fail decision. This helper still expects the
    # older processed path GKA/W.avi without a recording number.
    subject_paths: list[str] = natsorted([os.path.join(raw_dir, subject_name) 
                                          for subject_name in os.listdir(raw_dir) 
                                          if re.fullmatch(r"FLIC_\d+", subject_name) 
                                          and os.path.isdir(os.path.join(raw_dir, subject_name))
                                          if _extract_num_from_id(subject_name) in subjects_and_activities_to_process
                                         ]
                                        )
    assert len(subject_paths) > 0, f"No subject directories found in: {raw_dir}" 

    # Initialize return dict
    analyzed_data: dict[str, list] = {}

    # Now, let's iterate over all the subject paths
    subject_iterator: Iterable = range(len(subject_paths)) if verbose is False else tqdm(range(len(subject_paths)), desc="Processing Subjects", leave=True)
    for subject_num in subject_iterator:
        # Retrieve the subject path and subject name
        subject_path: str = subject_paths[subject_num]
        subject_id: str = os.path.basename(subject_path)
        subject_id_number: int = int(re.search("\d+", subject_id).group())

        # Skip subjects we are not interested in examining

        analyzed_data[subject_id_number] = {}

        # Iterate over the activities for this subject
        activites_paths: list[str] = [os.path.join(subject_path, activity)
            for activity in natsorted(subjects_and_activities_to_process[_extract_num_from_id(os.path.basename(subject_path))])
            if os.path.isdir(os.path.join(subject_path, activity))]
        
        activities_iterator: Iterable = range(len(activites_paths)) if verbose is False else tqdm(range(len(activites_paths)), desc="Processing Activities", leave=False)
        for activity_num in activities_iterator:
            # Retrieve the activity path and activity name
            activity_path: str = activites_paths[activity_num]
            activity_name: str = os.path.basename(activity_path)

            # Skip desired activities
            if(activity_name not in subjects_and_activities_to_process[subject_id_number]):
                continue 
                
            analyzed_data[subject_id_number][activity_name] = True

            # Now, we will find the Neon recording in the RAW dir
            # and the world recording in the processing dir
            neon_dir: str = os.path.join(activity_path, "Neon")
            assert os.path.exists(neon_dir) and len(os.listdir(neon_dir)) > 0, f"Problem with: {neon_dir}"
            # This stage accepts one recording per activity. Search only its
            # timeseries export, never native data or files at the attempt root.
            recording_numbers: list[str] = natsorted(
                name for name in os.listdir(neon_dir)
                if name.isdigit() and os.path.isdir(os.path.join(neon_dir, name))
            )
            if len(recording_numbers) != 1:
                raise ValueError(f"Expected one numbered recording in {neon_dir}; found {recording_numbers}")
            export_root: str = os.path.join(
                neon_dir, recording_numbers[0], "timeseries_and_video_export"
            )
            if not os.path.isdir(export_root):
                raise FileNotFoundError(export_root)
            export_directories: list[str] = [
                root for root, _, filenames in os.walk(export_root)
                if "world_timestamps.csv" in filenames
            ]
            if len(export_directories) != 1:
                raise ValueError(f"Expected one timeseries export beneath {export_root}; found {export_directories}")
            neon_recording_subdir = export_directories[0]

            neon_recording_filename: str | None
            try:   
                neon_recording_filename = [filename for filename in os.listdir(neon_recording_subdir)
                                           if filename.endswith(".mp4")
                                          ][0]
            except:
                raise Exception(f"No neon recording @: {neon_recording_subdir}")
            neon_recording_path: str = os.path.join(neon_recording_subdir, neon_recording_filename)
            assert os.path.exists(neon_recording_path), f"Problem with: {neon_recording_path}"

            world_recording_dir: str = os.path.join(processing_dir, subject_id, activity_name, "GKA")
            assert os.path.exists(world_recording_dir) and len(os.listdir(world_recording_dir)) > 0, f"Problem with: {world_recording_dir}"
            world_recording_path: str = os.path.join(world_recording_dir, "W.avi")
            assert os.path.exists(world_recording_path), f"Problem with: {world_recording_path}"

            # Now, let's do a comparison between the first frames of the videos.
            # We can just take the first world frame. That is always non null
            world_frame_number: int = 0 
            world_frame: np.ndarray = video_io.destruct_video(world_recording_path, start_frame=world_frame_number, end_frame=world_frame_number+1)[0]

            # Neon has a period at the start full of gray frames. We will iterate through the frames and find the
            # first frame that is not all gray
            neon_num_frames: int = video_io.inspect_video_frame_count(neon_recording_path)
            neon_frame: np.ndarray | None = None
            for neon_frame_number in range(neon_num_frames):
                neon_frame = video_io.destruct_video(neon_recording_path, start_frame=neon_frame_number, end_frame=neon_frame_number+1)[0]

                # If not all pixels of the 3D neon frame are equal, then it's the first
                # frame of video
                if(not np.all(neon_frame == neon_frame.flat[0])):
                    break

            # Show the two scenes next to each other for a human to assess.
            # Displaying them does not update the True value to reflect a match.
            fig, axes = plt.subplots(1, 2)
            fig.suptitle(f"{subject_id} | {activity_name}", y=0.8)
            for ax, frame, title, frame_number in zip(axes, (world_frame, neon_frame), "WN", (world_frame_number, neon_frame_number)):
                ax.set_title(f"{title} | Frame {frame_number}")
                ax.imshow(frame)
            plt.show()

    return analyzed_data

def generate_tag_task_start_ends(src_dir: str="/Volumes/FLIC_raw/NEWscriptedIndoorOutdoorVideos2026",
                                 dst_dir: str="/Volumes/FLIC_processing/NEWscriptedIndoorOutdoorVideos2026",
                                 task_length_seconds: float = 4 * 60,
                                 subjects_and_activities_to_skip: dict[int, set[str]] | None=None,
                                 subjects_and_activities_to_process: dict[int, set[str]] | None=None,
                                 overwrite_existing: bool=False, 
                                 verbose: bool=False, 
                                ) -> dict[str, dict[str, bool]]:


    # First, let's find all of the subjects in this experiment
    """Generate tag task start ends.

    Args:
        subjects_and_activities_to_process: Subject IDs mapped to activity sets;
            None uses get_subject_ids() and get_activity_names(). Empty selects none.
        subjects_and_activities_to_skip: Subject/activity pairs to exclude;
            None skips nothing. Overlapping pairs warn and are excluded.
        src_dir: Path-like input for src dir.
        dst_dir: Path-like input for dst dir.
        task_length_seconds: Input value for task length seconds.
        overwrite_existing: Input value for overwrite existing.
        verbose: Input value for verbose.

    Returns:
        Return value produced by generate tag task start ends.
    """

    subjects_and_activities_to_process = _get_desired_subjects_and_activities(
        subjects_and_activities_to_process, subjects_and_activities_to_skip
    )

    # Check that the top-level directories actually exist
    if(not os.path.exists(src_dir)):
        raise FileNotFoundError(f'Source dir path: {src_dir} does not exist')

    if(not os.path.isdir(src_dir)):
        raise NotADirectoryError(f"Expected a directory: {src_dir}")

    if(not os.path.exists(dst_dir)):
        raise FileNotFoundError(f'Destination dir path: {dst_dir} does not exist')

    if(not os.path.isdir(dst_dir)):
        raise NotADirectoryError(f"Expected a directory: {dst_dir}")
    # Here, we assume the task occupies the LAST task_length_seconds of the
    # world video, and the preceding frames belong to the tag period.
    # All saved frame numbers are one-based and inclusive for MATLAB.
    # This helper still reads the older unnumbered GKA/W.avi path.
    subject_paths: list[str] = natsorted([os.path.join(src_dir, subject_name) 
                                          for subject_name in os.listdir(src_dir) 
                                          if re.fullmatch(r"FLIC_\d+", subject_name) 
                                          and os.path.isdir(os.path.join(src_dir, subject_name))
                                          and _extract_num_from_id(subject_name) in subjects_and_activities_to_process
                                         ]
                                        )
    assert len(subject_paths) > 0, f"No subject directories found in: {src_dir}" 

    # Initialize a dict to store the unanalyzable videos
    videos_for_manual_review: dict[str, dict[str, bool]] = {}

    # Now, let's iterate over all the subject paths
    subject_iterator: Iterable = range(len(subject_paths)) if verbose is False else tqdm(range(len(subject_paths)), desc="Processing Subjects", leave=True)
    for subject_num in subject_iterator:
        # Retrieve the subject path and subject name
        subject_path: str = subject_paths[subject_num]
        subject_id: str = os.path.basename(subject_path)

        # Iterate over the activities for this subject
        activites_paths: list[str] = [os.path.join(subject_path, activity)
            for activity in natsorted(subjects_and_activities_to_process[_extract_num_from_id(os.path.basename(subject_path))])
            if os.path.isdir(os.path.join(subject_path, activity))]
        activities_iterator: Iterable = range(len(activites_paths)) if verbose is False else tqdm(range(len(activites_paths)), desc="Processing Activities", leave=False)
        for activity_num in activities_iterator:
            # Retrieve the activity path and activity name
            activity_path: str = activites_paths[activity_num]
            activity_name: str = os.path.basename(activity_path)

            # Skip already created files if we want to skip them
            tag_task_output_path: str = os.path.join(dst_dir, subject_id, activity_name, "tag_task_start_end.mat")
            if(os.path.exists(tag_task_output_path) and overwrite_existing is False):
                continue 
            
            # Generate the path to the world video
            world_video_path: str = os.path.join(dst_dir, subject_id, activity_name, "GKA", "W.avi")
            assert os.path.exists(world_video_path), f"Problem with: {world_video_path}"

            # Otherwise, let's make the tag_task struct
            tag_task_start_end: dict[str, np.ndarray] = {}

            if(verbose is True):
                print(f"Input: {world_video_path}")
                print(f"Output: {tag_task_output_path}")

            # Retrieve some information about the video
            world_camera_fps: float = video_io.inspect_video_FPS(world_video_path)
            video_frame_count: int = video_io.inspect_video_frame_count(world_video_path)
            video_duration_seconds: float =  video_frame_count / world_camera_fps

            # Determine if the video is long enough to support segmentation
            # If not, just use the whole video for the task and output a warning
            # Output 1,1 for the tag just so something is output
            tag_start = tag_end = task_start = task_end = float("-inf")
            if(video_duration_seconds <= task_length_seconds):
                warnings.warn(f"Video: {world_video_path} has duration: {video_duration_seconds} which is less than task length: {task_length_seconds}. The whole video will be used as task, and [1, 1] will be set for april tag")
                
                # Use 1 for MATLAB indexing
                tag_start: int = 1 
                tag_end: int = 1 
                task_start: int = 1
                task_end: int = video_frame_count 

            # Otherwise, we can segment the video based on the length of the task
            else:
                task_end: int = video_frame_count
                # Count backward from the final frame by the requested task duration.
                # The +1 gives the inclusive MATLAB start index; the tag ends on
                # the preceding frame.
                task_start: int = int(video_frame_count - (task_length_seconds * world_camera_fps)) + 1
                tag_start: int = 1
                tag_end: int = task_start - 1 

            # Assert none of these are inf and all are above zero
            tag_start_end: list | np.ndarray = [tag_start, tag_end]
            task_start_end: list | np.ndarray = [task_start, task_end]
            assert all(x != float("inf") and x >= 1 for x in tag_start_end), f"Problem with video: {world_video_path} | tag start/end: {tag_start_end} | video duration: {video_duration_seconds}"
            assert all(x != float("inf") and x >= 1 for x in task_start_end), f"Problem with video: {world_video_path} | task start/end: {task_start_end} | video duration {video_duration_seconds}"

            # Save to a dictionary as np.ndarray
            tag_task_start_end["tag"] = np.array(tag_start_end)
            tag_task_start_end["task"] = np.array(task_start_end)

            # Output the .mat file
            scipy.io.savemat(tag_task_output_path, {"tag_task_start_end": tag_task_start_end})


    # This dictionary is currently never populated. Short recordings
    # produce warnings above, but are not added to the returned mapping.
    return videos_for_manual_review



def verify_virtually_foveated_video_integrity(src_dir: str="/Volumes/FLIC_processing/NEWscriptedIndoorOutdoorVideos2026",
                                              subjects_and_activities_to_skip: dict[int, set[str]] | None=None,
                                              subjects_and_activities_to_process: dict[int, set[str]] | None=None,
                                              verbose: bool=False, 
                                              target_length_seconds: int= 4 * 60
                                             ) -> None:
    
    # First, let's find all of the subjects in this experiment
    """Verify virtually foveated video integrity.

    Args:
        subjects_and_activities_to_process: Subject IDs mapped to activity sets;
            None uses get_subject_ids() and get_activity_names(). Empty selects none.
        subjects_and_activities_to_skip: Subject/activity pairs to exclude;
            None skips nothing. Overlapping pairs warn and are excluded.
        src_dir: Path-like input for src dir.
        verbose: Input value for verbose.
        target_length_seconds: Input value for target length seconds.

    Returns:
        Return value produced by verify virtually foveated video integrity.
    """

    subjects_and_activities_to_process = _get_desired_subjects_and_activities(
        subjects_and_activities_to_process, subjects_and_activities_to_skip
    )

    # Check that the top-level directories actually exist
    if(not os.path.exists(src_dir)):
        raise FileNotFoundError(f'Source dir path: {src_dir} does not exist')

    if(not os.path.isdir(src_dir)):
        raise NotADirectoryError(f"Expected a directory: {src_dir}")
    # First, let's check that the expected output videos are present, then
    # inspect the task videos. These are assertions, so the first failed
    # check stops this function instead of producing a complete issues report.
    subject_paths: list[str] = natsorted([os.path.join(src_dir, subject_name) 
                                          for subject_name in os.listdir(src_dir) 
                                          if re.fullmatch(r"FLIC_\d+", subject_name) 
                                          and os.path.isdir(os.path.join(src_dir, subject_name))
                                          if _extract_num_from_id(subject_name) in subjects_and_activities_to_process
                                         ]
                                        )
    assert len(subject_paths) > 0, f"No subject directories found in: {src_dir}" 


    # Now, let's iterate over all the subject paths
    subject_iterator: Iterable = range(len(subject_paths)) if verbose is False else tqdm(range(len(subject_paths)), desc="Processing Subjects", leave=True)
    for subject_num in subject_iterator:
        # Retrieve the subject path and subject name
        subject_path: str = subject_paths[subject_num]
        subject_id: str = os.path.basename(subject_path)
        subject_id_number: int = int(re.search("\d+", subject_id).group())

        # Skip subjects we want ot skip

        # Iterate over the activities for this subject
        activites_paths: list[str] = [os.path.join(subject_path, activity)
            for activity in natsorted(subjects_and_activities_to_process[_extract_num_from_id(os.path.basename(subject_path))])
            if os.path.isdir(os.path.join(subject_path, activity))]
        activities_iterator: Iterable = range(len(activites_paths)) if verbose is False else tqdm(range(len(activites_paths)), desc="Processing Activities", leave=False)
        for activity_num in activities_iterator:
            # Retrieve the activity path and activity name
            activity_path: str = activites_paths[activity_num]
            activity_name: str = os.path.basename(activity_path)

            # Skip activities we want to skip
            if(activity_name not in subjects_and_activities_to_process[subject_id_number]):
                continue

            # Find all the virtually foveated videos in this directory
            virtually_foveated_video_names: list = [filename for filename in os.listdir(activity_path)
                                                    if filename.endswith(".avi")
                                                   ]

            # Assert we have the correct number of videos. Should be 3 for all activities (tag_foveated, task_projection, task_foveated)
            assert len(virtually_foveated_video_names) >= (3 if activity_name != "gazeCalibration" else 2), f"Problem with: {activity_path}"

            # Assert the projection and the foveated video have the proper length
            for video_name in [name for name in virtually_foveated_video_names if "task" in name]:
                video_path: str = os.path.join(activity_path, video_name)

                # Find the FPS of the video and its length
                video_fps: float = video_io.inspect_video_FPS(video_path)
                video_num_frames: int = video_io.inspect_video_frame_count(video_path)
                # NOTE: this existing expression multiplies FPS by frame count.
                # Elapsed seconds would be frame count / FPS, so the value below
                # is not a duration in seconds. This comment documents the current
                # logic; the calculation has not been changed here.
                video_length: float = video_fps * video_num_frames

                assert video_length >= target_length_seconds, f"Video: {video_path} has length: {video_length}s which is less than target: {target_length_seconds}s"


def transfer_light_logger_recordings(src_dir: str="/Volumes/T7 Shield", 
                                     dst_dir: str="/Volumes/FLIC_raw/NEWscriptedIndoorOutdoorVideos2026/usableSubjects", 
                                     subjects_and_activities_to_skip: dict[int, set[str]] | None=None,
                                     subjects_and_activities_to_process: dict[int, set[str]] | None=None,
                                     overwrite_existing: bool=False, 
                                     verbose: bool=False
                                    ) -> None:
    # First, let's get all the recording names from the src dir
    """Transfer every matching light-logger recording attempt.

    Source names ending in a recording number are grouped by subject and
    activity without discarding earlier attempts. Each source directory is
    copied to ``FLIC_<subject>/<activity>/GKA/<recording_number>``.

    Args:
        subjects_and_activities_to_process: Subject IDs mapped to activity sets;
            None uses get_subject_ids() and get_activity_names(). Empty selects none.
        subjects_and_activities_to_skip: Subject/activity pairs to exclude;
            None skips nothing. Overlapping pairs warn and are excluded.
        src_dir: Path-like input for src dir.
        dst_dir: Path-like input for dst dir.
        overwrite_existing: Input value for overwrite existing.
        verbose: Input value for verbose.

    Returns:
        Return value produced by transfer light logger recordings.
    """

    subjects_and_activities_to_process = _get_desired_subjects_and_activities(
        subjects_and_activities_to_process, subjects_and_activities_to_skip
    )

    # Check that the top-level directories actually exist
    if(not os.path.exists(src_dir)):
        raise FileNotFoundError(f'Source dir path: {src_dir} does not exist')

    if(not os.path.isdir(src_dir)):
        raise NotADirectoryError(f"Expected a directory: {src_dir}")

    if(not os.path.exists(dst_dir)):
        raise FileNotFoundError(f'Destination dir path: {dst_dir} does not exist')

    if(not os.path.isdir(dst_dir)):
        raise NotADirectoryError(f"Expected a directory: {dst_dir}")
    # First, let's turn the SSD folder names into subject/activity/attempt keys.
    # We then apply the requested filters and copy every selected attempt.
    # The source data stay on the SSD; overwriting affects only the matching
    # numbered destination directory.
    r_result: list[str] = [filename for filename in os.listdir(src_dir)
                           if os.path.isdir(os.path.join(src_dir, filename))
                          ]

    # Preserve every recording attempt instead of collapsing each
    # subject/activity pair to only its greatest recording number.
    #
    # subject -> activity -> recording number -> source directory name
    parsed_recording_map: dict[int, dict[str, dict[int, str]]] = {}
    for recording_name in r_result:

        # If the recording name does not contain FLIC,
        # output a warning and skip
        if("FLIC" not in recording_name):
            warnings.warn(f"Recording: {recording_name} at src_dir: {src_dir} does not contain FLIC")
            continue 
        

        # First, we will find the subject ID
        subject_id: int = int(re.search(r"^FLIC_(\d+)", recording_name).group(1))

        # Find the activity
        activity_name: str = re.search(r"^FLIC_\d+_([A-Za-z]+)", recording_name).group(1)

        # Find the recording number
        recording_number: int = int(re.search(r"_(\d+)$", recording_name).group(1))

        # Create the subject/activity dictionaries the first time we see
        # them. A repeated attempt number replaces the earlier source entry
        # after warning; separate attempt numbers are all preserved.
        activity_recordings: dict[int, str] = parsed_recording_map.setdefault(
            subject_id, {}
        ).setdefault(activity_name, {})
        if(recording_number in activity_recordings):
            warnings.warn(
                f"Duplicate light-logger recording number {recording_number} for "
                f"FLIC_{subject_id} {activity_name}; replacing "
                f"{activity_recordings[recording_number]} with {recording_name}"
            )
        activity_recordings[recording_number] = recording_name

    # Now, let's iterate over all the subject paths
    subjects_to_download: list[int] = sorted(subject for subject in subjects_and_activities_to_process if subject in parsed_recording_map)
    assert len(subjects_to_download) > 0, f"No subjects to transfer found on the SSD after filtering skip/process"
    subject_iterator: Iterable = range(len(subjects_to_download)) if verbose is False else tqdm(range(len(subjects_to_download)), desc="Processing Subjects", leave=True)
    for subject_num in subject_iterator:
        # Retrieve the subject path and subject name
        subject_id_num = subjects_to_download[subject_num]
        assert subject_id_num in parsed_recording_map, f"Subject id num: {subject_id_num} not in SSD recordings subjects: {parsed_recording_map.keys()}"

        # Retrieve just the recordings for this subject
        subject_recordings: dict = parsed_recording_map[subject_id_num]

        # Filter the recordings for this subject

        activities_to_download: list[str] = natsorted(
            activity for activity in subjects_and_activities_to_process[subject_id_num]
            if activity in subject_recordings
        )

        activities_iterator: Iterable = range(len(activities_to_download)) if verbose is False else tqdm(range(len(activities_to_download)), desc="Processing Activities", leave=False)
        for activity_num in activities_iterator:
            # Retrieve the activity path and activity name
            activity_name: str = activities_to_download[activity_num]
            assert activity_name in subject_recordings, f"Activity: {activity_name} not in subject: {subject_id_num} recordings: {subject_recordings.keys()}"

            # Each activity can have multiple attempts. Copy all of them into
            # GKA/<recording number> rather than selecting only the maximum.
            activity_recordings: dict[int, str] = subject_recordings[activity_name]
            for recording_number in sorted(activity_recordings):
                recording_name: str = activity_recordings[recording_number]

                # Construct the source recording and its numbered destination.
                input_path: str = os.path.join(src_dir, recording_name)
                gka_output_dir: str = os.path.join(
                    dst_dir, f"FLIC_{subject_id_num}", activity_name, "GKA"
                )
                output_path: str = os.path.join(gka_output_dir, str(recording_number))

                if(verbose is True):
                    print(f"Input path: {input_path}")
                    print(f"Output path: {output_path}")

                # Overwrite applies to one numbered recording only; it does not
                # remove sibling attempts belonging to the same activity.
                if(os.path.exists(output_path)):
                    if(overwrite_existing is False):
                        continue
                    if(not os.path.isdir(output_path)):
                        raise NotADirectoryError(
                            f"Recording output exists but is not a directory: {output_path}"
                        )
                    shutil.rmtree(output_path)

                os.makedirs(gka_output_dir, exist_ok=True)
                shutil.copytree(input_path, output_path)

    return 


def _plot_rerecording_frequency(rerecording_statistics: pd.DataFrame,
                                output_dir: str | None=None,
                                output_filetype: Literal["png", "pdf", "svg"]="png",
                                close_figures: bool | None=None
                               ) -> list[plt.Figure]:
    """Plot recording counts by activity and the overall re-recording rate."""

    # Here, each dataframe row represents one subject/activity pair.
    # The bar charts show how many attempts that pair has. The pie chart
    # counts pairs with one attempt versus multiple attempts, rather than
    # counting the individual recording files themselves.
    if(close_figures is None):
        close_figures = output_dir is not None

    if(output_dir is not None):
        os.makedirs(output_dir, exist_ok=True)

    figures: list[plt.Figure] = []
    activity_names: list[str] = natsorted(rerecording_statistics["recording_name"].unique())

    # First, make one subplot per activity showing the number of recordings
    # collected for each subject
    if(len(activity_names) > 0):
        column_count: int = min(3, max(1, math.ceil(math.sqrt(len(activity_names)))))
        row_count: int = math.ceil(len(activity_names) / column_count)
        activity_fig, axes = plt.subplots(row_count,
                                          column_count,
                                          figsize=(5 * column_count, 3.5 * row_count),
                                          squeeze=False
                                         )
        axes_flat: np.ndarray = axes.ravel()

        for activity_num, activity_name in enumerate(activity_names):
            axis: plt.Axes = axes_flat[activity_num]
            activity_statistics: pd.DataFrame = rerecording_statistics[
                rerecording_statistics["recording_name"] == activity_name
            ].sort_values("subjectID")
            subject_labels: list[str] = [str(subject_id) for subject_id in activity_statistics["subjectID"]]
            recording_counts: list[int] = activity_statistics["num_recordings"].tolist()

            axis.bar(subject_labels, recording_counts, color="tab:blue")
            axis.set_title(activity_name, fontweight="bold")
            axis.set_xlabel("Subject ID")
            axis.set_ylabel("Number of Recordings")
            axis.tick_params(axis="x", labelrotation=45)
            axis.grid(axis="y", alpha=0.25)
            axis.set_ylim(0, max(recording_counts) + 0.5)
            axis.set_yticks(range(0, max(recording_counts) + 1))

        for unused_axis in axes_flat[len(activity_names):]:
            unused_axis.axis("off")

        activity_fig.suptitle("Number of Recordings by Subject and Activity", fontsize=14, fontweight="bold")
        activity_fig.tight_layout(rect=(0, 0, 1, 0.96))

        if(output_dir is not None):
            output_path: str = os.path.join(output_dir, f"rerecording_frequency_by_activity.{output_filetype}")
            activity_fig.savefig(output_path, dpi=200)

        figures.append(activity_fig)

    # Next, show the percentage of subject/activity recordings that have
    # more than one recording attempt
    pie_fig, pie_axis = plt.subplots(figsize=(7, 6))
    single_recording_count: int = int((rerecording_statistics["num_recordings"] == 1).sum())
    multiple_recording_count: int = int((rerecording_statistics["num_recordings"] > 1).sum())

    if(single_recording_count + multiple_recording_count > 0):
        _, _, percentage_labels = pie_axis.pie(
            [single_recording_count, multiple_recording_count],
            labels=[f"One recording (n={single_recording_count})",
                    f"More than one recording (n={multiple_recording_count})"],
            colors=["tab:blue", "tab:orange"],
            autopct=lambda percentage: f"{percentage:.1f}%" if percentage > 0 else "",
            startangle=90
        )
        for percentage_label in percentage_labels:
            percentage_label.set_fontweight("bold")

        pie_axis.axis("equal")
    else:
        pie_axis.text(0.5, 0.5, "No recording data", ha="center", va="center")
        pie_axis.set_xticks([])
        pie_axis.set_yticks([])

    pie_axis.set_title("Percentage of Recordings with Multiple Attempts", fontsize=14, fontweight="bold")
    pie_fig.tight_layout()

    if(output_dir is not None):
        output_path: str = os.path.join(output_dir, f"rerecording_frequency_summary.{output_filetype}")
        pie_fig.savefig(output_path, dpi=200)

    figures.append(pie_fig)

    if(close_figures is True):
        for fig in figures:
            plt.close(fig)
    else:
        plt.show()

    return figures


def analyze_rerecording_frequency(api_key: str,
                                  api_url = "https://api.cloud.pupil-labs.com/v2",
                                  workspace_id: str="default",
                                  subjects_and_activities_to_skip: dict[int, set[str]] | None=None,
                                  subjects_and_activities_to_process: dict[int, set[str]] | None=None,
                                  verbose: bool=False,
                                  plot_output_dir: str | None=None,
                                  plot_filetype: Literal["png", "pdf", "svg"]="png",
                                  close_plots: bool | None=None
                                 ) -> pd.DataFrame:
    """Analyze how often Pupil Cloud activities had to be re-recorded.

    Args:
        subjects_and_activities_to_process: Subject IDs mapped to activity sets;
            None uses get_subject_ids() and get_activity_names(). Empty selects none.
        subjects_and_activities_to_skip: Subject/activity pairs to exclude;
            None skips nothing. Overlapping pairs warn and are excluded.
        api_key: Pupil Cloud API key.
        api_url: Base URL for the Pupil Cloud API.
        workspace_id: Identifier for workspace id.
        verbose: Show progress bars while processing subjects and activities.
        plot_output_dir: Optional directory where the figures are saved.
        plot_filetype: File type used when saving figures.
        close_plots: Close figures after creation. Defaults to True when saving
            to disk and False otherwise.

    Returns:
        A dataframe with one row per subject and activity. ``num_recordings``
        is the total number of recording attempts, including the first.
    """

    subjects_and_activities_to_process = _get_desired_subjects_and_activities(
        subjects_and_activities_to_process, subjects_and_activities_to_skip
    )
    # First, we will get a list of all the recordings on pupil cloud
    # First, let's ask Pupil Cloud for its recording list and parse the names.
    # We count unique attempt numbers within each subject/activity pair.
    # This counts recordings present in the returned list; it does not infer
    # missing attempts from the largest recording number or download the videos.
    recordings_list_url: str = f"{api_url}/workspaces/{workspace_id}/recordings"
    r: object = requests.get(recordings_list_url, stream=True, headers={"api-key": api_key})
    r.raise_for_status()
    r_json: object = r.json()
    r_result: object = r_json["result"]

    # Now, let's deconstruct the recording names into an easily parsable hashmap
    parsed_recording_map: dict[int, dict[str, set[int]]] = {}
    for recording_result in r_result:
        # Find the recording name
        recording_name: str = recording_result["name"]

        # If the recording name does not contain FLIC,
        # output a warning and skip
        if("FLIC" not in recording_name):
            warnings.warn(f"Recording on cloud: {recording_name} does not contain FLIC")
            continue

        # Let's break the recording name down into the desired fields

        # First, we will find the subject ID
        try:
            subject_id: int = int(re.search(r"^FLIC_(\d+)", recording_name).group(1))
        except:
            warnings.warn(f"Recording name: {recording_name} has no subject_id, Skipping...")
            continue

        # Find the activity
        try:
            activity_name: str = re.search(r"^FLIC_\d+_([A-Za-z]+)", recording_name).group(1)
        except:
            warnings.warn(f"Recording name: {recording_name} has no activity name, Skipping...")
            continue

        # Find the recording number
        try:
            recording_number: int = int(re.search(r"_(\d+)$", recording_name).group(1))
        except:
            warnings.warn(f"Recording name: {recording_name} has no recording number, Skipping...")
            continue

        # Store all unique recording numbers for each subject and activity
        if(subject_id not in parsed_recording_map):
            parsed_recording_map[subject_id] = {activity_name: set([recording_number])}
        elif(activity_name not in parsed_recording_map[subject_id]):
            parsed_recording_map[subject_id][activity_name] = set([recording_number])
        else:
            parsed_recording_map[subject_id][activity_name].add(recording_number)

    # Now, let's iterate over all of the subjects and collect their statistics
    subjects_to_analyze: list[int] = sorted(subject for subject in subjects_and_activities_to_process if subject in parsed_recording_map)
    rerecording_statistics: list[dict] = []
    subject_iterator: Iterable = range(len(subjects_to_analyze)) if verbose is False else tqdm(range(len(subjects_to_analyze)), desc="Processing Subjects", leave=True)
    for subject_num in subject_iterator:
        subject_id: int = subjects_to_analyze[subject_num]
        subject_recordings: dict[str, set[int]] = parsed_recording_map[subject_id]

        # Filter the recordings for this subject
        activities_to_analyze: list[str] = natsorted(activity for activity in subjects_and_activities_to_process[subject_id] if activity in subject_recordings)
        activities_iterator: Iterable = range(len(activities_to_analyze)) if verbose is False else tqdm(range(len(activities_to_analyze)), desc="Processing Activities", leave=False)
        for activity_num in activities_iterator:
            activity_name: str = activities_to_analyze[activity_num]
            recording_numbers: set[int] = subject_recordings[activity_name]

            # Count actual unique attempts, not max(recording_numbers).
            # For example, attempts {1, 3} represent two available recordings.
            rerecording_statistics.append({"subjectID": subject_id,
                                           "recording_name": activity_name,
                                           "num_recordings": len(recording_numbers)
                                          })

    rerecording_statistics_df: pd.DataFrame = pd.DataFrame(rerecording_statistics,
                                                           columns=["subjectID", "recording_name", "num_recordings"]
                                                          )

    # Plot the results while preserving the dataframe as the function output
    _plot_rerecording_frequency(rerecording_statistics_df,
                                output_dir=plot_output_dir,
                                output_filetype=plot_filetype,
                                close_figures=close_plots
                               )

    return rerecording_statistics_df


def download_pupil_cloud_recordings(api_key: str,
                                    dst_dir: str="/Volumes/FLIC_raw/NEWscriptedIndoorOutdoorVideos2026/usableSubjects", 
                                    api_url = "https://api.cloud.pupil-labs.com/v2",
                                    workspace_id: str="default", 
                                    subjects_and_activities_to_skip: dict[int, set[str]] | None=None,
                                    subjects_and_activities_to_process: dict[int, set[str]] | None=None,
                                    overwrite_existing: bool=False, 
                                    verbose: bool=False
                                ) -> None:

    
    """Download both Pupil Cloud exports and save the recording metadata.

    Recording names are grouped by subject, activity, and their final numeric
    suffix. Every attempt is downloaded and extracted independently beneath
    ``FLIC_<subject>/<activity>/Neon/<recording_number>`` with separate
    ``timeseries_and_video_export`` and ``native_recording_data`` subfolders.
    Each format is skipped independently unless overwrite_existing is True.
    ZIP-internal folders are preserved. Each numbered recording folder also
    contains pupil_cloud_metadata.pkl, which stores the recording response result
    as a Python dictionary using dill.

    Args:
        subjects_and_activities_to_process: Subject IDs mapped to activity sets;
            None uses get_subject_ids() and get_activity_names(). Empty selects none.
        subjects_and_activities_to_skip: Subject/activity pairs to exclude;
            None skips nothing. Overlapping pairs warn and are excluded.
        api_key: Input value for api key.
        dst_dir: Path-like input for dst dir.
        api_url: Input value for api url.
        workspace_id: Identifier for workspace id.
        overwrite_existing: Input value for overwrite existing.
        verbose: Input value for verbose.

    Returns:
        Return value produced by download pupil cloud recordings.
    """

    subjects_and_activities_to_process = _get_desired_subjects_and_activities(
        subjects_and_activities_to_process, subjects_and_activities_to_skip
    )

    # Check that the top-level directories actually exist
    if(not os.path.exists(dst_dir)):
        raise FileNotFoundError(f'Destination dir path: {dst_dir} does not exist')

    if(not os.path.isdir(dst_dir)):
        raise NotADirectoryError(f"Expected a directory: {dst_dir}")
    # First, let's index the cloud recordings by subject, activity, and attempt.
    # After applying the filters, we stream each export to its numbered folder,
    # extract it there, and remove the ZIP after successful extraction.
    # The API key is used in request headers, not in filenames or progress output.
    recordings_list_url: str = f"{api_url}/workspaces/{workspace_id}/recordings"
    r: object = requests.get(recordings_list_url, stream=True, headers={"api-key": api_key})
    r.raise_for_status()
    r_json: object = r.json() 
    r_result: object = r_json["result"]

    # Preserve every cloud recording attempt.
    #
    # subject -> activity -> recording number -> cloud recording information
    parsed_recording_map: dict[int, dict[str, dict[int, dict[str, str]]]] = {}
    for recording_result in r_result:
        # Find the recording name
        recording_name: str = recording_result["name"]
        recording_id: str = recording_result["id"]

        # If the recording name does not contain FLIC,
        # output a warning and skip
        if("FLIC" not in recording_name):
            warnings.warn(f"Recording on cloud: {recording_name} does not contain FLIC")
            continue 

        # Let's break the recording name down into the desired fields
        
        # First, we will find the subject ID
        try:
            subject_id: int = int(re.search(r"^FLIC_(\d+)", recording_name).group(1))
        except:
            warnings.warn(f"Recording name: {recording_name} has no subject_id, Skipping...")
            continue

        # Find the activity
        try:
            activity_name: str = re.search(r"^FLIC_\d+_([A-Za-z]+)", recording_name).group(1)
        except:
            warnings.warn(f"Recording name: {recording_name} has no activity name, Skipping...")
            continue

        # Find the recording number
        try:
            recording_number: int = int(re.search(r"_(\d+)$", recording_name).group(1))
        except:
            warnings.warn(f"Recording name: {recording_name} has no recording number, Skipping...")
            continue
        
        activity_recordings: dict[int, dict[str, str]] = (
            parsed_recording_map.setdefault(subject_id, {})
            .setdefault(activity_name, {})
        )
        if(recording_number in activity_recordings):
            raise Exception(
                f"Duplicate Pupil Cloud recording number {recording_number} for "
                f"FLIC_{subject_id} {activity_name}; replacing cloud recording "
                f"{activity_recordings[recording_number]['id']} with {recording_id}"
            )

        activity_recordings[recording_number] = {
            "id": recording_id,
            "name": recording_name,
        }

    # Now, let's iterate over all the subject paths
    subjects_to_transfer: list[int] = sorted(subject for subject in subjects_and_activities_to_process if subject in parsed_recording_map)
    subject_iterator: Iterable = range(len(subjects_to_transfer)) if verbose is False else tqdm(range(len(subjects_to_transfer)), desc="Processing Subjects", leave=True)
    for subject_num in subject_iterator:
        # Retrieve the subject path and subject name
        subject_id_num: int = subjects_to_transfer[subject_num]
        assert subject_id_num in parsed_recording_map, f"Subject id num: {subject_id_num} not in cloud recordings subjects: {parsed_recording_map.keys()}"

        # Retrieve just the recordings for this subject
        subject_recordings: dict = parsed_recording_map[subject_id_num]

        # Filter the recordings for this subject

        activities_to_transfer: list[str] = natsorted(
            activity for activity in subjects_and_activities_to_process[subject_id_num]
            if activity in subject_recordings
        )

        activities_iterator: Iterable = range(len(activities_to_transfer)) if verbose is False else tqdm(range(len(activities_to_transfer)), desc="Processing Activities", leave=False)
        for activity_num in activities_iterator:
            # Retrieve the activity path and activity name
            activity_name: str = activities_to_transfer[activity_num]
            assert activity_name in subject_recordings, f"Activity: {activity_name} not in subject: {subject_id_num} recordings: {subject_recordings.keys()}"

            # Download every attempt to Neon/<recording number>. The archive is
            # extracted inside that numbered directory and removed afterward.
            activity_recordings: dict[int, dict[str, str]] = subject_recordings[
                activity_name
            ]

            # Define the neon output dir for this activity
            neon_output_dir: str = os.path.join(
                dst_dir,
                f"FLIC_{subject_id_num}",
                activity_name,
                "Neon",
            )

            # Iterate over the number of recordings for this activity
            for recording_number in sorted(activity_recordings):
                activity_recording: dict[str, str] = activity_recordings[
                    recording_number
                ]

                # Find the recording ID
                recording_id: str = activity_recording["id"]

                # Create the output dir for this recording number 
                recording_output_dir: str = os.path.join(
                    neon_output_dir, str(recording_number)
                )

                for folder, endpoint, params in (
                    # Save the Cloud CSV timeseries and scene video in this folder.
                    # recordings:raw-data-export requests that export format;
                    # exclude=[] excludes nothing, so the scene video is included.
                    ("timeseries_and_video_export", "recordings:raw-data-export",
                     {"ids": [recording_id], "exclude": []}),

                    # Save the native recording files (including eye videos) here.
                    # recordings.zip requests the native recording archive;
                    # only ids is needed to select which recording to download.
                    ("native_recording_data", "recordings.zip",
                     {"ids": [recording_id]}),
                ):

                    output_dir: pathlib.Path = pathlib.Path(recording_output_dir) / folder
                    save_path: pathlib.Path = output_dir / "download.zip"

                    # If the output dir exists and is a directory
                    # and we do not want to overwrite it, continue
                    if (output_dir.exists() and output_dir.is_dir() ) and not overwrite_existing:
                        continue

                    # Keep the existing output until a new archive is extracted.
                    # The temporary folder and ZIP are cleaned up on exit.
                    output_dir.parent.mkdir(parents=True, exist_ok=True)
                    staging: str
                    with tempfile.TemporaryDirectory(prefix=".pupil-download-", dir=output_dir.parent) as staging:
                        save_path = pathlib.Path(staging) / "download.zip"
                        extracted_dir: pathlib.Path = pathlib.Path(staging) / "extracted"
                        extracted_dir.mkdir()

                        # Use the original streaming request: no network retry loop
                        # or additional timeout. HTTP and connection errors propagate.
                        recording_zip_url: str = f"{api_url}/workspaces/{workspace_id}/{endpoint}"
                        response: requests.Response
                        with requests.get(
                            recording_zip_url, stream=True, params=params,
                            headers={"api-key": api_key, "workspace_id": workspace_id},
                        ) as response:
                            response.raise_for_status()
                            if verbose:
                                print(f"Downloading: {subject_id_num} | {activity_name} | recording {recording_number} | {folder}")

                            # Save the streamed response to the temporary ZIP,
                            # one MiB at a time, without loading it all into memory.
                            fd: BinaryIO
                            chunk: bytes
                            with save_path.open("wb") as fd:
                                for chunk in response.iter_content(chunk_size=1024 * 1024):
                                    fd.write(chunk)

                        # Unpack the ZIP inside the temporary staging directory.
                        # Keep the archive's internal folders as they are.
                        zip_ref: zipfile.ZipFile
                        with zipfile.ZipFile(save_path, "r") as zip_ref:
                            zip_ref.extractall(extracted_dir)

                        # Replace this format's output only after extraction succeeds.
                        if output_dir.exists():
                            shutil.rmtree(output_dir)
                        extracted_dir.rename(output_dir)

                # Save the recording details as a dictionary beside its exports.
                metadata_path: pathlib.Path = pathlib.Path(recording_output_dir) / "pupil_cloud_metadata.pkl"
                response: requests.Response = requests.get(
                    f"{api_url}/workspaces/{workspace_id}/recordings/{recording_id}",
                    headers={"api-key": api_key, "workspace_id": workspace_id},
                )
                response.raise_for_status()
                cloud_metadata: dict = response.json()["result"]
                if not isinstance(cloud_metadata, dict):
                    raise TypeError(f"Expected a metadata dictionary for recording {recording_id}")

                if not metadata_path.exists() or overwrite_existing:
                    os.makedirs(recording_output_dir, exist_ok=True)
                    metadata_file: BinaryIO
                    with metadata_path.open("wb") as metadata_file:
                        dill.dump(cloud_metadata, metadata_file)

    return 


def generate_actigraphy_graphs(raw_dir: str="/Volumes/FLIC_raw/NEWscriptedIndoorOutdoorVideos2026",
                               processing_dir: str="/Volumes/FLIC_processing/NEWscriptedIndoorOutdoorVideos2026",
                               dst_dir: str="/Users/zacharykelly/Aguirre-Brainard Lab Dropbox/Zachary Kelly/FLIC_analysis/lightLogger/NEWscriptedIndoorOutdoorVideos2026", 
                               overwrite_exsiting=False, 
                                verbose=False,  
                                subjects_and_activities_to_skip: dict[int, set[str]] | None=None,
                                subjects_and_activities_to_process: dict[int, set[str]] | None=None,
                              ) -> None:
    """Generate actigraphy graphs.

    Args:
        subjects_and_activities_to_process: Subject IDs mapped to activity sets;
            None uses get_subject_ids() and get_activity_names(). Empty selects none.
        subjects_and_activities_to_skip: Subject/activity pairs to exclude;
            None skips nothing. Overlapping pairs warn and are excluded.
        raw_dir: Path-like input for raw dir.
        processing_dir: Path-like input for processing dir.
        dst_dir: Path-like input for dst dir.
        overwrite_exsiting: Input value for overwrite exsiting.
        verbose: Input value for verbose.

    Returns:
        Return value produced by generate actigraphy graphs.
    """

    subjects_and_activities_to_process = _get_desired_subjects_and_activities(
        subjects_and_activities_to_process, subjects_and_activities_to_skip
    )

    # Check that the top-level directories actually exist
    if(not os.path.exists(raw_dir)):
        raise FileNotFoundError(f'Raw dir path: {raw_dir} does not exist')

    if(not os.path.isdir(raw_dir)):
        raise NotADirectoryError(f"Expected a directory: {raw_dir}")

    if(not os.path.exists(processing_dir)):
        raise FileNotFoundError(f'Processing dir path: {processing_dir} does not exist')

    if(not os.path.isdir(processing_dir)):
        raise NotADirectoryError(f"Expected a directory: {processing_dir}")

    if(not os.path.exists(dst_dir)):
        raise FileNotFoundError(f'Destination dir path: {dst_dir} does not exist')

    if(not os.path.isdir(dst_dir)):
        raise NotADirectoryError(f"Expected a directory: {dst_dir}")
    # Here, we gather Neon motion and eye data together with the processed
    # recording paths, then pass them to MATLAB's participant-state plotting
    # routine. This helper requires one numbered RAW Neon attempt and reads
    # its timeseries_and_video_export. Its MATLAB processing inputs still use
    # the legacy unnumbered processed Neon/egocentric_mapper_results path.
    import matlab.engine
    
    # Initialize the MATLAB engine to utilize the MATLAB function we have developed for this purpose
    eng: object = matlab.engine.start_matlab()  
    eng.pyenv('Version', '~/Documents/MATLAB/projects/lightLoggerAnalysis/analysis_env/bin/python', nargout=0)
    eng.tbUseProject('combiExperiments', nargout=0)
    eng.tbUseProject('lightLoggerAnalysis', nargout=0)


    # Construct the paths to the raw and processing dirs

     # First, let's find all of the subjects in this experiment
    subject_paths: list[str] = natsorted([
        os.path.join(raw_dir, subject_name)
        for subject_name in os.listdir(raw_dir)
        if re.fullmatch(r"FLIC_\d+", subject_name)
        and os.path.isdir(os.path.join(raw_dir, subject_name))
        and _extract_num_from_id(subject_name) in subjects_and_activities_to_process
    ])
    assert len(subject_paths) > 0, f"No subject directories found in: {raw_dir}" 


    # Now, let's iterate over all the subject paths
    subject_iterator: Iterable = range(len(subject_paths)) if verbose is False else tqdm(range(len(subject_paths)), desc="Processing Subjects", leave=True)
    for subject_num in subject_iterator:
        # Retrieve the subject path and subject name
        subject_raw_path: str = subject_paths[subject_num]
        subject_id: str = os.path.basename(subject_raw_path)
        subject_id_number: int = int(re.search("\d+", subject_id).group())

        # Construct the path to this subject in the processing directory
        subject_processing_path: str = os.path.join(processing_dir, subject_id)
        assert os.path.exists(subject_processing_path), f"Problem with: {subject_processing_path}"

        # Iterate over the activities for this subject
        activites_paths: list[str] = [os.path.join(subject_raw_path, activity)
            for activity in natsorted(subjects_and_activities_to_process[_extract_num_from_id(os.path.basename(subject_raw_path))])
            if os.path.isdir(os.path.join(subject_raw_path, activity))]
        activities_iterator: Iterable = range(len(activites_paths)) if verbose is False else tqdm(range(len(activites_paths)), desc="Processing Activities", leave=False)
        for activity_num in activities_iterator:
            # Retrieve the activity path and activity name
            activity_raw_path: str = activites_paths[activity_num]
            activity_name: str = os.path.basename(activity_raw_path)

            activitiy_processing_path: str = os.path.join(subject_processing_path, activity_name)
            assert os.path.exists(activitiy_processing_path), f"Problem with: {activitiy_processing_path}"

            # Assert both the required GKA and Neon paths exist for this
            gka_raw_dir: str = os.path.join(activity_raw_path, "GKA")
            neon_processing_dir: str = os.path.join(activitiy_processing_path, "Neon")
            neon_raw_dir: str = os.path.join(activity_raw_path, "Neon")
            assert all(os.path.exists(filepath) for filepath in (gka_raw_dir, neon_processing_dir, neon_raw_dir)), f"Problem with {subject_id} | {activity_name}"
            # This stage accepts one recording per activity. Search only its
            # timeseries export, never native data or files at the attempt root.
            recording_numbers: list[str] = natsorted(
                name for name in os.listdir(neon_raw_dir)
                if name.isdigit() and os.path.isdir(os.path.join(neon_raw_dir, name))
            )
            if len(recording_numbers) != 1:
                raise ValueError(f"Expected one numbered recording in {neon_raw_dir}; found {recording_numbers}")
            export_root: str = os.path.join(
                neon_raw_dir, recording_numbers[0], "timeseries_and_video_export"
            )
            if not os.path.isdir(export_root):
                raise FileNotFoundError(export_root)
            export_directories: list[str] = [
                root for root, _, filenames in os.walk(export_root)
                if "world_timestamps.csv" in filenames
            ]
            if len(export_directories) != 1:
                raise ValueError(f"Expected one timeseries export beneath {export_root}; found {export_directories}")
            neon_timeseries_dir = export_directories[0]
            neon_actigraphy_filepaths: dict[str, str] = {
                data_type: os.path.join(neon_timeseries_dir, data_type + ".csv")
                for data_type in ("imu", "3d_eye_states", "blinks", "gaze")
            }

            # Require the mapper's timestamps in the Neon time base before
            # plotting. This local variable checks existence; the MATLAB call
            # below receives the raw and processing roots to locate its inputs.
            world_timestamps_neon_time: str = os.path.join(neon_processing_dir, "egocentric_mapper_results", "alternative_camera_timestamps.csv")
            assert os.path.exists(world_timestamps_neon_time), f"Problem with: {world_timestamps_neon_time}"

            # Construct the output dir
            output_dir: str = os.path.join(dst_dir, "actigraphy_data", subject_id, activity_name)

            # Several files are output, but we just check the summary file here for simplicity
            output_filepath: str = os.path.join(output_dir, "actigraphy_summary.pdf")

            # First, we check if the output files exist. If they do and we do not want to
            # overwrite, skip
            if(os.path.exists(output_filepath) and overwrite_exsiting is False):
                continue 

            # Create the output directory if it does not exist
            os.makedirs(output_dir, exist_ok=True)

            # Generate the actigraphy graph for this subject
            eng.plotParticipantState(raw_dir,
                                     processing_dir, 
                                          output_dir, 
                                          subject_id,
                                          activity_name, 
                                          f"{activity_name}", 
                                          neon_actigraphy_filepaths["imu"], 
                                          neon_actigraphy_filepaths["3d_eye_states"],
                                          neon_actigraphy_filepaths["blinks"],
                                          neon_actigraphy_filepaths["gaze"],
                                          "save_figures", True, 
                                          nargout=0 
                                        )

    return 

def _extract_num_from_id(subject_id: str) -> int:
    """Internal helper to extract num from id.

    Args:
        subject_id: Identifier for subject id.

    Returns:
        Return value produced by extract num from id.
    """
    # First, require the entire name to match FLIC_<digits>. Then return just
    # the integer ID, so folder names and numeric subject filters can be compared.
    assert re.fullmatch("FLIC_\d+", subject_id), f"{subject_id} does not fit the format FLIC_[NUM]"
    return int(re.search(r"\d+", subject_id).group())



def splice_recordings(recording_paths: list[str], splice_times_gka: list[float], output_path: str,
                      overwrite_existing: bool=False) -> None:
    """Splice processed recordings in order, keeping all samples and masking invalid measurements.

    Args:
        recording_paths: Two or more processedFull.hdf5 files or two or more
            processedLight.hdf5 files, in the order they should be joined.
        splice_times_gka: First valid time in GKA seconds for each recording after
            the first. Entry i uses the original clock of recording_paths[i + 1].
        output_path: Path to the combined .hdf5 file.
        overwrite_existing: Replace a completed output. Incomplete outputs are rebuilt.

    Returns:
        None. Writes the following layout to output_path. M is the total number of
        minispectrometer readings and W is the total number of GKA world frames.
        Each Neon stream has its own sample count. Light files omit all three
        frame arrays.

        output_path  [attribute: completed]
        |-- gkaMinispect/
        |   |-- timestamps                       (M,) GKA seconds
        |   |-- data/
        |   |   |-- counts                       (M, channels)
        |   |   |-- illuminance/
        |   |   |   |-- lux                      (M,)
        |   |   |   `-- melanopicEdi             (M,)
        |   |   |-- spectrum/
        |   |   |   |-- radiance                 (M, wavelengths)
        |   |   |   `-- S                        (3,) start nm, step nm, wavelength count
        |   |   `-- fit/
        |   |       |-- fVal                     (M,)
        |   |       `-- fitErrors                (M, 10)
        |   `-- metadata/
        |       |-- meanCameraRgb                (M, 3)
        |       |-- worldFrameIndexBounds        (M, 2) combined world rows [start, stop)
        |       |-- worldFrameCounts             (M,)
        |       |-- msReadingBounds              (M, 2) GKA seconds
        |       `-- ...                          fixed calibration and fit settings
        |-- gkaWorld/
        |   |-- agcSettings/
        |   |   |-- timestamps                   (W,) GKA seconds
        |   |   |-- analogGain                   (W,)
        |   |   |-- digitalGain                  (W,)
        |   |   `-- exposure                     (W,)
        |   |-- data/
        |   |   |-- frames                       (W, azimuth, elevation, channel) full only
        |   |   |-- averageFrames                (W, 3)
        |   |   |-- coneWeights                  (W, 3)
        |   |   |-- sceneIlluminance             (W,) lux
        |   |   |-- nFloor                       (W, 3)
        |   |   `-- nCeiling                     (W, 3)
        |   `-- metadata/                        camera settings and calibration
        |-- neonEye/
        |   |-- frames                           (frame, height, width, 3) full only
        |   |-- data/
        |   |   |-- raw/
        |   |   |   |-- 3dEyeStates
        |   |   |   |-- gaze
        |   |   |   |-- blinks
        |   |   |   `-- imu
        |   |   |-- mapper/
        |   |   |   |-- alternativeCameraTimestamps
        |   |   |   `-- alternativeCameraGaze
        |   |   `-- cleaned
        |   `-- metadata/
        |       |-- gkaTime/                     mirrors the tables under neonEye/data/
        |       |-- raw                          empty array
        |       `-- cleaned/
        |           |-- egocentricMapping/
        |           `-- eyeCleaning/
        `-- neonWorld/
            |-- data/frames                      (frame, height, width, 3) full only
            `-- metadata/gkaTime                 one GKA timestamp per world frame

    Raises:
        AssertionError: The inputs fail validation, either recording is marked
            incomplete or a timeline used to find the shared end has no finite timestamps.
        ValueError: The output aliases an input, a splice starts after the shared
            end, or the recordings are incompatible.

    Notes:
        For each recording except the last, the earliest of the sensors' last
        finite timestamps sets the shared end. Both cutoffs are inclusive.
        Each blink has a start and end time, both of which must be in range.

        Measurements and video pixels outside the valid interval become NaN.
        Neon video frames are stored as float32 so they can hold NaN.
        IDs and native Neon timestamps are preserved. All GKA times in the next
        recording are shifted by the preceding shared end on the combined clock.
        For example, if A ends at 100 s, B's 20 s sample appears at 120 s.
        Fixed metadata comes from the first recording.
    """


    # Firstly, let's apply some validity checks to the input

    # We need at least two recordings to splice them together 
    assert len(recording_paths) > 1, f"Expected at least two recordings, got {len(recording_paths)} with {recording_paths=}"

    # If we have to 2 recordings, we need exactly 1 splice time. Therefore, if we have 
    # N recordings, we need N - 1 splice times
    assert len(splice_times_gka) == len(recording_paths) - 1, (
        f"Expected {len(recording_paths) - 1} splice times for {len(recording_paths)} recordings, "
        f"got {len(splice_times_gka)} with {splice_times_gka=}"
    )

    # The output file must be a .hdf5 path
    assert output_path.endswith(".hdf5"), f"Output path must end in .hdf5, got {output_path=}"

    # Ensure that all of the times are finite
    assert np.all(np.isfinite(splice_times_gka)), f"Splice times must be finite, got {splice_times_gka=}"

    # Ensure that the output path is not any of the inputs
    for i, path in enumerate(recording_paths):
        if os.path.exists(output_path) and os.path.samefile(output_path, path):
            raise ValueError(f"{output_path=} points to the same file as recording_paths[{i}]={path!r}")

    # Skip this file if the output exists and is completed 
    if not overwrite_existing and os.path.isfile(output_path):

        # Check to see if the completed flag is True. If the file exists 
        # and it's not, we will just regenerate anyway
        with h5py.File(output_path, "r") as existing_output:
            if existing_output.attrs.get("completed", False):
                return

    # The first recording has no start cutoff or time offset.
    start_time_gka: float = -np.inf
    time_offset: float = 0.0

    # Finish writing the new file before replacing an existing recording.
    output_dir: str = os.path.dirname(os.path.abspath(output_path))
    os.makedirs(output_dir, exist_ok=True)
    
    # Open a temporary directory to do work in before copying 
    # the output to the output path
    desktop: pathlib.Path = pathlib.Path.home() / "Desktop"
    desktop.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(dir=desktop) as temp_dir:

        # Let's get the path to the temporary hdf5 file and open it
        temp_splices_path: str = os.path.join(temp_dir, "spliced.hdf5")
        with h5py.File(temp_splices_path, "w") as temp_spliced_file:
            temp_spliced_file.attrs["completed"] = False

            # Iterate through the recordings to splice together 
            # and their associated splice times 
            for i in range(len(recording_paths) - 1):
                
                with (
                    h5py.File(recording_paths[i], "r") as recording_a,
                    h5py.File(recording_paths[i + 1], "r") as recording_b,
                ):
                    # Check both recordings before we splice any data from this pair.
                    assert recording_a.attrs.get("completed", True), f"Incomplete recording: {recording_a.filename}"
                    assert recording_b.attrs.get("completed", True), f"Incomplete recording: {recording_b.filename}"

                    splice_time_gka: float = splice_times_gka[i]

                    # Get the last valid timestamp from each sensor in A. Each
                    # Neon eye table has its own vector, including blink start/end pairs.
                    timestamp_paths: list[str] = [
                        "gkaMinispect/timestamps", "gkaWorld/agcSettings/timestamps", "neonWorld/metadata/gkaTime"
                    ]

                    # .visit() walks through every group and dataset under gkaTime,
                    # calling eye_paths.append(name) for each relative path it finds.
                    # This collects names like "raw" and "raw/gaze" without reading the timestamps.
                    eye_paths: list[str] = []
                    recording_a["neonEye/metadata/gkaTime"].visit(eye_paths.append)

                    # Keep only the datasets (e.g. "raw/gaze") since groups like "raw"
                    # don't contain timestamp values of their own.
                    for name in eye_paths:
                        path: str = f"neonEye/metadata/gkaTime/{name}"
                        if isinstance(recording_a[path], h5py.Dataset):
                            timestamp_paths.append(path)

                    # Let's not get the last timestamp from each of the sensors
                    last_times_gka: list[float] = []
                    for path in timestamp_paths:
                        timestamps: np.ndarray = recording_a[path][:]
                        valid_times: np.ndarray = timestamps[np.isfinite(timestamps)]
                        assert valid_times.size > 0, f"No finite timestamps in {path} in {recording_a.filename}"
                        
                        last_times_gka.append(float(valid_times[-1]))

                    # Everything after the earliest of these times is invalid in A.
                    end_time_gka: float = min(last_times_gka)
                    if start_time_gka > end_time_gka:
                        raise ValueError(f"Splice time exceeds the shared end of {recording_a.filename}")

                    _append_recording_to_spliced_file(recording_a, temp_spliced_file, start_time_gka, end_time_gka, time_offset)

                    # Mask everything before the splice time in B and add A's
                    # last shared time to B's GKA timestamps.
                    start_time_gka = splice_time_gka
                    time_offset += end_time_gka

                    # If there is another splice, B becomes A on the next pass.
                    # Wait until then to find its end time and write it once.
                    if i + 1 < len(splice_times_gka):
                        continue

                    # The final recording has no end cutoff.
                    _append_recording_to_spliced_file(recording_b, temp_spliced_file, start_time_gka, np.inf, time_offset)

            # Mark the processing as complete
            temp_spliced_file.attrs["completed"] = True

        # Move the temporary file to the output location
        shutil.move(temp_splices_path, output_path)


    return


def _append_recording_to_spliced_file(recording: h5py.File, temp_spliced_file: h5py.File,
                                      start_time_gka: float, end_time_gka: float, time_offset: float) -> None:
    """Append one processed recording to the spliced file, masking measurements outside the valid interval.

    Args:
        recording: Open processedFull.hdf5 or processedLight.hdf5 file to read from.
        temp_spliced_file: Open HDF5 file containing the recordings spliced so far.
        start_time_gka: First valid time in the recording's original GKA seconds.
            Use -np.inf for the first recording.
        end_time_gka: Last valid time in the recording's original GKA seconds.
            Use np.inf for the final recording.
        time_offset: Seconds to add to the original GKA times to place them on
            the combined timeline.

    Returns:
        None. Appends rows to temp_spliced_file using the layout in splice_recordings.

    Raises:
        ValueError: Video frames, wavelength sampling or measurement types are incompatible.

    Notes:
        Both endpoints are inclusive. Keep all timestamps and frame positions.
        Mask invalid measurements and all pixels in invalid frames with NaN.
        Native Neon timestamps and IDs are unchanged.
        Fixed settings come from the first recording. The caller marks the file
        completed after the final recording has been appended.
    """

    # Let's get the paths to the timestamp datasets
    world_time_path: str = "gkaWorld/agcSettings/timestamps"
    ms_time_path: str = "gkaMinispect/timestamps"
    neon_world_time_path: str = "neonWorld/metadata/gkaTime"
    sampling_path: str = "gkaMinispect/data/spectrum/S"

    # Match each measurement to the GKA timestamps used to mask its rows.
    measurement_timestamps: dict[str, str] = {
        # NOTE: For now, assume eye frame i corresponds to 3D eye state i.
        # In FLIC_0020/walkIndoor/2/processedFull.hdf5, I found 68,736 eye
        # frames but only 68,665 GKA timestamps for both 3dEyeStates and gaze.
        # We still need to check the native eye camera timestamps to determine
        # where those 71 unmatched frames occur.
        "neonEye/frames": "neonEye/metadata/gkaTime/raw/3dEyeStates",
        "neonWorld/data/frames": neon_world_time_path,
        "gkaWorld/data/frames": world_time_path,

        # GKA world camera measurements and per-frame settings
        "gkaWorld/data/averageFrames": world_time_path,
        "gkaWorld/data/coneWeights": world_time_path,
        "gkaWorld/data/sceneIlluminance": world_time_path,
        "gkaWorld/data/nFloor": world_time_path,
        "gkaWorld/data/nCeiling": world_time_path,
        "gkaWorld/agcSettings/analogGain": world_time_path,
        "gkaWorld/agcSettings/digitalGain": world_time_path,
        "gkaWorld/agcSettings/exposure": world_time_path,

        # Minispectrometer measurements and per-reading metadata
        "gkaMinispect/data/counts": ms_time_path,
        "gkaMinispect/data/illuminance/lux": ms_time_path,
        "gkaMinispect/data/illuminance/melanopicEdi": ms_time_path,
        "gkaMinispect/data/spectrum/radiance": ms_time_path,
        "gkaMinispect/data/fit/fVal": ms_time_path,
        "gkaMinispect/data/fit/fitErrors": ms_time_path,
        "gkaMinispect/metadata/meanCameraRgb": ms_time_path,
        "gkaMinispect/metadata/worldFrameCounts": ms_time_path,
        "gkaMinispect/metadata/worldFrameIndexBounds": ms_time_path,

        # Each Neon eye table has its own timestamp vector
        "neonEye/data/raw/3dEyeStates": "neonEye/metadata/gkaTime/raw/3dEyeStates",
        "neonEye/data/raw/gaze": "neonEye/metadata/gkaTime/raw/gaze",
        "neonEye/data/raw/blinks": "neonEye/metadata/gkaTime/raw/blinks",
        "neonEye/data/raw/imu": "neonEye/metadata/gkaTime/raw/imu",
        "neonEye/data/mapper/alternativeCameraTimestamps": "neonEye/metadata/gkaTime/mapper/alternativeCameraTimestamps",
        "neonEye/data/mapper/alternativeCameraGaze": "neonEye/metadata/gkaTime/mapper/alternativeCameraGaze",
        "neonEye/data/cleaned": "neonEye/metadata/gkaTime/cleaned",
    }

    # Collect the GKA timestamp paths used by the measurements above.
    timestamp_paths: set[str] = set(measurement_timestamps.values())

    # No measurement uses msReadingBounds as its timestamp vector, but we
    # still need to shift the start and end times of each MS reading.
    timestamp_paths.add("gkaMinispect/metadata/msReadingBounds")

    # .visit() adds each group and dataset path to the list without reading its contents.
    paths: list[str] = []
    recording.visit(paths.append)

    # Copy the first recording's file attributes here. The dataset loop below
    # also keeps the first copy of the following metadata:
    #   gkaWorld/metadata: dark signal, radiometric correction map and RGB to LMS matrix
    #   gkaMinispect/metadata: spectrum estimator, baseAlpha, beta and solver tolerance
    #   neonEye/metadata/cleaned/egocentricMapping/settings: image matcher, optical flow
    #       algorithm and how often to refresh the mapping from Neon to GKA world frames
    #   neonEye/metadata/cleaned/eyeCleaning: pupil diameter limits, blink padding,
    #       gaze spike threshold and maximum gaps to interpolate
    #
    # Mapping input paths, alignment offsets and correlations also describe only
    # the first recording. We append per-frame gain and exposure from every recording.
    if len(temp_spliced_file) == 0:
        temp_spliced_file.attrs.update(recording.attrs)
        temp_spliced_file.attrs["completed"] = False

    else:
        # Did we save the same camera videos in both recordings? Full files
        # have all three frame datasets and light files have none.
        frame_paths: tuple[str, ...] = ("gkaWorld/data/frames", "neonWorld/data/frames", "neonEye/frames")

        for frame_path in frame_paths:
            if frame_path in temp_spliced_file and frame_path not in recording:
                raise ValueError(f"The spliced file contains {frame_path}, but {recording.filename} is missing it.")

            if frame_path in recording and frame_path not in temp_spliced_file:
                raise ValueError(f"{recording.filename} contains {frame_path}, but the spliced file is missing it.")

        # Does each column of the MS radiance array represent the same wavelength?
        # For example, two spectra can both have 801 columns but start at different
        # wavelengths. The spliced file uses the first recording's S for every row.
        if sampling_path in temp_spliced_file:
            expected_sampling: np.ndarray = temp_spliced_file[sampling_path][:]
            recording_sampling: np.ndarray = recording[sampling_path][:]

            if not np.array_equal(recording_sampling, expected_sampling):
                raise ValueError(
                    f"MS wavelength mismatch in {recording.filename}. "
                    f"Expected [start nm, step nm, wavelength count] = {expected_sampling.tolist()}, "
                    f"got {recording_sampling.tolist()}."
                )

    # Count the world frames already in the spliced file before adding this recording.
    num_existing_world_frames: int = len(temp_spliced_file.get(world_time_path, []))

    # Iterate over the groups and datasets once.
    for path in paths:
        item: h5py.Group | h5py.Dataset = recording[path]

        # We continue because groups are containers. The datasets within each
        # group will be processed separately in subsequent iterations.
        if isinstance(item, h5py.Group):
            if path not in temp_spliced_file:
                temp_spliced_file.create_group(path).attrs.update(item.attrs)
            continue

        # If the dataset is a timestamp dataset, 
        # we just need to add the timeoffset to it
        if path in timestamp_paths:
            shifted_timestamps: np.ndarray = item[:] + time_offset
            _append_spliced_rows(temp_spliced_file, item, shifted_timestamps)
            continue

        # S describes the wavelengths shared by all spectra in the spliced file.
        is_wavelength_sampling: bool = path == sampling_path

        # We only need to save constant metadata, like the camera's RGB to LMS
        # matrix, once. Other metadata, like meanCameraRgb, has one row per
        # MS reading, so we append those rows below.
        is_const_metadata: bool = "/metadata/" in path and path not in measurement_timestamps

        # Keep the first copy we encounter and skip this path in later recordings.
        if is_wavelength_sampling or is_const_metadata:
            if path not in temp_spliced_file:
                recording.copy(path, temp_spliced_file, name=path)
            continue

        # Every remaining measurement needs a timestamp vector in this recording.
        assert path in measurement_timestamps, f"No timestamp mapping for {path} in {recording.filename}"
        time_path: str = measurement_timestamps[path]
        assert time_path in recording, f"Missing {time_path} for {path} in {recording.filename}"

        # Read the original timestamps directly from the recording. This works
        # even if we haven't copied the timestamp vector to the spliced file yet.
        timestamps: np.ndarray = recording[time_path][:]
        invalid_timestamps: np.ndarray = (
            ~np.isfinite(timestamps) | (timestamps < start_time_gka) | (timestamps > end_time_gka)
        )

        # Mask a blink if either its start or end time falls outside the interval.
        if invalid_timestamps.ndim == 2:
            invalid_timestamps = invalid_timestamps.any(axis=1)

        # Mask video frames in batches so we don't load a whole video into memory.
        if path.endswith("/frames"):
            _append_spliced_frames(temp_spliced_file, item, invalid_timestamps)
            continue

        # Mask the measurements and append all rows in their original order.
        if item.dtype.names:
            values: np.ndarray = _mask_neon_eye_measurements(item[:], invalid_timestamps)
        else:
            values = item[:].astype(float, copy=False)

            # MS frame indices refer to the combined world video.
            if path == "gkaMinispect/metadata/worldFrameIndexBounds":
                values += num_existing_world_frames

            values[invalid_timestamps] = np.nan

        _append_spliced_rows(temp_spliced_file, item, values)


def _mask_neon_eye_measurements(table: np.ndarray, invalid_timestamps: np.ndarray) -> np.ndarray:
    """Mask numeric eye measurements while preserving timestamps, IDs and text."""

    # Keep nanosecond timestamps as integers so we don't lose precision.
    # Only measurement columns need to accept NaN.
    measurement_fields: list[str] = []
    field_types: dict[str, np.dtype] = {}
    for name in table.dtype.names:
        field_types[name] = table.dtype[name]
        if name in ("timeS", "timestampNs") or name.endswith(("Id", "TimestampNs")):
            continue

        if table.dtype[name].kind in "biuf":
            measurement_fields.append(name)
            field_types[name] = np.dtype(float)

    table = table.astype(np.dtype(list(field_types.items())), copy=False)
    for field in measurement_fields:
        table[field][invalid_timestamps] = np.nan

    return table


def _append_spliced_frames(output: h5py.File, source: h5py.Dataset, invalid_timestamps: np.ndarray) -> None:
    """Append the video in frame order, leaving every pixel of invalid frames at NaN."""

    path: str = source.name
    if path == "/neonEye/frames":
        # Under the temporary one-to-one assumption, ignore extra eye states
        # and mask any trailing frames for which we have no timestamp.
        invalid_timestamps = invalid_timestamps[:len(source)]
        num_unmatched_frames: int = len(source) - len(invalid_timestamps)
        invalid_timestamps = np.pad(invalid_timestamps, (0, num_unmatched_frames), constant_values=True)
    elif len(source) != len(invalid_timestamps):
        raise ValueError(f"{path} has {len(source)} frames and {len(invalid_timestamps)} timestamps in {source.file.filename}")

    # Neon stores uint8 pixels. float32 represents every uint8 value exactly
    # and lets us store NaN. Keep the GKA camera's original float64 precision.
    frame_dtype: np.dtype = np.result_type(source.dtype, np.float32)
    if path not in output:
        frames: h5py.Dataset = output.create_dataset(
            path, shape=(0, *source.shape[1:]), maxshape=(None, *source.shape[1:]),
            dtype=frame_dtype, fillvalue=np.nan, chunks=(1, *source.shape[1:]),
            compression=source.compression, compression_opts=source.compression_opts, shuffle=source.shuffle,
        )
        frames.attrs.update(source.attrs)

    frames = output[path]
    if frames.shape[1:] != source.shape[1:] or frames.dtype != frame_dtype:
        raise ValueError(f"Incompatible video frames at {path} in {source.file.filename}")

    # Reserve one row per frame. Entirely invalid batches already read as NaN.
    first_frame: int = len(frames)
    frames.resize(first_frame + len(source), axis=0)
    batch_size: int = source.chunks[0] if source.chunks else 1
    for start in range(0, len(source), batch_size):
        stop: int = min(start + batch_size, len(source))
        invalid_frames: np.ndarray = invalid_timestamps[start:stop]
        if invalid_frames.all():
            continue

        batch: np.ndarray = source[start:stop].astype(frame_dtype, copy=False)
        batch[invalid_frames] = np.nan
        frames[first_frame + start:first_frame + stop] = batch


def _append_spliced_rows(output: h5py.File, source: h5py.Dataset, values: np.ndarray) -> None:
    """Append timestamps or measurements along the first axis."""

    path: str = source.name

    # Empty blink exports can have text columns in place of numbers. Use the
    # first nonempty table to establish the column types.
    if path in output and len(output[path]) == 0 and len(values) > 0:
        del output[path]

    # Allow the number of samples to grow without changing the other dimensions.
    if path not in output:
        dataset: h5py.Dataset = output.create_dataset(
            path, shape=(0, *values.shape[1:]), maxshape=(None, *values.shape[1:]),
            dtype=values.dtype, chunks=True,
            compression=source.compression, compression_opts=source.compression_opts, shuffle=source.shuffle,
        )
        dataset.attrs.update(source.attrs)

    if len(values) == 0:
        return

    dataset = output[path]
    if dataset.shape[1:] != values.shape[1:] or not np.can_cast(values.dtype, dataset.dtype, casting="safe"):
        raise ValueError(f"Incompatible data at {path} in {source.file.filename}")

    # Reserve space for this recording, then fill only the new rows.
    first_row: int = len(dataset)
    dataset.resize(first_row + len(values), axis=0)
    dataset[first_row:] = values


def main():
    """Run the command-line entry point."""
    # The notebook calls the functions above directly. Running this file as
    # a script currently does nothing because no stages are enabled in main.
    pass 

if(__name__ == "__main__"):
    main()  
