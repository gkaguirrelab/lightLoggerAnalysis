"""Geoff's eye-cleaning pipeline, with MATLAB reference plots and folder UI."""

import pathlib
import warnings
from functools import partial
import tkinter as tk
from tkinter import filedialog, messagebox, ttk

import numpy as np
import pandas as pd
from pandas.api.typing import Rolling
import matplotlib.pyplot as plt
from matplotlib.figure import Figure
from matplotlib.axes import Axes
from scipy.integrate import cumulative_trapezoid
from scipy.interpolate import PchipInterpolator, interp1d
from scipy.signal import butter, lfilter
from scipy.ndimage import maximum_filter1d
from datetime import datetime, timezone
from decimal import Decimal, ROUND_HALF_UP


def _fill_missing(values: np.ndarray, method: str, max_gap: int) -> np.ndarray:
    """Fill short stretches of missing measurements using nearby known values.

    Pupil and eyelid measurements use a smooth curve through known values
    ("pchip"); "nearest" uses the closest known value. Gaze is filled by
    _fill_gaze_hold_step instead, which uses "nearest" away from blinks. Long gaps stay
    missing. The input array is not changed.

    Args:
        values (np.ndarray):
            One-dimensional list of measurements; NaN means missing.

        method (str):
            How to fill gaps: a smooth curve ("pchip") or closest value ("nearest").

        max_gap (int):
            Largest gap to fill, measured in sample positions; see Notes.

    Returns:
        A copy of the measurements with gaps within the size limit filled.

    Notes:
        For a gap between known values, the limit counts the distance between
        those values: two missing samples between them count as a distance of
        three. At the beginning or end, it counts the missing samples instead.
        The curve can extend beyond the first or last known value. When two
        known samples are equally close, "nearest" chooses the later one.
    """

    filled_values: np.ndarray = values.copy()
    known_indices: np.ndarray = np.where(~np.isnan(values))[0]


    # A curve needs at least two points; nearest-value filling needs one.
    if len(known_indices) == 0:
        return filled_values

    if method == "pchip" and len(known_indices) < 2:
        return filled_values


    # Only build a curve if a gap actually needs filling. Reuse it for later
    # gaps so newly filled values never affect another estimate.
    interpolator: PchipInterpolator | None = None

    gap_boundaries: np.ndarray = find_event_start_ends(np.isnan(values))
    gap_start: np.integer
    gap_end: np.integer
    for gap_start, gap_end in gap_boundaries:

        has_value_before: bool = gap_start > 0
        has_value_after: bool = gap_end < len(values) - 1
        gap_distance: int = gap_end - gap_start + 1

        # An internal gap counts the distance between its known neighbors.
        # For example, two missing samples between known values count as 3.
        if has_value_before and has_value_after:
            gap_distance += 1

        if gap_distance > max_gap:
            continue

        if method == "pchip":
            if interpolator is None:
                interpolator = PchipInterpolator(
                    known_indices, values[known_indices], extrapolate=True
                )

            missing_indices: np.ndarray = np.arange(gap_start, gap_end + 1)
            filled_values[missing_indices] = interpolator(missing_indices)
            continue

        # At an edge, there is only one neighboring value to choose from.
        if not has_value_before:
            filled_values[gap_start : gap_end + 1] = values[gap_end + 1]
        elif not has_value_after:
            filled_values[gap_start : gap_end + 1] = values[gap_start - 1]
        else:

            # Inside the recording, choose the nearer of the two neighbors.
            # MATLAB chooses the later sample when both distances are equal.
            left_index: int = gap_start - 1
            right_index: int = gap_end + 1
            sample_index: int
            for sample_index in range(gap_start, gap_end + 1):

                distance_left: int = sample_index - left_index
                distance_right: int = right_index - sample_index
                if distance_left < distance_right:
                    filled_values[sample_index] = values[left_index]
                else:
                    filled_values[sample_index] = values[right_index]

    return filled_values


def _smooth_signals(values: np.ndarray, smoothing_samples: int) -> np.ndarray:
    """Reduce small fluctuations by combining nearby measurements.

    For pupil size and eyelid opening, use the middle value after sorting
    nearby measurements (the median). Gaze is returned unchanged. Return a
    new array without changing the input.

    Args:
        values (np.ndarray):
            N rows of five measurements: pupil, left/right eyelid opening, gaze x/y.

        smoothing_samples (int):
            Number of nearby samples to use; must be positive and odd.

    Returns:
        Smoothed measurements with the same shape; no known neighbors gives NaN.

    Notes:
        Missing values do not contribute to the median.
    """


    # These names also describe the expected order of the input columns.
    signal_columns: tuple[str, ...] = (
        "pupil diameter [mm]",
        "eyelid aperture left [mm]",
        "eyelid aperture right [mm]",
        "gaze x [px]",
        "gaze y [px]",
    )
    smoothed_signals: np.ndarray = np.full_like(values, np.nan)

    column_index: int
    column_name: str
    for column_index, column_name in enumerate(signal_columns):

        channel_values: np.ndarray = values[:, column_index]
        is_gaze: bool = column_name in ("gaze x [px]", "gaze y [px]")

        # Gaze passes through unchanged so the step at lid closure stays sharp.
        # (The previous 3-sample quadratic fit returned the data unchanged.)
        if is_gaze:
            smoothed_signals[:, column_index] = channel_values
            continue

        # Pupil and eyelid smoothing takes the median of nearby samples.
        smoothed_signals[:, column_index] = sliding_window_statistic(
            channel_values, smoothing_samples, "median"
        )

    return smoothed_signals


def _fill_gaze_hold_step(
    values: np.ndarray,
    obscured: np.ndarray,
    aperture: np.ndarray,
    general_max_gap: int,
    blink_max_gap: int,
) -> np.ndarray:
    """Fill gaze gaps, stepping at the fullest lid closure within a blink.

    A gap that overlaps the obscured mask holds the last valid gaze and takes
    the next valid gaze from the sample with the smallest eyelid aperture
    among the gap's obscured samples. If none of those has a finite aperture,
    the step falls at the midpoint. Other gaps take the nearest valid value;
    when both are equally close, the later one is used. Matches
    imputeGazeHoldStep in processEyeData.m.

    Args:
        values (np.ndarray): One gaze coordinate; NaN marks a gap.
        obscured (np.ndarray): Boolean mask of blink samples (with padding).
        aperture (np.ndarray): Unmasked mean eyelid aperture [mm].
        general_max_gap (int): Longest gap, in samples, filled when it does
            not touch the obscured mask.
        blink_max_gap (int): Gap limit in sample positions, counted as in
            _fill_missing: the distance between known neighbors for an
            interior gap, the number of missing samples at either edge.

    Returns:
        A filled copy of values.
    """

    filled: np.ndarray = values.copy()
    n: int = len(values)
    gap_start: np.integer
    gap_end: np.integer
    for gap_start, gap_end in find_event_start_ends(np.isnan(values)):

        has_left: bool = gap_start > 0
        has_right: bool = gap_end < n - 1
        gap_length: int = int(gap_end - gap_start + 1)
        gap_distance: int = gap_length + int(has_left and has_right)
        touches_blink: bool = bool(np.any(obscured[gap_start : gap_end + 1]))
        if gap_distance > blink_max_gap or (gap_length > general_max_gap and not touches_blink):
            continue

        if not has_left and not has_right:
            continue
        if not has_left:
            filled[gap_start : gap_end + 1] = values[gap_end + 1]
            continue
        if not has_right:
            filled[gap_start : gap_end + 1] = values[gap_start - 1]
            continue

        indices: np.ndarray = np.arange(gap_start, gap_end + 1)
        step_at: int | None = None
        if touches_blink:
            gap_aperture: np.ndarray = aperture[indices].astype(float)
            gap_aperture[~obscured[indices]] = np.nan
            if np.any(np.isfinite(gap_aperture)):
                step_at = int(indices[np.nanargmin(gap_aperture)])

        if step_at is None:
            use_left: np.ndarray = (indices - (gap_start - 1)) < ((gap_end + 1) - indices)
        else:
            use_left = indices < step_at
        filled[indices[use_left]] = values[gap_start - 1]
        filled[indices[~use_left]] = values[gap_end + 1]

    return filled


def find_event_start_ends(mask: np.ndarray) -> np.ndarray:
    """Find the first and last sample of each uninterrupted event.

    Args:
        mask (np.ndarray):
            One-dimensional array: True (or 1) marks an event, and False
            (or 0) marks samples outside an event.

    Returns:
        Integer array with one row per event. Column 0 contains the start
        index, and column 1 contains the inclusive end index. If there are
        no events, the array has shape (0, 2).

    Notes:
        Compare each sample with the one before it. A change from False to
        True starts an event. A change from True to False ends the event at
        the previous sample. Events touching either recording edge are
        included. Indices start at zero.
    """

    starts: list[int] = []
    ends: list[int] = []


    # A True sample starts an event if it is the first sample or the
    # previous sample was False. Otherwise, the same event is continuing.
    sample_index: int
    is_event: np.bool_
    for sample_index, is_event in enumerate(mask):

        if is_event:
            if sample_index == 0 or not mask[sample_index - 1]:
                starts.append(sample_index)

        # When False follows True, the previous sample was the event's end.
        elif sample_index > 0 and mask[sample_index - 1]:
            ends.append(sample_index - 1)


    # If the last sample is True, its event ends at the recording boundary.
    if len(mask) > 0 and mask[-1]:
        ends.append(len(mask) - 1)


    # Keep each start and end together in one row, including an empty (0, 2)
    # array when the recording contains no events.
    event_boundaries: np.ndarray = np.column_stack((starts, ends)).astype(int)
    return event_boundaries


def _bridge_short_gaps(mask: np.ndarray, max_gap_samples: int) -> np.ndarray:
    """Combine nearby events by filling short stretches of False between them.

    Each True value marks a sample belonging to an event. A short gap
    between two events becomes True so they form one continuous event.

    Args:
        mask (np.ndarray): One-dimensional array: True marks an event, False marks other
            samples.
        max_gap_samples (int): Largest number of False samples between events to change
            to True.

    Returns:
        A new mask with short gaps between events changed to True.

    Notes:
        False values before the first event or after the last event stay False.
    """
    bridged: np.ndarray = mask.copy()
    gap_boundaries: np.ndarray = find_event_start_ends(~mask)
    gap_start: np.integer
    gap_end: np.integer
    for gap_start, gap_end in gap_boundaries:

        if gap_start > 0 and gap_end < len(mask) - 1:
            if gap_end - gap_start + 1 <= max_gap_samples:
                bridged[gap_start : gap_end + 1] = True

    return bridged


def _pad_events(
    mask: np.ndarray, timestamps_ns: np.ndarray, pre_ns: int, post_ns: int,
) -> np.ndarray:
    """Include extra time before and after each marked event.

    Find each event's start and end time, extend those times by the requested
    amounts, and mark all samples within the extended interval as True.

    Args:
        mask (np.ndarray): One-dimensional array: True marks an event, False marks other
            samples.
        timestamps_ns (np.ndarray): Sample times in increasing order, in nanoseconds.
        pre_ns (int): Extra time before each event, in nanoseconds; zero or more.
        post_ns (int): Extra time after each event, in nanoseconds; zero or more.

    Returns:
        An array marking the extended events as True and other samples as False.

    Notes:
        Samples exactly on either time boundary are included. Extensions stop
        at the recording edges, and overlapping events become one event.
    """
    padded: np.ndarray = np.zeros(len(mask), dtype=bool)
    event_boundaries: np.ndarray = find_event_start_ends(mask)
    event_start: np.integer
    event_end: np.integer
    for event_start, event_end in event_boundaries:

        # Convert the event's first and last samples to extended time limits.
        start_time: float = timestamps_ns[event_start] - pre_ns
        end_time: float = timestamps_ns[event_end] + post_ns
        within_event: np.ndarray = (timestamps_ns >= start_time) & (timestamps_ns <= end_time)
        padded[within_event] = True

    return padded


def sliding_window_statistic(values: np.ndarray, window_samples: int, method: str) -> np.ndarray:
    """Replace each sample with the average or median of nearby known values.

    Slide a window along the signal. At each position, ignore missing values
    and calculate either the average ("mean") or the middle value after
    sorting ("median").

    Args:
        values (np.ndarray): One-dimensional signal, possibly containing NaNs.
        window_samples (int): Positive window size in samples.
        method (str): Calculation to use: average ("mean") or middle sorted value
            ("median").

    Returns:
        One calculated value for each input sample.

    Notes:
        Match MATLAB's movmean/movmedian: for an even window size, include one
        more sample before the current sample than after it. At recording edges,
        use only available samples. min_periods=1 requires just one non-missing
        value to calculate a result; a window with no known values gives NaN.
    """
    # One known value is enough to calculate a mean or median. This keeps
    # short windows at recording edges and windows containing missing samples
    # usable, matching MATLAB. A window with no known values stays NaN.
    windows: Rolling = pd.Series(values).rolling(
        window_samples, center=True, min_periods=1
    )


    # Name the two supported calculations directly rather than looking up
    # a method by its string name.
    if method == "mean":
        return windows.mean().to_numpy()

    if method == "median":
        return windows.median().to_numpy()

    raise ValueError("method must be 'mean' or 'median'.")


def _round(value: float) -> int:
    """Round a number to the nearest integer using MATLAB's halfway rule.

    Args:
        value (float): The number to round.

    Returns:
        The nearest integer, with exact halfway values rounded away from zero.

    Notes:
        Decimal's ROUND_HALF_UP rounds to the nearest integer, with exact
        halfway values going away from zero: 2.5 becomes 3, matching MATLAB.
        Python's built-in round and NumPy's round instead choose the nearest
        even integer for halfway values, so 2.5 becomes 2 (while 3.5 becomes 4).
        This keeps sample counts consistent with the MATLAB pipeline.

        Converting the supplied float to Decimal preserves its existing
        floating-point approximation. Any calculations, such as converting
        seconds to samples, are done by the caller before rounding.
    """

    # Apply MATLAB's rounding rule to the supplied number.
    decimal_value: Decimal = Decimal(value)
    rounded_value: Decimal = decimal_value.to_integral_value(rounding=ROUND_HALF_UP)

    return int(rounded_value)


def _detect_transient_blinks(
    values: np.ndarray,
    blink_mask: np.ndarray,
    time_s: np.ndarray,
    sampling_frequency: float,
    *,
    baseline_win_s: float,
    vel_smooth_s: float,
    drop_thresh_mm: float,
    min_transient_s: float,
    max_transient_s: float,
    vel_down_thresh_mms: float,
    vel_up_thresh_mms: float,
    vel_pad_s: float,
    return_win_s: float,
    return_tol_mm: float,
    partial_blink: bool = False,
    candidate_bridge_s: float = 0.0,
) -> np.ndarray:
    """Find possible missed blinks from brief drops in pupil size or eyelid opening.

    Estimate the usual nearby value, then find samples that fall far enough
    below it. Keep a possible blink only if its duration is allowed, the
    measurement changes quickly enough, and it returns close to its usual
    value soon afterward.

    Args:
        values (np.ndarray): One-dimensional pupil or eyelid signal in millimeters.
        blink_mask (np.ndarray): Array with True at samples already marked as blinks.
        time_s (np.ndarray): At least two sample times in increasing order, in seconds.
        sampling_frequency (float): Number of samples per second; must be greater than
            zero.
        baseline_win_s (float): Time span in seconds used to estimate the usual nearby
            value (median).
        vel_smooth_s (float): Time span in seconds used to average values before
            measuring their speed.
        drop_thresh_mm (float): Minimum drop below the usual nearby value in
            millimeters.
        min_transient_s (float): Minimum possible blink duration in seconds.
        max_transient_s (float): Maximum possible blink duration in seconds.
        vel_down_thresh_mms (float): Threshold for how quickly the value decreases in
            millimeters/second.
        vel_up_thresh_mms (float): Threshold for how quickly the value increases in
            millimeters/second.
        vel_pad_s (float): Extra time around possible blinks to check for fast changes,
            in seconds.
        return_win_s (float): Time to wait after a possible blink for the value to
            return, in seconds.
        return_tol_mm (float): Allowed difference below the usual nearby value after the
            drop in millimeters.
        partial_blink (bool): Apply partial-eyelid-blink rules when True.
        candidate_bridge_s (float): Maximum gap between possible blinks to join, in
            seconds.

    Returns:
        Array with True at newly detected blink samples and False elsewhere.

    Notes:
        For pupil size, a fast decrease or increase is enough. For a partial
        eyelid blink, require both a fast decrease and a fast increase. The eyelid
        speed calculation includes samples already marked as blinks, matching
        MATLAB. All input arrays must describe the same sample times.
    """


    # Estimate the usual nearby value without already-known blinks pulling
    # that estimate downward.
    without_blinks: np.ndarray = values.copy()
    without_blinks[blink_mask] = np.nan
    baseline: np.ndarray = sliding_window_statistic(
        without_blinks, max(3, _round(float(baseline_win_s * sampling_frequency))), "median"
    )


    # The MATLAB eyelid calculation includes recorded blinks when measuring
    # speed. The pupil calculation leaves them out.
    if partial_blink:
        velocity_values: np.ndarray = values
    else:
        velocity_values = without_blinks

    smoothed_values: np.ndarray = sliding_window_statistic(
        velocity_values, max(3, _round(float(vel_smooth_s * sampling_frequency))), "mean"
    )


    # Measure the change between the samples immediately before and after
    # each point, divided by their time difference. This matches MATLAB even
    # when samples are not evenly spaced. At an edge, use the only neighbor.
    velocity: np.ndarray = np.empty(len(values))
    velocity[1:-1] = (smoothed_values[2:] - smoothed_values[:-2]) / (time_s[2:] - time_s[:-2])
    velocity[0] = (smoothed_values[1] - smoothed_values[0]) / (time_s[1] - time_s[0])
    velocity[-1] = (smoothed_values[-1] - smoothed_values[-2]) / (time_s[-1] - time_s[-2])


    # A possible new blink is a large enough drop outside existing blinks.
    drop_below_baseline: np.ndarray = baseline - values
    candidates: np.ndarray = (~blink_mask) & (drop_below_baseline > drop_thresh_mm)
    if partial_blink:
        candidates = _bridge_short_gaps(
            candidates, _round(float(candidate_bridge_s * sampling_frequency))
        ) & ~blink_mask

    inferred_blinks: np.ndarray = np.zeros(len(values), dtype=bool)
    candidate_boundaries: np.ndarray = find_event_start_ends(candidates)
    velocity_padding: int = _round(float(vel_pad_s * sampling_frequency))
    return_window: int = _round(float(return_win_s * sampling_frequency))

    start_index: np.integer
    end_index: np.integer
    for start_index, end_index in candidate_boundaries:

        duration_s: float = time_s[end_index] - time_s[start_index]
        if partial_blink:

            # MATLAB counts the last sample's duration for eyelid events.
            duration_s += 1 / sampling_frequency

        if duration_s < min_transient_s or duration_s > max_transient_s:
            continue

        window_start: int = max(0, start_index - velocity_padding)
        window_stop: int = min(len(values), end_index + velocity_padding + 1)
        window_velocity: np.ndarray = velocity[window_start:window_stop]
        rapid_closing: bool = bool(np.any(window_velocity < vel_down_thresh_mms))
        rapid_opening: bool = bool(np.any(window_velocity > vel_up_thresh_mms))

        # A partial eyelid blink must both close and reopen quickly.
        # For a pupil drop, a quick change in either direction is sufficient.
        if partial_blink:
            rapid_motion: bool = rapid_closing and rapid_opening
        else:
            rapid_motion = rapid_closing or rapid_opening

        # Use the same measurements for the return check as for speed.
        recovery_values: np.ndarray = velocity_values

        # Look ahead for the measurement to return close to its usual value.
        recovery_stop: int = min(len(values), end_index + return_window + 1)
        recovery_window: np.ndarray = recovery_values[end_index:recovery_stop]
        valid_recovery: np.ndarray = recovery_window[~np.isnan(recovery_window)]
        local_baseline: float = float(np.nanmedian(baseline[start_index : end_index + 1]))
        if not rapid_motion or len(valid_recovery) == 0:
            continue

        recovered_enough: bool = local_baseline - np.max(valid_recovery) < return_tol_mm
        if recovered_enough:
            inferred_blinks[start_index : end_index + 1] = True

    return inferred_blinks


def _imu_correction_seconds(imu_ns: np.ndarray, correction: pd.DataFrame | np.ndarray) -> np.ndarray:
    """Match per-sample clock corrections to raw Neon timestamps as in processEyeData.m."""
    if isinstance(correction, pd.DataFrame):
        correction = correction[["timestamp [ns]", "correction [s]"]]
    pairs = np.asarray(correction, dtype=float)
    if pairs.ndim != 2 or pairs.shape[1] != 2 or not len(pairs) or not np.isfinite(pairs).all():
        raise ValueError("Expected finite IMU timestamp and correction pairs (ns, s)")

    # Keep the first correction at each timestamp. np.interp holds the nearest
    # endpoint outside the fitted interval instead of extending the drift.
    times, first = np.unique(pairs[:, 0], return_index=True)
    outside = np.count_nonzero((imu_ns < times[0]) | (imu_ns > times[-1]))
    if outside > 0.01 * len(imu_ns):
        warnings.warn(f"{outside} IMU samples lie outside the correction's time range.", stacklevel=2)
    return np.interp(imu_ns, times, pairs[first, 1])


def _counter_roll_torsion(
    imu_path: pathlib.Path,
    gaze_timestamps_ns: np.ndarray,
    static_gain: float,
    dynamic_gain: float,
    crossover_hz: float,
    rolloff_hz: float,
    imu_time_correction: pd.DataFrame | np.ndarray | None = None,
    max_torsion_deg: float = 8.0,
) -> np.ndarray:
    """Estimate ocular torsion in degrees at each retained gaze sample.

    Use the IMU roll angle for sustained head tilt and the integrated gyro
    for faster movements. Correct the IMU clock before filtering either signal.
    Clip the result at +/- max_torsion_deg, the most counter-roll the eyes can
    plausibly produce; large, fast head rolls would otherwise give more.
    """

    # Keep the gaze timeline intact even when the recording has no IMU.
    if not imu_path.is_file() or (static_gain == 0 and dynamic_gain == 0):
        return np.zeros(len(gaze_timestamps_ns))

    # Use the first retained gaze sample as time zero for both sensors.
    imu: pd.DataFrame = pd.read_csv(
        imu_path, usecols=["timestamp [ns]", "gyro y [deg/s]", "roll [deg]"],
        float_precision="round_trip",
    )
    # Match MATLAB's double-precision time origin even when HDF5 stores integer ns.
    gaze_timestamps_ns = np.asarray(gaze_timestamps_ns, dtype=np.float64)
    imu_ns = imu["timestamp [ns]"].to_numpy(dtype=float)
    imu_time_s = (imu_ns - gaze_timestamps_ns[0]) / 1e9
    if imu_time_correction is None:
        correction_path = imu_path.with_name("imu_time_correction.csv")
        if correction_path.is_file():
            imu_time_correction = pd.read_csv(correction_path)
    if imu_time_correction is None:
        warnings.warn("No IMU clock correction found. Uncorrected torsion may trail head roll by about 30 ms.",
                      stacklevel=2)
    else:
        imu_time_s += _imu_correction_seconds(imu_ns, imu_time_correction)

    gaze_time_s: np.ndarray = (gaze_timestamps_ns - gaze_timestamps_ns[0]) / 1e9

    # Keep the first measurement at each timestamp and discard missing rates
    # before estimating the usual interval between IMU samples.
    time_s, first_indices = np.unique(imu_time_s, return_index=True)
    rate: np.ndarray = imu["gyro y [deg/s]"].to_numpy(dtype=float)[first_indices]
    valid: np.ndarray = np.isfinite(time_s) & np.isfinite(rate)
    if valid.sum() < 2:
        return np.zeros(len(gaze_time_s))

    time_s = time_s[valid]
    sampling_frequency: float = 1 / np.median(np.diff(time_s))

    # Integrate on the original, uneven timeline. The filters below need
    # equally spaced samples, starting at the first usable IMU measurement.
    gyro_roll: np.ndarray = cumulative_trapezoid(rate[valid], time_s, initial=0)
    intervals: int = int(np.floor((time_s[-1] - time_s[0]) * sampling_frequency))
    uniform_time_s: np.ndarray = time_s[0] + np.arange(intervals + 1) / sampling_frequency
    gyro_roll = np.interp(uniform_time_s, time_s, gyro_roll)

    # Remove slow drift from the integrated gyro, then suppress high-frequency
    # noise. Keep the cutoff below the Nyquist frequency for slower recordings.
    high_b, high_a = butter(1, crossover_hz, btype="high", fs=sampling_frequency)
    low_b, low_a = butter(1, min(rolloff_hz, 0.45 * sampling_frequency), fs=sampling_frequency)
    dynamic: np.ndarray = lfilter(high_b, high_a, gyro_roll)
    dynamic = lfilter(low_b, low_a, dynamic)

    # The slower component comes from gravity-referenced roll. Interpolate
    # across missing tilt samples and extend the end slopes to the gyro limits.
    static: np.ndarray = np.zeros_like(dynamic)
    if static_gain != 0:
        tilt: np.ndarray = imu["roll [deg]"].to_numpy(dtype=float)[first_indices][valid]
        valid_tilt: np.ndarray = np.isfinite(tilt)
        if valid_tilt.sum() >= 2:
            tilt = interp1d(time_s[valid_tilt], tilt[valid_tilt], fill_value="extrapolate")(uniform_time_s)
            tilt -= np.median(tilt)

            # Start the filter at the initial tilt so it does not ramp up from zero.
            b, a = butter(1, crossover_hz, fs=sampling_frequency)
            static, _ = lfilter(b, a, tilt, zi=[(b[1] - a[1]) * tilt[0]])

    # Apply the two gains, limit the result to a plausible counter-roll, and
    # use zero torsion outside the IMU recording.
    torsion_deg: np.ndarray = static_gain * static + dynamic_gain * dynamic
    torsion_deg = np.clip(torsion_deg, -max_torsion_deg, max_torsion_deg)
    return np.interp(gaze_time_s, uniform_time_s, torsion_deg, left=0, right=0)


def clean_eye_data(
    raw_neon_path: str | pathlib.Path,
    processing_neon_path: str | pathlib.Path,
    verbose: bool = True,
    pupil_diameter_thresholds: tuple[float, float] = (1.5, 8.5),
    pupil_change_threshold: float = 0.25,
    aperture_change_threshold: float = 0.3,
    *,
    blink_pre_ns: int = 0,
    blink_post_ns: int = 50_000_000,
    gaze_x_upper_bound: int = 640,
    gaze_y_upper_bound: int = 480,
    gaze_spike_threshold: float = 40.0,
    dilation_samples: int = 5,
    general_max_gap: int | None = None,
    blink_max_gap: int | None = None,
    max_general_gap_s: float = 0.5,
    max_blink_gap_s: float = 5.0,
    min_inter_blink_s: float = 0.0,
    baseline_win_s: float = 3.0,
    vel_smooth_s: float = 0.015,
    drop_thresh_mm: float = 0.5,
    max_transient_s: float = 1.5,
    vel_down_thresh_mms: float = -12.0,
    vel_up_thresh_mms: float = 12.0,
    vel_pad_s: float = 0.05,
    return_win_s: float = 0.15,
    return_tol_mm: float = 0.25,
    aperture_blink_thresh_mm: float = 2.0,
    min_aperture_blink_dur_s: float = 0.04,
    ap_baseline_win_s: float = 2.0,
    ap_vel_smooth_s: float = 0.015,
    ap_drop_thresh_mm: float = 1.5,
    ap_cand_bridge_s: float = 0.025,
    ap_min_transient_s: float = 0.015,
    ap_max_transient_s: float = 0.35,
    ap_vel_down_thresh_mms: float = -35.0,
    ap_vel_up_thresh_mms: float = 25.0,
    ap_vel_pad_s: float = 0.08,
    ap_return_win_s: float = 0.2,
    ap_return_tol_mm: float = 0.75,
    smoothing_samples: int = 3,
    ocr_static_gain: float = 0.1,
    ocr_dynamic_gain: float = 0.5,
    ocr_crossover_hz: float = 0.5,
    ocr_rolloff_hz: float = 15.0,
    ocr_max_torsion_deg: float = 8.0,
    plot_output_path: str | pathlib.Path | None = None,
    imu_time_correction: pd.DataFrame | np.ndarray | None = None,
    gaze_file: str = "alternative_camera_gaze.csv",
    gaze_censor_ns: np.ndarray | None = None,
) -> tuple[pd.DataFrame, dict[str, object]]:
    """Clean eye and gaze measurements and put them on the same timeline.

    Estimate eye measurements at each gaze sample time where the recordings
    overlap. Mark unreliable values as missing using size limits, camera
    bounds, blinks, and sudden changes. Fill short gaps and smooth nearby
    values. Return pupil size, eyelid opening, gaze position, elapsed time,
    and the settings used. Also create a plot comparing raw and cleaned data.

    Args:
        raw_neon_path (str | pathlib.Path):
            Folder containing 3d_eye_states.csv, blinks.csv, and optionally imu.csv.

        processing_neon_path (str | pathlib.Path):
            Folder containing the world-camera gaze file (gaze_file).

        verbose (bool):
            Display the seven-panel raw/cleaned comparison figure when True.
            False still creates the figure in memory for a browser or caller.

        pupil_diameter_thresholds (tuple[float, float]):
            Smallest and largest accepted pupil diameters, in millimeters.

        pupil_change_threshold (float):
            Maximum pupil change per sample in millimeters.

        aperture_change_threshold (float):
            Largest allowed change in average eyelid opening between samples, in
            millimeters.

        blink_pre_ns (int):
            Extra time to exclude before each blink, in nanoseconds. Default 0:
            gaze and pupil are reliable up to the Neon blink onset.

        blink_post_ns (int):
            Extra time to exclude after each blink, in nanoseconds. Default
            50 ms: the pupil estimate settles about 50 ms after the blink ends.

        gaze_x_upper_bound (int):
            Largest accepted horizontal gaze position (x), in pixels.

        gaze_y_upper_bound (int):
            Largest accepted vertical gaze position (y), in pixels.

        gaze_spike_threshold (float):
            Unused; accepted for older code. Gaze samples during blinks are removed.

        dilation_samples (int):
            Number of samples in the window that marks neighbors of sudden changes.

        general_max_gap (int | None):
            Optional gap limit in sample positions. None uses max_general_gap_s.

        blink_max_gap (int | None):
            Optional blink gap limit in sample positions. None uses max_blink_gap_s.

        max_general_gap_s (float):
            Longest gap from lost tracking to fill, in seconds.

        max_blink_gap_s (float):
            Longest gap caused by a blink to fill, in seconds.

        min_inter_blink_s (float):
            Largest gap in seconds to join between blinks after adding extra
            time. Default 0: no joining, so measured gaze between the blinks
            of a flurry is kept.

        baseline_win_s (float):
            Time span in seconds used to estimate the usual nearby value (median).

        vel_smooth_s (float):
            Time span in seconds used to average values before measuring their speed.

        drop_thresh_mm (float):
            Minimum pupil drop below the usual nearby value in millimeters.

        max_transient_s (float):
            Maximum brief pupil drop duration in seconds.

        vel_down_thresh_mms (float):
            Threshold for how quickly pupil size decreases in millimeters/second.

        vel_up_thresh_mms (float):
            Threshold for how quickly pupil size increases in millimeters/second.

        vel_pad_s (float):
            Extra time around a pupil drop to check for fast changes in seconds.

        return_win_s (float):
            Time to wait for pupil size to return after a drop in seconds.

        return_tol_mm (float):
            Allowed difference below the usual pupil size after the drop in millimeters.

        aperture_blink_thresh_mm (float):
            Eyelid opening below which the eye is considered closed, in millimeters.

        min_aperture_blink_dur_s (float):
            Minimum sustained eyelid closure duration in seconds.

        ap_baseline_win_s (float):
            Time span in seconds used to estimate the usual nearby value (median).

        ap_vel_smooth_s (float):
            Time span in seconds used to average values before measuring their speed.

        ap_drop_thresh_mm (float):
            Minimum drop in eyelid opening below the usual nearby value in millimeters.

        ap_cand_bridge_s (float):
            Maximum gap between possible partial blinks to join, in seconds.

        ap_min_transient_s (float):
            Minimum partial-blink duration in seconds.

        ap_max_transient_s (float):
            Maximum partial-blink duration in seconds.

        ap_vel_down_thresh_mms (float):
            Threshold for how quickly the eyelid closes in millimeters/second.

        ap_vel_up_thresh_mms (float):
            Threshold for how quickly the eyelid opens in millimeters/second.

        ap_vel_pad_s (float):
            Extra time around an eyelid drop to check for fast changes in seconds.

        ap_return_win_s (float):
            Time to wait for eyelid opening to return after a drop in seconds.

        ap_return_tol_mm (float):
            Allowed difference below the usual eyelid opening after the drop in
            millimeters.

        smoothing_samples (int):
            Number of nearby samples used for smoothing; must be positive and odd.

        imu_time_correction:
            Timestamp [ns] and additive correction [s] pairs for torsion only.
            Accepts a two-column array or a table with "timestamp [ns]" and
            "correction [s]". Defaults to imu_time_correction.csv beside imu.csv.

        ocr_static_gain, ocr_dynamic_gain (float):
            Fractions of sustained and changing head roll used for ocular torsion.

        ocr_crossover_hz, ocr_rolloff_hz (float):
            Frequency separating slow and fast roll, and the upper cutoff for
            the fast component, in Hz.

        ocr_max_torsion_deg (float):
            Largest torsion magnitude allowed, in degrees. Torsion beyond it is
            clipped; 8 deg is about the range of reflexive (visually induced)
            torsion. Use np.inf for no limit.

        plot_output_path (str | pathlib.Path | None):
            Save the comparison PDF here when provided. None does not save a
            plot. Saving is independent of verbose.

        gaze_file (str):
            World-camera gaze CSV in processing_neon_path, with columns
            "timestamp [ns]", "gaze x [px]" and "gaze y [px]":
            alternative_camera_gaze.csv (egocentric mapper, the default) or
            rig_camera_gaze.csv (rig geometry, rig_gaze_mapping.py). Its
            timestamps set the cleaned timeline.

        gaze_censor_ns (np.ndarray | None):
            Neon timestamps (ns) of gaze samples to treat as invalid, like
            gaze outside the image: set to missing before gaze is filled.
            For example, samples where the two eyes' gaze disagree. None
            censors nothing.

    Returns:
        The cleaned DataFrame and a dictionary of the settings used. The first
        two columns are elapsed time in seconds and the original Neon gaze
        timestamp in int64 nanoseconds. Time zero is the first retained gaze
        sample. The remaining columns contain pupil diameter, average eyelid
        opening, left-minus-right eyelid opening (mm), gaze x and y (px), ocular
        torsion (degrees), and two Boolean masks. "blink" marks the original
        Neon blink intervals. "obscured" is the single mask of samples whose
        gaze and pupil were replaced: native and inferred blinks plus padding
        (and any joined gaps if min_inter_blink_s > 0). Across a gap that
        overlaps it, gaze holds its last valid value and steps to the next
        valid value at the sample of smallest eyelid aperture (fullest lid
        closure). Gaze is not smoothed.

    Raises:
        ValueError: Invalid window sizes, negative padding or gaps, invalid or
            unsorted timelines, no overlapping samples, or reversed blink events.

    Notes:
        Defaults follow processEyeData.m and keep every gaze sample in the
        overlapping time range. Pupil and eyelid gaps use a smooth curve through
        known values. A gaze gap that touches a blink holds the last value and
        steps to the next at the fullest lid closure; other gaze gaps use the
        nearest known value. Pupil and eyelid smoothing uses nearby median
        values; gaze is not smoothed. Left and right eyelid openings are cleaned
        separately before calculating their average and difference.

        Gap limits count the distance between the known values on either side:
        two missing samples between known values count as a distance of three.
        At recording edges, the limit counts the missing samples instead.

        The plot does not change the returned data or settings. It is created
        even when verbose=False. Use plt.gcf() to access it, and close it after
        use when processing many recordings to avoid keeping unused figures.
    """


    # Dilation and smoothing windows count whole samples and must contain at
    # least one sample for expanding marked regions and smoothing values.
    name: str
    value: float | int | np.integer | None
    for name, value in (
        ("dilation_samples", dilation_samples),
        ("smoothing_samples", smoothing_samples),
    ):

        if not isinstance(value, (int, np.integer)) or value < 1:
            raise ValueError(f"{name} must be a positive integer.")


    # An odd width puts the estimated sample at the center with equal numbers
    # of neighbors on either side.
    if smoothing_samples % 2 == 0:
        raise ValueError("smoothing_samples must be odd.")


    # Padding uses whole nanoseconds; fill limits use whole sample-index
    # distances. Negative padding would shrink or reverse blink intervals,
    # and negative gap limits have no meaningful distance interpretation.
    # Zero allows no extra blink padding or no gap filling in that fill pass.
    for name, value in (
        ("blink_pre_ns", blink_pre_ns),
        ("blink_post_ns", blink_post_ns),
        ("general_max_gap", general_max_gap),
        ("blink_max_gap", blink_max_gap),
    ):

        if value is None and name in ("general_max_gap", "blink_max_gap"):
            continue

        if not isinstance(value, (int, np.integer)) or value < 0:
            raise ValueError(f"{name} must be a nonnegative integer.")


    # Validate detector settings before loading or processing data.
    for name, value in (
        ("max_general_gap_s", max_general_gap_s),
        ("max_blink_gap_s", max_blink_gap_s),
        ("min_inter_blink_s", min_inter_blink_s),
        ("baseline_win_s", baseline_win_s),
        ("vel_smooth_s", vel_smooth_s),
        ("drop_thresh_mm", drop_thresh_mm),
        ("max_transient_s", max_transient_s),
        ("vel_down_thresh_mms", vel_down_thresh_mms),
        ("vel_up_thresh_mms", vel_up_thresh_mms),
        ("vel_pad_s", vel_pad_s),
        ("return_win_s", return_win_s),
        ("return_tol_mm", return_tol_mm),
        ("aperture_blink_thresh_mm", aperture_blink_thresh_mm),
        ("min_aperture_blink_dur_s", min_aperture_blink_dur_s),
        ("ap_baseline_win_s", ap_baseline_win_s),
        ("ap_vel_smooth_s", ap_vel_smooth_s),
        ("ap_drop_thresh_mm", ap_drop_thresh_mm),
        ("ap_cand_bridge_s", ap_cand_bridge_s),
        ("ap_min_transient_s", ap_min_transient_s),
        ("ap_max_transient_s", ap_max_transient_s),
        ("ap_vel_down_thresh_mms", ap_vel_down_thresh_mms),
        ("ap_vel_up_thresh_mms", ap_vel_up_thresh_mms),
        ("ap_vel_pad_s", ap_vel_pad_s),
        ("ap_return_win_s", ap_return_win_s),
        ("ap_return_tol_mm", ap_return_tol_mm),
    ):

        # Decreasing measurements have negative speeds; other settings must
        # be zero or positive. All settings must be actual finite numbers.
        allows_negative: bool = name in ("vel_down_thresh_mms", "ap_vel_down_thresh_mms")
        if not np.isfinite(value):
            raise ValueError(f"{name} must be finite and use a valid sign.")

        if value < 0 and not allows_negative:
            raise ValueError(f"{name} must be finite and use a valid sign.")


    # Read columns in a fixed order before converting to floating-point arrays.
    # These timestamps are large numbers. The round_trip option keeps their
    # precision when reading the CSV so they match the timestamps in MATLAB.
    eye_columns: tuple[str, ...] = (
        "timestamp [ns]",
        "pupil diameter left [mm]",
        "pupil diameter right [mm]",
        "eyelid aperture left [mm]",
        "eyelid aperture right [mm]",
    )

    eye_dataframe: pd.DataFrame = pd.read_csv(
        pathlib.Path(raw_neon_path) / "3d_eye_states.csv",
        usecols=list(eye_columns), float_precision="round_trip",
    )


    # Keep the requested column order before converting the table to numbers.
    eye_data: np.ndarray = eye_dataframe[list(eye_columns)].to_numpy(dtype=float)


    # Read gaze already mapped into the world-camera pixel coordinates.
    gaze_columns: tuple[str, ...] = (
        "timestamp [ns]", "gaze x [px]", "gaze y [px]",
    )

    gaze_dataframe: pd.DataFrame = pd.read_csv(
        pathlib.Path(processing_neon_path) / gaze_file,
        usecols=list(gaze_columns), dtype={"timestamp [ns]": np.int64}, float_precision="round_trip",
    )


    # Keep the requested column order before converting the table to numbers.
    gaze_data: np.ndarray = gaze_dataframe[list(gaze_columns)].to_numpy(dtype=float)


    # Read the start and end times of the recorded blinks.
    blink_columns: tuple[str, ...] = (
        "start timestamp [ns]", "end timestamp [ns]",
    )

    blink_dataframe: pd.DataFrame = pd.read_csv(
        pathlib.Path(raw_neon_path) / "blinks.csv",
        usecols=list(blink_columns), float_precision="round_trip",
    )


    # Keep the requested column order before converting the table to numbers.
    blink_data: np.ndarray = blink_dataframe[list(blink_columns)].to_numpy(dtype=float)


    # Extract a working copy of the mapped gaze coordinates for bounds filtering.
    bounded_gaze: np.ndarray = gaze_data[:, 1:].copy()


    # First, let's immediately set any weird gaze position to NaN.
    invalid_gaze_pos_mask: np.ndarray = (
        (bounded_gaze[:, 0] < 0)
        | (bounded_gaze[:, 0] > gaze_x_upper_bound)
        | (bounded_gaze[:, 1] < 0)
        | (bounded_gaze[:, 1] > gaze_y_upper_bound)
    )
    bounded_gaze[invalid_gaze_pos_mask] = np.nan


    # Treat requested samples (for example, binocular disagreement) the same way.
    gaze_censor_mask: np.ndarray = np.zeros(len(bounded_gaze), dtype=bool)
    if gaze_censor_ns is not None:
        gaze_censor_mask = np.isin(
            gaze_dataframe["timestamp [ns]"].to_numpy(), np.asarray(gaze_censor_ns, dtype=np.int64)
        )
        bounded_gaze[gaze_censor_mask] = np.nan


    # Extract the sensor timelines after filtering gaze positions.
    eye_timestamps_ns: np.ndarray = eye_data[:, 0]
    gaze_timestamps_ns: np.ndarray = gaze_data[:, 0]
    raw_eye_measurements: np.ndarray = eye_data[:, 1:]


    # Start where the later recording begins, and stop where the earlier
    # recording ends. Both sensors have data during this shared period.
    overlap_start_ns: float = max(gaze_timestamps_ns[0], eye_timestamps_ns[0])
    overlap_end_ns: float = min(gaze_timestamps_ns[-1], eye_timestamps_ns[-1])
    valid_gaze_timestamp_mask: np.ndarray = (
        (gaze_timestamps_ns >= overlap_start_ns)
        & (gaze_timestamps_ns <= overlap_end_ns)
    )


    # Keep only gaze samples in that shared period.
    valid_gaze_timestamps_ns: np.ndarray = gaze_timestamps_ns[valid_gaze_timestamp_mask]
    if not len(valid_gaze_timestamps_ns):
        raise ValueError("Eye and gaze timelines have no overlapping gaze samples.")


    # Express time in seconds relative to the first retained gaze sample.
    relative_timestamps_s: np.ndarray = (valid_gaze_timestamps_ns - valid_gaze_timestamps_ns[0]) / 1e9
    if len(relative_timestamps_s) < 2 or np.any(np.diff(relative_timestamps_s) <= 0):
        raise ValueError("At least two strictly increasing gaze timestamps are required.")


    # Estimate samples per second from the usual time between gaze samples.
    # Use this to convert the gap limits from seconds to sample counts.
    time_between_samples: np.ndarray = np.diff(relative_timestamps_s)
    sampling_frequency: float = 1 / float(np.median(time_between_samples))
    if general_max_gap is None:
        general_max_gap = _round(float(max_general_gap_s * sampling_frequency))

    if blink_max_gap is None:
        blink_max_gap = _round(float(max_blink_gap_s * sampling_frequency))


    # Allocate one row per gaze sample and one column per eye measurement.
    eye_channel_names: tuple[str, ...] = eye_columns[1:]
    interpolated_eye_measurements: np.ndarray = np.empty(
        (len(valid_gaze_timestamps_ns), len(eye_channel_names)), dtype=float
    )


    # Estimate each eye measurement at the gaze sample times. If the times
    # match, keep the measured value. Otherwise, use a straight line between
    # the two surrounding eye measurements to estimate the value in between.
    column_index: int
    column_name: str
    for column_index, column_name in enumerate(eye_channel_names):

        channel_values: np.ndarray = raw_eye_measurements[:, column_index]
        interpolated_eye_measurements[:, column_index] = np.interp(
            valid_gaze_timestamps_ns, eye_timestamps_ns, channel_values
        )


    # Look up the adjacent pupil channels by name. A slice keeps this as a
    # view, so bounds filtering also updates the interpolated measurements.
    pupil_columns: slice = slice(
        eye_channel_names.index("pupil diameter left [mm]"),
        eye_channel_names.index("pupil diameter right [mm]") + 1,
    )
    pupils: np.ndarray = interpolated_eye_measurements[:, pupil_columns]


    # Remove pupil sizes outside the smallest and largest accepted values.
    minimum_pupil_diameter: float
    maximum_pupil_diameter: float
    minimum_pupil_diameter, maximum_pupil_diameter = pupil_diameter_thresholds
    invalid_pupil_diameter_mask: np.ndarray = (
        (pupils < minimum_pupil_diameter) | (pupils > maximum_pupil_diameter)
    )
    pupils[invalid_pupil_diameter_mask] = np.nan


    # Keep filtered gaze aligned with the retained output timestamps.
    bounded_gaze = bounded_gaze[valid_gaze_timestamp_mask]


    # Extract the start of each unpadded blink event.
    blink_start_timestamps_ns: np.ndarray = blink_data[:, 0]


    # Extract the corresponding end of each blink event.
    blink_end_timestamps_ns: np.ndarray = blink_data[:, 1]
    if np.any(blink_end_timestamps_ns < blink_start_timestamps_ns):
        raise ValueError("Blink end timestamps must not precede their starts.")


    # Extend each blink interval to include the configured time before and
    # after the event. All interval boundaries remain in nanoseconds.
    padded_blink_starts_ns: np.ndarray = blink_start_timestamps_ns - blink_pre_ns
    padded_blink_ends_ns: np.ndarray = blink_end_timestamps_ns + blink_post_ns


    # Allocate an array that will represent a mask of gaze measurements that are during blinks
    padded_blinks: np.ndarray = np.zeros(len(valid_gaze_timestamps_ns), dtype=bool)


    # Mark gaze samples inside each extended blink interval.
    start_ns: np.floating
    end_ns: np.floating
    for start_ns, end_ns in zip(padded_blink_starts_ns, padded_blink_ends_ns):

        padded_blinks |= (
            (valid_gaze_timestamps_ns >= start_ns)
            & (valid_gaze_timestamps_ns <= end_ns)
        )


    # Leave the combined diameter as NaN when both eyes are missing.
    combined_pupil: np.ndarray = np.full(len(pupils), np.nan)
    has_valid_pupil: np.ndarray = np.any(~np.isnan(pupils), axis=1)


    # Average left and right diameters, ignoring a missing eye. If only one
    # eye is available, use its diameter. Skip rows with both eyes missing
    # to avoid an empty-mean warning.
    combined_pupil[has_valid_pupil] = np.nanmean(pupils[has_valid_pupil], axis=1)


    # Average the two eyelid openings to look for sudden changes.
    aperture_columns: slice = slice(
        eye_channel_names.index("eyelid aperture left [mm]"),
        eye_channel_names.index("eyelid aperture right [mm]") + 1,
    )
    apertures: np.ndarray = interpolated_eye_measurements[:, aperture_columns]
    combined_aperture: np.ndarray = np.full(len(apertures), np.nan)
    has_valid_aperture: np.ndarray = np.any(~np.isnan(apertures), axis=1)


    # Average left and right apertures, using the available eye if one is
    # missing. Leave rows with both eyes missing as NaN and skip their mean
    # calculation to avoid an empty-mean warning.
    combined_aperture[has_valid_aperture] = np.nanmean(
        apertures[has_valid_aperture], axis=1
    )


    # Infer missed blinks in the same sequence as MATLAB. Each stage excludes
    # the already-padded events before looking for additional candidates.
    pupil_blinks: np.ndarray = _detect_transient_blinks(
        combined_pupil, padded_blinks, relative_timestamps_s, sampling_frequency,
        baseline_win_s=baseline_win_s, vel_smooth_s=vel_smooth_s,
        drop_thresh_mm=drop_thresh_mm, min_transient_s=0.0,
        max_transient_s=max_transient_s, vel_down_thresh_mms=vel_down_thresh_mms,
        vel_up_thresh_mms=vel_up_thresh_mms, vel_pad_s=vel_pad_s,
        return_win_s=return_win_s, return_tol_mm=return_tol_mm,
    )
    padded_blinks |= _pad_events(pupil_blinks, valid_gaze_timestamps_ns, blink_pre_ns, blink_post_ns)

    closed_lid_blinks: np.ndarray = np.zeros(len(padded_blinks), dtype=bool)
    closure_boundaries: np.ndarray = find_event_start_ends(
        (~padded_blinks) & (combined_aperture < aperture_blink_thresh_mm)
    )
    start_index: np.integer
    end_index: np.integer
    for start_index, end_index in closure_boundaries:

        duration_s: float = relative_timestamps_s[end_index] - relative_timestamps_s[start_index] + 1 / sampling_frequency
        if duration_s >= min_aperture_blink_dur_s:
            closed_lid_blinks[start_index : end_index + 1] = True

    padded_blinks |= _pad_events(closed_lid_blinks, valid_gaze_timestamps_ns, blink_pre_ns, blink_post_ns)

    partial_blinks: np.ndarray = _detect_transient_blinks(
        combined_aperture, padded_blinks, relative_timestamps_s, sampling_frequency,
        baseline_win_s=ap_baseline_win_s, vel_smooth_s=ap_vel_smooth_s,
        drop_thresh_mm=ap_drop_thresh_mm, min_transient_s=ap_min_transient_s,
        max_transient_s=ap_max_transient_s, vel_down_thresh_mms=ap_vel_down_thresh_mms,
        vel_up_thresh_mms=ap_vel_up_thresh_mms, vel_pad_s=ap_vel_pad_s,
        return_win_s=ap_return_win_s, return_tol_mm=ap_return_tol_mm,
        partial_blink=True, candidate_bridge_s=ap_cand_bridge_s,
    )
    padded_blinks |= _pad_events(partial_blinks, valid_gaze_timestamps_ns, blink_pre_ns, blink_post_ns)
    merged_blinks: np.ndarray = _bridge_short_gaps(
        padded_blinks, _round(float(min_inter_blink_s * sampling_frequency))
    )


    # The working columns retain each aperture separately through smoothing.
    signal_columns: tuple[str, ...] = (
        "pupil diameter [mm]",
        "eyelid aperture left [mm]",
        "eyelid aperture right [mm]",
        "gaze x [px]",
        "gaze y [px]",
    )
    signals: np.ndarray = np.column_stack((combined_pupil, apertures, bounded_gaze))


    # The combined signals have a different column order from the eye CSV.
    # Resolve their indices from their own names for masking and summaries.
    pupil_column: int = signal_columns.index("pupil diameter [mm]")
    left_aperture_column: int = signal_columns.index("eyelid aperture left [mm]")
    right_aperture_column: int = signal_columns.index("eyelid aperture right [mm]")
    signal_aperture_columns: slice = slice(left_aperture_column, right_aperture_column + 1)
    physiology_columns: slice = slice(pupil_column, right_aperture_column + 1)
    signal_gaze_columns: slice = slice(
        signal_columns.index("gaze x [px]"),
        signal_columns.index("gaze y [px]") + 1,
    )


    # Keep a copy of the measurements before removing blink and spike samples
    # so the final plot can show what changed.
    before_masking: np.ndarray = signals.copy()


    # Measure each sample's absolute change from the previous sample.
    # The first sample has no predecessor, so its change is set to zero.
    absolute_pupil_changes: np.ndarray = np.zeros_like(combined_pupil)
    absolute_pupil_changes[1:] = np.abs(np.diff(combined_pupil))

    absolute_aperture_changes: np.ndarray = np.zeros_like(combined_aperture)
    absolute_aperture_changes[1:] = np.abs(np.diff(combined_aperture))


    # Mark a sudden change when pupil size or eyelid opening changes too much.
    pupil_spike: np.ndarray = absolute_pupil_changes > pupil_change_threshold
    aperture_spike: np.ndarray = absolute_aperture_changes > aperture_change_threshold
    physio_spike: np.ndarray = pupil_spike | aperture_spike


    # Also exclude nearby samples around sudden pupil or eyelid changes.
    # Blink intervals already include their extra time and short gaps.
    physio_spike_dilated: np.ndarray = maximum_filter1d(
        physio_spike, dilation_samples, mode="constant", cval=0
    )
    invalid_physio_mask: np.ndarray = merged_blinks | physio_spike_dilated
    invalid_gaze_mask: np.ndarray = merged_blinks


    # Replace unreliable pupil and eyelid values with NaN (missing).
    signals[invalid_physio_mask, physiology_columns] = np.nan


    # Remove gaze throughout every merged blink interval.
    signals[invalid_gaze_mask, signal_gaze_columns] = np.nan


    # Fill missing pupil and eyelid values at either end with the closest
    # known value. This matches Geoff's MATLAB code and avoids extending a
    # curve beyond the measured data. There is no size limit for these edge
    # gaps. Gaps inside the recording are handled separately below.
    column: int
    for column in range(physiology_columns.start, physiology_columns.stop):

        # This view lets us update the channel directly in signals.
        channel_values: np.ndarray = signals[:, column]
        valid_sample_mask: np.ndarray = ~np.isnan(channel_values)

        # np.where returns the indices where the mask is True. Take the first
        # result because this channel has only one dimension.
        valid_sample_indices: np.ndarray = np.where(valid_sample_mask)[0]

        # A channel with no observations has no value to carry to its edges.
        if valid_sample_indices.size == 0:
            continue

        first_valid_index: int = int(valid_sample_indices[0])
        last_valid_index: int = int(valid_sample_indices[-1])

        # Fill everything after the last observation with that observation.
        channel_values[last_valid_index + 1 :] = channel_values[last_valid_index]

        # Fill everything before the first observation with that observation.
        channel_values[:first_valid_index] = channel_values[first_valid_index]


    # Start with the unreliable values removed, then fill short gaps.
    filled_signals: np.ndarray = signals.copy()
    for column in range(len(signal_columns)):

        # Gaze holds its last value across a blink and steps to the next value
        # at the fullest lid closure, so any gaze shift falls where the lid
        # hides the image. combined_aperture is still the unmasked mean here.
        if signal_columns[column] in ("gaze x [px]", "gaze y [px]"):
            filled_signals[:, column] = _fill_gaze_hold_step(
                signals[:, column], merged_blinks, combined_aperture,
                general_max_gap, blink_max_gap,
            )
            continue

        # Fill pupil and eyelid gaps with a curve.
        method: str = "pchip"

        # Fill up to the blink cap, then reject entire long gaps that never
        # overlap a blink. A partly overlapping gap uses the blink cap for its
        # whole length, matching imputeWithBlinkCap in MATLAB.
        filled_signals[:, column] = _fill_missing(signals[:, column], method, blink_max_gap)
        gap_boundaries: np.ndarray = find_event_start_ends(np.isnan(signals[:, column]))
        gap_start: np.integer
        gap_end: np.integer
        for gap_start, gap_end in gap_boundaries:

            gap_length: int = gap_end - gap_start + 1
            overlaps_blink: bool = bool(np.any(merged_blinks[gap_start : gap_end + 1]))
            if gap_length > general_max_gap and not overlaps_blink:
                filled_signals[gap_start : gap_end + 1, column] = np.nan


    # Smooth pupil and eyelid measurements with nearby medians. Gaze is not
    # smoothed, which keeps the step at lid closure sharp.
    smoothed_aperture_still_separate: np.ndarray = _smooth_signals(filled_signals, smoothing_samples)


    # Calculate mean aperture and left-minus-right from the separate eye channels.
    smoothed_apertures: np.ndarray = smoothed_aperture_still_separate[:, signal_aperture_columns]
    has_valid_smoothed_aperture: np.ndarray = np.any(
        ~np.isnan(smoothed_apertures), axis=1
    )
    combined_aperture: np.ndarray = np.full(len(smoothed_aperture_still_separate), np.nan)


    # Average the available eyes. One missing eye uses the other eye's value;
    # two missing eyes stay NaN without an empty-mean warning.
    combined_aperture[has_valid_smoothed_aperture] = np.nanmean(
        smoothed_apertures[has_valid_smoothed_aperture], axis=1
    )
    aperture_difference: np.ndarray = (
        smoothed_aperture_still_separate[:, left_aperture_column] - smoothed_aperture_still_separate[:, right_aperture_column]
    )


    # Build a separate output matrix with pupil, mean aperture, aperture
    # difference, and gaze x/y. Keep the independently smoothed eyes intact.
    smoothed_final_data: np.ndarray = np.column_stack(
        (
            smoothed_aperture_still_separate[:, pupil_column],
            combined_aperture,
            aperture_difference,
            smoothed_aperture_still_separate[:, signal_gaze_columns],
        )
    )


    # Always create the comparison in memory. Display and saving are independent:
    # verbose controls display, while a non-None output path requests a PDF.
    # Average the available eyelid measurements. Leave a row missing when
    # neither eye has a measurement, just as in the cleaned output above.
    raw_apertures: np.ndarray = before_masking[:, signal_aperture_columns]
    has_raw_aperture: np.ndarray = np.any(~np.isnan(raw_apertures), axis=1)
    raw_aperture_mean: np.ndarray = np.full(len(raw_apertures), np.nan)
    raw_aperture_mean[has_raw_aperture] = np.nanmean(
        raw_apertures[has_raw_aperture], axis=1
    )


    # Match the raw values shown by MATLAB. Include gaze outside the camera
    # image so the plot shows why those samples were removed.
    plot_raw: np.ndarray = np.column_stack(
        (
            before_masking[:, pupil_column],
            raw_aperture_mean,
            before_masking[:, left_aperture_column] - before_masking[:, right_aperture_column],
            gaze_data[valid_gaze_timestamp_mask, 1:],
        )
    )


    # Keep the original Neon blink intervals on the same timeline as the cleaned gaze.
    raw_blinks: np.ndarray = np.zeros(len(valid_gaze_timestamps_ns), dtype=bool)
    for start_ns, end_ns in zip(blink_start_timestamps_ns, blink_end_timestamps_ns):

        within_blink: np.ndarray = (
            (valid_gaze_timestamps_ns >= start_ns)
            & (valid_gaze_timestamps_ns <= end_ns)
        )
        raw_blinks[within_blink] = True

    # Estimate torsion at exactly the timestamps used for the cleaned gaze.
    torsion_deg: np.ndarray = _counter_roll_torsion(
        pathlib.Path(raw_neon_path) / "imu.csv", valid_gaze_timestamps_ns,
        ocr_static_gain, ocr_dynamic_gain, ocr_crossover_hz, ocr_rolloff_hz,
        imu_time_correction=imu_time_correction,
        max_torsion_deg=ocr_max_torsion_deg,
    )

    _plot_summary(
        relative_timestamps_s,
        plot_raw,
        smoothed_final_data,
        raw_blinks,
        torsion_deg=torsion_deg,
        event_masks={
            "Merged Blink Mask": merged_blinks,
            "Inferred (Pupil)": pupil_blinks,
            "Closed Aperture": closed_lid_blinks,
            "Aperture Transient": partial_blinks,
            "Gaze OOB": invalid_gaze_pos_mask[valid_gaze_timestamp_mask],
        },
        gaze_bounds=(gaze_x_upper_bound, gaze_y_upper_bound),
        plot_output_path=plot_output_path,
        verbose=verbose,
    )


    # Record the effective cleaning settings alongside the returned data.
    metadata: dict[str, object] = {
        "pupil_diameter_thresholds": pupil_diameter_thresholds,
        "pupil_change_threshold": pupil_change_threshold,
        "aperture_change_threshold": aperture_change_threshold,
        "blink_pre_ns": blink_pre_ns,
        "blink_post_ns": blink_post_ns,
        "gaze_x_upper_bound": gaze_x_upper_bound,
        "gaze_y_upper_bound": gaze_y_upper_bound,
        "gaze_spike_threshold": gaze_spike_threshold,
        "dilation_samples": dilation_samples,
        "general_max_gap": general_max_gap,
        "blink_max_gap": blink_max_gap,
        "smoothing_samples": smoothing_samples,
        "gaze_fill": "hold, then step at minimum eyelid aperture within blinks; nearest otherwise; not smoothed",
        "ocr_static_gain": ocr_static_gain,
        "ocr_dynamic_gain": ocr_dynamic_gain,
        "ocr_crossover_hz": ocr_crossover_hz,
        "ocr_rolloff_hz": ocr_rolloff_hz,
        "ocr_max_torsion_deg": ocr_max_torsion_deg,
        "max_general_gap_s": max_general_gap_s,
        "max_blink_gap_s": max_blink_gap_s,
        "min_inter_blink_s": min_inter_blink_s,
        "baseline_win_s": baseline_win_s,
        "vel_smooth_s": vel_smooth_s,
        "drop_thresh_mm": drop_thresh_mm,
        "max_transient_s": max_transient_s,
        "vel_down_thresh_mms": vel_down_thresh_mms,
        "vel_up_thresh_mms": vel_up_thresh_mms,
        "vel_pad_s": vel_pad_s,
        "return_win_s": return_win_s,
        "return_tol_mm": return_tol_mm,
        "aperture_blink_thresh_mm": aperture_blink_thresh_mm,
        "min_aperture_blink_dur_s": min_aperture_blink_dur_s,
        "ap_baseline_win_s": ap_baseline_win_s,
        "ap_vel_smooth_s": ap_vel_smooth_s,
        "ap_drop_thresh_mm": ap_drop_thresh_mm,
        "ap_cand_bridge_s": ap_cand_bridge_s,
        "ap_min_transient_s": ap_min_transient_s,
        "ap_max_transient_s": ap_max_transient_s,
        "ap_vel_down_thresh_mms": ap_vel_down_thresh_mms,
        "ap_vel_up_thresh_mms": ap_vel_up_thresh_mms,
        "ap_vel_pad_s": ap_vel_pad_s,
        "ap_return_win_s": ap_return_win_s,
        "ap_return_tol_mm": ap_return_tol_mm,
        "sampling_frequency_hz": sampling_frequency,
        "gaze_file": gaze_file,
        "gaze_censored_samples": int(gaze_censor_mask[valid_gaze_timestamp_mask].sum()),
        "date_generated": datetime.now(timezone.utc).isoformat(),
        "date_settings_changed": None,
    }


    # Keep the original Neon timestamp for each gaze sample retained by the cleaner.
    retained_gaze_ns: np.ndarray = gaze_dataframe.loc[valid_gaze_timestamp_mask, "timestamp [ns]"].to_numpy()

    cleaned_data: pd.DataFrame = pd.DataFrame({
        "time [s]": relative_timestamps_s,
        "timestamp [ns]": retained_gaze_ns,
        "pupil diameter [mm]": smoothed_final_data[:, 0],
        "eyelid aperture [mm]": smoothed_final_data[:, 1],
        "eyelid aperture difference [mm]": smoothed_final_data[:, 2],
        "gaze x [px]": smoothed_final_data[:, 3],
        "gaze y [px]": smoothed_final_data[:, 4],
        "torsion [deg]": torsion_deg,
        "blink": raw_blinks,
        "obscured": merged_blinks,
    })

    return cleaned_data, metadata


def _plot_summary(
    time: np.ndarray,
    raw: np.ndarray,
    cleaned: np.ndarray,
    raw_blinks: np.ndarray,
    plot_output_path: str | pathlib.Path | None = None,
    *,
    verbose: bool = True,
    torsion_deg: np.ndarray,
    event_masks: dict[str, np.ndarray] | None = None,
    gaze_bounds: tuple[int, int] = (640, 480),
) -> Figure:
    """Plot raw and cleaned measurements together in seven panels.

    Use the same time axis for all panels so changes in eye measurements,
    gaze, and blink events can be compared. Optionally save or show the plot.

    Args:
        time (np.ndarray):
            Elapsed sample times in seconds.

        raw (np.ndarray):
            N rows of pupil size, mean eyelid opening, left-minus-right opening,
            and gaze x/y, before removing unreliable eye measurements.

        cleaned (np.ndarray):
            N rows of cleaned measurements in the same five-column order as raw.

        raw_blinks (np.ndarray):
            Array with True during recorded blinks, before adding extra time.

        plot_output_path (str | pathlib.Path | None):
            Path for saving a PDF of the plot. None leaves it unsaved.

        verbose (bool):
            Display the figure when True; browser previews display it themselves.

        torsion_deg (np.ndarray):
            Estimated ocular torsion at each gaze sample in degrees.

        event_masks (dict[str, np.ndarray] | None):
            Optional True/False event arrays with keys Merged Blink Mask, Inferred
            (Pupil),
            Closed Aperture, Aperture Transient, and Gaze OOB (outside camera bounds).

        gaze_bounds (tuple[int, int]):
            Upper horizontal and vertical gaze bounds in pixels.

    Returns:
        The Matplotlib figure; showing it lets the calling code keep running.

    Notes:
        Panels show pupil size, average eyelid opening, left-minus-right eyelid
        opening, horizontal gaze, vertical gaze, torsion, and blink events. The last panel
        compares recorded blinks with detected blinks and out-of-bounds gaze when
        those extra masks are provided. Gaze axes use the camera's pixel limits.
    """


    # Label each panel with the physical signal it displays.
    titles: tuple[str, ...] = (
        "Pupil Diameter",
        "Mean Eyelid Aperture (L/R Combined)",
        "Eyelid Aperture Difference (Left - Right)",
        "Gaze X",
        "Gaze Y",
        "Ocular Torsion",
        "Blink Events and Out-of-Bounds Gaze",
    )


    # Associate each signal panel with its measurement units.
    units: tuple[str, ...] = (
        "Diameter [mm]",
        "Aperture [mm]",
        "Difference [mm]",
        "Position [px]",
        "Position [px]",
        "Torsion [deg]",
        "Blink Active",
    )
    figure: Figure
    axes: np.ndarray


    # Create seven aligned panels sharing the same time axis.
    figure, axes = plt.subplots(
        7, 1, figsize=(18, 13), sharex=True, constrained_layout=True
    )
    figure.suptitle("Eye Data Processing: Raw vs Cleaned", fontsize=12, fontweight="bold")
    column: int
    axis: Axes
    for column, axis in enumerate(axes[:5]):

        axis.plot(time, raw[:, column], "k.", markersize=3, label="Raw")
        axis.plot(time, cleaned[:, column], "r-", linewidth=1, label="Cleaned")

    axes[5].plot(time, torsion_deg, "b-", linewidth=1, label="Estimated torsion")
    axes[6].plot(time, raw_blinks.astype(float), "k-", linewidth=1.5, label="Native (blinks.csv)")
    if event_masks is not None:

        # Shade the full set of excluded blink samples, then draw each
        # source separately to show why those samples were marked.
        axes[6].fill_between(
            time, event_masks["Merged Blink Mask"].astype(float),
            color=(0.85, 0.90, 1.0), label="Obscured",
        )
        event_colors: tuple[tuple[str, str], ...] = (
            ("Inferred (Pupil)", "r"),
            ("Closed Aperture", "g"),
            ("Aperture Transient", "m"),
            ("Gaze OOB", "b"),
        )
        name: str
        color: str
        for name, color in event_colors:

            axes[6].plot(
                time, event_masks[name].astype(float),
                color=color, linewidth=1.2, label=name,
            )


    upper_bound: int
    for axis, upper_bound in zip(axes[3:5], gaze_bounds):

        axis.axhline(0, color="b", linestyle="--", linewidth=0.8)
        axis.axhline(upper_bound, color="b", linestyle="--", linewidth=0.8)
        axis.set_ylim(0, upper_bound)

    axes[6].set_ylim(-0.1, 1.1)
    axes[6].set_xlabel("Time [s]")
    title: str
    unit: str
    for axis, title, unit in zip(axes, titles, units):

        axis.set_title(title, fontweight="bold")
        axis.set_ylabel(unit)
        axis.grid(alpha=0.3)
        axis.tick_params(axis="x", labelbottom=True, direction="in")
        axis.tick_params(axis="y", direction="in")
        axis.spines[["top", "right"]].set_visible(False)
        axis.margins(x=0)

        # Keep each legend beside its panel so it does not cover the data.
        # The constrained layout leaves room for these legends when saving too.
        axis.legend(
            loc="upper left", bbox_to_anchor=(1.01, 1),
            fontsize="small", framealpha=1, fancybox=False,
        )

    figure.set_label("Eye Data Processing: Raw vs Cleaned")


    # Create the PDF destination folder if this is its first output.
    if plot_output_path is not None:
        output_path: pathlib.Path = pathlib.Path(plot_output_path)
        output_path.parent.mkdir(parents=True, exist_ok=True)

        # Preserve line and text quality by saving the comparison as a vector PDF.
        figure.savefig(output_path, format="pdf")


    # Display the figure without stopping a notebook or batch run.
    if verbose:
        plt.show(block=False)

    return figure


def main() -> None:
    """Select recording folders, clean their eye data, and optionally save a CSV.

    Args:
        None.

    Returns:
        None.

    Notes:
        Open a folder-selection window, then clean and plot the selected data.
        The optional CSV contains the cleaned measurements. To receive the
        settings dictionary as well, call clean_eye_data directly from Python.
    """


    # Create the folder-selection window before constructing its controls.
    root: tk.Tk = tk.Tk()
    root.title("Eye Tracking · Data Cleaning")
    root.geometry("780x480")
    root.minsize(680, 440)


    # Define shared widget styles for the folder-selection interface.
    style: ttk.Style = ttk.Style(root)
    style.configure("Title.TLabel", font=("Helvetica", 22, "bold"))
    style.configure("Subtitle.TLabel", font=("Helvetica", 11))
    style.configure("Section.TLabel", font=("Helvetica", 11, "bold"))
    style.configure("Folder.TButton", padding=(12, 18))
    style.configure("Run.TButton", padding=(18, 8))


    # Store the selected raw-data folder in a Tk-managed string.
    raw_path: tk.StringVar = tk.StringVar(root, value="")


    # Store the selected mapped-gaze folder independently of the raw folder.
    mapped_path: tk.StringVar = tk.StringVar(root, value="")


    # Track the optional CSV destination chosen by the user.
    output_path: tk.StringVar = tk.StringVar(root, value="")


    # Display whether the selected inputs are ready for processing.
    status: tk.StringVar = tk.StringVar(
        root, value="Choose both input folders to continue."
    )


    # Distinguish pressing Run from closing the selection window.
    run_requested: bool = False

    def select_folder(path: tk.StringVar, title: str) -> None:
        """Choose an input folder and enable Run once both input folders are selected.

        Args:
            path (tk.StringVar):
                Text variable in the window that stores the selected folder path.

            title (str):
                Title shown above the folder chooser.

        Returns:
            None.

        Notes:
            Canceling the dialog keeps the previously selected folder.
        """

        # Open the selection dialog and retain its result for cancellation handling.
        selected: str = filedialog.askdirectory(
            parent=root,
            title=title,
            mustexist=True,
            initialdir=path.get() or str(pathlib.Path.home()),
        )
        if selected:
            path.set(selected)

        # Enable cleaning only after both input folders have been selected.
        ready: bool = bool(raw_path.get() and mapped_path.get())
        run_button.configure(state="normal" if ready else "disabled")
        status.set(
            "Ready to clean and plot."
            if ready
            else "Choose both input folders to continue."
        )

    def select_output(event: tk.Event | None = None) -> None:
        """Choose where to save the optional CSV of cleaned measurements.

        Args:
            event (tk.Event | None):
                Optional click event from the output field; not used.

        Returns:
            None.

        Notes:
            Canceling the dialog keeps the previously selected save location.
        """

        # Use the previous output selection to initialize the save dialog.
        current: pathlib.Path | None = (
            pathlib.Path(output_path.get()) if output_path.get() else None
        )

        # Open the selection dialog and retain its result for cancellation handling.
        selected: str = filedialog.asksaveasfilename(
            parent=root,
            title="Save cleaned eye data",
            initialdir=(
                str(current.parent)
                if current
                else mapped_path.get() or str(pathlib.Path.home())
            ),
            initialfile=current.name if current else "cleaned_eye_data.csv",
            defaultextension=".csv",
            filetypes=[("CSV files", "*.csv")],
        )
        if selected:
            output_path.set(selected)

    def run() -> None:
        """Record that Run was clicked and finish waiting for folder selections.

        Args:
            None.

        Returns:
            None.

        Notes:
            The main function starts cleaning after the folder-selection loop finishes.
        """
        nonlocal run_requested

        # Distinguish pressing Run from closing the selection window.
        run_requested = True
        root.quit()


    # Create the container that holds the folder and output controls.
    content: ttk.Frame = ttk.Frame(root, padding=24)
    content.pack(fill="both", expand=True)
    content.columnconfigure((0, 1), weight=1, uniform="folders")
    content.rowconfigure(3, weight=1)

    ttk.Label(content, text="Eye tracking", style="Title.TLabel").grid(
        row=0, column=0, columnspan=2, sticky="w"
    )
    ttk.Label(
        content,
        text="Select your recordings to clean and compare the signals.",
        style="Subtitle.TLabel",
    ).grid(row=1, column=0, columnspan=2, sticky="w", pady=(6, 20))

    column: int
    label: str
    path: tk.StringVar
    description: str
    for column, (label, path, description) in enumerate(
        (
            ("RAW", raw_path, "Eye states and blink exports"),
            ("MAPPED", mapped_path, "Alternative camera gaze export"),
        )
    ):

        # Group one input-folder button with its label and selected path.
        frame: ttk.Frame = ttk.Frame(
            content, padding=14, relief="groove", borderwidth=1
        )
        frame.grid(
            row=2,
            column=column,
            rowspan=2,
            sticky="nsew",
            padx=(0, 8) if column == 0 else (8, 0),
        )
        ttk.Label(frame, text=label, style="Section.TLabel").pack(anchor="w")
        ttk.Label(frame, text=description).pack(anchor="w", pady=(4, 12))

        # Bind this folder button to its own path variable and dialog title.
        box: ttk.Button = ttk.Button(
            frame,
            text="Choose folder…",
            style="Folder.TButton",
            command=partial(select_folder, path, f"Select {label} folder"),
        )
        box.pack(fill="x")
        ttk.Label(frame, textvariable=path, wraplength=290).pack(fill="x", pady=(10, 0))


    # Group the optional CSV destination controls below the inputs.
    output_frame: ttk.Frame = ttk.Frame(content)
    output_frame.grid(row=4, column=0, columnspan=2, sticky="ew", pady=(20, 0))
    output_frame.columnconfigure(0, weight=1)
    ttk.Label(output_frame, text="CSV OUTPUT · Optional", style="Section.TLabel").grid(
        row=0, column=0, columnspan=3, sticky="w", pady=(0, 8)
    )


    # Show the destination read-only so selection goes through the save dialog.
    output_entry: ttk.Entry = ttk.Entry(
        output_frame, textvariable=output_path, state="readonly"
    )
    output_entry.grid(row=1, column=0, sticky="ew")
    output_entry.bind("<Button-1>", select_output)
    ttk.Button(output_frame, text="Save as…", command=select_output).grid(
        row=1, column=1, padx=(8, 0)
    )
    ttk.Button(output_frame, text="Clear", command=partial(output_path.set, "")).grid(
        row=1, column=2, padx=(4, 0)
    )
    ttk.Label(output_frame, text="Leave blank to plot without saving a file.").grid(
        row=2, column=0, columnspan=3, sticky="w", pady=(6, 0)
    )

    ttk.Separator(content).grid(
        row=5, column=0, columnspan=2, sticky="ew", pady=(18, 12)
    )
    ttk.Label(content, textvariable=status).grid(row=6, column=0, sticky="w")


    # Keep the processing button disabled until both input folders are ready.
    run_button: ttk.Button = ttk.Button(
        content,
        text="Clean and plot",
        style="Run.TButton",
        command=run,
        state="disabled",
    )
    run_button.grid(row=6, column=1, sticky="e")
    root.protocol("WM_DELETE_WINDOW", root.quit)

    error: Exception
    try:

        root.mainloop()
        if not run_requested:
            return

        root.withdraw()

        cleaned_data, _ = clean_eye_data(
            raw_path.get(),
            mapped_path.get(),
            verbose=True,
            plot_output_path=(
                pathlib.Path(output_path.get()).with_name("eye_cleaned_vs_raw.pdf")
                if output_path.get()
                else None
            ),
        )

        if output_path.get():
            cleaned_data.to_csv(output_path.get(), index=False)

    except Exception as error:
        messagebox.showerror("Eye tracking", str(error), parent=root)
        return
    finally:
        root.destroy()

    plt.show(block=True)


if __name__ == "__main__":
    main()
