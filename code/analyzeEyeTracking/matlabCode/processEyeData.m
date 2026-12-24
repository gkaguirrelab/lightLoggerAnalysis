% =========================================================================
% Pupil Labs Data Cleaning, Imputation, Kinematic Smoothing, and OCR Routine
% =========================================================================
%
% Blink handling (proposed changes, 19 Dec 2026)
% -------------------------------------------------------------------------
% Measured on FLIC_0020 walkOutdoor (Neon raw gaze and 3d eye states,
% 484 blinks): gaze outliers rise only after the Neon blink starts and
% return to their background rate about 40 ms before it ends; pupil
% outliers return to background about 50 ms after it ends. Nothing is
% elevated before the onset. So:
%   1. Padding around blink events is 0 ms before and 50 ms after (was
%      110 ms and 160 ms).
%   2. Blink events are no longer joined across short open-eye gaps
%      (min_inter_blink_s = 0; was 0.4 s). The measured gaze between
%      blinks in a flurry is kept.
%   3. Gaze across a blink is held at its last valid value and steps to
%      the next valid value at the moment of fullest lid closure (minimum
%      eyelid aperture within the blink). Any gaze shift then falls where
%      the lid blocks the image. Gaps that do not touch a blink keep the
%      nearest-value fill (a step at the midpoint). Linear or pchip filling
%      is avoided because it would create a slow image drift that never
%      happened.
%   4. Gaze is not smoothed. (A 3-sample Savitzky-Golay filter of degree 2
%      returned the data unchanged in any case.)
%   5. The output carries two masks: blink (the Neon blink intervals) and a
%      single obscured vector (blink events, native and inferred, with the
%      padding above). Gaze and pupil are imputed within obscured.
%
% IMU clock correction for the counter-roll torsion (section 8)
% -------------------------------------------------------------------------
% The Neon IMU timestamps run about 30 ms late relative to the gaze and
% eye-state timestamps, with a slow drift. alignClocksFromRoll measures
% this. Without the correction the torsion trails head roll by that amount.
% The other cleaned vectors are on the gaze clock and need no correction.
%
% Supply the correction in one of two ways (the first found is used):
%   1. A variable imu_time_correction in the workspace before running this
%      script: a table with variables "timestamp [ns]" and
%      "correction [s]", or an n x 2 numeric matrix with those columns.
%   2. A file named params.imu_time_correction_file (default
%      imu_time_correction.csv) in the working folder, with those columns.
% The correction is matched to imu.csv by timestamp, not by row, and
% added to the IMU times. If none is found, a warning is issued and the
% IMU timestamps are used as they are.
%
% Making the correction from alignClocksFromRoll (reference "scene", the
% default), with imuTimeS built from the imu.csv timestamps in row order:
%   A = alignClocksFromRoll(imuTimeS, imu.("gyro y [deg/s]"), ...);
%   imu_time_correction = table(imu.("timestamp [ns]"), A.imuTimeS - imuTimeS, ...
%       'VariableNames', {'timestamp [ns]', 'correction [s]'});
%   writetable(imu_time_correction, 'imu_time_correction.csv');
% Use the per-sample difference, not offsetScene.fitFun: the fit is a
% function of time on the common clock, and evaluating it on another time
% origin misplaces the drift.
%
% Gaze source (section 1)
% -------------------------------------------------------------------------
% params.gaze_source picks the world-camera gaze that is cleaned:
% 'rig' (the default) reads rig_camera_gaze.csv, gaze mapped from the fixed
% rig geometry (mapGazeToWorldCamera.m, rig_gaze_mapping.py); 'mapper'
% reads alternative_camera_gaze.csv (egocentric video mapper). Both files have
% the same timestamps, so the cleaned timeline is the same either way. With
% params.censor_binocular_disagreement true, samples flagged in
% rig_camera_gaze.csv as "binocular disagreement" are treated like gaze
% outside the image (section 3). The Python pipeline also writes the other
% source's cleaned gaze and the rig flags; this script cleans one source.

% 0. Analysis Parameters, Thresholds, and Sensor Dimensions
% -------------------------------------------------------------------------
% Sensor dimensions & allowed gaze bounds [px]
params.sensor_width_px  = 640;
params.sensor_height_px = 480;
params.gaze_x_bounds_px = [0, params.sensor_width_px];
params.gaze_y_bounds_px = [0, params.sensor_height_px];

% Asymmetric blink padding [ms] (applied to pupil, eyelid aperture, & gaze)
params.blink_pad_pre_ms  = 0;    % Gaze and pupil are clean up to the Neon blink onset
params.blink_pad_post_ms = 50;   % Pupil settles about 50 ms after the Neon blink end

% Physiological pupil validity bounds [min, max] in mm
params.pupil_bounds_mm = [1.5, 8.5];

% Unflagged blink detection: non-physiological pupil transients (5b)
params.baseline_win_s      = 3.0;   % Rolling median window for local baseline [s]
params.vel_smooth_s        = 0.015; % Mild smoothing window for velocity calc [s]
params.drop_thresh_mm      = 0.50;  % Minimum apparent drop below baseline [mm]
params.max_transient_s     = 1.5;   % Max duration of a blink-like transient [s]
params.vel_down_thresh_mms = -12.0; % Non-physiological constriction speed [mm/s]
params.vel_up_thresh_mms   = 12.0;  % Non-physiological redilation speed [mm/s]
params.vel_pad_s           = 0.05;  % Window around drop edges to check velocity [s]
params.return_win_s        = 0.15;  % Window after drop to verify baseline return [s]
params.return_tol_mm       = 0.25;  % Must recover within this distance of baseline [mm]

% Unflagged blink detection: sustained low mean eyelid aperture (5c)
params.aperture_blink_thresh_mm = 2.00; % Full/near-full eyelid closure threshold [mm]
params.min_aperture_blink_dur_s = 0.04; % Minimum closure duration [s]

% Unflagged blink detection: rapid partial-blink eyelid aperture transients (5d)
params.ap_baseline_win_s      = 2.0;   % Rolling median window for open-lid baseline [s]
params.ap_vel_smooth_s        = 0.015; % Mild smoothing window for lid velocity calc [s]
params.ap_drop_thresh_mm      = 1.50;  % Minimum drop below local baseline [mm]
params.ap_cand_bridge_s       = 0.025; % Bridge brief threshold flickers inside a dip [s]
params.ap_min_transient_s     = 0.015; % Minimum partial-blink duration [s]
params.ap_max_transient_s     = 0.35;  % Max duration (excludes downward-gaze holds) [s]
params.ap_vel_down_thresh_mms = -35.0; % Rapid lid closing velocity threshold [mm/s]
params.ap_vel_up_thresh_mms   = 25.0;  % Rapid lid reopening velocity threshold [mm/s]
params.ap_vel_pad_s           = 0.08;  % Window around drop edges to check velocity [s]
params.ap_return_win_s        = 0.20;  % Window after drop to verify baseline return [s]
params.ap_return_tol_mm       = 0.75;  % Must recover within this distance of baseline [mm]

% Kinematic spike detection, mask dilation, & blink-cluster bridging
params.pupil_spike_thresh_mm    = 0.25; % Frame-to-frame pupil jump [mm]
params.aperture_spike_thresh_mm = 0.30; % Frame-to-frame aperture jump [mm]
params.spike_dilation_samples   = 5;    % Dilation window for frame-to-frame spikes [samples]
params.min_inter_blink_s        = 0;    % Bridge padded blinks separated by <= this [s]; 0 = keep open-eye gaps

% Imputation maximum gap limits [s]
params.max_general_gap_s = 0.50; % General non-blink tracking loss cap [s]
params.max_blink_gap_s   = 5.0;  % Single blink & sequential blink cluster cap [s]

% Final smoothing (pupil and eyelid aperture only; gaze is not smoothed)
params.smooth_window_samples = 3; % Median filter window [samples]

% Ocular counter-roll (OCR) torsion model parameters
% Literature values: static ~0.1, dynamic ~0.5 (set both to 0 to disable)
params.ocr_static_gain  = 0.1;  % Counter-roll gain for sustained head tilt
params.ocr_dynamic_gain = 0.5;  % Counter-roll gain for dynamic head roll
params.ocr_crossover_hz = 0.5;  % Corner frequency of complementary filters [Hz]
params.ocr_rolloff_hz   = 15.0; % Low-pass corner of dynamic term [Hz]
params.ocr_max_torsion_deg = 8.0; % Torsion is clipped at +/- this [deg]; about
                                  % the range of reflexive (visually induced)
                                  % torsion. Inf for no limit.

% IMU clock correction (see the header)
params.imu_time_correction_file = 'imu_time_correction.csv';

% World-camera gaze source (see the header): 'mapper' or 'rig'
params.gaze_source = 'rig';
params.censor_binocular_disagreement = false;

% =========================================================================
% 1. Load Data Files
% =========================================================================
opts = detectImportOptions('3d_eye_states.csv');
opts.VariableNamingRule = 'preserve';
eye_data = readtable('3d_eye_states.csv', opts);

switch params.gaze_source
    case 'mapper'
        gaze_file = 'alternative_camera_gaze.csv';
    case 'rig'
        gaze_file = 'rig_camera_gaze.csv';
    otherwise
        error('processEyeData:gazeSource', 'params.gaze_source must be ''mapper'' or ''rig''');
end
opts_gaze = detectImportOptions(gaze_file);
opts_gaze.VariableNamingRule = 'preserve';
gaze_data = readtable(gaze_file, opts_gaze);

gaze_censor_ns = zeros(0, 1);
if params.censor_binocular_disagreement
    opts_rig = detectImportOptions('rig_camera_gaze.csv');
    opts_rig.VariableNamingRule = 'preserve';
    rig_data = readtable('rig_camera_gaze.csv', opts_rig);
    gaze_censor_ns = rig_data.("timestamp [ns]")(rig_data.("binocular disagreement") > 0);
end

opts_blinks = detectImportOptions('blinks.csv');
opts_blinks.VariableNamingRule = 'preserve';
blinks_data = readtable('blinks.csv', opts_blinks);

has_imu = isfile('imu.csv');
if has_imu
    opts_imu = detectImportOptions('imu.csv');
    opts_imu.VariableNamingRule = 'preserve';
    imu_data = readtable('imu.csv', opts_imu);

    % IMU clock correction: a workspace variable, else a file, else none
    if exist('imu_time_correction', 'var') == 1
        imu_corr = imu_time_correction;
    elseif isfile(params.imu_time_correction_file)
        opts_corr = detectImportOptions(params.imu_time_correction_file);
        opts_corr.VariableNamingRule = 'preserve';
        imu_corr = readtable(params.imu_time_correction_file, opts_corr);
    else
        imu_corr = [];
        warning('processEyeData:noImuCorrection', ...
            ['No IMU clock correction found; the torsion will trail head roll by ' ...
             'the IMU clock lag (about 30 ms). See the header.']);
    end
    if istable(imu_corr)
        imu_corr = [double(imu_corr.("timestamp [ns]")), double(imu_corr.("correction [s]"))];
    end
end

% =========================================================================
% 2. Define Master Timeline & Interpolate Eye States onto Gaze Timebase
% =========================================================================
gaze_t_ns = gaze_data.("timestamp [ns]");
eye_t_ns  = eye_data.("timestamp [ns]");

valid_time_idx = (gaze_t_ns >= max(gaze_t_ns(1), eye_t_ns(1))) & ...
                 (gaze_t_ns <= min(gaze_t_ns(end), eye_t_ns(end)));

t_ns  = gaze_t_ns(valid_time_idx);
t_sec = (t_ns - t_ns(1)) / 1e9;
fs    = 1 / median(diff(t_sec), 'omitnan');

pupil_L    = interp1(eye_t_ns, eye_data.("pupil diameter left [mm]"),   t_ns, 'linear');
pupil_R    = interp1(eye_t_ns, eye_data.("pupil diameter right [mm]"),  t_ns, 'linear');
aperture_L = interp1(eye_t_ns, eye_data.("eyelid aperture left [mm]"),  t_ns, 'linear');
aperture_R = interp1(eye_t_ns, eye_data.("eyelid aperture right [mm]"), t_ns, 'linear');

% =========================================================================
% 3. Extract Gaze Data & Apply Spatial Bounds
% =========================================================================
gaze_x_raw = gaze_data.("gaze x [px]")(valid_time_idx);
gaze_y_raw = gaze_data.("gaze y [px]")(valid_time_idx);

is_gaze_oob = (gaze_x_raw < params.gaze_x_bounds_px(1)) | (gaze_x_raw > params.gaze_x_bounds_px(2)) | ...
              (gaze_y_raw < params.gaze_y_bounds_px(1)) | (gaze_y_raw > params.gaze_y_bounds_px(2));

gaze_x = gaze_x_raw;
gaze_y = gaze_y_raw;
gaze_x(is_gaze_oob) = NaN;
gaze_y(is_gaze_oob) = NaN;

% Treat censored samples (binocular disagreement) the same way
is_gaze_censored = ismember(t_ns, gaze_censor_ns);
gaze_x(is_gaze_censored) = NaN;
gaze_y(is_gaze_censored) = NaN;

% =========================================================================
% 4. Physiological Validity Bounds & Raw Snapshot
% =========================================================================
pupil_L((pupil_L < params.pupil_bounds_mm(1)) | (pupil_L > params.pupil_bounds_mm(2))) = NaN;
pupil_R((pupil_R < params.pupil_bounds_mm(1)) | (pupil_R > params.pupil_bounds_mm(2))) = NaN;

pupil_combined    = mean([pupil_L, pupil_R], 2, 'omitnan');
aperture_mean_raw = mean([aperture_L, aperture_R], 2, 'omitnan');
aperture_diff_raw = aperture_L - aperture_R;
pupil_raw         = pupil_combined;

% =========================================================================
% 5. Unified Blink Detection (Native + Pupil + Low Aperture + Lid Transients)
% =========================================================================
pad_ns_pre  = params.blink_pad_pre_ms  * 1e6;
pad_ns_post = params.blink_pad_post_ms * 1e6;

% 5a. Native blinks from blinks.csv
is_blink     = false(size(t_ns));
is_blink_raw = false(size(t_ns));
for i = 1:height(blinks_data)
    rs = blinks_data.("start timestamp [ns]")(i);
    re = blinks_data.("end timestamp [ns]")(i);
    is_blink_raw = is_blink_raw | (t_ns >= rs & t_ns <= re);
    is_blink     = is_blink     | (t_ns >= (rs - pad_ns_pre) & t_ns <= (re + pad_ns_post));
end

% 5b. Unflagged blinks from non-physiological pupil constriction/recovery
pupil_no_blink = pupil_combined;
pupil_no_blink(is_blink) = NaN;

pupil_baseline = movmedian(pupil_no_blink, max(3, round(params.baseline_win_s * fs)), 'omitnan');
pupil_vel      = gradient(movmean(pupil_no_blink, max(3, round(params.vel_smooth_s * fs)), 'omitnan'), t_sec);

is_cand_drop = (~is_blink) & ((pupil_baseline - pupil_combined) > params.drop_thresh_mm);
d_cand       = diff([false; is_cand_drop; false]);
cand_starts  = find(d_cand == 1);
cand_ends    = find(d_cand == -1) - 1;

is_blink_inferred_raw = false(size(t_ns));
vel_pad_samples = round(params.vel_pad_s * fs);
ret_win_samples = round(params.return_win_s * fs);

for i = 1:length(cand_starts)
    s_idx = cand_starts(i);
    e_idx = cand_ends(i);
    if (t_sec(e_idx) - t_sec(s_idx)) > params.max_transient_s
        continue;
    end
    w0 = max(1, s_idx - vel_pad_samples);
    w1 = min(length(t_ns), e_idx + vel_pad_samples);
    min_vel = min(pupil_vel(w0:w1), [], 'omitnan');
    max_vel = max(pupil_vel(w0:w1), [], 'omitnan');
    
    post_peak  = max(pupil_no_blink(e_idx:min(length(t_ns), e_idx + ret_win_samples)), [], 'omitnan');
    local_base = median(pupil_baseline(s_idx:e_idx), 'omitnan');
    if ((min_vel < params.vel_down_thresh_mms) || (max_vel > params.vel_up_thresh_mms)) && ...
       ~isnan(post_peak) && ((local_base - post_peak) < params.return_tol_mm)
        is_blink_inferred_raw(s_idx:e_idx) = true;
    end
end
is_blink = is_blink | padEvents(is_blink_inferred_raw, t_ns, pad_ns_pre, pad_ns_post);

% 5c. Unflagged blinks from sustained low mean eyelid aperture
is_low_ap = (~is_blink) & (aperture_mean_raw < params.aperture_blink_thresh_mm);
d_ap      = diff([false; is_low_ap; false]);
ap_starts = find(d_ap == 1);
ap_ends   = find(d_ap == -1) - 1;

is_blink_aperture_raw = false(size(t_ns));
for i = 1:length(ap_starts)
    s_idx = ap_starts(i);
    e_idx = ap_ends(i);
    if ((t_sec(e_idx) - t_sec(s_idx)) + 1/fs) >= params.min_aperture_blink_dur_s
        is_blink_aperture_raw(s_idx:e_idx) = true;
    end
end
is_blink = is_blink | padEvents(is_blink_aperture_raw, t_ns, pad_ns_pre, pad_ns_post);

% 5d. Unflagged partial blinks from rapid eyelid aperture reduction & return
ap_no_blink = aperture_mean_raw;
ap_no_blink(is_blink) = NaN;

ap_baseline = movmedian(ap_no_blink, max(3, round(params.ap_baseline_win_s * fs)), 'omitnan');
ap_vel      = gradient(movmean(aperture_mean_raw, max(3, round(params.ap_vel_smooth_s * fs)), 'omitnan'), t_sec);

% Identify candidate drops and bridge brief threshold flickers inside a single dip
is_ap_cand = (~is_blink) & ((ap_baseline - aperture_mean_raw) > params.ap_drop_thresh_mm);
is_ap_cand = bridgeShortGaps(is_ap_cand, round(params.ap_cand_bridge_s * fs)) & (~is_blink);

d_apt      = diff([false; is_ap_cand; false]);
apt_starts = find(d_apt == 1);
apt_ends   = find(d_apt == -1) - 1;

is_blink_ap_transient_raw = false(size(t_ns));
ap_vel_pad_samples = round(params.ap_vel_pad_s * fs);
ap_ret_win_samples = round(params.ap_return_win_s * fs);

for i = 1:length(apt_starts)
    s_idx = apt_starts(i);
    e_idx = apt_ends(i);
    dur_s = (t_sec(e_idx) - t_sec(s_idx)) + 1/fs;
    
    if (dur_s < params.ap_min_transient_s) || (dur_s > params.ap_max_transient_s)
        continue;
    end
    
    w0 = max(1, s_idx - ap_vel_pad_samples);
    w1 = min(length(t_ns), e_idx + ap_vel_pad_samples);
    min_vel = min(ap_vel(w0:w1), [], 'omitnan');
    max_vel = max(ap_vel(w0:w1), [], 'omitnan');
    
    post_peak  = max(aperture_mean_raw(e_idx:min(length(t_ns), e_idx + ap_ret_win_samples)), [], 'omitnan');
    local_base = median(ap_baseline(s_idx:e_idx), 'omitnan');
    
    % Require BOTH rapid closing AND rapid reopening plus recovery toward baseline
    if (min_vel < params.ap_vel_down_thresh_mms) && (max_vel > params.ap_vel_up_thresh_mms) && ...
       ~isnan(post_peak) && ((local_base - post_peak) < params.ap_return_tol_mm)
        is_blink_ap_transient_raw(s_idx:e_idx) = true;
    end
end
is_blink = is_blink | padEvents(is_blink_ap_transient_raw, t_ns, pad_ns_pre, pad_ns_post);

% Optionally bridge short inter-blink intervals. With min_inter_blink_s = 0
% (the default) nothing is bridged and measured gaze between blinks is kept.
% is_blink_merged is the single "obscured" mask returned with the output.
is_blink_merged = bridgeShortGaps(is_blink, round(params.min_inter_blink_s * fs));

% =========================================================================
% 6. Frame-to-Frame Spike Censoring & Endpoint Clamping
% =========================================================================
diff_pupil    = [0; abs(diff(pupil_combined))];
diff_aperture = [0; abs(diff(aperture_mean_raw))];

is_physio_spike = movmax((diff_pupil > params.pupil_spike_thresh_mm) | ...
                         (diff_aperture > params.aperture_spike_thresh_mm), ...
                         params.spike_dilation_samples) > 0;

physio_mask = is_blink_merged | is_physio_spike;
gaze_mask   = is_blink_merged;

pupil_combined(physio_mask) = NaN;
aperture_L(physio_mask)     = NaN;
aperture_R(physio_mask)     = NaN;
gaze_x(gaze_mask)           = NaN;
gaze_y(gaze_mask)           = NaN;

% Clamp leading/trailing NaNs so pchip does not extrapolate wildly at edges
pupil_combined = clampEdges(pupil_combined);
aperture_L     = clampEdges(aperture_L);
aperture_R     = clampEdges(aperture_R);

% =========================================================================
% 7. Gap-Aware Imputation & Final Smoothing
% =========================================================================
max_general_samples = round(params.max_general_gap_s * fs);
max_blink_samples   = round(params.max_blink_gap_s   * fs);

pupil_clean      = imputeWithBlinkCap(pupil_combined, 'pchip',   is_blink_merged, max_general_samples, max_blink_samples);
aperture_L_clean = imputeWithBlinkCap(aperture_L,     'pchip',   is_blink_merged, max_general_samples, max_blink_samples);
aperture_R_clean = imputeWithBlinkCap(aperture_R,     'pchip',   is_blink_merged, max_general_samples, max_blink_samples);
% Gaze: hold, then step at the fullest lid closure within each blink
[gaze_x_clean, gaze_y_clean] = imputeGazeHoldStep(gaze_x, gaze_y, gaze_mask, ...
    aperture_mean_raw, max_general_samples, max_blink_samples);

w = params.smooth_window_samples;
pupil_final         = medfilt1(pupil_clean,      w, 'omitnan', 'truncate');
aperture_L_final    = medfilt1(aperture_L_clean, w, 'omitnan', 'truncate');
aperture_R_final    = medfilt1(aperture_R_clean, w, 'omitnan', 'truncate');
aperture_mean_final = mean([aperture_L_final, aperture_R_final], 2, 'omitnan');
aperture_diff_final = aperture_L_final - aperture_R_final;
gaze_x_final        = gaze_x_clean;   % not smoothed: keeps the step at closure sharp
gaze_y_final        = gaze_y_clean;

% =========================================================================
% 8. Ocular Counter-Roll (OCR) Torsion from IMU
% =========================================================================
if has_imu && (params.ocr_static_gain ~= 0 || params.ocr_dynamic_gain ~= 0)
    % Times relative to the first gaze sample. Differences are taken in
    % double after subtracting t_ns(1); integer division would round to
    % whole seconds.
    imu_ns    = double(imu_data.("timestamp [ns]"));
    imu_t_sec = (imu_ns - double(t_ns(1))) / 1e9;

    % Put the IMU on the gaze clock. The correction is matched by
    % timestamp; it varies slowly, so linear interpolation is exact enough.
    if ~isempty(imu_corr)
        [corr_ns, iu] = unique(imu_corr(:, 1));
        corr_s = interp1(corr_ns, imu_corr(iu, 2), imu_ns, 'linear', NaN);
        n_out  = nnz(isnan(corr_s));
        if n_out > 0
            % IMU samples outside the correction's range take the nearest value
            corr_s(isnan(corr_s)) = interp1(corr_ns, imu_corr(iu, 2), ...
                imu_ns(isnan(corr_s)), 'nearest', 'extrap');
            if n_out > 0.01 * numel(imu_ns)
                warning('processEyeData:imuCorrectionRange', ...
                    '%d IMU samples lie outside the correction''s time range.', n_out);
            end
        end
        imu_t_sec = imu_t_sec + corr_s;
    end

    imu_roll_rate_degs = imu_data.("gyro y [deg/s]");
    imu_roll_deg       = imu_data.("roll [deg]");

    [torsion_tu, torsion_series_deg] = counterRollTorsion( ...
        imu_t_sec, imu_roll_rate_degs, imu_roll_deg, ...
        params.ocr_static_gain, params.ocr_dynamic_gain, ...
        params.ocr_crossover_hz, params.ocr_rolloff_hz, ...
        params.ocr_max_torsion_deg);

    torsion_deg_final = interp1(torsion_tu, torsion_series_deg, t_sec, 'linear', NaN);
    torsion_deg_final(isnan(torsion_deg_final)) = 0; % samples outside IMU record
else
    torsion_deg_final = zeros(size(t_sec));
end

% Masks: blink = the Neon blink intervals; obscured = blink events (native
% and inferred) with padding, the single mask within which gaze and pupil
% are imputed. These match the Python output columns "blink" and "obscured".
blink    = is_blink_raw;
obscured = is_blink_merged;

% Columns: [t_sec, pupil, aperture_mean, aperture_diff, gaze_x, gaze_y, torsion_deg, blink, obscured]
cleaned_data_matrix = [t_sec, pupil_final, aperture_mean_final, aperture_diff_final, ...
                       gaze_x_final, gaze_y_final, torsion_deg_final, double(blink), double(obscured)];

% =========================================================================
% 9. Visualization: Raw vs. Cleaned Data Vectors
% =========================================================================
figure('Name', 'Eye Data Processing: Raw vs Cleaned', 'Position', [100, 100, 800, 1600]);

subplot(7,1,1); hold on;
plot(t_sec, pupil_raw, 'k.');
plot(t_sec, pupil_final, 'r-', 'LineWidth', 1);
title('Pupil Diameter'); ylabel('Diameter [mm]');
legend('Raw', 'Cleaned', 'Location', 'best'); grid on; hold off;

subplot(7,1,2); hold on;
plot(t_sec, aperture_mean_raw, 'k.');
plot(t_sec, aperture_mean_final, 'r-', 'LineWidth', 1);
title('Mean Eyelid Aperture (L/R Combined)'); ylabel('Aperture [mm]');
grid on; hold off;

subplot(7,1,3); hold on;
plot(t_sec, aperture_diff_raw, 'k.');
plot(t_sec, aperture_diff_final, 'r-', 'LineWidth', 1);
title('Eyelid Aperture Difference (Left - Right)'); ylabel('Difference [mm]');
grid on; hold off;

subplot(7,1,4); hold on;
plot(t_sec, gaze_x_raw, 'k.');
plot(t_sec, gaze_x_final, 'r-', 'LineWidth', 1);
yline(params.gaze_x_bounds_px, 'b--', 'LineWidth', 0.8);
title('Gaze X'); ylabel('Position [px]');
ylim([0 params.sensor_width_px]); grid on; hold off;

subplot(7,1,5); hold on;
plot(t_sec, gaze_y_raw, 'k.');
plot(t_sec, gaze_y_final, 'r-', 'LineWidth', 1);
yline(params.gaze_y_bounds_px, 'b--', 'LineWidth', 0.8);
title('Gaze Y'); ylabel('Position [px]');
ylim([0 params.sensor_height_px]); grid on; hold off;

subplot(7,1,6); hold on;
plot(t_sec, torsion_deg_final, 'b-', 'LineWidth', 1);
title('Estimated Ocular Counter-Roll Torsion'); ylabel('Torsion [deg]');
grid on; hold off;

subplot(7,1,7); hold on;
area(t_sec, double(is_blink_merged), 'FaceColor', [0.85 0.90 1.0], 'EdgeColor', 'none');
plot(t_sec, is_blink_raw, 'k-', 'LineWidth', 1.5);
plot(t_sec, is_blink_inferred_raw, 'r-', 'LineWidth', 1.5);
plot(t_sec, is_blink_aperture_raw, 'g-', 'LineWidth', 1.2);
plot(t_sec, is_blink_ap_transient_raw, 'm-', 'LineWidth', 1.2);
plot(t_sec, is_gaze_oob, 'b-', 'LineWidth', 1.0);
title('Events (Shaded: Merged Blink, K: Native, R: Pupil, G: Closed Lid, M: Lid Transient, B: Gaze OOB)');
xlabel('Time [s]'); ylabel('Active');
legend('Merged Blink Mask', 'Native (blinks.csv)', 'Inferred (Pupil)', 'Closed Aperture', 'Aperture Transient', 'Gaze OOB', 'Location', 'best');
ylim([-0.1 1.1]); grid on; hold off;

% =========================================================================
% Local Helper Functions
% =========================================================================
function padded = padEvents(mask, t_ns, pad_pre_ns, pad_post_ns)
    padded = false(size(mask));
    d = diff([false; mask(:); false]);
    starts = find(d == 1);
    ends   = find(d == -1) - 1;
    for k = 1:length(starts)
        padded = padded | (t_ns >= (t_ns(starts(k)) - pad_pre_ns) & ...
                           t_ns <= (t_ns(ends(k))   + pad_post_ns));
    end
end

function bridged = bridgeShortGaps(mask, max_gap_samples)
    bridged = mask;
    d = diff([true; bridged(:); true]);
    gap_starts = find(d == -1);
    gap_ends   = find(d == 1) - 1;
    for k = 1:length(gap_starts)
        if gap_starts(k) > 1 && gap_ends(k) < length(bridged) && ...
           (gap_ends(k) - gap_starts(k) + 1) <= max_gap_samples
            bridged(gap_starts(k):gap_ends(k)) = true;
        end
    end
end

function vec = clampEdges(vec)
    first_idx = find(~isnan(vec), 1, 'first');
    last_idx  = find(~isnan(vec), 1, 'last');
    if ~isempty(first_idx)
        vec(1:first_idx-1) = vec(first_idx);
        vec(last_idx+1:end)  = vec(last_idx);
    end
end

function filled = imputeWithBlinkCap(vec, method, blink_mask, max_general_samples, max_blink_samples)
    filled = fillmissing(vec, method, 'MaxGap', max_blink_samples);
    is_nan = isnan(vec);
    d = diff([false; is_nan(:); false]);
    nan_starts = find(d == 1);
    nan_ends   = find(d == -1) - 1;
    for k = 1:length(nan_starts)
        s = nan_starts(k);
        e = nan_ends(k);
        if (e - s + 1) > max_general_samples && ~any(blink_mask(s:e))
            filled(s:e) = NaN;
        end
    end
end

function [gx_out, gy_out] = imputeGazeHoldStep(gx, gy, blink_mask, aperture, max_general_samples, max_blink_samples)
    % Fill gaze gaps. A gap that overlaps blink_mask holds the last valid
    % gaze and steps to the next valid gaze at the sample of minimum eyelid
    % aperture among the gap's blink samples (fullest closure); without a
    % finite aperture there it steps at the midpoint. Other gaps take the
    % nearest valid value (ties go to the later sample). Gap limits follow
    % imputeWithBlinkCap: an interior gap is filled if the distance between
    % its neighbours (length + 1) is <= max_blink_samples, an edge gap if its
    % length is; a gap longer than max_general_samples that does not touch a
    % blink stays NaN. x and y are NaN together after masking, but each is
    % filled from its own neighbours.
    gx_out = fillOne(gx);
    gy_out = fillOne(gy);

    function out = fillOne(v)
        out = v;
        n = numel(v);
        d = diff([false; isnan(v(:)); false]);
        g0 = find(d == 1);
        g1 = find(d == -1) - 1;
        for k = 1:numel(g0)
            s = g0(k); e = g1(k);
            hasL = s > 1; hasR = e < n;
            len  = e - s + 1;
            dist = len + double(hasL && hasR);
            inBlink = any(blink_mask(s:e));
            if dist > max_blink_samples || (len > max_general_samples && ~inBlink)
                continue
            end
            if ~hasL && ~hasR
                continue
            elseif ~hasL
                out(s:e) = v(e+1);
            elseif ~hasR
                out(s:e) = v(s-1);
            else
                idx = (s:e)';
                if inBlink
                    ap = aperture(idx);
                    ap(~blink_mask(idx)) = NaN;
                    if any(isfinite(ap))
                        [~, j] = min(ap);
                        stepAt = idx(j);
                    else
                        stepAt = [];
                    end
                else
                    stepAt = [];
                end
                if isempty(stepAt)
                    % nearest: left if strictly closer, otherwise right
                    useLeft = (idx - (s-1)) < ((e+1) - idx);
                else
                    useLeft = idx < stepAt;
                end
                out(idx(useLeft))  = v(s-1);
                out(idx(~useLeft)) = v(e+1);
            end
        end
    end
end

function [tu, torsion] = counterRollTorsion(imuTimeS, rollRateDegS, rollDeg, ...
    staticGain, dynamicGain, crossoverHz, rolloffHz, maxTorsionDeg)
% Two-term ocular counter-roll model on a uniform time grid:
%   static  (otolith, gravity-referenced) : staticGain  * LP_c( rollDeg - median(rollDeg) )
%   dynamic (semicircular canal; tVOR)    : dynamicGain * LP_r( HP_c( integral of roll rate ) )
% LP_c and HP_c are complementary first-order filters with corner crossoverHz;
% LP_r is first-order with corner rolloffHz. All filters are causal (bilinear
% transform; base MATLAB filter()). The sum is clipped at +/- maxTorsionDeg,
% the most counter-roll the eyes can plausibly produce.
    [t, iu] = unique(imuTimeS(:));
    rate = rollRateDegS(iu);
    ok = isfinite(t) & isfinite(rate);
    fs = 1 / median(diff(t(ok)));
    tu = (t(find(ok, 1)):1/fs:t(find(ok, 1, 'last')))';

    rollGyro = interp1(t(ok), cumtrapz(t(ok), rate(ok)), tu);
    rollGyro = rollGyro - rollGyro(1);

    [bL, aL] = firstOrder(crossoverHz, fs, 'low');
    [bH, aH] = firstOrder(crossoverHz, fs, 'high');
    [bR, aR] = firstOrder(min(rolloffHz, 0.45 * fs), fs, 'low');

    dynamic = filter(bR, aR, filter(bH, aH, rollGyro));

    if staticGain ~= 0
        tilt = rollDeg(iu);
        okT = ok & isfinite(tilt);
        tilt = interp1(t(okT), tilt(okT), tu, 'linear', 'extrap');
        tilt = tilt - median(tilt);
        % Start the filter at the initial tilt to avoid a start-up transient
        static = filter(bL, aL, tilt, (bL(2) - aL(2)) * tilt(1));
    else
        static = zeros(size(tu));
    end

    torsion = staticGain * static + dynamicGain * dynamic;
    torsion = min(max(torsion, -maxTorsionDeg), maxTorsionDeg);
end

function [b, a] = firstOrder(fc, fs, type)
% First-order Butterworth low- or high-pass by the bilinear transform
    K = tan(pi * fc / fs);
    a = [1, (K - 1) / (K + 1)];
    if strcmp(type, 'low')
        b = [K, K] / (K + 1);
    else
        b = [1, -1] / (K + 1);
    end
end