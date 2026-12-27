function E = processEyeData(neonDir, activity, options)
%processEyeData  Clean Neon eye data and model gaze, on Neon's clock.
%   E = processEyeData(neonDir, activity) reads one recording's Neon export
%   (gaze.csv, 3d_eye_states.csv, blinks.csv, imu.csv in neonDir) and
%   returns the eye data on the gaze timebase (200 Hz; Neon's dropped
%   samples inserted, so the grid is uniform up to gaps over
%   maxInsertGapS): gaze at every
%   stage, the obscured mask with its reasons, the eye-movement model's
%   gaze and labels, a blink table, cleaned pupil and eyelid aperture, and
%   counter-roll torsion. activity is the scripted activity (walkOutdoor,
%   read, chat, ...), which picks the model's settings
%   (eyeModelParameters).
%
%   This replaces the earlier processEyeData script, which cleaned gaze
%   after it was mapped to world-camera pixels and filled blinks by hold
%   and step. Gaze is now modelled before the rig mapping (decided 26 Dec
%   2026; handoff 2026-12-26_eyeProcessing.md from visualDietAnalysis):
%
%   0. Uniform grid (27 Dec 2026, handoff 2026-12-27_eyeSampleDropouts.md
%      from visualDietAnalysis). Neon sometimes drops one or two gaze
%      samples, at times every 50 ms for a minute. The model breaks its
%      record wherever samples are more than 1.5 sampling intervals apart,
%      and will not fill gaze through an obscured stretch next to a break,
%      so such a run lost the gaze of nearly every blink in it. Each gap
%      longer than 1.5 samples and at most maxInsertGapS (0.05 s) now gets
%      round(gap * fs) - 1 evenly spaced samples (uniformGazeGrid) with NaN
%      gaze, eye states and worn. They are obscured (reasons "missing" and
%      "inserted") and modelled like any other obscured stretch; longer gaps
%      remain breaks. Thresholded runs (closed lid, low aperture) are kept
%      whole across inserted samples (bridgeInserted), as on Neon's samples.
%   1. Raw gaze. Neon's cyclopean azimuth and elevation (deg) and each
%      eye's gaze. Neon gives the monocular gaze only in scene-camera
%      pixels; it is put in degrees by a linear fit of the cyclopean
%      azimuth on x and elevation on y over the recording.
%   2. Spectacle lenses. For a participant wearing prescription lenses in
%      the Neon frame (lensPowerD), each eye's angle from straight ahead is
%      scaled by 1 - d*P (d = lensDistanceM, the lens to the eye's centre
%      of rotation), keeping its direction; the cyclopean gaze uses the
%      mean power of the two lenses. A minus lens makes the eye turn less
%      than the world angle: at -3 D an eye rotation of 20 deg points about
%      21.5 deg into the world. Contact lenses: no correction.
%   3. Blinks, then mask (handoff step 3, 27 Dec 2026). Blink events are
%      Neon's blinks (blinks.csv) plus closed-lid blinks Neon missed: a
%      stretch where the mean eyelid aperture is below apertureMm for at
%      least minClosedS that does not overlap a Neon blink padded by
%      blinkPadS. A closed-lid blink gets physiological edges in Neon's
%      convention (loadBlinkEvents in visualDietAnalysis): start 25 ms
%      before the aperture falls below 75% of its open-lid level (median
%      over 1.0-0.1 s before the closure, outside blinks), end 45 ms after
%      it rises back above it; without a crossing within 0.4 s, the closure
%      widened by 75 ms (start) and 100 ms (end); overlapping ones merged.
%      A sample is obscured from blinkPadS before each event's start to
%      blinkPadS after its end, where Neon reports the glasses not worn,
%      or where gaze is missing. The model receives this mask.
%      maskRule="fixture" reproduces the parity fixture instead (closures
%      of at least minClosedS from first to last sample, the raw closure
%      padded rather than its edges). Each sample's reasons are kept (reason, a
%      bitmask; reasonNames), along with two reasons that do not enter the
%      model's mask: spikes the model replaced, and blinks inferred from
%      pupil or lid-speed transients (used for pupil and aperture
%      cleaning only).
%   4. Model (fitEyeMovementModel): head-driven eye motion from the Neon
%      gyro through a fitted VOR matrix, saccades as minimum-jerk steps,
%      the rest smoothed at 2 Hz, gaze modelled through obscured stretches
%      up to 1 s. Neon's IMU timestamps run about 30 ms late relative to
%      its gaze, so the gyro is first put on the gaze clock with the
%      roll-alignment correction (imuTimeCorrection, as for the torsion).
%      Without it the VOR lag search (0 to 30 ms) stops at 0 ms, and the
%      VOR fit, if allowed negative lags, finds the same 25-30 ms (decided
%      26 Dec 2026: use the roll-aligned gyro).
%      Label per sample: 0 unmodelled, 1 fixation/VOR, 2 pursuit, 3
%      saccade, 4 modelled through an obscured stretch. The modelled gaze
%      is NaN where the label is 0.
%   5. Blink table: the blink events of step 3 (start, end, source "neon"
%      or "lid"); downstream uses these blink times.
%   6. Pupil and eyelid aperture: cleaned as before (validity bounds,
%      native and inferred blinks padded 0 ms before and 50 ms after,
%      frame-to-frame spikes, pchip filling, 3-sample median).
%   7. Counter-roll torsion from the IMU, as before.
%
%   The world-camera mapping of the modelled gaze, gaze at each world
%   frame's mid-exposure time and the per-frame validity flags follow in
%   the pipeline.
%
%   Options (name=value):
%     lensPowerD     [left right] Neon lens power, dioptres; NaN for no
%                    spectacle lens (default [NaN NaN])
%     lensDistanceM  lens to centre of rotation, m
%     blinkPadS      padding of blinks in the model's mask, s
%     apertureMm     closed-lid threshold, mm
%     minClosedS     shortest closed-lid blink, s
%                    These four default to derived/eyeModelParameters.mat
%                    (0.025, 0.05, 2, 0.04 as of 27 Dec 2026), as do the
%                    model's settings (eyeModelParameters).
%     maskRule       "events" (default: blink events padded, as above) or
%                    "fixture" (the parity fixture's mask)
%     maxInsertGapS  longest gap between gaze samples filled with inserted
%                    samples, s (default 0.05; 0: none inserted)
%     modelOptions   struct of fitEyeMovementModel options that override
%                    eyeModelParameters (default none)
%     imuTimeCorrection  per-sample IMU clock correction from
%                    alignClocksFromRoll (commonTCorrected minus
%                    commonTUncorrected of the IMU), applied to the gyro
%                    for the model and to the IMU for the torsion: a table
%                    with "timestamp [ns]" and "correction [s]", or an
%                    n x 2 matrix. Default none: a warning, and the IMU
%                    times are used as recorded (as in the parity fixture)
%     timeOriginNs   time zero of E.tS (default the first gaze sample)
%     cleaning       struct overriding pupil/aperture/torsion settings
%                    (fields of the defaults in cleaningDefaults below)
%     plot           show the raw/cleaned figure (default false)
%
%   E fields:
%     timestampNs (int64), tS, fs, activity
%     inserted       true for samples inserted in Neon's gaps (step 0);
%                    nInserted, nInsertedGaps their counts
%     raw            C, L, R (deg), gazePx (Neon scene px), worn,
%                    fixationId, pxToDeg
%     lens           powerD, factor [left right cyclopean], C, L, R
%     mask           obscured, reason (uint8 bits), reasonNames
%     model          gaze (deg; NaN where label 0), label, and the
%                    fitEyeMovementModel outputs (saccades, blinkFills,
%                    vor, hv, noiseDeg, minSaccadeDegUsed, ...), options
%     modelInput     the struct fitEyeMovementModel received
%     blinks         table: startNs, endNs, startS, endS, source
%                    ("neon" or "lid")
%     pupil, apertureMean, apertureDiff (mm), torsionDeg, blinkNeon
%                    (inside a Neon blink), obscuredPhysio (the mask used
%                    for pupil and aperture)
%     settings       every setting used
%
%   Example:
%     E = processEyeData("…/FLIC_0028/walkOutdoor/1", "walkOutdoor");
%
%   See also fitEyeMovementModel, eyeModelParameters, gazeNoiseDeg,
%   cleanGazeTrace.

arguments
    neonDir (1,1) string
    activity (1,1) string
    options.lensPowerD (1,2) double = [NaN NaN]
    options.lensDistanceM (1,1) double = NaN
    options.blinkPadS (1,1) double = NaN
    options.apertureMm (1,1) double = NaN
    options.minClosedS (1,1) double = NaN
    options.maskRule (1,1) string {mustBeMember(options.maskRule, ["events" "fixture"])} = "events"
    options.maxInsertGapS (1,1) double {mustBeNonnegative} = 0.05
    options.modelOptions (1,1) struct = struct()
    options.imuTimeCorrection = []
    options.timeOriginNs = []
    options.cleaning (1,1) struct = struct()
    options.plot (1,1) logical = false
end

% mask and lens settings from derived/eyeModelParameters.mat unless given
maskDefaults = eyeModelParameters("", part="mask");
for fn = ["blinkPadS" "apertureMm" "minClosedS"]
    if isnan(options.(fn)), options.(fn) = maskDefaults.(fn); end
end
if isnan(options.lensDistanceM)
    options.lensDistanceM = eyeModelParameters("", part="lensDistanceM");
end

P = cleaningDefaults();
for fn = string(fieldnames(options.cleaning))'
    assert(isfield(P, fn), "processEyeData:cleaning", "Unknown cleaning setting %s.", fn);
    P.(fn) = options.cleaning.(fn);
end

%% 1. Load and raw gaze
gaze = readNeon(fullfile(neonDir, "gaze.csv"));
eye = readNeon(fullfile(neonDir, "3d_eye_states.csv"));
blinks = readNeon(fullfile(neonDir, "blinks.csv"));
imuFile = fullfile(neonDir, "imu.csv");
assert(isfile(imuFile), "processEyeData:noImu", "%s: imu.csv is needed for the model.", neonDir);
imu = readNeon(imuFile);

tNeonNs = gaze.("timestamp [ns]");
assert(all(diff(tNeonNs) > 0), "processEyeData:time", "gaze.csv timestamps are not increasing.");
t0 = tNeonNs(1);
if ~isempty(options.timeOriginNs), t0 = int64(options.timeOriginNs); end
dtNeon = median(diff(double(tNeonNs - t0) / 1e9));
fs = 1 / dtNeon;

% 0. Uniform grid: Neon's dropped samples (gaps up to maxInsertGapS)
% inserted with NaN gaze, eye states and worn
[tNs, inserted] = uniformGazeGrid(tNeonNs, fs, options.maxInsertGapS);
tS = double(tNs - t0) / 1e9;
n = numel(tS);
onGrid = @(v) assignAt(nan(n, 1), ~inserted, v);

C = [onGrid(gaze.("azimuth [deg]")) onGrid(gaze.("elevation [deg]"))];
gx = onGrid(gaze.("gaze x [px]")); gy = onGrid(gaze.("gaze y [px]"));
okS = all(isfinite([C gx gy]), 2);
sx = [gx(okS) ones(nnz(okS), 1)] \ C(okS, 1);
sy = [gy(okS) ones(nnz(okS), 1)] \ C(okS, 2);
pxToDeg = [sx(:)'; sy(:)'];
L = [onGrid(gaze.("gaze mono left x [px]")) * sx(1) + sx(2), onGrid(gaze.("gaze mono left y [px]")) * sy(1) + sy(2)];
R = [onGrid(gaze.("gaze mono right x [px]")) * sx(1) + sx(2), onGrid(gaze.("gaze mono right y [px]")) * sy(1) + sy(2)];
worn = onGrid(ones(numel(tNeonNs), 1));
if ismember("worn", gaze.Properties.VariableNames), worn = onGrid(gaze.worn); end
fixationId = onGrid(gaze.("fixation id"));

% eye states on the gaze timebase (Neon writes both at the same times)
[tf, loc] = ismember(tNs, eye.("timestamp [ns]"));
if mean(tf(~inserted)) < 0.99
    warning("processEyeData:eyeStates", "%s: %.1f%% of gaze samples have no eye state.", ...
        neonDir, 100 * mean(~tf(~inserted)));
end
onGaze = @(v) assignAt(nan(n, 1), tf, v(loc(tf)));
pupilL = onGaze(eye.("pupil diameter left [mm]"));
pupilR = onGaze(eye.("pupil diameter right [mm]"));
apL = onGaze(eye.("eyelid aperture left [mm]"));
apR = onGaze(eye.("eyelid aperture right [mm]"));
apMean = mean([apL apR], 2, "omitnan");

%% 2. Spectacle lenses
lensP = options.lensPowerD;
kEye = 1 - options.lensDistanceM * lensP;
kEye(~isfinite(kEye)) = 1;
kC = 1 - options.lensDistanceM * mean(lensP);
if ~isfinite(kC), kC = 1; end
Lc = scaleEccentricity(L, kEye(1));
Rc = scaleEccentricity(R, kEye(2));
Cc = scaleEccentricity(C, kC);

%% 3. Blinks, then mask
% Blink events: Neon's, plus closed-lid blinks Neon missed, with
% physiological edges (closedLidBlinks). A closure counts when the time it
% spans, t(last) - t(first) + one sample, is at least minClosedS (as
% loadBlinkEvents); the parity fixture used t(last) - t(first).
bS = double(blinks.("start timestamp [ns]") - t0) / 1e9;
bE = double(blinks.("end timestamp [ns]") - t0) / 1e9;
inNeonBlink = false(n, 1); inNeonBlinkRaw = false(n, 1);
for k = 1:numel(bS)
    inNeonBlink(tS >= bS(k) - options.blinkPadS & tS <= bE(k) + options.blinkPadS) = true;
    inNeonBlinkRaw(tS >= bS(k) & tS <= bE(k)) = true;
end
closed = bridgeInserted(apMean < options.apertureMm, inserted);
[ca, cb] = runEdges(closed);
if options.maskRule == "fixture"
    keepC = tS(cb) - tS(ca) >= options.minClosedS;
else
    keepC = tS(cb) - tS(ca) + dtNeon >= options.minClosedS;
end
ca = ca(keepC); cb = cb(keepC);
blinkTable = closedLidBlinks(tS, apMean, closed, ca, cb, inNeonBlink, bS, bE);

% Mask for the model: every blink event padded by blinkPadS on both sides
% (the fixture instead padded the raw closed-lid stretch), not worn, missing.
inLid = false(n, 1);
if options.maskRule == "fixture"
    for k = 1:numel(ca)
        inLid(tS >= tS(ca(k)) - options.blinkPadS & tS <= tS(cb(k)) + options.blinkPadS) = true;
    end
else
    isLid = find(blinkTable.source == "lid");
    for k = isLid(:)'
        inLid(tS >= blinkTable.startS(k) - options.blinkPadS & ...
            tS <= blinkTable.endS(k) + options.blinkPadS) = true;
    end
end
notWorn = worn == 0;
missing = any(~isfinite(Cc), 2);
obscured = inNeonBlink | inLid | notWorn | missing;

%% 4. Model
fid = fixationId; fid(obscured | ~(fid > 0)) = NaN;
[imuS, imuCorrected] = imuTimesOnGazeClock(imu.("timestamp [ns]"), t0, options.imuTimeCorrection);
[ti, u] = unique(imuS);
G = [imu.("gyro x [deg/s]")(u) imu.("gyro y [deg/s]")(u) imu.("gyro z [deg/s]")(u)];
okI = all(isfinite(G), 2);
gyro = interp1(ti(okI), G(okI, :), tS, "linear", NaN);
D = struct(t=tS, fs=fs, C=Cc, L=Lc, R=Rc, fid=fid, obscured=obscured, ...
    gyro=gyro, px=pxToDeg, activity=activity);
mo = namedargs2cell(options.modelOptions);
M = fitEyeMovementModel(D, mo{:});
modelGaze = M.gaze;
modelGaze(M.label == 0, :) = NaN;

%% 5. Blink table (step 3's events, in Neon ns as well)
blinkTable.startNs = t0 + int64(round(blinkTable.startS * 1e9));
blinkTable.endNs = t0 + int64(round(blinkTable.endS * 1e9));
isNeon = blinkTable.source == "neon";
[~, iN] = ismember(blinkTable.startS(isNeon), bS);
blinkTable.startNs(isNeon) = blinks.("start timestamp [ns]")(iN);
blinkTable.endNs(isNeon) = blinks.("end timestamp [ns]")(iN);
blinkTable = blinkTable(:, ["startNs" "endNs" "startS" "endS" "source"]);

%% 6. Pupil and eyelid aperture (cleaning as before)
Q = cleanPupilAperture(tNs, tS, fs, pupilL, pupilR, apL, apR, blinks, P, inserted);

%% 7. Counter-roll torsion
torsionDeg = zeros(n, 1);
if P.ocr_static_gain ~= 0 || P.ocr_dynamic_gain ~= 0
    [tu, series] = counterRollTorsion(imuS, imu.("gyro y [deg/s]"), imu.("roll [deg]"), ...
        P.ocr_static_gain, P.ocr_dynamic_gain, P.ocr_crossover_hz, P.ocr_rolloff_hz, ...
        P.ocr_max_torsion_deg);
    torsionDeg = interp1(tu, series, tS, 'linear', NaN);
    torsionDeg(isnan(torsionDeg)) = 0;   % samples outside the IMU record
end

%% Reasons and output
reasonNames = ["neonBlink" "closedLid" "notWorn" "missing" "spike" ...
    "pupilTransient" "lidTransient" "inserted"];
bits = [inNeonBlink inLid notWorn missing M.spike Q.pupilTransient Q.lidTransient inserted];
reason = zeros(n, 1, "uint8");
for k = 1:numel(reasonNames)
    reason = bitor(reason, uint8(bits(:, k)) * uint8(2^(k - 1)));
end

E = struct();
E.timestampNs = tNs;
E.tS = tS;
E.timeOriginNs = t0;
E.fs = fs;
E.activity = activity;
E.inserted = inserted;
E.nInserted = nnz(inserted);
E.nInsertedGaps = numel(runEdges(inserted));
E.raw = struct(C=C, L=L, R=R, gazePx=[gx gy], worn=worn, fixationId=fixationId, pxToDeg=pxToDeg);
E.lens = struct(powerD=lensP, distanceM=options.lensDistanceM, factor=[kEye kC], C=Cc, L=Lc, R=Rc);
E.mask = struct(obscured=obscured, reason=reason, reasonNames=reasonNames);
E.model = M;
E.model.gaze = modelGaze;
E.modelInput = D;
E.blinks = blinkTable;
E.pupil = Q.pupil;
E.apertureMean = Q.apertureMean;
E.apertureDiff = Q.apertureDiff;
E.torsionDeg = torsionDeg;
E.blinkNeon = inNeonBlinkRaw;
E.obscuredPhysio = Q.obscured;
E.imuTimeCorrected = imuCorrected;
E.settings = struct(lensDistanceM=options.lensDistanceM, blinkPadS=options.blinkPadS, ...
    apertureMm=options.apertureMm, minClosedS=options.minClosedS, ...
    maskRule=options.maskRule, maxInsertGapS=options.maxInsertGapS, model=M.options, cleaning=P);

if options.plot
    plotEyeData(E, Q);
end
end

%% ---------------------------------------------------------------------
function P = cleaningDefaults()
% Pupil, eyelid aperture and torsion settings of the earlier script
P = struct();
P.pupil_bounds_mm = [1.5 8.5];
P.blink_pad_pre_ms = 0;            % gaze and pupil clean up to the Neon blink onset
P.blink_pad_post_ms = 50;          % pupil settles about 50 ms after the blink end
% unflagged blinks: non-physiological pupil transients
P.baseline_win_s = 3.0;
P.vel_smooth_s = 0.015;
P.drop_thresh_mm = 0.50;
P.max_transient_s = 1.5;
P.vel_down_thresh_mms = -12.0;
P.vel_up_thresh_mms = 12.0;
P.vel_pad_s = 0.05;
P.return_win_s = 0.15;
P.return_tol_mm = 0.25;
% unflagged blinks: sustained low mean eyelid aperture
P.aperture_blink_thresh_mm = 2.00;
P.min_aperture_blink_dur_s = 0.04;
% unflagged partial blinks: rapid lid transients
P.ap_baseline_win_s = 2.0;
P.ap_vel_smooth_s = 0.015;
P.ap_drop_thresh_mm = 1.50;
P.ap_cand_bridge_s = 0.025;
P.ap_min_transient_s = 0.015;
P.ap_max_transient_s = 0.35;
P.ap_vel_down_thresh_mms = -35.0;
P.ap_vel_up_thresh_mms = 25.0;
P.ap_vel_pad_s = 0.08;
P.ap_return_win_s = 0.20;
P.ap_return_tol_mm = 0.75;
% spikes, bridging, gap limits, smoothing
P.pupil_spike_thresh_mm = 0.25;
P.aperture_spike_thresh_mm = 0.30;
P.spike_dilation_samples = 5;
P.min_inter_blink_s = 0;
P.max_general_gap_s = 0.50;
P.max_blink_gap_s = 5.0;
P.smooth_window_samples = 3;
% ocular counter-roll torsion
P.ocr_static_gain = 0.1;
P.ocr_dynamic_gain = 0.5;
P.ocr_crossover_hz = 0.5;
P.ocr_rolloff_hz = 15.0;
P.ocr_max_torsion_deg = 8.0;
end

function T = readNeon(f)
assert(isfile(f), "processEyeData:missingFile", "Missing %s.", f);
o = detectImportOptions(f, VariableNamingRule="preserve", Delimiter=",");
names = string(o.VariableNames);
isTime = contains(names, "timestamp [ns]");
o = setvartype(o, names(isTime), "int64");
isText = ismember(names, ["section id" "recording id" "name" "type"]);
num = names(~isTime & ~isText);
o = setvartype(o, num, "double");
T = readtable(f, o);
end

function v = assignAt(v, mask, vals)
v(mask) = vals;
end

function [out, inserted] = uniformGazeGrid(tNs, fs, maxGapS)
% Neon gaze times with dropped samples inserted: a gap between consecutive
% samples longer than 1.5 samples (the model's break rule) and at most
% maxGapS gets round(gap * fs) - 1 samples, evenly spaced in it (ns,
% rounded). The original samples keep their times.
tNs = tNs(:);
dNs = diff(tNs);
d = double(dNs) / 1e9;
k = zeros(numel(d), 1);
fill = d > 1.5 / fs & d <= maxGapS;
k(fill) = max(1, round(d(fill) * fs) - 1);
n = numel(tNs) + sum(k);
out = zeros(n, 1, "int64");
inserted = false(n, 1);
pos = (1:numel(tNs))' + [0; cumsum(k)];
out(pos) = tNs;
for i = find(k)'
    for j = 1:k(i)
        out(pos(i) + j) = tNs(i) + int64(round(double(dNs(i)) * j / (k(i) + 1)));
        inserted(pos(i) + j) = true;
    end
end
end

function out = bridgeInserted(mask, inserted)
% mask at each run of inserted samples set to (sample before) & (sample
% after): keeps a threshold run (closed lid, low aperture) whole across a
% dropout, as it was on Neon's own samples.
out = mask;
[a, b] = runEdges(inserted);
for k = 1:numel(a)
    before = a(k) > 1 && out(max(a(k) - 1, 1));
    after = b(k) < numel(out) && out(min(b(k) + 1, numel(out)));
    out(a(k):b(k)) = before && after;
end
end

function [a, b] = runEdges(mask)
d = diff([false; mask(:); false]);
a = find(d == 1); b = find(d == -1) - 1;
end

function G = scaleEccentricity(G, k)
% Scale each gaze direction's angle from straight ahead (azimuth 0,
% elevation 0) by k, keeping its direction about straight ahead.
if k == 1, return; end
% Clamps by clampUnit, not min/max, which would turn NaN (missing or
% inserted samples) into +-1.
az = G(:, 1); el = G(:, 2);
x = cosd(el) .* sind(az); y = sind(el); z = cosd(el) .* cosd(az);
ecc = acosd(clampUnit(z)) * k;
mer = atan2(y, x);
r = sind(ecc);
x = r .* cos(mer); y = r .* sin(mer); z = cosd(ecc);
G = [atan2d(x, z) asind(clampUnit(y))];
end

function v = clampUnit(v)
v(v > 1) = 1; v(v < -1) = -1;
end

function B = closedLidBlinks(t, ap, closed, ca, cb, inNeon, bS, bE)
% Neon's blinks plus closed-lid blinks that do not overlap a (padded) Neon
% blink. Bounds of a closed-lid blink follow Neon's convention (measured on
% Neon's own blinks in visualDietAnalysis, loadBlinkEvents): the start is
% leadS before the aperture falls below baselineFrac of its open-lid level
% (median 1.0-0.1 s before the closure, outside blinks), the end lagS after
% it rises back above it; without a crossing within 0.4 s, the closure
% widened by 0.075 s (start) and 0.1 s (end). Overlapping ones are merged.
baselineFrac = 0.75; leadS = 0.025; lagS = 0.045;
lid = zeros(0, 2);
for k = 1:numel(ca)
    a = ca(k); b = cb(k);
    if any(inNeon(a:b)), continue; end
    pre = t >= t(a) - 1.0 & t <= t(a) - 0.1 & ~inNeon & ~closed;
    thr = baselineFrac * median(ap(pre), "omitnan");
    t0 = t(a) - 0.075; t1 = t(b) + 0.1;
    if isfinite(thr)
        win = find(t >= t(a) - 0.4 & t < t(a));
        i0 = win(find(ap(win) > thr, 1, "last"));
        if ~isempty(i0), t0 = t(i0) - leadS; end
        win = find(t > t(b) & t <= t(b) + 0.4);
        i1 = win(find(ap(win) > thr, 1, "first"));
        if ~isempty(i1), t1 = t(i1) + lagS; end
    end
    lid(end+1, :) = [t0 t1]; %#ok<AGROW>
end
if size(lid, 1) > 1
    lid = sortrows(lid, 1);
    m = lid(1, :);
    for k = 2:size(lid, 1)
        if lid(k, 1) <= m(end, 2), m(end, 2) = max(m(end, 2), lid(k, 2));
        else, m(end+1, :) = lid(k, :); end %#ok<AGROW>
    end
    lid = m;
end
B = table([bS(:); lid(:, 1)], [bE(:); lid(:, 2)], ...
    [repmat("neon", numel(bS), 1); repmat("lid", size(lid, 1), 1)], ...
    VariableNames=["startS" "endS" "source"]);
B = sortrows(B, "startS");
end

function Q = cleanPupilAperture(t_ns, t_sec, fs, pupil_L, pupil_R, aperture_L, aperture_R, blinks_data, P, inserted)
% Pupil and eyelid aperture cleaning of the earlier processEyeData script
% (sections 4-7), unchanged apart from running on the full gaze timebase
% (low-aperture runs kept whole across inserted samples).
pupil_L((pupil_L < P.pupil_bounds_mm(1)) | (pupil_L > P.pupil_bounds_mm(2))) = NaN;
pupil_R((pupil_R < P.pupil_bounds_mm(1)) | (pupil_R > P.pupil_bounds_mm(2))) = NaN;
pupil_combined = mean([pupil_L, pupil_R], 2, 'omitnan');
aperture_mean_raw = mean([aperture_L, aperture_R], 2, 'omitnan');

pad_ns_pre = int64(P.blink_pad_pre_ms * 1e6);
pad_ns_post = int64(P.blink_pad_post_ms * 1e6);

% native blinks
is_blink = false(size(t_ns));
for i = 1:height(blinks_data)
    rs = blinks_data.("start timestamp [ns]")(i);
    re = blinks_data.("end timestamp [ns]")(i);
    is_blink = is_blink | (t_ns >= (rs - pad_ns_pre) & t_ns <= (re + pad_ns_post));
end

% unflagged blinks from non-physiological pupil constriction/recovery
pupil_no_blink = pupil_combined;
pupil_no_blink(is_blink) = NaN;
pupil_baseline = movmedian(pupil_no_blink, max(3, round(P.baseline_win_s * fs)), 'omitnan');
pupil_vel = gradient(movmean(pupil_no_blink, max(3, round(P.vel_smooth_s * fs)), 'omitnan'), t_sec);
is_cand_drop = (~is_blink) & ((pupil_baseline - pupil_combined) > P.drop_thresh_mm);
[cand_starts, cand_ends] = runEdges(is_cand_drop);
is_blink_inferred_raw = false(size(t_ns));
vel_pad_samples = round(P.vel_pad_s * fs);
ret_win_samples = round(P.return_win_s * fs);
for i = 1:length(cand_starts)
    s_idx = cand_starts(i); e_idx = cand_ends(i);
    if (t_sec(e_idx) - t_sec(s_idx)) > P.max_transient_s, continue; end
    w0 = max(1, s_idx - vel_pad_samples);
    w1 = min(length(t_ns), e_idx + vel_pad_samples);
    min_vel = min(pupil_vel(w0:w1), [], 'omitnan');
    max_vel = max(pupil_vel(w0:w1), [], 'omitnan');
    post_peak = max(pupil_no_blink(e_idx:min(length(t_ns), e_idx + ret_win_samples)), [], 'omitnan');
    local_base = median(pupil_baseline(s_idx:e_idx), 'omitnan');
    if ((min_vel < P.vel_down_thresh_mms) || (max_vel > P.vel_up_thresh_mms)) && ...
            ~isnan(post_peak) && ((local_base - post_peak) < P.return_tol_mm)
        is_blink_inferred_raw(s_idx:e_idx) = true;
    end
end
is_blink = is_blink | padEvents(is_blink_inferred_raw, t_ns, pad_ns_pre, pad_ns_post);

% unflagged blinks from sustained low mean eyelid aperture
is_low_ap = (~is_blink) & (aperture_mean_raw < P.aperture_blink_thresh_mm);
is_low_ap = bridgeInserted(is_low_ap, inserted) & ~is_blink;
[ap_starts, ap_ends] = runEdges(is_low_ap);
is_blink_aperture_raw = false(size(t_ns));
for i = 1:length(ap_starts)
    s_idx = ap_starts(i); e_idx = ap_ends(i);
    if ((t_sec(e_idx) - t_sec(s_idx)) + 1/fs) >= P.min_aperture_blink_dur_s
        is_blink_aperture_raw(s_idx:e_idx) = true;
    end
end
is_blink = is_blink | padEvents(is_blink_aperture_raw, t_ns, pad_ns_pre, pad_ns_post);

% unflagged partial blinks from rapid eyelid aperture reduction and return
ap_no_blink = aperture_mean_raw;
ap_no_blink(is_blink) = NaN;
ap_baseline = movmedian(ap_no_blink, max(3, round(P.ap_baseline_win_s * fs)), 'omitnan');
ap_vel = gradient(movmean(aperture_mean_raw, max(3, round(P.ap_vel_smooth_s * fs)), 'omitnan'), t_sec);
is_ap_cand = (~is_blink) & ((ap_baseline - aperture_mean_raw) > P.ap_drop_thresh_mm);
is_ap_cand = bridgeShortGaps(is_ap_cand, round(P.ap_cand_bridge_s * fs)) & (~is_blink);
[apt_starts, apt_ends] = runEdges(is_ap_cand);
is_blink_ap_transient_raw = false(size(t_ns));
ap_vel_pad_samples = round(P.ap_vel_pad_s * fs);
ap_ret_win_samples = round(P.ap_return_win_s * fs);
for i = 1:length(apt_starts)
    s_idx = apt_starts(i); e_idx = apt_ends(i);
    dur_s = (t_sec(e_idx) - t_sec(s_idx)) + 1/fs;
    if (dur_s < P.ap_min_transient_s) || (dur_s > P.ap_max_transient_s), continue; end
    w0 = max(1, s_idx - ap_vel_pad_samples);
    w1 = min(length(t_ns), e_idx + ap_vel_pad_samples);
    min_vel = min(ap_vel(w0:w1), [], 'omitnan');
    max_vel = max(ap_vel(w0:w1), [], 'omitnan');
    post_peak = max(aperture_mean_raw(e_idx:min(length(t_ns), e_idx + ap_ret_win_samples)), [], 'omitnan');
    local_base = median(ap_baseline(s_idx:e_idx), 'omitnan');
    if (min_vel < P.ap_vel_down_thresh_mms) && (max_vel > P.ap_vel_up_thresh_mms) && ...
            ~isnan(post_peak) && ((local_base - post_peak) < P.ap_return_tol_mm)
        is_blink_ap_transient_raw(s_idx:e_idx) = true;
    end
end
is_blink = is_blink | padEvents(is_blink_ap_transient_raw, t_ns, pad_ns_pre, pad_ns_post);
is_blink_merged = bridgeShortGaps(is_blink, round(P.min_inter_blink_s * fs));

% frame-to-frame spikes
diff_pupil = [0; abs(diff(pupil_combined))];
diff_aperture = [0; abs(diff(aperture_mean_raw))];
is_physio_spike = movmax((diff_pupil > P.pupil_spike_thresh_mm) | ...
    (diff_aperture > P.aperture_spike_thresh_mm), P.spike_dilation_samples) > 0;
physio_mask = is_blink_merged | is_physio_spike;
pupil_combined(physio_mask) = NaN;
aperture_L(physio_mask) = NaN;
aperture_R(physio_mask) = NaN;
pupil_combined = clampEdges(pupil_combined);
aperture_L = clampEdges(aperture_L);
aperture_R = clampEdges(aperture_R);

% gap-aware imputation and final smoothing
max_general_samples = round(P.max_general_gap_s * fs);
max_blink_samples = round(P.max_blink_gap_s * fs);
pupil_clean = imputeWithBlinkCap(pupil_combined, 'pchip', is_blink_merged, max_general_samples, max_blink_samples);
aperture_L_clean = imputeWithBlinkCap(aperture_L, 'pchip', is_blink_merged, max_general_samples, max_blink_samples);
aperture_R_clean = imputeWithBlinkCap(aperture_R, 'pchip', is_blink_merged, max_general_samples, max_blink_samples);
w = P.smooth_window_samples;
pupil_final = medfilt1(pupil_clean, w, 'omitnan', 'truncate');
aperture_L_final = medfilt1(aperture_L_clean, w, 'omitnan', 'truncate');
aperture_R_final = medfilt1(aperture_R_clean, w, 'omitnan', 'truncate');

Q = struct();
Q.pupil = pupil_final;
Q.apertureMean = mean([aperture_L_final, aperture_R_final], 2, 'omitnan');
Q.apertureDiff = aperture_L_final - aperture_R_final;
Q.obscured = is_blink_merged;
Q.pupilTransient = is_blink_inferred_raw;
Q.lidTransient = is_blink_ap_transient_raw;
Q.closedLowAperture = is_blink_aperture_raw;
Q.pupilRaw = mean([pupil_L, pupil_R], 2, 'omitnan');
Q.apertureMeanRaw = aperture_mean_raw;
end

function [imu_t_sec, corrected] = imuTimesOnGazeClock(imu_ns, t0, corr)
% IMU sample times (s from t0) on the gaze clock, by the per-sample
% correction from alignClocksFromRoll, matched by timestamp. The
% correction varies slowly, so linear interpolation is exact enough; it is
% the per-sample difference, not the fitted line evaluated on another time
% origin (which would misplace the drift).
imu_t_sec = double(imu_ns - t0) / 1e9;
if istable(corr)
    corr = [double(corr.("timestamp [ns]")), double(corr.("correction [s]"))];
end
corrected = ~isempty(corr);
if ~corrected
    warning('processEyeData:noImuCorrection', ...
        ['No IMU clock correction given: the gyro and torsion lag the gaze ' ...
         'by about 30 ms.']);
else
    [corr_ns, iu] = unique(corr(:, 1));
    corr_s = interp1(corr_ns, corr(iu, 2), double(imu_ns), 'linear', NaN);
    n_out = nnz(isnan(corr_s));
    if n_out > 0
        corr_s(isnan(corr_s)) = interp1(corr_ns, corr(iu, 2), double(imu_ns(isnan(corr_s))), 'nearest', 'extrap');
        if n_out > 0.01 * numel(imu_ns)
            warning('processEyeData:imuCorrectionRange', ...
                '%d IMU samples lie outside the correction''s time range.', n_out);
        end
    end
    imu_t_sec = imu_t_sec + corr_s;
end
end

function padded = padEvents(mask, t_ns, pad_pre_ns, pad_post_ns)
padded = false(size(mask));
[starts, ends] = runEdges(mask);
for k = 1:length(starts)
    padded = padded | (t_ns >= (t_ns(starts(k)) - pad_pre_ns) & t_ns <= (t_ns(ends(k)) + pad_post_ns));
end
end

function bridged = bridgeShortGaps(mask, max_gap_samples)
bridged = mask;
d = diff([true; bridged(:); true]);
gap_starts = find(d == -1);
gap_ends = find(d == 1) - 1;
for k = 1:length(gap_starts)
    if gap_starts(k) > 1 && gap_ends(k) < length(bridged) && ...
            (gap_ends(k) - gap_starts(k) + 1) <= max_gap_samples
        bridged(gap_starts(k):gap_ends(k)) = true;
    end
end
end

function vec = clampEdges(vec)
first_idx = find(~isnan(vec), 1, 'first');
last_idx = find(~isnan(vec), 1, 'last');
if ~isempty(first_idx)
    vec(1:first_idx-1) = vec(first_idx);
    vec(last_idx+1:end) = vec(last_idx);
end
end

function filled = imputeWithBlinkCap(vec, method, blink_mask, max_general_samples, max_blink_samples)
filled = fillmissing(vec, method, 'MaxGap', max_blink_samples);
[nan_starts, nan_ends] = runEdges(isnan(vec));
for k = 1:length(nan_starts)
    s = nan_starts(k); e = nan_ends(k);
    if (e - s + 1) > max_general_samples && ~any(blink_mask(s:e))
        filled(s:e) = NaN;
    end
end
end

function [tu, torsion] = counterRollTorsion(imuTimeS, rollRateDegS, rollDeg, ...
    staticGain, dynamicGain, crossoverHz, rolloffHz, maxTorsionDeg)
% Two-term ocular counter-roll model on a uniform time grid:
%   static  (otolith)        : staticGain  * LP_c(rollDeg - median(rollDeg))
%   dynamic (canal; tVOR)    : dynamicGain * LP_r(HP_c(integral of roll rate))
% Complementary first-order filters with corner crossoverHz; LP_r first
% order at rolloffHz; causal (bilinear transform). Clipped at
% +/- maxTorsionDeg.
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

function plotEyeData(E, Q)
t = E.tS;
figure(Name="Eye data: raw, lens-corrected, modelled", Position=[100 100 900 1200]);
ax = gobjects(6, 1);
ax(1) = subplot(6, 1, 1); plot(t, Q.pupilRaw, 'k.', t, E.pupil, 'r-'); ylabel('Pupil [mm]');
ax(2) = subplot(6, 1, 2); plot(t, Q.apertureMeanRaw, 'k.', t, E.apertureMean, 'r-'); ylabel('Aperture [mm]');
ax(3) = subplot(6, 1, 3); plot(t, E.lens.C(:, 1), 'k.', t, E.model.gaze(:, 1), 'r-'); ylabel('Azimuth [deg]');
ax(4) = subplot(6, 1, 4); plot(t, E.lens.C(:, 2), 'k.', t, E.model.gaze(:, 2), 'r-'); ylabel('Elevation [deg]');
ax(5) = subplot(6, 1, 5); plot(t, E.torsionDeg, 'b-'); ylabel('Torsion [deg]');
ax(6) = subplot(6, 1, 6); stairs(t, double(E.model.label), 'k-'); hold on;
area(t, 4.5 * double(E.mask.obscured), FaceColor=[0.85 0.9 1], EdgeColor="none", FaceAlpha=0.5);
ylim([-0.2 4.7]); yticks(0:4); yticklabels(["none" "fix/VOR" "pursuit" "saccade" "blink fill"]);
xlabel('Time [s]'); title('Model label (shaded: obscured)');
linkaxes(ax, 'x');
end
