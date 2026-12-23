function geometry = defineSceneToWorldCameraGeometry(options)
% DEFINESCENETOWORLDCAMERAGEOMETRY Fit the fixed geometry between the Neon
% scene camera and the world camera, and save it to
% derived/sceneToWorldCameraGeometry.mat.
%
%   geometry = defineSceneToWorldCameraGeometry() measures the rig constants
%   that mapGazeToWorldCamera.m (MATLAB) and rig_gaze_mapping.py (Python)
%   use to map Neon gaze into the world camera:
%
%       d = normalize(s - q * b)      w = C(R d)
%
%   s is a Neon gaze ray in the Neon scene-camera frame (x right, y down,
%   z forward), q the inverse distance of the gazed point (1/m), b the
%   world lens position relative to the Neon scene lens, R the rotation
%   from the Neon scene camera to the world camera, and C a small quadratic
%   correction in (azimuth, elevation), in degrees.
%
% Lens offset b, direction from drawings, length from the AprilTag:
%   data/dualCameraGeometry/sideView.png and partialProfile.png are
%   dimensioned CAD drawings of the spectacle frame, Neon module and
%   world-camera housing. In the drawing frame (horizontal along the temple
%   arms) the world lens is 16.1 mm forward and 19.4 mm up of the Neon scene
%   lens, on the midline, and the world camera's axis is 22.0 deg below the
%   horizontal. The Neon scene camera may sit at an angle to the frame, so
%   its pitch is not read from the drawings: it is the world camera's 22.0
%   deg minus the relative pitch in the fitted R. b is the drawing offset
%   rotated by that pitch into the Neon frame. The fit is run twice: first
%   with the frame line (12.0 deg) as the Neon pitch, then with the pitch
%   implied by the first fit. b barely depends on the pitch (about 0.6 mm
%   per 2 deg).
%
%   Every recording opens with an experimenter holding an AprilTag
%   (derived/aprilTagSize.mat) at the end of a tape measure, about 1 m
%   away. The tag is a near target seen by both cameras, so it measures the
%   parallax between them directly. defineAprilTagParallax.m measures each
%   recording's hold once and saves the ray pairs (tag in both cameras,
%   and SIFT features matched between them) in derived/aprilTagParallax.mat,
%   which this function reads. Distant features (scene elevation > 25 deg)
%   give the housing's seating; the tag's elevation offset minus theirs is
%   the parallax at the tag, whose distance follows from its angular size.
%   The drawn offset is scaled so its predicted parallax matches: the scale
%   is the mean ratio measured/predicted over every usable hold, which is
%   the central tendency of the empirical measurements. The scale and R, C
%   are refitted in turn until the scale settles; the ratios are recomputed
%   from the stored rays against the current R and C each time. A hold is
%   left out, with its reason in tagFitSummary, if it has no measurement
%   (tag not found in the scene video or a matching world frame) or too few
%   distant features. If no hold is usable this function stops with an
%   error rather than fall back to the drawn length.
%
% Rotation R and correction C, from gaze data:
%   For each recording, Neon fixations (worn, outside blinks, at least 20
%   samples) give a median scene ray and a median world ray from the
%   egocentric mapper. Fixation depth comes from the vergence of the eyes'
%   optical axes, with each participant's bias set so the median fixation
%   is at priorInverseDistanceD (outdoor recordings). R is fitted by
%   Kabsch on the pooled fixations, with depth applied, rejecting
%   fixations more than 3 robust SDs off (mapper failures). C is then a
%   Huber-robust quadratic fit of the remaining azimuth and elevation
%   residuals within 3 deg. A leave-one-recording-out refit records how
%   stable R is.
%
%   The fit reads the recordings' HDF5 files read-only:
%   /Neon/eyeData/raw/gaze/data, /Neon/eyeData/raw/3dEyeStates/data and
%   /egocentricMapper/alternativeCameraGaze.
%
% Optional key/value pairs:
%   recordingFiles        - String array of processed or intermediate HDF5
%                           files (walkOutdoor). Default: the five
%                           walkOutdoor recordings used for version 1.
%   tagParallaxPath       - Default derived/aprilTagParallax.mat.
%   tagSizePath           - Default derived/aprilTagSize.mat.
%   priorInverseDistanceD - Prior depth outdoors (1/m). Default 0.2.
%   seatingOffsetFlagDeg  - Seating offset that mapGazeToWorldCamera flags.
%                           Default 1.0.
%   geometryVersion       - Text stored with every mapped recording.
%   outputPath            - Where to save (default
%                           derived/sceneToWorldCameraGeometry.mat).
%   save                  - Logical. Default true.
%
% Outputs:
%   geometry              - Struct of the saved variables. The file also
%                           holds a top-level README.
%
% See also: mapGazeToWorldCamera, rig_gaze_mapping.fit_geometry

arguments
    options.recordingFiles string = defaultRecordingFiles()
    options.tagParallaxPath (1,1) string = ""
    options.tagSizePath (1,1) string = ""
    options.priorInverseDistanceD (1,1) double {mustBePositive} = 0.2
    options.seatingOffsetFlagDeg (1,1) double {mustBePositive} = 1.0
    options.geometryVersion (1,1) string = "2"
    options.cameraAnglesPath (1,1) string = ""
    options.outputPath (1,1) string = ""
    options.save (1,1) logical = true
end

projectRoot = string(tbLocateProjectSilent('lightLoggerAnalysis'));
if options.outputPath == ""
    options.outputPath = fullfile(projectRoot, "derived", "sceneToWorldCameraGeometry.mat");
end
if options.cameraAnglesPath == ""
    options.cameraAnglesPath = fullfile(projectRoot, "derived", "cameraToVisualAngles.mat");
end
if options.tagParallaxPath == ""
    options.tagParallaxPath = fullfile(projectRoot, "derived", "aprilTagParallax.mat");
end
if options.tagSizePath == ""
    options.tagSizePath = fullfile(projectRoot, "derived", "aprilTagSize.mat");
end

% Drawing dimensions (data/dualCameraGeometry/sideView.png)
drawingForwardMm = 16.1;
drawingUpMm = 19.4;
drawingWorldPitchDeg = 22.0;     % 10.0 + 6.6 + 5.4 deg below the temple-arm line
drawingFramePitchDeg = 12.0;     % 6.6 + 5.4 deg

% Per-recording fixations
nRec = numel(options.recordingFiles);
fixations = cell(nRec, 1);
for k = 1:nRec
    [gaze, eye, mapper] = readRecording(options.recordingFiles(k));
    [~, f] = mapGazeToWorldCamera(gaze, eye, mapper, 'fixationsOnly', true, ...
        'cameraAnglesPath', options.cameraAnglesPath, ...
        'priorInverseDistanceD', options.priorInverseDistanceD);
    fixations{k} = f;
end

% Two passes: Neon pitch from the frame line, then from the first fit
neonPitchDeg = drawingFramePitchDeg;
for pass = 1:2
    lensOffsetMm = drawingOffsetInNeonFrame(drawingForwardMm, drawingUpMm, neonPitchDeg);
    fit = fitRig(fixations, lensOffsetMm / 1000);
    worldAxisElDeg = worldAxisElevation(fit.rotation);
    neonPitchFromFitDeg = drawingWorldPitchDeg + worldAxisElDeg;
    if pass == 1
        neonPitchDeg = neonPitchFromFitDeg;
    end
end

% Length of b from the AprilTag holds (derived/aprilTagParallax.mat)
lensOffsetDrawnMm = lensOffsetMm;
lensOffsetScale = 1;
tagSpec = load(options.tagSizePath, 'tagSizeMm', 'tagId');
tagData = load(options.tagParallaxPath, 'tagHolds', 'tagId');
if tagData.tagId ~= tagSpec.tagId
    error('defineSceneToWorldCameraGeometry:tagMismatch', ...
        '%s measured tag %d, but %s describes tag %d', options.tagParallaxPath, ...
        tagData.tagId, options.tagSizePath, tagSpec.tagId);
end
for it = 1:5
    rig = struct('R', fit.rotation, 'cx', fit.correctionAz, 'cy', fit.correctionEl, ...
        'b', lensOffsetDrawnMm(:)' / 1000);
    [newScale, tagSummary] = fitLensOffsetScale(tagData.tagHolds, rig, tagSpec.tagSizeMm / 1000);
    if ~isfinite(newScale)
        error('defineSceneToWorldCameraGeometry:noTagHold', ...
            ['No usable AprilTag hold in %s (%d recordings, none with a tag measurement ' ...
            'and enough distant features). Rerun defineAprilTagParallax with outdoor ' ...
            'recordings.'], options.tagParallaxPath, numel(tagData.tagHolds));
    end
    done = abs(newScale - lensOffsetScale) < 0.005;
    lensOffsetScale = newScale;
    fit = fitRig(fixations, lensOffsetScale * lensOffsetDrawnMm / 1000);
    if done
        break
    end
end
lensOffsetMm = lensOffsetScale * lensOffsetDrawnMm;
worldAxisElDeg = worldAxisElevation(fit.rotation);
neonPitchFromFitDeg = drawingWorldPitchDeg + worldAxisElDeg;

% Leave-one-recording-out stability of R
looRotationChangeDeg = nan(nRec, 1);
for k = 1:nRec
    others = fixations(setdiff(1:nRec, k));
    looFit = fitRig(others, lensOffsetMm / 1000);
    looRotationChangeDeg(k) = rotationAngleDeg(looFit.rotation' * fit.rotation);
end

geometry.lensOffsetMm = lensOffsetMm;
geometry.lensOffsetDrawnMm = lensOffsetDrawnMm;
geometry.lensOffsetScale = lensOffsetScale;
geometry.lensOffsetSource = sprintf([ ...
    'Direction: drawings data/dualCameraGeometry/sideView.png and partialProfile.png, ' ...
    'world lens %.1f mm forward and %.1f mm up of the Neon scene lens in the drawing ' ...
    'frame (horizontal along the temple arms), on the midline, rotated into the Neon ' ...
    'scene-camera frame by the Neon pitch, %.2f deg below the drawing horizontal (the ' ...
    'drawn world-camera axis, %.1f deg, minus the fitted relative pitch). Length: the ' ...
    'drawn offset times %.3f, the mean ratio of measured to predicted parallax at the ' ...
    'opening AprilTag hold of %d recording(s) (tagFitSummary, from aprilTagParallax.mat).'], ...
    drawingForwardMm, drawingUpMm, neonPitchDeg, drawingWorldPitchDeg, lensOffsetScale, ...
    sum(isfinite([tagSummary.ratio])));
geometry.rotation = fit.rotation;
geometry.correctionAz = fit.correctionAz;
geometry.correctionEl = fit.correctionEl;
geometry.fitRecordings = cellstr(options.recordingFiles(:));
geometry.fitSummary = struct( ...
    'rotationDeg', rotationAngleDeg(fit.rotation), ...
    'worldAxisInNeonFrameAzDeg', worldAxisAzimuth(fit.rotation), ...
    'worldAxisInNeonFrameElDeg', worldAxisElDeg, ...
    'neonPitchUsedDeg', neonPitchDeg, ...
    'neonPitchFromFinalFitDeg', neonPitchFromFitDeg, ...
    'nFixations', fit.nFixations, ...
    'nFixationsUsed', fit.nUsed, ...
    'residualRobustSdDeg', fit.residualRobustSdDeg, ...
    'leaveOneOutRotationChangeDeg', looRotationChangeDeg, ...
    'dateGenerated', char(datetime('now', 'Format', 'yyyy-MM-dd')));
geometry.tagFitSummary = tagSummary;
geometry.priorInverseDistanceOutdoorD = options.priorInverseDistanceD;
geometry.seatingOffsetFlagDeg = options.seatingOffsetFlagDeg;
geometry.geometryVersion = char(options.geometryVersion);

fprintf(['Rig rotation %.2f deg (world axis az %+.2f, el %+.2f deg in the Neon frame); ' ...
    'lens offset (%.1f, %.1f, %+.1f) mm (drawn x %.3f); leave-one-out rotation change ' ...
    '%.2f-%.2f deg\n'], ...
    geometry.fitSummary.rotationDeg, geometry.fitSummary.worldAxisInNeonFrameAzDeg, ...
    worldAxisElDeg, lensOffsetMm, lensOffsetScale, min(looRotationChangeDeg), ...
    max(looRotationChangeDeg));

if options.save
    README = sprintf([ ...
        'Created by defineSceneToWorldCameraGeometry.m (version %s). The fixed geometry ' ...
        'between the Neon scene camera and the world camera, used by ' ...
        'mapGazeToWorldCamera.m and rig_gaze_mapping.py to map Neon gaze into the world ' ...
        'camera as w = C(R normalize(s - q b)). Frame: Neon scene camera, x right, ' ...
        'y down, z forward. lensOffsetMm (b): world lens relative to the Neon scene lens ' ...
        '(mm): direction from the drawings in data/dualCameraGeometry, length scaled by ' ...
        'lensOffsetScale to match the parallax measured at the opening AprilTag hold ' ...
        '(lensOffsetSource). lensOffsetDrawnMm: the unscaled drawing offset. ' ...
        'tagFitSummary: per tag recording, status, tag distance (m), measured and ' ...
        'predicted parallax (deg) and their ratio. rotation (R): ' ...
        'scene to world, fitted by Kabsch on fixation medians pooled over fitRecordings, ' ...
        'with the egocentric mapper as target and depth from eye vergence. correctionAz ' ...
        'and correctionEl (C): coefficients (deg) of [1 az el az^2 az*el el^2] in the ' ...
        'rotated ray''s azimuth and elevation (deg), added to them. fitSummary: fit ' ...
        'statistics and leave-one-recording-out rotation changes. ' ...
        'priorInverseDistanceOutdoorD: prior depth (1/m) that sets each participant''s ' ...
        'vergence bias outdoors. seatingOffsetFlagDeg: per-recording housing seating ' ...
        'offset above which the mapping is flagged. World pixels are one-based and read ' ...
        'through cameraToVisualAngles.mat.'], options.geometryVersion);
    saveWithReadme(options.outputPath, README, geometry);
    fprintf("Saved %s\n", options.outputPath);
end

end


function files = defaultRecordingFiles()
root = fullfile(string(getpref('lightLoggerAnalysis', 'dropboxBaseDir')), ...
    "FLIC_data", "lightLogger", "scriptedIndoorOutdoor_2026_photophobia");
files = [ ...
    fullfile(root, "FLIC_0028", "walkOutdoor", "1", "processed_median.hdf5"); ...
    fullfile(root, "FLIC_0042", "walkOutdoor", "1", "intermediate.hdf5"); ...
    fullfile(root, "FLIC_0051", "walkOutdoor", "1", "processed_median.hdf5"); ...
    fullfile(root, "FLIC_1044", "walkOutdoor", "1", "intermediate.hdf5"); ...
    fullfile(root, "FLIC_1047", "walkOutdoor", "1", "intermediate.hdf5")];
end


function [scale, summary] = fitLensOffsetScale(holds, rig, tagSizeM)
% Scale on rig.b that makes the predicted tag parallax match the measured,
% as rig_gaze_mapping.fit_lens_offset_scale.
farMinElDeg = 25; farInlierDeg = 1.5; farMinFeatures = 30;
summary = struct('file', {}, 'status', {}, 'nTagPairs', {}, 'nDistantFeatures', {}, ...
    'tagDistanceM', {}, 'measuredParallaxDeg', {}, 'predictedParallaxDeg', {}, 'ratio', {});
for k = 1:numel(holds)
    h = holds(k);
    row = struct('file', h.file, 'status', h.status, 'nTagPairs', size(h.tagScene, 1), ...
        'nDistantFeatures', 0, 'tagDistanceM', NaN, 'measuredParallaxDeg', NaN, ...
        'predictedParallaxDeg', NaN, 'ratio', NaN);
    if row.nTagPairs > 0
        n = row.nTagPairs;
        [~, pe] = rigWorldAzEl(rig, h.tagScene, zeros(n, 1));
        [~, we] = vecToAzEl(h.tagWorld);
        q = deg2rad(h.tagSideDeg) / tagSizeM;
        [~, peQ] = rigWorldAzEl(rig, h.tagScene, q);
        [~, fe] = vecToAzEl(h.farScene);
        [pa0, pe0] = rigWorldAzEl(rig, h.farScene, zeros(size(fe)));
        [wa0, we0] = vecToAzEl(h.farWorld);
        dx = wa0 - pa0; dy = we0 - pe0;
        far = fe > farMinElDeg;
        if any(far)
            far = far & hypot(dx - median(dx(far)), dy - median(dy(far))) < farInlierDeg;
        end
        row.nDistantFeatures = sum(far);
        row.tagDistanceM = 1 / median(q);
        if sum(far) >= farMinFeatures
            row.measuredParallaxDeg = median(we - pe) - median(dy(far));
            row.predictedParallaxDeg = median(peQ - pe);
            row.ratio = row.measuredParallaxDeg / row.predictedParallaxDeg;
            row.status = 'used';
        else
            row.status = sprintf('too few distant features (%d)', sum(far));
        end
    end
    summary(end + 1) = row; %#ok<AGROW>
end
r = [summary.ratio];
r = r(isfinite(r));
if isempty(r)
    scale = NaN;
else
    scale = mean(r);
end
end


function [az, el] = rigWorldAzEl(rig, s, q)
dvec = unitRows(s - q(:) .* rig.b);
[az, el] = vecToAzEl(dvec * rig.R');
X = [ones(size(az)), az, el, az.^2, az .* el, el.^2];
az = az + X * rig.cx;
el = el + X * rig.cy;
end


function [gaze, eye, mapper] = readRecording(file)
% Read only the fields the mapping needs, as tables with camelCase names.
gazeFields = {'timestampNs', 'gazeMonoLeftXPx', 'gazeMonoLeftYPx', 'gazeMonoRightXPx', ...
    'gazeMonoRightYPx', 'worn', 'fixationId', 'blinkId', 'azimuthDeg', 'elevationDeg'};
eyeFields = {'timestampNs', 'eyeballCenterLeftXMm', 'eyeballCenterLeftYMm', 'eyeballCenterLeftZMm', ...
    'eyeballCenterRightXMm', 'eyeballCenterRightYMm', 'eyeballCenterRightZMm', ...
    'opticalAxisLeftX', 'opticalAxisLeftY', 'opticalAxisLeftZ', ...
    'opticalAxisRightX', 'opticalAxisRightY', 'opticalAxisRightZ'};
mapperFields = {'timestampNs', 'gazeXPx', 'gazeYPx'};
completed = h5readatt(file, '/', 'completed');
if ~(isequal(completed, 1) || isequal(completed, true) || strcmpi(string(completed), "TRUE"))
    error('defineSceneToWorldCameraGeometry:incomplete', '%s is not marked completed', file);
end
gaze = fieldsToTable(h5read(file, '/Neon/eyeData/raw/gaze/data'), gazeFields);
eye = fieldsToTable(h5read(file, '/Neon/eyeData/raw/3dEyeStates/data'), eyeFields);
mapper = fieldsToTable(h5read(file, '/egocentricMapper/alternativeCameraGaze'), mapperFields);
end


function T = fieldsToTable(s, fields)
T = table();
for k = 1:numel(fields)
    T.(fields{k}) = double(s.(fields{k})(:));
end
T.timestampNs = int64(s.timestampNs(:));
end


function b = drawingOffsetInNeonFrame(forwardMm, upMm, neonPitchDeg)
% Drawing (forward, up) -> Neon frame (x right, y down, z forward), for a
% Neon axis pitched neonPitchDeg below the drawing horizontal.
p = neonPitchDeg;
fwd = forwardMm * cosd(p) - upMm * sind(p);
up = forwardMm * sind(p) + upMm * cosd(p);
b = [0; -up; fwd];
end


function fit = fitRig(fixations, b)
% Kabsch rotation, then Huber quadratic correction, on pooled fixations.
S = []; W = []; Q = [];
for k = 1:numel(fixations)
    S = [S; fixations{k}.fixationScene]; %#ok<AGROW>
    W = [W; fixations{k}.fixationMapper]; %#ok<AGROW>
    Q = [Q; fixations{k}.fixationInverseDistanceD(:)]; %#ok<AGROW>
end
b = b(:)';
ok = all(isfinite(W), 2);
Dv = unitRows(S - Q .* b);
use = ok;
for it = 1:6
    R = kabsch(Dv(use, :), W(use, :));
    r = angleDeg(Dv * R', W);
    use = ok & (r < max(3 * 1.4826 * median(r(ok)), 1.0));
end
[pa, pe] = vecToAzEl(Dv * R');
[wa, we] = vecToAzEl(W);
use = ok & (hypot(wa - pa, we - pe) < 3.0);
X = [ones(size(pa)), pa, pe, pa.^2, pa .* pe, pe.^2];
fit.rotation = R;
fit.correctionAz = huberFit(X(use, :), wa(use) - pa(use));
fit.correctionEl = huberFit(X(use, :), we(use) - pe(use));
fit.nFixations = sum(ok);
fit.nUsed = sum(use);
resAz = wa - pa - X * fit.correctionAz;
resEl = we - pe - X * fit.correctionEl;
fit.residualRobustSdDeg = [robustSd(resAz(use)), robustSd(resEl(use))];
end


function R = kabsch(a, b)
% Rotation R minimizing |R a - b|^2 over rows.
[U, ~, V] = svd(a' * b);
D = diag([1, 1, sign(det(V * U'))]);
R = V * D * U';
end


function beta = huberFit(X, y)
k = 1.345; w = ones(size(y));
for it = 1:30
    sw = sqrt(w);
    beta = (X .* sw) \ (y .* sw);
    r = y - X * beta;
    s = max(robustSd(r), 1e-6);
    w = min(1, k * s ./ max(abs(r), 1e-12));
end
end


function el = worldAxisElevation(R)
[~, el] = vecToAzEl((R' * [0; 0; 1])');
end

function az = worldAxisAzimuth(R)
az = vecToAzEl((R' * [0; 0; 1])');
end

function a = rotationAngleDeg(R)
a = acosd(max(-1, min(1, (trace(R) - 1) / 2)));
end

function v = unitRows(v)
v = v ./ vecnorm(v, 2, 2);
end

function a = angleDeg(u, v)
a = acosd(max(-1, min(1, sum(unitRows(u) .* unitRows(v), 2))));
end

function s = robustSd(x)
x = x(isfinite(x));
s = 1.4826 * median(abs(x - median(x)));
end

function [az, el] = vecToAzEl(v)
v = unitRows(v);
az = rad2deg(atan2(v(:, 1), v(:, 3)));
el = rad2deg(asin(-v(:, 2)));
end


function saveWithReadme(outputPath, README, geometry)
% Save the variables and a top-level README, writing to a temporary file
% first so an interrupted save leaves any existing file intact.
outputFolder = fileparts(outputPath);
if ~isfolder(outputFolder)
    mkdir(outputFolder);
end
lensOffsetMm = geometry.lensOffsetMm;
lensOffsetDrawnMm = geometry.lensOffsetDrawnMm;
lensOffsetScale = geometry.lensOffsetScale;
tagFitSummary = geometry.tagFitSummary;
lensOffsetSource = geometry.lensOffsetSource;
rotation = geometry.rotation;
correctionAz = geometry.correctionAz;
correctionEl = geometry.correctionEl;
fitRecordings = geometry.fitRecordings;
fitSummary = geometry.fitSummary;
priorInverseDistanceOutdoorD = geometry.priorInverseDistanceOutdoorD;
seatingOffsetFlagDeg = geometry.seatingOffsetFlagDeg;
geometryVersion = geometry.geometryVersion;
temporaryPath = string(tempname(outputFolder)) + ".mat";
cleanup = onCleanup(@() deleteIfPresent(temporaryPath));
save(temporaryPath, "README", "lensOffsetMm", "lensOffsetDrawnMm", "lensOffsetScale", ...
    "lensOffsetSource", "tagFitSummary", "rotation", ...
    "correctionAz", "correctionEl", "fitRecordings", "fitSummary", ...
    "priorInverseDistanceOutdoorD", "seatingOffsetFlagDeg", "geometryVersion");
movefile(temporaryPath, outputPath, "f");
end


function deleteIfPresent(path)
if isfile(path)
    delete(path);
end
end
