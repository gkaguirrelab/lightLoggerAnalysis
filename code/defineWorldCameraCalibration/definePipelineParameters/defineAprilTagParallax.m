function tagHolds = defineAprilTagParallax(options)
% DEFINEAPRILTAGPARALLAX Measure the opening AprilTag hold of each
% recording in both cameras, and save the ray pairs to
% derived/aprilTagParallax.mat.
%
%   tagHolds = defineAprilTagParallax() measures, for each recording, the
%   AprilTag that an experimenter holds at the end of a tape measure at the
%   start of the recording (derived/aprilTagSize.mat). The tag is a near
%   target of known size seen by both the Neon scene camera and the world
%   camera. Matched with distant image features, it measures the parallax
%   between the two cameras. defineSceneToWorldCameraGeometry.m reads this
%   file to set the length of the lens offset; this generator only measures,
%   so the slow video step runs once, and is rerun as recordings arrive.
%
%   For each intermediate.hdf5 (read-only):
%   1. The tag (tag36h11, tagId) is searched for in every 10th scene frame
%      within the first 240 s of the world recording. The hold is the span
%      of those detections, padded by 1 s, searched frame by frame.
%   2. For each scene detection, the world frame nearest in time (within
%      20 ms) is searched at 2x. Each pair gives the tag centre's scene and
%      world rays (unit vectors) and the tag's angular side in the scene
%      camera. Detections larger than 1.35 x the median (close-ups after the
%      hold) are dropped.
%   3. In 24 frames over the hold, SIFT features are matched between the
%      scene frame (scaled 0.45, to the world camera's scale) and the world
%      frame, giving scene and world rays of image features. Which of them
%      count as distant is decided by the geometry fit.
%   Scene pixels are zero-based (as Neon's gaze) and turned into rays by
%   linear interpolation of Neon's own gaze rows (pixel <-> azimuth,
%   elevation). World pixels are one-based, through cameraToVisualAngles.mat.
%   Rays use the Neon convention: x right, y down, z forward.
%
%   A recording with no usable hold is kept, with an empty measurement and
%   a status saying why: no scene or world video in the file, file not
%   marked completed, tag not detected in the scene video, or tag not
%   detected in a matching world frame.
%
%   rig_gaze_mapping.measure_tag_hold is the Python version of the
%   measurement (OpenCV detectors, so close to but not identical with this
%   one); rig_gaze_mapping.load_tag_holds reads this file.
%
% Optional key/value pairs:
%   recordingFiles   - String array of intermediate HDF5 files. Default:
%                      every intermediate.hdf5 of the outdoor activities
%                      (activities) under the study's data folder.
%   activities       - Activities searched by default. Default
%                      ["walkOutdoor", "walkBiopond", "sitBiopond"]: the
%                      geometry fit needs distant features, so only
%                      outdoor recordings are useful.
%   tagSizePath      - Default derived/aprilTagSize.mat.
%   cameraAnglesPath - Default derived/cameraToVisualAngles.mat.
%   outputPath       - Where to save (default derived/aprilTagParallax.mat).
%   save             - Logical. Default true.
%
% Outputs:
%   tagHolds         - Struct array, one element per recording: file,
%                      subject, activity, status, tagScene, tagWorld (n x 3
%                      rays), tagSideDeg (n x 1), tagTime (n x 1, common
%                      clock s), farScene, farWorld (m x 3 rays).
%
% Examples:
%{
    tagHolds = defineAprilTagParallax();
%}
%
% See also: defineAprilTagSize, defineSceneToWorldCameraGeometry

arguments
    options.recordingFiles string = string.empty
    options.activities string = ["walkOutdoor", "walkBiopond", "sitBiopond"]
    options.tagSizePath (1,1) string = ""
    options.cameraAnglesPath (1,1) string = ""
    options.outputPath (1,1) string = ""
    options.save (1,1) logical = true
end

projectRoot = string(tbLocateProjectSilent('lightLoggerAnalysis'));
if options.tagSizePath == ""
    options.tagSizePath = fullfile(projectRoot, "derived", "aprilTagSize.mat");
end
if options.cameraAnglesPath == ""
    options.cameraAnglesPath = fullfile(projectRoot, "derived", "cameraToVisualAngles.mat");
end
if options.outputPath == ""
    options.outputPath = fullfile(projectRoot, "derived", "aprilTagParallax.mat");
end
if isempty(options.recordingFiles)
    options.recordingFiles = findRecordings(options.activities);
end

tagSpec = load(options.tagSizePath, 'tagId');
tagHolds = struct('file', {}, 'subject', {}, 'activity', {}, 'status', {}, ...
    'tagScene', {}, 'tagWorld', {}, 'tagSideDeg', {}, 'tagTime', {}, ...
    'farScene', {}, 'farWorld', {});
for k = 1:numel(options.recordingFiles)
    h = measureTagHold(options.recordingFiles(k), tagSpec.tagId, options.cameraAnglesPath);
    tagHolds(end + 1) = h; %#ok<AGROW>
    fprintf('%s %s: %s (%d tag pairs, %d feature pairs)\n', h.subject, h.activity, ...
        h.status, size(h.tagScene, 1), size(h.farScene, 1));
end

if options.save
    README = sprintf([ ...
        'Created by defineAprilTagParallax.m.\n' ...
        'The opening AprilTag hold of each recording, seen by the Neon scene camera and\n' ...
        'the world camera. defineSceneToWorldCameraGeometry.m uses it to set the length\n' ...
        'of the lens offset.\n' ...
        'tagHolds: one element per recording (file, subject, activity, status). status\n' ...
        '  is "measured", or why there is no measurement. tagScene, tagWorld: unit rays\n' ...
        '  (n x 3; x right, y down, z forward) of the tag centre in the scene and world\n' ...
        '  cameras, in time-matched frames (within 20 ms). tagSideDeg: the tag''s angular\n' ...
        '  side in the scene camera (deg); distance = tag size / angular side.\n' ...
        '  tagTime: common-clock time (s). farScene, farWorld: rays of SIFT features\n' ...
        '  matched between the scene and world frames over the hold (m x 3).\n' ...
        'tagId: the tag measured (tag36h11).\n' ...
        'dateGenerated: when the measurements were made.\n']);
    saveWithReadme(options.outputPath, README, tagHolds, tagSpec.tagId);
    fprintf("Saved %s\n", options.outputPath);
end
end


function files = findRecordings(activities)
root = fullfile(string(getpref('lightLoggerAnalysis', 'dropboxBaseDir')), ...
    "FLIC_data", "lightLogger", "scriptedIndoorOutdoor_2026_photophobia");
files = string.empty(0, 1);
for a = activities(:)'
    d = dir(fullfile(root, "FLIC_*", a, "*", "intermediate.hdf5"));
    d = d([d.bytes] > 0);
    files = [files; string(fullfile({d.folder}, {d.name}))']; %#ok<AGROW>
end
files = sort(files);
end


%% ------------------------------------------------------------ AprilTag hold
function h = measureTagHold(file, tagId, cameraAnglesPath)
% Tag and distant-feature ray pairs from a recording's opening tag hold.
% Same steps as rig_gaze_mapping.measure_tag_hold: coarse search of every
% 10th scene frame in the first 240 s of the world recording; frame-by-
% frame search over that span padded by 1 s; for each scene detection the
% world frame nearest in time (within 20 ms) is searched at 2x; close-ups
% (> 1.35 x the median size) are dropped; SIFT matches in 24 frames over
% the hold. Scene pixels are zero-based (as Neon's gaze), world pixels
% one-based.
searchS = 240; coarseStep = 10; matchS = 0.02; closeupFactor = 1.35;
farFrames = 24; siftScale = 0.45;
parts = split(string(file), filesep);
h = struct('file', char(file), 'subject', char(parts(end - 3)), ...
    'activity', char(parts(end - 2)), 'status', 'measured', 'tagScene', zeros(0, 3), ...
    'tagWorld', zeros(0, 3), 'tagSideDeg', zeros(0, 1), 'tagTime', zeros(0, 1), ...
    'farScene', zeros(0, 3), 'farWorld', zeros(0, 3));
try
    completed = h5readatt(file, '/', 'completed');
    if ~(isequal(completed, 1) || isequal(completed, true) || strcmpi(string(completed), "TRUE"))
        h.status = 'file not marked completed';
        return
    end
    sInfo = h5info(file, '/Neon/sceneVideo/frames');
    wInfo = h5info(file, '/GKA/worldVideo/frames');
catch
    h.status = 'no scene or world video in file';
    return
end
sSize = sInfo.Dataspace.Size;              % [3 width height n]
wSize = wInfo.Dataspace.Size;              % [width height n]
st = h5read(file, '/Neon/sceneVideo/commonTCorrected');
wt = h5read(file, '/GKA/worldVideo/commonTCorrected');
toRay = scenePixelRays(h5read(file, '/Neon/eyeData/raw/gaze/data'));
P = worldPixelMap(cameraAnglesPath);
sceneFrame = @(k) permute(h5read(file, '/Neon/sceneVideo/frames', [1 1 1 k], [sSize(1:3) 1]), [3 2 1]);
worldFrame = @(k) h5read(file, '/GKA/worldVideo/frames', [1 1 k], [wSize(1:2) 1])';

window = find(st >= wt(1) & st <= wt(1) + searchS);
coarse = [];
for k = window(1:coarseStep:end)'
    if ~isempty(findTag(im2gray(sceneFrame(k)), tagId))
        coarse(end + 1) = k; %#ok<AGROW>
    end
end
if isempty(coarse)
    h.status = 'tag not detected in scene video';
    return
end
t0 = st(min(coarse)) - 1; t1 = st(max(coarse)) + 1;
ts = []; cs = zeros(0, 2); side = []; cw = zeros(0, 2);
for k = find(st >= t0 & st <= t1 & st >= wt(1))'
    c = findTag(im2gray(sceneFrame(k)), tagId);
    if isempty(c), continue; end
    [dt, kw] = min(abs(wt - st(k)));
    if dt > matchS, continue; end
    w = findTag(imresize(worldFrame(kw), 2, 'bicubic'), tagId);
    if isempty(w), continue; end
    c0 = c - 1;                             % zero-based scene pixels
    v = toRay(c0);
    ts(end + 1, 1) = st(k); %#ok<AGROW>
    cs(end + 1, :) = quadCentre(c0); %#ok<AGROW>
    side(end + 1, 1) = mean(angleDeg(v, v([2 3 4 1], :))); %#ok<AGROW>
    cw(end + 1, :) = quadCentre((w - 0.5) / 2 + 0.5); %#ok<AGROW>
end
if isempty(ts)
    h.status = 'tag not detected in a matching world frame';
    return
end
keep = isfinite(side);
keep = keep & side < closeupFactor * median(side(keep));
tagScene = toRay(cs(keep, :));
tagWorld = P.toVec(cw(keep, 1), cw(keep, 2));
good = all(isfinite(tagScene), 2) & all(isfinite(tagWorld), 2);
sideK = side(keep); tK = ts(keep);
h.tagScene = tagScene(good, :); h.tagWorld = tagWorld(good, :);
h.tagSideDeg = sideK(good); h.tagTime = tK(good);
if isempty(h.tagTime)
    h.status = 'tag not detected in a matching world frame';
    return
end

farS = zeros(0, 3); farW = zeros(0, 3);
for t = linspace(min(h.tagTime), max(h.tagTime), farFrames)
    [~, k] = min(abs(st - t)); [dt, kw] = min(abs(wt - st(k)));
    if dt > matchS, continue; end
    S = imresize(im2gray(sceneFrame(k)), siftScale);
    W = worldFrame(kw);
    p1 = selectStrongest(detectSIFTFeatures(S), 4000);
    p2 = selectStrongest(detectSIFTFeatures(W), 4000);
    if p1.Count < 2 || p2.Count < 2, continue; end
    [f1, v1] = extractFeatures(S, p1); [f2, v2] = extractFeatures(W, p2);
    pairs = matchFeatures(f1, f2, 'MaxRatio', 0.75, 'MatchThreshold', 100, 'Unique', false);
    if size(pairs, 1) < 20, continue; end
    q1 = (v1.Location(pairs(:, 1), :) - 0.5) / siftScale - 0.5;   % zero-based scene
    q2 = double(v2.Location(pairs(:, 2), :));                     % one-based world
    farS = [farS; toRay(double(q1))]; %#ok<AGROW>
    farW = [farW; P.toVec(q2(:, 1), q2(:, 2))]; %#ok<AGROW>
end
good = all(isfinite(farS), 2) & all(isfinite(farW), 2);
h.farScene = farS(good, :); h.farWorld = farW(good, :);
end


function c = findTag(I, tagId)
% Corners (4 x 2, MATLAB image coordinates) of tag tagId, or [].
[ids, loc] = readAprilTag(I, "tag36h11");
c = [];
j = find(ids == tagId, 1);
if ~isempty(j)
    c = double(loc(:, :, j));
end
end


function p = quadCentre(c)
% Diagonal intersection of a quadrilateral, corners in order.
p1 = c(1, :)'; p2 = c(2, :)'; p3 = c(3, :)'; p4 = c(4, :)';
t = [p3 - p1, p2 - p4] \ (p2 - p1);
p = (p1 + t(1) * (p3 - p1))';
end


function f = scenePixelRays(gaze)
% Scene pixel (zero-based) -> unit ray, by linear interpolation of Neon's
% own gaze rows (pixel <-> azimuth, elevation).
x = double(gaze.gazeXPx(:)); y = double(gaze.gazeYPx(:));
az = double(gaze.azimuthDeg(:)); el = double(gaze.elevationDeg(:));
ok = isfinite(x) & isfinite(y) & isfinite(az) & isfinite(el);
% Repeated gaze pixels carry identical angles, so averaging them is exact.
warningState = warning('off', 'MATLAB:scatteredInterpolant:DupPtsAvValuesWarnId');
restoreWarning = onCleanup(@() warning(warningState));
Fa = scatteredInterpolant(x(ok), y(ok), az(ok), 'linear', 'none');
Fe = scatteredInterpolant(x(ok), y(ok), el(ok), 'linear', 'none');
f = @(p) azelToVec(Fa(p(:, 1), p(:, 2)), Fe(p(:, 1), p(:, 2)));
end


function P = worldPixelMap(cameraAnglesPath)
% One-based world pixel -> unit ray, bilinear on unitDirections.
cal = load(cameraAnglesPath, 'unitDirections');
U = double(cal.unitDirections);
P.toVec = @toVec;
    function out = toVec(x, y)
        x = double(x(:)); y = double(y(:));
        out = nan(numel(x), 3);
        ok = isfinite(x) & isfinite(y);
        for c = 1:3
            out(ok, c) = interp2(U(:, :, c), x(ok), y(ok), 'linear', NaN);
        end
        out = unitRows(out);
    end
end


function v = azelToVec(az, el)
az = deg2rad(az(:)); el = deg2rad(el(:));
v = [cos(el) .* sin(az), -sin(el), cos(el) .* cos(az)];
end


function v = unitRows(v)
v = v ./ vecnorm(v, 2, 2);
end


function a = angleDeg(u, v)
a = acosd(max(-1, min(1, sum(unitRows(u) .* unitRows(v), 2))));
end


function saveWithReadme(outputPath, README, tagHolds, tagId)
% Save the variables and a top-level README, writing to a temporary file
% first so an interrupted save leaves any existing file intact.
outputFolder = fileparts(outputPath);
if ~isfolder(outputFolder)
    mkdir(outputFolder);
end
dateGenerated = char(datetime('now', 'Format', 'yyyy-MM-dd'));
temporaryPath = string(tempname(outputFolder)) + ".mat";
cleanup = onCleanup(@() deleteIfPresent(temporaryPath));
save(temporaryPath, "README", "tagHolds", "tagId", "dateGenerated");
movefile(temporaryPath, outputPath, "f");
end


function deleteIfPresent(path)
if isfile(path)
    delete(path);
end
end
