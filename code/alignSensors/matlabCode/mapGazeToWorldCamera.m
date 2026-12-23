function [rigGaze, metadata] = mapGazeToWorldCamera(gazeTable, eyeTable, mapperTable, options)
% Map Neon gaze into the world camera from the rig's fixed geometry
%
% Syntax:
%   [rigGaze, metadata] = mapGazeToWorldCamera(gazeTable, eyeTable, mapperTable)
%   [rigGaze, metadata] = mapGazeToWorldCamera(..., 'tagFrames', tagFrames, ...
%       'fallbackVergenceBiasDeg', b)
%
% Description:
%   The Neon scene camera and the world camera are held in a fixed relation
%   by the spectacle frame. This routine maps each Neon gaze sample into the
%   world camera with that fixed geometry instead of image matching, which
%   avoids the jitter the egocentric video mapper adds within fixations.
%   The mapper's output is used only for slow information: the seating of
%   the clip-on housing in this recording, how reliable vergence is for this
%   participant, and a second, noisy depth measurement per fixation.
%
%   Model, in unit vectors in the Neon scene-camera frame (x right, y down,
%   z forward, metres):
%
%       d = normalize(s - q * b)    parallax: the gazed point seen from the
%                                   world lens
%       w = C(R d) + seating        rig rotation, fixed angular correction,
%                                   seating offset
%
%   s is the Neon gaze ray, q the inverse distance of the gazed point (1/m,
%   constant within a fixation), b the world lens position relative to the
%   Neon scene lens, R the rig rotation and C a quadratic correction in
%   (azimuth, elevation). b, R and C are read from
%   derived/sceneToWorldCameraGeometry.mat (defineSceneToWorldCameraGeometry.m).
%   q comes from the vergence of the eyes' optical axes, shrunk toward a
%   prior depth and combined with the mapper's per-fixation vertical
%   offset; between fixations it is interpolated linearly in time.
%
%   Vergence is calibrated within the recording, at its opening AprilTag
%   hold (tagFrames, from detectTagFrames). Scene pixels become rays by a
%   polynomial fitted to Neon's own gaze rows. For each tag frame the tag's
%   inverse distance is its angular side over its size, and the vergence is
%   the median over eye samples within 50 ms whose gaze is within 3 deg of
%   the tag centre (at least 5). The participant's vergence at infinity is
%   the median over frames of measured minus geometric vergence
%   (interpupillary distance x inverse distance), assuming unit gain; it
%   needs 20 such frames. Otherwise the bias is fallbackVergenceBiasDeg,
%   the population's bias from derived/vergenceBiasPrior.mat, but no more
%   than the vergence of the recording's 5th-percentile fixation, so nearly
%   all fixations lie no farther than infinity. This holds for any activity,
%   and no recording depends on another.
%
%   World pixels are one-based (x = column, y = row), read through
%   derived/cameraToVisualAngles.mat. This is the MATLAB version of
%   map_recording in code/alignSensors/pythonCode/rig_gaze_mapping.py; the
%   two must agree.
%
% Inputs:
%   gazeTable             - Table. Neon gaze.csv (read with
%                           VariableNamingRule 'preserve') or the
%                           intermediate file's camelCase fields.
%   eyeTable              - Table. Neon 3d_eye_states.csv, same rule.
%   mapperTable           - Table. The egocentric mapper's
%                           alternative_camera_gaze.csv, same rule.
%
% Optional key/value pairs:
%   geometryPath          - Char/string. Rig constants. Default
%                           derived/sceneToWorldCameraGeometry.mat.
%   cameraAnglesPath      - Char/string. Default
%                           derived/cameraToVisualAngles.mat.
%   tagFrames             - Struct from detectTagFrames (ns, corners,
%                           status): this recording's scene frames showing
%                           the AprilTag. Default: none.
%   fallbackVergenceBiasDeg - Scalar. Used when the tag hold is missing
%                           or unusable: the population's vergence bias
%                           (deg), capped as above. Required then. Default
%                           NaN.
%   tagSizePath           - Char/string. Default derived/aprilTagSize.mat.
%   fixationsOnly         - Logical. Return only per-fixation rays and
%                           vergence depth in metadata (fields
%                           fixationScene, fixationMapper,
%                           fixationInverseDistanceD, vergenceBiasDeg,
%                           medianInverseDistanceD, tagStatus,
%                           tagFramesUsed, tagDistanceM), without a geometry
%                           file. Used by defineSceneToWorldCameraGeometry
%                           and defineVergenceBiasPrior; with an unusable
%                           tag hold, the depth fields are NaN unless
%                           priorInverseDistanceD is given.
%   priorInverseDistanceD - Scalar. For fixationsOnly without a tag hold
%                           (the geometry fit): the bias puts the median
%                           fixation at this depth (1/m). Default NaN.
%
% Outputs:
%   rigGaze               - Table with the columns of rig_camera_gaze.csv,
%                           one row per row of mapperTable, at the same
%                           timestamps, so eye cleaning keeps the same
%                           timeline whichever gaze it uses. The mapping
%                           itself uses every Neon gaze sample.
%   metadata              - Struct. Per-recording calibration and summary;
%                           vergenceBiasSource says whether the tag hold or
%                           the fallback depth set the vergence bias, and
%                           tagStatus why the tag hold was not used.
%
% Examples:
%{
    opts = detectImportOptions('gaze.csv'); opts.VariableNamingRule = 'preserve';
    gaze = readtable('gaze.csv', opts);
    opts = detectImportOptions('3d_eye_states.csv'); opts.VariableNamingRule = 'preserve';
    eye = readtable('3d_eye_states.csv', opts);
    opts = detectImportOptions('alternative_camera_gaze.csv'); opts.VariableNamingRule = 'preserve';
    mapper = readtable('alternative_camera_gaze.csv', opts);
    [rigGaze, metadata] = mapGazeToWorldCamera(gaze, eye, mapper);
%}

arguments
    gazeTable table
    eyeTable table
    mapperTable table
    options.geometryPath (1,1) string = ""
    options.cameraAnglesPath (1,1) string = ""
    options.tagFrames struct = struct('ns', zeros(0, 1, 'int64'), 'corners', zeros(0, 4, 2), ...
        'status', "no tag frames given")
    options.fallbackVergenceBiasDeg (1,1) double = NaN
    options.tagSizePath (1,1) string = ""
    options.fixationsOnly (1,1) logical = false
    options.priorInverseDistanceD (1,1) double = NaN
end

useTag = ~isempty(options.tagFrames.ns);
if (options.geometryPath == "" && ~options.fixationsOnly) || options.cameraAnglesPath == "" ...
        || (options.tagSizePath == "" && useTag)
    projectRoot = string(tbLocateProjectSilent('lightLoggerAnalysis'));
    if options.geometryPath == "" && ~options.fixationsOnly
        options.geometryPath = fullfile(projectRoot, "derived", "sceneToWorldCameraGeometry.mat");
    end
    if options.cameraAnglesPath == ""
        options.cameraAnglesPath = fullfile(projectRoot, "derived", "cameraToVisualAngles.mat");
    end
    if options.tagSizePath == ""
        options.tagSizePath = fullfile(projectRoot, "derived", "aprilTagSize.mat");
    end
end

% Constants, as in rig_gaze_mapping.py
minFixationSamples = 20;
mapperDisagreementDeg = 2.0;
fallbackFarPercentile = 5;

pixels = worldPixels(options.cameraAnglesPath);
d = recordingArrays(gazeTable, eyeTable, mapperTable, pixels);
F = fixationTable(d, minFixationSamples);
ipd = ipdM(d);
if useTag
    tagSpec = load(options.tagSizePath, 'tagSizeMm');
    tag = tagVergenceBias(d, scenePixelModel(camelColumns(gazeTable)), options.tagFrames, ...
        tagSpec.tagSizeMm / 1000);
else
    tag = struct('status', string(options.tagFrames.status), 'vergenceBiasDeg', NaN, ...
        'nFrames', 0, 'tagDistanceM', NaN, 'biasSdDeg', NaN);
end
if tag.status == "measured"
    vergenceBiasDeg = tag.vergenceBiasDeg;
    vergenceBiasSource = "tag hold";
elseif options.fixationsOnly && isfinite(options.priorInverseDistanceD)
    vergenceBiasDeg = [];
    vergenceBiasSource = "prior depth";
elseif isfinite(options.fallbackVergenceBiasDeg)
    % The population's bias, capped so nearly all fixations lie no farther
    % than infinity (as fallback_vergence_bias in rig_gaze_mapping.py).
    cap = prctile(F.verg, fallbackFarPercentile, 'Method', 'inclusive');
    if cap < options.fallbackVergenceBiasDeg
        vergenceBiasDeg = cap;
        vergenceBiasSource = "population prior, capped";
    else
        vergenceBiasDeg = options.fallbackVergenceBiasDeg;
        vergenceBiasSource = "population prior";
    end
elseif options.fixationsOnly
    vergenceBiasSource = "";
else
    error('mapGazeToWorldCamera:noVergenceCalibration', ...
        'Tag hold unusable (%s) and no fallbackVergenceBiasDeg given', tag.status);
end

if options.fixationsOnly
    % For the generators: per-fixation scene and mapper rays and vergence
    % depth, before any rig geometry exists.
    if vergenceBiasSource == ""
        qVerg = nan(numel(F.fid), 1);
        vinfo = struct('vergenceBiasDeg', NaN, 'priorMeanD', NaN);
    else
        [qVerg, vinfo] = vergenceDepth(F, ipd, options.priorInverseDistanceD, vergenceBiasDeg);
    end
    rigGaze = table();
    metadata = struct('fixationScene', F.s, 'fixationMapper', F.w, ...
        'fixationInverseDistanceD', qVerg, 'vergenceBiasDeg', vinfo.vergenceBiasDeg, ...
        'medianInverseDistanceD', vinfo.priorMeanD, 'tagStatus', tag.status, ...
        'tagFramesUsed', tag.nFrames, 'tagDistanceM', tag.tagDistanceM);
    return
end

geometry = load(options.geometryPath);
rig.R = geometry.rotation;
rig.cx = geometry.correctionAz(:);
rig.cy = geometry.correctionEl(:);
rig.b = geometry.lensOffsetMm(:)' / 1000;
if isfield(geometry, 'geometryVersion')
    geometryVersion = string(geometry.geometryVersion);
else
    geometryVersion = "";
end

if numel(F.fid) < 10
    error('mapGazeToWorldCamera:tooFewFixations', ...
        'Only %d usable fixations; cannot calibrate the rig mapping', numel(F.fid));
end
[qVerg, vinfo] = vergenceDepth(F, ipd, NaN, vergenceBiasDeg);
qPrior = vinfo.priorMeanD;
[rigRec, cal] = calibrateRecording(rig, F, qVerg, qPrior, geometry.seatingOffsetFlagDeg);
qFix = fuseDepth(qVerg, qPrior, cal.vergenceWeight, cal.qMap, cal.qMapSd);
q = depthPerSample(d, F, qFix, qPrior);

[az, el] = worldAzEl(rigRec, d.s, q);
W = azelToVec(az, el);
px = pixels.toPx(W);

[flagBin, binThr] = binocularDisagreement(d, F);
nF = numel(F.fid);
Wf = nan(nF, 3);
for k = 1:nF
    Wf(k, :) = unitRows(median(W(F.idx{k}, :), 1, 'omitnan'));
end
fixDist = angleDeg(Wf, F.w);
flagMap = false(numel(q), 1);
for k = 1:nF
    if fixDist(k) > mapperDisagreementDeg
        flagMap(F.idx{k}) = true;
    end
end

r = d.mapperRows;
rigGaze = table(d.ns(r), px(r, 1), px(r, 2), az(r), el(r), q(r), d.fid(r), ...
    int8(flagBin(r)), int8(flagMap(r)), int8(~isfinite(px(r, 1))), ...
    'VariableNames', {'timestamp [ns]', 'gaze x [px]', 'gaze y [px]', ...
    'azimuth [deg]', 'elevation [deg]', 'inverse distance [1/m]', 'fixation id', ...
    'binocular disagreement', 'mapper disagreement', 'outside image'});

finite = isfinite(fixDist);
metadata = struct( ...
    'geometryVersion', geometryVersion, ...
    'seatingOffsetAzDeg', cal.seatingOffsetDeg(1), ...
    'seatingOffsetElDeg', cal.seatingOffsetDeg(2), ...
    'seatingFlag', cal.seatingFlag, ...
    'vergenceBiasDeg', vinfo.vergenceBiasDeg, ...
    'vergenceBiasSource', vergenceBiasSource, ...
    'tagStatus', tag.status, ...
    'tagFramesUsed', tag.nFrames, ...
    'tagDistanceM', tag.tagDistanceM, ...
    'tagBiasSdDeg', tag.biasSdDeg, ...
    'fallbackVergenceBiasDeg', fallbackOrNan(vergenceBiasSource, options.fallbackVergenceBiasDeg), ...
    'vergenceWeight', cal.vergenceWeight, ...
    'vergenceSlope', cal.vergenceSlope, ...
    'priorInverseDistanceD', qPrior, ...
    'priorSdD', vinfo.priorSdD, ...
    'vergenceNoiseD', vinfo.vergenceNoiseD, ...
    'interpupillaryDistanceM', ipd, ...
    'nFixations', nF, ...
    'binocularThresholdPx', binThr, ...
    'fixationDistanceToMapperMedianDeg', median(fixDist(finite)), ...
    'mapperDisagreementFixationFraction', mean(fixDist(finite) > mapperDisagreementDeg));
end


%% ------------------------------------------------------------ input tables
function T = camelColumns(T)
% CSV header -> camelCase field, the rule of string_to_hdf5_field_name
names = T.Properties.VariableNames;
for k = 1:numel(names)
    words = regexp(names{k}, '[a-zA-Z0-9]+', 'match');
    first = words{1};
    if all(isstrprop(first(isletter(first)), 'upper')) && any(isletter(first))
        out = lower(first);
    else
        out = [lower(first(1)) first(2:end)];
    end
    for j = 2:numel(words)
        out = [out upper(words{j}(1)) words{j}(2:end)]; %#ok<AGROW>
    end
    names{k} = out;
end
T.Properties.VariableNames = names;
end


function d = recordingArrays(gazeTable, eyeTable, mapperTable, pixels)
g = camelColumns(gazeTable);
e = camelColumns(eyeTable);
m = camelColumns(mapperTable);
ns = int64(g.timestampNs);
if ~isequal(ns, int64(e.timestampNs))
    error('mapGazeToWorldCamera:timestamps', 'gaze.csv and 3d_eye_states.csv timestamps differ');
end
% mapper rows onto the Neon gaze grid, by timestamp
[hit, loc] = ismember(int64(m.timestampNs), ns);
if ~all(hit)
    error('mapGazeToWorldCamera:timestamps', '%d mapper timestamps are not Neon gaze timestamps', sum(~hit));
end
wx = nan(numel(ns), 1); wy = nan(numel(ns), 1);
mx = double(m.gazeXPx); my = double(m.gazeYPx);
wx(loc(hit)) = mx(hit);
wy(loc(hit)) = my(hit);

s = azelToVec(double(g.azimuthDeg), double(g.elevationDeg));
worn = toNumber(g.worn) > 0;
blink = isfinite(toNumber(g.blinkId));
d.ns = ns;
d.mapperRows = loc;
d.t = double(ns - ns(1)) / 1e9;
d.fid = toNumber(g.fixationId);
d.s = s;
d.obs = ~(worn & ~blink & all(isfinite(s), 2));
d.w = pixels.toVec(wx, wy);
d.monoL = double([g.gazeMonoLeftXPx, g.gazeMonoLeftYPx]);
d.monoR = double([g.gazeMonoRightXPx, g.gazeMonoRightYPx]);
d.cL = double([e.eyeballCenterLeftXMm, e.eyeballCenterLeftYMm, e.eyeballCenterLeftZMm]);
d.cR = double([e.eyeballCenterRightXMm, e.eyeballCenterRightYMm, e.eyeballCenterRightZMm]);
d.aL = double([e.opticalAxisLeftX, e.opticalAxisLeftY, e.opticalAxisLeftZ]);
d.aR = double([e.opticalAxisRightX, e.opticalAxisRightY, e.opticalAxisRightZ]);
end


function x = toNumber(x)
if islogical(x) || isnumeric(x)
    x = double(x);
elseif iscell(x) || isstring(x)
    x = str2double(x);
else
    x = double(x);
end
x = x(:);
end


%% ------------------------------------------------------------ geometry helpers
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

function v = azelToVec(az, el)
az = deg2rad(az(:)); el = deg2rad(el(:));
v = [cos(el) .* sin(az), -sin(el), cos(el) .* cos(az)];
end

function [az, el] = vecToAzEl(v)
v = unitRows(v);
az = rad2deg(atan2(v(:, 1), v(:, 3)));
el = rad2deg(asin(-v(:, 2)));
end

function X = quadTerms(az, el)
X = [ones(size(az)), az, el, az.^2, az .* el, el.^2];
end

function [az, el] = worldAzEl(rig, s, q)
dvec = unitRows(s - q(:) .* rig.b);
[az, el] = vecToAzEl(dvec * rig.R');
X = quadTerms(az, el);
az = az + X * rig.cx;
el = el + X * rig.cy;
end

function k = parallaxDegPerDioptre(rig, s)
n = size(s, 1);
[~, e0] = worldAzEl(rig, s, zeros(n, 1));
[~, e1] = worldAzEl(rig, s, ones(n, 1));
k = e0 - e1;
end


%% ------------------------------------------------------------ world pixels
function P = worldPixels(cameraAnglesPath)
% World unit vector <-> one-based world pixel (x = column, y = row).
% Forward: bilinear interpolation of unitDirections. Inverse: Gauss-Newton
% on that map, started from the nearest point of a coarse grid.
cal = load(cameraAnglesPath, 'unitDirections');
U = double(cal.unitDirections);
[nRows, nCols, ~] = size(U);
step = 4;
rows = 1:step:nRows; cols = 1:step:nCols;
[cc, rr] = meshgrid(cols, rows);
lin = sub2ind([nRows nCols], rr(:), cc(:));
Uf = reshape(U, [], 3);
[az, el] = vecToAzEl(Uf(lin, :));
good = isfinite(az) & isfinite(el);
seedXY = [cc(good), rr(good)];
seedAzEl = [az(good), el(good)];
searcher = KDTreeSearcher(seedAzEl);

P.toVec = @toVec;
P.toPx = @toPx;

    function out = toVec(x, y)
        x = double(x(:)); y = double(y(:));
        out = nan(numel(x), 3);
        ok = isfinite(x) & isfinite(y);
        for c = 1:3
            out(ok, c) = interp2(U(:, :, c), x(ok), y(ok), 'linear', NaN);
        end
        out = unitRows(out);
    end

    function [a, e] = azelAt(x, y)
        [a, e] = vecToAzEl(toVec(x, y));
    end

    function out = toPx(w)
        iters = 8; h = 1e-3;
        [ta, te] = vecToAzEl(w);
        out = nan(size(w, 1), 2);
        ok = isfinite(ta) & isfinite(te);
        if ~any(ok)
            return
        end
        j = knnsearch(searcher, [ta(ok), te(ok)]);
        x = seedXY(j, 1); y = seedXY(j, 2);
        ta = ta(ok); te = te(ok);
        for it = 1:iters
            [a0, e0] = azelAt(x, y);
            [ax, ex] = azelAt(x + h, y);
            [ay, ey] = azelAt(x, y + h);
            J11 = (ax - a0) / h; J21 = (ex - e0) / h;
            J12 = (ay - a0) / h; J22 = (ey - e0) / h;
            ra = ta - a0; re = te - e0;
            detJ = J11 .* J22 - J12 .* J21;
            x = x + (J22 .* ra - J12 .* re) ./ detJ;
            y = y + (-J21 .* ra + J11 .* re) ./ detJ;
            x = min(max(x, 1), nCols - 1 - h);
            y = min(max(y, 1), nRows - 1 - h);
        end
        [a0, e0] = azelAt(x, y);
        bad = ~(hypot(a0 - ta, e0 - te) < 1e-3);
        x(bad) = NaN; y(bad) = NaN;
        out(ok, :) = [x, y];
    end
end


%% ------------------------------------------------------------ binocular signals
function v = vergenceDeg(d)
u = unitRows(d.cR - d.cL);
v = rad2deg(asin(max(-1, min(1, sum(d.aL .* u, 2)))) ...
    - asin(max(-1, min(1, sum(d.aR .* u, 2)))));
end

function ipd = ipdM(d)
ipd = median(vecnorm(d.cR - d.cL, 2, 2), 'omitnan') / 1000;
end


%% ------------------------------------------------------------ fixations
function F = fixationTable(d, minSamples)
corrLag = 5;
ok = ~d.obs;
hv = vergenceDeg(d);
ids = unique(d.fid(ok & d.fid > 0));
F.fid = []; F.idx = {}; F.t0 = []; F.t1 = [];
F.s = zeros(0, 3); F.w = zeros(0, 3); F.verg = []; F.vergSem = [];
for i = ids'
    idx = find(ok & d.fid == i);
    if numel(idx) < minSamples
        continue
    end
    w = d.w(idx, :);
    wok = all(isfinite(w), 2);
    F.fid(end+1, 1) = i;
    F.idx{end+1, 1} = idx;
    F.t0(end+1, 1) = d.t(idx(1));
    F.t1(end+1, 1) = d.t(idx(end));
    F.s(end+1, :) = unitRows(median(d.s(idx, :), 1));
    if sum(wok) >= minSamples
        F.w(end+1, :) = unitRows(median(w(wok, :), 1));
    else
        F.w(end+1, :) = nan(1, 3);
    end
    F.verg(end+1, 1) = median(hv(idx), 'omitnan');
    F.vergSem(end+1, 1) = robustSd(hv(idx)) / sqrt(max(numel(idx) / corrLag, 1));
end
end


%% ------------------------------------------------------------ vergence at the tag hold
function f = scenePixelModel(g)
% Scene pixel (zero-based, as Neon's gaze) -> unit ray, by a polynomial of
% degree 5 in (x, y) fitted by least squares to Neon's own gaze rows (pixel
% -> azimuth, elevation). Defined near the image edge, outside the gaze
% samples. As scene_pixel_model in rig_gaze_mapping.py.
x = toNumber(g.gazeXPx); y = toNumber(g.gazeYPx);
az = toNumber(g.azimuthDeg); el = toNumber(g.elevationDeg);
ok = isfinite(x) & isfinite(y) & isfinite(az) & isfinite(el);
coef = sceneTerms(x(ok), y(ok)) \ [az(ok), el(ok)];
f = @(p) sceneRay(sceneTerms(p(:, 1), p(:, 2)) * coef);
end

function X = sceneTerms(px, py)
degree = 5; centre = [800, 600]; scale = 800;
u = (px(:) - centre(1)) / scale; v = (py(:) - centre(2)) / scale;
X = zeros(numel(u), (degree + 1) * (degree + 2) / 2);
c = 0;
for i = 0:degree
    for j = 0:(degree - i)
        c = c + 1;
        X(:, c) = u.^i .* v.^j;
    end
end
end

function v = sceneRay(a)
v = azelToVec(a(:, 1), a(:, 2));
end

function p = quadCentre(c)
% Diagonal intersection of a quadrilateral (4 x 2), corners in order.
p1 = c(1, :)'; p2 = c(2, :)'; p3 = c(3, :)'; p4 = c(4, :)';
t = [p3 - p1, p2 - p4] \ (p2 - p1);
p = (p1 + t(1) * (p3 - p1))';
end

function tag = tagVergenceBias(d, toRay, tagFrames, tagSizeM)
% The participant's vergence at infinity, from the recording's tag hold.
windowNs = int64(0.05 * 1e9); onTagDeg = 3; minSamples = 5; minFrames = 20;
hv = vergenceDeg(d); ipd = ipdM(d);
n = numel(tagFrames.ns);
q = nan(n, 1); v = nan(n, 1);
for k = 1:n
    c = squeeze(tagFrames.corners(k, :, :));
    rays = toRay(c);
    side = mean(angleDeg(rays, rays([2 3 4 1], :)));
    centre = unitRows(toRay(quadCentre(c)));
    if ~isfinite(side) || ~all(isfinite(centre))
        continue
    end
    lo = find(d.ns >= tagFrames.ns(k) - windowNs, 1);
    hi = find(d.ns <= tagFrames.ns(k) + windowNs, 1, 'last');
    sel = (lo:hi)';
    sel = sel(~d.obs(sel));
    on = sel(angleDeg(d.s(sel, :), repmat(centre, numel(sel), 1)) < onTagDeg);
    if numel(on) < minSamples
        continue
    end
    q(k) = deg2rad(side) / tagSizeM;
    v(k) = median(hv(on), 'omitnan');
end
ok = isfinite(q) & isfinite(v);
q = q(ok); v = v(ok);
tag = struct('status', "measured", 'vergenceBiasDeg', NaN, 'nFrames', numel(q), ...
    'tagDistanceM', NaN, 'biasSdDeg', NaN);
if numel(q) < minFrames
    tag.status = sprintf("tag not fixated in enough frames (%d)", numel(q));
    return
end
residual = v - rad2deg(ipd * q);
tag.vergenceBiasDeg = median(residual);
tag.tagDistanceM = median(1 ./ q);
tag.biasSdDeg = robustSd(residual);
end

function x = fallbackOrNan(source, prior)
x = NaN;
if startsWith(source, "population prior")
    x = prior;
end
end


%% ------------------------------------------------------------ depth
function [q, info] = vergenceDepth(F, ipd, qPrior, vergenceBiasDeg)
minDepthSd = 0.05; minVergNoise = 0.02;
v = F.verg; vs = F.vergSem;
if isempty(vergenceBiasDeg)
    vergenceBiasDeg = median(v, 'omitnan') - rad2deg(ipd * qPrior);
end
m = deg2rad(v - vergenceBiasDeg) / ipd;
sm = max(deg2rad(vs) / ipd, minVergNoise);
mu = median(m, 'omitnan');
sp2 = max(robustSd(m)^2 - median(sm, 'omitnan')^2, minDepthSd^2);
fin = isfinite(m);
mm = m; mm(~fin) = 0;
num = mu / sp2 + fin .* mm ./ sm.^2;
den = 1 / sp2 + fin ./ sm.^2;
q = max(num ./ den, 0);
info = struct('vergenceBiasDeg', vergenceBiasDeg, 'priorMeanD', mu, ...
    'priorSdD', sqrt(sp2), 'vergenceNoiseD', median(sm, 'omitnan'));
end

function q = depthPerSample(d, F, qF, qDefault)
t = d.t; q = nan(numel(t), 1);
for k = 1:numel(qF)
    q(t >= F.t0(k) & t <= F.t1(k)) = qF(k);
end
known = isfinite(q);
if any(known)
    tk = t(known); qk = q(known);
    qi = interp1(tk, qk, t(~known), 'linear');
    qi(t(~known) < tk(1)) = qk(1);
    qi(t(~known) > tk(end)) = qk(end);
    q(~known) = qi;
end
q(~isfinite(q)) = qDefault;
end


%% ------------------------------------------------------------ per-recording calibration
function [r, cal] = calibrateRecording(rig, F, qVerg, qPrior, flagDeg)
S = F.s; Wm = F.w;
[a0, e0] = worldAzEl(rig, S, repmat(qPrior, size(S, 1), 1));
[am, em] = vecToAzEl(Wm);
dx = am - a0; dy = em - e0;
ok = isfinite(dx);
off = [median(dx(ok)), median(dy(ok))];
r = rig;
r.cx(1) = r.cx(1) + off(1);
r.cy(1) = r.cy(1) + off(2);
dx = dx - off(1); dy = dy - off(2);
k = parallaxDegPerDioptre(r, S);
sdH = robustSd(dx);
good = ok & abs(dx) < 3 * sdH & abs(dy) < 3 * max(robustSd(dy), sdH);
pred = -(qVerg - qPrior) .* k;
if sum(good) > 50 && std(pred(good), 1) > 1e-6
    p = polyfit(pred(good), dy(good), 1);
    slope = p(1);
else
    slope = 0;
end
qMap = qPrior - dy ./ k;
qMap(~good) = NaN;
cal = struct('seatingOffsetDeg', off, 'seatingFlag', hypot(off(1), off(2)) > flagDeg, ...
    'vergenceWeight', min(max(slope, 0), 1), 'vergenceSlope', slope, ...
    'qMap', qMap, 'qMapSd', sdH ./ k);
end

function q = fuseDepth(qVerg, qPrior, lam, qMap, qMapSd)
minDepthSd = 0.05;
qv = qPrior + lam * (qVerg - qPrior);
varV = max((1 - lam) * robustSd(qVerg)^2, minDepthSd^2);
okm = isfinite(qMap);
sdm = qMapSd; sdm(~okm) = 1;
wM = okm ./ sdm.^2;
qm = qMap; qm(~okm) = 0;
q = (qv / varV + qm .* wM) ./ (1 / varV + wM);
q = max(q, 0);
end


%% ------------------------------------------------------------ quality flags
function [flag, thr] = binocularDisagreement(d, F)
z = 4.0;
dispLR = d.monoL - d.monoR;
dev = nan(size(dispLR, 1), 1);
for k = 1:numel(F.fid)
    idx = F.idx{k};
    dev(idx) = vecnorm(dispLR(idx, :) - median(dispLR(idx, :), 1), 2, 2);
end
thr = z * robustSd(dev);
flag = dev > thr;
end
