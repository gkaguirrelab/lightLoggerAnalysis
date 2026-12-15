function A = alignClocksFromRoll(imuTimeS, imuRollRateDegS, sceneTimeS, readSceneFrame, worldTimeS, readWorldFrame, options)
% ALIGNCLOCKSFROMROLL Aligns the temporal support of the Neon scene video,
% the world-camera video and the Neon IMU using head roll, which all three
% record.
%
% Head roll rotates both head-fixed cameras about their optical axes, so
% the frame-to-frame rotation of each video is a copy of the IMU roll
% rate. For each camera, the routine measures image rotation between
% frames (ORB features, MSAC similarity fit), finds the time shift that
% best aligns it with the IMU roll increment over the same interval, and
% does so in successive blocks so that slow drift is captured. A straight
% line (offset + drift) fitted to the block estimates gives the correction
% at every sample. The world and scene videos are also compared directly.
%
% Radial lens distortion is symmetric about the principal point, so a pure
% roll appears as a pure image rotation in a wide-angle camera without
% undistortion. Moving people and objects are rejected as outliers.
%
% Inputs:
%   imuTimeS        - nImu x 1 IMU sample times (s)
%   imuRollRateDegS - nImu x 1 roll rate (deg/s). For the Neon IMU this is
%                     gyroYDegS.
%   sceneTimeS      - nScene x 1 Neon scene-camera frame times (s)
%   readSceneFrame  - function handle, readSceneFrame(k) returns frame k
%                     as an image (grey or RGB, any numeric class)
%   worldTimeS      - nWorld x 1 world-camera frame times (s)
%   readWorldFrame  - function handle, readWorldFrame(k) returns frame k
%
% All three time vectors should already be on the common clock to within
% the search range (maxLagS).
%
% Name-Value Arguments:
%   reference       - clock the others are aligned to: "scene" (default;
%                     Neon gaze is defined on the scene camera) or "imu"
%   sceneFrameStep  - analyse every n-th scene frame (default 1, ~30 Hz)
%   worldFrameStep  - analyse every n-th world frame (default 4, i.e.
%                     ~30 Hz pairs from a 120 Hz camera)
%   sceneScale, worldScale - image downsampling before feature detection
%                     (defaults 0.5 and 1)
%   nFeatures       - strongest ORB features kept per frame (default 2000)
%   minInliers      - pairs with fewer MSAC inliers are dropped (default 50)
%   maxLagS         - lag search range, +/- (default 0.2 s)
%   blockS          - block length for offset estimates (default 60 s)
%   minBlockCorr    - blocks with |r| below this are not used in the drift
%                     fit (default 0.6). Blocks without walking or head
%                     movement have little roll to align on.
%   timeRangeS      - restrict the analysis to [t0 t1] (default all)
%   nBoot           - bootstrap replicates per block (default 200)
%   bootSegmentS    - length of the contiguous segments resampled by the
%                     moving-block bootstrap (default 2 s)
%   goodSEms, poorSEms - thresholds on the median SE of the world-clock
%                     correction for the quality label (defaults 2, 5 ms)
%   rotation        - A.rotation from an earlier call: skips the video
%                     analysis and re-estimates lags only (default none)
%   verbose         - print progress (default true)
%
% Confidence. Each block's lag gets a standard error from a moving-block
% bootstrap: the frame pairs are resampled in contiguous segments and the
% lag search repeated. Blocks with little head roll give broad, unstable
% correlation peaks and large SEs. The offset + drift line is a weighted
% fit (weights 1/SE^2); its coefficient covariance is inflated when the
% blocks scatter more than their SEs allow. The SE of the correction at
% any time follows from that covariance, and grows where the fit is
% extrapolated beyond the blocks used. Two independent estimates of
% world - scene (via the IMU, and comparing the videos directly) are
% compared as a check (consistencyZ). A.uncertainty.quality summarises:
%   "good"     median SE of the world correction <= goodSEms, at least two
%              usable blocks per camera, and |consistencyZ| < 3
%   "poor"     median SE > poorSEms or no usable block
%   "marginal" otherwise
%
% Outputs (struct A):
%   sceneTimeS, worldTimeS, imuTimeS - corrected time vectors, on the
%                     reference clock
%   offsetScene, offsetWorld - structs describing each camera's lag
%                     relative to the IMU (positive: the IMU timestamps
%                     are late relative to the video). Fields: blockTimeS,
%                     blockLagS, blockLagSE, blockCorr, blockRollRmsDegS
%                     (head roll available in the block), blockNPairs,
%                     used, intercept (lag at tMidS), slope (drift, s per
%                     s), coefCov, fitFun and seFun (lag and its SE as
%                     functions of time), seMidS, gain (image rotation per
%                     degree of IMU roll), corr
%   uncertainty     - worldCorrectionSES (SE of the world-clock correction
%                     at every world frame), its median and max, the two
%                     estimates of world - scene with SEs, consistencyZ,
%                     blocks used, and quality
%   worldMinusSceneS - lag d such that the world video at time t matches
%                     the scene video at t + d, from comparing the two
%                     videos directly. A check: it should equal
%                     offsetWorld - offsetScene.
%   rotation        - per-pair image rotation estimates for both cameras
%   info            - options and date
%
% Example (Neon IMU, processed HDF5 readers):
%   imu = h5read(f, "/neonEye/data/raw/imu");
%   A = alignClocksFromRoll(tImu, double(imu.gyroYDegS), ...
%       tScene, @(k) readNeonSceneFrame(k), tWorld, @(k) readWorldFrame(k));
%   tWorldAligned = A.worldTimeS;

arguments
    imuTimeS (:,1) double
    imuRollRateDegS (:,1) double
    sceneTimeS (:,1) double
    readSceneFrame (1,1) function_handle
    worldTimeS (:,1) double
    readWorldFrame (1,1) function_handle
    options.reference (1,1) string {mustBeMember(options.reference, ["scene" "imu"])} = "scene"
    options.sceneFrameStep (1,1) double {mustBeInteger, mustBePositive} = 1
    options.worldFrameStep (1,1) double {mustBeInteger, mustBePositive} = 4
    options.sceneScale (1,1) double {mustBePositive} = 0.5
    options.worldScale (1,1) double {mustBePositive} = 1
    options.nFeatures (1,1) double {mustBePositive} = 2000
    options.minInliers (1,1) double = 50
    options.maxLagS (1,1) double {mustBePositive} = 0.2
    options.blockS (1,1) double {mustBePositive} = 60
    options.minBlockCorr (1,1) double = 0.6
    options.timeRangeS (1,2) double = [-Inf Inf]
    options.nBoot (1,1) double {mustBeInteger, mustBePositive} = 200
    options.bootSegmentS (1,1) double {mustBePositive} = 2
    options.goodSEms (1,1) double {mustBePositive} = 2
    options.poorSEms (1,1) double {mustBePositive} = 5
    options.rotation struct = struct.empty
    options.verbose (1,1) logical = true
end

assert(numel(imuTimeS) == numel(imuRollRateDegS), "IMU time and roll rate differ in length.");

% Cumulative IMU roll, used to get the roll increment over any interval
[imuTimeS_, iu] = unique(imuTimeS);
rollCum = cumtrapz(imuTimeS_, imuRollRateDegS(iu));

% Image rotation of each video (or reuse an earlier result's)
if ~isempty(options.rotation)
    rotScene = options.rotation.scene;
    rotWorld = options.rotation.world;
else
    if options.verbose, fprintf("Scene video rotation\n"); end
    rotScene = videoRotation(sceneTimeS, readSceneFrame, options.sceneFrameStep, ...
        options.sceneScale, options);
    if options.verbose, fprintf("World video rotation\n"); end
    rotWorld = videoRotation(worldTimeS, readWorldFrame, options.worldFrameStep, ...
        options.worldScale, options);
end

% Lag of each video relative to the IMU
offsetScene = lagToImu(rotScene, imuTimeS_, rollCum, options);
offsetWorld = lagToImu(rotWorld, imuTimeS_, rollCum, options);

% Direct check: world vs scene, on a common 30 Hz grid
[worldMinusScene, rDirect, seDirect] = directLag(rotScene, rotWorld, options);

% Corrected time vectors. A video event at time t occurs at t + lag on
% the IMU clock.
lagS_scene = offsetScene.fitFun(sceneTimeS);
lagS_world = offsetWorld.fitFun(worldTimeS);
switch options.reference
    case "imu"
        A.sceneTimeS = sceneTimeS + lagS_scene;
        A.worldTimeS = worldTimeS + lagS_world;
        A.imuTimeS = imuTimeS;
    case "scene"
        A.sceneTimeS = sceneTimeS;
        A.worldTimeS = worldTimeS + lagS_world - offsetScene.fitFun(worldTimeS);
        A.imuTimeS = imuTimeS - offsetScene.fitFun(imuTimeS);
end
A.offsetScene = offsetScene;
A.offsetWorld = offsetWorld;
A.worldMinusSceneS = worldMinusScene;
A.uncertainty = summarizeUncertainty(offsetScene, offsetWorld, worldMinusScene, ...
    rDirect, seDirect, worldTimeS, options);
A.rotation = struct(scene=rotScene, world=rotWorld);
A.info = struct(options=options, date=datetime("now"));

if options.verbose
    U = A.uncertainty;
    fprintf("Scene lag re IMU: %.1f +/- %.1f ms, drift %.2f ms/min (%d of %d blocks)\n", ...
        1000*offsetScene.intercept, 1000*offsetScene.seMidS, 60000*offsetScene.slope, ...
        nnz(offsetScene.used), numel(offsetScene.used));
    fprintf("World lag re IMU: %.1f +/- %.1f ms, drift %.2f ms/min (%d of %d blocks)\n", ...
        1000*offsetWorld.intercept, 1000*offsetWorld.seMidS, 60000*offsetWorld.slope, ...
        nnz(offsetWorld.used), numel(offsetWorld.used));
    fprintf("World minus scene: %.1f +/- %.1f ms via IMU; %.1f +/- %.1f ms direct (z = %.1f)\n", ...
        1000*U.worldMinusSceneViaImuS, 1000*U.worldMinusSceneViaImuSE, ...
        1000*worldMinusScene, 1000*seDirect, U.consistencyZ);
    fprintf("World correction SE: median %.1f ms, max %.1f ms. Quality: %s\n", ...
        1000*U.worldCorrectionSEMedianS, 1000*U.worldCorrectionSEMaxS, U.quality);
end
end


function U = summarizeUncertainty(oS, oW, dDirect, rDirect, seDirect, worldTimeS, options)
% Standard errors of the corrections, a consistency check between the two
% estimates of world - scene, and an overall quality label
tW = worldTimeS(worldTimeS >= min(oW.blockTimeS(oW.used)) - options.blockS/2 & ...
    worldTimeS <= max(oW.blockTimeS(oW.used)) + options.blockS/2);
if isempty(tW), tW = worldTimeS; end
switch options.reference
    case "scene"      % world correction = lagWorld - lagScene
        seCorr = sqrt(oW.seFun(worldTimeS).^2 + oS.seFun(worldTimeS).^2);
    case "imu"
        seCorr = oW.seFun(worldTimeS);
end
tm = median(tW);
viaImu = oW.fitFun(tm) - oS.fitFun(tm);
viaImuSE = sqrt(oW.seFun(tm)^2 + oS.seFun(tm)^2);
z = (dDirect - viaImu) / sqrt(viaImuSE^2 + seDirect^2);
seMed = median(seCorr, "omitnan"); seMax = max(seCorr);
nUsed = min(nnz(oS.used), nnz(oW.used));
if nUsed == 0 || ~isfinite(seMed) || seMed > options.poorSEms / 1000
    q = "poor";
elseif seMed <= options.goodSEms / 1000 && nUsed >= 2 && abs(z) < 3
    q = "good";
else
    q = "marginal";
end
U = struct(worldCorrectionSES=seCorr, worldCorrectionSEMedianS=seMed, ...
    worldCorrectionSEMaxS=seMax, worldMinusSceneViaImuS=viaImu, ...
    worldMinusSceneViaImuSE=viaImuSE, worldMinusSceneDirectS=dDirect, ...
    worldMinusSceneDirectSE=seDirect, directCorr=rDirect, consistencyZ=z, ...
    blocksUsedScene=nnz(oS.used), blocksUsedWorld=nnz(oW.used), quality=q);
end


function R = videoRotation(t, readFrame, step, scale, options)
% Frame-to-frame rotation for frames step apart
k = find(t >= options.timeRangeS(1) & t <= options.timeRangeS(2));
k = k(1:step:end);
n = numel(k) - 1;
R = struct(timeS=nan(n,1), dtS=nan(n,1), dRollDeg=nan(n,1), nInliers=zeros(n,1));

% Frames that are not uint8 are scaled to 8 bits with one fixed range for
% the whole recording (1st-99th percentile of a sample of frames). A
% per-frame range loses features.
first = readFrame(k(1));
lims = [];
if ~isa(im2gray(first), "uint8")
    sample = round(linspace(1, numel(k), 25));
    vals = cell(numel(sample), 1);
    for q = 1:numel(sample)
        g = double(im2gray(readFrame(k(sample(q)))));
        g = g(isfinite(g));
        vals{q} = g(1:max(1, floor(numel(g)/2000)):end);
    end
    lims = prctile(vertcat(vals{:}), [1 99]);
end

prev = frameFeatures(first, scale, options.nFeatures, lims);
tic
for j = 1:n
    cur = frameFeatures(readFrame(k(j+1)), scale, options.nFeatures, lims);
    R.timeS(j) = (t(k(j)) + t(k(j+1))) / 2;
    R.dtS(j) = t(k(j+1)) - t(k(j));
    if ~isempty(prev.d) && ~isempty(cur.d)
        ix = matchFeatures(prev.d, cur.d, Unique=true, MaxRatio=0.8);
        if size(ix, 1) >= 20
            try
                [T, inl] = estgeotform2d(prev.v(ix(:,1)), cur.v(ix(:,2)), ...
                    "similarity", MaxDistance=1.5);
                R.dRollDeg(j) = T.RotationAngle;
                R.nInliers(j) = nnz(inl);
            catch
            end
        end
    end
    prev = cur;
    if options.verbose && mod(j, 1000) == 0
        fprintf("  pair %d of %d, %.0f s\n", j, n, toc);
    end
end
R.dRollDeg(R.nInliers < options.minInliers) = NaN;
end


function F = frameFeatures(img, scale, nFeatures, lims)
F = struct(d=[], v=[]);
g = im2gray(img);
if ~isa(g, "uint8")
    g = double(g);
    g(~isfinite(g)) = NaN;
    if all(isnan(g(:))), return; end
    % fill uncovered pixels from their neighbours, so the edge of the
    % camera field does not produce features
    g = fillmissing(fillmissing(g, "nearest", 1), "nearest", 2);
    g = im2uint8(rescale(g, InputMin=lims(1), InputMax=lims(2)));
end
if scale ~= 1, g = imresize(g, scale); end
p = detectORBFeatures(g, NumLevels=4);
if p.Count < 20, return; end
if p.Count > nFeatures
    p = selectUniform(p, nFeatures, size(g));
end
[F.d, F.v] = extractFeatures(g, p);
end


function O = lagToImu(R, ti, rollCum, options)
% Lag (video -> IMU) per block, with a bootstrap standard error, then a
% weighted linear fit (offset + drift) over the blocks
ok = isfinite(R.dRollDeg) & R.timeS >= options.timeRangeS(1) & R.timeS <= options.timeRangeS(2);
t = R.timeS(ok); dt = R.dtS(ok); img = R.dRollDeg(ok);
lags = -options.maxLagS:0.001:options.maxLagS;
pairRate = 1 / median(dt);

edges = t(1):options.blockS:t(end);
if numel(edges) < 2 || t(end) - edges(end) > options.blockS / 2
    edges(end+1) = t(end);
end
nB = numel(edges) - 1;
[blockT, blockLag, blockSE, blockR, blockRollRms, blockN] = deal(nan(nB,1));
for b = 1:nB
    w = find(t >= edges(b) & t < edges(b+1));
    if numel(w) < 100, continue; end
    % IMU roll increment over each pair's interval, for every candidate lag
    G = interp1(ti, rollCum, t(w) + lags + dt(w)/2) - ...
        interp1(ti, rollCum, t(w) + lags - dt(w)/2);          % nPairs x nLags
    keep = all(isfinite(G), 2);
    x = img(w(keep)); G = G(keep, :);
    if numel(x) < 100, continue; end
    [blockLag(b), blockR(b), blockSE(b)] = lagWithBootstrap(x, G, lags, ...
        round(options.bootSegmentS * pairRate), options.nBoot);
    blockT(b) = mean(t(w));
    blockN(b) = numel(x);
    [~, i0] = min(abs(lags));
    blockRollRms(b) = rms(G(:, i0) ./ dt(w(keep)));
end
used = abs(blockR) >= options.minBlockCorr & isfinite(blockSE);
[p, covP, tMid] = weightedLine(blockT(used), blockLag(used), blockSE(used));
if ~any(used)
    warning("alignClocksFromRoll:noRoll", "No block reached minBlockCorr; lag set to 0.");
end
fitFun = @(tq) p(1) * (tq - tMid) + p(2);
seFun = @(tq) sqrt(covP(1,1) * (tq - tMid).^2 + 2 * covP(1,2) * (tq - tMid) + covP(2,2));

% Overall gain at the fitted lag
lagAll = fitFun(t);
g = interp1(ti, rollCum, t + lagAll + dt/2) - interp1(ti, rollCum, t + lagAll - dt/2);
v = isfinite(g);
O = struct(blockTimeS=blockT, blockLagS=blockLag, blockLagSE=blockSE, ...
    blockCorr=blockR, blockRollRmsDegS=blockRollRms, blockNPairs=blockN, used=used, ...
    intercept=p(2), slope=p(1), tMidS=tMid, coefCov=covP, ...
    fitFun=fitFun, seFun=seFun, seMidS=seFun(tMid), ...
    gain=g(v) \ img(v), corr=corr(g(v), img(v)));
end


function [d, r, se] = directLag(Rs, Rw, options)
% Lag d such that the world video at time t matches the scene video at
% t + d, with a bootstrap standard error. It should equal
% offsetWorld - offsetScene.
fsC = 30;
t0 = max([min(Rs.timeS), min(Rw.timeS), options.timeRangeS(1)]) + options.maxLagS;
t1 = min([max(Rs.timeS), max(Rw.timeS), options.timeRangeS(2)]) - options.maxLagS;
tc = (t0:1/fsC:t1)';
rateS = Rs.dRollDeg ./ Rs.dtS; okS = isfinite(rateS);
rateW = Rw.dRollDeg ./ Rw.dtS; okW = isfinite(rateW);
rw = interp1(Rw.timeS(okW), rateW(okW), tc);
lags = -options.maxLagS:0.001:options.maxLagS;
G = interp1(Rs.timeS(okS), rateS(okS), tc + lags);          % nT x nLags
keep = isfinite(rw) & all(isfinite(G), 2);
[d, r, se] = lagWithBootstrap(rw(keep), G(keep, :), lags, ...
    round(options.bootSegmentS * fsC), options.nBoot);
end


function [lag, r, se] = lagWithBootstrap(x, G, lags, segLen, nBoot)
% Peak of corr(x, G(:,k)) over lags, and its moving-block bootstrap SD.
% Samples are resampled in contiguous segments of segLen, which keeps the
% autocorrelation of the signals within each segment.
c = colCorr(x, G);
[r, lag] = peakLag(lags, c);
n = numel(x);
segLen = max(2, min(segLen, floor(n / 4)));
nSeg = ceil(n / segLen);
bootLag = nan(nBoot, 1);
for k = 1:nBoot
    starts = randi(n - segLen + 1, nSeg, 1);
    idx = starts + (0:segLen-1);
    idx = reshape(idx', [], 1);
    idx = idx(1:n);
    [~, bootLag(k)] = peakLag(lags, colCorr(x(idx), G(idx, :)));
end
se = std(bootLag);
end


function c = colCorr(x, G)
% Correlation of x with every column of G
x = x - mean(x);
G = G - mean(G, 1);
c = (x' * G) ./ (norm(x) * sqrt(sum(G.^2, 1)));
end


function [p, covP, tMid] = weightedLine(t, y, se)
% Weighted fit y = p(1) (t - tMid) + p(2), weights 1/se^2. The coefficient
% covariance is inflated when the blocks scatter more than their standard
% errors allow (e.g. drift that is not linear).
n = numel(t);
if n == 0
    p = [0 0]; covP = diag([0 Inf]); tMid = 0;
    return
end
w = 1 ./ max(se, 1e-4).^2;
tMid = sum(w .* t) / sum(w);
if n == 1
    p = [0 y]; covP = diag([0 se^2]);
    return
end
X = [t - tMid, ones(n, 1)];
W = diag(w);
covUnscaled = inv(X' * W * X);
p = (covUnscaled * (X' * W * y))';
if n > 2
    chi2 = sum(w .* (y - X * p').^2) / (n - 2);
    covP = covUnscaled * max(1, chi2);
else
    covP = covUnscaled;
end
end


function [r, lag] = peakLag(lags, c)
[~, i] = max(abs(c));
r = c(i);
lag = lags(i);
if i > 1 && i < numel(c)       % parabolic refinement
    y = abs(c(i-1:i+1));
    den = y(1) - 2*y(2) + y(3);
    if den ~= 0
        lag = lag + 0.5 * (y(1) - y(3)) / den * (lags(2) - lags(1));
    end
end
end
