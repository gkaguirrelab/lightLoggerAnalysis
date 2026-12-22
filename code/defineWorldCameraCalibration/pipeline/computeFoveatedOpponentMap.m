function [postRecepMap, coneWeights, AzGrid, ElGrid, cameraIllumLux, torsionDeg] = computeFoveatedOpponentMap(integratedRadianceMap, options)
% COMPUTEFOVEATEDOPPONENTMAP Converts an integrated RGB radiance map into a
% foveated, post-receptoral opponent channel map using a uniform RGB-to-LMS
% conversion based on 2-degree cone fundamentals. Applies a 3D spherical
% rotation following Listing's Law to center the visual field on gaze, and
% optionally applies ocular torsion as a rotation about the line of sight.
% Also computes mean scene luminance.
%
% The torsion is composed with the Listing's Law rotation so the frame is
% resampled only once. The sign convention matches the Neon IMU: a torsion
% equal to the head roll removes the image rotation caused by head roll.
%
% Inputs:
%   integratedRadianceMap - H x W x 3 matrix of RGB radiance
%
% Name-Value Arguments:
%   gazeX, gazeY          - Fixation coordinates (defaults to center of image)
%   azimuthGrid           - Grid spacing for azimuth (default: -90:0.5:90)
%   elevationGrid         - Grid spacing for elevation (default: -90:0.5:90)
%   balanceNeutral        - Dynamically adapt weights to the scene mean (default: false)
%   wL_eff, wM_eff, wS_eff - Fixed cone weights when not balancing neutral
%   torsionDeg            - Eye torsion to apply about the line of sight in
%                           degrees (default: 0; NaN is treated as 0)
%   antiAliasSigmaDeg     - Standard deviation in degrees of a Gaussian
%                           low-pass applied to the camera image before
%                           resampling. Removes detail finer than the output
%                           grid, which would otherwise alias and flicker
%                           with gaze motion. See antiAliasFilter.
%                           Illuminance is computed from the unfiltered
%                           image. Default NaN: use sigmaDeg from
%                           derived/antiAliasSigma.mat (made by
%                           selectAntiAliasSigma). 0 disables the filter.
%   degPerPixel           - Camera pixel spacing used to convert
%                           antiAliasSigmaDeg to pixels. Default NaN: use
%                           degPerPixel from derived/antiAliasSigma.mat
%
% Outputs:
%   postRecepMap          - Resampled post-receptoral opponent channels (Ach, RG, BY)
%   coneWeights           - The effective [wL, wM, wS] weights used
%   AzGrid, ElGrid        - The visual angle coordinate grids
%   cameraIllumLux        - The illuminance
%   torsionDeg            - The eye torsion applied (deg)

arguments
    integratedRadianceMap (:,:,3) double
    options.gazeX (1,1) double = NaN
    options.gazeY (1,1) double = NaN
    options.azimuthGrid (1,:) double = -90:0.5:90
    options.elevationGrid (1,:) double = -90:0.5:90
    options.balanceNeutral (1,1) logical = false
    options.wL_eff (1,1) double = 1
    options.wM_eff (1,1) double = 1.33
    options.wS_eff (1,1) double = 5
    options.torsionDeg (1,1) double = 0
    options.antiAliasSigmaDeg (1,1) double = NaN
    options.degPerPixel (1,1) double = NaN
end

persistent nativeAzimuthMap nativeElevationMap F_interp rgb2lmsMatrix rgb2lumVector antiAliasSigma

% Load the anti-alias filter chosen by selectAntiAliasSigma
if isempty(antiAliasSigma)
    sigmaFileName = fullfile(...
        tbLocateProjectSilent('lightLoggerAnalysis'),...
        'derived',...
        'antiAliasSigma.mat');
    antiAliasSigma = load(sigmaFileName, 'antiAliasSigma').antiAliasSigma;
end
if isnan(options.antiAliasSigmaDeg)
    options.antiAliasSigmaDeg = antiAliasSigma.sigmaDeg;
end
if isnan(options.degPerPixel)
    options.degPerPixel = antiAliasSigma.degPerPixel;
end
mustBeNonnegative(options.antiAliasSigmaDeg);
mustBePositive(options.degPerPixel);

% Load the uniform transformation matrices from the derived directory
if isempty(rgb2lmsMatrix) || isempty(rgb2lumVector)
    matrixFileName = fullfile(...
        tbLocateProjectSilent('lightLoggerAnalysis'),...
        'derived',...
        'sensorToPhotoreceptorMatrix.mat');
    load(matrixFileName, 'rgb2lmsMatrix', 'rgb2lumVector');
end

% Load mapping grids if not already in memory
if isempty(nativeAzimuthMap)
    mapFileName = fullfile(...
        tbLocateProjectSilent('lightLoggerAnalysis'),...
        'derived',...
        'cameraToVisualAngles.mat');
    load(mapFileName, 'nativeAzimuthMap', 'nativeElevationMap');
    
    F_interp = scatteredInterpolant(nativeAzimuthMap(:), nativeElevationMap(:), ...
        zeros(numel(nativeAzimuthMap), 1), 'linear', 'none');
end

% Compute scene illuminance
fullRadianceFlat = reshape(integratedRadianceMap, [], 3);
validFullMask = ~isnan(fullRadianceFlat(:,1));
fullLuminanceFlat = (rgb2lumVector * fullRadianceFlat(validFullMask, :)')';
cameraIllumLux = mean(fullLuminanceFlat,'omitnan')*pi;

% Low-pass the camera image to the output grid's resolution before
% resampling, so detail the grid cannot represent does not alias
if options.antiAliasSigmaDeg > 0
    integratedRadianceMap = antiAliasFilter(integratedRadianceMap, ...
        options.antiAliasSigmaDeg / options.degPerPixel);
end

% Get the image dimensions and handle default gaze
[H_native, W_native, ~] = size(integratedRadianceMap);
if isnan(options.gazeX)
    options.gazeX = W_native / 2;
end
if isnan(options.gazeY)
    options.gazeY = H_native / 2;
end

gx = max(1, min(W_native, options.gazeX));
gy = max(1, min(H_native, options.gazeY));

[AzGrid, ElGrid] = meshgrid(options.azimuthGrid, options.elevationGrid);
[outH, outW] = size(AzGrid);

gazeAz = interp2(nativeAzimuthMap, gx, gy, 'linear');
gazeEl = interp2(nativeElevationMap, gx, gy, 'linear');

% Convert gaze-centered (AzGrid, ElGrid) to 3D unit vectors
% Coordinate convention: +Z forward (Az=0, El=0), +X right (+Az), +Y up (+El)
cosEl = cosd(ElGrid);
xGaze = cosEl .* sind(AzGrid);
yGaze = sind(ElGrid);
zGaze = cosEl .* cosd(AzGrid);

% Listing's Law rotation: shortest-arc rotation from [0; 0; 1] to gazeVec
% Rotation axis lies strictly in Listing's plane (the xy-plane)
gx_vec = cosd(gazeEl) * sind(gazeAz);
gy_vec = sind(gazeEl);
gz_vec = cosd(gazeEl) * cosd(gazeAz);

% Skew-symmetric cross-product matrix for v = [0; 0; 1] x gazeVec
K = [  0,       0,      gx_vec;
       0,       0,      gy_vec;
     -gx_vec, -gy_vec,  0     ];

R = eye(3) + K + (K * K) / (1 + gz_vec);

% Ocular torsion about the line of sight (gaze-centered +Z axis)
if isfinite(options.torsionDeg)
    torsionDeg = options.torsionDeg;
else
    torsionDeg = 0;
end

Rtorsion = [cosd(torsionDeg), -sind(torsionDeg), 0;
            sind(torsionDeg),  cosd(torsionDeg), 0;
            0,                 0,                1];

% Transform gaze-centered unit vectors into native camera-frame (Az, El)
gazeVecs = [xGaze(:)'; yGaze(:)'; zGaze(:)'];
camVecs = R * Rtorsion * gazeVecs;

QueryAz = reshape(atan2d(camVecs(1, :), camVecs(3, :)), outH, outW);
QueryEl = reshape(asind(max(-1, min(1, camVecs(2, :)))), outH, outW);

% Resample camera radiance to visual angle coordinates
resampledRadiance = zeros(outH, outW, 3);
for ch = 1:3
    F_interp.Values = reshape(integratedRadianceMap(:,:,ch), [], 1);
    resampledRadiance(:,:,ch) = F_interp(QueryAz, QueryEl);
end

validCoverageMask = ~isnan(resampledRadiance(:,:,1));
resampledRadiance(isnan(resampledRadiance)) = 0;

% Apply uniform 2-degree RGB-to-LMS conversion
% Flatten to N x 3, multiply by transpose of the 3x3 matrix, and reshape
radianceFlat = reshape(resampledRadiance, [], 3);
lmsFlat = (rgb2lmsMatrix * radianceFlat')';
isomerizationMap = reshape(lmsFlat, outH, outW, 3);

% Extract the individual LMS cone class maps
L = isomerizationMap(:,:,1);
M = isomerizationMap(:,:,2);
S = isomerizationMap(:,:,3);

% Identify out-of-bounds or invalid pixels
invalidMask = isinf(L) | isinf(M) | isinf(S) | isnan(L) | isnan(M) | isnan(S) | ~validCoverageMask;

% Calculate post-receptoral excitations
if options.balanceNeutral 
    % 1. Use the image mean as a "Gray World" neutral reference
    meanL = mean(L(~invalidMask));
    meanM = mean(M(~invalidMask));
    meanS = mean(S(~invalidMask));
    
    % 2. Anchor the L-weight to 1.0 to preserve absolute physical scale
    wL_eff = 1.0; 
    
    % 3. Calculate wM so that L and M are balanced (RG = 0 at neutral)
    wM_eff = (wL_eff * meanL) / meanM;
    
    % 4. Compute the adapted Achromatic (Luminance) channel
    Ach = wL_eff .* L + wM_eff .* M;
    
    % 5. Calculate wS so that S balances Ach (BY = 0 at neutral)
    meanAch = wL_eff * meanL + wM_eff * meanM;
    wS_eff = meanAch / meanS; 
else
    % Fall back to user-provided or default fixed population weights
    wL_eff = options.wL_eff;
    wM_eff = options.wM_eff;
    wS_eff = options.wS_eff;
    Ach = wL_eff .* L + wM_eff .* M;
end

% Compute the opponent channels using the effective weights
RG = wL_eff .* L - wM_eff .* M;
BY = wS_eff .* S - Ach;

% Explicitly assign NaN to the saturated/invalid and out-of-bounds pixels
Ach(invalidMask) = NaN;
RG(invalidMask)  = NaN;
BY(invalidMask)  = NaN;

% Reconstruct the spatial map
postRecepMap = zeros(outH, outW, 3);
postRecepMap(:,:,1) = Ach;
postRecepMap(:,:,2) = RG;
postRecepMap(:,:,3) = BY;

% Package the weights into an output variable
coneWeights = [wL_eff, wM_eff, wS_eff];

end