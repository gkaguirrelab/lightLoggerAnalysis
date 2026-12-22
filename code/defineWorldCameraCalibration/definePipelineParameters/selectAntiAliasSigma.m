function antiAliasSigma = selectAntiAliasSigma(options)
% SELECTANTIALIASSIGMA Choose the anti-alias Gaussian applied to the world
% camera image before foveation, and save it to derived/antiAliasSigma.mat.
%
%   antiAliasSigma = selectAntiAliasSigma() computes the standard deviation
%   (degrees of visual angle) of the Gaussian low-pass that
%   computeFoveatedOpponentMap (MATLAB) and world_util.compute_foveated_
%   opponent_map (Python) apply to each camera frame before resampling it
%   onto the foveated output grid, and saves it with its provenance.
%
% Why a filter is needed:
%   The camera resolves detail up to about 2.5 cycles/deg near the image
%   centre (0.2 deg pixels), but the default output grid (0.5 deg) can only
%   represent detail up to its Nyquist frequency, 1 cycle/deg. Unfiltered,
%   finer detail aliases, and because gaze moves the sampling positions by
%   fractions of a pixel from frame to frame, the aliased detail flickers.
%   A static-frame test (flickerSigmaSweep.m) showed this adds temporal
%   power that lowers the fitted spectral exponent beta by 0.15-0.35.
%
% How sigma is chosen:
%   A Gaussian of standard deviation sigma (deg) passes a fraction
%   exp(-2*pi^2*sigma^2*f^2) of contrast at spatial frequency f (cycles/deg).
%   sigma is set so that this fraction equals nyquistTransfer at the output
%   grid's Nyquist frequency, fN = 1 / (2 * outputGridSpacingDeg):
%
%       sigma = sqrt(log(1 / nyquistTransfer) / (2 * pi^2)) / fN
%
%   With the defaults (0.5 deg grid, 10% at Nyquist) sigma = 0.342 deg,
%   which also passes 56% of contrast at 0.5 cycles/deg. The flicker sweep
%   gave no data-driven optimum: flicker power and beta change smoothly
%   with sigma (0-0.5 deg), because the filter removes real detail as well
%   as aliased detail. The choice is therefore tied to the output grid.
%   sigma is converted to camera pixels with degPerPixel, the camera's pixel
%   spacing at the image centre, measured here from cameraToVisualAngles.mat
%   (it is 0.19-0.20 deg out to 50 deg eccentricity).
%
% Name-Value Arguments:
%   outputGridSpacingDeg - Spacing of the foveated output grid (default 0.5,
%                          as -90:0.5:90 in computeFoveatedOpponentMap)
%   nyquistTransfer      - Fraction of contrast passed at the grid's Nyquist
%                          frequency (default 0.1). Smaller is a stronger
%                          filter.
%   outputPath           - Where to save (default
%                          <lightLoggerAnalysis>/derived/antiAliasSigma.mat)
%   save                 - Write the file (default true)
%
% Output:
%   antiAliasSigma - Struct saved as the variable antiAliasSigma, with fields
%                    sigmaDeg, sigmaPx, degPerPixel, outputGridSpacingDeg,
%                    nyquistFrequencyCpd, nyquistTransfer,
%                    transferFrequencyCpd and transfer (contrast passed at
%                    0.25-2.5 cycles/deg), method and dateCreated (char).
%                    The file also holds a top-level README. Plain numeric
%                    and char fields only, so scipy.io.loadmat reads it.
%
% Example:
%   selectAntiAliasSigma();                            % default, 10% at Nyquist
%   s = selectAntiAliasSigma(save=false, nyquistTransfer=0.25);

arguments
    options.outputGridSpacingDeg (1,1) double {mustBePositive} = 0.5
    options.nyquistTransfer (1,1) double {mustBeGreaterThan(options.nyquistTransfer, 0), mustBeLessThan(options.nyquistTransfer, 1)} = 0.1
    options.outputPath (1,1) string = ""
    options.save (1,1) logical = true
end

projectRoot = string(tbLocateProjectSilent('lightLoggerAnalysis'));
if options.outputPath == ""
    options.outputPath = fullfile(projectRoot, "derived", "antiAliasSigma.mat");
end

% Camera pixel spacing at the image centre, from the angular calibration
calibration = load(fullfile(projectRoot, "derived", "cameraToVisualAngles.mat"), ...
    "nativeAzimuthMap", "nativeElevationMap");
degPerPixel = centralPixelSpacing(calibration.nativeAzimuthMap, calibration.nativeElevationMap);

% Gaussian whose transfer at the output grid's Nyquist frequency is nyquistTransfer
nyquistFrequencyCpd = 1 / (2 * options.outputGridSpacingDeg);
sigmaDeg = sqrt(log(1 / options.nyquistTransfer) / (2 * pi^2)) / nyquistFrequencyCpd;

frequencyCpd = [0.25; 0.5; 1; 1.5; 2.5];
transfer = exp(-2 * pi^2 * sigmaDeg^2 * frequencyCpd.^2);

antiAliasSigma = struct();
antiAliasSigma.sigmaDeg = sigmaDeg;
antiAliasSigma.sigmaPx = sigmaDeg / degPerPixel;
antiAliasSigma.degPerPixel = degPerPixel;
antiAliasSigma.outputGridSpacingDeg = options.outputGridSpacingDeg;
antiAliasSigma.nyquistFrequencyCpd = nyquistFrequencyCpd;
antiAliasSigma.nyquistTransfer = options.nyquistTransfer;
antiAliasSigma.transferFrequencyCpd = frequencyCpd;
antiAliasSigma.transfer = transfer;
antiAliasSigma.method = ['Separable Gaussian, truncated at ceil(3*sigmaPx) px, ' ...
    'normalized convolution at edges and NaNs (antiAliasFilter.m, ' ...
    'world_util.anti_alias_filter), applied to the demosaiced RGB radiance ' ...
    'before foveation; illuminance and average RGB use the unfiltered image.'];
antiAliasSigma.dateCreated = char(datetime("now", "Format", "yyyy-MM-dd HH:mm:ss"));

fprintf("Anti-alias sigma %.4f deg (%.4f px at %.4f deg/px): %.0f%% contrast at %.2f cycles/deg (output grid %.2f deg)\n", ...
    sigmaDeg, antiAliasSigma.sigmaPx, degPerPixel, 100 * options.nyquistTransfer, ...
    nyquistFrequencyCpd, options.outputGridSpacingDeg);

if options.save
    README = sprintf([ ...
        'Created by selectAntiAliasSigma.m. antiAliasSigma.sigmaDeg is the ' ...
        'standard deviation (deg) of the Gaussian low-pass applied to the ' ...
        'demosaiced world-camera image before foveation, so that detail finer ' ...
        'than the %.2f deg output grid does not alias and flicker with gaze ' ...
        'motion. It passes %.0f%% of contrast at the grid''s Nyquist frequency ' ...
        '(%.2f cycles/deg). sigmaPx uses degPerPixel = %.4f, the camera pixel ' ...
        'spacing at the image centre from cameraToVisualAngles.mat. Loaded by ' ...
        'computeFoveatedOpponentMap.m and world_util.py.'], ...
        options.outputGridSpacingDeg, 100 * options.nyquistTransfer, ...
        nyquistFrequencyCpd, degPerPixel);
    saveWithReadme(options.outputPath, README, antiAliasSigma);
    fprintf("Saved %s\n", options.outputPath);
end

end


function degPerPixel = centralPixelSpacing(azimuthMap, elevationMap)
% Median angular distance between neighbouring pixels within 10 deg of the
% image centre, horizontally and vertically.
[H, W] = size(azimuthMap);
unitVector = @(az, el) cat(3, cosd(el) .* sind(az), sind(el), cosd(el) .* cosd(az));
V = unitVector(azimuthMap, elevationMap);
angleBetween = @(A, B) acosd(min(1, max(-1, sum(A .* B, 3))));
horizontal = angleBetween(V(:, 1:end-1, :), V(:, 2:end, :));
vertical = angleBetween(V(1:end-1, :, :), V(2:end, :, :));
centre = V(round(H/2), round(W/2), :);
eccentricity = angleBetween(V, repmat(centre, H, W));
nearH = eccentricity(:, 1:end-1) < 10;
nearV = eccentricity(1:end-1, :) < 10;
degPerPixel = median([horizontal(nearH); vertical(nearV)]);
end


function saveWithReadme(outputPath, README, antiAliasSigma) %#ok<INUSD>
% Save the struct and a top-level README, writing to a temporary file first
% so an interrupted save leaves any existing file intact.
outputFolder = fileparts(outputPath);
if ~isfolder(outputFolder)
    mkdir(outputFolder);
end
temporaryPath = string(tempname(outputFolder)) + ".mat";
cleanup = onCleanup(@() deleteIfPresent(temporaryPath));
save(temporaryPath, "README", "antiAliasSigma");
movefile(temporaryPath, outputPath, "f");
end


function deleteIfPresent(path)
if isfile(path)
    delete(path);
end
end
