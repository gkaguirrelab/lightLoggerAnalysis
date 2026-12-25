function [minispectValues, meanSpectralRadiance, meanSpectralRadianceS] = estimateMinispectValuesFromRadianceModel(radianceModel, radianceModelS)
% ESTIMATEMINISPECTVALUESFROMRADIANCEMODEL Computes expected ASM7341 sensor counts
% from a hemispheric radiance model and its wavelength sampling S.
%
%   miniSpectValues = estimateMinispectValuesFromRadianceModel(radianceModel, radianceModelS)

persistent miniSpectT miniSpectWls miniSpectKVals

if isempty(miniSpectT)
    % Peak-normalized sensitivities (derived/ASM7341_spectralSensitivity_numeric.mat)
    [miniSpectWls, sens] = minispectSensitivity();
    miniSpectT = sens';
end

if isempty(miniSpectKVals)
    % Radiance weights (log10 counts per W/m^2/sr), F1-F8, Clear, NIR. The
    % NIR weight is the mean of the other nine ND 0 weights (uncalibrated);
    % see defineMinispectRadianceWeights.
    W = load(fullfile(tbLocateProjectSilent('lightLoggerAnalysis'), 'derived', ...
        'minispectRadianceWeights.mat'), 'weights');
    miniSpectKVals = W.weights(:);
end

% Get wavelengths from radianceModelS
modelWls = SToWls(radianceModelS);

% Interpolate sensitivity matrix A if model wavelengths differ from minispect wavelengths
if length(modelWls) ~= length(miniSpectWls) || any(modelWls ~= miniSpectWls)
    nChannels = size(miniSpectT, 1);
    A = nan(nChannels, length(modelWls));
    for i = 1:nChannels
        A(i, :) = interp1(miniSpectWls, miniSpectT(i, :), modelWls, 'linear', 0);
    end
else
    A = miniSpectT;
end

% 1. Evaluate hemispheric mean spectral radiance from radianceModel
gridRes = 550;
azGrid = linspace(-pi, pi, gridRes * 2);
elGrid = linspace(-pi / 2, pi / 2, gridRes);
[AZ, EL] = meshgrid(azGrid, elGrid);

% Evaluate radianceModel on the spatial grid ([numWls, size(AZ)])
L_grid = radianceModel(AZ, EL);

% 2. Calculate cosine-weighted mean spectral radiance over the hemisphere
weights = cos(EL);
sumWeights = sum(weights(:));

numWls = length(modelWls);
L_grid_reshaped = reshape(L_grid, [numWls, numel(weights)]);
weights_row = reshape(weights, [1, numel(weights)]);

meanSpectralRadiance = (L_grid_reshaped * weights_row') / sumWeights; % [numWls, 1]

% 3. Calculate integrated radiance (dot product with max-normalized sensitivity A)
y = A * meanSpectralRadiance; % [nChannels, 1]

% 4. Convert integrated radiance to expected sensor counts using calibration weights k
k = miniSpectKVals;
minispectValues = y .* (10 .^ k);

% Return as an integer row vector matching standard sensor reading formats
minispectValues = round(minispectValues(:)');

% Get the S ready to return
meanSpectralRadianceS = WlsToS(modelWls);

end