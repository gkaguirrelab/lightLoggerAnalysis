function [integratedRadianceMap, imageStages, nFloor, nCeiling] = reconstructionPipeline(I, AGCSettings)
% Convert raw camera sensor values to integrated radiance

% Declare persistent variables for all derived parameters and maps
persistent clippingExponent darkSignal ...
    correctionMap radiometricCorrectionMap ...
    agcToRadianceP ...
    meanCorrectionFielding meanCorrectionRGB Smax

% Load non-linear clipping exponent and linearized set point
if isempty(clippingExponent)
    paramFileName = fullfile(...
        tbLocateProjectSilent('lightLoggerAnalysis'),...
        'derived',...
        'nonLinearClippingExponent.mat');
    load(paramFileName, 'clippingExponent');
end

% Load dark signal and compute Smax for linearization
if isempty(darkSignal)
    paramFileName = fullfile(...
        tbLocateProjectSilent('lightLoggerAnalysis'),...
        'derived',...
        'darkSignal.mat');
    load(paramFileName, 'darkSignal');
    Smax = 2^8 - 1 - darkSignal;
end

% Load flat fielding correction map and compute its mean scaling factor
if isempty(correctionMap)
    paramFileName = fullfile(...
        tbLocateProjectSilent('lightLoggerAnalysis'),...
        'derived',...
        'flatFieldingFunction.mat');
    load(paramFileName, 'correctionMap');
    meanCorrectionFielding = 1 / mean(1 ./ correctionMap(:), 'omitnan');
end

% Load RGB radiometric correction map and compute its mean scaling factor
if isempty(radiometricCorrectionMap)
    paramFileName = fullfile(...
        tbLocateProjectSilent('lightLoggerAnalysis'),...
        'derived',...
        'radiometricCorrectionRGB.mat');
    load(paramFileName, 'radiometricCorrectionMap');
    meanCorrectionRGB = 1 / mean(1 ./ radiometricCorrectionMap(:), 'omitnan');
end

% Load camera score to effective integrated radiance mapping parameters
if isempty(agcToRadianceP)
    paramFileName = fullfile(...
        tbLocateProjectSilent('lightLoggerAnalysis'),...
        'derived',...
        'cameraScoreToIntegratedRadiance.mat');
    load(paramFileName,'agcToRadianceP');
end

% Define the maximum allowable noise amplification (derivative)
maxAllowedDerivative = 4.0;

% Dynamically calculate the saturation threshold based on the derivative
exponentRatio = clippingExponent / (clippingExponent + 1);
yPrimeThresh = Smax * (1 - maxAllowedDerivative^(-exponentRatio))^(1/clippingExponent);

% Add dark signal to map back to absolute raw sensor counts
saturationThreshold = floor(yPrimeThresh + darkSignal);

% Compute the exact linearized saturation ceiling corresponding to saturationThreshold
yPrimeSat = saturationThreshold - darkSignal;
linSatThresh = yPrimeSat / (1 - (yPrimeSat / Smax)^clippingExponent)^(1/clippingExponent);


% --- Processing Pipeline Stages ---

% Stage 1: Convert to double and correct 8-bit quantization bias
imageStages{1} = double(I) + 0.375;

% Stage 2: Linearize sensor counts; allow negative sensor values
y = imageStages{1};
yPrime = y - darkSignal;
n = clippingExponent;

yPrimeNonlinear = max(0, yPrime);
asymptoticGain = 1 ./ (1 - (yPrimeNonlinear ./ Smax).^n).^(1./n);

linearized = yPrime .* asymptoticGain;
linearized(y >= saturationThreshold) = Inf;
imageStages{2} = linearized;

% Stage 3: Impute values for ceiling and floor pixels using relative
% radiometric sensitivity and the exact linearized saturation ceiling
[imageStages{3}, nFloor, nCeiling] = imputePixelValues(...
    imageStages{2}, "BGGR", radiometricCorrectionMap, linSatThresh);

% Stage 4: Flat fielding correction
imageStages{4} = imageStages{3} .* correctionMap;

% Stage 5: Equalize RGB channels
imageStages{5} = imageStages{4} .* radiometricCorrectionMap;

% Obtain a linearized set point
setPoint = 127;
setPoint = (setPoint / AGCSettings.Dgain) - darkSignal;
linearizedSetPoint = setPoint ./ (1 - (setPoint ./ Smax).^n).^(1./n);
linearizedSetPoint = linearizedSetPoint * meanCorrectionFielding * meanCorrectionRGB;

% Stage 6: Convert to absolute radiance units
thisCameraScore = (AGCSettings.exposure * AGCSettings.Again) / linearizedSetPoint;
meanIntegratedRadiance = 10.^polyval(agcToRadianceP, log10(thisCameraScore));
imageStages{6} = (imageStages{5} / linearizedSetPoint) * meanIntegratedRadiance;

% Return the final stage as the radiance map
integratedRadianceMap = imageStages{6};

end