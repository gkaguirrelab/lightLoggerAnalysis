function [rawFixed, nFloor, nCeiling] = imputePixelValues(radianceMap, bayerPattern, radCorrMap, linSatThresh)
% Implements a 2-pass Bayesian estimation of linearized sensor values for
% pixels at ceiling (Inf) or floor (<= 0) in radiometrically equalized
% space, based on Zhang & Brainard (2004).
%
% Inputs:
%   radianceMap  - HxW linearized raw Bayer map (Inf = ceiling, <=0 = floor)
%   bayerPattern - Bayer pattern string (default "BGGR")
%   radCorrMap   - HxW radiometric equalization map (default ones)
%   linSatThresh - Scalar linearized saturation threshold (optional)
%
% Outputs:
%   rawFixed - Radiance map with floor and ceiling pixels imputed (in the
%              same units as radianceMap).
%   nFloor   - 1x3 vector of imputed floor pixel counts per RGB channel.
%   nCeiling - 1x3 vector of imputed ceiling pixel counts per RGB channel.

if nargin < 2 || isempty(bayerPattern)
    bayerPattern = "BGGR";
end
if nargin < 3 || isempty(radCorrMap)
    radCorrMap = ones(size(radianceMap));
end
useExactCeiling = (nargin >= 4 && ~isempty(linSatThresh));

[H, W] = size(radianceMap);
[X, Y] = meshgrid(1:W, 1:H);
[bayerIdx{1}, bayerIdx{2}, bayerIdx{3}] = returnBayerIndices(radianceMap, bayerPattern);

% 1. Equalize into common radiometric units
eqMap = radianceMap .* radCorrMap;
eqMap(isinf(radianceMap)) = Inf;
eqMap(radianceMap <= 0) = 0;

% 2. Interpolate valid pixels to obtain cross-channel conditioning data
rgbMap = zeros(H, W, 3);
for c = 1:3
    subVal = eqMap(bayerIdx{c});
    infMask = isinf(subVal);
    floorMask = (subVal <= 0);

    workSub = subVal;
    workSub(infMask | floorMask) = NaN;

    validIdx = ~isnan(workSub) & (workSub > 0);
    subX = X(bayerIdx{c});
    subY = Y(bayerIdx{c});

    if any(validIdx(:))
        F = scatteredInterpolant(subX(validIdx), subY(validIdx), workSub(validIdx), 'linear', 'nearest');
        rgbMap(:,:,c) = F(X, Y);
    end

    % Restore Inf and floor markers at native Bayer locations
    channelGrid = rgbMap(:,:,c);
    channelGrid(bayerIdx{c}(infMask)) = Inf;
    channelGrid(bayerIdx{c}(floorMask)) = 0;
    rgbMap(:,:,c) = channelGrid;
end

% 3. Prepare log-space pixel matrix and bounds
pixels = reshape(rgbMap, [], 3);
logPixels = NaN(size(pixels));
posMask = isfinite(pixels) & (pixels > 0);
logPixels(posMask) = log(pixels(posMask));

% Exact per-pixel ceiling map in equalized log space (or empirical fallback)
if useExactCeiling
    sLogMap = log(linSatThresh .* radCorrMap);
else
    sLogMap = zeros(H, W);
    for c = 1:3
        validC = pixels(posMask(:, c), c);
        if isempty(validC)
            sLogMap(bayerIdx{c}) = log(1.0);
        else
            sLogMap(bayerIdx{c}) = log(max(validC));
        end
    end
end

% Per-channel floor bound in equalized log space
f_log = zeros(3, 1);
for c = 1:3
    validC = pixels(posMask(:, c), c);
    if isempty(validC)
        f_log(c) = log(1e-4);
    else
        f_log(c) = log(max(min(validC), 1e-6));
    end
end

% Precompute target pixel lists per channel
targetMaskAll = isinf(radianceMap) | (radianceMap <= 0);
activeIdxByChannel = cell(1, 3);
for c = 1:3
    bayerTargetMask = false(H, W);
    bayerTargetMask(bayerIdx{c}) = true;
    activeIdxByChannel{c} = find(targetMaskAll & bayerTargetMask);
end

% 4. Two-pass (EM-style) Bayesian imputation
%    Pass 1 uses Empirical Bayes shrinkage to handle asymmetric G saturation.
%    Pass 2 re-estimates (mu, S) including Pass-1 imputed pixels to remove
%    right-censoring bias.
nPasses = 2;
logWorkPixels = logPixels;
rawFixed = radianceMap;
nFloor = zeros(1, 3);
nCeiling = zeros(1, 3);

for pass = 1:nPasses
    if pass == 1
        priorMask = all(isfinite(logPixels), 2);
        priorData = logPixels(priorMask, :);
    else
        priorMask = all(isfinite(logWorkPixels), 2);
        priorData = logWorkPixels(priorMask, :);
    end

    if size(priorData, 1) < 10
        mu = zeros(3, 1);
        S = 0.5 * (0.92 * ones(3) + 0.08 * eye(3));
    else
        muEmp = mean(priorData, 1)';
        SEmp = cov(priorData);

        % Empirical Bayes shrinkage toward neutral, high-correlation prior
        % in equalized radiance space
        validFrac = mean(priorMask);
        shrinkAlpha = 0.10; % Stronger shrinkage when few pixels are uncensored
        w = validFrac / (validFrac + shrinkAlpha);

        mu0 = repmat(mean(muEmp), 3, 1);
        var0 = max(mean(diag(SEmp)), 1e-4);
        rho0 = 0.92;
        S0 = var0 * (rho0 * ones(3) + (1 - rho0) * eye(3));

        mu = w * muEmp + (1 - w) * mu0;
        S  = w * SEmp  + (1 - w) * S0;
    end

    % Perform vectorized imputation per channel
    for cTarget = 1:3
        activeIdx = activeIdxByChannel{cTarget};
        if isempty(activeIdx)
            continue;
        end

        isCeil = isinf(radianceMap(activeIdx));
        if pass == nPasses
            nCeiling(cTarget) = sum(isCeil);
            nFloor(cTarget)   = sum(~isCeil);
        end

        % Group pixels by which conditioning channels are finite in logPixels
        otherCols = setdiff(1:3, cTarget);
        hasOther = isfinite(logPixels(activeIdx, otherCols));
        patternCode = hasOther(:, 1) + 2 * hasOther(:, 2); % 0, 1, 2, or 3

        expectedLogAll = zeros(numel(activeIdx), 1);

        for code = 0:3
            inGroup = (patternCode == code);
            if ~any(inGroup)
                continue;
            end

            subIdx = activeIdx(inGroup);
            valid_k_cols = otherCols(logical([bitget(code, 1), bitget(code, 2)]));

            if ~isempty(valid_k_cols)
                muK   = mu(valid_k_cols);
                SK    = S(valid_k_cols, valid_k_cols);
                SSK   = S(cTarget, valid_k_cols);
                SKInv = (SK + 1e-6 * eye(numel(valid_k_cols))) \ eye(numel(valid_k_cols));
                kMat  = logPixels(subIdx, valid_k_cols);

                muXs = mu(cTarget) + (kMat - muK') * (SKInv * SSK');
                Sxs  = S(cTarget, cTarget) - SSK * SKInv * SSK';
            else
                muXs = repmat(mu(cTarget), numel(subIdx), 1);
                Sxs  = S(cTarget, cTarget);
            end

            stdXs = sqrt(max(Sxs, 1e-8));
            subCeil = isCeil(inGroup);
            expLogGroup = zeros(numel(subIdx), 1);

            % Ceiling (right-truncated normal expectation)
            if any(subCeil)
                sVals = sLogMap(subIdx(subCeil));
                muC   = muXs(subCeil);
                z     = real((sVals - muC) / stdXs);
                z(isnan(z)) = 0;

                % 1 - normcdf(z) computed accurately via erfc
                Z = 0.5 * erfc(z / sqrt(2));
                pdfTerm = (stdXs / sqrt(2 * pi)) * exp(-0.5 * (z.^2));

                valC = muC + pdfTerm ./ Z;
                valC(Z < 1e-15) = sVals(Z < 1e-15);
                expLogGroup(subCeil) = valC;
            end

            % Floor (left-truncated normal expectation)
            if any(~subCeil)
                fVals = repmat(f_log(cTarget), sum(~subCeil), 1);
                muF   = muXs(~subCeil);
                z     = real((fVals - muF) / stdXs);
                z(isnan(z)) = 0;

                % normcdf(z) computed accurately via erfc
                Z = 0.5 * erfc(-z / sqrt(2));
                pdfTerm = (stdXs / sqrt(2 * pi)) * exp(-0.5 * (z.^2));

                valF = muF - pdfTerm ./ Z;
                valF(Z < 1e-15) = fVals(Z < 1e-15);
                expLogGroup(~subCeil) = valF;
            end

            expectedLogAll(inGroup) = expLogGroup;
        end

        % Update working log matrix for Pass 2 prior re-estimation
        logWorkPixels(activeIdx, cTarget) = expectedLogAll;

        % On final pass, convert imputed values back to raw linearized units
        if pass == nPasses
            rawFixed(activeIdx) = exp(expectedLogAll) ./ radCorrMap(activeIdx);
        end
    end
end
end