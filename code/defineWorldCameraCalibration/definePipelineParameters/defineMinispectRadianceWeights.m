% defineMinispectRadianceWeights
%
% Fit the AS7341 ("minispect") radiance weights: per channel, w such that
%   log10(counts) = log10(integrated radiance) + w,
% where integrated radiance (W/m^2/sr) is the radiance spectrum dotted with
% the channel's peak-normalized tabulated sensitivity (minispectSensitivity).
% Saves derived/minispectRadianceWeights.mat (MAT v7, plain variables, so
% that Python's scipy.io.loadmat reads the same numbers).
%
% 1. Fit on ND 0 only of data/minispectRadianceCalibration/W2P2M2.mat. The
%    reference radiance per setting is the PR-670 CombiLED sphere spectrum,
%    P_device * background * scalar (power per 2 nm band, S = [380 2 201]).
%    Counts are averaged over the readings and repeats of each setting, and
%    w is the mean of log10(counts) - log10(radiance) over settings with
%    counts in [minCount, saturationCount). ND 1-3 are not used: their
%    reference spectra apply Aug 2025 filter transmittances that do not
%    match the session's filters, and pooling them left F1 and F2 reading
%    about 40% and 20% low (handoff 2026-12-24_minispectRadianceWeights).
% 2. NIR: the PR-670 reference stops at 780 nm, where 95% of the NIR
%    channel's sensitivity lies beyond, so its weight is set to the mean of
%    the other nine ND 0 weights. It is uncalibrated (nirUncalibrated).
% 3. Broadband correction of F8: the CombiLED has almost no power above
%    680 nm, so the sphere sets F8 on the short-wavelength skirt of its
%    curve. checkMinispectColorChecker is run with the ND 0 weights and
%    log10 of F8's geometric-mean measured/predicted ratio over the usable
%    scenes is added to F8's weight.
% 4. Check, in place, against the camera-AGC sphere session
%    (data/AGCSettingsByNDF): minispect radiance / PR-670 radiance per
%    channel. F1-F7 and Clear should read 0.94-1.02 at ND 0; F8 reads
%    about 0.39 there by construction (the sphere lacks long wavelengths).
%
% The file also carries the spectral estimator's per-channel relative
% errors (relErr) and saturationCount, read by estimateMinispectRadianceSpectrum
% and by ms_util in Python.
%
% Run defineMinispectSensitivity first; see defineAllScript.

clear

projectRoot = tbLocateProjectSilent('lightLoggerAnalysis');
calibrationFile = fullfile(projectRoot, 'data', 'minispectRadianceCalibration', 'W2P2M2.mat');

%% Settings
ndLevel = 0;
minCount = 10;
saturationCount = 62000;   % the AS7341 at the logger's settings saturates at 62750
calS = [380 2 201];        % sampling of P_device (its rawData.S is not stored)
broadbandChannels = {'F8'};
colorCheckerMinCount = 20;
% Spectral estimator's relative error per channel (F1-F8, Clear, NIR): how
% well each channel matched the broadband ColorChecker scenes. NIR's weight
% is not calibrated and its reading depends on near-IR detail the prior
% does not model.
relErr = [0.05 0.05 0.05 0.05 0.05 0.05 0.05 0.10 0.25 0.50];

%% Inputs
[wl, sens, channelNames] = minispectSensitivity();
channels = cellstr(channelNames);
nCh = numel(channels);
M = load(calibrationFile, 'MSLinearityData');
md = M.MSLinearityData.metadata.ms_linearity;
meas = M.MSLinearityData.readings.ms_linearity;
nn = find(md.NDFs == ndLevel, 1);
assert(~isempty(nn), 'ND %g is not in the calibration.', ndLevel);
cal = md.cal_files{nn};
P = cal.processedData.P_device;
assert(size(P, 1) == calS(3), 'P_device has %d wavelengths; calS says %d.', size(P, 1), calS(3));
cw = calS(1) + calS(2) * (0:calS(3) - 1)';
sensCal = interp1(wl, sens, cw, 'linear', 0);

%% Counts and reference radiance per setting
settings = md.background_scalars(:);
counts = nan(numel(settings), nCh); referenceRadiance = counts;
for ss = 1:numel(settings)
    c = [];
    for k = 1:size(meas, 3)
        v = meas{nn, ss, k}.M.v.AS;
        if ~isempty(v), c = [c; double(v(:, 1:nCh))]; end %#ok<AGROW>
    end
    if isempty(c), continue; end
    counts(ss, :) = mean(c, 1);
    referenceRadiance(ss, :) = (P * (md.background(:) * settings(ss)))' * sensCal;
end

%% Slope-1 fit per channel
weightsND0 = nan(1, nCh); slopeFree = weightsND0; rmsLog = weightsND0; nPoints = zeros(1, nCh);
for ch = 1:nCh
    ok = counts(:, ch) >= minCount & counts(:, ch) < saturationCount & referenceRadiance(:, ch) > 0;
    x = log10(referenceRadiance(ok, ch)); y = log10(counts(ok, ch));
    nPoints(ch) = nnz(ok);
    if nPoints(ch) == 0, continue; end
    weightsND0(ch) = mean(y - x);
    rmsLog(ch) = std(y - x - weightsND0(ch));
    if nPoints(ch) > 2, p = polyfit(x, y, 1); slopeFree(ch) = p(1); end
end
iNIR = find(strcmp(channels, 'NIR'));
nirFittedWeight = weightsND0(iNIR);
weightsND0(iNIR) = mean(weightsND0(setdiff(1:nCh, iNIR)));
nirUncalibrated = true;

%% Broadband correction from the ColorChecker scenes
CC = checkMinispectColorChecker(weightsND0, minCount=colorCheckerMinCount);
weights = weightsND0;
iB = find(ismember(channels, broadbandChannels));
weights(iB) = weights(iB) + log10(CC.gain(iB));
colorCheckerScenes = CC.scenes;
colorCheckerRatio = CC.ratio;          % with the ND 0 weights, before the F8 correction
colorCheckerGain = CC.gain;
colorCheckerNearIRAmplitude = CC.nearIRAmplitude;

%% Independent check: camera-AGC sphere session, PR-670 measured in place
agcDir = fullfile(projectRoot, 'data', 'AGCSettingsByNDF');
agcCheckND = [0 1 3];
agcCheckRatio = nan(numel(agcCheckND), nCh);
for i = 1:numel(agcCheckND)
    fPR = fullfile(agcDir, 'PR670', sprintf('AGCSettingsMeasure%dNDF.mat', agcCheckND(i)));
    fs = dir(fullfile(agcDir, 'worldCamera', sprintf('NDF%d', agcCheckND(i)), '*.mat'));
    if ~isfile(fPR) || isempty(fs), continue; end
    x = load(fPR, 'S', 'measurement');
    pw = x.S(1) + x.S(2) * (0:x.S(3) - 1)';
    predRad = mean(x.measurement, 1) * interp1(wl, sens, pw, 'linear', 0);
    c = zeros(numel(fs), nCh);
    for k = 1:numel(fs)
        y = load(fullfile(fs(k).folder, fs(k).name), 'minispectValue');
        c(k, :) = double(y.minispectValue.AS(1:nCh));
    end
    agcCheckRatio(i, :) = (mean(c, 1) ./ 10.^weights) ./ predRad;
end

%% Report
fprintf('\nMinispect radiance weights (log10 counts per W/m^2/sr):\n');
disp(array2table([weightsND0; weights], VariableNames=channels, RowNames={'ND0', 'final'}));
fprintf('ColorChecker measured / predicted (ND 0 weights):\n');
disp(CC.ratioTable);
fprintf('AGC sphere session, minispect / PR-670 radiance (final weights):\n');
disp(array2table(agcCheckRatio, VariableNames=channels, RowNames=compose('ND%d', agcCheckND)));

%% Figure: ND 0 linearity
fig = figure('Name', 'Minispect radiance weights (ND 0)');
tl = tiledlayout(fig, 3, 4, 'TileSpacing', 'compact', 'Padding', 'compact');
for ch = 1:nCh
    ax = nexttile(tl); hold(ax, 'on');
    x = log10(referenceRadiance(:, ch)); y = log10(counts(:, ch));
    scatter(ax, x, y, 30, 'filled', 'MarkerFaceAlpha', 0.5);
    xr = [min(x(isfinite(x))) max(x(isfinite(x)))];
    plot(ax, xr, xr + weights(ch), '-k');
    title(ax, sprintf('%s | w = %.2f', channels{ch}, weights(ch)));
    box(ax, 'off');
end
xlabel(tl, 'predicted integrated radiance [log_{10} W/m^2/sr]');
ylabel(tl, 'measured counts [log_{10}]');

%% Save
created = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss'));
referenceCalibration = sprintf('%s (%s)', char(string(cal.describe.calibrationFile)), char(string(cal.describe.date)));
calibrationFile = 'data/minispectRadianceCalibration/W2P2M2.mat';
units = 'weights: log10(counts per W/m^2/sr of integrated radiance through the peak-normalized tabulated sensitivity)';
readme = ['Created by defineMinispectRadianceWeights.m. weights (1x10, F1-F8, Clear, NIR): final weights; ' ...
    'weightsND0: fit on ND 0 before the broadband (F8) correction; NIR = mean of the other nine ND 0 weights ' ...
    '(uncalibrated). relErr and saturationCount are the spectral estimator''s settings. ' ...
    'colorChecker*: checkMinispectColorChecker with weightsND0. agcCheckRatio: minispect / PR-670 radiance ' ...
    'in data/AGCSettingsByNDF with the final weights (rows agcCheckND).'];
saveFileName = fullfile(projectRoot, 'derived', 'minispectRadianceWeights.mat');
save(saveFileName, 'weights', 'weightsND0', 'channels', 'relErr', 'saturationCount', ...
    'nirUncalibrated', 'nirFittedWeight', 'ndLevel', 'minCount', 'calS', ...
    'broadbandChannels', 'colorCheckerScenes', 'colorCheckerRatio', 'colorCheckerGain', ...
    'colorCheckerNearIRAmplitude', 'colorCheckerMinCount', 'agcCheckND', 'agcCheckRatio', ...
    'slopeFree', 'rmsLog', 'nPoints', 'counts', 'referenceRadiance', 'settings', ...
    'calibrationFile', 'referenceCalibration', 'units', 'created', 'readme', '-v7');
fprintf('Saved %s\n', saveFileName);
