function V = validateMinispectByColorChecker(options)
%validateMinispectByColorChecker  Check the minispect weights and spectral estimate.
%   V = validateMinispectByColorChecker() runs four checks of the
%   minispect-only spectrum (estimateMinispectRadianceSpectrum) and prints
%   their results:
%
%   1. Channels: checkMinispectColorChecker with the final weights
%      (derived/minispectRadianceWeights.mat). With the F8 correction, F8
%      should read about 0.88-1.15 in the five usable scenes, and F1-F7
%      within about 15% of 1.
%   2. Scenes: each ColorChecker scene's spectrum estimated from its
%      minispect counts, against the PR-670 spectrum of Neutral 5 (R4C4):
%      shape correlation over 380-780 nm, melanopic EDI / lux, and the
%      class chosen. Expected (Dec 2026): indoor 1 0.483 vs 0.451, r 0.92,
%      electric; indoor 2 0.458 vs 0.433, r 0.89, electric; outdoor 1
%      0.884 vs 0.955, r 0.69, daylight; outdoor 4 (rooftop) 0.918 vs
%      0.926, r 0.95, daylight. Outdoor 2 (chart in shade, field sunlit)
%      does not compare: the minispect sees its whole field, not the chart.
%      Indoor 3 and outdoor 3 are too dim.
%   3. Synthetic recovery: held-out library spectra (seed 7) through the
%      forward model, scaled to 5000 F5 counts, with 3% noise; median and
%      90th-percentile lux and melanopic EDI errors and class accuracy,
%      also with 4x the prior's near-IR. Expected roughly lux 1.4% (3.9%),
%      melanopic EDI 1.7% (4.7%), class 97%.
%   4. Parity: validation/minispectParityFixture.mat (97 readings with the
%      reference implementation's outputs; the same weights and prior).
%      lux and melanopic EDI should agree within 0.5% and class exactly.
%      Python is checked against the same fixture by
%      validatePythonMinispectEstimate.py.
%
%   A figure shows the estimated and PR-670 spectra (each scaled to unit
%   sum over 380-780 nm).
%
%   Options (name=value): nSynthetic (per class, default 500), plot (true).
%
%   See also estimateMinispectRadianceSpectrum, checkMinispectColorChecker,
%   defineMinispectRadianceWeights, defineMinispectSpectralPrior.

arguments
    options.nSynthetic (1,1) double = 500
    options.plot (1,1) logical = true
end

projectRoot = tbLocateProjectSilent('lightLoggerAnalysis');
W = load(fullfile(projectRoot, 'derived', 'minispectRadianceWeights.mat'));
pr = load(fullfile(projectRoot, 'derived', 'sensorToPhotoreceptorMatrix.mat'), ...
    'T_xyz_minispect', 'T_mel_minispect', 'Km_photo', 'Km_mel');
[wl1, sens, channels] = minispectSensitivity();

%% 1. Channels with the final weights
CC = checkMinispectColorChecker(W.weights, minCount=W.colorCheckerMinCount);
fprintf('\n1. ColorChecker measured / predicted, final weights:\n');
disp(CC.ratioTable);
V.channels = CC;

%% 2. Scene spectra against the PR-670
E = estimateMinispectRadianceSpectrum(CC.counts');
wl = E.wl(:); vis = wl <= 780; dw = wl(2) - wl(1);
ybar = interp1(wl1, pr.T_xyz_minispect(2, :)', wl, 'linear', 0) * dw;
smel = interp1(wl1, pr.T_mel_minispect(:), wl, 'linear', 0) * dw;
nS = numel(CC.scenes);
prMelLux = nan(nS, 1); estMelLux = E.melOverLux(:); shapeR = nan(nS, 1); prShape = nan(nnz(vis), nS);
for k = 1:nS
    e = interp1(CC.wl(:), CC.illuminant(:, k), wl(vis), 'linear', 0);
    if ~any(e), continue; end
    prMelLux(k) = (pr.Km_mel * smel(vis)' * e) / (pr.Km_photo * ybar(vis)' * e);
    prShape(:, k) = e / sum(e);
    if isfinite(E.lux(k)), shapeR(k) = corr(e, E.radiance(vis, k)); end
end
className = strings(nS, 1);
className(isfinite(E.class)) = E.classNames(E.class(isfinite(E.class)));
T = table(prMelLux, estMelLux, shapeR, className, E.lux(:), ...
    VariableNames={'PR670_melOverLux', 'estimate_melOverLux', 'shapeR', 'class', 'lux'}, ...
    RowNames=CC.scenes);
fprintf('2. Scene estimates against the PR-670 (Neutral 5):\n');
disp(T);
V.scenes = T; V.sceneEstimate = E;

%% 3. Synthetic recovery
[library, ~] = makeMinispectSpectralLibrary(nLibrary=options.nSynthetic, seed=7);
[libraryNIR, ~] = makeMinispectSpectralLibrary(nLibrary=options.nSynthetic, seed=7, nirMedian=4 * 1.5);
A = (interp1(wl1, sens, wl, 'linear', 0) * dw)';
rows = {};
for variant = ["prior near-IR", "4x near-IR"]
    if variant == "prior near-IR", Lt = [library{:}]; else, Lt = [libraryNIR{:}]; end
    trueClass = [ones(1, options.nSynthetic) 2 * ones(1, options.nSynthetic)];
    Lt = Lt .* (5000 ./ (10.^W.weights(5) * A(5, :) * Lt));
    rng(11);
    counts = min(round(10.^W.weights(:) .* (A * Lt) .* (1 + 0.03 * randn(numel(channels), size(Lt, 2)))), 65535);
    Es = estimateMinispectRadianceSpectrum(counts);
    luxTrue = pr.Km_photo * pi * (ybar' * Lt); melTrue = pr.Km_mel * pi * (smel' * Lt);
    eLux = abs(Es.lux ./ luxTrue - 1); eMel = abs(Es.melEDI ./ melTrue - 1);
    rows(end + 1, :) = {char(variant), 100 * median(eLux, 'omitnan'), 100 * prctile(eLux, 90), ...
        100 * median(eMel, 'omitnan'), 100 * prctile(eMel, 90), 100 * mean(Es.class == trueClass)}; %#ok<AGROW>
end
R = cell2table(rows, VariableNames={'case', 'luxMedianPct', 'lux90Pct', 'melMedianPct', 'mel90Pct', 'classCorrectPct'});
fprintf('3. Synthetic recovery (%d spectra per class, 3%% noise):\n', options.nSynthetic);
disp(R);
V.synthetic = R;

%% 4. Parity with the reference implementation
fixtureFile = fullfile(projectRoot, 'code', 'defineWorldCameraCalibration', 'validation', 'minispectParityFixture.mat');
F = load(fixtureFile);
Ef = estimateMinispectRadianceSpectrum(F.counts);
ok = isfinite(F.expectedLux);
parity = struct( ...
    'luxMaxRelDiff', max(abs(Ef.lux(ok) ./ F.expectedLux(ok) - 1)), ...
    'melMaxRelDiff', max(abs(Ef.melEDI(ok) ./ F.expectedMelEDI(ok) - 1)), ...
    'classMismatches', sum(Ef.class(ok) ~= F.expectedClass(ok)), ...
    'nanPatternEqual', isequal(isnan(Ef.lux), isnan(F.expectedLux)), ...
    'weightsMaxDiff', max(abs(W.weights - F.weights)));
fprintf('4. Parity with %s:\n', fixtureFile);
disp(parity);
if parity.luxMaxRelDiff > 0.005 || parity.melMaxRelDiff > 0.005 || parity.classMismatches > 0
    warning('validateMinispectByColorChecker:parity', ...
        'The estimate differs from the fixture; if the weights or prior were rebuilt on purpose, regenerate the fixture.');
end
V.parity = parity;

%% Figure
if options.plot
    figure('Name', 'Minispect spectra vs PR-670');
    tl = tiledlayout(2, ceil(nS / 2), 'TileSpacing', 'compact');
    for k = 1:nS
        ax = nexttile(tl); hold(ax, 'on');
        if any(isfinite(prShape(:, k))), plot(ax, wl(vis), prShape(:, k), '-k', 'LineWidth', 1.5); end
        if isfinite(E.lux(k)), plot(ax, wl, E.radiance(:, k) / sum(E.radiance(vis, k)), '-r'); end
        title(ax, CC.scenes{k}); xlim(ax, [380 1100]); box(ax, 'off');
    end
    legend(nexttile(tl, 1), {'PR-670', 'estimate'});
    xlabel(tl, 'wavelength (nm)'); ylabel(tl, 'radiance (unit sum 380-780 nm)');
end
end
