function E = estimateMinispectRadianceSpectrum(counts, options)
%estimateMinispectRadianceSpectrum  Minispect-only radiance spectrum under a spectral prior.
%   E = estimateMinispectRadianceSpectrum(counts) estimates, for each
%   reading, the radiance spectrum the AS7341 sees (380-1100 nm in 5 nm
%   steps, W/m^2/sr/nm) as the maximum a posteriori spectrum under the
%   two-class Gaussian prior of derived/minispectSpectralPrior.mat
%   (defineMinispectSpectralPrior: "daylight" and "electric" light), held
%   non-negative, and from it photopic illuminance (lux) and melanopic EDI.
%   It replaces the joint minispect + camera fit (estimateJointRadianceSpectrum).
%   The Python twin is ms_util.estimate_minispect_radiance_spectrum; both
%   read the same derived files.
%
%   counts  10 x n raw AS7341 counts (F1-F8, Clear, NIR); extra rows ignored
%
%   Model. y = counts ./ 10.^w (w from derived/minispectRadianceWeights.mat),
%   A the peak-normalized sensitivities (minispectSensitivity) interpolated
%   to the prior's grid times 5 nm. Channels with 0 < counts < saturationCount
%   are used (all ten by default), with
%     sigma_i = y_i * sqrt(relErr_i^2 + 1 / counts_i).
%   For each class c, S_c = Sigma_c + scaleSD^2 mu_c mu_c' + ridge *
%   mean(diag(Sigma_c)) I, so the overall level s is free. Starting from s,
%   the least-squares scale of A mu_c on the used F1-F7 channels, each
%   reading minimizes, twice, with s updated to the solution's sum over
%   380-780 nm:
%     sum_i ((A_i L - y_i) / sigma_i)^2 + (L - s mu_c)' (s^2 S_c)^-1 (L - s mu_c),  L >= 0
%   The class with the larger Gaussian evidence,
%   N(y; A s mu_c, s^2 A S_c A' + diag(sigma^2)), is kept; classProb is the
%   softmax of the two log evidences (equal prior odds). Readings with
%   fewer than 3 usable channels are NaN.
%
%   lux = Km_photo * pi * (ybar * 5) . L and melEDI = Km_mel * pi * (smel * 5) . L,
%   with ybar, smel from derived/sensorToPhotoreceptorMatrix.mat
%   (T_xyz_minispect row 2, T_mel_minispect) interpolated linearly to the
%   5 nm grid; pi gives the illuminance of a uniform field of that radiance.
%
%   E has fields wl (1 x 145), S, radiance (145 x n), lux, melEDI,
%   melOverLux, scale (radiance summed over 380-780 nm), class (1 daylight,
%   2 electric, NaN not fitted), classNames, classProb (2 x n), y, yPred
%   (predicted y), predictedCounts, relResidual, used (10 x n logical),
%   nearIRFraction (radiance above 780 nm / total), priorDistance
%   (Mahalanobis distance of the estimate's shape from its class),
%   exitflag, channels and settings.
%
%   Options (name=value):
%     weightsFile  default derived/minispectRadianceWeights.mat
%     priorFile    default derived/minispectSpectralPrior.mat
%     channels     channels fitted (default all ten)
%     relErr       1 x 10 relative errors (default: the weights file's)
%     ridge        covariance ridge, fraction of its mean variance (1e-3)
%     scaleSD      prior SD of the level relative to s (1)
%     classes      "auto" (default, per reading) or a class name to force
%
%   See also defineMinispectRadianceWeights, defineMinispectSpectralPrior,
%   validateMinispectByColorChecker.

arguments
    counts double
    options.weightsFile (1,1) string = ""
    options.priorFile (1,1) string = ""
    options.channels (1,:) string = ["F" + (1:8), "Clear", "NIR"]
    options.relErr double = []
    options.ridge (1,1) double = 1e-3
    options.scaleSD (1,1) double = 1
    options.classes (1,1) string = "auto"
end

projectRoot = tbLocateProjectSilent('lightLoggerAnalysis');
if options.weightsFile == "", options.weightsFile = fullfile(projectRoot, 'derived', 'minispectRadianceWeights.mat'); end
if options.priorFile == "", options.priorFile = fullfile(projectRoot, 'derived', 'minispectSpectralPrior.mat'); end
W = load(options.weightsFile, 'weights', 'relErr', 'saturationCount');
P = load(options.priorFile, 'wl', 'S', 'classes', 'mu', 'Sigma');
relErr = W.relErr;
if ~isempty(options.relErr), relErr = options.relErr; end

[wl1, sens, channels] = minispectSensitivity();
nCh = numel(channels);
counts = counts(1:nCh, :);
n = size(counts, 2);

wl = P.wl(:); dw = wl(2) - wl(1); nW = numel(wl);
A = (interp1(wl1, sens, wl, 'linear', 0) * dw)';      % channels x wl
vis = wl <= 780;
classNames = string(P.classes);
nC = size(P.mu, 2);
if options.classes == "auto", cUse = 1:nC; else, cUse = find(classNames == options.classes); end
assert(~isempty(cUse), 'Unknown class %s.', options.classes);
mu = P.mu; Sg = cell(1, nC); Ri = Sg;
for c = 1:nC
    Sc = P.Sigma(:, :, c);
    Sg{c} = Sc + options.scaleSD^2 * (mu(:, c) * mu(:, c)') + options.ridge * mean(diag(Sc)) * eye(nW);
    Ri{c} = chol(Sg{c})' \ eye(nW);              % prior rows: Ri * (L - s mu) / s
end

pr = load(fullfile(projectRoot, 'derived', 'sensorToPhotoreceptorMatrix.mat'), ...
    'T_xyz_minispect', 'T_mel_minispect', 'Km_photo', 'Km_mel');
ybar = interp1(wl1, pr.T_xyz_minispect(2, :)', wl, 'linear', 0)' * dw;
smel = interp1(wl1, pr.T_mel_minispect(:), wl, 'linear', 0)' * dw;

y = counts ./ 10.^W.weights(:);
used = counts < W.saturationCount & counts > 0 & isfinite(y) & ismember(channels(:), options.channels);
iF = find(ismember(channels, "F" + (1:7)));
L = nan(nW, n); yPred = nan(nCh, n); s = nan(1, n); exitflag = nan(1, n); md = nan(1, n);
cls = nan(1, n); cprob = nan(nC, n);
opts = optimoptions('lsqlin', Display='off');
lb = zeros(nW, 1);
for k = 1:n
    u = used(:, k);
    if nnz(u) < 3, continue; end
    sig = y(:, k) .* sqrt(relErr(:).^2 + 1 ./ max(counts(:, k), 1));
    uF = iF(u(iF));
    if isempty(uF), uF = find(u); end
    logEv = -inf(nC, 1); Lc = nan(nW, nC); sc = nan(1, nC); ef = nan(1, nC);
    for c = cUse
        sk = (A(uF, :) * mu(:, c)) \ y(uF, k);
        if ~(sk > 0), continue; end
        for pass = 1:2
            Cm = [A(u, :) ./ sig(u); Ri{c} / sk];
            d = [y(u, k) ./ sig(u); Ri{c} * mu(:, c)];
            [Lk, ~, ~, ef(c)] = lsqlin(Cm, d, [], [], [], [], lb, [], [], opts);
            sk = sum(Lk(vis));
            if ~(sk > 0), break; end
        end
        if ~(sk > 0), continue; end
        Lc(:, c) = Lk; sc(c) = sk;
        Au = A(u, :);
        Cy = sk^2 * (Au * Sg{c} * Au') + diag(sig(u).^2);
        r = y(u, k) - Au * (sk * mu(:, c));
        R = chol(Cy);
        logEv(c) = -0.5 * (sum((R' \ r).^2) + 2 * sum(log(diag(R))));
    end
    if all(isinf(logEv)), continue; end
    [~, c] = max(logEv);
    pc = exp(logEv - max(logEv)); cprob(:, k) = pc / sum(pc);
    cls(k) = c; L(:, k) = Lc(:, c); s(k) = sc(c); exitflag(k) = ef(c);
    yPred(:, k) = A * L(:, k);
    md(k) = norm(Ri{c} * (L(:, k) / s(k) - mu(:, c)));
end

lux = pr.Km_photo * pi * (ybar * L);
mel = pr.Km_mel * pi * (smel * L);
E = struct('wl', wl', 'S', [wl(1) dw nW], 'radiance', L, 'lux', lux, 'melEDI', mel, ...
    'melOverLux', mel ./ lux, 'scale', s, 'class', cls, 'classNames', classNames, ...
    'classProb', cprob, 'y', y, 'yPred', yPred, 'predictedCounts', yPred .* 10.^W.weights(:), ...
    'relResidual', (y - yPred) ./ y, 'used', used, ...
    'nearIRFraction', sum(L(~vis, :), 1) ./ sum(L, 1), 'priorDistance', md, ...
    'exitflag', exitflag, 'channels', channels, ...
    'settings', struct('estimator', 'minispectSpectralPrior', 'channels', options.channels, ...
        'relErr', relErr, 'ridge', options.ridge, 'scaleSD', options.scaleSD, ...
        'classes', options.classes, 'weights', W.weights, 'saturationCount', W.saturationCount, ...
        'weightsFile', options.weightsFile, 'priorFile', options.priorFile, ...
        'photoreceptorFile', 'derived/sensorToPhotoreceptorMatrix.mat'));
end
