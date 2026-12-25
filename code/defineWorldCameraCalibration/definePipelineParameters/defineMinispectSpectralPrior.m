% defineMinispectSpectralPrior
%
% Build the Gaussian spectral prior used by the minispect-only spectral
% estimate (estimateMinispectRadianceSpectrum in MATLAB, ms_util in
% Python): two classes of plausible field radiance spectra, "daylight" and
% "electric" light, each summarized by the mean and covariance of a library
% of spectra (makeMinispectSpectralLibrary) over 380-1100 nm in 5 nm steps
% (S = [380 5 145]). Two classes, because one Gaussian over both lets
% daylight fits borrow fluorescent lines. Saves
% derived/minispectSpectralPrior.mat (MAT v7, plain variables).
%
% Library: 20,000 spectra per class (rng seed 1), an illuminant alone
% (probability 0.15) or times the mean of 1-6 reflectances, unit sum over
% 380-780 nm, extended into the near-IR by a Planck curve times a field
% near-IR factor (lognormal, median 1.5, log SD 0.5, set from the
% ColorChecker near-IR amplitudes of 1.8-3). Sources: the Granada skylight
% database (data/minispectSpectralLibrary/daylightGranada.mat) and
% Psychtoolbox spd_*/sur_* files, loaded from the MATLAB path
% (Psychtoolbox-3.0.19.16). See makeMinispectSpectralLibrary.
%
% Saved: wl (1 x 145), S, classes, mu (145 x 2), Sigma (145 x 145 x 2),
% example (145 x 12 x 2), the library settings, sourceFiles, created, readme.

clear

projectRoot = tbLocateProjectSilent('lightLoggerAnalysis');

%% Settings
nLibrary = 20000;
maxSurfaces = 6;
pIlluminant = 0.15;
nirMedian = 1.5;
nirLogSD = 0.5;
seed = 1;

%% Library and its per-class Gaussian
[library, wl, sourceFiles] = makeMinispectSpectralLibrary(nLibrary=nLibrary, ...
    maxSurfaces=maxSurfaces, pIlluminant=pIlluminant, nirMedian=nirMedian, ...
    nirLogSD=nirLogSD, seed=seed);
S = [wl(1) wl(2) - wl(1) numel(wl)];
classes = {'daylight' 'electric'};
mu = zeros(numel(wl), 2); Sigma = zeros(numel(wl), numel(wl), 2); example = zeros(numel(wl), 12, 2);
for c = 1:2
    mu(:, c) = mean(library{c}, 2);
    Sigma(:, :, c) = cov(library{c}');
    example(:, :, c) = library{c}(:, round(linspace(1, nLibrary, 12)));
end

%% Save
created = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss'));
readme = ['Created by defineMinispectSpectralPrior.m. Gaussian prior on field radiance spectra ' ...
    '(shape: unit sum over 380-780 nm) per class (classes): mu (wl x class), Sigma (wl x wl x class), ' ...
    'wl = 380:5:1100 nm. Used by estimateMinispectRadianceSpectrum.m and ms_util.py.'];
saveFileName = fullfile(projectRoot, 'derived', 'minispectSpectralPrior.mat');
save(saveFileName, 'wl', 'S', 'classes', 'mu', 'Sigma', 'example', 'nLibrary', 'maxSurfaces', ...
    'pIlluminant', 'nirMedian', 'nirLogSD', 'seed', 'sourceFiles', 'created', 'readme', '-v7');
fprintf('Saved %s\n', saveFileName);
