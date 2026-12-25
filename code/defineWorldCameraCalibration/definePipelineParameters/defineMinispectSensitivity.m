function outputFileName = defineMinispectSensitivity()
%defineMinispectSensitivity  Peak-normalized AS7341 sensitivities as a numeric MAT file.
%   outputFileName = defineMinispectSensitivity() reads
%   data/ASM7341_spectralSensitivity.mat (a MATLAB table, which
%   scipy.io.loadmat cannot read) and saves
%   derived/ASM7341_spectralSensitivity_numeric.mat (MAT v7) with:
%
%     miniSpectWls  801 x 1, 300:1100 nm in 1 nm steps
%     miniSpectT    10 x 801, channels F1-F8, Clear, NIR, each scaled to a
%                   peak of 1
%     channels      1 x 10 cell of channel names
%     created       creation date (char)
%
%   This is the single copy of the curves used by the minispect radiance
%   weights (defineMinispectRadianceWeights), the MATLAB spectral estimate
%   (estimateMinispectRadianceSpectrum, through minispectSensitivity) and
%   the Python estimator (ms_util). Run it before
%   defineMinispectRadianceWeights (see defineAllScript).
%
%   See also minispectSensitivity, defineMinispectRadianceWeights.

projectRoot = tbLocateProjectSilent('lightLoggerAnalysis');

load(fullfile(projectRoot, 'data', 'ASM7341_spectralSensitivity.mat'), 'T');

channels = {'F1' 'F2' 'F3' 'F4' 'F5' 'F6' 'F7' 'F8' 'Clear' 'NIR'};
miniSpectWls = double(T.wl(:));
miniSpectT = double(table2array(T(:, channels)))';
miniSpectT = miniSpectT ./ max(miniSpectT, [], 2);
created = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss'));
readme = ['Created by defineMinispectSensitivity.m from data/ASM7341_spectralSensitivity.mat. ' ...
    'miniSpectT: channels x wavelengths, each channel scaled to a peak of 1.'];

outputFileName = fullfile(projectRoot, 'derived', 'ASM7341_spectralSensitivity_numeric.mat');
save(outputFileName, 'miniSpectWls', 'miniSpectT', 'channels', 'created', 'readme', '-v7');

fprintf('Wrote %s (miniSpectT %dx%d)\n', outputFileName, size(miniSpectT, 1), size(miniSpectT, 2));
end
