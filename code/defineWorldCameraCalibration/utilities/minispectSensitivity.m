function [wl, sens, channels] = minispectSensitivity()
%minispectSensitivity  Tabulated AS7341 sensitivities, peak-normalized.
%   [wl, sens, channels] = minispectSensitivity() reads
%   derived/ASM7341_spectralSensitivity_numeric.mat (from
%   defineMinispectSensitivity) and returns the wavelengths (300:1100 nm in
%   1 nm steps, column), the sensitivities of the ten channels F1-F8, Clear
%   and NIR (one column each, each scaled to a peak of 1) and the channel
%   names (string row).
%
%   The minispect radiance weights (defineMinispectRadianceWeights) are
%   defined relative to these curves, and the spectral estimate
%   (estimateMinispectRadianceSpectrum and ms_util in Python) uses them as
%   its forward model.
%
%   See also defineMinispectSensitivity, defineMinispectRadianceWeights,
%   estimateMinispectRadianceSpectrum.

persistent cache
if isempty(cache)
    f = fullfile(tbLocateProjectSilent('lightLoggerAnalysis'), 'derived', ...
        'ASM7341_spectralSensitivity_numeric.mat');
    if ~isfile(f)
        error('minispectSensitivity:missing', '%s not found; run defineMinispectSensitivity.', f);
    end
    A = load(f, 'miniSpectWls', 'miniSpectT', 'channels');
    cache = struct('wl', A.miniSpectWls(:), 'sens', A.miniSpectT', ...
        'channels', string(A.channels));
end
wl = cache.wl; sens = cache.sens; channels = cache.channels;
end
