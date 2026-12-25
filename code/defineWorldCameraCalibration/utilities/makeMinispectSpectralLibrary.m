function [library, wl, sourceFiles] = makeMinispectSpectralLibrary(options)
%makeMinispectSpectralLibrary  Library of plausible field radiance spectra.
%   [library, wl, sourceFiles] = makeMinispectSpectralLibrary() returns
%   library{1} ("daylight") and library{2} ("electric"), each 145 x
%   nLibrary spectra on wl = 380:5:1100 nm, scaled to unit sum over
%   380-780 nm. defineMinispectSpectralPrior summarizes them as Gaussians;
%   validateMinispectByColorChecker draws held-out spectra (another seed)
%   for a synthetic recovery test.
%
%   Each spectrum is, with probability pIlluminant, an illuminant alone,
%   otherwise an illuminant times the mean of 1 to maxSurfaces random
%   reflectances (reflectances hold their end values outside their range
%   and are clipped to [0, 1]).
%     daylight  illuminants: Granada skylight database (1567 spectra,
%               data/minispectSpectralLibrary/daylightGranada.mat, copied
%               from isetcam); reflectances: Krinov, Koivisto, Vrhel, Macbeth
%     electric  illuminants: Houser et al. 401 sources, CIE A, fluorescent,
%               24 incandescent; reflectances: Nickerson, Vrhel, Macbeth
%   The Psychtoolbox spd_*/sur_* files are loaded by name from the MATLAB
%   path (Psychtoolbox-3.0.19.16); sourceFiles lists the files used.
%
%   Near-IR (785-1100 nm): the Planck curve that best fits the spectrum's
%   600-780 nm shape (1500-4000 K by 100, 4500-15000 K by 500), scaled to
%   its mean over 740-780 nm, times 1 + (f - 1) r(lambda), r a raised
%   cosine from 0 at 780 nm to 1 at 840 nm, f lognormal (median nirMedian,
%   log SD nirLogSD). Water-vapour bands are not modelled.
%
%   The random stream is seeded once (rng(seed)) and draws the daylight
%   class first, then the electric class.
%
%   Options (name=value): nLibrary (20000), maxSurfaces (6), pIlluminant
%   (0.15), nirMedian (1.5), nirLogSD (0.5), seed (1).
%
%   See also defineMinispectSpectralPrior, validateMinispectByColorChecker.

arguments
    options.nLibrary (1,1) double = 20000
    options.maxSurfaces (1,1) double = 6
    options.pIlluminant (1,1) double = 0.15
    options.nirMedian (1,1) double = 1.5
    options.nirLogSD (1,1) double = 0.5
    options.seed (1,1) double = 1
end

wl = 380:5:1100; wv = 380:5:780; nV = numel(wv);
granadaFile = fullfile(tbLocateProjectSilent('lightLoggerAnalysis'), 'data', ...
    'minispectSpectralLibrary', 'daylightGranada.mat');

%% Illuminants on 380-780 nm
g = load(granadaFile, 'wavelength', 'data');
illOut = interp1(g.wavelength(:), g.data, wv(:), 'linear');
illIn = [ptbSpd('spd_houser'), ptbSpd('spd_CIEA'), ptbSpd('spd_flourescent'), ptbSpd('spd_incanCC')];
illOut = illOut(:, all(illOut >= 0 & isfinite(illOut), 1) & sum(illOut, 1) > 0);
illIn = max(illIn(:, all(isfinite(illIn), 1) & sum(illIn, 1) > 0), 0);

%% Reflectances on 380-780 nm
surOut = [ptbSur('sur_krinov', wv), ptbSur('sur_koivisto', wv), ptbSur('sur_vrhel', wv), ptbSur('sur_macbeth', wv)];
surIn = [ptbSur('sur_nickerson', wv), ptbSur('sur_vrhel', wv), ptbSur('sur_macbeth', wv)];

ptbNames = {'spd_houser' 'spd_CIEA' 'spd_flourescent' 'spd_incanCC' ...
    'sur_krinov' 'sur_koivisto' 'sur_vrhel' 'sur_macbeth' 'sur_nickerson'};
sourceFiles = [{'data/minispectSpectralLibrary/daylightGranada.mat (isetcam b952a447, 2025-03-27)'}, ...
    cellfun(@(n) which([n '.mat']), ptbNames, 'UniformOutput', false)];

%% Library, one class at a time
rng(options.seed);
N = options.nLibrary; tail = wl > 780;
ramp = 0.5 - 0.5 * cos(pi * min(1, (wl(tail)' - 780) / 60));   % 0 -> 1 over 780-840 nm
library = cell(1, 2);
for c = 1:2
    if c == 1, ILL = illOut; SUR = surOut; else, ILL = illIn; SUR = surIn; end
    L = zeros(numel(wl), N);
    for k = 1:N
        ill = ILL(:, randi(size(ILL, 2)));
        if rand < options.pIlluminant
            rho = ones(nV, 1);
        else
            rho = mean(SUR(:, randi(size(SUR, 2), 1, randi(options.maxSurfaces))), 2);
        end
        v = ill .* rho;
        v = v / sum(v);
        f = exp(log(options.nirMedian) + options.nirLogSD * randn);
        L(~tail, k) = v;
        L(tail, k) = planckTail(wv(:), v, wl(tail)') .* (1 + (f - 1) * ramp);
    end
    library{c} = L;
end
end

%% ------------------------------------------------------------------------
function s = ptbSpd(name)
x = load([name '.mat']);
s = x.(name);
end

function r = ptbSur(name, wv)
x = load([name '.mat']);
Sx = x.(['S_' extractAfter(name, 'sur_')]);
w = Sx(1) + Sx(2) * (0:Sx(3) - 1)';
r = interp1(w, x.(name), wv(:), 'linear');
for j = 1:size(r, 2)                         % hold end values outside the range
    c = r(:, j); f = find(isfinite(c));
    c(1:f(1) - 1) = c(f(1)); c(f(end) + 1:end) = c(f(end));
    r(:, j) = c;
end
r = min(max(r, 0), 1);
end

function t = planckTail(wv, v, wt)
% Planck curve with the shape that best fits v over 600-780 nm, scaled to
% v's mean over 740-780 nm so the spectrum is continuous at 780 nm.
h = 6.626e-34; c = 2.998e8; kB = 1.381e-23;
B = @(w, T) 1 ./ ((w * 1e-9).^5 .* (exp(h * c ./ (w * 1e-9 * kB * T)) - 1));
fw = wv >= 600; ew = wv >= 740;
Ts = [1500:100:4000 4500:500:15000]; err = inf(size(Ts));
for i = 1:numel(Ts)
    b = B(wv(fw), Ts(i)); err(i) = norm(v(fw) - (b \ v(fw)) * b);
end
[~, i] = min(err);
t = mean(v(ew)) / mean(B(wv(ew), Ts(i))) * B(wt, Ts(i));
end
