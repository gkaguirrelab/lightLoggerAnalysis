function C = checkMinispectColorChecker(weights, options)
%checkMinispectColorChecker  Minispect channels against ColorChecker scenes.
%   C = checkMinispectColorChecker(weights) compares each minispect
%   channel's reading with the reading predicted from the PR-670 spectrum
%   of the ColorChecker's Neutral 5 patch (R4C4), in each scene of
%   data/macbethColorCheck (indoor 1-3, outdoor 1-4; outdoor 4 is the
%   rooftop scene). weights is 1 x 10, log10 counts per W/m^2/sr of
%   integrated radiance (F1-F8, Clear, NIR).
%
%   Why: the CombiLED sphere used for the weights has almost no power above
%   680 nm, so F8 (680 nm) is calibrated on the short-wavelength skirt of
%   its sensitivity, and no channel's near-IR response is tested. These
%   scenes are broadband (LED room light, daylight) and are the only local
%   test of either. defineMinispectRadianceWeights uses the result to
%   correct F8; validateMinispectByColorChecker reports it.
%
%   Model: Neutral 5 is spectrally flat, so its radiance has the shape of
%   the illuminant at the chart, E(lambda), 380-780 nm (PR-670 mean
%   measurement divided by its 2 nm step, per nm). Beyond 780 nm E is
%   extended by the Planck curve that best fits 600-780 nm (shape only,
%   1500-15000 K in 50 K steps). Channel i's predicted integrated radiance
%   is s*(V_i + a*N_i), where V_i and N_i are E's parts below and above
%   780 nm through the peak-normalized sensitivity, s is a free scale (the
%   minispect sees its whole cosine field, not the chart) and a a free
%   near-IR amplitude (the field's near-IR reflectance differs from the
%   patch's). s and a are fitted in log units on the channels in
%   fitChannels with at least minCount counts (3 or more needed).
%
%   C has fields ratio (scenes x channels: measured / predicted, NaN where
%   counts < minCount), counts, scenes (cellstr), nearIRAmplitude,
%   planckTemperature, rmsLog, gain (1 x 10: geometric mean of ratio over
%   usable scenes), nUsed, channels, illuminant (E per scene, on wl), wl,
%   weights and settings. ratioTable is ratio as a table, for display.
%
%   Options (name=value):
%     minCount     fewest counts a channel needs in a scene (default 20)
%     fitChannels  channels used to fit s and a (default F1-F7)
%
%   See also defineMinispectRadianceWeights, validateMinispectByColorChecker.

arguments
    weights (1,10) double
    options.minCount (1,1) double = 20
    options.fitChannels (1,:) string = "F" + (1:7)
end

base = fullfile(tbLocateProjectSilent('lightLoggerAnalysis'), 'data', 'macbethColorCheck');
[wl, sens, channels] = minispectSensitivity();
vis = wl >= 380 & wl <= 780; tail = wl > 780;
iFit = find(ismember(channels, options.fitChannels));

scenes = [dir(fullfile(base, 'indoor', '*')); dir(fullfile(base, 'outdoor', '*'))];
scenes = scenes([scenes.isdir] & ~startsWith({scenes.name}, '.'));
nS = numel(scenes); nCh = numel(channels);
ratio = nan(nS, nCh); counts = ratio; amp = nan(nS, 1); rmsLog = amp; Tk = amp;
label = strings(nS, 1); E = zeros(numel(wl), nS);
opts = optimoptions('lsqnonlin', Display='off');

for k = 1:nS
    [~, cond] = fileparts(scenes(k).folder);
    tag = string(cond) + scenes(k).name;
    label(k) = tag;
    if tag == "outdoor4", label(k) = "outdoor4 (rooftop)"; end
    fPR = fullfile(scenes(k).folder, scenes(k).name, 'PR670', tag + "_R4C4.mat");
    fLL = fullfile(scenes(k).folder, scenes(k).name, 'lightLogger', 'close_AGCandMS_01.mat');
    if ~isfile(fPR) || ~isfile(fLL), continue; end
    p = load(fPR, 'S', 'measurement');
    pw = p.S(1) + p.S(2) * (0:p.S(3) - 1)';
    e = interp1(pw, mean(p.measurement, 1)' / p.S(2), wl, 'linear', 0);   % per nm
    [e(tail), Tk(k)] = planckTail(wl, e);
    E(:, k) = e;
    ev = e; ev(~vis) = 0; en = e; en(~tail) = 0;
    V = sens' * ev; N = sens' * en;
    x = load(fLL, 'minispectValue');
    c = double(x.minispectValue.AS(1:nCh)); c = c(:);
    counts(k, :) = c';
    y = c ./ 10.^weights(:);
    use = iFit(c(iFit) >= options.minCount);
    if numel(use) < 3, continue; end
    f = @(q) log(y(use)) - log(exp(q(1)) * (V(use) + exp(q(2)) * N(use)));
    q = lsqnonlin(f, [log(mean(y(use) ./ V(use))) 0], [], [], opts);
    r = y ./ (exp(q(1)) * (V + exp(q(2)) * N));
    r(c < options.minCount) = NaN;
    ratio(k, :) = r'; amp(k) = exp(q(2)); rmsLog(k) = rms(log(r(use)));
end

gain = exp(mean(log(ratio), 1, 'omitnan'));
C = struct( ...
    'ratio', ratio, 'counts', counts, 'scenes', {cellstr(label)'}, ...
    'ratioTable', array2table(ratio, VariableNames=cellstr(channels), RowNames=cellstr(label)), ...
    'nearIRAmplitude', amp', 'planckTemperature', Tk', 'rmsLog', rmsLog', ...
    'gain', gain, 'nUsed', sum(isfinite(ratio), 1), 'channels', {cellstr(channels)}, ...
    'illuminant', E, 'wl', wl', 'weights', weights, ...
    'settings', struct('minCount', options.minCount, 'fitChannels', {cellstr(options.fitChannels)}));
end

%% ------------------------------------------------------------------------
function [t, T] = planckTail(wl, e)
% Planck curve best matching e over 600-780 nm (shape), evaluated above 780.
h = 6.626e-34; c = 2.998e8; kB = 1.381e-23; lam = wl * 1e-9;
fw = wl >= 600 & wl <= 780;
Ts = 1500:50:15000; err = inf(size(Ts));
for i = 1:numel(Ts)
    b = 1 ./ (lam.^5 .* (exp(h * c ./ (lam * kB * Ts(i))) - 1));
    g = b(fw) \ e(fw); err(i) = norm(e(fw) - g * b(fw));
end
[~, i] = min(err); T = Ts(i);
b = 1 ./ (lam.^5 .* (exp(h * c ./ (lam * kB * T)) - 1));
t = (b(fw) \ e(fw)) * b(wl > 780);
end
