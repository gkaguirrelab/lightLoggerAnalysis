function M = fitEyeMovementModel(D, options)
%fitEyeMovementModel  Label gaze as fixation/VOR, pursuit or saccade, and model it.
%   M = fitEyeMovementModel(D) takes the model inputs built by
%   processEyeData and returns a modelled gaze trace on the same 200 Hz
%   timebase, with a label for every sample. Developed and validated in
%   visualDietAnalysis (README 2e, "Eye-movement model", passes 1-6);
%   this copy matches eyeModelParityFixture.mat exactly, and the Python
%   port (eyeMovementModel.py) is checked against the same fixture.
%
%   D fields: t (s, column), fs (Hz), C (cyclopean [azimuth elevation],
%   deg), L and R (each eye, deg), fid (Neon fixation id, NaN outside
%   fixations and where obscured), obscured (logical), gyro (Neon gyro
%   x y z at t, deg/s), px (2 x 2, [slope intercept] per axis, Neon scene
%   px to deg; only for M.gazePx), activity.
%
%   Settings come from eyeModelParameters for the recording's activity
%   (D.activity, or the activity option); any option given here overrides
%   them.
%
%   Model
%   0. Spikes. In C, L and R, runs of at most maxSpikeSamples whose
%      distance from a 5-sample running median exceeds spikeK x the sample
%      noise SD (from successive differences) are replaced by the running
%      median. A running median follows
%      any monotonic movement (a saccade, a ramp) exactly, so only
%      out-and-back jumps are removed.
%   1. Head-driven eye movement (VOR). Within Neon fixations, eye velocity
%      (cleanGazeTrace, 10 Hz) is regressed on the IMU gyro (10 Hz) at
%      lags 0 to maxVorLagS; the best lag and the 2x3 gain matrix W give
%      hv(t) = W * gyro(t - lag), the eye velocity the head predicts, at the
%      gyro's full bandwidth.
%   2. Saccades. Engbert-Kliegl detection (lambda x median-based SD) on each
%      eye's velocity after subtracting hv, kept when both eyes agree, joined
%      with Neon's gaps between fixations (<= maxNeonGapS). Each saccade
%      is extended, by at most maxExtendS each way, while the cyclopean
%      speed (minus hv) stays above half the threshold, then padded by
%      padSamples. An event longer than maxSaccadeS keeps only its runs
%      above the full threshold (padded); runs still too long are returned
%      to the intersaccadic interval. This stops a noisy stretch from
%      becoming one long "saccade". Events smaller than the smallest
%      saccade go back to the interval. Finally, an interval shorter than
%      minIntervalS between two saccades is too short for a fixation and is
%      merged with them into one event (fitted in step 5).
%   3. Intersaccadic intervals (ISI): runs of samples that are neither
%      saccade nor obscured. Pursuit where the speed of gaze in the world
%      (eye velocity minus hv, low-passed at classifyHz) exceeds pursuitDegS
%      for at least minPursuitS; otherwise fixation/VOR.
%   4. ISI trace = H(t) + z(t): H integrates hv within the ISI, and z is a
%      Whittaker smoother (penalized second differences) of gaze - H, with
%      one penalty for fixation samples and one for pursuit samples.
%      cutoffMethod "fixed" (default) uses cutoffHz, set per activity from
%      the image-stability scan. "binocular" picks each cutoff to minimize
%      the expected error given the spectra of signal (shared by the two
%      eyes) and noise; it over-smooths, because Neon's monocular gaze
%      shares almost nothing with the other eye at 3-10 Hz within
%      fixations (README 2e, second pass).
%   5. Saccade trace: head-driven eye motion (hv integrated through the
%      event; headInSaccade) plus a step from the modelled value before the
%      saccade to the one after it. The step's velocity profile is skewed,
%      its peak earlier the larger the saccade (skewProfile; minimum jerk
%      if false). Onset and duration are fitted to the gaze samples,
%      duration searched over 0.5-2x the main sequence (21 + 2.2*A ms)
%      with a lognormal prior on it (durationPriorSD) weighed against the
%      recording's sample noise. If the gaze inside the saccade strays more than
%      outAndBackDeg, and more than 20% of the amplitude (beyond a normal
%      overshoot), from the line between the two ends, a two-leg fit
%      (out to the furthest point, then on to the end) is also tried and
%      kept if it halves the error. In a merged event the middle of each
%      absorbed interval is also tried as the turning point, so a movement
%      in two steps (same direction, or out and back) keeps both legs when
%      they fit clearly better than one. Saccades next to obscured samples
%      are fitted in step 6.
%   6. Obscured stretches (blinks; fillObscured) up to maxFillS long,
%      together with any saccade samples next to them, are modelled from
%      the modelled values on either side: head-driven eye motion (as in
%      step 5) plus a step from one side to the other. Gaze changes across
%      most blinks by more than head motion explains (a gaze shift during
%      the blink), so a step at least the smallest saccade is a saccade
%      fitted to whatever gaze samples the stretch has (the saccade next to
%      the blink), or, with fewer than 3, of main-sequence duration (at
%      most 80% of the blink) centred on the blink. A smaller step is
%      spread evenly across the stretch. Longer obscured stretches keep the
%      cleaned gaze (hold and step). Filled samples get label 4.
%   Pursuit is not labelled in the preBlinkS before an obscured stretch,
%   where the lid starts to close and gaze drifts.
%
%   Options (defaults from eyeModelParameters(activity)):
%     activity        activity name (default D.activity)
%     lambda          detection threshold, x median-based SD
%     minSaccadeS     shortest monocular event
%     maxNeonGapS     longest Neon gap taken as a saccade
%     padSamples      samples added at each end of a saccade
%     maxExtendS      furthest a saccade is extended each way
%     maxSaccadeS     longest saccade
%     minIntervalS    shortest interval between saccades; shorter ones are
%                     merged with the saccades on either side
%     headInSaccade   keep head-driven (VOR) eye motion inside saccades
%     skewProfile     skewed velocity profile (peak earlier for larger
%                     saccades) instead of minimum jerk
%     durationPriorSD log-SD of the main-sequence duration prior (0: none)
%     minSaccadeDeg   smallest saccade (step or excursion, from 5-sample
%                     medians); smaller events go back to the interval.
%                     Used only if minSaccadeNoiseK is 0 or the noise
%                     can't be measured
%     minSaccadeNoiseK smallest saccade as a multiple of the recording's
%                     gaze noise within fixations (gazeNoiseDeg)
%     spikeK          spike threshold, x SD of sample noise
%     maxSpikeSamples longest spike
%     outAndBackDeg   excursion that triggers the two-leg saccade fit
%     pursuitDegS     world-gaze speed for pursuit (Inf: no pursuit)
%     minPursuitS     shortest pursuit
%     classifyHz      low-pass for the pursuit speed
%     maxVorLagS      longest VOR lag searched
%     cutoffMethod    "fixed" or "binocular"
%     cutoffHz        [fixation pursuit] cutoffs for "fixed"
%     cutoffGridHz    cutoffs tried by "binocular"
%     fillObscured    model gaze through obscured stretches (step 6)
%     maxFillS        longest obscured stretch modelled
%     preBlinkS       no pursuit label this long before an obscured stretch
%     vorGainScale    multiplies the fitted VOR matrix W (default 1; tests)
%     vorRowNorm      if finite, each row of W is rescaled to this gain,
%                     keeping its direction (default NaN: fitted gain)
%
%   M fields: gaze (deg), gazePx (world px), label (0 obscured/unmodelled,
%   1 fixation/VOR, 2 pursuit, 3 saccade, 4 modelled through an obscured
%   stretch), hv (deg/s), saccades (table), blinkFills (table: iStart iEnd
%   of the filled stretch, obscured samples, ampDeg, step "saccade",
%   "fitted" to gaze samples or "placed" on the blink centre, or "spread",
%   onsetS, durS),
%   vor (gain W, lag, R2), cutoffHz, nMergedIntervals, cv (binocular expected-error curves,
%   always computed), eta (thresholds), nSpikes, nTrimmedSaccades,
%   nSmallSaccades, noiseDeg (gazeNoiseDeg), minSaccadeDegUsed,
%   worldSpeedDegS (speed of gaze in the world in the
%   intervals, low-passed at classifyHz; NaN elsewhere), fractions, options.
%
%   See also processEyeData, eyeModelParameters, gazeNoiseDeg,
%   cleanGazeTrace.

arguments
    D (1,1) struct
    options.activity (1,1) string = ""
    options.lambda (1,:) double = []
    options.minSaccadeS (1,:) double = []
    options.maxNeonGapS (1,:) double = []
    options.padSamples (1,:) double = []
    options.maxExtendS (1,:) double = []
    options.maxSaccadeS (1,:) double = []
    options.minIntervalS (1,:) double = []
    options.headInSaccade (1,:) logical = []
    options.skewProfile (1,:) logical = []
    options.durationPriorSD (1,:) double = []
    options.minSaccadeDeg (1,:) double = []
    options.minSaccadeNoiseK (1,:) double = []
    options.spikeK (1,:) double = []
    options.maxSpikeSamples (1,:) double = []
    options.outAndBackDeg (1,:) double = []
    options.pursuitDegS (1,:) double = []
    options.minPursuitS (1,:) double = []
    options.classifyHz (1,:) double = []
    options.maxVorLagS (1,:) double = []
    options.cutoffMethod (1,1) string = ""
    options.cutoffHz (1,:) double = []
    options.cutoffGridHz (1,:) double = [1 1.5 2 3 4 6 8 10 15 20 30]
    options.fillObscured (1,:) logical = []
    options.maxFillS (1,:) double = []
    options.preBlinkS (1,:) double = []
    options.vorGainScale (1,1) double = 1
    options.vorRowNorm (1,1) double = NaN
end
if options.activity == "", options.activity = D.activity; end
P = eyeModelParameters(options.activity);
for fn = string(fieldnames(P))'
    if fn == "class", continue; end
    v = options.(fn);
    if isempty(v) || (isstring(v) && v == ""), options.(fn) = P.(fn); end
end
options.class = P.class;
t = D.t; fs = D.fs; n = numel(t);
brk = [true; diff(t) > 1.5 / fs];                 % a new run starts here
valid = ~D.obscured & all(isfinite(D.C), 2);

%% 0. Spikes
[C, nSpk, spikeMask] = despike(D.C, valid, options.spikeK, options.maxSpikeSamples);
D.L = despike(D.L, all(isfinite(D.L), 2), options.spikeK, options.maxSpikeSamples);
D.R = despike(D.R, all(isfinite(D.R), 2), options.spikeK, options.maxSpikeSamples);
D.C = C;

%% 1. VOR
fixRun = runIds(isfinite(D.fid), D.fid, brk);
Y10 = cleanGazeTrace(C, D.fid, fs, timeS=t);
vE = [nan(1, 2); diff(Y10) * fs];
vE([true; fixRun(2:end) ~= fixRun(1:end-1) | fixRun(2:end) == 0], :) = NaN;
G = D.gyro; okG = all(isfinite(G), 2);
Gf = G; Gfill = fillmissing(G, "nearest");
[b, a] = butter(2, 10 / (fs / 2));
Gf(okG, :) = filtfilt(b, a, Gfill(okG, :));
best = -Inf;
for lag = 0:round(options.maxVorLagS * fs)
    Gs = [nan(lag, 3); Gf(1:end-lag, :)];
    use = all(isfinite([vE Gs]), 2);
    X = [Gs(use, :) ones(nnz(use), 1)];
    W = (X \ vE(use, :))';
    r2 = 1 - sum(var(vE(use, :) - X * W')) / sum(var(vE(use, :)));
    if r2 > best, best = r2; vor = struct(W=W(:, 1:3), bias=W(:, 4), lagS=lag / fs, R2=r2); end
end
vor.Wfitted = vor.W;
if isfinite(options.vorRowNorm)    % fixed gain: keep each row's direction
    vor.W = vor.W ./ vecnorm(vor.W, 2, 2) * options.vorRowNorm;
end
vor.W = vor.W * options.vorGainScale;
lagN = round(vor.lagS * fs);
Gs = [nan(lagN, 3); G(1:end-lagN, :)];
hv = Gs * vor.W'; hv(~isfinite(hv)) = 0;

%% 2. Saccades
vL = ekVel(D.L, fs) - hv; vR = ekVel(D.R, fs) - hv; vC = ekVel(C, fs) - hv;
inFix = fixRun > 0 & valid;
etaL = ekSigma(vL(inFix, :)) * options.lambda;
etaR = ekSigma(vR(inFix, :)) * options.lambda;
etaC = ekSigma(vC(inFix, :)) * options.lambda;
minN = max(1, round(options.minSaccadeS * fs));
evL = events(vL, etaL, valid, minN); evR = events(vR, etaR, valid, minN);
sac = false(n, 1); srcBino = false(n, 1); srcNeon = false(n, 1);
for e = 1:size(evL, 1)
    k = find(evR(:, 1) <= evL(e, 2) & evR(:, 2) >= evL(e, 1));
    if isempty(k), continue; end
    u = min([evL(e, 1); evR(k, 1)]); v = max([evL(e, 2); evR(k, 2)]);
    sac(u:v) = true; srcBino(u:v) = true;
end
[f0, f1] = runBounds(fixRun > 0, fixRun, brk);
maxGap = round(options.maxNeonGapS * fs);
for k = 1:numel(f0) - 1
    a1 = f1(k) + 1; b1 = f0(k + 1) - 1;
    if b1 < a1 || b1 - a1 + 1 > maxGap || any(brk(a1:b1 + 1)) || any(~valid(a1:b1)), continue; end
    sac(a1:b1) = true; srcNeon(a1:b1) = true;
end
% extend (at most maxExtendS each way) while cyclopean speed stays above
% half the threshold, then pad
spd = (vC(:, 1) / etaC(1)).^2 + (vC(:, 2) / etaC(2)).^2;
sup = spd > 0.25; sup(~isfinite(sup)) = false;
core = spd > 1; core(~isfinite(core)) = false;
maxExt = round(options.maxExtendS * fs);
maxLen = round(options.maxSaccadeS * fs);
pad = options.padSamples;
[s0, s1] = runBounds(sac, ones(n, 1), brk);
sac(:) = false; nTrim = 0;
for k = 1:numel(s0)
    u = s0(k); v = s1(k);
    while u > 1 && s0(k) - u < maxExt && sup(u - 1) && valid(u - 1) && ~brk(u), u = u - 1; end
    while v < n && v - s1(k) < maxExt && sup(v + 1) && valid(v + 1) && ~brk(v + 1), v = v + 1; end
    u = max(u - pad, 1); v = min(v + pad, n);
    sac(u:v) = true;
end
% events that are too long, alone or after merging with a neighbour: keep
% only their runs above the full threshold
% (padded first; if padded runs merge again, unpadded; then dropped)
for pass = 1:3
    [s0, s1] = runBounds(sac, ones(n, 1), brk);
    long = find(s1 - s0 + 1 > maxLen)';
    if isempty(long), break; end
    pp = pad * (pass == 1);
    for k = long
        u = s0(k); v = s1(k); nTrim = nTrim + (pass == 1);
        sac(u:v) = false;
        if pass == 3, continue; end
        c = core(u:v); d = diff([false; c; false]); a = find(d == 1); b = find(d == -1) - 1;
        for r = 1:numel(a)
            if b(r) - a(r) + 1 + 2 * pp <= maxLen
                sac(max(u + a(r) - 1 - pp, u):min(u + b(r) - 1 + pp, v)) = true;
            end
        end
    end
end
sac = sac & valid;
% events too small to be resolved from noise go back to the interval
nSmall = 0;
noiseDeg = gazeNoiseDeg(D);
minAmp = options.minSaccadeDeg;
if options.minSaccadeNoiseK > 0 && isfinite(noiseDeg)
    minAmp = options.minSaccadeNoiseK * noiseDeg;
end
if minAmp > 0
    [s0, s1] = runBounds(sac, ones(n, 1), brk);
    for k = 1:numel(s0)
        u = s0(k); v = s1(k);
        pre = C(max(u - 5, 1):u - 1, :); post = C(v + 1:min(v + 5, n), :);
        if isempty(pre) || isempty(post), continue; end
        p0 = median(pre, 1, "omitnan");
        amp = max([norm(median(post, 1, "omitnan") - p0); vecnorm(C(u:v, :) - p0, 2, 2)]);
        if amp < minAmp, sac(u:v) = false; nSmall = nSmall + 1; end
    end
end
% intervals too short for a fixation join the saccades on either side; the
% middle of each is a candidate turning point for the two-leg fit
junc = false(n, 1); nMerged = 0;
minGap = round(options.minIntervalS * fs);
if minGap > 0
    gapId = runIds(~sac, ones(n, 1), brk);
    [g0, g1] = runBounds(gapId > 0, gapId, brk);
    for k = 1:numel(g0)
        u = g0(k); v = g1(k);
        if v - u + 1 >= minGap || u == 1 || v == n || brk(u) || brk(v + 1), continue; end
        if ~sac(u - 1) || ~sac(v + 1) || any(~valid(u:v)), continue; end
        sac(u:v) = true; junc(round((u + v) / 2)) = true; nMerged = nMerged + 1;
    end
end

%% 3. Intersaccadic intervals and pursuit
isiMask = valid & ~sac;
isi = runIds(isiMask, ones(n, 1), brk);
fidIsi = double(isi); fidIsi(isi == 0) = NaN;
% world-gaze velocity on the head-removed trace, low-passed at classifyHz
Hcum = cumsum([0 0; hv(1:end-1, :)], 1) / fs;
Yisi = cleanGazeTrace(C - Hcum, fidIsi, fs, timeS=t, cutoffHz=options.classifyHz) + Hcum;
vW = [nan(1, 2); diff(Yisi) * fs] - hv;
vW([true; isi(2:end) ~= isi(1:end-1)], :) = NaN;
% no pursuit just before an obscured stretch (lid closing, gaze drifting)
preObs = false(n, 1); nPre = round(options.preBlinkS * fs);
if nPre > 0
    for k = find(~valid & [false; valid(1:end-1)] & ~brk)'
        preObs(max(k - nPre, 1):k - 1) = true;
    end
end
fast = vecnorm(vW, 2, 2) > options.pursuitDegS & isi > 0 & ~preObs;
[p0, p1] = runBounds(fast, isi, brk);
purs = false(n, 1);
for k = 1:numel(p0)
    if (p1(k) - p0(k) + 1) / fs >= options.minPursuitS, purs(p0(k):p1(k)) = true; end
end
label = zeros(n, 1, "uint8");
label(isiMask) = 1; label(purs) = 2; label(sac) = 3;

%% 4. ISI fits
[i0, i1] = runBounds(isi > 0, isi, brk);
lamOf = @(fc) (fs / (2 * pi * fc)) .^ 4;          % Whittaker cutoff -> penalty
grid = options.cutoffGridHz;
[cvF, specF] = expectedError(D, hv, i0, i1, isiMask & ~purs, grid, fs, 64);
[cvP, specP] = expectedError(D, hv, i0, i1, purs, grid, fs, 32);
switch options.cutoffMethod
    case "binocular"
        [~, gF] = min(cvF); cutF = grid(gF);
        [~, gP] = min(cvP); cutP = grid(gP);
        if all(isnan(cvP)), cutP = cutF; end
    case "fixed"
        cutF = options.cutoffHz(1); cutP = options.cutoffHz(end);
    otherwise
        error("fitEyeMovementModel:cutoffMethod", "Unknown cutoffMethod %s.", options.cutoffMethod);
end
Mg = C;
for k = 1:numel(i0)
    j = i0(k):i1(k);
    H = [0 0; cumsum(hv(j(1:end-1), :), 1) / fs];
    Mg(j, :) = H + whit(C(j, :) - H, penalty(purs(j), lamOf(cutF), lamOf(cutP)));
end

%% 5. Saccade fits
[s0, s1] = runBounds(sac, ones(n, 1), brk);
nS = numel(s0);
T = table(s0, s1, nan(nS, 1), nan(nS, 1), nan(nS, 1), nan(nS, 1), nan(nS, 1), false(nS, 1), false(nS, 1), false(nS, 1), ...
    false(nS, 1), false(nS, 1), nan(nS, 1), zeros(nS, 1), nan(nS, 1), nan(nS, 1), nan(nS, 1), nan(nS, 1), ...
    'VariableNames', ["iStart" "iEnd" "onsetS" "durS" "ampDeg" "peakVelDegS" "dirDeg" ...
    "fitted" "binocular" "neonGap" "twoLeg" "outAndBack" "returnAmpDeg" "nMerged" ...
    "leg2OnsetS" "leg2DurS" "leg2DirDeg" "leg2PeakVelDegS"]);
sigAxis = noiseDeg / sqrt(2);                     % per-axis sample noise
prof = struct(skew=options.skewProfile, priorSD=options.durationPriorSD, sig=sigAxis);
if ~isfinite(sigAxis), prof.priorSD = 0; end
for k = 1:nS
    u = s0(k); v = s1(k);
    T.binocular(k) = any(srcBino(u:v)); T.neonGap(k) = any(srcNeon(u:v)); T.nMerged(k) = nnz(junc(u:v));
    if u == 1 || v == n || isi(u - 1) == 0 || isi(v + 1) == 0, continue; end
    % head-driven eye motion during the event (integrated hv, zero at the
    % sample before it): the step is fitted to gaze minus this, and added
    % back, so VOR continues through the saccade
    Hs = [0 0; cumsum(hv(u - 1:v, :), 1) / fs];
    if ~options.headInSaccade, Hs(:) = 0; end
    xa = Mg(u - 1, :); xb = Mg(v + 1, :) - Hs(end, :);
    ta = t(u - 1); tb = t(v + 1); tt = t(u:v); Hw = Hs(2:end - 1, :); y = C(u:v, :) - Hw;
    [z1, e1, on1, dur1, pv1] = fitStep(tt, y, xa, xb, ta, tb, prof);
    if isinf(e1), continue; end
    % two legs: turning point at the sample furthest from the segment
    % xa-xb (out-and-back), or at the middle of a merged interval
    dv = segDist(y, xa, xb); [dmax, mFar] = max(dv);
    cand = find(junc(u:v))';
    if dmax > max(options.outAndBackDeg, 0.2 * norm(xb - xa)), cand = [mFar cand]; end %#ok<AGROW>
    cand = reshape(unique(cand(cand >= 2 & cand <= numel(tt) - 1)), 1, []);
    two = false; best = 0.5 * e1;
    for m = cand
        xp = median(y(max(m - 1, 1):min(m + 1, end), :), 1);
        [za, ea, onA, durA, pvA] = fitStep(tt(1:m), y(1:m, :), xa, xp, ta, tt(m), prof);
        [zb, eb, onB, durB, pvB] = fitStep(tt(m:end), y(m:end, :), xp, xb, tt(m), tb, prof);
        e2 = ea + eb - sum((za(end, :) - y(m, :)).^2);
        if isfinite(e2) && e2 < best
            best = e2; two = true; Mg(u:v, :) = [za; zb(2:end, :)] + Hw;
            A = norm(xp - xa); T.onsetS(k) = onA; T.durS(k) = durA; T.ampDeg(k) = A;
            T.peakVelDegS(k) = pvA; T.dirDeg(k) = atan2d(xp(2) - xa(2), xp(1) - xa(1));
            T.twoLeg(k) = true; T.returnAmpDeg(k) = norm(xb - xp);
            T.leg2OnsetS(k) = onB; T.leg2DurS(k) = durB; T.leg2PeakVelDegS(k) = pvB;
            T.leg2DirDeg(k) = atan2d(xb(2) - xp(2), xb(1) - xp(1));
            T.outAndBack(k) = abs(mod(T.leg2DirDeg(k) - T.dirDeg(k) + 180, 360) - 180) > 90;
        end
    end
    if ~two
        A = norm(xb - xa); Mg(u:v, :) = z1 + Hw;
        T.onsetS(k) = on1; T.durS(k) = dur1; T.ampDeg(k) = A; T.peakVelDegS(k) = pv1;
        T.dirDeg(k) = atan2d(xb(2) - xa(2), xb(1) - xa(1));
    end
    T.fitted(k) = true;
end
label(sac) = 3;

%% 6. Gaze through obscured stretches
BF = table('Size', [0 8], 'VariableTypes', ["double" "double" "double" "double" "string" "double" "double" "double"], ...
    'VariableNames', ["iStart" "iEnd" "nObscured" "ampDeg" "step" "onsetS" "durS" "nGazeSamples"]);
if options.fillObscured
    isFit = false(n, 1);
    for k = find(T.fitted)', isFit(T.iStart(k):T.iEnd(k)) = true; end
    modelled = isi > 0 | isFit;
    done = false(n, 1);
    [o0, o1] = runBounds(~valid, ones(n, 1), brk);
    maxFill = options.maxFillS * fs;
    for k = 1:numel(o0)
        a = o0(k); b = o1(k);
        if b - a + 1 > maxFill, continue; end
        u = a; v = b;   % take in unfitted saccade samples on either side
        while u > 1 && sac(u - 1) && ~isFit(u - 1) && ~brk(u), u = u - 1; end
        while v < n && sac(v + 1) && ~isFit(v + 1) && ~brk(v + 1), v = v + 1; end
        if u == 1 || v == n || any(brk(u:v + 1)) || ~modelled(u - 1) || ~modelled(v + 1) || any(done(u:v)), continue; end
        if any(~valid(u:a - 1)) || any(~valid(b + 1:v)), continue; end
        Hs = [0 0; cumsum(hv(u - 1:v, :), 1) / fs];
        if ~options.headInSaccade, Hs(:) = 0; end
        Hw = Hs(2:end - 1, :);
        xa = Mg(u - 1, :); xb = Mg(v + 1, :) - Hs(end, :);
        ta = t(u - 1); tb = t(v + 1); tt = t(u:v);
        obs = valid(u:v); y = C(u:v, :) - Hw;
        A = norm(xb - xa); on = NaN; dur = NaN;
        [p, q] = sacShape(A, options.skewProfile);
        if A < minAmp
            z = xa + (tt - ta) / (tb - ta) .* (xb - xa); kind = "spread";
        else
            kind = "placed";
            if nnz(obs) >= 3
                [~, e, on, dur] = fitStep(tt(obs), y(obs, :), xa, xb, ta, tb, prof);
                if isfinite(e), kind = "fitted"; end
            end
            if kind == "placed"
                dur = min((21 + 2.2 * A) / 1000, 0.8 * (b - a + 1) / fs);
                on = (t(a) + t(b)) / 2 - dur / 2;
            end
            z = xa + sacPos((tt - on) / dur, p, q) .* (xb - xa);
        end
        Mg(u:v, :) = z + Hw;
        label(a:b) = 4; done(u:v) = true;
        BF = [BF; {u, v, b - a + 1, A, kind, on, dur, nnz(obs)}]; %#ok<AGROW>
    end
end

M = struct();
M.gaze = Mg;
M.gazePx = (Mg - D.px(:, 2)') ./ D.px(:, 1)';
M.label = label;
M.hv = hv;
M.saccades = T;
M.blinkFills = BF;
M.vor = vor;
M.cutoffHz = [cutF cutP];
M.cv = struct(gridHz=grid, fixation=cvF, pursuit=cvP, specFixation=specF, specPursuit=specP);
M.eta = struct(left=etaL, right=etaR, cyclopean=etaC);
M.nSpikes = nSpk;
M.spike = spikeMask;
M.nTrimmedSaccades = nTrim;
M.nSmallSaccades = nSmall;
M.nMergedIntervals = nMerged;
M.noiseDeg = noiseDeg;
M.minSaccadeDegUsed = minAmp;
M.worldSpeedDegS = vecnorm(vW, 2, 2);
M.fractions = struct(fixation=mean(label == 1), pursuit=mean(label == 2), ...
    saccade=mean(label == 3), blinkFill=mean(label == 4), other=mean(label == 0));
M.options = options;
end

%% helpers
function id = runIds(mask, key, brk)
% consecutive samples with mask true, the same key and no break share an id
mask = mask(:); key = key(:);
same = [false; mask(2:end) & mask(1:end-1) & key(2:end) == key(1:end-1) & ~brk(2:end)];
start = mask & ~same;
id = cumsum(start); id(~mask) = 0;
end

function [s0, s1] = runBounds(mask, key, brk)
id = runIds(mask, key, brk);
s0 = find(id > 0 & [true; id(2:end) ~= id(1:end-1)]);
s1 = find(id > 0 & [id(1:end-1) ~= id(2:end); true]);
end

function v = ekVel(x, fs)
v = nan(size(x));
v(3:end-2, :) = (x(5:end, :) + x(4:end-1, :) - x(2:end-3, :) - x(1:end-4, :)) * fs / 6;
end

function s = ekSigma(v)
v = v(all(isfinite(v), 2), :);
s = sqrt(median(v.^2) - median(v).^2);
end

function ev = events(v, eta, valid, minN)
sup = (v(:, 1) / eta(1)).^2 + (v(:, 2) / eta(2)).^2 > 1;
sup(~isfinite(sup)) = false; sup = sup & valid;
d = diff([false; sup; false]); a = find(d == 1); b = find(d == -1) - 1;
k = b - a + 1 >= minN;
ev = [a(k) b(k)];
end

function [X, nSpk, spk] = despike(X, ok, K, maxN)
% replace short out-and-back runs (<= maxN samples) that stand more than K
% robust SDs from a 5-sample running median; spk marks the replaced samples
m = movmedian(X, 5, 1, "omitnan");
r = X - m;
% sample noise from successive differences (the median residual is often
% exactly zero, so it cannot set the scale)
dX = diff(X); okd = ok(2:end) & ok(1:end-1) & all(isfinite(dX), 2);
s = 1.4826 * median(abs(dX(okd, :)), 1) / sqrt(2);
out = (r(:, 1) / s(1)).^2 + (r(:, 2) / s(2)).^2 > K^2;
out(~isfinite(out)) = false;
d = diff([false; out; false]); a = find(d == 1); b = find(d == -1) - 1;
keep = b - a + 1 <= maxN; a = a(keep); b = b(keep);
spk = false(size(X, 1), 1);
for k = 1:numel(a), X(a(k):b(k), :) = m(a(k):b(k), :); spk(a(k):b(k)) = true; end
nSpk = numel(a);
end

function [z, bestE, bOn, bDur, pv] = fitStep(tt, y, xa, xb, ta, tb, prof)
% saccade step from xa (at or before ta) to xb (by tb), fitted to the
% samples y at times tt. Shape: prof.skew false gives minimum jerk;
% true gives a velocity profile whose peak comes earlier as the amplitude
% grows (sacShape). Onset searched in 1 ms steps, duration over 0.5-2x the
% main sequence (21 + 2.2*A ms); with prof.priorSD > 0 the choice
% minimizes squared error / (2 sig^2) + log(dur / main sequence)^2 /
% (2 priorSD^2) (Gaussian sample noise of SD prof.sig per axis, lognormal
% duration prior). bestE is the squared error of the chosen fit; pv its
% peak speed.
A = norm(xb - xa);
Dms = (21 + 2.2 * A) / 1000;
[p, q] = sacShape(A, prof.skew);
durs = linspace(max(0.008, 0.5 * Dms), min(2 * Dms, tb - ta), 15);
bestJ = Inf; bestE = Inf; bOn = NaN; bDur = NaN; z = []; pv = NaN;
for dur = durs
    pri = 0;
    if prof.priorSD > 0, pri = log(dur / Dms)^2 / (2 * prof.priorSD^2); end
    for on = ta:0.001:(tb - dur)
        e = sum((y - (xa + sacPos((tt - on) / dur, p, q) .* (xb - xa))).^2, "all");
        J = e;
        if prof.priorSD > 0, J = e / (2 * prof.sig^2) + pri; end
        if J < bestJ, bestJ = J; bestE = e; bOn = on; bDur = dur; end
    end
end
if isfinite(bestE)
    z = xa + sacPos((tt - bOn) / bDur, p, q) .* (xb - xa);
    f = (p - 1) / (p + q - 2);
    pv = A / bDur * f^(p - 1) * (1 - f)^(q - 1) / beta(p, q);
end
end

function [p, q] = sacShape(A, skew)
% Beta-function position profile betainc(u, p, q) with p + q = 6. p = q = 3
% is minimum jerk (peak velocity at mid-saccade). With skew, the peak comes
% at fraction f of the duration: 0.5 up to 5 deg, falling linearly to 0.3
% at 40 deg (acceleration about constant while deceleration lengthens with
% amplitude; Van Opstal & Van Gisbergen 1987, Collewijn et al. 1988).
f = 0.5;
if skew, f = min(0.5, max(0.3, 0.5 - 0.2 * (A - 5) / 35)); end
p = 1 + 4 * f; q = 6 - p;
end

function s = sacPos(u, p, q)
s = betainc(min(max(u, 0), 1), p, q);
end

function d = segDist(y, a, b)
% distance of each row of y from the segment a-b
ab = b - a; L2 = sum(ab.^2);
if L2 == 0, d = vecnorm(y - a, 2, 2); return; end
u = min(max(((y - a) * ab') / L2, 0), 1);
d = vecnorm(y - (a + u .* ab), 2, 2);
end


function lam = penalty(isPursuit, lamF, lamP)
m = numel(isPursuit);
if m < 3, lam = lamF; return; end
lam = repmat(lamF, m - 2, 1);
lam(isPursuit(2:end-1)) = lamP;
end

function z = whit(y, lam)
% Whittaker smoother: minimize |w.*(y - z)|^2 + sum(lam .* (diff(z, 2)).^2)
n = size(y, 1); w = all(isfinite(y), 2);
if nnz(w) < 4, z = repmat(mean(y(w, :), 1), n, 1); return; end
y(~w, :) = 0;
Dm = diff(speye(n), 2);
P = Dm' * spdiags(lam(:) .* ones(n - 2, 1), 0, n - 2, n - 2) * Dm;
z = (spdiags(double(w), 0, n, n) + P) \ (double(w) .* y);
end

function [mse, spec] = expectedError(D, hv, i0, i1, mask, gridHz, fs, nSeg)
% Expected squared error of the Whittaker smoother at each cutoff, from
% spectra of the gaze minus its head-driven part, in segments of nSeg
% samples (0.32 s for fixations, 0.16 s for pursuit) that lie wholly in mask: signal S = the part the two eyes share (real part of the
% left-right cross-spectrum), noise N = the cyclopean spectrum minus S.
% Error(fc) = sum over f of (1 - Hf)^2 S + Hf^2 N, Hf the smoother's gain.
% Noise the two eyes share counts as signal, so this errs toward less
% smoothing.
hop = nSeg / 2; w = hann(nSeg, "periodic");
nF = nSeg / 2; PC = zeros(nF, 1); PX = zeros(nF, 1); cnt = 0;
for k = 1:numel(i0)
    for s = i0(k):hop:i1(k) - nSeg + 1
        j = s:s + nSeg - 1;
        if ~all(mask(j)), continue; end
        L = D.L(j, :); R = D.R(j, :); C = D.C(j, :);
        if ~all(isfinite([L R C]), "all"), continue; end
        H = [0 0; cumsum(hv(j(1:end-1), :), 1) / fs];
        fL = fft(w .* detrend(L - H)); fR = fft(w .* detrend(R - H)); fC = fft(w .* detrend(C - H));
        PC = PC + sum(abs(fC(2:nF+1, :)).^2, 2);
        PX = PX + sum(real(fL(2:nF+1, :) .* conj(fR(2:nF+1, :))), 2);
        cnt = cnt + 1;
    end
end
f = (1:nF)' * fs / nSeg;
S = max(PX, 0); N = max(PC - S, 0);
mse = nan(size(gridHz));
if cnt < 10, spec = struct(f=f, S=S, N=N, n=cnt); return; end
for g = 1:numel(gridHz)
    lam = (fs / (2 * pi * gridHz(g)))^4;
    Hf = 1 ./ (1 + lam * (2 * sin(pi * f / fs)).^4);
    mse(g) = sum((1 - Hf).^2 .* S + Hf.^2 .* N) / cnt;
end
spec = struct(f=f, S=S / cnt, N=N / cnt, n=cnt);
end
