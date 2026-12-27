function [y, info] = cleanGazeTrace(x, fixationId, fs, options)
%cleanGazeTrace  Remove tracker noise within fixations, keep saccades.
%   [y, info] = cleanGazeTrace(x, fixationId, fs) returns the gaze trace x
%   (nSamples x nAxes, any units, sampled at fs Hz) with tracker noise
%   removed inside fixations. Within each fixation (a run of samples with
%   the same positive fixationId and finite gaze) the trace is low-passed
%   with a zero-phase Butterworth filter at cutoffHz; samples outside
%   fixations (saccades, blinks, unlabelled) are returned unchanged. The
%   filter never runs across a fixation boundary, so saccades keep their
%   timing and size.
%
%   Rationale (visualDietAnalysis README 2e): within fixations, Neon's gaze above 10 Hz is
%   noise that is independent between the eyes (left-right and
%   within-fixation estimates agree), so removing it there loses no real
%   movement; slower real movement within a fixation (drift, the VOR
%   during walking) passes the filter.
%
%   Each fixation is extended at both ends by a straight line fitted to its
%   first and last edgeFitS seconds before filtering, so the result is not
%   tied to the noisy end samples (as filtfilt's own reflection would be).
%   Fixations shorter than minFilterS are replaced by a straight-line fit
%   (too short to filter). Runs are also broken at sampling gaps longer
%   than 1.5 sample periods (pass timeS).
%
%   Pass obscured samples with fixationId NaN: the cleaned eye data
%   already interpolate gaze across them.
%
%   Options:
%     cutoffHz    low-pass cutoff within fixations (default 10)
%     order       Butterworth order; applied forwards and backwards, so
%                 the effective order is doubled (default 2)
%     minFilterS  shortest fixation that is filtered (default 0.06)
%     timeS       sample times, to break runs at gaps (default: regular)
%     edgeFitS    length of the end-line fits, s (default 0.04)
%
%   info: inFixation (logical per sample), fractionCleaned, nFixations,
%   nLineFit.
%
%   See also fitEyeMovementModel.

arguments
    x (:,:) double
    fixationId (:,1) double
    fs (1,1) double {mustBePositive}
    options.cutoffHz (1,1) double {mustBePositive} = 10
    options.order (1,1) double {mustBeInteger, mustBePositive} = 2
    options.minFilterS (1,1) double {mustBePositive} = 0.06
    options.timeS (:,1) double = []
    options.edgeFitS (1,1) double {mustBePositive} = 0.04
end
assert(size(x, 1) == numel(fixationId), "x and fixationId must have one row per sample.");

[b, a] = butter(options.order, options.cutoffHz / (fs / 2));
nMinFilt = max(round(options.minFilterS * fs), 3 * (numel(a) - 1) + 1);
nPad = round(3 * fs / options.cutoffHz);           % padding beyond each end
nFitEdge = max(round(options.edgeFitS * fs), 3);   % samples in the edge line fits

id = fixationId;
id(~isfinite(id)) = 0;
id(any(~isfinite(x), 2)) = 0;
brk = false(size(id));
if ~isempty(options.timeS)
    brk(2:end) = diff(options.timeS) > 1.5 / fs;
end

y = x;
inFix = false(size(id));
nFix = 0; nLine = 0;
i = 1; n = numel(id);
while i <= n
    if id(i) <= 0, i = i + 1; continue; end
    j = i;
    while j < n && id(j+1) == id(i) && ~brk(j+1), j = j + 1; end
    idx = (i:j)';
    if numel(idx) >= nMinFilt
        y(idx, :) = filtPadded(b, a, x(idx, :), nPad, nFitEdge);
    elseif numel(idx) >= 2
        P = [idx - idx(1), ones(numel(idx), 1)];
        y(idx, :) = P * (P \ x(idx, :));
        nLine = nLine + 1;
    end
    inFix(idx) = true;
    nFix = nFix + 1;
    i = j + 1;
end

info = struct(inFixation=inFix, fractionCleaned=mean(inFix), nFixations=nFix, ...
    nLineFit=nLine, options=options);
end

function y = filtPadded(b, a, x, nPad, nFit)
% Zero-phase filter of one fixation. Each end is extended by a straight
% line fitted to its first or last nFit samples, so the output is not tied
% to the (noisy) end samples, as plain filtfilt's odd reflection would be.
n = size(x, 1);
k = min(nFit, n);
P = [(0:k-1)', ones(k, 1)];
c0 = P \ x(1:k, :);  c1 = P \ x(n-k+1:n, :);
pre = [(-nPad:-1)', ones(nPad, 1)] * c0;
post = [(k:k+nPad-1)', ones(nPad, 1)] * c1;
z = filtfilt(b, a, [pre; x; post]);
y = z(nPad + (1:n), :);
end
