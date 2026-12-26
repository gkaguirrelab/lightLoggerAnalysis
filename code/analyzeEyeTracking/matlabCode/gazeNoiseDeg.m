function [sigma, sigmaAxes] = gazeNoiseDeg(D, options)
%gazeNoiseDeg  Gaze noise of one recording, in degrees.
%   sigma = gazeNoiseDeg(D) takes model inputs (built by processEyeData)
%   and returns the size of the cyclopean gaze
%   noise within Neon fixations: the robust SD of gaze minus its running
%   mean over windowS, using only windows that lie wholly inside one
%   fixation and contain no obscured sample. sigma combines both axes
%   (sqrt(az^2 + el^2)); sigmaAxes gives [az el].
%
%   The running mean keeps slow movement (drift, VOR within the window), so
%   sigma measures the noise on the time scale of a small saccade
%   (tens of ms), which is what makes noise pass for a saccade.
%
%   Options:
%     windowS   running-mean window (default 0.1 s)
%
%   See also fitEyeMovementModel, processEyeData.

arguments
    D (1,1) struct
    options.windowS (1,1) double = 0.1
end
C = D.C; n = size(C, 1);
w = max(3, 2 * floor(options.windowS * D.fs / 2) + 1);
h = (w - 1) / 2;
ok = isfinite(D.fid) & ~D.obscured & all(isfinite(C), 2);
brk = [true; diff(D.t) > 1.5 / D.fs];
% run id: same fixation, contiguous, no break
same = [false; ok(2:end) & ok(1:end-1) & D.fid(2:end) == D.fid(1:end-1) & ~brk(2:end)];
id = cumsum(ok & ~same); id(~ok) = 0;
R = nan(n, 2);
m = movmean(C, w, 1);
for k = h + 1:n - h
    if id(k) > 0 && id(k - h) == id(k) && id(k + h) == id(k)
        R(k, :) = C(k, :) - m(k, :);
    end
end
R = R(all(isfinite(R), 2), :);
if size(R, 1) < 200
    sigmaAxes = [NaN NaN];
else
    sigmaAxes = 1.4826 * median(abs(R - median(R, 1)), 1);
end
sigma = norm(sigmaAxes);
end
