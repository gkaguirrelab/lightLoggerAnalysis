function P = eyeModelParameters(activity, options)
%eyeModelParameters  Eye-movement model settings for an activity.
%   P = eyeModelParameters(activity) returns the fitEyeMovementModel
%   settings for one of the scripted activities (walkOutdoor, walkIndoor,
%   walkBiopond, read, chat, sitBiopond, dark), read from
%   derived/eyeModelParameters.mat. That file is written by
%   defineEyeModelParameters.m, whose header says how each value was set;
%   eyeMovementModel.eye_model_parameters (Python) reads the same file.
%
%   eyeModelParameters("", part="mask") returns the obscured-mask settings
%   (blinkPadS, apertureMm, minClosedS) and part="lensDistanceM" the
%   spectacle-lens distance, both used by processEyeData.
%
%   Fields of P (see fitEyeMovementModel and defineEyeModelParameters):
%   class, lambda, minSaccadeS, maxNeonGapS, padSamples, maxExtendS,
%   maxSaccadeS, minIntervalS, headInSaccade, skewProfile,
%   durationPriorSD, minSaccadeDeg, minSaccadeNoiseK, spikeK,
%   maxSpikeSamples, outAndBackDeg, pursuitDegS, minPursuitS, classifyHz,
%   maxVorLagS, cutoffMethod, cutoffHz, fillObscured, maxFillS, preBlinkS.
%
%   Options:
%     part   "activity" (default), "mask" or "lensDistanceM"
%     file   the derived file (default
%            <lightLoggerAnalysis>/derived/eyeModelParameters.mat)
%
%   See also defineEyeModelParameters, fitEyeMovementModel, processEyeData.

arguments
    activity (1,1) string
    options.part (1,1) string {mustBeMember(options.part, ["activity" "mask" "lensDistanceM"])} = "activity"
    options.file (1,1) string = ""
end
persistent cache cacheFile
if options.file == ""
    % this file is in <root>/code/analyzeEyeTracking/matlabCode
    root = fileparts(fileparts(fileparts(fileparts(mfilename("fullpath")))));
    options.file = fullfile(root, "derived", "eyeModelParameters.mat");
end
if isempty(cache) || cacheFile ~= options.file
    assert(isfile(options.file), "eyeModelParameters:noFile", ...
        "%s not found; run defineEyeModelParameters.", options.file);
    S = load(options.file, "eyeModelParameters");
    cache = S.eyeModelParameters;
    cacheFile = options.file;
end
switch options.part
    case "mask"
        P = cache.mask;
    case "lensDistanceM"
        P = cache.lensDistanceM;
    otherwise
        if ~isfield(cache.activity, activity)
            error("eyeModelParameters:activity", "Unknown activity %s.", activity);
        end
        P = cache.activity.(activity);
        P.class = string(P.class);
        P.cutoffMethod = string(P.cutoffMethod);
end
end
