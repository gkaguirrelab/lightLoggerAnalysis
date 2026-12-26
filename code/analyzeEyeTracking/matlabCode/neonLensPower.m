function powerD = neonLensPower(subject, options)
%neonLensPower  Neon spectacle-lens power [left right] of a participant.
%   powerD = neonLensPower(subject) returns the power in dioptres of the
%   prescription lenses the participant wore in the Neon frame, [left
%   right], from derived/neonLensPower.mat (written by
%   defineNeonLensPower.m). [NaN NaN] for no spectacle lens (contact
%   lenses or none), which processEyeData treats as no correction. An
%   unknown participant is an error.
%
%   Example:
%     E = processEyeData(neonDir, "walkOutdoor", lensPowerD=neonLensPower("FLIC_0051"));
%
%   See also processEyeData, defineNeonLensPower.

arguments
    subject (1,1) string
    options.file (1,1) string = ""
end
persistent cache cacheFile
if options.file == ""
    root = fileparts(fileparts(fileparts(fileparts(mfilename("fullpath")))));
    options.file = fullfile(root, "derived", "neonLensPower.mat");
end
if isempty(cache) || cacheFile ~= options.file
    S = load(options.file, "neonLensPower");
    cache = S.neonLensPower;
    cacheFile = options.file;
end
k = find(strcmp(cache.subject, subject), 1);
assert(~isempty(k), "neonLensPower:subject", "%s is not in %s.", subject, options.file);
powerD = [cache.leftD(k) cache.rightD(k)];
end
