function prior = defineVergenceBiasPrior(options)
% DEFINEVERGENCEBIASPRIOR Measure each recording's vergence bias at its
% AprilTag hold, and save the population's value to
% derived/vergenceBiasPrior.mat.
%
%   prior = defineVergenceBiasPrior() measures, for each recording, the
%   participant's vergence at infinity (the vergence bias), calibrated
%   within that recording at its opening AprilTag hold (detectTagFrames,
%   then mapGazeToWorldCamera with fixationsOnly): the tag's angular size
%   gives its distance while the eyes are on it. The population's bias is
%   the median over participants of each participant's median bias, so a
%   participant with more recordings does not count more.
%
%   The map_gaze_to_world pipeline stage uses this value only as a
%   fallback, for a recording whose own tag hold is missing or unusable,
%   capped so that the recording's farthest fixations (5th percentile) are
%   no farther than infinity. It does not depend on the activity, so it
%   applies to activities not yet measured. Rerun as recordings arrive.
%
%   Reads each intermediate.hdf5 read-only (Neon scene video and its
%   timestamps, gaze and 3D eye states). A recording without a usable tag
%   hold is kept with a status saying why, and does not enter the median.
%
%   rig_gaze_mapping.measure_tag_vergence is the Python version of the
%   per-recording step (OpenCV detector, so close to but not identical with
%   this one); rig_gaze_mapping.load_vergence_bias_prior reads this file.
%
% Optional key/value pairs:
%   recordingFiles   - String array of intermediate HDF5 files. Default:
%                      every intermediate.hdf5 of the activities under the
%                      study's data folder.
%   activities       - Activities searched by default. Default all seven.
%   tagSizePath      - Default derived/aprilTagSize.mat.
%   cameraAnglesPath - Default derived/cameraToVisualAngles.mat.
%   outputPath       - Where to save (default derived/vergenceBiasPrior.mat).
%   save             - Logical. Default true.
%
% Outputs:
%   prior            - Struct with the saved variables:
%                      populationVergenceBiasDeg, nParticipants,
%                      nRecordings, recordings.
%
% Examples:
%{
    prior = defineVergenceBiasPrior();
%}
%
% See also: detectTagFrames, mapGazeToWorldCamera, defineAprilTagSize

arguments
    options.recordingFiles string = string.empty
    options.activities string = ["chat", "dark", "read", "sitBiopond", ...
        "walkBiopond", "walkIndoor", "walkOutdoor"]
    options.tagSizePath (1,1) string = ""
    options.cameraAnglesPath (1,1) string = ""
    options.outputPath (1,1) string = ""
    options.save (1,1) logical = true
end

projectRoot = string(tbLocateProjectSilent('lightLoggerAnalysis'));
if options.tagSizePath == ""
    options.tagSizePath = fullfile(projectRoot, "derived", "aprilTagSize.mat");
end
if options.cameraAnglesPath == ""
    options.cameraAnglesPath = fullfile(projectRoot, "derived", "cameraToVisualAngles.mat");
end
if options.outputPath == ""
    options.outputPath = fullfile(projectRoot, "derived", "vergenceBiasPrior.mat");
end
if isempty(options.recordingFiles)
    options.recordingFiles = findRecordings(options.activities);
end

recordings = struct('file', {}, 'subject', {}, 'activity', {}, 'status', {}, ...
    'vergenceBiasDeg', {}, 'tagFramesUsed', {}, 'tagDistanceM', {});
for k = 1:numel(options.recordingFiles)
    r = measureRecording(options.recordingFiles(k), options.tagSizePath, options.cameraAnglesPath);
    recordings(end + 1) = r; %#ok<AGROW>
    fprintf('%s %s: %s (%d tag frames, vergence bias %.2f deg)\n', r.subject, r.activity, ...
        r.status, r.tagFramesUsed, r.vergenceBiasDeg);
end

measured = strcmp({recordings.status}, 'measured');
if ~any(measured)
    error('defineVergenceBiasPrior:noTagHold', ...
        'No recording among %d has a usable AprilTag hold', numel(recordings));
end
bias = [recordings(measured).vergenceBiasDeg];
subjects = {recordings(measured).subject};
participants = unique(subjects);
participantBias = zeros(1, numel(participants));
for p = 1:numel(participants)
    participantBias(p) = median(bias(strcmp(subjects, participants{p})));
end
prior = struct('populationVergenceBiasDeg', median(participantBias), ...
    'nParticipants', numel(participants), 'nRecordings', sum(measured), ...
    'recordings', recordings);

if options.save
    README = sprintf([ ...
        'Created by defineVergenceBiasPrior.m.\n' ...
        'The population''s vergence bias (the vergence of the eyes'' optical axes at\n' ...
        'infinity), from each recording''s own opening AprilTag hold. The\n' ...
        'map_gaze_to_world stage uses it only when a recording''s own tag hold is\n' ...
        'missing or unusable, capped so the recording''s 5th-percentile fixation is no\n' ...
        'farther than infinity.\n' ...
        'populationVergenceBiasDeg: median over participants of each participant''s\n' ...
        '  median bias (deg).\n' ...
        'nParticipants, nRecordings: how many entered it.\n' ...
        'recordings: one element per recording read (file, subject, activity, status,\n' ...
        '  vergenceBiasDeg, tagFramesUsed, tagDistanceM). status is "measured", or why\n' ...
        '  the recording has no measurement.\n' ...
        'dateGenerated: when the measurements were made.\n']);
    saveWithReadme(options.outputPath, README, prior);
    fprintf("Saved %s\n", options.outputPath);
end
end


function files = findRecordings(activities)
root = fullfile(string(getpref('lightLoggerAnalysis', 'dropboxBaseDir')), ...
    "FLIC_data", "lightLogger", "scriptedIndoorOutdoor_2026_photophobia");
files = string.empty(0, 1);
for a = activities(:)'
    d = dir(fullfile(root, "FLIC_*", a, "*", "intermediate.hdf5"));
    d = d([d.bytes] > 0);
    files = [files; string(fullfile({d.folder}, {d.name}))']; %#ok<AGROW>
end
files = sort(files);
end


function r = measureRecording(file, tagSizePath, cameraAnglesPath)
% One recording's vergence bias from its own tag hold.
parts = split(string(file), filesep);
r = struct('file', char(file), 'subject', char(parts(end - 3)), ...
    'activity', char(parts(end - 2)), 'status', 'measured', 'vergenceBiasDeg', NaN, ...
    'tagFramesUsed', 0, 'tagDistanceM', NaN);
try
    completed = h5readatt(file, '/', 'completed');
    if ~(isequal(completed, 1) || isequal(completed, true) || strcmpi(string(completed), "TRUE"))
        r.status = 'file not marked completed';
        return
    end
    sInfo = h5info(file, '/Neon/sceneVideo/frames');
catch
    r.status = 'no scene video in file';
    return
end
sSize = sInfo.Dataspace.Size;              % [3 width height n]
sceneFrame = @(k) permute(h5read(file, '/Neon/sceneVideo/frames', [1 1 1 k], [sSize(1:3) 1]), [3 2 1]);
tagFrames = detectTagFrames(sceneFrame, h5read(file, '/Neon/sceneVideo/timestampNs'), ...
    'tagSizePath', tagSizePath);

gazeFields = {'timestampNs', 'gazeXPx', 'gazeYPx', 'gazeMonoLeftXPx', 'gazeMonoLeftYPx', ...
    'gazeMonoRightXPx', 'gazeMonoRightYPx', 'worn', 'fixationId', 'blinkId', ...
    'azimuthDeg', 'elevationDeg'};
eyeFields = {'timestampNs', 'eyeballCenterLeftXMm', 'eyeballCenterLeftYMm', 'eyeballCenterLeftZMm', ...
    'eyeballCenterRightXMm', 'eyeballCenterRightYMm', 'eyeballCenterRightZMm', ...
    'opticalAxisLeftX', 'opticalAxisLeftY', 'opticalAxisLeftZ', ...
    'opticalAxisRightX', 'opticalAxisRightY', 'opticalAxisRightZ'};
gaze = fieldsToTable(h5read(file, '/Neon/eyeData/raw/gaze/data'), gazeFields);
eye = fieldsToTable(h5read(file, '/Neon/eyeData/raw/3dEyeStates/data'), eyeFields);
noMapper = table(zeros(0, 1, 'int64'), zeros(0, 1), zeros(0, 1), ...
    'VariableNames', {'timestampNs', 'gazeXPx', 'gazeYPx'});
[~, m] = mapGazeToWorldCamera(gaze, eye, noMapper, 'fixationsOnly', true, ...
    'tagFrames', tagFrames, 'tagSizePath', tagSizePath, 'cameraAnglesPath', cameraAnglesPath);
r.status = char(m.tagStatus);
r.vergenceBiasDeg = m.vergenceBiasDeg;
r.tagFramesUsed = m.tagFramesUsed;
r.tagDistanceM = m.tagDistanceM;
end


function T = fieldsToTable(s, fields)
T = table();
for k = 1:numel(fields)
    T.(fields{k}) = double(s.(fields{k})(:));
end
T.timestampNs = int64(s.timestampNs(:));
end


function saveWithReadme(outputPath, README, prior)
% Save the variables and a top-level README, writing to a temporary file
% first so an interrupted save leaves any existing file intact.
outputFolder = fileparts(outputPath);
if ~isfolder(outputFolder)
    mkdir(outputFolder);
end
populationVergenceBiasDeg = prior.populationVergenceBiasDeg;
nParticipants = prior.nParticipants;
nRecordings = prior.nRecordings;
recordings = prior.recordings;
dateGenerated = char(datetime('now', 'Format', 'yyyy-MM-dd'));
temporaryPath = string(tempname(outputFolder)) + ".mat";
cleanup = onCleanup(@() deleteIfPresent(temporaryPath));
save(temporaryPath, "README", "populationVergenceBiasDeg", "nParticipants", "nRecordings", ...
    "recordings", "dateGenerated");
movefile(temporaryPath, outputPath, "f");
end


function deleteIfPresent(path)
if isfile(path)
    delete(path);
end
end
