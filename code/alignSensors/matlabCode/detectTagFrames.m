function tagFrames = detectTagFrames(sceneVideo, sceneNs, options)
% Find the scene frames that show the AprilTag during a recording's opening hold
%
% Syntax:
%   tagFrames = detectTagFrames(sceneVideo, sceneNs)
%   tagFrames = detectTagFrames(..., 'searchS', s, 'tagSizePath', p)
%
% Description:
%   Every recording opens with an experimenter holding the study's AprilTag
%   (derived/aprilTagSize.mat) at a measured distance while the participant
%   looks at it. mapGazeToWorldCamera uses these frames to calibrate the
%   participant's vergence within the recording.
%
%   The tag (tag36h11) is searched for in every 10th scene frame within the
%   first searchS seconds of the scene video. The hold is the span of those
%   detections, padded by 1 s, and is then searched frame by frame. Only
%   the Neon scene camera is used.
%
%   This is the MATLAB version of detect_tag_frames in
%   code/alignSensors/pythonCode/rig_gaze_mapping.py. The detectors differ
%   (readAprilTag here, OpenCV there), so the two find close but not
%   identical corners.
%
% Inputs:
%   sceneVideo            - String path to the Neon scene video (read
%                           sequentially with VideoReader), or a function
%                           handle that returns frame k (one-based) as an
%                           RGB or gray image.
%   sceneNs               - Vector. Neon timestamps (ns) of the scene
%                           frames, from world_timestamps.csv.
%
% Optional key/value pairs:
%   searchS               - Scalar. Seconds searched from the start of the
%                           scene video. Default 300.
%   tagSizePath           - Char/string. Default derived/aprilTagSize.mat
%                           (for the tag's ID).
%
% Outputs:
%   tagFrames             - Struct: ns (n x 1 int64), corners (n x 4 x 2,
%                           zero-based scene pixels, as Neon's gaze) and
%                           status ("detected" or "tag not detected in
%                           scene video").
%
% Examples:
%{
    T = readtable('world_timestamps.csv', 'VariableNamingRule', 'preserve');
    tagFrames = detectTagFrames("scene.mp4", int64(T.("timestamp [ns]")));
%}

arguments
    sceneVideo
    sceneNs {mustBeVector}
    options.searchS (1,1) double {mustBePositive} = 300
    options.tagSizePath (1,1) string = ""
end

if options.tagSizePath == ""
    options.tagSizePath = fullfile(string(tbLocateProjectSilent('lightLoggerAnalysis')), ...
        "derived", "aprilTagSize.mat");
end
tagSpec = load(options.tagSizePath, 'tagId');
coarseStep = 10;
sceneNs = int64(sceneNs(:));

window = find(sceneNs <= sceneNs(1) + int64(options.searchS * 1e9));
coarse = visitFrames(sceneVideo, window(1:coarseStep:end), tagSpec.tagId);
found = window(1:coarseStep:end);
found = found(~cellfun(@isempty, coarse));
if isempty(found)
    tagFrames = struct('ns', zeros(0, 1, 'int64'), 'corners', zeros(0, 4, 2), ...
        'status', "tag not detected in scene video");
    return
end
t0 = sceneNs(min(found)) - int64(1e9);
t1 = sceneNs(max(found)) + int64(1e9);
hold = find(sceneNs >= t0 & sceneNs <= t1);
corners = visitFrames(sceneVideo, hold, tagSpec.tagId);
hit = ~cellfun(@isempty, corners);
C = cat(3, corners{hit});                      % 4 x 2 x n
tagFrames = struct('ns', sceneNs(hold(hit)), ...
    'corners', permute(C, [3 1 2]) - 1, ...    % n x 4 x 2, zero-based
    'status', "detected");
end


function corners = visitFrames(sceneVideo, idx, tagId)
% Tag corners (MATLAB image coordinates) in each frame idx (ascending), or [].
corners = cell(numel(idx), 1);
if isa(sceneVideo, 'function_handle')
    for j = 1:numel(idx)
        corners{j} = findTag(sceneVideo(idx(j)), tagId);
    end
    return
end
% Read sequentially, without seeking, so frame numbers match the timestamps.
reader = VideoReader(sceneVideo);
k = 0; j = 1;
while j <= numel(idx) && hasFrame(reader)
    frame = readFrame(reader);
    k = k + 1;
    if k == idx(j)
        corners{j} = findTag(frame, tagId);
        j = j + 1;
    end
end
end


function c = findTag(I, tagId)
if size(I, 3) == 3
    I = im2gray(I);
end
[ids, loc] = readAprilTag(I, "tag36h11");
c = [];
j = find(ids == tagId, 1);
if ~isempty(j)
    c = double(loc(:, :, j));
end
end
