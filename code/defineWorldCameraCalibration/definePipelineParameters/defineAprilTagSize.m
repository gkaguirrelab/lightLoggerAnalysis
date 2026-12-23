function tag = defineAprilTagSize(options)
% DEFINEAPRILTAGSIZE Record the size of the AprilTag shown at the start of
% every recording, and save it to derived/aprilTagSize.mat.
%
%   tag = defineAprilTagSize() saves the physical size of the AprilTag that
%   an experimenter holds at the end of a tape measure at the start of each
%   recording. The tag is a near target of known size seen by both the Neon
%   scene camera and the world camera. Its angular size in an image gives
%   its distance (side / angle), so the tag hold measures the parallax
%   between the two cameras at a known depth.
%
% Source:
%   data/aprilTagSpecs/apriltags-a4.pdf is the FIRST Tech Challenge
%   CENTERSTAGE AprilTag set (version 1, 9 Sep 2023, A4). The tag used is
%   family tag36h11, ID 10, the "large" tag on the Blue Alliance audience
%   wall target page: "Large AprilTag ID: 10, Printed Size: 5 inches
%   (127 mm)". The printed size is the side of the tag's black square (not
%   the dotted outline, not the paper), which is also what an AprilTag
%   detector returns as the tag's corners. The tag is printed at 100%
%   (AprilTagInstructions.docx). The other side of the board carries the
%   fixation mark (BestFixationMark.png, printed at 250%).
%
% Optional key/value pairs:
%   outputPath - Where to save (default derived/aprilTagSize.mat).
%   save       - Logical. Default true.
%
% Outputs:
%   tag        - Struct of the saved variables. The file also holds a
%                top-level README.
%
% Examples:
%{
    tag = defineAprilTagSize();
%}

arguments
    options.outputPath (1,1) string = ""
    options.save (1,1) logical = true
end

projectRoot = string(tbLocateProjectSilent('lightLoggerAnalysis'));
if options.outputPath == ""
    options.outputPath = fullfile(projectRoot, "derived", "aprilTagSize.mat");
end

tag.tagFamily = 'tag36h11';
tag.tagId = 10;
tag.tagSizeMm = 127.0;
tag.tagSizeSource = ['data/aprilTagSpecs/apriltags-a4.pdf (FTC CENTERSTAGE ' ...
    'AprilTags, version 1, 9 Sep 2023): "Large AprilTag ID: 10, Printed ' ...
    'Size: 5 inches (127 mm)", the side of the black square, printed at 100%.'];

if options.save
    README = sprintf([ ...
        'Created by defineAprilTagSize.m.\n' ...
        'The AprilTag held at the end of a tape measure at the start of every recording.\n' ...
        'tagFamily: AprilTag family (%s).\n' ...
        'tagId: tag ID (%d).\n' ...
        'tagSizeMm: side of the tag''s black square, mm (%.1f). This is the square an\n' ...
        '  AprilTag detector returns as the tag corners. Distance = side / angular size.\n' ...
        'tagSizeSource: where the size comes from.\n'], ...
        tag.tagFamily, tag.tagId, tag.tagSizeMm);
    saveWithReadme(options.outputPath, README, tag);
end
end


function saveWithReadme(outputPath, README, tag)
% Save the variables and a top-level README, writing to a temporary file
% first so an interrupted save leaves any existing file intact.
outputFolder = fileparts(outputPath);
if ~isfolder(outputFolder)
    mkdir(outputFolder);
end
tagFamily = tag.tagFamily;
tagId = tag.tagId;
tagSizeMm = tag.tagSizeMm;
tagSizeSource = tag.tagSizeSource;
temporaryPath = string(tempname(outputFolder)) + ".mat";
cleanup = onCleanup(@() deleteIfPresent(temporaryPath));
save(temporaryPath, "README", "tagFamily", "tagId", "tagSizeMm", "tagSizeSource");
movefile(temporaryPath, outputPath, "f");
end


function deleteIfPresent(path)
if isfile(path)
    delete(path);
end
end
