function neonLensPower = defineNeonLensPower(options)
% Write the spectacle lenses each participant wore in the Neon frame.
%
% Syntax:
%   neonLensPower = defineNeonLensPower()
%   neonLensPower = defineNeonLensPower(Name=Value)
%
% Description:
%   Reads data/neonLenses/lensesWornInRecording.csv and saves
%   derived/neonLensPower.mat. The eye processing (processEyeData.m,
%   eyeDataProcessing.py) takes each participant's lens power from it for
%   the spectacle-lens gaze correction: each eye's angle from straight
%   ahead is scaled by 1 - d*P (d = lensDistanceM in
%   derived/eyeModelParameters.mat).
%
%   Neon measures eye rotation directly (its cameras view the eyes from
%   below the frame, not through the lens), but a spectacle lens changes
%   the angle at which the world is seen: a point at world eccentricity
%   theta is fixated with an eye rotation of about theta / (1 - d*P), less
%   than theta for a minus lens (-3 D: 0.93 theta). Without the
%   correction, gaze eccentricity in the world is underestimated by 1-13%
%   for the 12 spectacle wearers. Contact lenses: no correction.
%
%   The table was made in visualDietAnalysis (handoff
%   2026-12-26_spectacleLenses.md) from the lens columns of the participant
%   summary sheet, with blank or unclear entries confirmed by the
%   experimenter (basis "confirmed"). Checked there: the fitted VOR gain of
%   the spectacle wearers is about 0.05 lower than of the others, about
%   what their lenses predict.
%
% Inputs:
%   none
%
% Optional key/value pairs:
%   sourcePath    - String. The lens table (default
%                   data/neonLenses/lensesWornInRecording.csv).
%   outputPath    - String. Output file (default derived/neonLensPower.mat).
%   save          - Logical. Save the file (default true).
%
% Outputs:
%   neonLensPower - Struct with fields (one row per participant):
%     subject          cell of char, FLIC ID
%     lensInRecording  cell of char: spectacle, contact or none
%     leftD, rightD    Neon lens power, dioptres (NaN unless spectacle)
%     basis            cell of char: recorded or confirmed
%     source, dateCreated (char)
%   Plain cell, numeric and char fields only, so scipy.io.loadmat reads it.
%   The file also holds a top-level README.
%
% Example:
%   defineNeonLensPower();

arguments
    options.sourcePath (1,1) string = ""
    options.outputPath (1,1) string = ""
    options.save (1,1) logical = true
end

projectRoot = string(tbLocateProjectSilent('lightLoggerAnalysis'));
if options.sourcePath == ""
    options.sourcePath = fullfile(projectRoot, "data", "neonLenses", "lensesWornInRecording.csv");
end
if options.outputPath == ""
    options.outputPath = fullfile(projectRoot, "derived", "neonLensPower.mat");
end

T = readtable(options.sourcePath, TextType="string", Delimiter=",");
assert(all(ismember(T.lensInRecording, ["spectacle" "contact" "none"])), ...
    "defineNeonLensPower:type", "Unknown lensInRecording entry.");
isSpec = T.lensInRecording == "spectacle";
assert(all(isfinite([T.neonLensLeftD(isSpec); T.neonLensRightD(isSpec)])), ...
    "defineNeonLensPower:power", "A spectacle wearer has no lens power.");
assert(all(isnan([T.neonLensLeftD(~isSpec); T.neonLensRightD(~isSpec)])), ...
    "defineNeonLensPower:power", "A lens power is given without spectacles.");
assert(numel(unique(T.subject)) == height(T), "defineNeonLensPower:subject", ...
    "A participant is listed twice.");

neonLensPower = struct();
neonLensPower.subject = cellstr(T.subject);
neonLensPower.lensInRecording = cellstr(T.lensInRecording);
neonLensPower.leftD = T.neonLensLeftD;
neonLensPower.rightD = T.neonLensRightD;
neonLensPower.basis = cellstr(T.basis);
neonLensPower.source = ['data/neonLenses/lensesWornInRecording.csv (visualDietAnalysis ' ...
    'handoff 2026-12-26_spectacleLenses.md)'];
neonLensPower.dateCreated = char(datetime("now", "Format", "yyyy-MM-dd HH:mm:ss"));

if options.save
    README = sprintf([ ...
        'Created by defineNeonLensPower.m from data/neonLenses/lensesWornInRecording.csv. ' ...
        'neonLensPower holds, per participant, the lenses worn in the recordings ' ...
        '(spectacle, contact or none) and the Neon lens power of each eye in dioptres ' ...
        '(leftD, rightD; NaN unless spectacle). Read by neonLensPower.m and ' ...
        'eyeDataProcessing.neon_lens_power for the spectacle-lens gaze correction.']);
    saveWithReadme(options.outputPath, README, neonLensPower);
    fprintf("Saved %s\n", options.outputPath);
end
end


function saveWithReadme(outputPath, README, neonLensPower) %#ok<INUSD>
% Save the struct and a top-level README, writing to a temporary file first
% so an interrupted save leaves any existing file intact.
outputFolder = fileparts(outputPath);
if ~isfolder(outputFolder)
    mkdir(outputFolder);
end
temporaryPath = string(tempname(outputFolder)) + ".mat";
cleanup = onCleanup(@() deleteIfPresent(temporaryPath));
save(temporaryPath, "README", "neonLensPower");
movefile(temporaryPath, outputPath, "f");
end


function deleteIfPresent(path)
if isfile(path)
    delete(path);
end
end
