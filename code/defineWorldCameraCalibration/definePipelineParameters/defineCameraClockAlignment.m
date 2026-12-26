function cameraClockAlignment = defineCameraClockAlignment(options)
% DEFINECAMERACLOCKALIGNMENT Pool the head-roll clock fits of walking
% recordings into one lag and drift per camera, and save them to
% derived/cameraClockAlignment.mat.
%
%   cameraClockAlignment = defineCameraClockAlignment() reads the
%   per-recording roll fits that the preprocessing pipeline stores under
%   /metadata/timestampAlignment (offsetScene for the Neon scene camera,
%   offsetWorld for the GKA world camera) in the walking recordings, and
%   pools them into a single lag and drift for each camera. The pipeline
%   applies these values to every recording, whatever the activity.
%
% Why one value for all recordings:
%   Head roll seen by a camera and measured by the Neon IMU gives the
%   camera's lag relative to the IMU only when the head rolls enough, which
%   in this study means walking. The lag and drift are taken to be a
%   property of the light-logger hardware that does not vary systematically
%   by subject or activity (decided 26 Dec 2026), so one value is used for
%   all recordings, including dark and seated ones where the roll fit has
%   no usable blocks. Across the walkOutdoor recordings of 15 subjects the
%   Neon lag SD is about 4 ms at the first scene frame (2 ms at the fit
%   centre). By default only walkOutdoor is pooled: those recordings were
%   judged sufficient, and the default keeps the value fixed as other
%   walks are processed.
%
% What the values mean:
%   For camera c, the lag in milliseconds at time t (seconds on the
%   commonTUncorrected clock) is
%
%       lag_c(t) = c.lagMs + c.driftMsPerMin * (t - t0) / 60
%
%   where t0 is the time of the recording's first Neon scene frame. Adding
%   lag_c(t) to a camera timestamp puts it on the IMU clock. The pipeline
%   keeps the Neon scene clock fixed (gaze uses it), so it writes
%       IMU             t - lag_Neon(t)
%       GKA world, MS   t + lag_GKA(t) - lag_Neon(t)
%   Each recording's fit gives its lag at t0 as
%   intercept + slope * (t0 - tMidS).
%
% How the recordings are pooled:
%   A recording gives a lag if its fit used at least one 60 s block and a
%   drift if it used at least two. Each subject contributes the median over
%   their walking recordings (activities and attempts pooled), so subjects
%   with more walks get the same weight; the saved value is the median (or
%   mean, see 'combine') of the subject medians.
%
% Name-Value Arguments:
%   dataRoots  - Folders holding <subject>/<activity>/<attempt>/ recordings
%                (default: the Dropbox FLIC_data study folder). Several
%                roots may be given; a recording found twice is read once.
%   activities - Activities to pool (default walkOutdoor; walkBiopond and
%                walkIndoor may be added)
%   combine    - "median" (default) or "mean" across subject medians
%   outputPath - Where to save (default derived/cameraClockAlignment.mat)
%   save       - Write the file (default true)
%
% Output:
%   cameraClockAlignment - Struct saved under that name, with fields
%       Neon, GKA        - each with lagMs, driftMsPerMin, and the
%                          subject-median spread lagSDms, driftSDmsPerMin
%       timeOrigin       - 'first Neon scene frame'
%       activities, combine, nRecordings, nSubjects
%       recordings       - per-recording fits: subject, activity, attempt,
%                          file (cellstr), and neonLagMs, neonDriftMsPerMin,
%                          gkaLagMs, gkaDriftMsPerMin (NaN where unusable)
%       method, dateCreated
%   The file also holds a top-level README. Plain numeric, char and cellstr
%   fields only, so scipy.io.loadmat reads it.
%
% Example:
%   defineCameraClockAlignment();
%   c = defineCameraClockAlignment(save=false, dataRoots=["/Volumes/FLIC_data/lightLogger/scriptedIndoorOutdoor_2026_photophobia"]);

arguments
    options.dataRoots (1,:) string = string.empty
    options.activities (1,:) string = "walkOutdoor"
    options.combine (1,1) string {mustBeMember(options.combine, ["median" "mean"])} = "median"
    options.outputPath (1,1) string = ""
    options.save (1,1) logical = true
end

if options.outputPath == ""
    % The repository holding this routine (code/defineWorldCameraCalibration/definePipelineParameters)
    projectRoot = fileparts(fileparts(fileparts(fileparts(mfilename("fullpath")))));
    options.outputPath = fullfile(projectRoot, "derived", "cameraClockAlignment.mat");
end
if isempty(options.dataRoots)
    options.dataRoots = fullfile(string(getpref('lightLoggerAnalysis', 'dropboxBaseDir')), ...
        "FLIC_data", "lightLogger", "scriptedIndoorOutdoor_2026_photophobia");
end

% Read the stored fit of each walking recording
fits = readRecordingFits(options.dataRoots, options.activities);
if isempty(fits)
    error("defineCameraClockAlignment:noRecordings", ...
        "No walking recordings with stored roll fits under %s", strjoin(options.dataRoots, ", "));
end

% Median within each subject, then combine across subjects
subjects = unique(string({fits.subject}));
metrics = ["neonLagMs" "neonDriftMsPerMin" "gkaLagMs" "gkaDriftMsPerMin"];
subjectMedian = nan(numel(subjects), numel(metrics));
for s = 1:numel(subjects)
    mine = fits(string({fits.subject}) == subjects(s));
    for m = 1:numel(metrics)
        subjectMedian(s, m) = median([mine.(metrics(m))], "omitnan");
    end
end
if options.combine == "median"
    pooled = median(subjectMedian, 1, "omitnan");
else
    pooled = mean(subjectMedian, 1, "omitnan");
end
spread = std(subjectMedian, 0, 1, "omitnan");

cameraClockAlignment = struct();
cameraClockAlignment.Neon = struct('lagMs', pooled(1), 'driftMsPerMin', pooled(2), ...
    'lagSDms', spread(1), 'driftSDmsPerMin', spread(2));
cameraClockAlignment.GKA = struct('lagMs', pooled(3), 'driftMsPerMin', pooled(4), ...
    'lagSDms', spread(3), 'driftSDmsPerMin', spread(4));
cameraClockAlignment.timeOrigin = 'first Neon scene frame';
cameraClockAlignment.activities = cellstr(options.activities);
cameraClockAlignment.combine = char(options.combine);
cameraClockAlignment.nRecordings = numel(fits);
cameraClockAlignment.nSubjects = numel(subjects);
cameraClockAlignment.recordings = struct( ...
    'subject', {{fits.subject}'}, 'activity', {{fits.activity}'}, ...
    'attempt', {{fits.attempt}'}, 'file', {{fits.file}'}, ...
    'neonLagMs', [fits.neonLagMs]', 'neonDriftMsPerMin', [fits.neonDriftMsPerMin]', ...
    'gkaLagMs', [fits.gkaLagMs]', 'gkaDriftMsPerMin', [fits.gkaDriftMsPerMin]');
cameraClockAlignment.method = sprintf(['Head-roll fits stored by the pipeline in walking recordings ' ...
    '(%s); lag taken at the first Neon scene frame; median per subject, then %s across subjects.'], ...
    strjoin(options.activities, ", "), options.combine);
cameraClockAlignment.dateCreated = char(datetime("now", Format="yyyy-MM-dd HH:mm:ss"));

fprintf("Pooled %d walking recordings from %d subjects (%s of subject medians):\n", ...
    numel(fits), numel(subjects), options.combine);
fprintf("  Neon scene vs IMU: lag %.2f ms (SD %.2f), drift %.3f ms/min (SD %.3f)\n", ...
    pooled(1), spread(1), pooled(2), spread(2));
fprintf("  GKA world vs IMU:  lag %.2f ms (SD %.2f), drift %.3f ms/min (SD %.3f)\n", ...
    pooled(3), spread(3), pooled(4), spread(4));

if options.save
    README = sprintf(['cameraClockAlignment: one lag and drift per camera relative to the Neon IMU, ' ...
        'pooled from the head-roll fits of %d walking recordings (%d subjects; %s), made by ' ...
        'defineCameraClockAlignment.m on %s. lag_c(t) = lagMs + driftMsPerMin*(t - t0)/60 ms, with t ' ...
        'in commonTUncorrected seconds and t0 the first Neon scene frame; adding lag_c(t) to camera c''s ' ...
        'time puts it on the IMU clock. The pipeline keeps the Neon scene clock fixed: IMU = t - lag_Neon(t); ' ...
        'GKA world and MS = t + lag_GKA(t) - lag_Neon(t). Applied to every recording and activity.'], ...
        numel(fits), numel(subjects), strjoin(options.activities, ", "), cameraClockAlignment.dateCreated);
    saveWithReadme(options.outputPath, README, cameraClockAlignment);
    fprintf("Saved %s\n", options.outputPath);
end

end


function fits = readRecordingFits(dataRoots, activities)
% One entry per recording with a stored fit. Prefer processed_foveated.hdf5
% (smaller to open) and fall back on intermediate.hdf5; both hold the same
% /metadata/timestampAlignment. Empty Dropbox placeholders are skipped.
fits = struct('subject', {}, 'activity', {}, 'attempt', {}, 'file', {}, ...
    'neonLagMs', {}, 'neonDriftMsPerMin', {}, 'gkaLagMs', {}, 'gkaDriftMsPerMin', {});
seen = strings(0);
for root = dataRoots
    for activity = activities
        attempts = dir(fullfile(root, "FLIC_*", activity, "*"));
        attempts = attempts([attempts.isdir] & ~startsWith({attempts.name}, "."));
        for a = 1:numel(attempts)
            folder = string(fullfile(attempts(a).folder, attempts(a).name));
            parts = split(folder, filesep);
            key = strjoin(parts(end-2:end), "/");
            if any(seen == key)
                continue
            end
            file = "";
            for name = ["processed_foveated.hdf5" "processed_median.hdf5" "intermediate.hdf5"]
                info = dir(fullfile(folder, name));
                if ~isempty(info) && info.bytes > 0
                    file = fullfile(folder, name);
                    break
                end
            end
            if file == ""
                continue
            end
            fit = readFit(file);
            if isempty(fit)
                continue
            end
            seen(end+1) = key; %#ok<AGROW>
            fit.subject = char(parts(end-2)); fit.activity = char(parts(end-1));
            fit.attempt = char(parts(end)); fit.file = char(file);
            fits(end+1) = orderfields(fit, fits); %#ok<AGROW>
        end
    end
end
end


function fit = readFit(file)
% Lag at the first Neon scene frame and drift for each camera, in ms and
% ms/min, or [] if the file has no roll fit.
group = "/metadata/timestampAlignment/";
try
    t0 = h5read(file, group + "sceneTimeS", 1, 1);
catch
    fit = [];
    return
end
fit = struct();
for camera = ["Neon" "GKA"]
    fitGroup = group + ifelse(camera == "Neon", "offsetScene/", "offsetWorld/");
    used = h5read(file, fitGroup + "used");
    if iscell(used) || isstring(used)
        used = strcmpi(string(used), "TRUE");
    end
    nUsed = nnz(used);
    intercept = h5read(file, fitGroup + "intercept");
    slope = h5read(file, fitGroup + "slope");
    tMid = h5read(file, fitGroup + "tMidS");
    lagMs = NaN; driftMsPerMin = NaN;
    if nUsed >= 1
        lagMs = 1000 * (intercept + slope * (t0 - tMid));
    end
    if nUsed >= 2
        driftMsPerMin = 60000 * slope;
    end
    fit.(lower(camera) + "LagMs") = lagMs;
    fit.(lower(camera) + "DriftMsPerMin") = driftMsPerMin;
end
end


function out = ifelse(condition, a, b)
if condition
    out = a;
else
    out = b;
end
end


function saveWithReadme(outputPath, README, cameraClockAlignment)
% Save the struct and a top-level README, writing to a temporary file first
% so an interrupted save leaves any existing file intact.
outputFolder = fileparts(outputPath);
if ~isfolder(outputFolder)
    mkdir(outputFolder);
end
temporaryPath = string(tempname(outputFolder)) + ".mat";
cleanup = onCleanup(@() deleteIfPresent(temporaryPath));
save(temporaryPath, "README", "cameraClockAlignment");
movefile(temporaryPath, outputPath, "f");
end


function deleteIfPresent(path)
if isfile(path)
    delete(path);
end
end
