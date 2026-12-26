function eyeModelParameters = defineEyeModelParameters(options)
% DEFINEEYEMODELPARAMETERS Save the eye-movement model's settings to
% derived/eyeModelParameters.mat.
%
%   eyeModelParameters = defineEyeModelParameters() writes the tunable
%   settings of the eye-movement model (fitEyeMovementModel.m,
%   eyeMovementModel.py) and of the obscured mask it receives
%   (processEyeData.m): the settings shared by all activities, and the full
%   set for each scripted activity. eyeModelParameters.m (MATLAB) and
%   eyeMovementModel.eye_model_parameters (Python) read this file, so the two
%   implementations cannot drift apart.
%
% Where the values come from
%   The model was developed in visualDietAnalysis (README section 2e,
%   "Eye-movement model", passes 1-6; handoff 2026-12-26_eyeProcessing.md)
%   and the values were set there; this routine records them, it does not
%   repeat that analysis. In short:
%   - Data: Neon gaze, eye states and IMU of all 234 recordings (32
%     participants, 7 activities, from the per-subject gaze/IMU archives),
%     plus image-stability tests on walkOutdoor recordings that have world
%     video.
%   - Saccade detection (Engbert-Kliegl, lambda 6, both eyes agreeing, at
%     least 15 ms; Neon gaps between fixations up to 0.15 s; extended by at
%     most 30 ms while speed stays above half the threshold; at most 0.15 s,
%     longer events keep their fast core): standard values, kept because the
%     fitted saccades follow the main sequence (2-20 deg) in every activity.
%   - Smallest saccade, 9 x the recording's gaze noise within fixations
%     (gazeNoiseDeg): in units of that noise, fitted saccades come within
%     1.5 x the main-sequence peak speed at 7.7-10.3 in every activity and
%     8.4-9.6 in every noise tertile, while in degrees the crossing ranges
%     from 0.9 to 2.4. Fixed amplitudes per activity (1 deg dark, read,
%     sitBiopond; 1.5 chat; 2 walking) are the fallback when noise cannot be
%     measured.
%   - Reading: Neon's blink-free gaps between fixations have p95 110 ms, so
%     the longest Neon gap is 0.10 s and the longest saccade 0.12 s.
%   - Shortest interval between saccades, 50 ms: shorter "fixations" (14% of
%     intervals, 27% in dark) are one movement split in two or an overshoot
%     and its return; they are merged and fitted with one or two legs.
%   - Pursuit: with the dark recordings as the null (nothing to pursue),
%     seated, reading and dark never show more "pursuit" than the null at
%     any threshold, so they get no pursuit label (pursuitDegS Inf). In
%     walking, pursuit (including tracking a fixed point while moving) is
%     labelled at 10 deg/s for at least 0.3 s of world-gaze speed low-passed
%     at 3 Hz, where the null gives 1% of interval time and walking 3-6%.
%   - Smoothing of the non-head part of gaze at 2 Hz (fixation and
%     pursuit): chosen by the image-stability scan on walkOutdoor (foveal
%     slip within fixations, central +/-12 deg of L+M, lowest at low
%     cutoffs); the binocular (left-right cross-spectrum) estimate agreed in
%     favouring low cutoffs.
%   - Head motion kept inside saccades: fit error within saccades 5-13%
%     lower when reading and seated. A skewed velocity profile fitted no
%     better (+4% error) and a main-sequence duration prior barely acts, so
%     both are off (decided in visualDietAnalysis: keep measured durations).
%   - Blinks: gaze changes across most blinks by more than head motion
%     explains (median 3-6 deg seated, 11-20 deg walking), so obscured
%     stretches up to 1 s are filled with head-driven motion plus a saccade;
%     pursuit runs ending at a blink (about 15% of pursuit time) were
%     lid-closure drift, so no pursuit in the 0.1 s before one.
%   - Spikes: runs of at most 2 samples more than 8 SD of sample noise from
%     a 5-sample running median.
%   - VOR lag searched over 0-30 ms. The gyro is put on the gaze clock
%     first (roll-alignment correction; decided 26 Dec 2026), after which
%     the fitted lag is 0-15 ms.
%   - Mask: Neon blinks and closed-lid blinks (mean eyelid aperture below
%     2 mm for at least 40 ms; Neon misses blinks that start from a lid
%     narrowed in bright light) padded by 50 ms each side, plus samples not
%     worn and missing gaze (as in the parity fixture; decided 26 Dec 2026).
%
% Name-Value Arguments:
%   outputPath - Where to save (default
%                <lightLoggerAnalysis>/derived/eyeModelParameters.mat)
%   save       - Write the file (default true)
%
% Output:
%   eyeModelParameters - Struct saved as the variable eyeModelParameters:
%     shared        settings common to every activity (walking values)
%     activity      one field per scripted activity (walkOutdoor,
%                   walkIndoor, walkBiopond, read, chat, sitBiopond, dark),
%                   each the full set of model settings, including class
%                   (walking, reading, seated or dark)
%     mask          blinkPadS, apertureMm, minClosedS (processEyeData)
%     lensDistanceM spectacle lens to the eye's centre of rotation, m
%     fieldNotes    char: one line per setting saying what it does
%     source, dateCreated (char)
%   The file also holds a top-level README. Plain numeric, logical and
%   char fields only, so scipy.io.loadmat reads it.
%
% Example:
%   defineEyeModelParameters();
%   P = defineEyeModelParameters(save=false); P.activity.read

arguments
    options.outputPath (1,1) string = ""
    options.save (1,1) logical = true
end

projectRoot = string(tbLocateProjectSilent('lightLoggerAnalysis'));
if options.outputPath == ""
    options.outputPath = fullfile(projectRoot, "derived", "eyeModelParameters.mat");
end

% Settings shared by all activities (the walking class)
shared = struct( ...
    class='walking', ...
    lambda=6, ...               % saccade threshold, x median-based SD
    minSaccadeS=0.015, ...      % shortest monocular event
    maxNeonGapS=0.15, ...       % longest Neon gap taken as a saccade
    padSamples=1, ...           % samples added to each end of a saccade
    maxExtendS=0.03, ...        % furthest a saccade extends each way
    maxSaccadeS=0.15, ...       % longer events keep only their fast core
    minIntervalS=0.05, ...      % shorter intervals between saccades are merged into them
    headInSaccade=true, ...     % VOR continues through saccades
    skewProfile=false, ...      % skewed saccade velocity profile (off)
    durationPriorSD=0, ...      % log-SD of a main-sequence duration prior (0: none)
    minSaccadeDeg=2, ...        % fallback smallest saccade (noise not measurable)
    minSaccadeNoiseK=9, ...     % smallest saccade = 9 x the recording's gaze noise
    spikeK=8, ...               % spike threshold, x SD of sample noise
    maxSpikeSamples=2, ...      % longest out-and-back spike
    outAndBackDeg=1, ...        % excursion for a two-leg saccade fit
    pursuitDegS=10, ...         % world-gaze speed for pursuit
    minPursuitS=0.3, ...        % shortest pursuit
    classifyHz=3, ...           % low-pass for the pursuit speed
    maxVorLagS=0.03, ...        % longest head-to-eye lag searched
    cutoffMethod='fixed', ...   % 'fixed' or 'binocular'
    cutoffHz=[2 2], ...         % [fixation pursuit] smoother cutoffs
    fillObscured=true, ...      % model gaze through blinks
    maxFillS=1, ...             % longest obscured stretch modelled
    preBlinkS=0.1);             % no pursuit label this long before a blink

% Per activity: the shared settings plus the ones that differ
activity = struct();
for a = ["walkOutdoor" "walkIndoor" "walkBiopond"]
    activity.(a) = shared;
end
activity.read = shared;
activity.read.class = 'reading';
activity.read.maxNeonGapS = 0.10;
activity.read.maxSaccadeS = 0.12;
activity.read.minSaccadeDeg = 1;
activity.read.pursuitDegS = Inf;
activity.chat = shared;
activity.chat.class = 'seated';
activity.chat.pursuitDegS = Inf;
activity.chat.minSaccadeDeg = 1.5;
activity.sitBiopond = activity.chat;
activity.sitBiopond.minSaccadeDeg = 1;
activity.dark = shared;
activity.dark.class = 'dark';
activity.dark.pursuitDegS = Inf;
activity.dark.minSaccadeDeg = 1;

fieldNotes = strjoin({ ...
    'class: activity class (walking, reading, seated, dark)'
    'lambda: saccade velocity threshold, x median-based SD (Engbert-Kliegl)'
    'minSaccadeS: shortest monocular saccade event, s'
    'maxNeonGapS: longest gap between Neon fixations taken as a saccade, s'
    'padSamples: samples added to each end of a saccade'
    'maxExtendS: furthest a saccade is extended each way, s'
    'maxSaccadeS: longest saccade, s; longer events keep their fast core'
    'minIntervalS: shortest interval between saccades, s; shorter are merged'
    'headInSaccade: head-driven (VOR) eye motion continues through saccades'
    'skewProfile: skewed saccade velocity profile instead of minimum jerk'
    'durationPriorSD: log-SD of a main-sequence duration prior (0: none)'
    'minSaccadeDeg: smallest saccade, deg, when noise cannot be measured'
    'minSaccadeNoiseK: smallest saccade as a multiple of the gaze noise'
    'spikeK: spike threshold, x SD of sample noise'
    'maxSpikeSamples: longest spike, samples'
    'outAndBackDeg: excursion that triggers the two-leg saccade fit, deg'
    'pursuitDegS: world-gaze speed for pursuit, deg/s (Inf: no pursuit)'
    'minPursuitS: shortest pursuit, s'
    'classifyHz: low-pass of the world-gaze speed for pursuit, Hz'
    'maxVorLagS: longest head-to-eye lag searched, s'
    'cutoffMethod: fixed (cutoffHz) or binocular (from spectra)'
    'cutoffHz: [fixation pursuit] Whittaker smoother cutoffs, Hz'
    'fillObscured: model gaze through obscured stretches (blinks)'
    'maxFillS: longest obscured stretch modelled, s'
    'preBlinkS: no pursuit label this long before an obscured stretch, s'
    'mask.blinkPadS: padding of Neon and closed-lid blinks, s'
    'mask.apertureMm: closed-lid threshold on mean eyelid aperture, mm'
    'mask.minClosedS: shortest closed-lid blink, t(last) - t(first), s'
    'lensDistanceM: spectacle lens to the eye centre of rotation, m'}, newline);

eyeModelParameters = struct();
eyeModelParameters.shared = shared;
eyeModelParameters.activity = activity;
eyeModelParameters.mask = struct(blinkPadS=0.05, apertureMm=2, minClosedS=0.04);
eyeModelParameters.lensDistanceM = 0.025;
eyeModelParameters.fieldNotes = fieldNotes;
eyeModelParameters.source = ['Set in visualDietAnalysis (README 2e, eye-movement model ' ...
    'passes 1-6; handoff 2026-12-26_eyeProcessing.md) from all 234 recordings in the ' ...
    'gaze/IMU archives and walkOutdoor image-stability tests.'];
eyeModelParameters.dateCreated = char(datetime("now", "Format", "yyyy-MM-dd HH:mm:ss"));

if options.save
    README = sprintf([ ...
        'Created by defineEyeModelParameters.m. eyeModelParameters holds the ' ...
        'settings of the eye-movement model (fitEyeMovementModel.m, ' ...
        'eyeMovementModel.py): shared (common to all activities) and activity.<name> ' ...
        '(the full set for each scripted activity), plus mask (the obscured mask in ' ...
        'processEyeData) and lensDistanceM (spectacle-lens correction). fieldNotes ' ...
        'describes each setting. Read by eyeModelParameters.m and ' ...
        'eyeMovementModel.eye_model_parameters.']);
    saveWithReadme(options.outputPath, README, eyeModelParameters);
    fprintf("Saved %s\n", options.outputPath);
end
end


function saveWithReadme(outputPath, README, eyeModelParameters) %#ok<INUSD>
% Save the struct and a top-level README, writing to a temporary file first
% so an interrupted save leaves any existing file intact.
outputFolder = fileparts(outputPath);
if ~isfolder(outputFolder)
    mkdir(outputFolder);
end
temporaryPath = string(tempname(outputFolder)) + ".mat";
cleanup = onCleanup(@() deleteIfPresent(temporaryPath));
save(temporaryPath, "README", "eyeModelParameters");
movefile(temporaryPath, outputPath, "f");
end


function deleteIfPresent(path)
if isfile(path)
    delete(path);
end
end
