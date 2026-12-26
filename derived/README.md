Stored here are results of various calibration operations. These parameters are subsequently used in the processing pipeline of recordings using the light logger. Every MAT artifact includes a top-level `README` variable describing its contents and provenance. MATLAB generators save their file directly into this directory with a `README` built in the generator, writing to a temporary file and then moving it into place (see `selectAntiAliasSigma.m`); `saveDerivedFile` is deprecated. Python generators must use `save_derived_mat`, and complete derivation workflows should call `validateDerivedFilesHaveREADME` before finishing.

## `deltaSteradians.mat`

The output of
[`defineDeltaSteradians.m`](../code/defineWorldCameraCalibration/defineDeltaSteradians.m).
The 480-by-640 double array `deltaSteradians` is aligned with raw world-camera
`[row, column]` coordinates and gives the calibrated solid angle represented by
each pixel, in steradians. The definition uses the fisheye intrinsics to map
pixel centers to unit viewing directions, then calculates the local
spherical-area Jacobian with the same second-order finite-difference method as
`world_util.world_frame_visual_angle_to_steradians`. The MAT file also contains
a `README` variable recording the summed pixel solid angle and the independently
integrated field of view used for validation.

## `MSIlluminanceToAGCKernel.mat`

The output of
[`defineMSIlluminanceToAGCKernel.py`](../code/defineWorldCameraCalibration/defineMSIlluminanceToAGCKernel.py).
The MATLAB struct `MSIlluminanceToAGCKernel` is the standalone temporal-filter
contract loaded by `defineMSIlluminanceToAGCLag.py`. Its fields are:

- `sourceFile` and `definition`: kernel provenance;
- `timeSeconds` and `normalizedWeights`: the exact timebase and unit-sum
  weights passed to convolution;
- `rawMeanKernelSum`, `sampleIntervalSeconds`, `durationSeconds`, and
  `sampleCount`: normalization and sampling properties;
- `stepResponseTauFitsSeconds`: descriptive exponential time constants for
  the two source step responses (the empirical weights, not these fitted
  exponentials, are used for convolution); and
- `convolutionPadding` and `convolutionMode`: the boundary and output rules.

Regenerate this file before the lag artifact whenever the historical source
kernel changes.

## `MSIlluminanceToAGCLag.mat`

The output of
[`defineMSIlluminanceToAGCLag.py`](../code/defineWorldCameraCalibration/defineMSIlluminanceToAGCLag.py). The
MATLAB struct `MSIlluminanceToAGCLag` contains the shared camera-response lag in seconds
and included / skipped recording counts. A fresh raw-recording run also
populates the candidate lag grid and mean correlation at each candidate; those
diagnostic arrays are empty in the migrated legacy result until it is rerun.
The `model` field records that the transformation is empirical FIR smoothing
followed by a pure lag shift. The nested `kernel` struct contains the exact
normalized weights, timebase, sampling properties, fitted source-response time
constants, provenance, and convolution rules loaded from the artifact named by
`kernelArtifact`. Positive lag means that the camera response follows the minispect signal. The
empirical AGC/illuminance data-prep script reads this file before exporting its
calibration point cloud. Regenerate it by passing the raw `GKA` recording paths
directly to `defineMSIlluminanceToAGCLag.py`.

## `cameraScoreToAverageLuminance.mat`

The output of
[`defineAGCToMeanLuminance.m`](../code/defineWorldCameraCalibration/defineAGCToMeanLuminance.m).
The top-level vectors `cameraScore` and `avgSceneLuminance` contain the fixed
integrating-sphere calibration points. Interpolating between them in log10
space maps analog-gain × digital-gain × exposure to average scene luminance in
cd/m². The file also contains a top-level `README` describing this contract.

## `cameraClockAlignment.mat`

The output of
[`defineCameraClockAlignment.m`](../code/defineWorldCameraCalibration/definePipelineParameters/defineCameraClockAlignment.m).
The struct `cameraClockAlignment` gives one clock lag and drift per camera
relative to the Neon IMU, pooled from walking recordings, and the
preprocessing pipeline applies it to **every** recording and activity
(`align_sensors.load_clock_alignment` / `apply_clock_alignment`). Head roll
measures the lag only when the head rolls enough, which here means walking.
The lag and drift are taken to be a property of the light-logger hardware
that does not vary systematically by subject or activity (decided
26 Dec 2026), so the walking value is used for dark and seated recordings
too.

For camera c (`Neon` scene camera or `GKA` world camera), the lag in ms at
time t (seconds, `commonTUncorrected`) is
`lagMs + driftMsPerMin * (t - t0) / 60`, with t0 the recording's first Neon
scene frame. The pipeline keeps the Neon scene clock fixed (gaze uses it):
IMU `commonTCorrected` = t − lag_Neon(t); GKA world and MS
`commonTCorrected` = t + lag_GKA(t) − lag_Neon(t).

The routine reads the head-roll fit that the pipeline stores in each
walking recording (`/metadata/timestampAlignment/offsetScene`,
`offsetWorld`), takes its lag at t0 (and its drift when the fit used at
least two 60 s blocks), takes the median per subject across walking
activities and attempts, then the median across subjects. Fields:
`Neon` and `GKA` (`lagMs`, `driftMsPerMin`, and the across-subject SDs
`lagSDms`, `driftSDmsPerMin`), `timeOrigin`, `activities`, `combine`,
`nRecordings`, `nSubjects`, `recordings` (the per-recording values and
files), `method` and `dateCreated`. Each intermediate file records the
values used under `/metadata/timestampAlignment/applied`; the
per-recording fit is still stored beside it as a diagnostic.

The file pools the walkOutdoor recordings of 15 subjects (26 Dec 2026),
judged sufficient: Neon lag 34.67 ms and drift +0.675 ms/min, GKA lag
56.54 ms and drift −2.429 ms/min. The routine pools only walkOutdoor by
default (its `activities` option can add walkBiopond and walkIndoor), but
rerunning it picks up every walkOutdoor recording processed since, which
changes the value applied to later recordings; rerun it only to update the
value deliberately.

## `antiAliasSigma.mat`

The output of
[`selectAntiAliasSigma.m`](../code/defineWorldCameraCalibration/definePipelineParameters/selectAntiAliasSigma.m).
The struct `antiAliasSigma` gives the Gaussian low-pass applied to the
demosaiced world-camera image before foveation, so that detail finer than the
foveated output grid does not alias and flicker as gaze moves the sampling
positions from frame to frame. Its fields are:

- `sigmaDeg`: the standard deviation in degrees of visual angle;
- `degPerPixel` and `sigmaPx`: the camera pixel spacing at the image centre
  (measured from `cameraToVisualAngles.mat`) and σ in pixels;
- `outputGridSpacingDeg`, `nyquistFrequencyCpd` and `nyquistTransfer`: σ is
  set so that the filter passes `nyquistTransfer` of contrast at the output
  grid's Nyquist frequency (default 10% for the 0.5° grid, giving σ ≈ 0.342°);
- `transferFrequencyCpd` and `transfer`: contrast passed at 0.25–2.5
  cycles/deg;
- `method` and `dateCreated`.

`computeFoveatedOpponentMap.m` (`antiAliasSigmaDeg`, `degPerPixel`) and
`world_util.py` (`WORLD_ANTI_ALIAS_SIGMA_DEG`, `WORLD_ANTI_ALIAS_DEG_PER_PIXEL`)
load it; passing a σ of 0 disables the filter. The value used is recorded in
each processed file under `metadata/GKA/worldProcessed/antiAliasSigmaDeg`.
Regenerate it if the output grid changes.

## `eyeModelParameters.mat`

The output of
[`defineEyeModelParameters.m`](../code/defineWorldCameraCalibration/definePipelineParameters/defineEyeModelParameters.m).
The struct `eyeModelParameters` holds the tunable settings of the eye-movement
model (`fitEyeMovementModel.m`, `eyeMovementModel.py`) and of the obscured mask
it receives (`processEyeData.m`):

- `shared`: settings common to every activity (saccade detection, smallest
  saccade as a multiple of the gaze noise, interval merging, smoother
  cutoffs, blink filling, spike removal, VOR lag range);
- `activity.<name>`: the full set for each scripted activity (walkOutdoor,
  walkIndoor, walkBiopond, read, chat, sitBiopond, dark), with its `class`
  (walking, reading, seated or dark); reading has shorter Neon gaps and
  saccades, and only walking labels pursuit;
- `mask`: `blinkPadS`, `apertureMm`, `minClosedS` (Neon and closed-lid blinks);
- `lensDistanceM`: spectacle lens to the eye's centre of rotation;
- `fieldNotes`, `source`, `dateCreated`.

The values were set in visualDietAnalysis from all 234 recordings in the
gaze/IMU archives and walkOutdoor image-stability tests; the generator's
header summarises how. `eyeModelParameters.m` and
`eyeMovementModel.eye_model_parameters` load it.

## `neonLensPower.mat`

The output of
[`defineNeonLensPower.m`](../code/defineWorldCameraCalibration/definePipelineParameters/defineNeonLensPower.m),
from [`data/neonLenses/lensesWornInRecording.csv`](../data/neonLenses/README.md).
The struct `neonLensPower` lists, per participant (33), the lenses worn in
the recordings (`lensInRecording`: spectacle, contact or none) and the power
of the Neon frame's prescription lenses (`leftD`, `rightD`, dioptres; NaN
unless spectacle; 12 wearers, −0.5 to −5.5 D), with `basis` (recorded on
the participant sheet, or confirmed by the experimenter). The eye processing
scales each eye's gaze angle from straight ahead by 1 − d·P (d =
`lensDistanceM` in `eyeModelParameters.mat`), since a minus lens makes the
eye turn less than the world angle it views. `neonLensPower.m` and
`eyeDataProcessing.neon_lens_power` load it.

## `aprilTagParallax.mat`

The output of
[`defineAprilTagParallax.m`](../code/defineWorldCameraCalibration/definePipelineParameters/defineAprilTagParallax.m).
Measurements of the AprilTag hold that opens each recording, seen by both
the Neon scene camera and the world camera.
`defineSceneToWorldCameraGeometry.m` reads it to set the length of the lens
offset (see below). The measurement reads the scene and world video of each
intermediate file (read-only, about 40 s per recording), so it runs once
and is rerun as recordings arrive; the geometry fit then takes seconds.

For each recording (by default every `intermediate.hdf5` of walkOutdoor,
walkBiopond and sitBiopond, since only outdoor recordings have distant
features):

1. The tag (tag36h11, ID 10) is searched for in every 10th scene frame in
   the first 240 s of the world recording; the hold is the span of those
   detections, padded by 1 s, then searched frame by frame.
2. For each scene detection, the world frame nearest in time (within 20 ms)
   is searched at 2×. Each pair gives the tag centre's ray in each camera
   and its angular side in the scene camera. Detections more than 1.35× the
   median size (close-ups after the hold) are dropped.
3. In 24 frames over the hold, SIFT features are matched between the scene
   frame (scaled 0.45, to the world camera's scale) and the world frame.

Scene pixels are turned into rays through Neon's own gaze rows (pixel ↔
azimuth, elevation); world pixels through `cameraToVisualAngles.mat`.
Variables:

- `tagHolds`: one element per recording, with `file`, `subject`,
  `activity`, `status` (`measured`, or why not: no scene or world video,
  file not marked completed, tag not detected in the scene video, tag not
  detected in a matching world frame), `tagScene` and `tagWorld` (n × 3 unit
  rays, x right, y down, z forward), `tagSideDeg`, `tagTime` (common clock,
  s), and `farScene`, `farWorld` (m × 3 rays of matched features).
- `tagId`, `dateGenerated`.

Version 1 measured the four local walkOutdoor intermediates (FLIC_0020,
0042, 1044, 1047). `rig_gaze_mapping.measure_tag_hold` is the Python
version (OpenCV detectors, so close but not identical);
`rig_gaze_mapping.load_tag_holds` reads this file.

## `aprilTagSize.mat`

The output of
[`defineAprilTagSize.m`](../code/defineWorldCameraCalibration/definePipelineParameters/defineAprilTagSize.m).
The size of the AprilTag that an experimenter holds at the end of a tape
measure at the start of every recording. Seen by both the Neon scene camera
and the world camera, it gives a target at a known distance (side divided
by angular size) for checking the parallax between the cameras. Variables:

- `tagFamily` (`tag36h11`) and `tagId` (10).
- `tagSizeMm`: 127.0, the side of the tag's black square, which is the
  square an AprilTag detector returns as the tag's corners.
- `tagSizeSource`: the source,
  [`data/aprilTagSpecs/apriltags-a4.pdf`](../data/aprilTagSpecs/), the FIRST
  Tech Challenge CENTERSTAGE AprilTag set (version 1, 9 Sep 2023), which
  gives "Large AprilTag ID: 10, Printed Size: 5 inches (127 mm)". The lab's
  instructions print it at 100%.

The value is a constant from the specification; regenerate with
`defineAprilTagSize` only if the tag changes.

## `vergenceBiasPrior.mat`

The output of
[`defineVergenceBiasPrior.m`](../code/defineWorldCameraCalibration/definePipelineParameters/defineVergenceBiasPrior.m).
The population's vergence bias: the vergence of the eyes' optical axes
(Neon 3D eye states) when looking at infinity. Each recording's own bias is
normally calibrated at its opening AprilTag hold by the `map_gaze_to_world`
stage. This file is the fallback for a recording whose hold is missing or
unusable: the stage then uses the population's bias, capped so that the
recording's 5th-percentile fixation (its farthest) is no farther than
infinity. Neither depends on the activity, so the fallback applies to
activities not yet measured, and no recording's processing reads another
recording.

For each recording (by default every `intermediate.hdf5` of the seven
activities, read-only, about 50 s each):

1. `detectTagFrames.m` finds the tag (tag36h11, ID 10) in the scene video:
   every 10th frame in the first 300 s, then frame by frame over that span
   padded by 1 s.
2. `mapGazeToWorldCamera.m` (`fixationsOnly`) calibrates vergence on the tag
   frames. Tag corners become rays through a degree-5 polynomial fitted to
   Neon's own gaze rows (pixel → azimuth, elevation). In each frame where at
   least 5 eye samples within 50 ms have the gaze within 3° of the tag
   centre, the tag's inverse distance is its angular side over 127 mm, and
   the vergence is their median. The bias is the median over frames of
   measured minus geometric vergence (interpupillary distance × inverse
   distance), assuming vergence follows distance with unit gain. A hold
   needs 20 such frames.

Variables:

- `populationVergenceBiasDeg`: the median over participants of each
  participant's median bias (deg), so participants with more recordings do
  not count more.
- `nParticipants`, `nRecordings`: how many entered it.
- `recordings`: one element per recording read, with `file`, `subject`,
  `activity`, `status` (`measured`, or why not: file not marked completed,
  no scene video, tag not detected in the scene video, tag not fixated in
  enough frames), `vergenceBiasDeg`, `tagFramesUsed` and `tagDistanceM`.
- `dateGenerated`.

Biases differ widely between participants (−5.9° to +0.4° in the first five
recordings), which is why each recording calibrates its own and the
fallback is capped by the recording's own fixations. Leaving out each
participant in turn, the capped fallback came within 0.06–0.30 1/m of the
recording's own tag calibration (0.06 1/m for the −5.9° participant, where
the uncapped value is 1.5 1/m off). The current file (23 Dec 2026) is
−0.58° from 5 recordings of 4 participants (FLIC_0020 `read` and
`walkOutdoor`; FLIC_0042, FLIC_1044 and FLIC_1047 `walkOutdoor`). Rerun as
recordings arrive.
`rig_gaze_mapping.measure_tag_vergence` is the Python version of the
per-recording step (OpenCV detector: biases agree within 0.13°);
`rig_gaze_mapping.load_vergence_bias_prior` reads this file.

## `sceneToWorldCameraGeometry.mat`

The output of
[`defineSceneToWorldCameraGeometry.m`](../code/defineWorldCameraCalibration/definePipelineParameters/defineSceneToWorldCameraGeometry.m).
The fixed geometry between the Pupil Labs Neon scene camera and the world
camera, which the spectacle frame holds in a fixed relation.
`mapGazeToWorldCamera.m` and `rig_gaze_mapping.py` (pipeline stage
`map_gaze_to_world`) use it to map Neon gaze into the world camera without
image matching:

    w = C(R · normalize(s − q·b))   (+ a per-recording seating offset)

Here `s` is the Neon gaze ray and `q` the inverse distance of the gazed point,
estimated per fixation from eye vergence. The frame is the Neon scene camera:
x right, y down, z forward. Variables:

- `lensOffsetMm` (`b`): the effective world-camera lens position relative
  to the Neon scene lens, (0, −18.0, +8.8) mm (version 2).
  - **Direction** from the dimensioned drawings in
    [`data/dualCameraGeometry/`](../data/dualCameraGeometry/): 16.1 mm
    forward and 19.4 mm up along the temple arms. The Neon camera may sit at
    an angle to the frame, so the offset is rotated into the Neon frame by
    the Neon camera's pitch, taken as the drawn world-camera pitch (22.0°)
    minus the fitted relative pitch (8.4°), giving 13.6°. Unscaled, this is
    `lensOffsetDrawnMm`, (0, −22.6, +11.1) mm.
  - **Length** from the AprilTag that opens every recording, measured in
    [`aprilTagParallax.mat`](#apriltagparallaxmat). Distant features (scene
    elevation > 25°, within 1.5° of their median offset, at least 30) give
    the housing's seating; the tag's elevation offset minus theirs is the
    parallax at the tag, whose distance is the tag size
    ([`aprilTagSize.mat`](#apriltagsizemat), 127 mm) over its angular size.
    The measured parallax is about 0.8 of what the drawn offset predicts,
    so `lensOffsetScale` = 0.796: the mean ratio over every usable hold, the
    central tendency of the empirical measurements (FLIC_0020, 0042 and
    1047 walkOutdoor: 0.84, 0.82, 0.74). The ratios are recomputed from the
    stored rays against the current `R` and `C`, and the scale and `R`, `C`
    are refitted in turn until the scale settles. `tagFitSummary` lists each
    measured recording with its status; a hold without a tag measurement or
    with too few distant features (FLIC_1044: none above 25°) is left out,
    so the scale comes from the others. If no hold is usable the generator
    stops with an error rather than use the drawn length. The ratio depends
    somewhat on which features count as distant (about 0.1 lower if nearer
    trees are included), so it is a property of this method as much as of
    the rig. Why the effective offset is shorter than drawn is not known; the
    cameras' projection centres may sit away from the drawn aperture marks.
  - `lensOffsetSource` describes both.
- `rotation` (`R`): scene → world, 11.7°. It is fitted by Kabsch on Neon
  fixations pooled over `fitRecordings` (walkOutdoor of FLIC_0028, 0042, 0051,
  1044 and 1047). The egocentric mapper's gaze is the target and depth comes
  from vergence. Fixations far from the fit (mapper failures) are rejected.
- `correctionAz`, `correctionEl` (`C`): coefficients (degrees) of
  `[1 az el az² az·el el²]` added to the rotated ray's azimuth and elevation.
  They are Huber-robust, and absorb a ~3% elevation-scale difference between
  the two cameras' calibrations.
- `fitSummary`: fit statistics, including the leave-one-recording-out
  rotation change (0.06–0.61°) and the residual robust SD.
- `priorInverseDistanceOutdoorD` (0.2 1/m): used only within this fit, to
  set the vergence of the walkOutdoor recordings it pools (their median
  fixation is put at this depth). The pipeline does not use it: each
  recording's vergence is calibrated at its own AprilTag hold, with
  `vergenceBiasPrior.mat` as the fallback.
- `seatingOffsetFlagDeg` (1°): the per-recording housing seating offset above
  which a recording is flagged.
- `geometryVersion`: stored with every mapped recording.

**Sideways angle.** The world camera's angular origin
(`cameraToVisualAngles.mat`, which is centred on the fisheye distortion centre)
lies 8° to the side of the Neon axis. The flat-field (vignetting) centre of
`flatFieldingFunction.mat` is at azimuth −7.6°, where Neon straight-ahead
falls. This fits a lens tilted or decentred relative to the sensor, with the
housing aligned with the Neon camera.

World pixels are one-based. To regenerate the file, run
`defineSceneToWorldCameraGeometry` (it reads the recordings' HDF5 files
read-only, and `aprilTagParallax.mat`; a few seconds). `rig_gaze_mapping.fit_geometry`
is the Python check of the same fit; from the same `aprilTagParallax.mat` the
two agree to about 1e-14. Mapping with the file agrees to 2e-13 px.

## `ASM7341_spectralSensitivity_numeric.mat`

Written by
[`defineMinispectSensitivity.m`](../code/defineWorldCameraCalibration/definePipelineParameters/defineMinispectSensitivity.m)
from `data/ASM7341_spectralSensitivity.mat` (a MATLAB table, which
`scipy.io.loadmat` cannot read). `miniSpectWls` (801 x 1, 300–1100 nm) and
`miniSpectT` (10 x 801, channels F1–F8, Clear, NIR, each scaled to a peak of
1). This is the one copy of the curves used by the minispect weights, the
MATLAB spectral estimate (through `minispectSensitivity.m`) and the Python
estimate (`ms_util.py`).

## `minispectRadianceWeights.mat`

Written by
[`defineMinispectRadianceWeights.m`](../code/defineWorldCameraCalibration/definePipelineParameters/defineMinispectRadianceWeights.m)
(rewritten 25 Dec 2026). `weights` (1 x 10, F1–F8, Clear, NIR): log10 counts
per W/m²/sr of integrated radiance through the peak-normalized
sensitivities. Fitted on ND 0 only of
`data/minispectRadianceCalibration/W2P2M2.mat` (the ND 1–3 reference spectra
used stale filter transmittances and left F1 and F2 reading about 40% and
20% low); NIR is set to the mean of the other nine ND 0 weights and is
uncalibrated; F8 is corrected by its geometric-mean measured/predicted ratio
in the ColorChecker scenes (the CombiLED sphere has almost no power above
680 nm). Also holds `weightsND0`, the ColorChecker check, the in-place check
against `data/AGCSettingsByNDF` (`agcCheckRatio`), and the spectral
estimator's `relErr` and `saturationCount`. Plain variables, MAT v7, read by
MATLAB and Python alike. The older `fitObj` format is gone.

## `minispectSpectralPrior.mat`

Written by
[`defineMinispectSpectralPrior.m`](../code/defineWorldCameraCalibration/definePipelineParameters/defineMinispectSpectralPrior.m).
Two-class Gaussian prior ("daylight", "electric") on field radiance spectra
over 380–1100 nm in 5 nm steps: `mu` (145 x 2), `Sigma` (145 x 145 x 2), `wl`,
`S`, the library settings and `sourceFiles`. Built from 20,000 library spectra
per class (`makeMinispectSpectralLibrary.m`: Granada daylight, Houser,
CIE A, fluorescent and incandescent illuminants; Krinov, Koivisto, Vrhel,
Macbeth and Nickerson reflectances; Planck-based near-IR extension). Needs
Psychtoolbox-3.0.19.16 on the path. Used by
`estimateMinispectRadianceSpectrum.m` and `ms_util.py`.

The processed files record the SHA-256 hashes of the weights and prior files
they were made with (`GKA/MSProcessed` attributes `msWeightsHash`,
`msPriorHash`); `sensors_utility.update_ms_processed` refits files whose
hashes or `msProcessedVersion` differ from the current ones.
