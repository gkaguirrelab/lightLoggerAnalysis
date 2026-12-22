Stored here are results of various calibration operations. These parameters are subsequently used in the processing pipeline of recordings using the light logger. Every MAT artifact includes a top-level `README` variable describing its contents and provenance. MATLAB generators must write artifacts through `saveDerivedFile`, Python generators must use `save_derived_mat`, and complete derivation workflows should call `validateDerivedFilesHaveREADME` before finishing.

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

Section 8 of
[`validatePythonTorsionTimelineAdjustment.ipynb`](../code/alignSensors/validatePythonTorsionTimelineAdjustment.ipynb)
generates the MATLAB struct `cameraClockAlignment`. Its `GKA` and `Neon` fields
describe each camera clock relative to the IMU. `lagMs` is the offset in
milliseconds added to camera timestamps at the fit center. `driftMsPerMin`
is the change in that offset in milliseconds per minute.

The notebook takes the median of each metric across walking attempts for
each subject, then averages those medians with equal weight per subject.
All three subjects completed all three activities. The table shows how many
of the 11 walking attempts each subject contributed to the estimates.

| Subject | walkBiopond | walkIndoor | walkOutdoor | Total attempts |
| --- | ---: | ---: | ---: | ---: |
| FLIC_0020 | 2 | 2 | 1 | 5 |
| FLIC_0052 | 1 | 1 | 1 | 3 |
| FLIC_1059 | 1 | 1 | 1 | 3 |

Rerun section 8 from the saved attempt CSV to regenerate the file without
processing the videos.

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
