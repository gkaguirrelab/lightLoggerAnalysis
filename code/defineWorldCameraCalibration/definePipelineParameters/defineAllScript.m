% Run all of the world camera define functions to create the set of derived
% camera parameters. These steps must be run in the specified order.

% Housekeeping
clear all
close all

defineDarkSignal
defineFullWellCapacityEffect
defineFlatFieldingFunction
defineRadiometricWeights
% defineFisheyeCameraIntrinsics -- This is run in an interactive GUI
defineCameraToVisualAngles
defineAprilTagSize
% defineAprilTagParallax -- reads outdoor intermediate files (scene and world video); slow, rerun as recordings arrive
% defineSceneToWorldCameraGeometry -- reads walkOutdoor files (egocentric mapper output) and aprilTagParallax.mat
% defineVergenceBiasPrior -- reads intermediate files (scene video, eye data); slow, rerun as recordings arrive
% defineCameraClockAlignment -- pools the roll fits stored in the walkOutdoor processed files
defineAGCToIntegratedRadianceViaMacbeth
defineSensorToConeMapping
defineSensorToPhotoreceptorMatrix
defineMinispectSensitivity       % derived/ASM7341_spectralSensitivity_numeric.mat
defineMinispectRadianceWeights   % needs the sensitivity file
defineMinispectSpectralPrior     % needs Psychtoolbox-3.0.19.16 on the path
defineEyeModelParameters         % eye-movement model settings (set in visualDietAnalysis)
defineNeonLensPower              % spectacle lenses per participant (data/neonLenses)

% We can define the AGC -> integrated radiance conversion using either:
%{
    defineAGCToIntegratedRadianceViaSphere
    defineAGCToIntegratedRadianceViaMacbeth
%}
% The first of these has a stronger theoretical motivation. The definition
% via sphere assumes a fixed -1 (log) slope between integrated radiance and
% camera sensitivity, and then derives the intercept from an analysis of
% calibration measurements made in the the light integrating sphere.
%
% The second routine conducts a search across possible function parameters
% to find the conversion that best aligns the set of measured radiance
% values from the macbeth color checker in different environments to the
% predicted radiance as measured with the PR670.