# Dual-camera geometry

Dimensioned CAD drawings of the spectacle frame, the Pupil Labs Neon module
and the world-camera housing, as worn in the light logger. They give the
position of the world-camera lens relative to the Neon scene-camera lens.
`defineSceneToWorldCameraGeometry.m` reads its lens offset from them and
writes `derived/sceneToWorldCameraGeometry.mat`.

- `sideView.png`: side view, the frame facing left.
- `partialProfile.png`: the same dimensions on a three-quarter view.

## What the drawings give

Dimensions in parentheses are reference dimensions, in mm, in the drawing's
frame: horizontal runs along the temple arms, vertical is perpendicular to
it, in the sagittal plane.

- **Lens offset:** the world-camera lens centre is **16.1 mm forward** and
  **19.4 mm up** of the Neon scene-camera lens centre. Each lens centre is
  the midpoint of the two marked points on its aperture. There is no
  sideways offset: both lenses lie on the midline.
- **Angles:** the rays meet at a point in front of the frame. Between
  neighbouring rays they are 10.0°, 6.6° and 5.4°, so the uppermost ray,
  through the world-camera lens, is 22.0° below the temple-arm horizontal.
  The next ray, through the Neon lens, is 12.0° below it.

## Caveat: the Neon camera's own tilt

The Neon scene camera can sit at an angle to the spectacle frame, so the
12.0° line need not be the Neon camera's optical axis. The relative
rotation between the two cameras is therefore taken from gaze data, not
from these drawings. Only the lens offset's direction comes from here: its
length is scaled (by 0.796 in version 2) to match the parallax measured at
the AprilTag that opens every recording (see `derived/README.md`). To express the
offset in the Neon scene-camera frame, it is rotated by the Neon camera's
pitch relative to the drawing horizontal, which is the world camera's
22.0° minus the fitted relative pitch between the cameras. The result
barely depends on that pitch: 12.0° gives (0, −22.3, +11.7) mm, and the
fitted 13.6° gives (0, −22.6, +11.1) mm (x right, y down, z forward).

The drawings show only the vertical plane. Any sideways rotation (yaw)
between the cameras comes from the gaze data.
