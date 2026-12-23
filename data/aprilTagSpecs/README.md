# AprilTag specifications

The AprilTag that an experimenter holds at the end of a tape measure at the
start of every recording. It is a near target of known size seen by both
the Neon scene camera and the world camera, so its hold measures the
parallax between the cameras at a known distance.

- `apriltags-a4.pdf`: the FIRST Tech Challenge CENTERSTAGE AprilTag set
  (version 1, 9 Sep 2023, A4). The tag used is family tag36h11, **ID 10**,
  the large tag on the Blue Alliance audience wall target page. Its printed
  size, the side of the black square (not the dotted outline or the paper),
  is **5 in (127 mm)**.
- `AprilTagInstructions.docx`: how the lab's tag board is made. The tag is
  printed at 100%; the fixation mark at 250%; both are taped to white
  poster board.
- `BestFixationMark.png`: the fixation mark on the other side of the board.

`defineAprilTagSize.m` records the size in `derived/aprilTagSize.mat`.
