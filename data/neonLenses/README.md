# Spectacle lenses worn in the Neon frame

`lensesWornInRecording.csv`: one row per participant with data (33), the
corrective lenses worn during the recordings. `defineNeonLensPower.m`
reads it and writes `derived/neonLensPower.mat`, from which the eye
processing (`processEyeData.m`, `eyeDataProcessing.py`) takes each
participant's lens power for the spectacle-lens gaze correction.

| Column | Meaning |
|---|---|
| `subject` | FLIC ID |
| `lensInRecording` | `spectacle` (prescription lenses in the Neon frame), `contact` or `none` |
| `neonLensLeftD`, `neonLensRightD` | spherical power of the Neon lenses, dioptres (NaN unless `spectacle`) |
| `basis` | `recorded` (entered on the participant sheet as used in recording) or `confirmed` (blank or unclear on the sheet, confirmed by the experimenter on 26 Dec 2026) |

Counts: 12 `spectacle` (−0.5 to −5.5 D, all minus), 5 `contact`, 16
`none`. Contact lenses need no correction.

Source: visualDietAnalysis handoff `2026-12-26_spectacleLenses.md`
(table made by its `makeLensSummary.m` from the lens columns of the
participant summary sheet only). The handoff's free-text `note` column is
left out here.
