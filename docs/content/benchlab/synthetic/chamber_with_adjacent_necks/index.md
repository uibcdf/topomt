# A chamber with adjacent unequal necks

In the [serial-neck channel](../chamber_with_serial_necks/index.md), a
regular east section separates the chamber window from a narrower
downstream neck. This variant places the narrower neck at that regular
section. The chamber window stays **2.5 Å** from the center and the
narrower neck moves to **5.0 Å**. Four pairs of wall radii are exchanged.
The 108 atom centers, their IDs and the other radii are preserved.

## The chamber is accessible through its first window

At the 0.9375 Å probe, exact paths reach all four mouths from the center.
The independent verifier finds one free region with four windows in the
reference box and one free region with four exterior mouths in the hull.
The strict Python DFN agrees. `Topography` records one `Channel` and four
`Mouth` children.

The maximum fitting probe radii at the two planes have exact contact
thresholds of **1.25 Å** at the chamber window and **1.09375 Å** at the
distal neck. The axial center is free below the respective threshold.
Rational tiles contained in expanded atoms cover the full plane at
contact. At 1.171875 Å an exact path still reaches the first window from
the center and the entire distal plane is blocked. At the study probe,
15 connected whole DFN regions reproduce the registered chamber volume
of about 16.555093 Å³ with zero symmetric difference.

## The same rule fails in two ways

Both geometries use the same [registered rule](protocol.md), a station
step of 0.3125 Å and an acceptance tolerance of half a step. The table
shows the east arm. Each entry is the selected distance from the center.
The independently registered window is at 2.5 Å in both systems.

| Geometry | Outward grid shift | First radius minimum (Å) | Area rule (Å) |
| --- | ---: | --- | --- |
| Separated necks | 0 | 2.500000 | 2.500000 |
| Separated necks | 0.078125 Å | 2.578125 | 2.578125 |
| Separated necks | 0.15625 Å | Unresolved | Unresolved |
| Adjacent necks | 0 | 2.500000 | 5.000000 |
| Adjacent necks | 0.078125 Å | 2.578125 | 5.078125 |
| Adjacent necks | 0.15625 Å | Unresolved | Unresolved |

With the original or quarter-step grid, the area rule skips the
proximal east window only in the adjacent-neck geometry. At the
half-step shift, the clearance bounds overlap for two neighboring
samples at each east minimum. The closest pair to the chamber is
at 2.34375 and 2.65625 Å. That pair is below both flanking samples.
The strict sampled rule abstains on all eight arm evaluations at this
shift. Across both geometries and all phases, the first radius minimum
recovers 16 of 24 boundaries within tolerance. The area rule recovers
14, chooses the wrong neck twice and leaves eight unresolved.

## A different area factor cannot fix both controls

An additional check compares the aligned east sections with the earlier
[moved-neck control](../chamber_with_asymmetric_necks/index.md). In that
control, the first minimum should be skipped and the second defines the
chamber boundary. The area ratio of the first to second section lies
between 3.532 and 3.753. In the adjacent-neck case, that ratio lies
between 3.884 and 4.291 and the first section should be kept. Any factor
low enough to skip the moved-neck first section would also skip the
adjacent-neck first section. The exact, nonoverlapping bounds are in
the reference archive.

The [shifted neck plane](../chamber_with_shifted_neck_plane/index.md)
tests local refinement of paired minima. The [arm-width study](sustained_width.md)
tests the contrast between a chamber section and a longitudinal sample
of the arm. The adjacent and moved necks give separate checks for that
decision. [TopoMT #179](https://git.uibcdf.org/MolI/topomt/issues/179)

[Inspect the grid shifts and area comparison in Jupyter](inspect.ipynb).
{download}`Exact model <model_v1.json>` ·
{download}`Frozen predictions <predictions_v1.json.gz>` ·
{download}`Independent reference and scores <reference_v1.json.gz>`

Re-run the comparison from the repository root.

```sh
python -m devtools.benchlab.adjacent_chamber_necks predictions.json.gz
python -m devtools.benchlab.adjacent_chamber_necks reference.json.gz --reference predictions.json.gz
```

```{toctree}
:hidden:

protocol
refinement_protocol
sustained_width_protocol
sustained_width
inspect
```
