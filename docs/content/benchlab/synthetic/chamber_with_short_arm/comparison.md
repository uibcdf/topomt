# Can the terminal arm represent the chamber boundary?

The previous [width pilot](../chamber_with_adjacent_necks/sustained_width.md)
compared fixed planes with a terminal mean area. This study uses the
complete axial enclosures recovered from three station grids. It also
tests the mean on a short arm and an arm that narrows toward the mouth.

## From a position interval to an area interval

The expanded atoms project onto the transverse square as disks.
For an axial interval, the nearest approach of each atom gives a disk
that encloses its contribution at every section. Its farthest approach
gives a disk contained in that contribution at every section. Subtract
the respective unions from the square to bound its accessible area.
The bounds are evaluated independently on the retained pieces of the
position enclosure. For example, the first east section of the moved
control has **1.484–1.525 Å²** of accessible area across its enclosure,
and the first section of the adjacent control has **0.405–0.421 Å²**.

## Check the reference segment before using its mean

The sleeve begins beyond the last inferred constriction interval. The
reference verifier measures the free volume of each half separately.
The table shows the two mean free areas for the aligned grid at a
0.9375 Å probe. The reported window positions are representative
midpoints of the interval-valued results. All three station grids give
the same decisions in each system.

| East arm | Inner mean (Å²) | Outer mean (Å²) | Terminal readout | Using mean area alone (Å) | Requiring stability (Å) |
| --- | ---: | ---: | --- | ---: | ---: |
| Moved neck | 0.935 | 0.904 | Stable | 5.0 | 5.0 |
| Separated necks | 0.376 | 0.844 | Widens | 2.5 | Unresolved |
| Adjacent necks | 0.935 | 0.904 | Stable | 2.5 | 2.5 |
| Shifted neck plane | 0.935 | 0.904 | Stable | 2.734375 | 2.734375 |
| Short arm | 0.508 | 0.499 | Stable | 2.5 | 2.5 |
| Tapered arm | 0.361 | 0.192 | Narrows | 5.0 | Unresolved |

The short arm leaves a **1.230469 Å** terminal sleeve beyond the
inferred window. Its halves agree within the registered 10% tolerance.
The window interval contains the independently checked position at
2.5 Å. In the tapered arm, the two terminal means differ by about
61% of the whole mean. The mean alone puts the chamber boundary at
5 Å. The independent boundary is at 2.5 Å. Checking stability prevents
that wrong choice. It also leaves the separated-neck control unresolved
because the terminal sleeve begins just past the distal constriction and
widens again. A raw mean recovers that control.

Across the six arms and three grids, the raw mean gives 15 matched
boundaries and three misplaced boundaries. Checking stability gives
12 matched boundaries and six unresolved boundaries. It leaves no
misplaced selection in this panel. The check tests two equal halves
at one length scale. A different arm profile or probe can give a
different result.

The next test can try an arm reference that varies along the corridor.
Compare a gap between a local bottleneck and a wider shaft with the
continuous change in width of a tapered arm. Keep the short-arm and
separated-neck results as checks on reference selection.
[TopoMT #179](https://git.uibcdf.org/MolI/topomt/issues/179)

[Compare the two new arms in Jupyter](inspect.ipynb).

Re-run the comparison from the repository root.

```sh
python -m devtools.benchlab.chamber_arm_reference locations.json.gz
python -m devtools.benchlab.chamber_arm_reference measurements.json.gz --measure locations.json.gz
python -m devtools.benchlab.chamber_arm_reference evaluation.json.gz --evaluate measurements.json.gz
```
