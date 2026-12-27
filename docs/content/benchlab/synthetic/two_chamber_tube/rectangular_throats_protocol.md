# One certified axial cut and two competing cuts

Reserve these rectangular controls for the static containment check
in [TopoMT #179](https://git.uibcdf.org/MolI/topomt/issues/179) and
[#38](https://git.uibcdf.org/MolI/topomt/issues/38). Use the current
registration rule unchanged. The question is whether one transverse
throat separates exactly two capacity cores with a distinct original
Mouth on either side. This tests uniqueness within that definition.
Other planes can separate a tube at a fixed probe.

## Fixed geometry

All integers below are multiples of 1/256 nm. At each listed station
place four balls with centers at the corners of the rectangle
`(x, ±48, ±64)`. In increasing order of station, then of the two
transverse coordinates, assign consecutive source IDs starting at 0.
Use the closed hull of the centers, strict exclusion at contact and
the original radii at every probe.

| Tube | Stations and atomic radii in order |
| --- | --- |
| Single | (−64, 38), (16, 40), (80, 39) |
| Tied | (−64, 38), (−16, 40), (16, 40), (80, 39) |
| Unequal | (−64, 38), (−16, 39), (16, 40), (80, 39) |

Capture at 39. Every ring has transverse radius 80. Its own
station limits the permitted probe radius there to 80 minus
its atomic radius. Check that all other rings have positive slack
at that limit. Every transverse point can move toward the axis
without approaching the nearest site of any ring. On each lateral
face the squared distance to some corner is at most
`64² + 40² < (38 + 39)²`. Thus the centerline determines passage
and only the ends can open to the exterior.

## Predictions before running either solver

Compute all-atom references first. Check finite components, outlet
ownership and the axial witnesses at −40 and 48 and at −3 for
the central room of both four-ring tubes. Use the adjacent binary64
predecessor of each distinct interior closure radius in nm as a
passing control. The entries below give the number of exterior
openings of each surviving room in order of increasing x. A single
entry of 2 means that one region connects both ends.

| Probe | Single | Tied | Unequal |
| --- | --- | --- | --- |
| 39 and just below 40 | 2 | 2 | 2 |
| 40 | 1, 1 | 1, 0, 1 | 1, 1 |
| Just below 41 | | | 1, 1 |
| 41 | 1, 0 | 1, 0, 0 | 1, 0, 0 |
| 42 | 0, 0 | 0, 0 | 0, 0, 0 |
| 43 | 0, 0 | 0, 0 | 0, 0 |

At 42 the tied middle room has vanished. The unequal tube still
admits the center at −3. At 43 its two neighbors exclude the whole
middle interval. Treat an excluded center separately from a center
in an enclosed region.

## Acceptance on the captured Channel

At 39 measure the connected volume of each room by independently
clipping the box at every interior ring. Check both boundary patches
and the free area at each portal. Compare each measured volume with
the corresponding public extent and their sum with the parent.
Require overlapping bounds, width at most `1e-9 nm³` for individual
volumes and `1e-12 nm²` for the portal. Keep per-site contacts and
wall areas for the two admitted children.

Run both strict backends on SciPy/Qhull. Compare the wet and dry
graphs, opening assignments and public features across the sweep.
Match the exact throat positions, their limiting atoms, strict
passing and failing radii and adjacent core connectivity. On the
single tube register both children, verify the original mouths and
`part_of` supports, repeat registration and recover both children
from a saved capture under a different unit policy.

On both four-ring tubes expect three cores and two throats. Require
the two-child operation to abstain without changing the registry.
Measure the center between the two certified cuts on the parent.
The unequal tube checks the temptation to keep only the tightest
throat. Replay the [staggered alternatives](../chamber_with_four_windows/staggered_window.md)
as a separate ambiguity control. Keep every detector and admission
decision unchanged during this study.
