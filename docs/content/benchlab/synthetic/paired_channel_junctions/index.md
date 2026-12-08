# Two nearby junctions in one channel

Can four mouths be assigned to two local junctions? Start with the
[four-arm crossing](../four_arm_crossing/index.md). Move the northern arm
2.5 Å west and the southern arm 2.5 Å east of the original junction. The
east–west corridor now joins two three-way forks 5 Å apart. All four mouths
and the number and radii of atoms are preserved.

## The atomic reference

At a probe radius of 0.9375 Å the independent all-atom calculation finds
one connected component and four openings. Removing the two cubes of
half-width 1.25 Å centered on the forks separates four terminal arms and
one interior passage. The west and north arms meet the left cube, the
east and south arms meet the right, and the interior passage reaches both
cubes. Ten checked axial segments give continuous transit. Occupied
voxels and their diagonal contacts exclude shortcuts between the separated
arms. {download}`Atomic input <input_v1.json>`
· {download}`Checked whole-hull and local reference <reference_v1.json>`.

## What DFND recovers

The strict DFN has 52 wet regions in one component with four openings.
The graph procedure uses detours between mouth triples to grow candidate
junctions. Its first qualifying width keeps both junctions and the corridor
joining them. Only afterwards are the reference centers and mouth names
used to check which junction is which.

| Detour above each triple's minimum | Junctions and arms |
| ---: | --- |
| 0–1 hops | The candidate regions still leave alternative routes between terminal arms. |
| 2–3 hops | Two degree-three junctions with one internal corridor. West and north meet on the left, east and south on the right. |
| 4–5 hops | The growing bands have merged into a single degree-four zone. |
| 6 hops | The band touches a mouth and the scan ends. |

At the first qualifying width each band contains eight regions. Either
removal order leaves four per junction. The orders select different
regions, but each retained group supports the corresponding construction
center. The maximum witness displacement along any coordinate is 1.25 Å.
The supporting tetrahedra extend to 2.5 Å. This control resolves the two
forks at a specific graph scale and illustrates how widening the band
can erase an internal arm. [Shared experiment and selection rule](../four_arm_crossing/protocol.md)
· {download}`DFND graph, all widths and spatial comparisons <dfnd_v1.json>`.

To replay the independent reference and the native measurement from the checkout:

```bash
python -m devtools.benchlab.atomic_junction_reference paired_channel_junctions reference.json
python -m devtools.benchlab.atomic_junction_study paired_channel_junctions dfnd.json
```
