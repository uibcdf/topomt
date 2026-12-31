# Where is the volume without a shape assignment?

At 1.25 Å, the L-shaped trench has one connected pocket and two
[measured runs](transverse_support.md), a cleft in the narrow arm and
a groove in the wide arm. Follow the unassigned parts through the
same planar passages used by the probe. A connected group can touch
one or both measured runs. Parts reaching the same original mouth
can still belong to different groups inside the hull.

The exact all-atom witnesses mark three locations in the remainder:
the end of the narrow arm, the unresolved turn between the measured
runs and the end of the wide arm. The witness identifies the group
it lies in. The volume reported for that group includes every
unassigned part reachable from it.

| Unassigned group | Adjacent measured support | Original cuts (Å³) | With the turn margin (Å³) |
| --- | --- | ---: | ---: |
| Narrow end | Cleft | 61.29 | 61.29 |
| Turn | Cleft and groove | 307.52 | 390.14 |
| Wide end | Groove | 251.28 | 251.28 |
| 18 small pieces without route witnesses | Groove | 1.09 | 1.09 |

The first three groups each meet the original mouth. Each small
piece shares a portal with the measured groove support. The table
summarizes volumes of connected free space for the probe center,
rounded separately.

## Check sensitivity near the turn

Place a new cut half a probe radius inside each run, measured from
its end facing the turn. First repeat the measured support rule
with the finer arrangement. Then withdraw support inside those
two slabs. The whole free volume in each slab has a separate
bound from the original lattice. Any other loss due to broken
connectivity is recorded separately. The two scenarios measure
how much depends on where the attribution ends.

| Scenario | Cleft only (%) | Groove only (%) | Both (%) | Unassigned (%) |
| --- | ---: | ---: | ---: | ---: |
| Original four cuts | 21.02 | 55.84 | 0.00 | 23.14 |
| Six cuts, sampling rule alone | 18.58 | 56.14 | 2.44 | 22.84 |
| Six cuts with a 0.625 Å margin on each side of the turn | 19.92 | 53.87 | 0.00 | 26.22 |

Both station sets give the same result within each scenario.
The two extra cuts alone allow the groove to claim 7.92 Å³
at the far end of the narrow arm, because the short slab next to
the turn can reach it at every sampled station. With the margin,
the groove no longer claims that volume and the extra unassigned
space joins the group containing the turn. The cleft still
recovers its entire clear prism and the groove still recovers
13/15 of its own. Both cuts account for the same total free volume
of 2684.74 Å³ and the same opening in the original sectors.

The support depends on how the measured run is subdivided. The
margin gives a conservative attribution on this control. Its
width and transfer to a different bend need separate evidence
before using it to delimit a topographic feature.

The [fixed-course transfer](../tapered_oblique_trench/index.md)
tests a second bend with a widening oblique arm and measures
both geometries using support windows independent of the extra cuts.

## Reproduce the experiment

The {download}`volume attribution receipt <extent_v1.json.gz>`
records the planes, original graphs, portals, volume intervals,
connected remainder groups and exact witnesses. Both layouts use
the original capture with strict Python and SciPy/Qhull.

```bash
out=$(mktemp -d)
python -m devtools.benchlab.bent_trench_extent "$out/extent_v1.json.gz"
```
