# How much of a wet node belongs to each room?

A probe of radius 2.15 Å can move through the waist of this tube.
Draw a plane across the waist and ask how much room the probe's
center has on the left. On one mesh we can add up whole nodes.
On a second mesh of **the same free space**, that recipe misses
or adds 0.035262 Å³. In the narrow case this amounts to 1.9% of
the left room. Where does the difference come from?

[Inspect the volumes node by node](inspect_throat_volumes.ipynb).
For a local replay, save the {download}`notebook <inspect_throat_volumes.ipynb>`
and the {download}`volume intervals and assignments <throat_volumes_v1.json.gz>`
in one directory. Only the drawing needs Matplotlib.

## Follow the central node

We reuse the [four-ring tube and its paired meshes](buried_split.md).
The earlier graph search supplied the radii. Here we supply a plane
at $x=-2.5$ Å and measure the volume available to the probe center
on either side inside the hull of the atom centers.

With 16 sites the plane follows tetrahedral faces. Adding four
buried sites leaves the free space unchanged, but now the plane
crosses a tetrahedron with vertices 16–19. At the starting radius,
its single wet node, 7, holds **0.035262 Å³ on each side** to the
precision shown. Including node 7 in the left room adds the right
share in excess. Excluding it misses the left share.

At the last connected sample the same choice remains. At the first
separated sample the tetrahedron holds two wet nodes. Following
containment from the starting probe, directly or through the
intermediate probe, gives the same descendants. Node 7 leads to the
left exit and node 8 to the right. Each can now be assigned in full.
Node numbers here refer to these specific graphs.

```{figure} throat_volumes.png
:alt: In the narrow tube the volume inside the central tetrahedron changes little at closure. The minimum error on the 20-site mesh drops to zero. On the 16-site mesh it stays zero.

The lower and upper probes bracket closure. The bars show just the
central tetrahedron on the 20-site mesh. The points measure the
best whole-node approximation to the complete left room.
```

## How much changes when the passage closes?

The two controls differ at the left end. Each row below gives
the physical volumes common to both meshes. The last column gives
the minimum misplaced volume on the **20-site** mesh. It is zero
on the 16-site mesh throughout. All volumes are in Å³.

| Control | Probe (Å) | Passage | Left | Right | Total | Misplaced |
| --- | ---: | --- | ---: | ---: | ---: | ---: |
| Narrow interval | 2.150000000 | Open | 1.84111447 | 26.31651747 | 28.15763195 | 0.03526180 |
| | 2.178300643 | Open | 1.56344836 | 24.40717128 | 25.97061964 | 0.01905381 |
| | 2.178301156 | Closed | 1.56344367 | 24.40713757 | 25.97058124 | 0 |
| Throat first | 2.150000000 | Open | 1.89300799 | 26.31651747 | 28.20952546 | 0.03526180 |
| | 2.178295517 | Open | 1.60899199 | 24.40750835 | 26.01650034 | 0.01905607 |
| | 2.178303719 | Closed | 1.60891505 | 24.40696904 | 26.01588409 | 0 |

Across the narrow bracket the probe loses just 0.000038400 Å³
of available volume, about 1.48 parts per million. Yet a probe
starting on the left loses every interior route to the right.
Both rooms still have an exit. The wider bracket spans a loss of
0.000616251 Å³. These are differences between sampled radii.
They do not imply a discontinuity in volume at the instant of closure.

A uniform preparation over all allowed centers puts 6.020066%
on the left just before the narrow closure and 6.020057% just
after. This is a geometric weight. Once the rooms separate, a
walker starting in one room cannot sample the other inside the hull.

## What did the measurements check?

For a node with left and right volumes $L_i,R_i$, the smaller share
is the least volume a whole-node decision can misplace. The
[extent comparison](../../../user/feature_extent.md) sums these
shares to give $E=\sum_i\min(L_i,R_i)$. This bound allows any set
of nodes. We also checked both choices for node 7. Each gives two
connected groups with the correct original exits. Their errors
agree with the bound to the displayed precision. The intervals
leave an exact tie undecided.

The [protocol](throat_volumes_protocol.md) fixes the predictions
and the ring coverage check. For each probe the strict Python DFN
and the reference validator agree on the connected regions and
their openings. Clipping an open tube creates a new boundary patch
on each half. We count only the original ends as exits.

Every node's two contributions recover its volume at that radius.
Direct integrals, sums over wet nodes and the separately constructed
reference have overlapping bounds together on both meshes for each
room and the whole hull. The two calculations share elementary
integration routines. A common numerical error could survive these
checks. The test establishes how to measure this supplied boundary.
Finding a chamber boundary automatically remains open.

The [signed moment experiment](../separated_gates/local_moments.md#does-the-answer-depend-on-the-triangulation)
checks where that volume lies on both meshes. It reuses all six
pairs of graphs and the same physical plane.

## Reproduce the comparison

The archive contains the received probe radii in nm, graph keys,
model hashes, volume intervals in nm³, terminal nodes and containment
maps. It also records the original search and protocol hashes. The
notebook checks each sum against the reference, bounds the log ratio
of the prepared weights and shows candidate errors above the minimum.

On one CPU the twelve observations took 99 seconds, including
the reference calculations, with peak resident memory below 163 MiB.
On a timed replay, the reference took 38.2 seconds and the volume
allocation and cut tests took 44.7 seconds. Rebuilding the graphs
at the saved radii took less than one second. These costs apply to
this small validation experiment.

Rebuild the observations from the source checkout with one worker.

```sh
python -m devtools.benchlab.throat_volumes measured.json.gz
python -m pytest -q tests/test_throat_volumes.py
```

```{toctree}
:hidden:

throat_volumes_protocol
inspect_throat_volumes
```
