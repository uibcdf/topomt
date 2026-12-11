# Which connections survive as the probe grows?

The [regional volume bounds](geometric_votes.md#what-can-whole-regions-recover-at-the-south-offset)
identify one wholly interior region omitted by the open chamber
selection in each displaced window. The chamber's sealed descendant
has already been independently located. This experiment asks whether
the omitted regions retain a connection to the chamber after they lose
connection to the competing seeds.

The [protocol](closing_connections_protocol.md) sweeps a fixed
Delaunay mesh from the open probe to the first registered sealed cut
in steps of 1/1024 nm. A free witness assigns each region in a later
cut to its original region. At each probe, a connection requires
a descendant of the region and a descendant of a seed in the same
current wet component. If a region splits, a path cannot jump from
one resulting component to another through their shared ancestry.
Mouth regions and the other sealed descendants contribute the
competing seeds.

Each interval gives the last sample at which an event was observed
and the first sample at which it was absent. A connection can also
persist to the end of the sweep. The candidate adds a region when its
last chamber connection is at a strictly larger sampled radius than
the first absence of its competing connection. The existing
independent volume references are used after recording the candidate.

## An interval can hide a testable separation

Python and Rust agree at all 255 cuts in the seven cases. On the
original grid, the two omitted chamber regions share the same result.
Their last chamber connection is at **1.259765625 Å**, which is also
the first sample without a competing connection. The intervals touch
and the strict rule adds no region on that grid. These are the only
two excluded regions with touching intervals in the seven cases.

The [registered midpoint check](closing_connections_refinement_protocol.md)
bisects each of those intervals once. The same rule then selects one
additional region at each offset. Both backends agree. The limiting
radii below are in Å. The bounds come from sampled passes and absences.

| Case | Region added | Loss of competing connection | Loss of chamber connection |
| --- | ---: | --- | --- |
| North offset | 4 | 1.250000–1.254883 | 1.264648–1.269531 |
| South offset | 8 | 1.250000–1.254883 | 1.259766–1.264648 |

The fully exterior controls adjacent to these boundaries remain
excluded. The south offset's region 3 and the north offset's region 9
retain their competing connection after losing the chamber connection.
In both offsets the added region eventually disappears before the
first registered sealed cut. The discriminating evidence comes from
its connectivity while it still exists.

## The recovered volumes

The added regions lie wholly within their respective central boxes.
Both connected selections attain their independently measured
whole-region minima. Total error is the central volume missed plus
the volume included outside the box.

| Case | Baseline error (Å³) | Refined error (Å³) |
| --- | ---: | ---: |
| North offset | 0.148340 | 0.026471 |
| South offset | 0.104584 | 0.016445 |
| Straight, long arm, moved neck and both elbows | 0 | 0 |

The rule passes the registered volume and connectivity comparison on
these seven cases after one refinement. A new geometry is needed to
test transfer of the adaptive procedure independently. Its chamber can
be measured using the same geometric references before comparing it
to the predicted support. The public chamber decision is tracked in
[TopoMT #179](https://git.uibcdf.org/MolI/topomt/issues/179).

At **1.259765625 Å** the all-atom validator independently enumerates
eight wet components in each hull. Every native component matches a
physical component by its free witnesses and exterior mouth counts.
The descendants of regions 4 and 8 are in their respective chamber
component at this cut. Descendants of the competing seeds are in
other components. This checks the sampled separation independently
of the DFN adjacency.

## Reproduce the comparison

The predictions retain the result identity and native wet inventories
at each cut, plus a bracket for every tracked region and adjacency.
The score archives compare the selected supports against the frozen
physical volumes. The independent endpoint check records the
component correspondence and topology certificate identities.

{download}`Original sweep <closing_connections_predictions_v1.json.gz>` · {download}`Original scores <closing_connections_scores_v1.json.gz>` · {download}`Refined sweep <closing_connections_refined_v1.json.gz>` · {download}`Refined scores <closing_connections_refined_scores_v1.json.gz>` · {download}`Independent endpoint check <closing_connections_reference_v1.json.gz>`

```{toctree}
:hidden:

closing_connections_protocol
closing_connections_refinement_protocol
```
