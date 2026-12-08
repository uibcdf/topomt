# Find the central remnant without its window planes

Can the small-probe junction identify the central enclosed region among
the other voids that appear when the necks close? Can its descendants
locate the full extent of the chamber when the necks reopen? A remnant
can be correctly identified while its inferred boundary is inaccurate.
Measure these two outcomes separately.

## Fixed inputs and order of observation

Reuse the compact crossing and the wider chamber. A third, previously
unmeasured model reduces only the upper cap radius. The lower cap keeps
the crossing's radius, so contact excludes the origin at 1.25 Å. Shrinking
one cap nests its free space between those of the two known structures.
We predict that a graph-selected central remnant will still be found.
The terminal identities, four neck planes and origin are reserved for
evaluation. The selection receives the graph, its unlabeled openings and
the source atoms and witnesses needed to follow its regions.

Use the original eight radii, plus **1.4453125 and 1.9140625 Å** on all
three structures. These two probes were chosen from the earlier controls
to exercise fragmentation. Save the predictions for all three structures
before scoring against the separate all-atom reference for the new one-cap
geometry. [Atomic change and common probe schedule](lineage_input_v1.json)

## Selection on the DFN

1. At the smallest probe find the first qualifying terminal-triple detour
   band on the four-mouth component. Use its initial zone. Require one
   zone for this experiment and retain a missing or ambiguous result.
2. Increase the radius and select the first sampled cut at which that
   component has surviving descendants and all of them have lost their
   mouths. In these fixtures the open component spans the wet network.
   A direct transition to a dry hull supplies no remnant.
3. For each local wet region at a larger radius, locate its free witness
   in the smaller-probe DFN on the **same source tetrahedron**. The fixed
   atoms make the two habitable sets nested. One connected local region
   has a unique containing region at the smaller probe even if the
   tetrahedron contains multiple regions. Include shared-face and seam
   connectivity. An unresolved match withholds the affected inference.
4. Project every sealed component back to its footprint of original wet
   regions at the open radius. Pick a central candidate only if exactly
   one component's footprint touches the open junction zone. Retain the
   footprints of all competitors. Follow the chosen component through
   later cuts by witnessed inclusion, preserving every child of a split.
   This selection uses neither component size nor an origin witness.
5. Evaluate the original junction zone and the selected remnant's footprint.
   A third support contains the regions strictly closer in graph hops to
   that footprint than to the nearest competing footprint or mouth region.
   A fourth includes the distance ties. A shared source region may
   seed both sides. Report the tied IDs without an arbitrary tie-break.
   Repeat with the 1.25 Å cut omitted to test sensitivity to probe spacing.
   Keep both schedules regardless of their scores.

## Independent evaluation

Use full-hull and central-box all-atom topology and outward volume bounds.
After closure the certified neck planes separate inside from outside.
Check which selected components are inside, whether any central components
or volumes are missed, and when a selected lineage splits or vanishes.
Score every open support against the habitable volume between the registered
planes using captured, missed and excess volume, coverage and purity. Report
the independent reference precision and any unresolved split-carrier score.
The two existing structures are known controls. The one-cap result tests
transfer within this lattice family. A failure to improve the open extent
remains a result for joint review under [TopoMT #179](https://git.uibcdf.org/MolI/topomt/issues/179).
