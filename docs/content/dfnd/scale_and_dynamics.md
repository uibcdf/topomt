# Probe scale, persistence and changing structures

Changing the probe and moving the atoms are different experiments. DFND's data
model separates the retained geometry from query-dependent states so that each
experiment can be described without confusing their identities.

## One geometry, several probes

For fixed coordinates, radii and mesh configuration, residence and gate
capacities are cached. A new probe query recomputes states, transit edges,
components, boundaries and derived records. It does not need to rebuild the
Delaunay mesh.

For the physical reference, if $p_2\ge p_1$, then $F_{p_2}\subseteq F_{p_1}$.
With fixed threshold policies, the discrete resident/admitted-contact and finite
transit availability are also nested as the probe grows. Components can split
or disappear, so their **count** need not decrease monotonically. A split can
increase the count even as the admitted set shrinks.

This statement fixes geometry and policies. Changing atom radii, coordinates,
intrusion policy or tolerances at the same time is not the same nesting test.

## Query reuse in the public result

Given a promoted result `topography`, use an explicit quantity:

```python
from topomt import pyunitwizard as puw

larger = topography.dfnd.at_probe(puw.quantity(1.7, 'angstroms'))
assert larger.network is topography.dfnd.network
```

`larger` is a new **DFNDData** result sharing protected geometry. It is not a new
promoted Topography, and it does not mutate the old Topography's features. Use a
new public analysis when separately promoted feature sets are required. The
[worked example](worked_tetrahedron.md) demonstrates both operations.

Sharing geometry still leaves per-query records and components in memory.
Retain only the queries needed by the analysis.

## Escape from one fixed position

Use `topography.get_probe_access_profile(position, probe_radii=radii)`
on a DFND `shared_faces` result. The [tube example](../user/reading_topography.md#does-a-larger-probe-still-have-a-way-out)
keeps the starting position $x$ fixed in the captured frame. Supply a
three-coordinate length quantity and a vector of distinct nonnegative
lengths. The method samples just those radii in increasing order.
Omit `probe_radii` to inspect only the captured probe.

Two different limits matter. At $x$, strict fit requires
$p < c(x) = \min_i(\lVert x-a_i\rVert-R_i)$ over **all** atoms in
the selection. `fit_limit_interval` bounds that signed clearance in nm.
For escape, the center must also have a continuous free path to a hull
opening. Read `samples` before interpreting `escape`.

| Access | Interpretation at this radius |
| --- | --- |
| `open` | The probe fits and can reach every opening listed for its finite component. |
| `enclosed` | It fits and has no exit. The openings table is empty. |
| `excluded` | The center is in the hull but the probe touches or overlaps an atom. |
| `outside` | The point is outside the atomic-center hull. |
| `unresolved` | DFND could not establish membership. Inspect `reason`. |

`escape` gives the largest sampled open radius and the smallest
sampled enclosed radius. With both endpoints, `bracketed` locates the
loss of access between them. With only one, `lower_bound_only` or
`upper_bound_only` says which bound is available. A probe that starts
enclosed may never have had an exit. With neither bound the status is
`unresolved` or `outside`.

Suppose the first enclosed sample is at $e$ and the lower clearance
bound is $l>e$. Every radius in $[e,l)$ still fits here. Any path to
the exterior at that larger radius would also work at $e$, which
contradicts enclosure. This gives `enclosed_interval`, even between
samples. `None` means no positive interval was established. This
argument says nothing about the size or shape of the rest of the cavity.

Each new radius reuses the atomic mesh and runs one strict query with
one worker. Only `from_capture=True` refers to the original feature
registry. Use each row's `result_key` when interpreting its IDs.
Physical openings survive a reporting filter or a missing `Mouth`
label. A missing table (`None`) means there is no assigned component.
The [opened shell](../benchlab/synthetic/shell_with_opening/index.md#how-long-does-the-center-stay-enclosed)
illustrates the distinction between the two limits.

## Follow a chamber across probe radii

On a fixed atomic model, every connected free region at a larger probe
radius lies inside one region at a smaller radius. A free point taken from
the first region identifies which region contains it at the next cut. The
same reasoning on the hull surface tracks each connected opening. Following
the two kinds of connection separately lets two chambers each reach the
exterior while remaining separated inside the hull.

In the [two-chamber tube](../benchlab/synthetic/two_chamber_tube/index.md),
the sampled tree first shows an opening on each chamber. At a smaller
probe radius it shows the two branches joining while both mouths persist.
In the [sealed dumbbell](../benchlab/synthetic/dumbbell/index.md), the anchors
also join, but both remain enclosed. The bounds come from observations at
the tested radii. Additional events between successive cuts can require
finer sampling or an independent geometric proof.

## How much space becomes reachable?

Choose a destination, such as a mouth or a point inside a chamber. As the
probe shrinks, some positions can accommodate it for the first time. Other
positions already accommodated the larger probe and acquire a path to the
destination. A radius sweep can distinguish these contributions. Every region
that reaches several mouths counts once when the destination is any mouth.
You can also measure positions in one section of a chamber while allowing
their paths to cross the rest of the hull.

In the opened shell, reducing the radius from 3 to 1.4 Å gives a mouth
access to 110.1056 Å³ of newly habitable space **and** 9.8284 Å³ of
previously enclosed space. A probe placed at the chamber center at 3 Å could
already explore that second volume. The [BenchLab notebook](../benchlab/synthetic/shell_with_opening/access_volumes.ipynb)
shows both choices of destination, the branch volumes and their precision on
the fixed atomic model.

Plotting volume (Å³) against probe radius (Å) makes a closing mouth visible.
The [shell curve](../benchlab/synthetic/shell_with_opening/index.md#how-much-space-gains-an-exit)
samples seven radii. A whole-hull view asks how much of the system a probe can
explore. A fixed spatial selection asks how much of that volume falls in a
particular region, with every surrounding atom still present. Removing atoms
before building the hull defines a different molecular system and can open
routes that the original system closes.

On a fixed selection, the drop between two radii measures exactly the volume
of positions that lost access over that interval. At any one radius, the
vertical gap between habitable and reachable volume measures all the enclosed
space in the selection. The shaded ranges on the shell plot use monotonicity to bound the
unmeasured radii between successive points.

Choosing a particular mouth can reveal two different access thresholds for
the same volume. In the [chamber with unequal necks](../benchlab/synthetic/chamber_with_unequal_necks/index.md),
a 2.32 Å probe fits in both halves of the chamber and can reach the left
mouth from either half. The right mouth is open at the same radius, but
its interior neck blocks every route from the chamber. At 1.84 Å each
mouth reaches the same 8.8357 Å³. The total reachable from either mouth
counts that space once.

## Three persistence axes

| Axis | What is varied | What it describes |
| --- | --- | --- |
| Capacity hierarchy | Internal capacities within the current component/query | Ranked chamber/throat structure. |
| Probe scale | Probe radius on fixed geometry | Robustness, splitting, loss of residence and changes of access/name. |
| Time or structural ensemble | Coordinates, and possibly Delaunay support | Correspondence, lifetimes and structural events. |

A merge tree from one query is not the complete future event history of a probe
sweep. Component membership, contact clusters and residence can change. Cached
capacities provide the ingredients for new queries, not every catalog transition
without recomputing those relationships.

## Existing matching and tracks

`topomt.dfnd.lineage.match_results` compares components through exact
`support_key` equality and, when support differs, lining-atom Jaccard overlap.
`assign_tracks` chains pairwise correspondences into one-to-one tracks and
birth/death/split/merge events. These are implemented post-processing helpers.
Both helpers default to `min_jaccard=0.2`; it is an explicit helper argument,
not a `DFNDQuery` parameter or a calibrated biological identity threshold.

An exact support match is strong evidence of equal tetrahedral support on the
same atom-index substrate. It is not equality of coordinates or proof of an
unchanged physical shape. Lining overlap is an explicit correspondence heuristic
and can be ambiguous when adjacent regions share many atoms.

### What survives a change of frame in the shared-face query?

Every solid cell keeps the four source atom indices, including a cell with
two separate passages. A local region in an unsplit cell has the ordinary
tetrahedral support key. In a split cell, its key also includes the three-atom
faces of the exits it reaches, with multiplicity. When that signature
distinguishes siblings, rigid translation preserves the key. If two siblings
reach identical sets of face patches by carrier and multiplicity, DFND also
uses a geometric witness to distinguish them in that frame. Such a node carries
`support_basis='frame_witness'`. Its coordinates or integer ID alone cannot
assign its successor.

A public component retains `carrier_support_key`, `support_key` and its
constituent `region_ids`. A controlled four-frame, fixed-probe sequence opens,
closes and reopens a connection in the six-atom geometry. The physical component
counts are 1, 2, 2 and 1. A rigid translation between the two middle frames
preserves both region correspondences. The existing tracking helper records
one split and one merge on this sequence. A five-atom bipyramid also tests a
change from three Delaunay tetrahedra to two. The independent whole-hull
reference finds one region and one opening on either side of the change.
Matching the five supporting atoms preserves the track. A separate six-particle
OpenMM control evaluates the network from a positions reporter during
integration and detects a gate closure at the fourth sampled step. Symmetric
exit signatures and more complex Delaunay flips still need independent checks
before interpreting automatic assignments in a trajectory. Lining-atom overlap
can suggest more than one successor.

## When atoms move

Delaunay cells can flip under coordinate changes, especially near cospherical
arrangements. A changed support digest does not necessarily mean a biological
site died. Conversely, reusing `WET-1` across frames does not prove continuity:
it is a size-ranked local label.

Frame-by-frame analysis needs consistent atom correspondence, explicit sampling
times and an event/matching policy. Flicker near numerical thresholds must be
distinguished from a physical opening. Optional temporal smoothing would be a
declared downstream operation, not a hidden modification of the static detector.

The helpers do not by themselves qualify a complete molecular-dynamics pipeline,
periodic transport or a kinetic interpretation. Temporal geometry can motivate
a gating hypothesis; rates, occupancy probabilities and biological function
require additional models and evidence.
