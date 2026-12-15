# Wet and dry contacts, coast and probe reach

**Design review in progress, 15 December 2026.** [Forgejo #180](https://git.uibcdf.org/MolI/topomt/issues/180)
owns the [wall decision](../pending_proposals/dfnd_channel_wall_evidence.md).
This note records the hypotheses and counterexamples before a decision.
The observations use `d4527e8`. The native policies, names, feature
catalog and both plan counts remain unchanged.

A probe can extend into a dry tetrahedron while its center stays on the
wet side. What should we record when that happens? We need four answers.

| Question | Object to inspect | Evidence needed |
| --- | --- | --- |
| Which cells touch? | Mesh at a fixed frame | Common polygon, line, point or empty intersection |
| Where can the center travel? | Connected free regions at radius $p$ | A common free patch and its owners on both sides |
| Where can the body reach? | A specified set of allowed centers | Intersection of their swept balls with the specified support |
| What confines the passage? | Local geometry along a route | Enclosure, escape and bypass tested over a stated extent |

The [tube and groove](passage_banks.md) motivate the last distinction.
In the tube, six blocked chords admit detours inside 11 Å of lateral
enclosure. The groove admits upward escape along the same length.
Neither a detour nor the number of dry components settles the family.

## One geometry for the two sides

Fix the atomic centers $a_i$, radii $R_i$, frame, units, finite hull
$H$ and probe radius $p>0$. Use all atoms, including nonvertices.
Under strict `shared_faces` the permitted centers form

$$
 U_p=\{x\in H:\ \|x-a_i\|>R_i+p\quad\text{for every }i\}.
$$

A full-dimensional carrier $T$ is wet (W) if its interior contains
a free center. Each connected local region gives a node. A fully dry
carrier (D) has none and remains a dry node even when isolated. Preserve
the four source atoms in both cases. A flat simplex has no volume and
belongs to neither set. Keep its mesh identity for diagnostics.
An exterior opening records contact with OCEAN. Paths outside the hull
do not merge finite components. A native component can support several
findings. Registration of a topographic feature is a separate decision.

**Candidate rule.** Use one geometric subdivision of the common support
for both sides. Start with identical triangles. For coplanar triangles
facing one another across different diagonals, intersect them in their
plane. Retain every polygon $P$ of positive area once, with links back
to both original faces. Verify disjoint interiors, coverage and area on
each side. Distinguish actual hull faces from unmatched interior faces.
Reject inconsistent coverage. Keep line and point contacts separately.
A flat intermediate simplex cannot establish a passage or a wall.

The [wet implementation](../../topomt/dfnd/region_graph.py) already uses
[common subdivisions](../../topomt/dfnd/core/mesh_seams.py). Reuse this
geometry including blocked pieces when evaluating dry contacts. Cache it
only for a fixed mesh and frame. Recompute free patches and owners at
each radius. Keep native dry adjacency by shared atom triple and the
optional edge grouping available as controls.

| Incidence on $P$ | Center connectivity | Additional evidence to retain |
| --- | --- | --- |
| W–W | Join the two local owners of each connected free patch | Preserve parallel patches and the blocked remainder. A blocked piece alone cannot establish a septum or constriction. |
| W–D | Always blocked | Candidate shore. Test body reach separately for each local wet region. |
| D–D | Always blocked | Candidate dry adjacency by positive area, with the source of each contact. |
| W–hull | Free patches contribute to openings | Keep blocked portions and the opening owners. |
| D–hull | No exit | Exposure of a dry carrier at the hull. |

A strictly free point on the relative interior of $P$ has a free
neighborhood intersecting both full-dimensional cells. This proves the
W–D rule. It also explains why two permeable triangles can have an
impermeable overlap. The free parts must meet **on their overlap**.
A line or a point gives no direct face transition. A path around it
through other regions can still exist.

Retain frame, policy, probe and model identity, oriented carrier and
face pairs, polygon coordinates and area with units, free patch IDs,
incident region IDs where known and evidence for unresolved ownership.
A single face may cover several neighbors and several regions. The
volume of D cells accounts for only part of physical exclusion. W cells
can contain substantial excluded volume too.

## Which names carry over?

- **Coast** describes a carrier. Count original faces with at least
  one free patch. Zero gives `sealed`, one to three `coast` and four
  `open`. A split face still counts once. Strict combinations are
  `wet_open`, `wet_coast`, `wet_sealed` and `dry_sealed`. Check
  `no_volume` before interpreting a flat row's combined label.
- **Shore and beach** in [local capacity](taxonomy_architecture_decision.md#61-coast-shore-and-beach)
  distinguish blocked and admitted wet–bank face incidences. Local
  residence and transit use different tests. A nonresident carrier can
  have permeable faces. This explains `dry_coast` and the historical
  `beach_pocket` proxy in the [metrics contract](metrics_contract.md).
- **Open question for strict results.** We could call each W–D polygon
  a shore and mark the subset reached by the body as beach. This makes
  beach a subset of shore, whereas the old labels are exclusive. Prefer
  explicit descriptions of adjacency and body reach during evaluation.
  Keep the old names scoped to their policy until we agree on terminology.

**Do not use coast as a filter for W–D contacts.** A sealed wet cell
can border a dry cell. Conversely, the single regular tetrahedron can
be wet and sealed with every face on the hull and no dry neighbor.
A carrier with mixed permeability can also face only wet cells or the
hull. Determine adjacency and permeability independently.

Two [regression cases](../../tests/test_dfnd_shared_faces.py) separate
carrier class from connectivity. The regular tetrahedron passes from
`wet_open` through `wet_sealed` to `dry_sealed` at 1.2, 1.4 and 1.7 Å.
In `separated_gates` the cell with atoms 0, 1, 2, 4 stays `wet_open`
from 1.0 to 1.4 Å. One region becomes two, each incident on three
faces. An open carrier cannot guarantee passage between any chosen pair.

## A test for local body reach

Take one local region $C_T$ inside the wet carrier next to $P$.
For an open ball $B^\circ(x,p)$, define the reached part of the face by

$$
 A_p(C_T,P)=\operatorname{relint}P\ \cap
 \bigcup_{x\in C_T}B^\circ(x,p),\qquad
 d=\inf_{x\in C_T,\ y\in\operatorname{relint}P}\|x-y\|.
$$

- If $d<p$, the body reaches positive area and extends into a
  positive volume on the dry side. A strictly covered interior point
  of the polygon has a small covered ball around it.
- If $d=p$, the threshold has no strict reach. An infimum may be
  unattained. Equality alone cannot establish an actual tangent pose.
- If $d>p$, a gap remains. A certified lower bound at least $p$
  excludes strict reach even if the exact gap is unknown. A failed
  witness search leaves the result **unresolved**.

**Consistency across radii.** A useful check follows for any fixed
point $y$ of this face covered at $p$. For $0<q<p$, move the
center $x$ to $x'=y+(q/p)(x-y)$. This moves it less than $p-q$.
The entire segment remains strictly free at $q$ by the triangle
inequality and stays inside $T$ by convexity. Now $\|x'-y\|<q$.
Thus the containing region at the smaller radius still covers $y$.
Compare the same support and follow region inclusion through mergers.
The neighbor may itself become wet. Counts of W–D polygons, region
IDs and counts of openings have no such guarantee.

For an entire finite component $C$, a different measurement is
$\operatorname{vol}(\operatorname{int}D\cap\bigcup_{x\in C}B^\circ(x,p))$.
Centers farther away can contribute. Take unions before adding areas
or volumes across overlapping sweeps. Distinguish a possible placement
in a void from arrival through an opening. Body reach creates no center
edge. A claim of atom contact needs separate evidence on the exposed
atomic surface and an explicit limiting convention. Keep the expanded
spherical wall used for center clearance distinct from both surfaces.

## Five atoms give a threshold we can solve

Use $u=1/16$ nm. Lengths in this example are in units of $u$.
The base vertices are $(3,4,0),(3,-4,0),(-5,0,0)$. Add tips
$(0,0,12)$ and $(0,0,-3)$. Each atomic radius is $5/2$.
The mesh has two tetrahedra with the base in common.

Write a center as $(v,z)$. Its planar projection is inside the base.
For barycentric weights $\lambda_i$ of $v$ in the base and planar
vertices $b_i$, the weighted mean of squared distances to those atoms is
$25-\|v\|^2+z^2$. Here $\|b_i\|^2=25$ and $\sum_i\lambda_i b_i=v$. At least one
squared distance is at most $25+z^2$.
Every free center therefore satisfies

$$
 |z|>h=\sqrt{(5/2+p)^2-25}.
$$

For the five radii below, $3<h<5$. The lower cell is dry and the
base is blocked. On the axis, every $h<z<5$ clears the three base
atoms and both tips. Approaching $h$ proves $d=h$ for the upper
region reaching toward the origin. Hence $d^2-p^2=5(p-15/4)$.

| $p$ | $d^2$ | Strict body reach across base | Upper / lower regions | Hull openings |
| ---: | ---: | --- | ---: | ---: |
| 7/2 | 11 | Yes | 1 / 0 | 1 |
| 15/4 | 225/16 | Threshold, no | 1 / 0 | 1 |
| 31/8 | 1001/64 | Gap | 1 / 0 | 1 |
| 4 | 69/4 | Gap | 1 / 0 | 3 |
| 9/2 | 24 | Gap | 1 / 0 | 0 |

At $p=7/2$, the center $(0,0,27/8)$ covers the interior dry
point $(0,0,-1/16)$ at distance $55/16<p$. The first three
queries have identical component and opening counts. The larger
sphere loses reach because its allowed centers retreat from the base.

**Same center geometry, opposite reach.** In a separate control,
change every atomic radius from $5/2$ to $2$ and the last probe from
$9/2$ to $5$. Every expanded radius stays exactly $7$. The mesh,
permitted centers, free patches and distances remain identical. The
upper cell stays `wet_sealed` and the lower one `dry_sealed`.
Yet $9/2<\sqrt{24}<5$. The larger body now reaches across the base.
The center $(0,0,119/24)$ covers $(0,0,-1/48)$ at distance
$239/48<5$. This is a placement inside a void with no exterior access.
It rules out reconstructing body reach from the center graph alone.
The two atom models differ, so this comparison falls outside the
fixed-model nesting check.

**Check performed.** Use `DelaunayFlowNetwork.from_coordinates_and_radii`
with explicit nm quantities and `DFNDQuery` with `shared_faces`, Python
backend, one worker. The first four return `wet_coast` above. The last
row and its altered-radius control return `wet_sealed` above. All six
return `dry_sealed` below, one wet and one dry component. For each cell,
use all five atoms and exact rational nm inputs in the [reference
validator](physical_reference_validator_plan.md). Verify the
[power-cell certificate](../../devtools/reference_validator/power_cells.py)
with `verify`. The local region and connected boundary counts agree
with the table, with zero boundary patches below. The analytic argument
establishes body reach. The validator checked center geometry only.

This example is a candidate regression fixture. Freeze the rational
inputs, the threshold and the pair with identical expanded radii
before implementing a reach estimator.

## Further checks against the current implementation

These exploratory measurements ran in memory on the Python path.
The [passage study](passage_banks.md) has a saved replay. The additional
checks below still need independent fixtures before a rule can change.

### Change a diagonal while keeping the shape fixed

Use the square $(-1,-1),(1,-1),(1,1),(-1,1)$ at $z=0$, indexed
0 to 3, and tips $(0,0,\pm2)$. Use atomic radii 1 in the same units.
Supply both triangulations to `build_region_graph`. The upper pyramid
uses diagonal 02, the lower uses 02 or 13. Compare dry membership by
original triangles and by adding the overlaps from
[`_seams`](../../devtools/benchlab/passage_banks.py).

At $p=3/8,7/16,1/2$ both meshes give 1, 2 and 0 wet components,
respectively. At $1/2$ the four dry tetrahedra form one group by
triangle on matched diagonals and two on crossed diagonals. Adding
area contacts gives one in both. The [octahedron control](../../tests/test_passage_banks.py)
keeps opposite dry quarters sharing just an edge separate by area.
Demand invariance under equivalent subdivisions of the same support.
A different mesh can change which whole cells are dry.

### Follow the actual neighbor in the groove

Use `passage_banks._receive` on `surface_groove`. Build `boundary_faces`
incidences from **all** nonflat cells. Classify the 440 overlaps by
the owners' region lists. Rebuild wet components from the two-owner
patches, then include the free seam pairs. Compare the dry interface
targets with the resolved sides of the same source triangles.

| Probe (Å) | D / W / flat cells | Wet nodes | D–D / W–D / W–W overlaps | Free W–W overlaps | Wet components without / with seams |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1.4 | 675 / 62 / 176 | 64 | 395 / 22 / 23 | 20 | 4 / 1 |
| 2.2 | 704 / 33 / 176 | 33 | 421 / 12 / 7 | 6 | 4 / 1 |

At 1.4 Å two blocked W–W overlaps have permeable triangles on both
sides. Three wet triangles have both free parts and blocked W–D
pieces. At both radii, 164 D–D overlaps span different native face
components, joining the nine dry components into one.

**Inconsistency to discuss before implementation.** The
[dry interface builder](../../topomt/dfnd/graph.py) can assign
`resident_wall` and target `resident` to a `no_volume` neighbor.
For example, row 686 (atoms 195, 196, 219, 220) is flat. Rows 682, 687,
747 and 750 are dry and each reports a resident across that row.
Use atom sets for replay since row numbers refer to this mesh only.

| Probe (Å) | Dry incidences targeting flat rows | D only | Hull | W only | Both D and W on different pieces |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1.4 | 530 | 393 | 124 | 9 | 4 |
| 2.2 | 554 | 420 | 127 | 5 | 2 |

Several incidences may describe the same physical support. A mixed target
cannot be repaired by replacing one neighbor ID with another.
Audit lining, dry depth and `n_wall_faces` separately. The last count
participates in the `Percolating` decision. The table establishes no
change to the public classification.

### Compare legacy beach labels with body witnesses

At 1.4 Å compare strict queries with `local_capacity` on the same
networks, `with_connectors`, `flag_only` and `physical_boundary=False`
on the local path. Use the two [passage inputs](../../devtools/benchlab/passage_banks.py)
and default `two_blocks_interface_slabs()` with its 100 centers.
Match original face labels by sorted source triples. Count each strict
W–D polygon once, including pieces from different diagonals.

| Case | Local beaches | Of these W–D / D–D | All strict W–D polygons | Reached at least | Witnesses by local beach / shore / other |
| --- | ---: | ---: | ---: | ---: | ---: |
| Surface groove | 25 | 8 / 17 | 74 | 8 | 2 / 1 / 5 |
| Straight narrow dense tube | 41 | 13 / 28 | 76 | 38 | 13 / 16 / 9 |
| Two interface slabs | 29 | 8 / 21 | 112 | 5 | 2 / 3 / 0 |

All 95 local beaches were covered by closed expanded atom balls in
the strict model. Check each triangle with [`_cover_triangle`](../../devtools/benchlab/lateral_barrier.py)
using all atoms and maximum depth 14. The body reached at least 17
local beach and 20 local shore incidences. A local label alone cannot
decide either strict center passage or body reach.

For each adjacent wet node, try its node, patch and seam witnesses.
Use exact rational comparisons on the received coordinates. Verify
strict clearance against all atoms. Find the closest point of the closed
polygon by plane projection or edge minimization. A distance strictly
below $p$ also permits a nearby point in the relative interior.
As an extra check move both points towards their respective cell
barycenters by fractions $2^{-k}$ for $k=8,16,32,64,128$ until
strict cell interiors, center clearance and distance below $p$ hold.
This search gives lower counts only. It measures neither the reached
area nor the amount of swept volume.

## Order of review and conditions for acceptance

1. Freeze the two triangulations, line-only, vertex-only, isolated and
   flat controls. Check coverage, orientation, reciprocity, hull and
   total area. Preserve wet region ownership, parallel links, openings
   and both native dry graphs. Resolve the flat target discrepancy with
   the maintainer before changing any adjacency or interface builder.
2. Test the five-atom threshold, split regions and nonvertex blockers.
   Require a bound or a witness per requested support. Test nesting on
   a fixed face across radii, union under subdivision and overlapping
   sweeps, and access from a sealed region. Keep missing measurements
   distinct from zero. Compute body reach on demand.
3. Decide how to name strict contact after inspecting the controls.
   Check the native lining and depth records, `coast_faces`, the
   `beach_pocket` proxy, `accessible_atom_indices` and viewer selections
   keyed by face ID. The [strict path](../../topomt/dfnd/components.py)
   skips legacy enrichments. An empty compatibility field supplies no
   physical absence certificate.
4. Compare local exposure and actual curved walls on the tube, groove
   and paired lattices. Review any consequence for `Percolating`,
   `Channel` or another topographic feature with the maintainer.
   Carry disjoint route volumes and wall ownership into [spatial step
   4](spatial_characterization_itinerary.md#4-follow-a-corridor) under
   [#179](https://git.uibcdf.org/MolI/topomt/issues/179). Leave #180
   open while the wall and catalog decision is pending.
