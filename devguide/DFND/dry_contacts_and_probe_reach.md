# Wet and dry contacts, coast and probe reach

**Evidence from the design review, 15 December 2026.** [Forgejo #180](https://git.uibcdf.org/MolI/topomt/issues/180)
owns the [wall decision](../pending_proposals/dfnd_channel_wall_evidence.md).
This record preserves the hypotheses, questions and observations before
the decision, using `d4527e8`. For current definitions, the new explicit
`positive_area` option, the opposite-vertex proof and the three-tiling
counterexample, follow the [strict contract](strict_contact_contract.md).
The wall and catalogue questions remain open.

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

The [contact controls](../../tests/test_dfnd_contact_controls.py) freeze
the six inputs, exact threshold and two interior witnesses. The tests
also certify the hull of all five centers independently of DFND and
check the local counts on each side. A general reach estimator remains
open.

## Further checks against the current implementation

The [passage study](passage_banks.md) has a saved replay. The small
synthetic controls and the four depth comparisons below now have
executable tests. The wider body witness survey remains exploratory.

### Change a diagonal while keeping the shape fixed

Use the square $(-1,-1),(1,-1),(1,1),(-1,1)$ at $z=0$, indexed
0 to 3, and tips $(0,0,\pm2)$. Use atomic radii 1 in the same units.
Supply both triangulations to `build_region_graph`. The upper pyramid
uses diagonal 02, the lower uses 02 or 13. Compare dry membership by
original triangles and by adding the overlaps from
[`_seams`](../../devtools/benchlab/passage_banks.py).

The [whole-hull check](../../tests/test_dfnd_contact_controls.py)
uses the exact power-cell validator on all six atoms. The validator
receives neither diagonal. Both strict backends on each supplied mesh
agree with these counts.

| Probe | Finite wet components | Openings | Free overlaps across crossed diagonals |
| ---: | ---: | ---: | ---: |
| 1/4 | 1 | 8 | 4 |
| 3/8 | 1 | 0 | 4 |
| 7/16 | 2 | 0 | 0 |
| 1/2 | 0 | 0 | 0 |

The first two rows connect all four pairs of opposite carriers across
the square. The third retains one sealed region on each side. At
$1/2$ the four dry tetrahedra form one group by
triangle on matched diagonals and two on crossed diagonals. Adding
area contacts gives one in both. The [octahedron control](../../tests/test_passage_banks.py)
keeps opposite dry quarters sharing just an edge separate by area.
Opposite octants sharing only a central vertex also stay separate.
These last two controls supply the dry subset explicitly.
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

### Which measurements depend on the flat neighbor?

The [contact replay](../../tests/test_dfnd_contact_review.py) resolves
the four triangles through atoms 195, 196, 219 and 220. Each has two
dry neighbors across its area. There is no wet carrier on the opposite
side of any of the four triangles. For the full comparison, reuse the
frozen passage inputs and the DFND subdivision operator. This part is a
sensitivity study of dry descriptors. The reference validator does
not certify a choice of dry graph.

Count each dry cell once per column. Compare the native
`dry_resident_lining` motif to cells sharing positive area with
any wet carrier. Compare `touches_hull` to geometrically exposed dry
cells. A dry cell can belong to both sets. Their union seeds the
[depth calculation](checkpoint_dry_interfaces_depth.md). A hull
contact says nothing about crossing into OCEAN.

| Case | Probe (Å) | Dry cells | Lining / facing W by area | Hull flag / hull by geometry | Depth zero before / after | Changed depths |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Groove | 1.4 | 675 | 451 / 59 | 242 / 335 | 582 / 377 | 227 |
| Groove | 2.2 | 704 | 461 / 37 | 242 / 338 | 597 / 374 | 248 |
| Tube | 1.4 | 402 | 58 / 58 | 37 / 37 | 92 / 92 | 0 |
| Tube | 1.2 | 388 | 66 / 66 | 36 / 36 | 98 / 98 | 0 |

**Separate the starting cells from the links.** Use the same dry
tetrahedra in four breadth-first searches. Start with a triangle link
for each shared dry face and depth zero on cells with fewer than four
dry face neighbors. Compare that baseline to the following choices.

1. Add positive-area dry links only. All distances stay identical,
   even where nine components merge. Both ends of every added link
   already have depth zero. A path using such a link can start at its
   far endpoint and omit the entire prefix.
2. Replace the starting cells with the geometric union above, keeping
   triangle links. In the groove some added links would now connect
   cells of positive depth. The old argument no longer applies.
3. Use both the geometric starting cells and the extra links. Compared
   with step 2, 59 and 68 groove cells get shorter paths at 1.4 and
   2.2 Å respectively. Compared with the original baseline, depths rise
   by one hop for 210 and 227 cells and by two for 17 and 21 cells.
   Neither tube depth map changes. These are graph distances on the
   given cells. A different mesh can change hop counts.

**What reaches the wet family decision?** All four queries have one
wet parent. Count original wet carrier faces with a hull or dry
neighbor and no free patch of the parent. This gives the native
`n_wall_faces` counts of 62 and 40 for the groove and 80 and 88 for
the tube in table order. Three further wet faces per groove query
have an admitted patch and a blocked piece facing a dry neighbor.
Thus a count can agree while omitting contact detail. There is no
observed family switch in this comparison.

### An open face can be unavailable to one parent

The [six-atom replay](../../tests/test_dfnd_contact_review.py) uses
[separated gates](../../docs/content/benchlab/synthetic/separated_gates/index.md)
at 1.4 Å. The validator certifies two finite components and two
boundary patches on the hull of the received centers. All four
tetrahedra are wet. Each of the twelve distinct triangles carries at
least one free patch. The two public `Pocket` records retain separate
region sets, even though both use carriers 0124 and 0135.

| Additional carrier in this parent | Boundary triangles whose free patches belong to the other parent | Native `n_wall_faces` |
| --- | --- | ---: |
| 0123 | 014 and 015 | 2 |
| 0145 | 012 and 013 | 2 |

Here each digit denotes one source atom. For example, the free gate
014 joins the region in 0124 on the 0145 side to 0145. The other
region in 0124 cannot use that gate. A global permeability test or a
count of dry neighbors alone would give zero for both parents and
lose the distinction that keeps them out of the `Percolating` override.
The validator checks connectivity. The family names and carrier
counts are observations of the current DFND catalogue.

For each incident region, ask first whether it owns a free patch
on the specified support. If it does not, distinguish a face blocked
for all centers from a face admitting only another region. Keep
this distinction when several regions of one carrier reconnect
elsewhere. A missed gate alone gives no physical wall area.

### Split regions on a subdivided face

Reuse the six pyramid centers and both meshes above. Give the four
square vertices radius 1/2, both tips radius 7/4 and the probe radius
3/8, all in nm. The expanded tip disks on the square have radius
$\sqrt{33}/8$. They block the middle while the midpoint of every
side stays free. At each midpoint the distances to the closest base
atoms and the tips are $1$ and $\sqrt{5}$, exceeding $7/8$ and
$17/8$ respectively.

The [combined control](../../tests/test_dfnd_contact_controls.py)
checks each full-dimensional tetrahedron with all six atoms. Each
has two local regions. The independently verified hull has four
components and four openings. The wet graph recovers the same
partition in Python and Rust with either diagonal choice.

| Common square | Internal connections | Ownership check |
| --- | --- | --- |
| Matched diagonals | Two free patches per base triangle | Two components can use the same pair of carrier IDs. |
| Crossed diagonals | Four free seams | Each upper carrier connects to both lower carriers through different regions. |

For each square side 01, 12, 23 and 03 the same finite component
owns both corresponding hull triangles, one at each tip. Verify this
pairing as well as the counts. Counting by carrier pair would merge
distinct passages on the matched mesh. Joining all incident paths
inside each carrier would also merge separate components on the
crossed mesh. The observation is specific to these two tilings.

**Decision for discussion.** Retain triangle and optional edge
adjacency as reproducible mesh observations. Evaluate geometric
neighbors separately for dry lining and boundary membership, recording
all opposing pieces. Compute depth with an explicit choice of both
starting cells and links. Keep probe-body reach independent of these
decisions. Retain the local meaning of `beach` during review. For a
strict result, recording the reached subset explicitly would avoid
confusing a placement in a sealed region with entry through a gate.
The combined control checks free passages. Assigning a blocked
piece to one or more regions by body reach is still an open question.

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

1. The two triangulations, line-only, vertex-only, isolated and flat
   controls now have tests. Preserve coverage, orientation, area,
   reciprocity, hull, wet region ownership, parallel links, openings and
   both native dry graphs. The combined split and seam control checks
   the component and opening owners around all four sides.
   Resolve the flat target discrepancy with the maintainer before
   changing any adjacency or interface builder.
2. Retain the five-atom threshold, split regions and nonvertex blockers.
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

## Replay checkpoint, 15 December 2026

Run the focused controls from the repository root, sequentially.

```bash
python -m pytest -q tests/test_dfnd_contact_controls.py tests/test_dfnd_contact_review.py
```

The pyramid and five-atom cases select all available strict backends.
Check `topomt.dfnd.available_dfnd_backends()` before reporting coverage.
The tube and groove replay uses Python and the pinned passage inputs.
The public split-pocket query uses the default strict backend.
The baseline lining and hull flags above were read from
`dry_resident_lining` and `touches_hull` at `d4527e8`. The tests keep
the geometric controls reproducible without requiring future versions
to report a resident at a flat row.

With the [Rust companion](../../devtools/benchlab/rust_clipping/README.md)
built offline in disposable scratch and Python available, 81 selected
tests passed including the new controls, existing adjacency, shared-face,
past-beach, reporting and comparative checks. Ruff, bounded mypy on
both test files and the offline indexes passed. The test process used
one CPU, 33.48 s elapsed and 339596 KiB peak RSS on Ixtlilton. The
[regular checkpoint](../forgejo_receiving_2026_11_20.md) retains full
suite, packaging and platform validation. No runtime changes.
