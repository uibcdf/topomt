# Measurements and their numerical meaning

Before comparing two values, identify the measured set. A volume of carrier
cells, a volume of bare empty space and a volume of admissible probe centers can
all be correct answers to different questions.

## Supports and definitions

For a declared finite carrier union $R$, bare empty volume is

$$V_{\rm empty}(R)=\int_R\mathbf1[c_{\rm all}(x)>0]\,dx.$$

Probe-center volume instead uses $\mathbf1[c_{\rm all}(x)>p]$. Exterior-accessible
center volume further restricts to an exterior-reachable subset. Swept probe
volume measures a union of occupied probe balls. These distinctions survive
even if some boundaries have zero measure for volume: they remain crucial for
connectivity and interpretation.

| Current quantity/operation | Measured support/model |
| --- | --- |
| `volume_topological_resident` | Sum of complete resident tetrahedron volumes. |
| Transit carrier volume | Sum over resident cells and selected connectors. |
| `volume_solvent_estimate` | Deterministic barycentric estimate of bare empty volume against each cell's four vertex balls, aggregated over resident support. |
| `DFNDData.solvent_volume(..., region='resident')` | On-demand bare empty volume over resident carrier support, including nonlocal balls that can reach it. |
| `region='transit'` in that operation | Same exclusion definition over resident plus connector support. |
| `topography.get_feature_center_volume(feature_id)` | All allowed probe-center positions belonging to a single registered `shared_faces` parent, including its share of any split tetrahedron. |
| `topography.get_probe_access_profile(position, probe_radii=radii)` | [Fit and exterior access](scale_and_dynamics.md#escape-from-one-fixed-position) at one Cartesian position across probe radii. |
| `topography.get_center_volume_balance()` | The entire selection at one radius, separating centers with a path to the exterior from centers in sealed space. |
| `topography.get_feature_opening_areas(feature_id)` | Free area on the atomic-center hull, by physical opening and face patch. |
| `topography.get_feature_wall_areas(feature_id)` | Curved boundary of probe-center space and the corresponding patches on the atoms, by source atom and local region. |
| `topography.get_feature_wall_profile(feature_id)` | [Wall composition](#wall-composition) by original atom labels, with separate counts, areas, coverage and bounds. |
| `topography.get_feature_route_profile(feature_id, route, objective=...)` | [Limiting atoms along a route](#limiting-atoms-along-a-route) and the length associated with each label. |
| `topography.get_feature_layer_passage(feature_id, normal, layers)` | Connected groups of probe-center anchors on parallel planes, with optional capped volumes and every free gap on supplied separators. [Example](../user/reading_topography.md#can-the-probe-pass-through-a-cut-in-a-noncoplanar-wall). |
| `topography.get_feature_wall_events(feature_id, normal, layers, separators=planes)` | Critical heights, Cartesian position bounds and limiting atoms on each supplied wall separator. Nearby samples carry sectional basin and gap incidence. [Example](../user/reading_topography.md#where-does-a-gap-open-or-close-on-a-wall). |
| `topography.infer_feature_wall_separators(feature_id, normal, layers)` | Separator candidates proposed from positive-area wall atoms. A resolved candidate can expose local wall-pass motifs with geometric and wet-region support. [Example](../user/reading_topography.md#find-the-wall-from-two-basin-tracks). |
| `topography.get_feature_axial_capacity(feature_id)` | On an axis supported by matching transverse atom rings, locate clearance peaks and certify adjacent throat capacities, with native pass and fail witnesses. [Example](../user/reading_topography.md#locate-a-chamber-peak-and-the-throat-between-chambers). |
| `topography.get_feature_section_partition(feature_id, position, normal, include_portal_area=True)` | Area interval of the connected crossing at an interior station and the openings still connected when it is blocked. [Example](../user/reading_topography.md#does-a-physical-section-separate-the-passage). |
| `topography.get_feature_axial_capacity(feature_id, include_chambers=True)` | Two connected clipped chamber motifs with individual spatial references, volume fractions, original opening support and the free area of their shared interior portal. [Example](../user/reading_topography.md#measure-the-two-chambers-at-the-captured-probe). |
| `topography.get_feature_axial_capacity(feature_id, include_chamber_chain=True)` | A joint cut at all certified axial throats. Read each connected room, its volume by wet region, its original openings and its side of each adjacent portal. [Example](../user/reading_topography.md#read-several-chambers-in-order). |
| `topography.register_axial_chamber_chain(feature_id)` | Register the complete certified sequence in axial order. Each ID gives access to the chamber's oriented portals, volume, physical walls and contactable atoms. [Example](../user/reading_topography.md#register-every-room-in-a-chain). |
| `topography.get_feature_atom_contacts(feature_id)` | Support atoms, wall atoms and all atoms the probe can touch from a wet parent or a registered axial chamber, including contacts of zero area. |
| `topography.get_feature_local_beaches(feature_id)` | Whether the probe body can reach each wet–dry polygon from each incident region of the parent. |
| `topography.get_feature_shore_reach(feature_id)` | Whether placements elsewhere in the same feature can also reach these polygons, with a separate test for overlap. |
| `topography.get_feature_shore_areas(feature_id, piece_id=pid)` | How much of one wet–dry polygon the probe covers from the same feature, including shared coverage. |
| `topography.get_feature_shore_coverage(feature_id)` | How much of the feature's entire shore the probe covers and how much a local calculation misses. |
| `topography.get_feature_dry_sweep(feature_id, tetrahedron_id=tid)` | How much volume the probe body sweeps inside a selected dry tetrahedron. |
| `topography.get_feature_past_beach_volume(feature_id)` | How much of the entire dry mesh that probe body reaches, including cells without a shared shore. |
| `topography.get_swept_volume(feature_ids)` | How much space one or more probe bodies can cover inside the hull and how much of it they share. |
| `topography.evaluate_pose_reach(feature_ids, pose_coordinates, pose_radii, pose_id=...)` | [Which parts of an aligned pose](#probe-reach-on-an-aligned-pose) the selected probe bodies cover. |
| `occupancy_grid` | A grid representation of empty sample locations within the declared carrier support, not a solvent occupancy probability. |

Current on-demand empty-volume evaluation uses original atomic radii, not radii
expanded by the query probe. The probe selects the carrier region; that does not
make its empty-volume integral equal to probe-center-accessible volume.

## Center volume and exterior access

A spherical probe can fit inside a void even if it cannot enter from
outside. For a captured `shared_faces` result, use
`get_center_volume_balance()` to ask both questions at once. Fix the
selected atoms and their center hull. At probe radius $p$ the three
volumes satisfy

$$V_{\mathrm{fit}}(p)=V_{\mathrm{ocean}}(p)+V_{\mathrm{enclosed}}(p).$$

* `fit` counts all strictly allowed positions of the center in the hull.
* `ocean` counts positions from which a continuous path inside the hull
  reaches a free opening on its boundary. Only the path needs to reach
  the exterior. The center need not have a straight line of sight.
* `enclosed` counts the remaining positions. The two contributions
  are summed independently over their regions.

Read each quantity in nm³ with its outward `interval`. An empty class
has `status='exact'` and zero volume. A `bounded` result has positive
bounds at most $10^{-12}$ nm³ apart. An `unresolved` result retains
the interval with `volume=None`. The bounds refer to the atomic model
as received. Coordinate and radius uncertainties require separate tests.

Each row in `components` contributes once. Its `opening_ids` refer to
physical exits, including those without registered mouths. Its
`region_ids` trace the disjoint local contributions. A row with
`reporting='registered'` links to its current `feature_id`.
`below_min_size` identifies a [filtered finding](../user/reading_topography.md#how-much-space-can-the-probe-reach-from-outside).
`unregistered` means that a component passed the cutoff but currently
has no registered parent, for example after removing that feature.

As the probe grows on a fixed model, both the volume where it fits
and the volume reachable from outside can only decrease or stay
constant. **Enclosed volume can increase.** In the
[shell with an opening](../benchlab/synthetic/shell_with_opening/access_volumes.ipynb),
57.531 Å³ communicate with the exterior at 2.00 Å. At 2.02 Å the
probe still fits in 55.975 Å³ but has no way out. Each radius has its
own result. Compare the volumes on the same selection and hull.

## Volume of one wet feature

The [two pockets in separated gates](../user/reading_topography.md#how-much-space-belongs-to-each-pocket)
share two tetrahedra. Which part of each tetrahedron belongs to a given
pocket? The strict DFN already labels each connected region of allowed
probe centers. For a pocket, channel, void or percolating feature $C$,
sum the volumes of just its regions inside the atomic-center hull,

$$V(C,p)=\sum_{j\in C}\int_{R_j(p)}1\,dx.$$

Each $R_j(p)$ is a local region in one tetrahedron. A shared face
has zero volume. A sealed region still contributes, even with no route
to the exterior. Counting complete tetrahedra would lose the distinction
between the two pockets. The whole-carrier measurement retains its
restriction on split support.

On request, `get_feature_center_volume` partitions each contributing
tetrahedron by minimum power $\lVert x-c_i\rVert^2-(r_i+p)^2$ over the
selected atoms. In each piece only the winning expanded sphere needs
to be excluded. A radial field with unit divergence in the free part
and zero flux at the sphere reduces the volume integral to planar
facets. A second flux integral in each plane reduces those facets to
free edge segments. Their endpoints identify the region to credit.
The calculation checks the partition and matches each local witness
to the captured DFN before adding the signed contributions.

The result and each entry of `regions` contain an `interval` of two
quantities. The `power_edge_flux` method bounds numerical error for the
received model in nm³. A `bounded` result has a positive lower bound
and width at most $10^{-12}$ nm³. Its `volume` is a rounded midpoint.
An `unresolved` result keeps the interval and returns `None` for the
volume. Check the status at the level you use. Bounds apply before
display rounding or unit conversion. Uncertainty in atomic radii or
coordinates needs a separate study.

Each region has a free point in `witness_nm`. Measuring volume adds
work only when requested and leaves feature assignments unchanged.

## Where the mean lies

Pass `include_centroid=True` to the volume query to obtain the
[centroid of the selected feature](../user/reading_topography.md#can-i-place-the-probe-at-the-centroid).
Give equal weight to equal volumes of allowed center positions. For
local regions $R_j$ the centroid is

$$\bar x=\frac{\sum_j \int_{R_j} x\,dx}{\sum_j V(R_j)}.$$

The calculation adds signed moments in the captured frame before
dividing. Within each power cell, the gradient of half the positive
power equals $x-c_i$ wherever the probe fits. Integrating this
gradient gives a surface integral. Equal values on a power bisector
cancel across its two sides. Carrier faces and the contribution
of each atom center weighted by its piece's volume remain.

Read `centroid['status']` for precision and `centroid['location']` for
placement. A bounded centroid has a coordinate enclosure at most
$10^{-9}$ nm wide on each axis. An unresolved numerical result has
no coordinates. For a bounded result the following checks apply.

| Location | Can the reported mean serve as a probe position in this feature? |
| --- | --- |
| `free` | Yes. The entire enclosure is free and belongs to the requested component. |
| `blocked` | No. The enclosure lies in or on an expanded atom. |
| `other_component` | The probe fits in a different component. Its ID is in `centroid['component_id']`. |
| `unresolved` | The calculation could not establish membership for the entire enclosure. |

The `witness` quantity retains the rational nm position of the lowest
region ID in this parent. Its `witness_region_id` links to the source
tetrahedron. This choice gives one free point without ranking points
by clearance or suitability for binding.

## Area open to the exterior

Where can the probe center cross the hull of the selected atomic
centers? For a strict DFND parent, `get_feature_opening_areas` measures
this free area in nm². An opening can extend around a corner. The
query sums the areas on the actual hull faces, without projection
onto a common plane. For the [two pockets](../user/reading_topography.md#how-much-of-the-boundary-is-open)
the same face can carry two separate free patches. Each contributes
only to its owner.

On a hull triangle, partition by minimum power using all selected
atoms. Each planar cell has one controlling disk, possibly empty.
Its squared radius is $\max(0,(r_i+p)^2-h_i^2)$, where $h_i$ is the
distance from the atom center to the face plane. Integrate the free
part of the polygon outside the disk. Exact edge cuts and free
witnesses keep disconnected parts separate. Hull edges have zero
area, yet a free crossing of an edge can join patches into one opening.

* `patches` gives the connected parts on individual triangles, keyed
  by patch ID. Use `face_id`, `tetrahedron_id` and `region_id` to trace
  their support. Interior seams and crossings never enter this sum.
* `openings` uses the same physical opening IDs as the depth query.
  Each record lists its `patch_ids` and a `mouth_id` when registered.
  A missing mouth ID does not imply closure.
* At each level `area` and `interval` carry units. A bounded result
  has a strictly positive interval at most $10^{-12}$ nm² wide.
  A sealed parent returns `exact` zero. An `unresolved` measurement
  retains the interval and returns `None` for the area.

These bounds apply to the received model before display conversion.
The area concerns probe-center positions at the hull. Measuring
the curved wall, the narrowest internal passage or the surface of
atoms touched by the probe requires separate geometry.

## Curved walls and atomic contact

For a registered `shared_faces` parent or one of its certified axial chambers, call
`get_feature_wall_areas(feature_id)` to follow the boundary inside
the hull. Start with a probe center in the selected feature.
As the gap to atom $i$ tends to zero, the center approaches a position
$x$ on the sphere of radius $\rho_i=R_i+p$ around atom center $a_i$.
The probe touches the atom in the limit at

$$q_i(x)=a_i+\frac{R_i}{\rho_i}(x-a_i).$$

The two surfaces share an angular extent. If the center-wall area is
$W_i$, the atomic contact area is $A_i=(R_i/\rho_i)^2 W_i$. Apply this
factor separately to each atom. Even if two atoms face equal areas
of the center wall, their contact areas can differ.

For a [registered interior chamber](../benchlab/synthetic/two_chamber_tube/axial_chain.md#which-atoms-line-the-two-interior-chambers),
restrict the free regions to both sides recorded in `part_of.portals`
before evaluating wall patches or contacts. A shared atom can contribute
to two chambers. Count only the spherical patch approached from each
chamber. Planar cuts contribute no wall area.

* `wall` and `contact` give the totals on the expanded and original
  spheres. Each has an `area`, an outward `interval` in nm² and a
  `status` with the same precision rules as opening areas.
* `atoms` maps original atom indices to contributions and `region_ids`.
  A row requires a two-dimensional patch. Isolated points and curves
  can still be touched even though they contribute zero area.
* `regions` gives the same two measurements for each local region.
  Compare its `atoms` table with `atom_indices`, the four vertices of
  the carrier. A sphere centered outside that tetrahedron may limit
  the probe inside it. The [two pockets](../user/reading_topography.md#which-atoms-form-each-pocket-wall)
  show how shared carriers can give different walls.

To measure $W_i$, intersect each carrier with the power cell of atom
$i$ and take the free part belonging to the requested region. Let
$V_i$ be its volume, $S_f$ its free area on a planar facet, and
$h_f=(x_f-a_i)\cdot n_f$ for a point on that facet and its outward
unit normal. The field $x-a_i$ has divergence three. On the curved
wall the normal out of the free region points toward the atom,
giving flux density $-\rho_i$. The divergence theorem gives

$$W_i=\frac{\sum_f h_f S_f-3V_i}{\rho_i}.$$

All planar facets enter this identity, including internal power
boundaries. Only spherical patches contribute to the resulting wall.
DFND combines the flux terms on each oriented edge before summing
by owner. The calculation uses distinct atomic centers and positive
expanded radii. It runs on demand and can take longer than building
the network. A measured patch in a sealed void describes contact
from inside that void.

Increasing the probe radius moves the exposed expanded spheres
outward. The hull stays fixed. The lost volume therefore satisfies

$$
V_{\mathrm{fit}}(p_1)-V_{\mathrm{fit}}(p_2)
=\int_{p_1}^{p_2}\sum_i W_i(p)\,dp .
$$

Sum the center walls of all components, including enclosed ones.
An opening can close while much of the volume still fits the probe.
Using only the exterior-accessible volume would count that change
of access as a loss of space. The [tetrahedron](worked_tetrahedron.md)
illustrates the difference.

## Wall composition

Which atoms present most of the surface to the probe? On a registered
wet parent or certified axial chamber, call `get_feature_wall_profile`
once. The returned profile keeps the positive-area atoms and their two
measured surfaces. Reuse `profile.composition` to compare assignments
without repeating the wall integral. Start a new profile for a different
frame, selection, probe or geometry. The saved profile always describes
its original capture.

Assign one label per original atom index. A label can be supplied for
any atom of the captured selection. Only atoms in
`profile.wall_atom_indices` enter the sums. A buried atom or an isolated
contact contributes neither an atom count nor area. Omit an index or
pass `None` for an unknown label. Use a separate assignment for a
property that can overlap another, such as donor and acceptor roles.

For each label, choose a weight $w_i$ of 1 per lining atom (`count`),
$W_i$ (`wall`) or $A_i$ (`contact`). Let $P$ be the sum for the label,
$Q$ the sum for all other known labels and $U$ the unclassified sum.

| Field | Meaning |
| --- | --- |
| `coverage` | $(P+Q)/(P+Q+U)$ for each weight |
| `fraction_of_known` | $P/(P+Q)$ for this label |
| `possible_fraction` | Bounds from $P/(P+Q+U)$ through $(P+U)/(P+Q+U)$ on the whole surface |

Compute a ratio from the part and its disjoint complement. For example,
the lower bound on the known fraction uses the lower bound on $P$ and
the upper bound on $Q$. This accounts for the shared numerator and
denominator. The example in [Reading Topography](../user/reading_topography.md#what-fraction-of-the-wall-do-these-atoms-present)
illustrates how to inspect the individual atoms.

Each coverage or known fraction carries a dimensionless interval and a
value when resolved. Exact zero in the denominator gives `undefined`.
A denominator that could vanish gives `unresolved`. Neither has an
interval or value. A fraction wider than $10^{-12}$ or with uncertain
zero or full coverage retains its interval without a value. The possible
fraction is an interval only, or `None` when a positive total is unproven.
These are bounds on missing assignments and numerical integration.
They give no probability for any assignment.

### Same geometry, different chemical neighbors

The {download}`four-carbon example <examples/wall_sites.py>` uses
MolSysMT with `physchem.get_hydrophobic_sites` and the optional RDKit
dependency. It builds a synthetic assembly of two propane and two
ethanol molecules. Only their middle carbon atoms define the geometric
selection. They form a regular tetrahedron and present equal areas.
The full chemical graphs still include the neighboring atoms.

At the reference state the `smarts_hydrophobic_atoms` definition matches
the two propane centers, indices 1 and 7. The carbons at 4 and 10 are
bonded to oxygen and remain unmatched. All four assignments are known
and the matching fraction is one half on each basis. An unmatched atom
has no implied polarity. The example keeps the chemical result and its
attribution alongside the geometric reduction. It demonstrates the use
of original indices across a selection. The artificial coordinates do
not represent a stable assembly.

Request `wall_chemistry='hydrophobic_sites'` on a `shared_faces` DFND
calculation. MolSysMT recognizes sites once on the full reference
chemical graph and restricts the matches to the captured selection.
It requires complete connectivity. The profile keeps the method, patterns,
state, software and attribution in `row['sites']`. A label supplied to
`composition` remains a separate user assignment.

```{code-block} python
profile = topo.get_feature_wall_profile(feature_id)
row = profile.hydrophobic_composition(current_system=source)
print(row['labels']['match']['atom_indices'])
```

With `current_system`, TopoMT checks the full ordered chemical reference
and the captured selection, coordinates and radii at the original frame.
Swapping the neighboring groups in the example preserves the geometry
and 50% fraction but moves the matches to 4 and 10. Verification rejects
the old assignment on that graph. Omit `current_system` to read the
historical record without running recognition again.

## Limiting atoms along a route

Two paths through a channel can have the same bottleneck radius and
pass different groups of atoms. Supply an ordered polyline on a strict
shared-face DFND parent. Record why you chose it in `objective`. The
[tube example](../user/reading_topography.md#which-atoms-limit-the-journey)
uses the axis. The query checks the path you supply, including the
interior of every segment. It does not search for an optimal path.

For a point $x(t)=a+t(b-a)$ on a segment, the largest sphere centered
there can grow until its radius reaches

$$
c(t)=\min_i \left(\lVert x(t)-c_i\rVert-r_i\right),\qquad 0\le t\le 1.
$$

Here $c_i$ and $r_i$ are the selected atom centers and radii. A limiting
atom attains this minimum. The captured probe can still be smaller and
leave a gap. An atom can limit a path without contributing a positive
area to the wall of the fixed probe.

Within one radius class, squared center distances share a quadratic
term. Cancelling it leaves straight lines whose lower envelope gives
the candidates. Across classes, equality of surface distances gives
at most a quadratic equation after squaring. Checking the sign before
squaring rejects spurious roots. The calculation preserves ties on a
whole interval and ties at a single point.

* `spans` give the limiting atoms on open intervals in traversal order.
  Each record bounds the start, end, closest approach and length along
  the path. Forward collinear subdivisions are immaterial.
* `stations` locate bends, endpoints, changes and minima. Each record
  bounds the Cartesian position, distance travelled and local clearance.
  `limiting` marks global minima. Reaching a position again after a
  reversal counts as another visit.
* `composition` divides the length of a tied span equally among its
  limiting atoms. An isolated station has zero length. `coverage` is the
  labelled share of the whole route. `fraction_of_known` uses only
  assigned length. `possible_fraction` allows any assignment of unknown
  length to that label or to other labels. Check interval bounds when
  a fraction has no single reported value.

`hydrophobic_composition` reuses a [captured full-graph assignment](#same-geometry-different-chemical-neighbors).
An unmatched atom has no implied polarity. The length shares describe
this particular traversal. They carry no residence-time, binding-energy
or surface-area interpretation.

Inspect `status` before using the profile. A blocked route returns
`unavailable`. If distinct changes cannot be ordered by their
outward bounds, the profile reports `unresolved` with reason
`inseparable_events`. Its independent `clearance` result remains
available. Only a measured profile supports composition.

## Connected wall patches

`get_feature_wall_patches` measures the selected atoms on a strict wet
parent or a registered axial chamber. Omit the selection to inspect all
atoms. Atoms outside the selection still occlude the wall. Each entry in
`pieces` represents a connected positive-area portion of one expanded
atomic sphere, with a free witness in the feature. One atom can own
several disjoint pieces in the same feature.

On a shared power-cell polygon the two sites have equal power. An exposed
arc requires both a strictly blocked point and a strictly free point.
The minimum occurs at the nearest point to the center. A positive maximum
occurs at a vertex. We join the pieces incident to the same free sector
and keep a single pair of piece IDs in `joins` even if several arcs
connect them. Point tangencies leave pieces separate.

The connected groups in `patches` carry their piece and atom indices,
wall area and corresponding atomic contact area. Connectivity refers to
the probe-center wall. The projected areas on the original atoms may be
spatially separate. The [two-chamber tube](../user/reading_topography.md#do-the-atoms-form-one-patch)
holds area fixed while changing connectivity.

## Pose contacts and occupied volume

Use `evaluate_feature_pose` for an [independently placed set of balls](../user/reading_topography.md#what-does-a-separate-pose-occupy).
Supply one prealigned nonperiodic frame, its radii and an inclusive
center-distance cutoff, all as lengths. Contact pairs use the original
reference wall index first and the pose atom index second. Named
participant groups may overlap. Each pair enters the union once.
Only an explicit `reference_atom_map` from pose to reference with matching
coordinates and radii excludes a self-pair.

Let $T$ be the union of the strict parent's whole resident tetrahedra,
$A$ the union of all captured reference balls and $B$ the union of the
pose balls. Compute

$$U = \mathrm{vol}(T\setminus A),\qquad
V = \mathrm{vol}(T\setminus (A\cup B)).$$

The occupied volume is $U-V$ and the occupied fraction is $1-V/U$ for
$U>0$. The probe selects $T$. Both volume integrals use **unexpanded**
atomic radii, include intruding atoms and count overlaps once. This
denominator differs from the volume accessible to a probe center.
Separate wet regions may share tetrahedra. Inspect `tetrahedron_ids`
and `shared_tetrahedron_ids` before combining results. With
`allow_shared_carriers=False` a shared carrier gives occupancy status
`unsupported` and reason `shared_resident_carriers`. Contacts remain
available. Parent evaluations include shared carriers by default.

For a [registered axial chamber](../user/reading_topography.md#how-does-a-pose-divide-between-chambers)
let $H$ be the intersection of the half-spaces recorded in its
`part_of` relation. A terminal room has one cut, an interior room
two. Replace $T$ by $T\cap H$ in **both** integrals. Clip the power
cells at the same physical planes even if the integer scale changes
with the pose. Each cut has zero volume. `tetrahedron_ids` lists carriers
with positive volume inside the chamber. `clipped_tetrahedron_ids` lists
those split by at least one cut. A split is ordinary here. Sharing a
carrier with another wet component always prevents chamber occupancy.
Sum $U$ and $U-V$ separately over the complete chain to recover the parent.

The parent method `resident_carrier_power_flux_v1` and the chamber
method `axial_chamber_power_flux_v1` both depend on the carrier set.
Even atoms entirely inside other atoms can [change that set](../benchlab/synthetic/two_chamber_tube/chamber_atom_roles.md#how-the-cut-and-the-mesh-affect-occupancy).
For several poses on a fixed reference, `get_feature_pose_evaluator`
retains the original wall and optional per-carrier bounds for $U$.
Each `evaluate` call validates the new pose and computes fresh contacts
and the requested occupied volume.

Each computed measure retains outward bounds. A positive estimate
requires a width at most $10^{-12}$ in nm³ or fraction and at most
$10^{-9}$ times the lower bound. Check `status` for `zero`, `bounded`,
`unresolved` or an `undefined` fraction at zero reference volume.
Omitting the integrals with `include_occupancy=False` gives `not_computed`.

## Probe reach on an aligned pose

The [four markers](../user/reading_topography.md#which-pocket-reaches-each-part-of-a-pose)
illustrate a question about the **pose**. Start with a single captured
`shared_faces` result and a probe of radius $p>0$. For each selected wet
parent $i$, let $C_i$ contain the admissible centers and let
$S_i=\bigcup_{x\in C_i}B(x,p)$ denote the volume swept by the body.
A center in a void is admissible even when the exterior cannot reach it.

Let $P$ and $A$ be the unions of the unexpanded pose and reference
balls. The reporting domain $D$ is the atomic-center hull intersected
with the optional Cartesian window. Define $U=(P\cap D)\setminus A$
and $S=\bigcup_i S_i$. The four disjoint parts sum to `pose_volume`.

| Record | Set | Meaning |
| --- | --- | --- |
| `outside` | $P\setminus D$ | Outside the reporting domain |
| `clash` | $P\cap D\cap A$ | Overlapping the reference inside the domain |
| `reached` | $U\cap S$ | Covered by at least one selected probe body |
| `unreached` | $U\setminus S$ | Occupied space beyond all selected bodies |

`occupied` measures $U$. The window clips the target only. Centers
outside the window can reach into it, and the body can extend into
dry tetrahedra. Explicit atom correspondences are checked against the
reference. A coincident ball still contributes to the clash. Adding a
pose leaves the original mesh, classification and flow network intact.

At a point $y$ of $U$, the set $K(y)=\{i:y\in S_i\}$ identifies all
covering parents in this selection. `by_owner_set` uses sorted tuples
for exact membership, including `()` for the empty set. `by_feature`
counts every set containing the requested parent. `shared` counts
points with $|K|\ge 2$ once. Changing the selection changes exclusivity.

### How the bounds are obtained

The power of a ball with center $a$ and radius $r$ is
$\|y-a\|^2-r^2$. Minimum power partitions overlapping pose balls
without double counting. The same construction partitions local
reference clashes. For an intersection of balls, the **maximum**
power must be nonpositive. Its cells have planar boundaries because
power differences are affine. The calculation clips these cells in
rational coordinates and subtracts the bounded exterior flux from
each polyhedron's volume.

On each pose piece, admissible centers give inner witnesses. Enclosing
the other possible centers bounds how far those witnesses have to
expand to cover every possible hit. Disjoint directions can prove
that the hits or the misses are mutually exclusive. Otherwise, for
two or three simultaneously partial parents, intersections of the
inner balls and bounds on their outer shells give lower bounds for
each membership class by inclusion and exclusion. More partial parents
retain the marginal and directional bounds.

If $L_K$ is the proved minimum in each class, the common remainder
is $R=U_{\rm upper}-\sum_K L_K$. Every class lies between $L_K$
and $L_K+R$, subject to additional marginal bounds. `unresolved_upper`
encloses $R$ once for the whole pose. With more than three selected
parents, `owner_sets_complete=False` signals a sparse table. It
retains all positive minima, the empty set and every singleton.
Any omitted class lies between zero and $R$.

The overall `status` tests $R$ against `max_unresolved_fraction`
(default $10^{-8}$) times the lower bound of the **whole** pose
volume. Each record separately tests its outward interval against
that width. A positive estimate requires a positive lower bound
and a passing width. An interval containing zero can therefore
have `volume=None`. `source_depth` from 0 to 6 refines the source
enclosures. A stricter tolerance alone changes the test and leaves
the calculation unchanged. The saved `dfnd_pose_reach_v1` result
records the inputs, source and component keys, window, probe, bounds
and policy. These quantities describe geometry. Inferring binding
affinity or passage of the whole pose requires additional evidence.

## Limiting contacts by atom

Suppose the center is in the free region $C$. It has positive clearance
from every obstacle. To ask which atoms the probe can touch, let that
clearance tend to zero **from within $C$**. The limiting centers for
atom $i$ form the set

$$L_i(C)=\{x\in\overline C:\|x-a_i\|=R_i+p\}.$$

Call `get_feature_atom_contacts(feature_id)` on a captured `shared_faces`
wet parent or a registered axial chamber. The calculation requires distinct
atomic centers and positive atom and probe radii.
The [pocket example](../user/reading_topography.md#which-atoms-can-the-probe-touch)
shows three selections of original atom indices.

| Selection | Membership rule |
| --- | --- |
| `support_atom_indices` | Vertex of a tetrahedron containing positive free volume of this feature. |
| `wall_atom_indices` | $L_i$ contains a patch of positive area. |
| `contactable_atom_indices` | $L_i$ contains at least one point. |

Each atom in the input selection has a row in `atoms`. Its `kind`
records the highest dimension present. The possibilities are `excluded`
(empty set, dimension `None`), `isolated` (0), `curve` (1) and `patch` (2).
`support_region_ids` follows the tetrahedra. `region_ids` lists the
regions from which contact is possible. The two lists may differ.
Only patches contribute to the two [areas](#curved-walls-and-atomic-contact).
Every area keeps its own precision status.

For a [registered axial chamber](../user/reading_topography.md#which-atoms-line-each-chamber),
both area and contact queries return the `part_of` relation. The component
key identifies the channel. The child support identifies the intersection
of the channel with the selected side of its throat plane. DFND clips
each power cell to that side before assigning free vertices and measuring
the curved surface. A carrier touching the cut only along its boundary
contributes zero volume on the other side. The flat cut adds no atomic wall.
The two children can retain the same original region ID. Each row describes
its own portion and gives a free witness inside that portion. Add the areas
across the two sides and take the union of the atom IDs when counting atoms.

For each local region DFND examines the power cells of the expanded
atoms. Inside a cell owned by $j$, clearance to $j$ suffices to check
all obstacles. A limiting center may be tied with another atom $i$.
For a free vertex $v$ belonging to the chosen region, the segment from
$v$ can approach a point $x$ on sphere $j$ when
$(v-x)\cdot(x-a_j)\ge 0$. On that sphere this becomes a linear
inequality in $x$. Clipping the equal-power face by this inequality
preserves the side of approach, even if atom $i$ has no free vertex of
its own. Intersecting the clipped face with the sphere recovers curves
and points that an area sum would miss.

`regions[rid]['atoms'][i]` exists for each such contact. It gives one
representative `limiting_center` and `contact_point` on the original
atom, both rounded length vectors. They illustrate the maximum dimension
in this region. To reconstruct the center exactly, use the rational
coordinates in `limit_nm` when present. Otherwise intersect the segment
`chord_nm` with the expanded sphere. The outside and inside endpoints
guarantee a unique crossing. `approach_nm` and `approach_atom_index`
identify $v$ and $j$. These rational coordinates are strings in nm.
Different triangulations may supply different representative points.

## When the body crosses a blocked face

The [strict face inventory](dry_topography.md#read-the-face-contacts)
identifies structural polygons and passages for the center. Neither the
triangle area nor the number of crossings measures the area swept by
the probe body.

Imagine a sphere held above a triangular gap. The center can stay on
one side while the lower cap extends through the gap. For an allowed
set of centers $C$, radius $p>0$ and reporting hull $H$, the space
covered by the body inside the hull is

$$S_p(C)=H\cap\bigcup_{x\in C} B^\circ(x,p).$$

Specify whether $C$ includes sealed components or only centers reachable
from an opening. Overlapping balls count once. For a [shore](dry_topography.md#when-the-diagonals-differ),
the portion covered from the adjacent local region is its **beach**
in the strict geometric description. The **past-beach** volume of a
component is the part of its sweep inside fully dry cells. Both depend
on the chosen mesh. An atom in the next cell can limit the sphere
even if that atom belongs to none of the center's carrier tetrahedra.

Use `get_feature_local_beaches(feature_id)` on a captured
`shared_faces` parent. It tests each incident wet region separately,
including regions in sealed voids. Restrict the calculation with
`piece_id` from the [face inventory](dry_topography.md#read-the-face-contacts),
`region_id` from the parent, or both. Read
`result['shores'][piece_id]['regions'][region_id]` as in the
[groove example](../user/reading_topography.md#can-the-probe-reach-beyond-a-blocked-face).
An empty `shores` table means the selected support has no such polygons.

For an incident region $C$ and polygon $P$, let
$d=\inf_{x\in C,q\in P}\|x-q\|$. A beach of positive area exists
exactly when $d<p$. One strict placement covers a neighborhood in
the polygon and extends into the dry tetrahedron. Tangency alone
leaves no such neighborhood.

| Status | What the calculation established |
| --- | --- |
| `reached` | $d<p$. The record gives a free center and two points strictly inside the probe, one on the beach and one in the dry neighbor. |
| `threshold` | $d=p$. The free segment from `approach_nm` approaches the blocked point `limit_nm`. |
| `gap` | $d\ge p(1+2^{-16})$. The body stays a positive distance away. |
| `excluded` | $d\ge p$. The calculation leaves equality and a small gap indistinguishable. |
| `unresolved` | The calculation established neither reach nor exclusion. |

Positions and `distance_lower_nm` are rational strings in nm.
The calculation bounds the offset of the polygon by supporting planes,
starting along its normal. Set `max_cuts` from 0 to 16 to limit
additional planes per power cell. The default is 8. More cuts can
resolve a borderline case. They leave the radius and atom model fixed.

A different tetrahedron in the same component can supply a placement
even when every local region misses the polygon. These tests establish
local existence only. Covered area, total swept volume and an inventory
of point and curve contacts require separate calculations. The
local-capacity `beach_pocket` estimate retains its separate meaning.

## Reach from other tetrahedra

Fix a shore $P$ incident on a wet component $C$. Let $L$ contain
the allowed centers of $C$ in the wet neighbor of $P$, and $M$ those
in its other tetrahedra. Define $B(A)=\operatorname{relint}(P)\cap S_p(A)$.
The reached part of the shore is

$$B(C)=B(L)\cup B(M).$$

Call `get_feature_shore_reach(feature_id)` on the same strict parent.
Only paths inside the finite component matter. The calculation includes
sealed voids and never passes through the ocean to another feature.
The [groove example](../user/reading_topography.md#what-changes-if-the-center-moves-through-the-whole-pocket)
illustrates how to read each entry in `shores`.

| Field | Question |
| --- | --- |
| `regions` and `local_status` | What are the individual beach decisions in the neighboring cell and their combined answer for $L$? |
| `remote` | Can the body reach the polygon from $M$? A positive answer gives one placement. The field is `None` if no other carrier exists. |
| `status` | Can it reach the polygon from anywhere in $C$? One hit suffices. Exclusion requires a bound for every eligible source. |
| `overlap` | Do two placements, one from each group, cover a common patch? |

Remote centers can lie on either side of the plane of $P$. The
calculation brackets the polygon with both parallel support planes
before applying the optional refinement cuts. It skips a source only
when a geometric bound proves a gap or a witness already settles
existence. The `sources` table maps the region IDs to tetrahedra and
their original atom indices.

An overlap with `status='witnessed'` gives two centers, a common
`beach_nm` point and a common `past_beach_nm` point. Both points
are strictly inside both balls. This proves positive shared area
on the shore and positive shared volume inside the dry neighbor.
If one group misses the shore, the overlap on that shore is
`excluded`. Other overlaps in the dry volume remain possible.
An unsuccessful witness search gives `unresolved`. The field is
`None` when there is no remote source. These decisions do not
quantify the covered area or the swept volume.

## Covered area on one shore

Use `get_feature_shore_areas(feature_id, piece_id=pid)` to measure
one polygon from the same contact inventory. The [worked example](../user/reading_topography.md#how-much-surface-does-the-probe-cover)
shows why summing areas from two groups of centers can exceed the
area of the entire polygon.

| Record | Area in nm² |
| --- | --- |
| `total` | The entire polygon $P$. |
| `local` | $B(L)$, combining all incident regions of this parent in the neighboring wet cell. |
| `remote` | $B(M)$, combining the other carriers of the parent. An empty group contributes zero. |
| `union` | $B(L)\cup B(M)$, the surface covered from anywhere in this finite component. |
| `overlap` | $B(L)\cap B(M)$, the part both groups can cover. |
| `local_only` | $B(L)\setminus B(M)$, the part only the adjacent wet cell can cover. |
| `remote_only` | $B(M)\setminus B(L)$, the additional area accessible from other cells. |

These are areas on a planar contact in the mesh. They have a different
support from [the curved contact patches on atoms](#curved-walls-and-atomic-contact).
The probe center cannot cross the polygon.

The calculation bisects triangles on the polygon. To include an entire
triangle in a lower bound, a single free center must place all three
vertices strictly inside its probe ball. Convexity then puts every point
of the triangle inside. To exclude the triangle from an upper bound, every
possible source must be too far away. Uncertain pieces contribute only
to the upper bound. Each piece counts once for the union if either group
covers it, and once for overlap if both cover it.

Two budgets control the cost. Increase `depth` (default 12, range 0–18)
to resolve edges of patches on the polygon. Increase `source_depth`
(default 0, range 0–6) to refine the bounds on center positions inside
power cells. A convex enclosure can bridge a curved obstacle, so refining
triangles alone can leave a residual interval. Both controls can increase
the work substantially. They leave the probe radius and the atoms fixed.

Each record includes an outward `interval`. An `exact` record has equal
endpoints. By default, a `bounded` record reports the interval alone.
Pass an area quantity as `max_width` to request a maximum **full width**
for each record. A positive lower bound and a satisfied request give
the midpoint in `area`. If the lower bound is zero, use the interval
until coverage or exact zero is established. A missed request yields
`unresolved` with `area=None`. Matching intervals alone cannot establish
that two patches coincide.

## Coverage across the shores of one feature

Use `get_feature_shore_coverage(feature_id)` for all wet–dry contacts
incident on one finite parent. The [groove example](../user/reading_topography.md#how-much-surface-would-a-local-calculation-miss)
shows how a remote center can add area even on a locally reached polygon.
Local and remote are defined anew at each polygon. All placements come
from the same feature. The area depends on the mesh and probe radius.

The result retains each polygon in `shores` under its face contact ID.
Several local regions can contribute to the same polygon. Each polygon
counts once, including partial faces where triangulations differ.
Separate polygons incident on the same dry tetrahedron all count.
Empty support gives exact zeros. For each polygon and the sum,

$$A_{\rm union}=A_{\rm local\ only}+A_{\rm overlap}+A_{\rm remote\ only}.$$

To contribute to a lower bound for exclusive area, a triangle must
be covered by one group and excluded from the other. To contribute to
the upper bound, the first group must be possible and the second
uncertain or excluded. These tests preserve spatial information that
would be lost by subtracting rounded areas. Sum the bounds on disjoint
polygons before rounding. The identity holds for the underlying areas.
Interval endpoints can differ when added.

The two depth controls and `max_width` follow the single-polygon rules.
The requested width applies independently to every aggregate and every
polygon. With `refine_depth` between `depth` and 18, a second pass can
revisit polygons where local, remote or shared coverage still spans
zero and positive values. Only the target triangles receive a larger
budget. Check `refined` for those IDs and `shores[pid]['depth']` for
each final depth. The `undecided` list concerns positive **union**
area alone. A polygon can have definite coverage while the extent or
even the existence of an exclusive patch remains uncertain.

## Swept volume in one dry cell

For a finite component $C$ and a full-dimensional dry tetrahedron $T$,
the [dry cell query](../user/reading_topography.md#how-far-does-the-probe-enter-a-dry-cell)
measures $|T\cap S_p(C)|$. This is one contribution to the past-beach
volume on the captured mesh. Moving the ball over all allowed centers
counts each point of $T$ at most once. Centers in the ocean or in
another component are outside the selection.

* `total` gives the volume of $T$. The `union` gives the swept volume.
  Both are in nm³. The cell stays dry because it admits no center.
* A key in `shores` identifies a polygon in the parent's face contacts.
  For each polygon, `local` uses this parent's centers in the adjacent
  wet tetrahedron and `remote` uses all its other centers. The `overlap`
  is the part of $T$ both sets can cover, potentially with different
  placements. These measurements cover the entire target, regardless
  of whether a particular placement touches the polygon.
* Several polygons can describe the same target. Adding their results
  would duplicate volume. An empty `shores` record is compatible with
  positive swept volume because the probe can extend around an edge.

The calculation bisects $T$ along longest edges. Where a boundary
cuts a small tetrahedron, a free center supplies an inner estimate
of coverage. Enclosures of all possible centers supply the outer
estimate. The algorithm clips linear bounds on squared distance over
that tetrahedron to keep fractions of its volume. Each piece contributes
once to the interval on the union.

The [refinement budgets](#covered-area-on-one-shore) now apply to
tetrahedra and center positions. Pass a volume quantity as `max_width`.
Each measurement retains its outward interval. The `volume` field
holds an exact value or, for a satisfied width with positive lower
bound, the midpoint. Otherwise it stays `None`. A missed width gives
`status='unresolved'`. This optional calculation can take substantially
longer than determining whether the probe reaches a shore.

## Past-beach volume of one feature

For one finite parent $C$, let $D$ contain all full-dimensional dry
tetrahedra on the captured mesh. The [whole dry mesh query](../user/reading_topography.md#how-much-would-we-miss-by-looking-only-at-neighboring-cells)
returns

$$
V_D(C)=\sum_{T\in D} |T\cap S_p(C)|.
$$

The cells cover disjoint interiors. Their boundaries have zero volume.
Compute the union of probe placements within each cell, then add the
lower and upper bounds separately before rounding outward in nm³.
The result depends on which cells are fully dry on this mesh. It
excludes swept space inside wet tetrahedra. Different parents can
reach the same points, so adding their results can double count space.

| Field | Interpretation |
| --- | --- |
| `total` | Geometric volume of all dry tetrahedra, including excluded cells. |
| `union` | Past-beach volume of the selected parent. |
| `with_shore`, `without_shore` | The same union split by whether each dry target has any shore with this parent. |
| `cells[tid]` | Atoms, incident shore IDs, depth used, cell and sweep volumes, and the reach decision. |
| `undecided` | Cell IDs whose interval still includes both zero and positive sweep. |

A positive lower bound proves reach. A zero upper bound excludes it.
An open probe ball meeting a full-dimensional closed tetrahedron
would cover a positive volume inside it. Empty dry support gives
exactly zero.

The first pass uses up to three levels of target subdivision. Each
refinement adds up to three levels in the cell with the largest
remaining uncertainty, through `depth` (default 12). The separate
`source_depth` controls the center enclosures as for one cell.
Intersect the bounds from successive visits. After the sum meets
its target, any remaining work focuses on undecided cells. The
default `max_steps=250` limits the total number of refinements.
`width_steps` counts those spent on the sum. `refinements` records
each cell ID and its new depth.

The default `target_width` is the smallest of 1% of dry volume,
10% of the lower bound on swept volume and the volume of one probe.
This is a numerical stopping rule. An explicit volume quantity in
`max_width` replaces it. The width applies to `union` alone.
Read the interval even when the budget runs out. A midpoint is
available only for a satisfied explicit request with positive lower
bound. Exact records always provide a value.

## Probe-body volume inside the hull

The [two-pocket example](../user/reading_topography.md#can-two-disconnected-pockets-reach-the-same-place)
selects two registered parents from one positive-radius `shared_faces`
result. Each supplies a set of centers $C_i$ and a sweep $S_i=S_p(C_i)$.
Only the selected parents supply centers. Targets include every solid
tetrahedron in the hull, even a wet cell owned by another feature.
Selecting a void includes placements inside it regardless of access
from outside. Space beyond the hull is excluded.

| Record | Volume inside the chosen target |
| --- | --- |
| `total` | Geometric size of the target, including the space occupied by atoms. |
| `center` | Positions available to the selected centers. |
| `union` | Points covered by at least one selected parent. |
| `overlap` | Points covered by at least two distinct parents. A triple overlap counts once. |
| `by_feature[fid]` | This parent's `center` and `swept` volumes, and the split of its sweep into `exclusive` and `overlap` with any other selected parent. |

Read the same fields for the full hull, for `wet` and `dry` separately,
or for one target in `cells[tid]`. The cell's `region_ids` include all
center regions there. Trace the selected sources through
`owners[fid]['sources']`. A shared volume records alternative placements.
It gives no passage for the center and implies no simultaneous occupancy.

On each [subdivided tetrahedron](#swept-volume-in-one-dry-cell) the
calculation bounds the union directly. A parent's exclusive part is
the union minus the sweep of all other parents. Adding the exclusive
parts and the global overlap recovers the union. Adding per-parent
overlaps would count a point once for every parent that covers it.

This optional calculation can be expensive. Use `depth` to limit target
bisections and `source_depth` to refine the possible centers.
Each record keeps a volume interval in nm³. A positive lower endpoint
establishes coverage. A zero upper endpoint excludes positive volume.
An interval from zero to a positive value leaves that question open,
even if the interval is narrow. A volume quantity in `max_width` tests
each final interval independently, without adding work. A missed width
gives `unresolved`. Exact values and midpoints follow the
[single-cell convention](#swept-volume-in-one-dry-cell).

## Measuring center volume

BenchLab measures the volume available to the center of a neutral hard probe
in a finite hull by integrating outside the expanded balls of **all** atoms.
In the three-arm Y, each wet tetrahedron contains one connected free region.
At fixed radius the equilibrium probability of any group of these regions
is proportional to its summed free volume. The worked example compares the
resulting configurational free-energy profile with visits to the same
regions during excursions from the exterior.
[Y-channel depth profiles](../benchlab/synthetic/branched_tube_y/profiles.ipynb)

## Fast local estimation

The bulk pass fixes resolution 8. It enumerates four nonnegative integers
$i_0+\cdots+i_3=8$ and samples barycentric weights
$w_j=(i_j+0.5)/10$, giving a stencil of **165 interior points** per cell. The
estimate is the complete cell volume times the fraction outside its four vertex
balls, with epsilon included in that exclusion decision. The half-step shift
avoids sampling directly on vertex atoms. This resolution is an internal fixed
choice, not a public query control. Cells at or below the current numeric volume
cutoff return zero samples; records retain the actual count rather than
guaranteeing 165 evaluations for every cell.
The bulk pass groups cells in bounded batches and checks one vertex sphere at a
time over the samples. It uses the same sample locations and inclusive contact
test as the single-cell estimator.
It avoids statistical randomness but still has discretization error.
Testing the four vertex balls can miss nonlocal intruders. Resident-only
aggregation excludes connector support, intentionally keeping the two roles
separate.

Past-beach descriptors add neighboring dry-coast estimates to the resident
estimate, producing the compatibility `volume_solvent_accessible` field. This
is an additive contact-related proxy. It does not reconstruct the actually
swept region or certify an exact globally accessible volume. Its atom extension
likewise does not prove contact by a particular ligand.

## On-demand evaluations

The Monte Carlo route draws an IID uniform mixture over disjoint-interior
carrier cells, with cell probabilities proportional to volume, then checks all
relevant balls. If the carrier volume is $V_R$ and $K$ of $N$ points are empty,
$\hat V=V_R K/N$. Its **95% Clopper–Pearson interval** is the binomial
proportion interval multiplied by $V_R$. The compatibility scalar `error` is
the larger distance from $\hat V$ to either endpoint. It therefore encloses
the asymmetric interval around the estimate; it is not a standard deviation.
The interval method follows {cite:t}`DFNDClopperPearson1934`.

Sampled $K=0$ or $K=N$ still gives positive uncertainty. Zero sampling error
is reserved for separately established geometric cases: zero-volume support,
no positive-radius ball reaching the carrier bounding box, or one ball covering
all vertices of each carrier cell. A fixed seed makes the run repeatable; a
confidence interval describes repeated sampling, not the probability that a
fixed unknown volume lies in one already observed interval. It excludes physical
model error and errors in selecting the carrier or its accessible subset.
Distance temporaries are batched, with at most 262,144 point/atom pairs each.

`method='quadrature'` performs bounded successive Gauss-order doubling. Two
consecutive differences must meet `absolute_tolerance + relative_tolerance *
carrier_volume`. The reported error is the larger of those two differences:
**a convergence diagnostic, not a rigorous integration bound**. A record keeps
all evaluated orders/values. An exhausted order/work ceiling is `unresolved`,
with unknown error; if no order could run, the estimate is also unavailable.
The work ceiling is the declared sum of $K q^2\max(1,A)$ across orders, for
$K$ cells, order $q$ and $A$ obstacle balls. It is a budget proxy, not wall time.

Legacy `method='exact'` preserves the fixed-order numerical result and
`(volume, None)`. Exact interval union along a line handles overlapping balls;
the surrounding two-dimensional quadrature still has unknown error. This
compatibility name does not establish exact integration. The new refinement
route is available when a convergence history is needed.

For detailed inspection use `DFNDData.solvent_volume_measurement`. Its
`dfnd.volume_measurement.v1` dictionary retains quantity-valued volume,
interval/error, method, status, sample/order evidence, finite carrier support,
source correspondence and attribution. `observable='carrier'`, `'bare_empty'`
and `'probe_center'` select distinct integrals on the same declared support.
The last expands excluding radii by this query's probe and gathers nonlocal
balls using that expansion. It does not restrict the integral to an
exterior-reachable subset. The shorter `solvent_volume` tuple route continues
to measure bare empty volume.

```python
component_id = next(c.component_id for c in topography.dfnd.dfn.components.values()
                    if c.side == 'wet')
measurement = topography.dfnd.solvent_volume_measurement(
    component_id, observable='bare_empty', n_samples=40000, seed=0)
print(measurement['volume'], measurement['interval'], measurement['status'])
```

Use the selected method's status before interpreting its error. Software
maturity describes the metric's meaning; it does not certify a particular
numerical error, every release or biological accuracy. The bounded three-case
volume protocol and [matched receiving](../benchlab/synthetic/volume_measurements.md) are owned by
[#75](https://github.com/uibcdf/topomt/issues/75) and
[#76](https://github.com/uibcdf/topomt/issues/76).

## Areas, radii and depth

In `local_capacity`, `Mouth.area` and native `area_geometric` refer to
complete carrier triangles. Both remain `None` for a strict DFND mouth.
Ask its parent for [free opening areas](#area-open-to-the-exterior)
and match the opening by `mouth_id`. This query leaves the original
fields unchanged.

`R_gate_min/mean/max` summarize local face capacities in a link. The minimum
along a selected skeleton is conditional to that route; it is not automatically
the maximum achievable bottleneck among all physical paths. Graph depth counts
edges and has no length unit.

## Centers and placement

For component transit cells $T$ with volumes $v_T$ and vertex barycenters $b_T$,
the public `feature.center` is the carrier centroid

$$\bar x=\frac{\sum_T v_T b_T}{\sum_T v_T}.$$

The sum includes selected connectors, not just resident cells, and uses complete
tetrahedra without atomic exclusion. If the total carrier volume is zero, the
implementation falls back to the unweighted mean of their barycenters.

This averaging is distinct from the optimized residence center stored for each
cell and used by PCA. It supplies a geometric summary, not a guaranteed free
placement point, maximum-clearance location or skeleton station. In a nonconvex
region a centroid need not even lie inside the carrier union. The single-cell
tetrahedron has coincident centers, so use the
[many-cell recovery example](network_and_decomposition.md#advanced-inspection-a-many-cell-center)
to inspect the general definition.

## Units and comparison

Raw DFND geometry uses nm, areas nm² and volumes nm³ in its explicit schema.
Public primary quantities use PyUnitWizard. Convert before presenting angstrom
values: a numerical volume changes by a factor of 1000 between nm³ and Å³.
Nested compatibility dictionaries can retain native bare numbers; inspect their
declared schema rather than assuming every public nested value is a quantity.

A fair comparison states carrier/support, selected atoms/radii, probe, exclusion
model, estimator, resolution and uncertainty. Equal attribute names across
providers do not establish equal geometric definitions.
