# Spatial characterization of the strict DFN

**Working plan · 2026-12-14 · static synthetic systems.** Where does a
channel widen into a chamber? Which part of that answer survives a change
in the tetrahedra used to describe the same space? Start with a boundary
whose position is supplied. Only after we can measure both sides should
we ask the method to find the boundary.

This is the implementation order within [feature and motif stages 5 and 6](feature_and_motif_development_plan.md#5-locate-junctions-and-test-which-routes-depend-on-them).
[Forgejo #179](https://git.uibcdf.org/MolI/topomt/issues/179) owns the
corridor and junction experiment. The [probe plan](probe_thermodynamics_and_kinetics.md#how-to-carry-the-study-into-benchlab)
uses the same physical supports for separate experiments. Keep both
delivery tables and the [current counts](notebook_laboratory_checkpoint.md#implementation-progress-for-the-two-plans).
The steps below subdivide open work. They earn no additional percentage.

## Order of work

| Step | Question | First delivery | State |
| --- | --- | --- | --- |
| [1. Divide a wet region](#1-divide-a-wet-region) | Can the same physical cut pass between nodes or through one? | Volumes on both sides, lineage and exits on paired meshes | [Passed on the two controls](../../docs/content/benchlab/synthetic/two_chamber_tube/throat_volumes.md) |
| [2. Measure local moments](#2-measure-local-moments) | Where is the free volume inside each carrier? | Integrals for each region and its clipped parts, with error bounds | [Passed on analytic controls, gates and paired tubes](local_moments.md) |
| [3. Describe a region of interest](#3-describe-a-region-of-interest) | Which shape descriptors survive subdivision? | Centroid, principal spreads and resolved directions on fixed supports | [Passed on the registered controls](shape_measurements.md) |
| [4. Follow a corridor](#4-follow-a-corridor) | Where can a probe travel and what surrounds that route? | Checked paths, transverse profiles and wall support | Partial. Widest routes on the [bend](automatic_corridor.md) and [helix](helical_corridor.md), a [closed circuit](toroidal_circuit.md) and [connected sections](transverse_apertures.md). Localization and walls remain |
| [5. Locate and review motifs](#5-locate-and-review-motifs) | Can the spatial evidence distinguish a chamber, a fork and a surface opening? | Compared predictions, retained alternatives and a decision for each result | The [declared static panel](notebook_laboratory_checkpoint.md#stage-5-evidence-and-remaining-decisions) is qualified. Wider spatial boundary selection and family-level [public delivery](wet_feature_delivery.md) remain open. |

### What we already have

- The [strict graph](../../topomt/dfnd/region_graph.py) records free
  regions, witnesses, patches, seams and opening incidence. Graph
  distances, connected layers, bottom-up trees, first exits and the
  two directed walks give candidate arms, basins and bypasses. Keep
  those predictions as the baseline, including failures and ties.
- The [component center](../../topomt/dfnd/graph.py) weights full
  tetrahedra by their volumes. The [current shape calculation](../../topomt/dfnd/components.py)
  uses equally weighted residence centers. A [channel skeleton](../../topomt/dfnd/centerline.py)
  is available for drawing. These retain their original definitions.
  A free witness, a centroid of allowed positions, a clearance maximum
  and a point on a traversable path can all be different.
- The [staggered chamber](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/cut_membership.md)
  has 19 to 24 wet nodes in the same central box on five meshes.
  They give 19.482706 Å³ to the displayed precision. The four tested
  cuts in the tighter model disagree about a further 6.076 Å³.
  Changing the cut and changing the mesh are different experiments.

### What stays fixed

For one frame use the received atomic centers $a_i$, radii $R_i$,
probe radius $r$, and finite center hull $H$. For a specified spatial
selection $B$ measure

$$
S_r(B)=\{x\in H\cap B:\ \|x-a_i\|>R_i+r\ \text{for every atom }i\}.
$$

Name the connected piece or union being measured. A fit anywhere,
reachability from a particular mouth and membership in a proposed
chamber are three different selections. Keep the query, `shared_faces`
policy, frame, atom mapping, result key, original carriers and region
IDs, physical cuts, opening patches and units with each observation.
The finite graph cannot use the ocean as an interior shortcut.

Test the following changes separately.

| Vary | Hold fixed | Compare |
| --- | --- | --- |
| Triangulation by strictly buried atoms | Exclusion set, hull, probe, physical support and terminals | Common volume and moment bounds, connected pieces and incidence. Local IDs, hop counts and walks may change |
| Proposed boundary | Graph, probe and input | Joint partitions, assigned volumes, gains, losses and alternative attachments |
| Probe radius | Atomic model, hull and named landmarks | Nested free sets, splits, extinctions, changes in exit access and growth in fixed boxes |
| Walk law or grouping | Same graph, entry, absorbing sets and target | First exits, traps, transit and occupation under each law, including any change caused by grouping |

Match a support across meshes by physical location and incidence.
Retain the [native identities](component_identity_contract.md) within
each result. Use disjoint pieces for addition. Shared faces carry
connectivity and can have positive area while contributing zero volume.
When a clip disconnects a region, retain each piece and the passages
between pieces explicitly before inferring reachability.

## 1. Divide a wet region

**First experiment under #179, also a subdivision check for
[#182](../pending_proposals/dfnd_probe_configurational_weights.md).**
Use the [four-ring tube](../../docs/content/benchlab/synthetic/two_chamber_tube/buried_split.md).
Its throat is at $x=-1/4$ nm. The earlier [single-cut control](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/cut_membership.md)
used a different tube and $x=0$. Keep the two fixtures distinct.

The [existing regression](../../tests/test_regional_volumes.py) clips
the 20-site narrow case at its upper endpoint and checks two local
owners and a duplicate witness. The [paired replay](../../tests/test_buried_split.py)
checks connectivity and descendants. The [paired volume study](../../tests/test_throat_volumes.py) combines
physical side volumes, ownership and exits across **both** meshes,
including the still connected parent.

### Frozen inputs and predictions

Read the [registered geometry](../../docs/content/benchlab/synthetic/two_chamber_tube/buried_split_v1.json)
and the [two-mesh archive](../../docs/content/benchlab/synthetic/two_chamber_tube/buried_split_results_v1.json.gz)
at TopoMT `c67187a`. Verify the digests in the paired replay and the
[reference tests](../../tests/test_buried_split_reference.py). Use
`prediction.samples[0].probe_nm` and both `prediction.bounds` in each
selected case. Preserve the received binary64 values in nm.

| Case | Start (nm) | Lower (nm) | Upper (nm) |
| --- | ---: | ---: | ---: |
| `throat_first` | 0.215 | 0.21782955169677734 | 0.21783037185668946 |
| `narrow_interval` | 0.215 | 0.21783006429672241 | 0.21783011555671694 |

Build each 16-site [parent](../../devtools/benchlab/mouth_competition.py)
and its 20-site [partner](../../devtools/benchlab/buried_split_reference.py).
Require identical parent atoms, probe and hull. Recheck containment
of each added ball and the central carrier with source IDs 16–19.
In a ring plane the point farthest from its nearest corner is the
center of the square. With corners at $y,z=\pm3/8$ nm the four balls
cover that square when $(R_{\rm ring}+r)^2\ge 9/32$ in nm².
Check throat and end rings separately. The starting and lower probes
leave a passage. At the upper endpoint the throat is covered and
both exterior openings survive. Retain `reverse`
and `simultaneous` as negative controls for selecting a two-mouth
split. Neither supplies a selected probe.

### Calculation and acceptance

1. Freeze a case protocol and write a failing test for the missing
   comparison. Start with `narrow_interval` at 0.215 nm. Expand to both
   cases, three probes and two meshes, twelve observations in total.
   The plane is provided to the measurement only. Keep the existing
   graph search and its saved decisions unchanged.
2. Use [regional_volumes](../../devtools/benchlab/regional_volumes.py)
   on the whole hull and its two closed half-boxes. For each wet node
   $i$ retain $V_i$, $V_{i,L}$ and $V_{i,R}$. Check
   $V_i=V_{i,L}+V_{i,R}$ at **one radius at a time**. Require positive
   lower bounds for the open central parent's two contributions.
   On the original mesh recover the same split along faces. Fail a
   deliberately swapped terminal and an allocation by a single witness.
3. Check the full hull and both clipped domains using the
   [reference construction and volume checker](../../devtools/benchlab/four_window_chamber_reference.py)
   with all relevant atoms. Match the two local anchors and the
   original mouth patches. A new boundary created by clipping is
   an artificial section. Exclude it from the exterior mouth count.
   Check the retained pieces' connectivity, including the incident
   passage on each side when open. Record shared integration primitives
   between producer and checker. Their independent region assignments
   cannot rule out a shared integration error.
4. For each physical side and the whole, require a common intersection
   across the two meshes, their regional sums and reference bounds.
   Use the existing absolute budget of $10^{-9}$ nm³ per reported
   volume interval after outward rounding. Require resolved bounds
   for sums too. Distinguish proved zero, positive, and unresolved
   volume near zero. A bound that allows both zero and positive
   volume leaves the question open. Use independent exclusion or
   incidence evidence where a side must vanish.
5. At the upper endpoint, locate both children in the open parent,
   directly and via the lower endpoint. Verify positive volume in opposite halves and recover
   the correct original exit for each. Check containment and quantify
   the volume lost as the probe grows. The children's sum need not
   equal their parent's volume at the smaller probe.
6. Deliver a versioned table and replay notebook in the existing
   tube unit, with a per-node breakdown, the two exit assignments,
   numerical widths, failures and the cost of each route. Use
   [FeatureExtentReference](../../docs/content/user/feature_extent.md)
   to compare each whole-node side selection against its physical
   reference. Report the unavoidable whole-node error
   $\sum_i\min(V_{i,L},V_{i,R})$ separately from any excess error.
   This lower bound permits arbitrary node subsets. Check connectedness
   and terminal ownership before claiming an attainable corridor cut.

**Falsifiable prediction.** The whole-node error floor should be zero
on the face-aligned mesh. On the modified mesh it should be positive
at both connected probes and zero after closure because the covered
plane separates every surviving connected region by side. The physical
left and right volumes should agree across meshes at each radius
even where the error floors differ. Report this contrast explicitly.

**Result, 2026-12-14.** All twelve observations meet the
[registered predictions](../../docs/content/benchlab/synthetic/two_chamber_tube/throat_volumes_protocol.md).
Each open parent on the modified mesh contributes to both sides.
At the start either whole-node choice misplaces 0.035262 Å³ to
the precision shown. After closure the two children can be assigned
exactly. The [case](../../docs/content/benchlab/synthetic/two_chamber_tube/throat_volumes.md)
and [measurement record](../pending_proposals/dfnd_channel_junctions.md#dividing-one-wet-region-2026-12-14)
give exit ownership, numerical limits and cost. Keep the measured
pieces as volume controls for step 2. Their witnesses alone give
no first or second moments.

## 2. Measure local moments

For each disjoint piece $D$ of $S_r(B)$ integrate three additive
quantities about a common declared origin $o$. Put $u=x-o$.

$$
V=\int_D dV,\qquad m=\int_D u\,dV,\qquad Q=\int_D uu^{\mathsf T}\,dV.
$$

Store volume, three first moments and six independent second
moments in nm³, nm⁴ and nm⁵ respectively. Retain signed intervals,
including for off-diagonal entries. Combine contributions about
the same origin before normalization. For a contribution computed at
$o'$ use $h=o'-o$ and shift back with
$m=m'+Vh$ and $Q=Q'+hm'^{\mathsf T}+m'h^{\mathsf T}+Vhh^{\mathsf T}$.
Divide only with a strictly positive lower bound for $V$.

**Implementation order.** Start with a slow independent check on small
supports. Subdivide a known integration box into cells and bound each
monomial over each cell. Fully excluded cells contribute zero. Integrate
fully included boxes analytically. For uncertain cells multiply their
volume by the monomial range widened to include zero. An unresolved cell cannot
be assigned to a particular free component without ownership evidence.
Then examine extending the [clipped power-cell integrals](../../devtools/benchlab/junction_profiles.py)
to first and second moments. Retain a separate analytic or subdivision
check even if the fast route shares primitives with volume integration.

**Controls.** A centered free rectangular box of side lengths $a,b,c$
has $m=0$ and $Q/V=\mathrm{diag}(a^2,b^2,c^2)/12$. Remove a fully
internal expanded sphere of radius $s$ centered at displacement $d$.
Subtract $v=4\pi s^3/3$, $vd$ and
$v(dd^{\mathsf T}+s^2 I/5)$ respectively. Choose nonzero offsets of
both signs. Use these as integrator fixtures with declared domains.
Then check the [separated gates](../../docs/content/benchlab/synthetic/separated_gates/index.md),
the paired throat and their disjoint local pieces. Include a covered
box and a cut yielding a very small positive piece.

**Pass when** analytic values lie in the delivered bounds, independent
numerical bounds agree and subdivision recovers every entry of the
whole integrals. Predeclare absolute budgets by dimension using a
fixed length scale for the support, including entries expected to
vanish. Record unresolved precision if a resource limit is reached.
A certified volume alone supplies no certificate for $m$ or $Q$.

**Result, 2026-12-14.** The [registered controls](local_moments_protocol.md)
passed. The [face integrals and independent checks](local_moments.md)
cover 14 strict Python graphs and 252 wet node observations. Every
signed entry recombines across the supplied cut for its own node.
In B, opposite mixed moments cancel even when the two pieces cannot
communicate. Keep region identity alongside the sums. The
[notebook](../../docs/content/benchlab/synthetic/separated_gates/inspect_local_moments.ipynb)
replays the signed measurements from the three frozen tables.

## 3. Describe a region of interest

For each admissible assignment, sum its moments and recover

$$
\mu=o+m/V,\qquad C=Q/V-(m/V)(m/V)^{\mathsf T}.
$$

$\mu$ locates the centroid in nm. $C$ is the uniform-volume covariance
in nm². The inertia tensor per unit mass would be
$\mathrm{tr}(C)I-C$. Report the square roots of the covariance
eigenvalues as principal spreads. For an elongated support compare
the largest and second spreads by ratio only if the denominator
is resolved positive. Keep the reference frame and compare axes
up to sign. Bound eigenvalue uncertainty before claiming a direction.
For overlapping eigenvalue ranges report only a resolved subspace
or an undetermined direction. A nearly round region can have a well
determined centroid and no preferred axis.

- **Subdivision.** Recover the analytic box values after unequal
  splits and recombination. Compare the five staggered meshes on
  exactly the same boxes. Compute each of the four and twelve
  admissible partitions separately. An intersection, a union and
  a range over complete assignments answer different questions.
- **Shape and connectivity.** Compare elongated and flattened boxes,
  the [two separated pieces of the flattened cavity](../../docs/content/benchlab/synthetic/oblate_void/index.md)
  and the [cavity with an island](../../docs/content/benchlab/synthetic/void_with_island/index.md).
  Verify a centroid's clearance and membership before using it as
  a starting point. Preserve a blocked centroid as a valid geometric
  statistic and provide a separate checked witness where available.
- **Decision.** Compare carrier centroids, unweighted point PCA and
  integrated moments on matched supports. Report changes with mesh,
  changed support, and integration error separately. Require compatible
  moment bounds across equivalent meshes. Preserve each ambiguity.
  A common centroid cannot establish that two regions coincide.

## 4. Follow a corridor

The [first path checks](corridor_paths.md) recover the supplied axis
on the four-ring tube using the graph and atomic geometry with the
reference landmarks hidden. On the bend, two distance fields give a
feasible route. [Transverse refinement](transverse_centering.md)
reaches a proved limit with fixed supplied endpoints. The [automatic
experiment](automatic_corridor.md) selects points on the two openings
and verifies an interior limit on the complete pair of supports.
The [helix experiment](helical_corridor.md) checks two routes between
identical endpoints and shows why a short feasible path and a widest
path answer different questions. The [toroidal control](toroidal_circuit.md)
checks an enclosed circuit with a specified axis. The [four-ring
and bend sections](transverse_apertures.md) measure area, centroid,
widths and centered disk radius. The smallest sampled area changes
station with tangent scale. The [uniform, tapered and paired controls](feature_depth_and_sections.md)
separate supplied windows from the outlet and a downstream constriction.
The [four lanes](../../docs/content/benchlab/synthetic/simple_cubic_lattice/lanes.ipynb)
now retain disjoint volume bins and localized wall support in a straight
band with shared approaches. The
[single-opening controls](feature_depth_and_sections.md#continue-beyond-channels)
separate loss of access from loss of fit. The [opening survey](opening_shape.md)
now measures the free hull area by strip and the expanded spherical
wall by component and source atom on the well, groove and narrow tube.
The [paired lattices](lattice_exposure.md) extend the comparison to
49 openings per component and an exact volume with a range of exits.
The [dry follow-up](dry_banks.md) establishes the difference between
fully dry cell volume and full physical exclusion. The [passage
study](passage_banks.md) verifies a continuous lateral barrier and
six detours on the same tube interval at 1.4 Å, with a continuous
upward exit on the matched groove. Retain both dry partitions and
the separate area contacts when testing a change of triangulation.
Before assigning walls to route intervals, use the [strict contract](strict_contact_contract.md)
and [contact controls](dry_contacts_and_probe_reach.md). Distinguish a mesh
neighbour, a patch admitting the centre, a point reached by the
probe body and a curved wall limiting the centre.
The [fixed bands](wall_sections.md) recover center volume, curved wall
by atom and hull area on two grids. The [dry volume pilot](sweep_precision.md)
measures the probe body separately. The [complete sweep](passage_sweep.md)
identifies reached cells at dry depths up to three on the selected meshes.
The [mesh comparison](mesh_sections.md) now checks the same groove
sections and both SciPy lattices. The [planar follow-up](lattice_opening_bands.md)
resolves the strip width on both diagonal choices across the regular
lattice. The old provider run remains incomplete. Keep the physical
wall and the carrier inventory distinct. Dividing the interior volume and
curved walls between stations on a curved route remains a separate step.

The [straight route experiment](route_enclosure.md) measures the
enclosed stretches and escapes to specific openings on eleven right
prisms. The [U-shaped passage](u_sections.md) confirms why each
station needs its own connected piece of the transverse section.
All four oblique cuts contain a mouth that cannot be reached within
the plane from the chosen station. On the [recovered bend](bend_sections.md)
two secants at a fixed position give different access to a terminal
mouth. In the [tilted U](u_tilt.md) two agreeing secants miss a
range of orientations with lateral access. Retain the scale and
normal of each section. The [least departure study](u_departure.md)
now checks three physical exits in eight trials. Eight of the 24
infima require strictly greater width for passage. The
[directional trial](confinement_and_percolation_review.md#trial-of-six-rays-and-eight-octants)
finds inexpensive exit witnesses. On [curved and branched routes](route_escape.md)
the transverse frame finds 37 of 46 accesses. One turn recovers eight
more on the grids. Check opening support before launching a more
expensive search and include the cost of ownership. Keep unresolved intervals
separate from measured confinement and do not require a full search
for each routine query.

The [surface projection study](boundary_projection.md) shows that
location can change lateral access even when every projected area
agrees. Retain the two areas separately, the support of each opening
and the relation to the chosen path. Use the paired prisms, the
overlapping well and groove observations and the narrow tube cones
as controls against shortcuts in the decision by stretch.

The [opening filters](section_openings.md) now cover five route controls,
including a measured interval of lateral access on an offset fork.
Separate intersections from connected paths. The [cube and cap controls](angular_access.md)
show why a large physical hole, a large center opening and balanced
visibility answer different questions. The [oblique passage](oblique_window.md)
now compares targeting to angular sampling. Prefer a cheap witness
when available and preserve uncertainty on misses. On the dry side,
signed shore area vectors separate mirrored orientations. The dry
supports can stay fixed while probe access changes.

**Decision under #180, 16 December 2026.** Follow the
[agreed hierarchy](taxonomy_architecture_decision.md#passage-and-confinement).
For one pair of boundary sets first record the finite owners. Then
evaluate specified routes separately. The [full cubic block](../../docs/content/benchlab/synthetic/simple_cubic_lattice/index.md)
tests a continuous opening, a zero-length closure and an obligatory
band. The [fixed-endpoint follow-up](notebook_laboratory_checkpoint.md#where-to-resume-implementation)
checks four supplied routes and all 16 lane masks. A witness proves
a bypass. Necessity requires a verified separator for the stated pair.
The [U bend](u_sections.md#disjoint-volumes-and-repeated-visits)
recovers every coarse volume and per-atom wall contribution after
refinement. A layer visited twice counts once in space. Keep the
small strip around the split explicit. The [first-connection study](u_sections.md#finding-the-first-connection-from-the-upper-face)
recovers the height from the upper face with the reference withheld.
Only the growing slab guarantees that connectivity persists.
The [joint sweep](../../docs/content/benchlab/synthetic/simple_cubic_lattice/top_sweep.ipynb)
tracks four upper anchors simultaneously. A common depth interval
can hide two changes in a slightly compressed block. Even a proven
tie on the cube comes from four distinct passages. Preserve the
locations of those passes when studying junctions and test the two
alternative cuts of the Y. Keep the sweep outside routine detection.

**Decision, 14 December 2026.** A channel can support several routes.
Preserve the owner, model and query identity, probe, terminal pair or
closure condition, objective, algorithm, path coordinates and units,
incidence, limiting atoms, uncertainty and evidence for each. Require
the same endpoints for a direct objective comparison. Keep a graph
proposal separate from a feasible path and from a proved optimum.
Avoid counting duplicate curves as new features. Retain alternatives,
dead ends and circuits. A single line cannot encode a fork. Any future
probabilistic route requires an explicit transition law and ensemble.
Clearance alone determines neither probabilities nor rates.

1. **Path.** Form a candidate from incident regions and passage
   witnesses. Check every segment for strict all-atom clearance,
   membership in the intended support and the declared passage
   sequence. Refine or abstain on failure. Save arc length, minimum
   clearance along the path, limiting atoms and tortuosity (length
   divided by the nonzero end-to-end distance). A verified path
   bounds the shortest feasible length from above. Keep the capacity
   of that path separate from the best capacity over all paths.
2. **Sections.** Sample by arc length with a declared spacing and
   tangent estimation scale. Intersect each transverse plane with
   the specified corridor and retain the connected aperture containing
   the path point. Preserve other pieces and flag planes that revisit
   another arm or bend. Measure area, centroid, principal widths
   and the disk radius at the station on the resolved patch. Keep
   optimization over disk centers separate. An area-equivalent
   radius $\sqrt{A/\pi}$ can differ from the largest fitting disk.
   Record curvature and branch angles at the stated scale only.
3. **Volume and walls.** Use disjoint spatial bins for volume profiles.
   Intersecting transverse slabs along a bend can double-count.
   Separate interior sections, exterior mouth patches and the exposed
   expanded-atom surfaces used by the [wall-area experiment](probe_thermodynamics_and_kinetics.md#wall-area-from-the-change-in-habitable-volume).
   Retain atom IDs, area shares and unresolved wall attribution.

Recover straight passage and the supplied throat, then reject the
obstructed chord of the [bent tube](../../docs/content/benchlab/synthetic/curved_tube_120/index.md).
Retain checked paths at both probes of the [helix](../../docs/content/benchlab/synthetic/helical_tube/index.md)
and the [toroidal circuit](../../docs/content/benchlab/synthetic/toroidal_void/index.md)
without inventing exterior entrances. Compare spacing and tangent scales
before interpreting a minimum. Test a uniform passage, a taper and the
[distal throat edit](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/window_sides.md).
A local constriction, an arm-to-chamber window and a hull opening can
occupy different places. Require the correct physical role as well as
a localized measurement.

## 5. Locate and review motifs

**Straight tube transfer.** The [inferred chamber study](../../docs/content/benchlab/synthetic/two_chamber_tube/inferred_chambers.md)
uses the normal plane at the detected axial throat to delimit both rooms
in the paired meshes. The [implementation record](motif_extent_delivery.md#from-the-predicted-throat-to-both-rooms)
includes comparisons with independently verified half-volumes and tracks
the same selection when the channel splits. The [bend transfer](motif_extent_delivery.md#refined-bend-spatial-junctions-and-public-queries)
checks two orientations on a supplied curved route. The
[single-section delivery](physical_section_partition.md) now tests
whether chosen patches separate their relevant mouths or leave a
bypass. The [joint-section delivery](joint_physical_partition.md)
checks several selected patches together in the Y, paired forks,
four-window chamber and rejoining side arm. The returning path
remains open for either single cut and closes for their union in
both the original and reserved geometry. The [boundary-alternative
delivery](boundary_alternatives.md) overlays competing cuts at each of
two Y radii, then transfers to offset and wide windows and an exposed
wall. The [terminal incidence study](terminal_incidence.md) now verifies
the direct arm attachments on the unequal fork and both staggered
chambers. It identifies three satellite centers on the Y at 2.35 Å
that contain the minimum-total-hop witness and miss the independent
origin. The [corridor geometry study](corridor_core_localization.md)
localizes both Y captures and both unequal forks from their terminal
transects. [Turning routes](turning_routes.md) recover both doglegs
and expose the difference between a valid physical route and accurate
core localization on the Y. Replaying fixed cut positions at a larger
radius distinguishes the loss of a selected west section from
branch closure. The [combined decision](junction_decision.md)
passes for a single three-mouth junction on both Y captures and
three dogleg captures. Retain the connected common support and
its alternative spatial boundaries for the parent-motif review.
The [inferred bounds on the crossing and paired forks](inferred_junction_boundaries.md)
recover the individual junction pieces and the straight connector.
Keep the measured variation across valid cut offsets. The
[side-root study](inferred_side_roots.md) infers the individual
attachments and the branch extent in the blind and returning
controls. Carry these verified supports into the public parent
review with the scope and abstentions of each method.

**Compare on identical inputs.** Save the graph prediction first.
Add measured spatial support, then probe-radius evidence. Finally
test whether first exits or directed routes resolve a remaining
ambiguity. Run each comparison on the same physical candidates.
Record ties, abstentions, false assignments, computational cost and
regressions on earlier controls. Require an observable improvement
on a reserved geometry before adopting a more expensive rule.

**First candidate for the Y.** Start from the [two retained separators](../../docs/content/benchlab/synthetic/branched_tube_y/index.md#how-much-of-the-y-belongs-to-the-fork)
of seven and eight nodes. Keep both predictions. For each, follow
the three outgoing corridors to a sequence of transverse sections
at fixed physical distances. Trace the connected region between
the three sections while keeping any route around them. Ask where
each arm first has a distinct, persistent section leading to its
own mouth. Test whether both seeds recover the same central support
and whether the arm identities persist when the section spacing
changes. A bypass, two rejoined arms or multiple equally supported
cuts must remain visible. A minimum near a wall can be a throat in
an arm. It does not by itself mark the junction. Compare the two
reconstructions by their symmetric difference in accessible volume
and their incident corridors before revealing the reference origin.

**First measurement, 16 December 2026.** On the [Y at 2.4 Å](../../docs/content/benchlab/synthetic/branched_tube_y/index.md#can-three-transverse-sections-delimit-the-fork)
all three starting cuts and both spacings recover the same incident
arms. Neither thinning order gives a unique boundary. Changing the
step shifts more space than changing the order. The [checkpoint](notebook_laboratory_checkpoint.md#where-to-resume-implementation)
records the original location failures, free extents and the
control using common plane positions. Keep the mean and the full
reconstructed volume separate when testing a center.

**Common-plane control, 16 December 2026.** The [same planes](../../docs/content/benchlab/synthetic/branched_tube_y/index.md#does-the-fork-move-when-both-cuts-use-the-same-planes)
remove the observed order difference at all three spacings. The
western sections needed a follow-up connectivity proof. End the
spacing experiment here. Keep the original failed location tests.
Use a held-out unequal-arm junction and a matched bend for the next
selector test. First review what a reader can already recover in the
[wet feature panel](wet_feature_delivery.md#recommended-order-and-stopping-rules).

**Reserved transfer, 20 December 2026.** Both
[unequal junction and matched bend](unequal_arm_junction.md) pass their
opening and incidence checks. The graph cut recovers the displaced
fork within both frozen tolerances. The spatial scan contains the
reference voxel and increases the summed spatial error. Preserve
both outcomes when assessing section placement in a narrowed arm.

**Adjacent forks, 20 December 2026.** On the
[paired-fork and crossing controls](paired_junction_corridor.md),
both strict backends recover the same connector volume assignments.
The two graph thinning orders trade retained reference corridor
volume against excess extent. The wider merged cut absorbs almost all
of the reference connector. Keep this comparison when testing the
selection of more than one spatial boundary within a component.

| Question | Controls and decision |
| --- | --- |
| Where do three arms meet? | Revisit the two thinned Y cuts and the 31-region separator. At 2.4 Å require a connected region meeting the three supported arms. Replay the [original location and band tests](../../docs/content/benchlab/synthetic/branched_tube_y/junction_v1/protocol.json), including the 2.5 Å point tolerance and 4 Å witness tolerance. Report full spatial extent separately. Preserve the two-mouth bend at 1.4 Å. |
| How many branches are there? | Compare [one crossing](../../docs/content/benchlab/synthetic/four_arm_crossing/index.md) with [two forks](../../docs/content/benchlab/synthetic/paired_channel_junctions/index.md). Recover arm incidence, the intervening corridor and the scale at which they become unresolved. Test blind, wide blind and rejoining side arms by their actual destinations and bypasses. |
| Where does a chamber end? | Replay the [whole-region limit](../../docs/content/benchlab/synthetic/chamber_with_four_windows/whole_region_limit.md), both offsets and the staggered alternatives. Compare missed and excess volume, connectivity and mouth ownership. Preserve alternative partitions if several meet the same physical requirements. |
| Is a depression enclosed laterally? | Compare the [groove, tube and cubic controls](../../docs/content/benchlab/synthetic/local_exits_and_walls.md) with wall evidence and the anchored escape brackets. Preserve inconclusive scans. A finite set of probes without trapping cannot exclude it between samples. [#180](../pending_proposals/dfnd_channel_wall_evidence.md) owns the catalogue decision. |

Before a new selector, freeze the baseline, the physical scale and
error tolerances, the primary comparison and at least one unseen
transfer. A useful next transfer is an unequal-arm Y with a displaced
junction and a matched bend. Verify the geometry first. Withhold
the construction origin, arm directions, desired windows, validator
labels and evaluation-only landmarks during inference. The cases in
the table are already known. Replaying them tests regression.

### What the other studies receive

- **Multiscale.** Follow a fixed landmark or explicitly matched
  descendants across radii. Plot habitable, mouth-reachable and
  sealed volumes against radius within the same selection. Determine
  access to any mouth in the full hull before clipping. Count each
  position just once even if it can reach several mouths. Check that
  reachable and sealed volumes sum to the habitable volume. Separate
  growth in place from connection to another
  basin. Keep depth in hops separate from clearance in length units.
  [Radius tree and growth](feature_and_motif_development_plan.md#probe-radius-merge-tree)
- **Stochastic analysis.** Compare equilibrium volume, first-exit
  probabilities, visits and directed-route support on common bins.
  Preserve raw crossings including seams. Require a separate model
  for entry into a fractional region. [Probe experiments](probe_thermodynamics_and_kinetics.md#spatial-inputs-from-the-dfn)
  own interpretation, validation and any time scale.
- **Other surfaces.** Preserve dry cells, neighbors, atom IDs and
  boundaries. Outward relief needs its own reference surface and
  orientation. An interface requires identified participants and
  patch support. [Regional chemistry](../pending_proposals/topographic_physicochemistry.md)
  can use the lining and measured atom areas once qualified.
  [Dynamics](dynamic_topology.md) follows the static controls.
  Retain provenance for later frame matching. A probe sweep is a
  different experiment from a molecular trajectory.

### Delivery and stopping rules

Keep experiments opt-in in BenchLab. Reuse the graph for candidate
selection and restrict costly integration to requested supports wherever
possible, keeping all relevant obstacles. Record time and peak memory
separately for construction, selection, geometric measurement, reference
and walks. Start with one worker. Evaluate acceleration after a checked
baseline. Store the input hash, query and backend, method, units, precision
request, bounds, source and result keys, costs and replay commands in
the case record. Keep frozen observations intact. Reproduce the reader's
notebook from its own downloads.

At each step update the [active checkpoint](notebook_laboratory_checkpoint.md#where-to-resume-implementation)
and [owning study](../pending_proposals/dfnd_channel_junctions.md).
A conflict with independently checked geometry requires a minimal
reproducer and maintainer discussion before changing DFND. An
unresolved interval or multiple admissible labels stays visible.

Review one result at a time under [stage 6](feature_and_motif_development_plan.md#6-review-and-deliver-each-result).
A scalar can describe a parent. A localized chamber or junction can
remain a native motif with recoverable support. A new public
**topographic feature** requires its own identity, supported relations
and a reproducible reader example. Preserve the current [public
contract](../topography_conceptual_contract.md), [feature map](../../docs/content/user/feature_hierarchy_doc.md)
and [native catalogue](feature_catalog.md) until that review. Exercise
both strict backends, alternate units, optional attribution, saved
reading and the unchanged wet and dry graphs before public adoption.
