# Depth, internal hierarchy and paths

A connected region can contain several chambers and narrow internal contacts.
DFND can describe that structure without replacing the component's primary
support or assigning each subregion a new family.

The [local shape extent reader](../user/reading_topography.md#how-much-of-a-pocket-has-each-local-shape)
uses sections through a captured wet parent. Its intervals describe
the pieces associated with measured shape observations, including
competing assignments and the rest of the parent. The original wet
regions and physical openings stay traceable across the virtual cuts.
The extent reader preserves the parent family.

## Topological depth

For a component with exterior links, boundary nodes are its nodes incident to
those contacts. The initial depth is the smallest number of internal graph
edges from a node to that boundary set. Connected subsets of a depth layer
form depth regions.

This distance is dimensionless. Refining or changing the mesh can change its
value without changing a physical length proportionally. For a sealed component
with no exterior boundary, the current flat-depth convention does not mean its
interior is physically shallow; the chosen exterior-distance construction has
no starting boundary there. All of its stored node depths are zero. For an
accessible component, propagation uses the admitted transit graph, including
enabled connectors; a stored depth is not a count restricted to resident nodes.

The [bottom-up BenchLab study](../benchlab/synthetic/channel_with_blind_side_arm/bottom_up.ipynb)
uses the original strict wet regions and every resolved mouth at one
probe radius. Place the mouths at the top, at zero hops, and deeper
regions below. As a cut rises, retain everything below it and watch the
connected groups grow and join. Equally deep adjacent regions enter
together. The dendrogram records their mergers and the companion diagram
counts the regions in each group. An enclosed region has no ocean depth
in this study.

Use the [component analysis API](component_analysis.md) to apply this
sweep, absorbing walks and path-ensemble measurements to a captured DFN.
From a registered parent, the [depth motif query](../user/reading_topography.md#find-depth-cores-and-saddles)
returns each birth plateau and the first depth at which its group joins
another. At a merge, retain the plateaus that contact two or more
previously distinct deeper groups, together with the free crossings that
connect them. A plateau touching only one deeper group contributes to
growth at that depth. A depth cut includes every region at or above the
chosen count, with the core IDs of each resulting connected group.

The [surface pass query](../user/reading_topography.md#does-the-saddle-lie-on-a-continuous-wall)
uses the upper envelope of expanded spheres on a designated
coplanar wall. It follows connected sublevel sets of wall height,
processing equal events together. Lifted probe centers associate the
two basins and pass witnesses with their spherical wall patches.
The finite interior route and its hop-depth join have separate
support. For detached banks a disjoint closed-ball cover at the
requested thickness certifies wall-layer separation.

The [three-arm junction experiment](../benchlab/synthetic/branched_tube_y/junction.ipynb)
measures a separate hop count from each opening of a finite strict component.
In the Y-shaped tube at a probe radius of 2.4 Å, all three openings belong
to the same channel. One local region minimizes the sum of their hop counts.
Its free probe position lies 4.445 Å from the construction origin, outside
the declared 2.5 Å tolerance for locating the junction.

The [first-exit experiment](../benchlab/synthetic/branched_tube_y/first_exit.ipynb)
asks which mouth a walker is likely to reach from each region. Its most
balanced choice falls within that tolerance on the Y. The same criterion
can favor a point on an arm when arm lengths differ. Distance from each
mouth provides a second measurement. In the synthetic Y, removing the
three branch fronts separates the terminal corridors, while the fronts
themselves occupy five disconnected pieces.

### Distances and first-exit probabilities for a channel

The public operation `topography.get_channel_mouth_profile(channel_id)`
uses the original finite regions of a strict `shared_faces` channel at the
selected probe radius. For each registered mouth $a$, a multi-source graph
search starts at the regions incident to its hull patches. The result
$d_a(v)$ is the minimum number of interior crossings to that set.

For the walk, let $w_{vu}$ count the connected interior crossings between
regions $v$ and $u$, and let $b_{va}$ count the absorbing hull patches of
mouth $a$ incident to $v$. Each connected coplanar overlap counts once.
Write $z_v=\sum_u w_{vu}+\sum_a b_{va}$. The first-exit probability solves

$$z_v q_a(v)-\sum_u w_{vu} q_a(u)=b_{va}.$$

All mouths share one sparse matrix factorization. The reader checks the
equation residuals and that every region's exit probabilities sum to one.
Distance zero means the mouth is incident there. The walker can take
another interior crossing before it exits. Neither a physical clock nor
a free-area weighting is specified by the equal-crossing rule.
[Public example](../user/reading_topography.md#which-exit-can-a-walker-reach-from-here)

For an experimental junction study, subtract the shortest mouth-to-mouth
distance $D_{ab}$ from $d_a(v)+d_b(v)$. This detour counts the extra hops
required to go via $v$. Low values for every pair can reveal a common
interior band. In the Y, a connected 31-region band separates the three
mouths and contains the reference origin. Its extent leaves the position
of a localized motif open. [Experiment and two-mouth control](../benchlab/synthetic/branched_tube_y/graph_arms.ipynb)

## Access profiles and the funnel descriptor

At each represented depth $d$, the current descriptor selects the largest
resident-node capacity at that depth:

$$q_d=\max_{T\text{ resident},\ \operatorname{depth}(T)=d}R_T.$$

Levels without eligible nodes are omitted. With at least four levels, fit
$\hat q_d=a+bd$ by unweighted least squares and calculate

$$g_{\rm funnel}=\frac{b(d_{\max}-d_{\min})}{\max_d q_d},\qquad
s=1-\frac{\sum_d(q_d-\hat q_d)^2}{\sum_d(q_d-\bar q)^2}.$$

`gradient` is $g_{\rm funnel}$, negative for narrowing inward; `steadiness` is the fit score
$s$, stored rounded to four decimals. The implementation uses $s=0$ for a
constant profile and $g_{\rm funnel}=0$ if the maximum capacity is nonpositive. With fewer
than four levels, `funnel` is `None`, not a negative detection. As elsewhere in
the morphology diagnostics, the fallback for an empty resident list is the
full component node list.

The provisional `is_funnel` rule requires $g_{\rm funnel}\le-0.4$ and the **unrounded**
$s\ge0.8$. A constant-radius profile fails the narrowing test even if it looks
like a well-defined tube. Multiple branches at one depth are collapsed to their
maximum, so this profile is not a clearance measurement along one chosen path.
It does not measure a physical transport gradient or free energy, and does not
automatically promote a public Funnel feature. The single-cell tetrahedron has
neither enough levels for this fit nor enough centers for PCA elongation.

## Transverse routes to the hull

At a free station on a strict wet parent, specify a transverse plane
in the captured frame. The
[section exit query](../user/reading_topography.md#can-the-probe-leave-sideways)
tests the four signed directions of two orthogonal axes in that plane.
For positive plane slope along the ray, divide the slack of each hull
plane by its slope. The smallest positive ratio gives the first exit
point. Check the closed segment against every expanded ball that can
intersect its bounding box. A tangency anywhere on this segment blocks
that direction. The original free hull patches identify the physical
opening of a clear ray. Other orientations or bent paths remain
possible when every tested direction is blocked.

In the [connected section calculation](../user/reading_topography.md#can-the-probe-reach-an-opening-by-turning),
restrict the power cells to the section or to the hull clipped by both
slab caps. Within each resulting convex piece the free region is the
part strictly outside its owning expanded ball. A free point in a
face can move away from the ball along that face to reach a free
vertex. The connected free vertices and edges therefore also recover
which pieces can reach the original hull. A boundary witness resolves
to the captured free patch and opening. Reaching a virtual cap
describes longitudinal access within the selected slab.

On a finite slab, the [optional boundary calculation](../user/reading_topography.md#what-forms-the-wall-of-a-passage-segment)
integrates expanded-sphere patches from the power cells of the selected
connected piece. Planar facets enter the signed-flux integral and the
reported curved wall belongs to the spheres. For structural dry
neighbors, clip the wet–dry polygons on the common subdivision and
retain each polygon of positive area facing a wet tetrahedron occupied
by that piece inside the slab.

For a [supplied polyline](../user/reading_topography.md#compare-access-along-a-route),
verify each segment against the captured hull and expanded atoms. The
chosen interval on a segment lies wholly in the slab between its caps.
Every point of the interval can follow the clear segment to its midpoint,
so the same connected piece supplies the access result everywhere along
that interval at that slab scale. The result retains the caps, physical
openings and any unresolved ownership for each window. The length summary
is measured along the polyline, merging overlapping intervals with the
same outcome on each straight leg.

## Capacity merge hierarchy

The strict [capacity motif query](../user/reading_topography.md#follow-capacity-cores-as-the-probe-radius-changes)
holds the captured hull and atomic radii fixed. Increasing the probe
shrinks the free set by inclusion, so each larger-probe component
belongs to at most one component at a smaller sampled radius.
Location of a free witness establishes that membership. The sweep
keeps the lineage ending at the captured parent and returns a
sampled appearance and first join for each observed lobe. A join
route uses the original wet regions, face patches and seams of the
smaller cut. Independent opening tracks distinguish gaining a path
to the exterior from joining another lobe inside.

### Local-capacity hierarchy

Inside each current component, the implementation processes its admitted
internal transit edges in descending gate capacity. Basins carry their largest
node residence capacity. When two basins join at capacity $R_{\rm join}$, a prominence-like
quantity is

$$\pi=R_{\rm peak,lower}-R_{\rm join}.$$

Joins with $\pi\ge0.1$ nm (1 Å) produce throat candidates and associated chamber
candidates. This is the current fixed default of the internal builder; it is
not exposed as a public `DFNDQuery` setting. The floor has length units, whereas
the funnel gradient is dimensionless. Supports, parent-component keys and navigable
motif relations retain the basins and joining faces. Symmetric lobes can be
siblings under the same throat rather than an arbitrary nested parent/child pair.

These are provisional descriptors of the present component graph. The reported
`separation_radius` is the joining gate's capacity, not a universal physical
transition radius. Residence changes, excluded-atom checks, exterior-contact
regrouping and the selected query policy can affect the full decomposition at
another probe.

In particular, `flag_only` leaves suspect faces admitted: using `transit_edge`
does not universally eliminate intrusion flags. The graph policy remains part
of the hierarchy's context.

## Three uses of a narrow region

An internal admitted throat joins parts of one component. A nonpermeable wet/wet
boundary is a constriction between components at that query. A bank separating
regions is solid-side support. Their geometric roles and evidence differ even
when a renderer depicts each as a narrowing.

The compatibility `bottleneck` motif is a selected/ranked hierarchy descriptor.
It is not necessarily the minimum clearance of a globally optimal physical path.

## Where a chamber meets an arm

A **throat** describes a local narrowing along a passage. A **chamber
window** marks the transition from the chamber into an arm. They
can coincide. In the [staggered chamber](../benchlab/synthetic/chamber_with_staggered_arm_closures/branch_measures.md)
the narrower of two sections lies at the window in the north arm
and beyond it in the east arm. The [paired walks](../benchlab/synthetic/chamber_with_staggered_arm_closures/fixed_sections.md)
also distinguish crossing a section from reaching a chamber core.

Here the construction supplies the windows. These internal sections
are distinct from contacts with the exterior. DFND does not register
a window as a child in `Topography`.

## What the current channel skeleton computes

The skeleton helper uses the permeable **resident** subgraph. It ranks native
mouths by carrier area, selects the two widest usable contacts and chooses a
shortest route by center-to-center distance. Gate summaries are conditional on
that selected route.

This differs from maximizing the minimum capacity over all paths, from finding
every branch of a channel, and from validating an all-atom collision-free center
trajectory. Straight segments between cell centers can encounter obstacles.
A resident-only skeleton may also omit connectivity that the full component
obtained through nonresident connectors.

The [straight-tube notebook](../benchlab/synthetic/straight_tube_narrow_dense/dfnd.ipynb)
checks the selected candidate's complete segments against all balls. At its
initial source `b07a20e`, the 1.4 Å skeleton has a negative clearance margin
although a different independently certified bent route exists. The native
`is_collision_validated=False` flag remains accurate; a graph visualization
is insufficient for physical navigation. General certified paths remain #76.

The existing `topomt.dfnd.centerline.channel_branch_skeletons(raw, component)`
helper adds visual secondary routes from extra usable mouths to the primary
path, using shortest resident-graph distances. It returns an empty list when
there is no primary skeleton or no qualifying extra route. The primary helper
`channel_skeleton` returns `None` when it cannot construct its selected path.
Neither helper enumerates every internal branch or validates collisions; a
completed component analysis need not yield a skeleton.

Two BenchLab studies illustrate why feature identity and route choice
are separate questions. The [helix](../benchlab/synthetic/helical_tube/routes.md)
offers both a short crossing and a widest passage between the same
points. In the [toroidal cavity](../benchlab/synthetic/toroidal_void/circuit.md)
a closed circuit disappears when a single face patch closes, while
the void stays connected. These experiments specify a probe, a route
objective and a check of the entire curve. The skeleton helpers above
retain their original scope.

In the [wide/sparse tube](../benchlab/synthetic/straight_tube_wide_sparse/dfnd.ipynb),
the selected interior candidates at 1.4 and 2.5 Å pass complete all-atom segment
checks, with minimum clearance 3.607542780 Å. Their native validation flags stay
false. The independently verified axis has clearance 3.906596981 Å and separate
outward tails; neither candidate construction claims a globally optimal path.

```{figure} figures/persistence_axes.svg
:alt: Capacity hierarchy within one query, probe changes on fixed coordinates and temporal changes on different coordinates form three distinct analysis axes.

Internal capacity hierarchy, probe-scale correspondence and temporal tracking
are separate analyses, even when they share support identifiers.
```

The [dumbbell reader](../benchlab/synthetic/dumbbell/dfnd.ipynb) checks this
distinction on named physical anchors. At 1.4 Å they share a public Void whose
two provisional chamber candidates and one throat retain source supports and
reach the parent's `.motifs`; they are not standalone Chamber children. At 2.2 Å
the anchors reach distinct Voids, each without an internal hierarchy in that
profile. A local gate descriptor is not an independently optimal physical
bottleneck, and query-local display IDs do not establish cross-probe identity.

## Public interpretation

A strict result with two physical openings supports an [axial throat query](../user/reading_topography.md#where-does-a-straight-passage-narrow)
on its registered parent. The query verifies each endpoint on a free
opening patch and checks clearance along the entire chord against all
input spheres. When the chord supports a resolved interior minimum,
the returned inner and outer segments bound the connected part of the
chord around that minimum that a larger comparison probe cannot occupy.
The comparison radius lies halfway between the upper bound on minimum
clearance and the smaller lower clearance bound at the ends. Multiple
compatible minima remain visible. This measurement describes the chosen
axis. Three-dimensional chamber extent and the widest possible path
require separate evidence.

For a supplied polyline, [route clearance](../user/reading_topography.md#measure-clearance-along-a-route)
checks the endpoints and the intervening segments at the captured probe.
It minimizes the distance from every source sphere over each closed
segment and retains possible tied positions. The associated radius
bound describes the supplied route, with endpoint minima distinguished
from interior minima.

For three or four openings, [junction hypotheses](../user/reading_topography.md#inspect-candidate-junctions)
use the graph region distances for each terminal triple. Candidate bands
retain terminal incidence and interior corridors. Different topology
signatures can preserve the same set of mouths, as in the paired forks.
Graph regions supply coordinate witnesses and carrier atoms. Delimiting
their physical fractions uses a separate spatial calculation.

The [physical junction evaluator](../user/reading_topography.md#do-these-cuts-delimit-a-junction)
checks a supplied center and competing sets of cuts on a three-mouth
channel. Each accepted set leaves a central piece directly connected
across the cuts to three separate pieces, each with one original
opening. It returns the common and possible extent across the accepted
sets, with optional volume bounds, and records why a set was rejected.

The [channel motif query](../user/reading_topography.md#find-junctions-and-side-arms)
proposes boundaries using wall-centered approaches, with turning routes
as a fallback on three-mouth controls. On the four-mouth controls it uses
the graph to propose exterior arm groups, then verifies incidence between
the physical pieces. On two-mouth controls with a checked straight axis,
it scans for lateral apertures and tests whether they bound one side space.
Each measured extent refers to the captured probe radius and tested sections.

The [physical section query](../user/reading_topography.md#does-a-physical-section-separate-the-passage)
clips the finite free space into two halfspaces and recovers the
connections through each free planar patch. Blocking one patch leaves
all other connections available. At strictly free points, a path on the
closed halfspace can be displaced slightly into its interior, retaining
clearance. The clipped topology therefore supplies the side pieces of
the cut without using the ocean as a shortcut. Opening incidence and
optional volume bounds refer to the original captured parent. A local
narrowing may support several valid section locations.

To measure one crossing, request `include_portal_area=True`. DFND
integrates the free area inside the plane's hull polygon and returns
the bounds for the connected patch containing the station. This
measurement uses the captured probe radius. It is independent of
whether another patch provides a bypass and of which way the plane
normal points. Comparing consecutive sections also requires a
direction of travel and a distance between stations.

The [joint section query](../user/reading_topography.md#what-space-do-several-sections-delimit-together)
arranges several planes into convex sectors and matches every interface
fragment to its original free planar patch. An accepted path can avoid
intersections of two or more planes by a small perturbation within the
strictly free space, so positive-area interfaces suffice to assemble the
sectors. Several individually bypassable patches can separate a passage
when blocked together. The [chamber and returning-arm controls](../benchlab/synthetic/chamber_with_four_windows/joint_partition.md)
show both ways the arrangement can delimit space. Measuring the surviving
pieces is optional because it requires integrating clipped wet-region
fractions within the original mesh.

The [chamber evaluator](../user/reading_topography.md#how-much-of-a-chamber-is-shared-by-several-cuts)
represents the supplied alternatives on one disjoint arrangement. It checks
the core witness and the direct incidence to single-mouth arms. Intersection
and union of the surviving center pieces give the common and possible
supports. Integrate their difference over disjoint pieces to obtain a disputed
volume. The chosen window sets define the scope of the uncertainty.

On a matched-ring axis the [serial chamber measurement](../user/reading_topography.md#read-several-chambers-in-order)
uses every certified transverse throat. In axial order, a peak in
room $i$ must be strictly beyond the first $i$ cuts and strictly
before every remaining cut. These signs identify a slab. The joint
partition must find exactly one connected part in each slab, with
one peak inside it. Restoring the selected patches must give a path
with one positive-area portal per adjacent pair. Only its terminal
parts may have original exterior openings, one each. The
[four-room example](../benchlab/synthetic/two_chamber_tube/axial_chain.md)
shows why two throats with the same closure radius need distinct
incidences. A bypass or an uncertain assignment leaves the entire
chain unreported and supplies a reason.

Native motifs can be read on the parent result.
[Registering the chain](../user/reading_topography.md#register-every-room-in-a-chain)
requires a registered Mouth at each end. Each chamber has one `part_of`
relation to the Channel. It records one oriented portal at either end
of the chain and two for each interior chamber. Adjacent chambers share
the same free section and retain opposite sides. Each interior support
is the intersection of the parent with both oriented half-spaces.
The [two-chamber operation](../user/reading_topography.md#register-the-chambers-within-the-channel)
remains available for a single throat and returns the same two IDs.

Historical hierarchy toys provide engineering evidence for these descriptors.
They are not automatically new qualified BenchLab cases or a guarantee of
biological transport through every detected narrowing.
