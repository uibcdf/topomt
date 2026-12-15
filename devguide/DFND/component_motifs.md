# Characterizing topographic features and motifs from the DFN

A channel can have two openings, widen into a chamber, narrow at a throat and
continue to the other end. The finite wet component answers where the probe
can travel at this radius. Describing the chamber and throat also requires
locating the widening and the constriction along that route. A **motif** records
such structure on its parent. A public **topographic feature** has its own
identity, spatial support and method of identification. An opening can supply
a registered `Mouth` child. The dumbbell's provisional chambers are inspectable
on their parent. [Native object model](object_model.md) · [Public feature map](../../docs/content/user/feature_hierarchy_doc.md)

## Resources for reading a DFN

| Resource | What we can use today | What it can help us investigate |
| --- | --- | --- |
| Finite wet regions and their incidence | In `shared_faces`, a node is a connected region of probe centers inside one tetrahedron. A connected free patch of a shared face joins its incident regions. The same tetrahedron or face can support several distinct passages. | Track which side of a gate reaches each arm or chamber. The [six-atom control](../../docs/content/benchlab/synthetic/separated_gates/index.md) distinguishes routes sharing a carrier. |
| Dry components and walls | Fully dry cells retain their source atoms, face neighbors and boundary evidence. The local-capacity model also describes wall and lining contacts with dry banks. | Identify which atoms and walls enclose a passage, separate two regions or leave one side open. Regional convexity or mixed relief needs its own supported surface measurement. [Dry topology](../../docs/content/dfnd/dry_topography.md) |
| Connected openings on the exterior | The strict query gives each resolved opening on the finite hull its own patches and owning wet component. | Distinguish one opening spread across several faces from several exits reached through the same interior. Inspect physical openings and the children registered by the catalogue separately. |
| Depth and routes | The local-capacity query groups connected nodes of equal minimum hop distance from the exterior and supplies visual channel skeletons. Strict channels expose per-mouth distances and equal-crossing first-exit probabilities. | Find blind ends and locate junctions. A physical length needs a traversable route with stated units. [Public profile](../../docs/content/user/reading_topography.md#which-exit-can-a-walker-reach-from-here) |
| Node and gate capacities | Local residence and gate radii, the capacity merge tree, elongation, wall contacts and funnel profiles describe how the available space changes within a component. | Locate expansions and internal constrictions. Ask what radius can reach an anchor by its best complete route and whether another route bypasses the narrow step. |
| Changes of probe radius | At fixed coordinates, atomic radii and hull, a larger probe has a subset of the smaller probe's free space. A region can lose openings, split or disappear. | Compare the regions containing the same physical anchor and their incident openings at each radius. Test where access is lost while residence persists. [Scale and dynamics](../../docs/content/dfnd/scale_and_dynamics.md) |

### Studies and the decisions they support

| Scientific question | First independent controls | Study record |
| --- | --- | --- |
| Which part of a depression accommodates a probe that cannot escape? | A perforated shell with a bracketed transition, an upward-open groove and a thin tube that fragments | [Anchored fit and escape, Forgejo #178](../pending_proposals/dfnd_anchored_escape.md) |
| Where do corridors meet and how many arms reach that junction? | A three-arm tube with verified paths, a bent through-tube and a ring with a verified circuit | [Channel junctions, Forgejo #179](../pending_proposals/dfnd_channel_junctions.md) |
| What physical wall evidence warrants a channel or exposed-region name? | The regular and displaced cubic lattices with 49 matched openings, compared with a laterally enclosed tube | [Wall evidence and catalogue promotion, Forgejo #180](../pending_proposals/dfnd_channel_wall_evidence.md) |

The [development plan](feature_and_motif_development_plan.md) turns these proposals
into six implementation stages. The [spatial itinerary](spatial_characterization_itinerary.md)
connects graph candidates to partial volumes, moments, traversable paths and
wall measurements. Keeping the physical support fixed lets us ask whether a
change of mesh moves the measured boundary or merely redistributes nodes.
The [laboratory checkpoint](notebook_laboratory_checkpoint.md) retains the case
sequence and the maintainer's pending catalogue decision.

An [exploratory random-walk calculation](../evidence/dfnd_absorbing_walk_v1/README.md)
compares equal and free-area weights on the same two-mouth shell. Starting at
the origin measures escape. Starting at a mouth also distinguishes the chance
of traversing the shell from the duration of a successful crossing. A
three-state chamber control relates equilibrium volumes, basin exit and
flight time. [Excursions from the ocean](../evidence/dfnd_absorbing_walk_v1/README.md#excursions-from-the-ocean)

For a funnel, follow a probe from an exposed part of the same component to
the pocket core. The proposed study distinguishes a route along the wall,
the probability of taking it, and the time spent inside. Neighboring
components can also have tetrahedra with a common atomic edge. That edge
identifies shared geometric support even when the probe cannot pass between
them. [Probe thermodynamics and kinetics](probe_thermodynamics_and_kinetics.md) · [Shared-edge study](feature_and_motif_development_plan.md#shared-delaunay-edges-of-distinct-wet-components)

A clearance in Å is a measurement on a named support. A widening, narrowing
or junction can be a localized motif within the same channel. For a public
child, specify what the user can locate, how to recover it and which relation
connects it to the parent. A broad junction can have a degree even when the
evidence leaves its representative point undetermined.

## Following a chamber as the probe gets smaller

Consider a chamber between two necks of a tube. A large probe might fit at
the center while both exits are closed. As the radius decreases, the chamber
can grow along a wall or join another habitable region. One mouth can become
reachable before the other. To distinguish these events, the proposed study
fixes the atomic geometry, radii and center hull. It chooses an interior
anchor in the chamber and maps three limiting radii at each position. Under
the strict clearance convention each limit is a supremum.

| Radius at position $x$ | What its spatial distribution would tell us |
| --- | --- |
| Largest probe that fits at $x$ | Where there is room for a probe, including inside a sealed chamber. The limit is the clearance to the nearest atomic surface, accounting for all atom radii. |
| Largest probe that can travel from the chamber anchor to $x$ | Which parts of the interior join the anchored chamber as the probe gets smaller. A merger can bring in an entire neighboring region. |
| Largest probe that can travel from $x$ to each mouth | From which entrances each part can be reached and at what scale a second route becomes available. |

Follow paths inside the finite hull. Identify each entrance by a fixed boundary
window and track the individual free patches when openings split or merge. For example,
the shell with unequal openings has one free region at both 1.4 and 1.0 Å.
Only the smaller probe gains access to the second opening. [Unequal-opening control](../../docs/content/benchlab/synthetic/two_openings_pinhole/index.md)

The tapered tube illustrates the difference between fit and access. For probes
of 2.4, 1.4 and 0.6 Å, the furthest **tested** axial positions reached by a
verified straight path from the wide entrance are at $z=4$, 8 and 10 Å,
respectively. At 0.6 Å the probe also fits at $z=14$ Å, inside a separate void.
Measure growth using the volume of positions available to the probe **center**.
In tetrahedron B of the six-atom
control the accessible set grows when the radius falls from 1.4 to 1.0 Å, yet
its two local regions join into one. [Tapered tube](../../docs/content/benchlab/synthetic/conical_channel/index.md) · [Separated gates](../../docs/content/benchlab/synthetic/separated_gates/index.md) · [Volume definitions](../../docs/content/benchlab/synthetic/volume_measurements.md)

### Which volume has just become reachable?

This is the first proposed measurement for the chamber. Lower the probe radius
from $r_1$ to $r_2$, keeping the same spatial region of interest $S$. Let $F_r$ be the
probe-center free space and $A_r$ the part reachable from a chosen mouth at
radius $r$. The newly reachable part of the study region is
$D=S\cap(A_{r_2}\setminus A_{r_1})$. Its two disjoint parts have different
physical meanings.

| Part of the gain | Interpretation |
| --- | --- |
| $D\setminus F_{r_1}$ | The smaller probe now fits at positions the larger probe could not occupy, and can reach them from this mouth. |
| $D\cap F_{r_1}$ | The larger probe could already fit at these positions. A route from this mouth has now opened. A narrow neck can make a large chamber accessible at once. |

Map both parts on the same coordinates. Measuring their volumes in Å³ with
numerical bounds for successive stretches of the chamber shows where growth
occurs as the radius falls. Repeat for each mouth. For access from **any** mouth,
take the union of the reachable sets at each radius before differencing, so
that positions reached from two mouths count once. The volume swept out by the
entire probe would require a separate measurement. [Ongari et al. on probe-center and probe-occupiable volumes](https://doi.org/10.1021/acs.langmuir.7b01682)

### When does an open depression let every fitting probe escape?

For a stated depression and radius interval, ask whether **every habitable
position has a path to the hull at every radius at which the probe fits
there**. Paths may leave the depression on their way to the hull. A sufficient
certificate at $x$ is a path whose minimum all-atom clearance is at least the
clearance at $x$. Every probe satisfying the strict fit condition at $x$ can
follow that same path. A claim about the whole depression needs evidence that
it is habitable and coverage of its habitable support over the stated interval.

The surface groove has a verified upward exit at seven stations at 1.4 and
2.2 Å. Over the central 16 × 4 Å footprint between the middle and top layers,
every fitting position can escape at every intermediate radius. The proof
covers positions newly accessible to a smaller probe.
[Local exits and wall supports](../../docs/content/benchlab/synthetic/local_exits_and_walls.md).

The [whole-hull test](../../docs/content/benchlab/synthetic/blind_well_d6_r6/escape.md)
also rules out trapping from 1.4 Å upwards anywhere in this groove and
in the shallow well. It permits a different curved path at every
radius. For every position habitable at the lower probe, the limiting
escape and fit radii therefore coincide. The opened shell exhibits a
positive difference at its center. This is a measurement on a position
with a specified range of probe sizes. An ideal uniform
tube can also allow every fitting probe to escape. To recognize a valley or
basin, combine escape with the shape of the depression and the distribution of
its exits. [Surface groove](../../docs/content/benchlab/synthetic/surface_groove/index.md) · [Anchored escape study](../pending_proposals/dfnd_anchored_escape.md)

### Where are the exits, and which paths depend on a throat?

| Proposed measurement | How to interpret it |
| --- | --- |
| Distribution of local exits | Divide an elongated feature into stretches of stated length. From an anchor in each stretch, ask whether a path reaches the hull while staying in its local neighborhood. Record the neighborhood width, which stretches have an exit and which opening each reaches. A single upper opening can serve much of a valley. In a tube the exits may be confined to its ends. |
| Effect of closing one throat | At fixed probe radius, virtually block all shared-face patches spanning a supported cross-section. Compare the regions, center volume and mouths reachable on either side before and after the cut. Loss of all exits identifies dependence on that throat in the graph. A surviving route locates a bypass. |
| Route length versus probe radius | For two fixed, connected anchors, the shortest traversable length in Å can decrease as the probe shrinks. Each verified route gives an **upper bound**. Establishing a shorter optimum requires a lower bound at the larger radius that exceeds the smaller probe's upper bound. Report disconnection separately. The [helical tube](../../docs/content/benchlab/synthetic/helical_tube/index.md) supplies checked routes at two radii. |

## 1. Operations

DFND should distinguish three operations.

### 1.1. Decomposition

Decomposition is the primary operation of DFND.

```text
remove OCEAN from DFN
compute connected components of the remaining finite transit graph
each connected component is a Component
enrich the Component with its ResidenceRegions and external links
```

This is not treated as auxiliary lumping. It is the core decomposition in
Delaunay Flow Network Decomposition.

### 1.2. External-Link Clustering

External-link clustering groups exterior contacts of one `component`.

```text
external_link = connected cluster of permeable boundary or hull contacts
                between a component and OCEAN
```

The local-capacity query groups admitted hull faces sharing a mesh edge.
The shared-face query joins free boundary patches across a common edge only
where a free interval connects them. An interior path can join two exits of the
same component while the two boundary openings remain distinct. [Boundary definitions](../../docs/content/dfnd/exterior_and_boundaries.md)

### 1.3. Component Lumping

Component lumping is a secondary operation inside a `component`.

It aggregates nodes, edges, or paths into coarser structures so that internal
motifs can be described robustly.

Possible outputs:

- `depth_regions`;
- `capacity_regions`;
- `chambers`;
- `throat_candidates`;
- `reduced_component_graph`;
- `component_motif_graph`.

The purpose of component lumping is not to replace the primary component family. Its
purpose is to support paths, motifs, and geometric realizations.

## 2. Canonical and Experimental Parts

Both queries report finite components and their exterior incidence. For
`shared_faces`, the component carries region IDs, resolved physical opening
IDs when available, and a classification scoped to its topological family.
The enriched `local_capacity` result also exposes `external_mouth` motifs,
`topological_depth`, connected `depth_regions` and provisional morphometrics.
A shared-face motif must address the contributing regions and patches even when
two of them share a carrier. [Component construction](../../topomt/dfnd/components.py) · [Shared-face network](../../docs/content/dfnd/network_and_decomposition.md)

In the local-capacity hierarchy, `_attach_capacity_motifs` visits the component's
admitted internal transit faces in descending order of `R_gate`. A basin carries
its peak `R_residence`. When two basins join, the lower peak minus the gate radius
gives the **prominence** of their separation. A join that clears the
`min_persistence` floor yields a provisional throat and sibling chambers.
Their `separation_radius` records the gate capacity at that join. Both
`throat.child_chamber_keys` and `chamber.parent_throat_key` are recoverable.
The native field `component.bottleneck` selects the most prominent throat.
The widest route between two named anchors needs its own calculation.

The [hierarchy controls](../../tests/test_dfnd_hierarchy.py) cover a plain void,
symmetric and asymmetric dumbbells, a trilobed chain, probe sweeps and the
prominence floor. Equal lobes remain siblings. The candidates describe structure
within their parent at one query. Locating a physical split at another probe
radius requires a fresh connectivity check. Earlier segmentation hypotheses
are recorded in the [synthetic diagnostics](pathological_systems.md).

### 2.1. Three distinct persistence axes

DFND uses the word *persistence* in three related but non-interchangeable senses.
They must remain separate in APIs, records, and validation:

1. **Capacity persistence within one query.** A fixed mesh and probe query are
   analyzed across capacity thresholds such as `R_gate`. This supports chamber,
   throat, bottleneck, and watershed-like motif ranking inside one component.
2. **Probe-radius persistence across queries.** Follow corresponding regions
   across a sweep of `R_probe`. For increasing radius under the fixed physical
   model, a connected component can fragment or disappear. Traversing the sweep
   in reverse can reveal mergers. Match retained anchors or spatial support and
   keep every descendant when the parent splits.
   BenchLab now follows a physical witness from every finite region and
   every boundary opening across adjacent radius cuts. In the [twelve-ball
   tube](../../docs/content/benchlab/synthetic/two_chamber_tube/index.md) a chamber
   gains an exit before it joins the other chamber.
3. **Temporal persistence across trajectory frames.** Instantaneous results are
   matched across changing coordinates. This measures lifetime, breathing, and
   dynamic events and is defined in [`dynamic_topology.md`](dynamic_topology.md).

A future hierarchical representation should store the axis and query context of
every relation. Capacity, probe-scale, and temporal trees must not be collapsed
into one generic `TopographicTree` before identity and typed-relation contracts
are fixed.

For segmentation, capacity persistence is the primary within-component tool. A
probe-radius sweep is complementary evidence about robustness and accessibility
at different scales. Temporal persistence is a separate collection-level
analysis.

## 3. Topological Depth

For a concavity component `D`, define exterior-boundary nodes as nodes incident to
at least one `external_link`.

```text
external_boundary_nodes(D) = nodes in D incident to an external_link
```

The first depth definition is unweighted graph distance:

```text
topological_depth(v) = shortest number of internal DFN edges from v
                       to any external_boundary_node(D)
```

Depth layers are sets of nodes with the same topological depth:

```text
depth_layer_k(D) = {v in D | topological_depth(v) = k}
```

Depth regions are connected components induced by one depth layer:

```text
depth_region_k_i = connected component of depth_layer_k(D)
```

The depth is a count of hops. For a component with no exterior contact,
`local_capacity` fills it with zeros by convention. Physical distance to an
exterior opening is undefined there. An internal depth measurement would need
a named reference, such as a chamber anchor. The [junction study](../pending_proposals/dfnd_channel_junctions.md)
retains the measured per-opening fields, connected levels and supporting
patches. On the three-arm tube those fields locate a unique minimum of
the summed hop counts. Its probe position misses the reference origin by
4.445 Å against a 2.5 Å tolerance. A count of terminal openings and a
spatially supported junction require different tests.

## 4. Capacity Profiles

DFND has two native local capacity quantities:

```text
node_capacity(v) = R_residence(v)
edge_capacity(e) = R_gate(e)
```

A path capacity can be summarized by the minimum capacity along the path:

```text
path_capacity(P) = min(node_capacity(v), edge_capacity(e) along P)
```

This should first be reported as a profile or ranking. Hard thresholding beyond
`probe_radius` should be avoided until benchmarked.

## 5. Paths

A path is an ordered sequence of DFN nodes and edges inside a concavity component
or inside a reduced component graph.

Useful path anchors include:

- `external_link`;
- exterior-boundary node;
- deepest depth region;
- chamber candidate;
- throat candidate;
- branch point.

Examples:

- external-link to deepest-region path;
- external-link to chamber path;
- external-link to external-link path in a channel component;
- chamber to chamber path through a throat candidate.

Paths should keep both graph identifiers and geometric realizations.

## 6. Motifs

A motif is an interpretable substructure derived from a `component`.

| Motif or measurement | Evidence and availability |
| --- | --- |
| External mouth and depth region | `local_capacity` records both on defined native support. A resolved strict opening has its own patches. |
| Chamber, subchamber and throat | The local hierarchy proposes comparatively roomy regions and a constriction joining them. A throat can separate two enclosed chambers, both at undefined exterior depth. |
| Bottleneck along a route | Specify the endpoints and how the route was chosen. The minimum clearance along one prescribed route bounds the radius attainable along the best route from below. |
| Junction and blind end | The native `branched` flag tests for at least three exterior links. On the 2.4 Å Y a connected detour band contains the origin and separates the three mouths, taking 31 of 85 regions. A localized junction motif and identification of blind arms remain open. [Graph study](../pending_proposals/dfnd_channel_junctions.md#a-connected-band-on-the-original-graph) |

## 7. Motif identity

Every emitted motif carries `parent_component_key`, `motif_support_key`, and
`motif_key`. The support key describes its exact atom-defined face or tetrahedron
support; the contextual key combines that support with the parent component and
`motif_type`. External-mouth motifs additionally carry the source
`external_link_key`. Local motif and external-link IDs remain available for
inspection and compatibility, but are not structural or temporal identity. See
[`component_identity_contract.md`](component_identity_contract.md).

## 8. Reduced Component Graph

A `reduced_component_graph` is a graph produced by component lumping.

Possible nodes:

- external links;
- depth regions;
- chamber candidates;
- throat candidates;
- branch regions.

Possible edges:

- adjacency between reduced regions;
- path relation through original DFN nodes;
- capacity-limited connection;
- depth progression relation.

A `component_motif_graph` is a semantically annotated reduced component graph. It is
the preferred representation for high-level paths and motifs once the lumping
policy is selected.

## 9. Geometric Realization

Every graph motif should be traceable back to geometry:

- tetrahedron ids;
- face ids;
- local region IDs and incident patch IDs for shared-face results;
- atom ids;
- residue ids;
- coordinates;
- areas or volumes when applicable.

The intended workflow is:

```text
DFN-component motif first
geometric realization second
```

This avoids forcing ambiguous molecular-surface geometry to define topology.

## 10. Dynamic Interpretation

In trajectories, motif time series can report:

- persistence of external links;
- topological-depth changes;
- capacity-profile changes;
- throat opening or closure;
- chamber persistence;
- branch birth or death;
- component family transitions.

Examples:

```text
external_link persists but throat candidate narrows
=> gated or breathing pocket component

new external_link appears
=> pocket to channel transition

deep chamber persists while external link flickers
=> cryptic or transient accessibility
```
