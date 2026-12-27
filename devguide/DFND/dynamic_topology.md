# DFND Dynamic Topology

This document defines the DFND-native strategy for tracking molecular
topography along molecular dynamics trajectories.

The goal is not to import historical CASTp notes into DFND. The goal is to
rewrite the useful dynamic-topography ideas in the language of DFND: a
Delaunay flow network whose nodes, faces, gates, and connected components can
be followed over time.

## Shared-face connectivity and trajectory cost

For a mapped site, use the [paired access example](../pending_proposals/paired_site_access.md)
to compare receptor-only and full-assembly views at the same structure.
The parent-edge control for #154 includes a missing child and reordered
siblings. Keep the within-structure contrast separate from a change
along an edge.

The four source atoms remain a structural identifier under either query policy.
In the strict query, keep this carrier, each local region, its incident face
patches and the parent finite component distinct. A single-region tetrahedron
retains its ordinary support key. Distinguishable siblings have an atom-defined
exit signature. An ambiguous sibling retains a frame-local witness. Compare
the actual finite component relations before interpreting a changed display
ID as a birth or death. The fixed-probe regression in
`tests/test_dfnd_shared_faces.py` exercises splitting, translation and merging.
[Public temporal contract](../../docs/content/dfnd/scale_and_dynamics.md)

For acceleration, measure complete public queries on matched frames as well as
the geometry kernel. Record cells settled by the power bound, radial projection
and 3D clipping. Use filtered predicates with rigorous error bounds or an exact
integer kernel as candidate optimizations. Scale across frames only within
the authorized resource budget. A reusable tetrahedron ID is a lookup key.
Reusing its *answer* after motion needs a certificate for the current geometry,
the incident face patches and every expanded ball that could now intersect it.
A neighbor list with a displacement margin can certify which obstacles remain
outside; by itself it does not certify unchanged connectivity. Recompute when
the certificate fails. Compare each incremental result to a fresh strict
construction and independently check opening, closing and Delaunay-flip
controls. The full-trajectory cost and the ambiguity rate on molecular systems
remain unmeasured.

An [eight-frame crambin control](../archive/dfnd_changing_frames.md) measures
changing coordinates, fixed atom metadata and exact reconstruction on each
frame. Preparing the atom selection and radii once saves a few milliseconds
per frame in this control. Geometry and graph construction dominate.
The same study independently checks a five-atom Delaunay flip that retains
one connected region and one lineage track.

### Latency for live OpenMM analysis

For on-the-fly analysis, time from snapshot availability to the returned DFN
and separately measure simulation throughput with and without analysis.
Between-frame parallelism improves throughput. Within-frame partitioning can
also reduce the latency of a selected frame. The [single-frame CPU
pilot](corrections/validation.md#one-frame-on-two-cpu-workers) compares both
cold and persistent workers on identical public results.

An OpenMM `Reporter` can request positions at a declared sampling interval.
For an observing reporter, send detached coordinates, step, simulation time,
atom mapping and box vectors to a bounded analysis queue. State explicitly
whether queue saturation blocks the simulation or skips requested snapshots,
and retain the affected step IDs. When simulation feedback must depend on
this frame, wait for that result. Preserve periodic imaging and selection
policies with every stream. On a representative trajectory measure p50/p95
latency, queue depth, missed snapshots and simulation throughput in ns/day.
A steady stream needs enough throughput for the wall time between reports;
the synchronous feedback use case also needs the result by its individual
deadline.
[OpenMM Simulation reporters](https://docs.openmm.org/latest/api-python/generated/openmm.app.simulation.Simulation.html)

The first [Rust CPU pilot](corrections/validation.md#measured-rust-clipping-pilot)
batched exact clipping. One core took 4.67 s (median) and
two persistent workers took 3.06 s on one 445-cell frame. The subsequent
[support study](../archive/dfnd_support_acceleration.md) measures exact
clearance and connectivity in the native kernel and compares one frame of
each of two proteins with a cold and a persistent pool. A GPU pilot could test conservative geometric
filters in batches, with certified uncertain signs delegated to exact CPU
arithmetic. Include transfer and synchronization in timing, and measure
whether sharing the simulation GPU costs more MD throughput than DFND gains.
An executable positions-only reporter in `tests/test_dfnd_shared_faces.py`
observes a known closure during a five-step synthetic OpenMM integration.
The [synchronous 1CRN pilot](../archive/dfnd_openmm_protein_reporter.md)
qualifies exact live/offline receiving for three sampled protein frames
and records the simulation cost of blocking for DFND every eight steps.
The [buffered pilot](../archive/dfnd_openmm_buffered_observer.md) compares
blocking and skipping at a queue capacity of two. It records every requested
step and verifies each accepted result against offline reconstruction.
Timing covers both integration and queue drain. A [periodic 1CRN pilot](../archive/dfnd_periodic_openmm_frames.md)
uses OpenMM's molecule-level imaging, saves the actual cubic box with each
frame and certifies that expanded images of the selected protein cannot
reach the finite hull. It compares one and two analysis workers at a fixed
cadence. The [periodic 2LYZ pilot](../archive/dfnd_periodic_lysozyme.md) extends
the same contract to 1,001 heavy atoms, retains the original-to-prepared atom
map and measures the queue through drain. A second lysozyme run at 48-step
intervals measures the cost of backpressure and records which steps wait for
the queue. Intermolecular periodic topography, application-level attribution
and broader trajectory performance still need qualification.
[Higher-cadence lysozyme comparison](../archive/dfnd_periodic_lysozyme_high_cadence.md)

The longer 2LYZ study measures repeated, continuous live runs against one
positions-only archive. Its offline verifier loads the stored frames and
checks the original selection, periodic isolation and scientific fingerprints
in separate executions.
[Staged capture and repeated periodic runs](../archive/dfnd_periodic_sustained_lysozyme.md)

The installed Rust companion now exposes the clipping and support kernel to
strict queries. The trajectory timings above used the historical development
adapter. The installed qualification compares the public scientific outputs
from separate Python and Rust queries on the same inputs.
[Installed backend receipt](../archive/dfnd_installed_rust_backend.md)

On the two pinned protein structures the development Rust kernel now holds
the exact power cells and answers point-location queries directly. A pool
can partition work within a frame by assigning each requested edge, face
or tetrahedron interior to one worker. Reusing that pool across queries
rebuilds geometry from the current coordinates on every call. Mesh row IDs,
atom-defined supports, dry adjacencies and canonical witnesses retain their
usual meaning. Timings include molecular receiving and assembly. The
comparison also measures contiguous and spatial splits into two processes
and distinguishes pool startup from the first public query in a new
interpreter. [Matched timings and controls](../archive/dfnd_shared_supports_workers.md)

### Obstacle information needed by a local decision

The current development direction is geometric. A fifth center outside the
ordinary circumsphere can still change an enclosed region into an empty
cell. The independent control in `tests/test_dfnd_shared_faces.py` fixes all
five centers, the four vertex radii and the probe and changes only the
fifth radius. The tetrahedron has zero free face patches in both cases.
When a face really has a strictly free point, continuity gives a free
neighborhood on both sides in the solid incident cells. The remaining
question is which other face patches are reachable inside each cell.
Use exact exclusions to discard irrelevant balls and retain the all-atom
fallback for unresolved cases.

## 1. Core Idea

The historical local-capacity policy represents empty space as a graph:

- nodes are Delaunay tetrahedra;
- edges are shared triangular faces;
- node capacity is tetrahedron habitability, `R_residence`;
- edge capacity is face permeability, `R_gate`;
- voids, surface concavities, pockets, and channels are derived connected components and
  boundary structures of this graph.

For a trajectory, the coordinates change with time, but many graph elements
retain an internal molecular identity:

- a tetrahedron can be identified by the four atom indices that define it;
- a face can be identified by the three atom indices that define it;
- an external link can be described as a connected set of permeable boundary faces;
- a pocket can be described as a connected component of tetrahedra and faces,
  plus the lining atoms and residues that stabilize its identity.

This gives DFND a natural route to dynamic pocket tracking that does not rely
only on spatial shape matching or grid overlap.

## 2. Static Versus Dynamic Objects

DFND should distinguish an instantaneous topography from a dynamic feature.

An instantaneous feature is the result of one frame:

- `Void(frame=k)`;
- `SurfaceConcavity(frame=k)`;
- `Pocket(frame=k)`;
- `Channel(frame=k)`.

`ExternalLink(frame=k)` and derived `Mouth(frame=k)` descriptors can be
attached to these components/features, but they are not primary concavity-component
families.

A dynamic feature is an object that links instantaneous features across frames:

```python
DynamicFeature(
    dynamic_feature_id='dyn_pocket_7',
    feature_type='pocket',
    instances_by_frame={
        0: 'pocket_3',
        1: 'pocket_2',
        2: 'pocket_2',
    },
    events=[
        {'frame': 0, 'type': 'birth'},
        {'frame': 2, 'type': 'external_link_opening'},
    ],
    metrics_time_series={
        'volume': [210.1, 225.4, 219.7],
        'n_external_links': [0, 1, 1],
        'minimum_gate_radius': [0.9, 1.5, 1.4],
    },
)
```

The static feature remains the per-frame result. Dynamic identity follows
[`component_identity_contract.md`](component_identity_contract.md): an
unbranched `track_id` identifies a continuous temporal segment, while a
`lineage` graph relates tracks through births, deaths, splits, and merges.
`component_id`, `component_key`, and exact support equality are not temporal
identity.

## 3. Preferred Tracking Hierarchy

DFND should use a hierarchy of identity evidence.

### 3.1. Stable Internal Identity

The same quadruplet or triplet identifies a tetrahedral carrier or triangular
face whenever it exists in a frame. One carrier can hold multiple free regions,
and a face can hold multiple free patches. To follow a strict passage, record
which patch reaches which region. A Delaunay flip can remove the carrier while
the pocket persists. Lining atoms, spatial anchors and lineage events then
provide correspondence evidence. Record an ambiguous match explicitly.
[Tested matching behavior](../../docs/content/dfnd/scale_and_dynamics.md#existing-matching-and-tracks)

### 3.2. Component-Level Identity

Pockets, voids, and channels are not single tetrahedra; they are components.
Their frame-to-frame identity should be inferred from a composite score:

- overlap of tetrahedron identifiers;
- overlap of face identifiers;
- Jaccard similarity of lining atoms and residues;
- similarity of external-link atom sets;
- continuity of connected-component neighborhood;
- continuity of centroid and volume, used as secondary evidence.

Coordinates should help resolve ambiguity, but they should not be the primary
identity model when graph identifiers are available.

Exact `support_key` equality is strong continuation evidence, but is not
required. `component_key` is contextual to one result and must not be compared
as a track identifier. A split ends one track and starts multiple child tracks;
a merge ends multiple parent tracks and starts one child track. The lineage
graph preserves those N:M relations.

### 3.3. Fallback When the Triangulation Changes

Large conformational changes can flip Delaunay tetrahedra. When direct
tetrahedron identity is unstable, DFND should fall back to more robust
molecular descriptors:

- lining atoms;
- lining residues;
- external-link atoms;
- nearby gatekeeper faces;
- pocket center and volume;
- local contact environment.

This fallback keeps the dynamic analysis usable without pretending that the
reference triangulation is invariant under all motions.

## 4. Dynamic State Variables

For each tracked tetrahedron:

- `R_residence(t)`: whether the probe can inhabit the node;
- node state over time: `dry`, `wet`, `COAST`, or `OCEAN`;
- local volume or tetrahedron volume;
- chemical labels inherited from the four atoms.

For each tracked face:

- `R_gate(t)`: whether the probe can pass through the face;
- gate state over time: closed, marginal, or open;
- variance and threshold-crossing frequency;
- atoms and residues acting as the gatekeepers.

For each tracked feature:

- volume time series;
- number of external links;
- external-link area time series;
- minimum gate radius;
- accessibility state;
- connected-component size;
- lining atom and residue persistence;
- transitions between `void`, `pocket`, and `channel`.

## 5. Events

DFND should expose explicit topological events.

Basic identity events:

- `birth`: a feature appears with no clear precursor;
- `death`: a feature disappears with no clear successor;
- `continuation`: a feature maps cleanly to a successor;
- `split`: one feature maps to multiple successors;
- `merge`: multiple features map to one successor.

Accessibility events:

- `external_link_opening`: a boundary contact cluster becomes permeable;
- `external_link_closure`: an external link becomes non-permeable;
- `void_to_pocket`: a buried component gains solvent access and has a wet-open interior;
- `void_to_surface_concavity`: a buried component gains solvent access but remains all wet-coast;
- `pocket_to_void`: an accessible component loses solvent access;
- `pocket_to_channel`: a second independent external link appears;
- `channel_to_pocket`: one channel external link closes.

Gate events:

- `gate_opening`: `R_gate(t)` crosses above `R_probe`;
- `gate_closure`: `R_gate(t)` crosses below `R_probe`;
- `marginal_gate`: `R_gate(t)` stays within a tolerance band around
  `R_probe`;
- `gate_breathing`: repeated opening and closing of the same face or external link.

## 6. Temporal Metrics

Feature-level metrics:

- lifetime in frames and physical time;
- persistence ratio;
- volume mean, variance, and extrema;
- accessibility ratio;
- external-link openness ratio;
- number of split and merge events;
- number of type transitions;
- topological stability score.

Gate-level metrics:

- open probability;
- closed probability;
- marginal probability;
- mean and variance of `R_gate(t)`;
- first opening time;
- residence time in open episodes.

Network-level metrics:

- temporal connectivity matrix between tetrahedra;
- probability that two nodes belong to the same component;
- component stability heatmap;
- dynamic bottleneck map;
- graph communities that persist across the trajectory.

### Association between distant features

Two pockets can belong to different finite wet components in every frame and
still open or close together. For each one, choose a persistent location and a
question with a physical interpretation, such as whether a sphere of a given
radius can reach the location from the exterior. A user should be able to
inspect both `Topography` features, the gates or mouth patches that changed,
their separation, and the frames that support an association. An association
between two time series does not add a traversable edge to either DFN.
[Owning ensemble study, #154](https://git.uibcdf.org/MolI/topomt/issues/154)

**First comparative test.** Freeze two nonadjacent chambers with disjoint wall
atoms, a fixed probe, and independently controlled throats. Keep the chamber
volumes constant within a stated tolerance while changing access. Use schedules
with the same individual opening frequencies. Include synchronous and opposing
changes, a deliberately imposed delay, independent gates with comparable
persistence, and a common hinge that drives both. Solve each opening from the
prescribed geometry before inspecting DFND. For the common hinge, report the
association both across the whole trajectory and within hinge-angle ranges
with adequate sampling. Report constant gate states as such, since a normalized
correlation there is undefined. This tests how much the shared motion explains.
The imposed delay tests timestamp recovery on a driven system. The
[sequential-gates study](#passage-through-two-gates-in-time-order)
asks a different question about one probe crossing a chamber.

Start with the joint open/closed table and the signed cross-covariance at
prespecified physical lags. Define the two geometries and separation before
looking for a signal. Keep pair counts and missingness at each lag. Record
actual times, probe, imaging, atom mapping, splits, merges and uncertain
matches. A resolved closure is an observation. A missing or unmatched frame
has no measured state. Build pairs within each continuous replica and compare
independent repetitions. Use a null that preserves each series' persistence,
such as pairing independent replicas, and account for searching many sites or
lags. In a stationary reversible equilibrium control, the cross-covariance
of two instantaneous position-based observables is symmetric on exchanging
the sites. A functional allosteric interpretation needs independent evidence.

Compare DFND access and lining supports with a volume-only trace on the same
sites. D3Pockets studies pocket correlations, while Pocketron measures the
time-dependent exchange of atoms between neighboring pockets. Document what
each observable detects, including comparable results and questions outside
a method's scope. [D3Pockets](https://pubmed.ncbi.nlm.nih.gov/31265282/) · [Pocketron](https://pmc.ncbi.nlm.nih.gov/articles/PMC5620967/)

Two follow-ups use these observations in different ways. A conformational MSM
can project them onto the molecule's states and transitions. An adaptive sampler
can use the most recent measured opening to select the next replicas. The
former needs a validated lag and transition weights for temporal predictions.
The latter needs time-bound decisions, sampling weights and replayable replica
histories. [Conformational MSM study](../pending_proposals/dfnd_conformational_msm.md) · [Adaptive sampling study](../pending_proposals/dfnd_adaptive_sampling_feedback.md)

On the first analytic MSM control, two equally populated states give the same
instantaneous gate covariance ($-1/4$). Changing the probability of staying
in each state from 0.90 to 0.60 changes the covariance one lag later from
$-0.20$ to $-0.05$. Combining the two configurations into one state retains
their measured within-state anticorrelation but loses it in the state means.
The next comparison needs matched sites and timed frame pairs from the same
replica. [Executed controls and follow-up](../pending_proposals/dfnd_conformational_msm.md#executed-analytic-controls-2026-12-07)

## 7. Temporal Connectivity Matrix

For a trajectory with `F` frames, DFND can define a connectivity probability:

```text
M[i, j] = number of frames where nodes i and j are connected / F
```

Interpretation:

- `M[i, j]` close to 1 means stable connectivity;
- `M[i, j]` close to 0 means stable separation;
- intermediate values indicate breathing, gating, or conformational switching.

Permuting the frames leaves this matrix unchanged. An actual passage can
depend on the order in which gates open.

### Passage through two gates in time order

**First BenchLab trajectory for probe passage, planned under [Forgejo #187](https://git.uibcdf.org/MolI/topomt/issues/187).**
Put two gates in series between a source and a target, with a habitable
chamber between them. Keep the outer hull fixed. Give a probe of fixed
radius $r$ one opportunity to start on the source side and reach the target
before a deadline. Leaving the hull ends the trial. A geometric passage is
a continuous center position $x(t)$ in the hull with
$\lVert x(t)-a_i(t)\rVert>R_i+r$ for every atom throughout the passage,
including any wait in the chamber.

| Schedule | Independent expectation for a probe starting on the left |
| --- | --- |
| Left gate opens once, then right gate opens once | The probe can enter the chamber, wait through the interval with both gates closed and leave through the right gate. |
| Same openings in reverse order | By the time the probe can enter the chamber, the right gate has closed for the remainder of this trial. |

Freeze source and target positions, atom radii, continuous atom motions,
opening windows, frame times, common deadline and the allowed domain before
running DFND. Use the same starting side for both schedules and enough
time for the prescribed forward path. Certify that the middle chamber can
hold the probe, each gate separates its two sides when closed, there is
no bypass inside the hull and the gates are never open simultaneously.
The per-gate open fractions and the fractions of frames showing an
end-to-end channel must agree for the two schedules.

**Acceptance.** For the forward schedule produce a continuous crossing and
waiting witness. With fixed radii and piecewise-linear atom and probe paths,
the squared distance for each pair is quadratic between successive motion
knots. Check its minimum on the entire time interval against the squared
sum of radii. For the reverse schedule verify a separation in space and
time covering every admissible route until the deadline. Re-sample the same
declared motion more coarsely and retain which conclusions can still be
certified. When only snapshots are supplied, record unresolved gaps wherever
the motion between them could change the answer. A match between features in
adjacent frames supplies identity evidence. Transit probabilities and physical
rates additionally require a transport law. [Ensemble tracking, #154](https://git.uibcdf.org/MolI/topomt/issues/154) · [Study record](../pending_proposals/dfnd_time_ordered_gates.md) · [Time-respecting paths](https://arxiv.org/abs/1101.5913)

## 8. Matching Strategy Between Frames

A pragmatic first implementation can use this order:

1. Generate DFND topography for each frame.
2. Build candidate matches between features in consecutive frames.
3. Score candidates using graph overlap, lining atoms, external links, and geometry.
4. Resolve one-to-one continuations with bipartite matching.
5. Detect unmatched features as births or deaths.
6. Detect one-to-many and many-to-one mappings as splits or merges.
7. Build `DynamicFeature` records.
8. Compute time series and event summaries.

The matching score should be explicit:

```text
S(F, G) =
    w_graph * graph_overlap(F, G)
  + w_lining * lining_similarity(F, G)
  + w_external_link * external_link_similarity(F, G)
  + w_geometry * geometry_similarity(F, G)
```

The default should favor graph and lining evidence over centroid/shape
evidence.

## 9. Smoothing and Flickering

MD trajectories can produce short-lived numerical or physical flickering:

- one-frame external-link openings;
- marginal gates oscillating around `R_probe`;
- micro-splits of a component;
- transient one-tetrahedron features.

DFND should support optional temporal smoothing:

- minimum event duration;
- majority filter over a time window;
- tolerance band for marginal gates;
- minimum persistence threshold for reported dynamic features.

These filters must be explicit parameters. They should never be hidden inside
the core static detector.

## 10. Relationship to Pharmacophores

Dynamic pharmacophores are a downstream application, not the foundation of the
dynamic DFND model.

The foundation is the dynamic graph:

- nodes and faces tracked over time;
- void, surface-concavity, pocket, and channel components tracked as dynamic features;
- events and metrics extracted from graph evolution.

Once this graph is available, pharmacophoric labels can be overlaid on stable
`wet` and `COAST` nodes to identify persistent interaction hotspots.

## 11. Minimal Implementation Target

The first useful implementation should not try to solve every dynamic problem.
It should provide:

- per-frame DFND execution;
- stable identifiers for tetrahedra and faces;
- component/feature matching between consecutive frames;
- unbranched `track_id` segments and lineage events;
- `DynamicFeature` records;
- lifetime and persistence metrics;
- volume and external-link time series;
- gate opening and closure events.

This would already make DFND meaningfully different from static pocket
detectors and from grid-based dynamic occupancy methods.

## 12. Open Questions

- Should the first dynamic implementation use a fixed reference triangulation,
  frame-wise retriangulation, or both modes?
- How should we define graph overlap when tetrahedra flip but lining residues
  remain stable?
- What tolerance band should define a marginal gate around `R_probe`?
- Should external links and derived mouths be tracked as face clusters, as atom sets, or both?
- How should explicit water occupancy be integrated as validation rather than
  as a core geometric criterion?
