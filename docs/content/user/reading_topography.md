# Read a Topography result

A `Topography` is a map of the **topographic features** found in a molecular system under the conditions of an analysis. You can ask what the method found, where a feature lies and how it relates to other features. Start with a channel and its two mouths.

## Find a channel

Six rings of argon atoms surround a short passage. In the [thin tube study](../benchlab/synthetic/thin_tube_r35/index.md), a spherical probe of radius 1.4 Å fits along the axis from one end to the other.

To follow a continuous passage, keep both choices in the example.
`method='dfnd'` selects the native probe method and
`connectivity_policy='shared_faces'` tracks which parts of each cell
the probe can reach. Omitting the method selects TopoMT's native
implementation of Pocketeer. Within DFND the default `local_capacity`
can give a different feature map, even for this tube.

```python
import topomt as tpm
from topomt import pyunitwizard as puw

tube = tpm.demo['synthetic']['thin_tube_r35.pdb']
topography = tpm.get_topography(
    str(tube), method='dfnd', probe_radius=puw.quantity(1.4, 'angstroms'),
    connectivity_policy='shared_faces',
)
print(topography.info()['by_type'])
```

The result contains one `Channel` and two `Mouth` features. Each has its own ID in this map. Select the channel and follow its links in both directions.

```python
(channel,) = topography.get_features(by='type', value='channel')
print(channel.feature_id, channel.shape_type)
for mouth in sorted(topography.children_of(channel.feature_id), key=lambda f: f.feature_id):
    print(mouth.feature_id, mouth.atom_indices, topography.parents_of(mouth.feature_id) == {channel})
```

The channel has shape `concavity`. Each mouth has shape `boundary`. The atom indices locate the mouths in the input structure. In this tube, one group of indices belongs to the first ring (atoms 0–6) and the other to the last (35–41).

```{figure} figures/tube_mouths.svg
:alt: Side projection of six argon rings along the tube axis. Three highlighted source atoms on each terminal ring locate the two mouths of one channel.

The center panel shows the actual atomic centers in side view. The terminal views show each opening along the axis. The highlighted atoms support each mouth. The independent BenchLab study checks the connected passage and its two end openings at this probe radius.
```

{download}`Reproduce the figure from the same result <figures/plot_tube_mouths.py>`.

The [feature map](feature_hierarchy_doc.md) explains how a channel is classified and how to read a relation such as “mouth of”. The [result guide](interpreting_results.md) shows how a saved CASTp measurement and an empty result can be interpreted through the same public vocabulary.

## Identify the space a finding describes

For a finding from `shared_faces`, `get_feature_spatial_support` identifies
its region or opening at the captured probe radius. In this tube, the channel
describes a three-dimensional region for the center of the probe. The two mouths
describe distinct two-dimensional openings into that region.

```python
channel_support = topography.get_feature_spatial_support(channel.feature_id)
mouth_supports = [
    topography.get_feature_spatial_support(mouth.feature_id)
    for mouth in topography.children_of(channel.feature_id)
]
print(channel_support.kind, channel_support.context.probe_radius_nm)
print([opening.kind for opening in mouth_supports])
```

The channel and both mouths share a capture context and have distinct support
keys. Renaming a finding preserves its support. Use `topography.input_context`
to recover the source frame and atom order. Compare references within the same
captured source and query. A different probe radius gives a different query
even when it reuses the triangulation.

An `unavailable` record gives a reason. For example, an original Pocketeer
pocket retains its alpha spheres and reported volume while the exact region
described by that volume is unavailable. Use the corresponding measurement
method when you need an area or a volume for a DFND support.

## Which exit can a walker reach from here?

For a DFND channel found with `shared_faces`, select one of its interior
regions to see the shortest distance and first-exit probability for each mouth.

```python
profile = topography.get_channel_mouth_profile(channel.feature_id)
region_id = min(profile['regions'])
region = profile['regions'][region_id]
for mouth_id, passage in region['mouths'].items():
    print(mouth_id, passage['distance_hops'], passage['first_exit_probability'])
```

Distance counts interior crossings to a region touching that mouth. Even at
distance zero, the walker can turn back inside. The probabilities give each
free crossing equal weight and sum to one over the channel's mouths. Each
region has a `tetrahedron_id` and a point inside it in `witness_nm` (three
rational coordinates in nm). Use the region ID within this query. The
[two- and three-mouth experiments](../benchlab/synthetic/branched_tube_y/graph_arms.ipynb)
show how lengthening just one route changes these measurements.

## Can the probe cross the tube without going outside?

Choose the two end rings using their atom indices in the original
structure. Ask whether a probe can enter at one end and reach the
other while staying inside the atomic-center hull.

```python
passage = topography.get_boundary_passage(range(7), range(35, 42))
print(passage['status'])
(owner,) = passage['component_ids']
through = passage['components'][owner]
print(through['feature_id'], through['other_opening_ids'])
```

The result is `connected`. The channel we found earlier reaches both
ends. At 1.4 Å it has no further openings. At 0.4 Å the same experiment
finds two side exits. Even then the [middle 3 Å of the tube](../benchlab/synthetic/thin_tube_r35/index.md#where-can-the-probe-leave-sideways)
have a closed lateral boundary.

Each ring selects all free parts of hull triangles whose three atoms
belong to that ring. To compare individual free parts of a face, pass
their patch IDs with `by='patch'`. Use IDs from the same result.
`separate` means the two selections have free patches in different
components. `empty_side` means one or both selections lack free patches.
Check that the chosen atoms cover the intended ends before interpreting
an empty side as closure.

## Where does a straight passage narrow?

Ask for a throat along a straight chord between two physical openings.
The query uses the same probe and feature ID as the captured result.

```python
axial_throat = topography.get_feature_axial_throat(channel.feature_id)
print(axial_throat['status'], axial_throat['reason'])
if axial_throat['throat'] is not None:
    narrowing = axial_throat['throat']
    print(narrowing['position_nm'], narrowing['probe_capacity_interval'])
    print(narrowing['extent']['length_interval'])
```

The thin tube gives `unavailable` with reason `blocked_chord`. Both
endpoints belong to the tube's mouths. Their straight chord intersects
an atom expanded by the 1.4 Å probe radius. The boundary passage query
above still finds a connected route between the ends.

In the [two-chamber tube](../benchlab/synthetic/two_chamber_tube/motif_extent_audit.md#read-the-axial-narrowing-from-the-parent),
the chord is free at the captured probe. The query reports `located`
and returns the narrowing's position, clearance bounds and candidate
limiting atoms. It also bounds the length of the connected part of the
chord that would block a stated, larger probe. Read this extent as a
one-dimensional motif on the channel. Whole chambers require their own
three-dimensional support.

## Measure clearance along a route

If you already have a route, give its ordered positions in the same
coordinate frame as the feature. Here the two positions lie just
inside the thin tube. You can add intermediate waypoints to follow
a bend.

```python
route = puw.quantity([[0, 0, -6.5], [0, 0, 6.5]], 'angstroms')
route_clearance = topography.get_feature_route_clearance(channel.feature_id, route)
print(route_clearance['status'], route_clearance['capacity_interval'])
for p in route_clearance['limiting_positions']:
    print(p['position_nm'], p['atom_indices'], p['terminal'])
```

The query checks the full segments between the supplied positions.
Each limiting position gives the atoms that could set the minimum
clearance within the numerical bounds. The [bend study](../benchlab/synthetic/curved_tube_120/throat_refinement.md)
shows why this clearance minimum and a minimum cross-sectional area
can occur at different points along one route.

### Which atoms limit the journey?

The narrowest point answers how large a sphere can pass. To find which
atoms limit the sphere at **each position**, measure a route profile.
Here we ask how much of the 13 Å traversal is governed by the two end
rings. The objective names our choice of path.

```python
tube_axis = topography.get_feature_route_profile(
    channel.feature_id, route, objective='tube axis',
)
if tube_axis.status == 'measured':
    ring_labels = {i: 'end' if i < 7 or i >= 35 else 'inner' for i in range(42)}
    ring_lengths = tube_axis.composition(
        ring_labels, label_source='six rings in the tube PDB', source_id=tube_axis.source_id,
    )
    print(len(tube_axis.spans), ring_lengths['coverage']['value'])
    print(ring_lengths['labels']['end']['fraction_of_known']['interval'])
else:
    print(tube_axis.reason)
```

The end rings account for about **1.42%** of the length. The four
inner rings account for the rest. All seven spans have labels. Each
span lists the original atom indices that limit expansion there.
Inspect `tube_axis.stations` for switches and minima and
`tube_axis.clearance` for the passage check used by the profile.

You can call `composition` again with a different set of atom labels.
Omitted labels keep their share as unknown. With a captured MolSysMT
site assignment, `tube_axis.hydrophobic_composition()` asks the same
question about hydrophobic sites. The [length convention](../dfnd/measurements.md#limiting-atoms-along-a-route)
counts a return journey twice. To measure the area those atoms expose
on the whole feature, use the [wall profile](#what-fraction-of-the-wall-do-these-atoms-present).

## Inspect candidate junctions

On a channel with three or four physical openings, use the parent ID
to inspect candidate junctions and the arms or corridors between
them. In the Y, a valid topology has one junction of degree three.

```python
branched = tpm.get_topography(
    str(tpm.demo['synthetic']['branched_tube_y.pdb']),
    method='dfnd', connectivity_policy='shared_faces',
    probe_radius=puw.quantity(2.4, 'angstroms'),
)
(y_channel,) = branched.get_features(by='type', value='channel')
junctions = branched.get_feature_junction_candidates(y_channel.feature_id)
for hypothesis in junctions['topologies']:
    print(hypothesis['degrees'], hypothesis['terminal_groups'])
```

The grouping refers to physical opening IDs. Use `openings` to
recover their registered mouth IDs. For each candidate, `inference`
gives its junction bands and the remaining arms and corridors.
`regions` gives their witness coordinates and carrier atoms.
Several boundaries can support the same topology. An `ambiguous`
topology means that the graph supports different groupings or
connections. The [paired forks and crossing](../benchlab/synthetic/paired_channel_junctions/physical_parts.md)
show how spatial volumes help assess these alternatives.

## Find junctions and side arms

Ask a registered `Channel` for spatial motifs at the captured probe radius.
The query uses the original mouth geometry to propose routes and cuts and
then checks which connected pieces remain at each cut.

```python
channel_motifs = branched.get_feature_channel_motifs(y_channel.feature_id)
for motif in channel_motifs['motifs']:
    print(motif['kind'], motif.get('center_nm'), motif.get('degree'))
```

For a three-mouth junction, the report retains the routes, verified cut
alternatives and the space shared across those alternatives. On four-mouth
controls it can distinguish one crossing from two forks linked by a straight
connector. For a straight two-mouth corridor it checks for a side arm with
one or two attachments and reports their positions. These are motifs on the
existing channel. The geometry is returned in the captured frame.

Inspect `status`, `reason` and `evidence` when the query cannot resolve a
motif. Use `include_volumes=True` to integrate the clipped pieces when their
volumes are needed. The
[BenchLab studies](../benchlab/synthetic/branched_tube_y/junction_decision.md)
show which cuts and arm assignments were independently checked.

## Do these cuts delimit a junction?

Supply a proposed center and named triples of sections in the
captured frame. For the Y, compare sections 4 Å and 5 Å from the
proposed center along the three arms.

```python
alternatives = {
    f'{distance:g} Å': [
        (puw.quantity([-distance, 0, 0], 'angstroms'), (1, 0, 0)),
        (puw.quantity([distance, 0, 0], 'angstroms'), (1, 0, 0)),
        (puw.quantity([0, distance, 0], 'angstroms'), (0, 1, 0)),
    ]
    for distance in (4, 5)
}
physical_junction = branched.evaluate_feature_junction(
    y_channel.feature_id,
    puw.quantity([0, 0, 0], 'angstroms'),
    alternatives,
)
print(physical_junction['extent_status'], physical_junction['common_extent_groups'])
```

A triple qualifies when one connected piece contains the proposed
center and touches three separate arms, each with one original
opening. `openings` links those physical opening IDs to their
registered mouths. `alternatives` describes each decision and the
portal fragments that separate the accepted arms.

The common extent contains the spatial parts shared by all accepted
cuts. The possible extent includes every part accepted by at least
one cut. Request `include_volumes=True` to measure the common,
possible and disputed volumes and the original wet-region fractions.
The [junction study](../benchlab/synthetic/branched_tube_y/junction_decision.md)
compares other proposed centers and cuts on the same Y.

## Does a physical section separate the passage?

Choose a free interior position and the normal to a plane through
it. Here we test the middle of the thin tube. The normal sets the
orientation. Its magnitude is immaterial.

```python
section_partition = topography.get_feature_section_partition(
    channel.feature_id,
    puw.quantity([0, 0, 0], 'angstroms'),
    (0, 0, 1),
    include_portal_area=True,
)
print(section_partition['status'])
print([row['opening_ids'] for row in section_partition['remaining_components']])
selected = section_partition['selected_portal']
if selected is not None:
    crossing = section_partition['portals'][selected]
    if crossing['area_status'] == 'bounded':
        print(crossing['area_interval'])
```

The result is `separating`. The two mouths belong to different
connected pieces after blocking the section at the station.
The query blocks the one connected free patch of the plane
containing that station. Other free patches remain available.
A `bypass` means the parent stays connected through those
other patches. A mouth that spans the plane can belong to
several remaining pieces, so inspect the opening list of each piece
when asking whether a particular pair of mouths stays connected.

The area tells you how much of that crossing is open to **the probe
center** at the captured radius. Only the chosen patch receives an
area interval. If its status is `unresolved`, keep both bounds and
defer comparisons. An unavailable station has no selected portal.
Omit `include_portal_area` to skip the area calculation.

Use `include_volumes=True` to recover volume bounds for every
halfspace piece and its contributions from original wet regions.
The same region can contribute to both sides. The [BenchLab
controls](../benchlab/synthetic/curved_tube_120/section_partition.md)
show a rejoining channel where blocking one patch preserves a
path, and a near-closure tube where one wet region spans the cut.

## What space do several sections delimit together?

Pass several stations with their plane normals to close the selected
patches at the same time. Here two sections across the thin tube
delimit a middle piece. Each end piece keeps one of the original mouths.

```python
joint_partition = topography.get_feature_joint_partition(
    channel.feature_id,
    [(puw.quantity([0, 0, z], 'angstroms'), (0, 0, 1)) for z in (-2, 2)],
)
for piece in joint_partition['remaining_components']:
    print(piece['opening_ids'], piece['boundary_portal_ids'])
```

`boundary_portal_ids` identifies blocked fragments that separate this
piece from another. On a plane with two free patches, supply a station
in each patch to close both. An intersecting plane can split a selected
patch into fragments. The whole selected patch is still blocked.
If a station is outside the selected feature or cannot admit the
probe center in the hull interior, the result is `unavailable` and
`unavailable_sections` identifies the corresponding input positions
using zero-based indices.

Set `include_volumes=True` to bound the center volume of each
remaining piece and its fractions from the original wet regions.
This is an analysis of the supplied virtual boundaries. The pieces
keep their links to the original feature's openings and have IDs
only within the returned partition. The [four-window chamber and
rejoining channel studies](../benchlab/synthetic/chamber_with_four_windows/joint_partition.md)
show how to use the result to check a chamber boundary or rule out
a bypass.

## How much of a pocket has each local shape?

Use `get_feature_shape_extents` when you have measured sections and
identified which connected partition pieces support your local cleft or
groove observations. Keep the partition key and the parent's spatial
support with those observations so you can verify them on the captured
geometry later.

```python
support = topography.get_feature_spatial_support(pocket.feature_id)
cut = topography.get_feature_joint_partition(pocket.feature_id, sections)
# The part IDs below come from the observations on this specific partition.
observed_parts = {'cleft': [cleft_part_id], 'groove': [groove_part_id]}
shapes = topography.get_feature_shape_extents(
    pocket.feature_id, sections, observed_parts, support, cut['partition_key']
)
for label, piece in shapes['observations'].items():
    print(label, piece['volume_interval'], piece['opening_ids'])
print(shapes['competing']['volume_interval'], shapes['unassigned']['volume_interval'])
```

Each volume interval bounds space for the **center** of the probe at the
captured radius. A part claimed by both shapes appears once in
`competing`. Unclaimed parts appear in `unassigned`. Each group lists its
original opening and wet-region IDs and the atom indices of the intersected
regions' supporting tetrahedra. Use the wall or contact evaluation to find
lining or contactable atoms for a scientific interpretation. The labels
come from your observations. The registered parent and its family are
preserved. [Inferred-window BenchLab study](../benchlab/synthetic/tapered_oblique_trench/inferred_windows.md)

## How much of a chamber is shared by several cuts?

On the [stepped outlet](../benchlab/synthetic/chamber_with_four_windows/nonaxial_admission.md),
three proposed window sets leave the same four arms and delimit different
central regions. Use the captured `topo` and `feature_id` to compare them in
one arrangement. The center and window positions below are in nanometers.

```{code-block} python
fixed = [
    (puw.quantity([-0.25, 0, 0], 'nm'), (1, 0, 0)),
    (puw.quantity([0, -0.25, 0], 'nm'), (0, 1, 0)),
    (puw.quantity([0, 0.25, 0], 'nm'), (0, 1, 0)),
]
windows = {
    name: [*fixed, (puw.quantity([x, 0, 0], 'nm'), (1, 0, 0))]
    for name, x in [('inner', 0.1875), ('middle', 0.25), ('outer', 0.3125)]
}
center = puw.quantity([0, 0, 0], 'nm')
chamber_evaluation = topo.evaluate_feature_chamber(
    feature_id, center, windows, include_volumes=True
)
print(chamber_evaluation['extent_status'])
print(chamber_evaluation['volume_intervals'])
```

`multiple_extents` means that these windows support several chamber shapes.
The common extent lies in every admitted shape, the possible extent is their
union, and the disputed part belongs to some of them. In this case the disputed
volume is about **0.62733 Å³**. Read `alternatives` for the individual portal
and opening assignments or the reason a window set was rejected. These extents
are evaluations on the original Channel at its captured probe radius.

### Save the chamber evaluation with its capture

For a trusted local Python snapshot, save the captured `Topography`
with the evaluation and its arguments. Store the arguments as numbers
in nanometers and the volume bounds in cubic nanometers. On loading,
build query quantities with the active unit registry. Use the same
TopoMT and Python environment for this pickle workflow.

```{code-block} python
import pickle

center_nm = list(puw.get_value(center, to_unit='nm'))
windows_nm = {
    name: [(list(puw.get_value(pos, to_unit='nm')), tuple(normal)) for pos, normal in cuts]
    for name, cuts in windows.items()
}
bounds_nm3 = {
    name: tuple(float(puw.get_value(q, to_unit='nm**3')) for q in bounds)
    for name, bounds in chamber_evaluation['volume_intervals'].items()
}
with open('chamber-evaluation.pkl', 'wb') as stream:
    pickle.dump((topo, feature_id, center_nm, windows_nm, chamber_evaluation, bounds_nm3), stream)

with open('chamber-evaluation.pkl', 'rb') as stream:
    restored, channel_id, center_nm, windows_nm, saved_evaluation, saved_bounds_nm3 = pickle.load(stream)

saved_center = puw.quantity(center_nm, 'nm')
saved_windows = {
    name: [(puw.quantity(pos, 'nm'), normal) for pos, normal in cuts]
    for name, cuts in windows_nm.items()
}
```

Read `saved_bounds_nm3` for the saved volume bounds. Use the restored
`channel_id`, `saved_center` and `saved_windows` with
`evaluate_feature_chamber` to repeat the measurement.

## Can the probe go around a blockage?

Fix two positions just inside the ends of the tube. Ask for a route
and then repeat with one crossing in the middle of that route blocked.

```python
a = puw.quantity([0, 0, -6.5], 'angstroms')
b = puw.quantity([0, 0, 6.5], 'angstroms')
pair = topography.get_point_passage(a, b)
steps = pair['route']['crossings']
print(pair['status'], len(steps))
middle = steps[len(steps) // 2]
trial = topography.get_point_passage(a, b, blocked_patch_ids=middle['patch_ids'])
print(trial['status'], trial['from_start']['opening_ids'])
```

In the tested mesh the probe crosses 23 region boundaries. Blocking
the middle patch separates the ends (`cut`). On the
[four-lane lattice](../benchlab/synthetic/simple_cubic_lattice/index.md#could-the-probe-bypass-a-blocked-lane)
the probe can switch lanes even after three lanes close.

This experiment changes which crossings the probe can use in a copy
of the graph. It leaves the atoms and the original map intact. A route
minimizes the number of region crossings. Its length in ångströms
requires a spatial path. For unfamiliar points check `status` before
reading `route`. Two positions can start in different components
(`separate`), or a position can lack an owner (`unassigned`). Inspect
`start` and `end` to see where the probe fits.

## Does a larger probe still have a way out?

Place the center at the midpoint of the tube axis. Can the probe reach
either end? Repeat with a larger probe, keeping the atoms and the
starting point fixed.

```python
axis = topography.get_probe_access_profile(
    puw.quantity([0, 0, 0], 'nm'),
    probe_radii=puw.quantity([1.4, 1.7], 'angstroms'),
)
axis_access = [row['access'] for row in axis['samples']]
for row in axis['samples']:
    print(row['probe_radius'], row['fit'], row['access'], row['feature_type'])
print(axis['escape']['status'])
```

At 1.4 Å the probe fits and can reach both mouths of the channel.
At 1.7 Å it still fits, but the midpoint now lies in one of four
voids. The two samples bracket the loss of access (`bracketed`).
The probe can still fit here up to just under 1.7993 Å.

Try the same question at a point near a wall. An `excluded` sample
means the probe touches or overlaps an atom at the starting position.
That alone tells us nothing about closure of the exits. The
[probe scale guide](../dfnd/scale_and_dynamics.md#escape-from-one-fixed-position)
explains how to read the two limits and the IDs in each sample.
The [matched wells](../benchlab/synthetic/matched_well_collar/index.md)
follow two positions in the same one-mouth feature. One position
can become excluded while the other stays in a measurable enclosed
region. Read each profile as evidence about its own position.

## How deep is a pocket, and what if there is no exit?

The [two hollow spheres](../benchlab/synthetic/two_voids_gap14/index.md)
surround two voids. The space between the spheres forms a pocket.
Ask the same question of all three features. How many interior
crossings separate each part of the feature from its nearest opening?

```python
mixed = tpm.get_topography(
    str(tpm.demo['synthetic']['two_voids_gap14.pdb']),
    method='dfnd', connectivity_policy='shared_faces',
    probe_radius=puw.quantity(1.4, 'angstroms'),
)
depths = {}
for feature in mixed.get_features(by='shape', value='concavity'):
    depths[feature.feature_id] = mixed.get_feature_depth_profile(feature.feature_id)
for fid, depth in sorted(depths.items()):
    print(fid, depth['status'], len(depth['openings']), depth['max_depth_hops'])
```

The pocket has one opening. Its four deepest regions each require
nine crossings to reach a region touching that opening. Both voids
are enclosed. Their depth is undefined (`None`). A depth of **zero**
means that the region already touches an opening. Depth in hops
depends on the mesh. It measures neither length nor travel time.

```python
(pocket,) = mixed.get_features(by='type', value='pocket')
depth = depths[pocket.feature_id]
(opening,) = depth['openings'].values()
print(mixed[opening['mouth_id']].atom_indices)
for rid in depth['deepest_region_ids']:
    print(rid, depth['regions'][rid]['witness_nm'])
```

Each witness is one point that the probe center can occupy in that
region. The list preserves ties. For an open `Percolating` feature,
the same query reports physical openings with `mouth_id=None`.
For instance, the [tetrahedron](../benchlab/synthetic/regular_tetrahedron/index.md)
at 1.2 Å has four such openings. To decide whether a feature has a
way out, read `status` and `openings`. Counting children alone can
miss these exits.

## Find depth cores and saddles

Start from the ID of the pocket. A depth core is a connected plateau
at a local maximum of hop depth. As the depth cutoff decreases,
distinct deeper groups can meet through one or more saddle passes.

```python
depth_motifs = mixed.get_feature_depth_motifs(pocket.feature_id, depth_cut_hops=8)
for core in depth_motifs['cores']:
    print(core['plateau_region_ids'], core['depth_hops'], core['first_join_depth_hops'])
for group in depth_motifs['cut']['groups']:
    print(group['core_ids'], group['region_ids'])
```

The cut retains every connected group at depth eight or deeper.
The core IDs tell you which maxima lie in each group. Read `saddles`
for the passes at each join and the face patches or seams that
connect them to the deeper groups. Equal passes are retained. Each
region record gives a free witness and its carrier atoms on the
captured mesh. An enclosed feature has undefined mouth depth and
returns no depth motifs.

The [two-chamber tube](../benchlab/synthetic/two_chamber_tube/core_fields.md)
shows how the deepest plateau can change when the mesh changes.
A surface-pass interpretation additionally requires wall continuity.

## Follow capacity cores as the probe radius changes

Start with a wet feature at the smallest probe radius of interest.
Supply larger radii to follow the parts of that feature that still
admit the probe. The query includes the captured radius in the sweep.

```python
capacity = topography.get_feature_capacity_motifs(
    channel.feature_id, puw.quantity([1.6, 1.8], 'angstroms'),
)
for sample in capacity['levels']:
    print(sample['probe_radius_nm'], len(sample['regions']), len(sample['openings']))
```

`cores` records each lobe's sampled appearance, first interior
join and bounded prominence. The prominence is the difference
between the lobe's capacity and the radius at which it first joins
another lobe. `intervals` keeps the original region and opening
correspondences, gains of exterior access and a finite witness
route at the passing radius of a join.

The bounds for an observed transition give its passing radius
and, when observed, a larger failing radius. A larger endpoint of
`None` gives a one-sided capacity bound. A lobe with no sampled join
has `first_join_interval_nm=None`. The sweep leaves geometry between
samples unmeasured. `status='unresolved'` means that at least one
required correspondence could not be established.

The [two-chamber tube](../benchlab/synthetic/two_chamber_tube/core_fields.md#capacity-peaks-in-the-chambers)
shows two lobes becoming available, opening separately to the
outside, then joining inside the hull at a smaller probe radius.

### Locate a chamber peak and the throat between chambers

The two-chamber tube has two openings and matching transverse atom
rings. For this geometry Topography can certify the highest
clearance in each section, using the chord between the openings.
The chamber peaks and the limit at the interior throat follow
from this clearance profile.

```{code-block} python
capacity = topo.get_feature_axial_capacity(feature_id)
for core in capacity['cores']:
    print(core['position_interval_nm'], core['capacity_interval_nm'])
for throat in capacity['throats']:
    print(throat['position_nm'], throat['passing_probe_nm'], throat['failing_probe_nm'])
```

For the tube, the peaks lie at about ±3.23762 Å and the throat is
at the center, with a limiting radius of 2.17830 Å. Each core
retains the wet regions at a stated radius between its first join
and peak, as well as a bound on its prominence. The throat carries
the atom IDs that limit the passage and the original DFN witnesses
on the two sides of the radius bracket. `routes_nm` gives
paths that attain the same limiting capacity, including a checked
detour in this example. The numeric positions and intervals in this
result use nm.

Use the [sampled capacity query](#follow-capacity-cores-as-the-probe-radius-changes)
to inspect capacity on general wet features and the axial certificate
when its ring and opening conditions are available.

### Measure the two chambers at the captured probe

Set `include_chambers=True` to cut the supported channel through
its certified throat. Each chamber motif includes its original
mouth, wet-region contributions and probe-center volume. The
interior portal reports the free area at the cut.

```{code-block} python
chambers = topo.get_feature_axial_capacity(feature_id, include_chambers=True)['chambers']
if chambers['status'] == 'resolved':
    for chamber in chambers['motifs']:
        print(chamber['mouth_id'], chamber['volume_interval'], chamber['spatial_support'].kind)
    print(chambers['portal']['area_interval'])
```

For the two-chamber tube at 2.15 Å, both rooms have a volume of
about 7.92382 Å³, and the interior portal has an area of about
0.00320951 Å². `shared_region_ids` identifies native wet regions
that contribute volume to both sides. The chamber motifs belong to
the channel and to this probe, frame and section. The support reference
distinguishes each clipped region even when the two chambers draw from
the same native wet region.

### Read several chambers in order

A chamber in the middle of a channel can have two ways out and no
direct opening to the exterior. To find these chambers, ask for all
the certified throats to be cut together at the captured probe radius.

```{code-block} python
profile = topo.get_feature_axial_capacity(feature_id, include_chamber_chain=True)
chain = profile['chamber_chain']
if chain['status'] == 'resolved':
    inside = [r['core_id'] for r in chain['rooms'] if not r['opening_ids']]
    for room in chain['rooms']:
        print(room['core_id'], room['mouth_ids'], room['portal_sides'])
else:
    print(chain['reason'])
```

In the [four-room channel](../benchlab/synthetic/two_chamber_tube/axial_chain.md),
`inside` is `[1, 2]`. Both rooms meet at portal 1. Room 1 lies on
its negative side and room 2 on its positive side, following the axis
from the first opening to the second. Each key in `portal_sides` indexes
both `chain['portals']` and `profile['throats']`. A portal gives the
free area at capture. Its throat gives the probe size that closes it.

The room's `regions` give volume contributions from the original wet
regions, which can cross a cut. Use `opening_ids` for physical access
and `mouth_ids` for corresponding registered mouths. A missing Mouth
is recorded as `None` for that opening. Part IDs belong to this
partition. The query leaves the features and their relations unchanged.

### Register every room in a chain

To ask which atoms line an interior chamber, first give each room its
own feature ID. On a matched-ring Channel with both original Mouths,
`register_axial_chamber_chain` checks the entire sequence and returns
the chamber IDs in axial order.

```{code-block} python
room_ids = topo.register_axial_chamber_chain(feature_id)
passages = []
for room_id in room_ids:
    (link,) = topo.get_part_of_relations(room_id)
    passages.append([p.portal_id for p in link.portals])
    print(room_id, link.mouth_id, passages[-1], link.volume_interval_nm3)
```

The [four-room example](../benchlab/synthetic/two_chamber_tube/axial_chain.md#which-atoms-line-the-two-interior-chambers)
gives `[[0], [0, 1], [1, 2], [2]]`. The two middle rooms share
passage 1. Each has a single `part_of` relation to the Channel.
Read `link.portals` for the side, position, normal and free area of
each passage. Portal IDs are local to the parent channel. An interior
room has `None` for its mouth, opening and single-portal fields.
The two original mouths still belong to the Channel.

The call raises `ValueError` if the full chain cannot be certified.
It leaves existing features intact. Repeating it on the same capture
reuses the chamber IDs, including any you renamed. On a channel with
just two rooms you can also use the pair operation below.

### Register the chambers within the channel

When you need to address each chamber by its own feature ID, register the two
certified regions. Each `Chamber` is part of the original `Channel` at the
captured probe. The relation records the original mouth on that side, the
interior portal, and the volume of the clipped region.

```{code-block} python
left, right = topo.register_axial_chambers(feature_id)
for chamber_id in (left, right):
    (relation,) = topo.get_part_of_relations(chamber_id)
    print(chamber_id, relation.kind, relation.parent_id, relation.mouth_id)
    print(relation.volume_interval_nm3)
```

The original `Mouth` links remain available through `children_of`. Use
`get_part_of_relations` for containment. Registration requires a certified
matched-ring throat separating two connected regions with one original mouth
each. Remove dependent chambers before removing or replacing their channel or
original mouths.

### Which atoms line each chamber?

Use the two chamber IDs from the previous example. Here an atom **lines**
a chamber if it contributes a patch of positive area to the wall seen by
the probe center in that chamber. The two chambers can share an atom and
touch different parts of its surface.

```{code-block} python
left_roles = topo.get_feature_atom_contacts(left)
right_roles = topo.get_feature_atom_contacts(right)
common_wall = sorted(
    set(left_roles['wall_atom_indices']) & set(right_roles['wall_atom_indices'])
)
print(common_wall)
print(left_roles['part_of'].parent_id, left_roles['contact']['area'])
```

At 2.15 Å the common wall atoms are the middle ring, indices 4–7. The
left chamber touches about 7.77 Å² on the original atoms. To reproduce
the geometry with [four buried atoms](../benchlab/synthetic/two_chamber_tube/chamber_atom_roles.md),
inspect `support_atom_indices` as well. Those extra atoms appear in
both support lists and cannot be touched from either chamber.
`contactable_atom_indices` also includes atoms reachable at a single
point or along a curve. For [areas alone](../dfnd/measurements.md#curved-walls-and-atomic-contact),
use `topo.get_feature_wall_areas(left)`.

### What fraction of the wall do these atoms present?

Use a profile when you want to compare several assignments on the same
wall. Measure once, then give each atom a label using its original index.
Here we mark the middle ring of the two-chamber tube.

```{code-block} python
profile = topo.get_feature_wall_profile(left)
labels = {i: 'ring' if i in common_wall else 'end' for i in profile.wall_atom_indices}
composition = profile.composition(labels, label_source='ring positions')
ring = composition['labels']['ring']
print(ring['atom_indices'], ring['wall']['area'])
for basis in ('count', 'wall', 'contact'):
    print(basis, ring['fraction_of_known'][basis]['value'])

labels[4] = None
partial = profile.composition(labels, label_source='ring positions, atom 4 unknown')
print(partial['unknown']['atom_indices'], partial['coverage']['wall']['value'])
print(partial['labels']['ring']['possible_fraction']['wall'])
```

Four of eight lining atoms belong to the middle ring. They present
44.36% of the wall seen by the probe center and 49.18% of the contact
area on the atoms. The [shifted throat](../benchlab/synthetic/two_chamber_tube/chamber_atom_roles.md)
shows why a larger area can correspond to a smaller fraction.

The second assignment leaves one atom unclassified. `fraction_of_known`
uses only classified contributions. `possible_fraction` bounds the share
of the entire wall if all or none of the unknown part belongs to the
chosen label. See [definitions and a chemical example](../dfnd/measurements.md#wall-composition).

For a system with complete chemical connectivity, ask for
`wall_chemistry='hydrophobic_sites'` when calling `tpm.get_topography`
with DFND and `connectivity_policy='shared_faces'`. Then use
`profile.hydrophobic_composition(current_system=source)` to check the
original graph and geometry before reading the saved matches. The
[four-carbon example](../dfnd/measurements.md#same-geometry-different-chemical-neighbors)
shows how neighbors outside the selection affect a match.

### Do the atoms form one patch?

Compare two neighbors in the middle ring with two atoms across the ring.
Both pairs present 5.44 Å² of the left chamber's wall.

```{code-block} python
adjacent = topo.get_feature_wall_patches(left, [4, 5], source_id=profile.source_id)
diagonal = topo.get_feature_wall_patches(left, [4, 7], source_id=profile.source_id)
for result in (adjacent, diagonal):
    print([p['atom_indices'] for p in result['patches']])
```

Atoms 4 and 5 form one continuous patch. Atoms 4 and 7 give two separate
patches. An [exposed arc](../dfnd/measurements.md#connected-wall-patches)
on the wall seen by the probe center connects two pieces. A single
point of contact leaves them separate. To inspect a chemical selection,
pass the atom indices in `row['labels']['match']['atom_indices']` from
a hydrophobic composition of the same feature and source.

### What does a separate pose occupy?

Place a ball of radius 1 Å in the left chamber. Measure the fraction
of the **channel's** empty volume that the ball fills. We also ask
which lining atom centers lie within 5.8 Å of its center.

```{code-block} python
from topomt import pyunitwizard as puw

pose = topo.evaluate_feature_pose(
    feature_id,
    puw.quantity([[-0.3125, 0, 0]], 'nm'),
    puw.quantity([0.1], 'nm'),
    pose_id='sphere',
    cutoff=puw.quantity(0.58, 'nm'),
)
print(pose['contacts']['pairs'])
print(pose['occupancy']['occupied_fraction'])
```

Wall atoms 0–3 meet this cutoff for pose atom 0. The ball fills
4.19 Å³ of 372.49 Å³, about 1.12%. The cutoff controls the pairs only.
The [volume calculation](../dfnd/measurements.md#pose-contacts-and-occupied-volume)
uses whole resident tetrahedra and the original atomic radii. Two pockets
can share tetrahedra. Pass `allow_shared_carriers=False` to keep the
contacts and decline occupancy in that case. Use `include_occupancy=False`
to skip the volume calculation altogether.

### How does a pose divide between chambers?

Move the same sphere through the throat. Prepare the left chamber once
and reuse its wall and empty volume for three placements.

```{code-block} python
reader = topo.get_feature_pose_evaluator(left)
local = [
    reader.evaluate(
        puw.quantity([[x, 0, 0]], 'nm'),
        puw.quantity([0.1], 'nm'),
        pose_id=name,
        cutoff=puw.quantity(0.58, 'nm'),
    )
    for name, x in [('inside', -0.3125), ('throat', 0), ('other', 0.3125)]
]
for row in local:
    print(row['pose']['pose_id'], row['occupancy']['occupied_fraction'])
```

The left chamber has 186.25 Å³ of empty space. The sphere fills 2.25%
of that space at the first position, 1.12% at the throat and 0% in the
right chamber. The channel as a whole stays at 1.12%. Add the two
**occupied volumes** to recover the channel value, then divide by the
channel's empty volume to obtain its fraction.

The evaluator keeps the original feature, frame, probe and mesh. Prepare
a new one when the reference changes. Even with the same physical walls,
the [buried-site control](../benchlab/synthetic/two_chamber_tube/chamber_atom_roles.md#how-the-cut-and-the-mesh-affect-occupancy)
shows how changing the mesh can change the denominator.

## Does the saddle lie on a continuous wall?

On a captured `shared_faces` feature, supply the source indices of
the atoms forming the wall you want to inspect. The supported chart
is a coplanar wall on one face of a rectangular atomic-center hull.
The query locates the two lowest basins on that wall and preserves
all passes at the first height that connects them.

```{code-block} python
surface_passes = topo.get_feature_surface_passes(feature_id, wall_atom_indices)
print(surface_passes['status'])
for wall_pass in surface_passes['passes']:
    print(wall_pass['xy_nm'], wall_pass['limiting_atoms'])
```

`frame` gives the original coordinate axes of the chart.
`first_join_height_interval_nm` bounds the wall height above its
base plane. Each pass has a free probe-center witness and its
supporting atoms and regions. `interior` reports the independent
route through the finite wet component and the shared depth level
when there is an exterior opening.

For two detached banks, `layer_thickness` sets the extra
dilation used to test separation. A result of `separate` excludes
a path within that wall layer, even when `interior` reports a
connection. A contact between the closed dilated balls leaves the
layer test unresolved. [Compare both controls in BenchLab](../benchlab/synthetic/surface_depressions_with_interior_bypass/index.md).

## Can the probe pass through a cut in a noncoplanar wall?

Start with the feature ID and choose two or more strictly free points in
each plane you want to inspect. To test whether the probe can change
height between the points, also provide a lower plane. Motion then stays
inside the atomic-center hull and between those two planes. Supply named
separator planes to inspect every gap on the corresponding section lines.

For the gentler wall in [the inclined overhang study](../benchlab/synthetic/surface_depressions_with_interior_bypass/inclined_overhang.md),
`left` and `right` are the two basin points at 3.0078 Å.
The wall plane is `x + z/8 = 0.09375 nm`.

```{code-block} python
layers = topo.get_feature_layer_passage(
    feature_id,
    (0, 0, 1),
    [[left, right]],
    lower_plane=puw.quantity([0, 0, 0], 'nm'),
    separators={'wall': (puw.quantity([0.09375, 0, 0], 'nm'), (1, 0, 0.125))},
)
row = layers['layers'][0]
print(row['section']['anchor_groups'])           # [[0], [1]]
print(row['capped_volume']['anchor_groups'])     # [[0, 1]]
print(row['separators']['wall']['gaps'])          # []
```

At this height the section separates the basins. The lower volume
allows a route that changes height. At some other levels a gap can
reach only one basin. Inspect its `anchor_indices` and
`connects_opposite_anchors` to tell whether it connects the selected
points on opposite sides. Each supplied separator and each free gap
has its own record.

## Where does a gap open or close on a wall?

If you know a plane that cuts across the wall, give its position and
normal to `get_feature_wall_events`. Supply basin points on the lower
and upper planes of the window. The query checks that each point can
follow its straight track between levels within the feature.

The [raised-wall example](../benchlab/synthetic/surface_depressions_with_interior_bypass/raised_wall.md)
uses a vertical plane at `x = 0` and looks for events between 2.8125 Å
and 3.0859375 Å.

```{code-block} python
end_layers = [
    [puw.quantity([x, 0, z], 'nm') for x in (-0.25, 0.25)]
    for z in (0.28125, 0.30859375)
]
sweep = topo.get_feature_wall_events(
    feature_id, (0, 0, 1), end_layers,
    separators={'wall': (puw.quantity([0, 0, 0], 'nm'), (1, 0, 0))},
)
wall = sweep['separators']['wall']
for event in wall['events']:
    for contact in event['contacts']:
        if contact['aperture_change'] == 'opens':
            print(event['height_interval_nm'], contact['atom_indices'])
```

The two openings are at about 2.94852 Å and 3.07451 Å. Each has
Cartesian position bounds and its limiting atom IDs. Look up
`before_band` and `after_band` in `wall['bands']` to inspect
which basin points reach each gap and which wet regions its witness
belongs to. A gap can open on the wall with only one basin able to
reach it at the sampled height.

### Find the wall from two basin tracks

If you know the basin points and the window, ask Topography to
propose the separator from the parent feature's wall atoms. Use the
same `end_layers` as in the raised-wall example.

```{code-block} python
inferred = topo.infer_feature_wall_separators(feature_id, (0, 0, 1), end_layers)
print(inferred['status'])  # resolved
for motif in inferred['motifs']:
    print(motif['height_interval_nm'], motif['atom_indices'])
```

The raised-wall example finds one plane, at `x = 0`. Both local
openings are in its event schedule. The northern gap joins the
previously separate basin samples and qualifies as a wall-pass motif.
The southern gap is a later alternative. Multiple admissible walls
give `ambiguous` with their separate evidence. For example, the
paired overhangs give two wall planes.

## Can two pockets share a face?

Yes. In [separated gates](../benchlab/synthetic/separated_gates/index.md),
two pockets have the same six supporting atoms at 1.4 Å. On some
triangles the probe can reach two separate places, one from each
pocket. Start with the pocket ID to find its own passages.

```python
gates = tpm.get_topography(
    str(tpm.systems['separated_gates']['separated_gates.pdb']),
    method='dfnd', connectivity_policy='shared_faces',
    dry_adjacency='positive_area', probe_radius=puw.quantity(1.4, 'angstroms'),
)
gate_counts = {}
for fid in sorted(gates.get_features(by='type', value='pocket', as_feature_ids=True)):
    view = gates.get_feature_face_contacts(fid)
    pieces = view['pieces'].values()
    shared = sum(0 < len(p['passages']) < p['n_passages'] for p in pieces)
    elsewhere = sum(p['n_passages'] > 0 and not p['passages'] for p in pieces)
    exits = [hit for p in pieces for hit in p['passages'] if hit['opening_id'] is not None]
    gate_counts[fid] = shared, elsewhere, len(exits)
    print(fid, gate_counts[fid], {hit['mouth_id'] for hit in exits})
```

Both pockets give `(4, 2, 6)`. Four pieces carry a passage for each
pocket. On two more pieces only the other pocket has a passage. The
six exterior patches accessible from each pocket form **one mouth**
for that pocket. At 1 Å the smaller probe can go around the blocked
central edge and the two sides belong to one connected feature.

Each piece has the same ID in `gates.dfnd.get_face_contacts()`, which
includes all owners and dry neighbors. Both queries reconstruct the
[common polygons](../dfnd/dry_topography.md#read-the-face-contacts)
on demand. A face's supporting atoms alone cannot tell us which
atoms the probe can touch.

## How much space belongs to each pocket?

Where can the center of the 1.4 Å probe sit? Each pocket here occupies
parts of three tetrahedra. Two tetrahedra contribute to both pockets.
Adding their full volumes would count some space twice and include
positions where the probe collides with an atom.

```python
pocket_volumes = {}
pocket_locations = {}
for fid in sorted(gate_counts):
    result = gates.get_feature_center_volume(fid, include_centroid=True)
    pocket_locations[fid] = result['centroid']['location']
    if result['status'] == 'bounded':
        pocket_volumes[fid] = puw.get_value(result['volume'], to_unit='angstroms**3')
        print(fid, round(pocket_volumes[fid], 3), 'Å³', len(result['regions']))
    else:
        print(fid, result['status'], result['interval'])
```

Each pocket gives **15.989 Å³**. Inspect `result['regions']` to trace
each contribution to a tetrahedron, its supporting atoms and a free
probe position. The [volume bounds](../dfnd/measurements.md#volume-of-one-wet-feature)
refer to center positions inside the hull of the selected atoms.
The same query works for a void, even though a probe outside cannot
reach it. The volume alone cannot tell us whether a ligand will bind.

## Can two disconnected pockets reach the same place?

Imagine placing the probe in the left pocket, then lifting it out
and placing it in the right one. Can the two placements cover a common
volume? The center has no path between the pockets. The **body** of
the probe can still extend into the gap from either side.

```python
def cubic_angstroms(measurement):
    return tuple(float(puw.get_value(q, to_unit='angstroms**3'))
                 for q in measurement['interval'])

bodies = gates.get_swept_volume(
    sorted(gate_counts), depth=12, max_width=puw.quantity(0.03, 'angstroms**3'),
)
shared_lo, shared_hi = cubic_angstroms(bodies['overlap'])
print(bodies['overlap']['status'], shared_lo, shared_hi)
print(bodies['union']['status'], cubic_angstroms(bodies['union']))
print(cubic_angstroms(bodies['dry']['union']))
```

**Yes.** The two sweeps share between **0.0505 and 0.0798 Å³**.
All four tetrahedra admit probe centers, so the contribution from dry
cells is exactly zero. Looking only at dry cells would miss the overlap.
The combined sweep lies between **67.77 and 71.85 Å³**. Its interval
exceeds the requested width, so `union` reports `unresolved` even
though `overlap` meets the request.

For the volume unique to one pocket in this comparison, inspect
`bodies['by_feature'][fid]['exclusive']`. Selecting that pocket alone
makes its entire sweep exclusive by definition. The
[measurement](../dfnd/measurements.md#probe-body-volume-inside-the-hull)
keeps the pockets separate in both queries.

## Which pocket reaches each part of a pose?

Keep the same two pockets and place four tiny spheres in the space
between the gates. Each sphere marks an equal volume. One sits on
each side. The other two lie on the midplane, at different heights.
Can the probe cover all four from either pocket?

```python
gate_reach = gates.evaluate_pose_reach(
    sorted(gate_counts),
    puw.quantity([[-3/8, 0, 1/8], [3/8, 0, 1/8],
                  [0, 0, 101/512], [0, 0, 0]], 'nm'),
    puw.quantity([1/1024] * 4, 'nm'),
    pose_id='four markers',
)

def pose_percent(part):
    total = gate_reach['pose_volume']['volume']
    if part['volume'] is None or total is None:
        return None
    return round(100 * puw.get_value(part['volume'] / total), 3)

gate_shares = {key: pose_percent(gate_reach[key])
               for key in ('outside', 'clash', 'reached', 'unreached', 'shared')}
print(gate_reach['status'], gate_shares)
for owners, part in gate_reach['by_owner_set'].items():
    print(owners, pose_percent(part))
```

The probe covers **75%** of the pose. Both pockets reach the upper
marker on the midplane. Neither reaches the lower one.

| Pockets that can reach a point | Share of the pose |
| --- | ---: |
| `POC-1` alone | 25% |
| `POC-2` alone | 25% |
| Both | 25% |
| Neither, `()` | 25% |

Each pocket reaches 50% on its own. Adding those two answers from
`by_feature` would count the upper marker twice. The `shared` volume
is already included in `reached`. Here `outside` and `clash` are zero.
For a real pose, check both before interpreting a missed region.

The pose must already be aligned with the reference. Supply atomic
radii without adding the probe radius. An optional `window` takes two
opposite corners in increasing coordinate order. It restricts the
part of the pose you measure while keeping all selected probe centers.
If `status` is `unresolved`, inspect the intervals and the single
`unresolved_upper` volume shared across all assignments. A missing
estimate means the bounds still matter.

Use [resident occupancy](#what-does-a-separate-pose-occupy) to ask
how much of a specific feature the pose fills. Here the denominator
is the **whole pose**. This [geometric reach measurement](../dfnd/measurements.md#probe-reach-on-an-aligned-pose)
cannot establish that a ligand can enter along a particular path.

## How much space can the probe reach from outside?

Measure the entire selection at once. The two pockets in this example
both have a way out, so all **31.977 Å³** of space available to the
probe center communicate with the exterior.

```python
balance = gates.get_center_volume_balance()
for name in ('fit', 'ocean', 'enclosed'):
    part = balance[name]
    print(name, part['status'], part['interval'])
if balance['ocean']['status'] == 'bounded':
    available = puw.get_value(balance['ocean']['volume'], to_unit='angstroms**3')
    print(round(available, 3), 'Å³')
```

Now ask TopoMT to report only features supported by at least four
tetrahedra. Each pocket has three, so the feature list becomes empty.
Where did the volume go?

```python
hidden = tpm.get_topography(
    str(tpm.systems['separated_gates']['separated_gates.pdb']),
    method='dfnd', connectivity_policy='shared_faces',
    dry_adjacency='positive_area', probe_radius=puw.quantity(1.4, 'angstroms'),
    min_size=4,
)
hidden_balance = hidden.get_center_volume_balance()
reasons = [row['reporting'] for row in hidden_balance['components'].values()]
print(hidden.to_records(), reasons, hidden_balance['fit']['volume'])
```

Both contributions remain in the balance with `reporting='below_min_size'`.
Each row has a `feature_id` when registered and `None` otherwise.
If the probe cannot fit anywhere, `components` is empty and all three
volumes are exactly zero. If the probe fits only in sealed voids,
`fit` is positive and `ocean` is zero. The [opened shell](../benchlab/synthetic/shell_with_opening/access_volumes.ipynb)
shows all three situations as the probe grows.

The [volume balance](../dfnd/measurements.md#center-volume-and-exterior-access)
integrates every region of a captured `shared_faces` result on demand.
For a large selection this can take longer than finding the features.
The [matched-well sweep](../benchlab/synthetic/matched_well_collar/volume_partition.md)
uses the balance at several radii. To follow a particular starting
feature, it sums only its verified descendants. The fraction of the
starting volume that loses fit differs from the fraction that still
fits but loses its exit.

## Can I place the probe at the centroid?

Both entries in `pocket_locations` are `free`. The centroids of the
two pockets sit about 3.766 Å to either side of the origin along the
x axis. Try a smaller probe. At 1 Å it can travel around the central
obstacle. Where is the centroid of the connected space now?

```python
connected = tpm.get_topography(
    str(tpm.systems['separated_gates']['separated_gates.pdb']),
    method='dfnd', connectivity_policy='shared_faces',
    dry_adjacency='positive_area', probe_radius=puw.quantity(1.0, 'angstroms'),
)
(fid,) = connected.get_features(by='type', value='percolating', as_feature_ids=True)
mean = connected.get_feature_center_volume(fid, include_centroid=True)['centroid']
print(mean['coordinates'], mean['location'])
probe_position = mean['coordinates'] if mean['location'] == 'free' else mean['witness']
```

The centroid is at the origin, **inside the obstacle**. The mean
is well determined even though the probe cannot sit there. Use
`witness` for a checked free position in the feature. It need not
be central. Keep its original precision for clearance tests.
The [void with an island](../benchlab/synthetic/void_with_island/shape.md)
shows the same effect in a completely enclosed cavity.

## How much of the boundary is open?

Return to the two pockets at 1.4 Å. Each has one mouth, spread
across six connected patches of the hull. Measure the area the
probe center can actually cross.

```python
gate_areas = {}
for pocket_id in sorted(gate_counts):
    view = gates.get_feature_opening_areas(pocket_id)
    for opening in view['openings'].values():
        print(pocket_id, opening['mouth_id'], len(opening['patch_ids']))
    if view['status'] == 'bounded':
        gate_areas[pocket_id] = puw.get_value(view['area'], to_unit='angstroms**2')
print(gate_areas)

smaller = connected.get_feature_opening_areas(fid)
(single_exit,) = smaller['openings'].values()
print(single_exit['mouth_id'], len(single_exit['patch_ids']), single_exit['area'])
```

Each pocket has **26.024 Å²** open to the exterior. The 1 Å probe
sees a single opening of **71.840 Å²** across eight patches. Its
parent is percolating, so `mouth_id` is `None`. A sealed void gives
an empty opening table and exactly zero open area.

The [area calculation](../dfnd/measurements.md#area-open-to-the-exterior)
adds the free pieces in their own planes. It leaves out internal
passages. Even a large entrance can lead to a narrow throat deeper
inside the feature.

## Which atoms form each pocket wall?

The two pockets have the same six support atoms. If you want to
inspect the chemical groups facing one pocket, start by finding
which atoms contribute a surface patch on its side of the barrier.

```python
wall_atoms, wall_totals, contact_totals = {}, {}, {}
for pocket_id in sorted(gate_counts):
    surfaces = gates.get_feature_wall_areas(pocket_id)
    wall_atoms[pocket_id] = sorted(surfaces['atoms'])
    wall = surfaces['wall']
    contact = surfaces['contact']
    if wall['status'] == contact['status'] == 'bounded':
        wall_totals[pocket_id] = puw.get_value(wall['area'], to_unit='angstroms**2')
        contact_totals[pocket_id] = puw.get_value(contact['area'], to_unit='angstroms**2')
    else:
        print(pocket_id, wall['interval'], contact['interval'])
print(wall_atoms)
```

Each pocket has **four atoms with a wall patch**. In zero-based
source indices the two sets are `[0, 1, 2, 3]` and `[0, 1, 4, 5]`.
Only the central pair contributes to both. Look up
`surfaces['atoms'][0]['region_ids']` to see where atom 0 contributes
in the last pocket.

Why two areas? Picture the probe rolling over an atom. Its center
traces a larger sphere than the point of contact. In each pocket
the center faces **13.491 Å²** of curved wall. The corresponding
patches on the atoms cover **4.057 Å²**. Use the first area to study
the space available to the probe and the second to describe the
atomic surface it can touch in the limit.

## Which atoms can the probe touch?

An atom can limit the probe at a single point or along a curve.
Both contacts have zero area. To include them, ask for all three
atom selections in one call.

```python
supports, touchable = {}, {}
for pocket_id in sorted(gate_counts):
    roles = gates.get_feature_atom_contacts(pocket_id)
    supports[pocket_id] = roles['support_atom_indices']
    touchable[pocket_id] = roles['contactable_atom_indices']
    print(pocket_id, supports[pocket_id], roles['wall_atom_indices'], touchable[pocket_id])
```

Here the probe can touch exactly the four atoms lining each pocket.
Look at the other two atoms in `roles['atoms']`. Each has
`kind == 'excluded'` despite helping to build the tetrahedra.
Conversely, the probe can reach across a blocked face and touch an
atom outside its supporting tetrahedra.

Where could the probe touch atom 0 in the last pocket?

```python
rid = roles['atoms'][0]['region_ids'][0]
hit = roles['regions'][rid]['atoms'][0]
print(hit['kind'], hit['limiting_center'], hit['contact_point'])
```

The two positions are one probe radius apart. They show one possible
tangency, approached from the chosen region. Use the
[contact dimension](../dfnd/measurements.md#limiting-contacts-by-atom)
to distinguish `isolated`, `curve` and `patch`. These are geometric
constraints on a spherical probe. Establishing an interaction with
a ligand requires its pose and a molecular contact criterion.

## Can the probe reach beyond a blocked face?

Imagine holding a ball over a gap between three atoms. Its center
cannot pass through, yet a cap of the ball can protrude on the far
side. How often does this happen in the
[surface groove](../benchlab/synthetic/surface_groove/index.md)?

Call the common polygon of a wet and a dry tetrahedron a **shore**.
The **beach** is the part of that polygon covered by the ball while
its center stays in one adjacent wet region. A single tetrahedron
can contain several such regions. Count the successful placements by
region first, then count each reached polygon once.

```python
groove = tpm.get_topography(
    str(tpm.demo['synthetic']['surface_groove.pdb']),
    method='dfnd', connectivity_policy='shared_faces',
    dry_adjacency='positive_area', probe_radius=puw.quantity(1.4, 'angstroms'),
)
(groove_id,) = groove.get_features(by='type', value='pocket', as_feature_ids=True)
groove_shores = groove.get_feature_local_beaches(groove_id)['shores']
reached_pairs = [
    (piece_id, region_id)
    for piece_id, shore in groove_shores.items()
    for region_id, row in shore['regions'].items()
    if row['status'] == 'reached'
]
reached_shores = {piece_id for piece_id, region_id in reached_pairs}
print(len(groove_shores), len(reached_pairs), len(reached_shores))
```

Of **74 shores**, the ball reaches **14** from a neighboring region.
One of those 14 admits a placement from two distinct local regions,
giving 15 successful pairs. Inspect one placement using the same
piece ID as in `get_feature_face_contacts`.

```python
from fractions import Fraction

piece_id, region_id = reached_pairs[0]
pose = groove_shores[piece_id]['regions'][region_id]
for field in ('center_nm', 'beach_nm', 'past_beach_nm'):
    print(field, [float(Fraction(x)) for x in pose[field]])
```

The three points locate the probe center, a covered point on the
polygon and a point inside the dry neighbor. The original strings
preserve exact fractions of a nanometer. Use the rounded values for
display only. A [local decision](../dfnd/measurements.md#when-the-body-crosses-a-blocked-face)
leaves open how much area is covered and whether the probe can reach
the same polygon from another tetrahedron.

### Save a local wet-wall contact

Choose one reached pair from a strict query with positive-area dry adjacency.
Record the wet support, its incident dry bank and a disk on the shore that the
probe occupies in the same placement.

```python
piece_id, region_id = reached_pairs[0]
contact = groove.register_wet_wall_contact(
    groove_id, piece_id=piece_id, region_id=region_id
)
(saved_contact,) = groove.get_wet_wall_contacts(groove_id)
assert saved_contact == contact
assert contact.support.context == contact.feature_support.context
```

The disk's area is π times `contact.radius_squared_nm2`. It proves positive
reach at this location. For coverage over the entire polygon, use
[`get_feature_shore_areas`](#how-much-surface-does-the-probe-cover). The two
lists of atom IDs identify the supporting tetrahedra. Use the separate
[wall atom measurement](#which-atoms-form-each-pocket-wall) for the curved
surface that bounds the probe center. The [BenchLab controls](../benchlab/synthetic/local_exits_and_walls.md#register-a-local-wet-wall-contact)
include tangency and a polygon that the same feature reaches from a more
distant tetrahedron.

## What changes if the center moves through the whole pocket?

Keep the same groove, probe and 74 polygons. Let the center move to
another tetrahedron of the pocket. The ball can now reach **eight
more shores**. The center still cannot enter the dry neighbor.

```python
reach = groove.get_feature_shore_reach(groove_id)
remote_only = [
    pid for pid, s in reach['shores'].items()
    if s['local_status'] in ('gap', 'excluded', 'threshold')
    and s['status'] == 'reached'
]
target = reach['shores'][remote_only[0]]
source = reach['sources'][target['remote']['region_id']]
print(target['wet_tetrahedron_id'], source['tetrahedron_id'], source['atom_indices'])
```

The first two IDs identify the wet neighbor and the tetrahedron
containing the successful center. The four atoms define that second
tetrahedron. To identify atoms the probe can touch, use the
[wall measurement](#which-atoms-form-each-pocket-wall).

The two ways to reach a polygon can overlap. Count only those cases
where the calculation found two placements covering a common patch.

```python
shared_shores = [
    pid for pid, s in reach['shores'].items()
    if s['overlap'] is not None and s['overlap']['status'] == 'witnessed'
]
shared = reach['shores'][shared_shores[0]]['overlap']
print(len(remote_only), len(shared_shores))
print(shared['local']['region_id'], shared['remote']['region_id'])
```

Here **13** polygons have such a witness. Each counts once among
the 22 reached by the whole pocket. You can inspect the two centers
and the common points in [the reach record](../dfnd/measurements.md#reach-from-other-tetrahedra).
This optional calculation checks the entire parent. Pass
`piece_id=...` to restrict the target to one polygon.

## How much surface does the probe cover?

Increase the probe radius to 2.2 Å and look at one triangle in the
same groove. We can identify it by the three atoms that define it in
this PDB. Find its ID again after changing the probe.

```python
wide = tpm.get_topography(
    str(tpm.demo['synthetic']['surface_groove.pdb']),
    method='dfnd', connectivity_policy='shared_faces',
    dry_adjacency='positive_area', probe_radius=puw.quantity(2.2, 'angstroms'),
)
(wide_id,) = wide.get_features(by='type', value='pocket', as_feature_ids=True)
faces = wide.get_feature_face_contacts(wide_id)
(triangle_id,) = [
    pid for pid, piece in faces['pieces'].items()
    if piece['kind'] == 'shore'
    and all(side['atom_indices'] == [109, 113, 127] for side in piece['sides'])
]
coverage = wide.get_feature_shore_areas(
    wide_id, piece_id=triangle_id, depth=14, source_depth=2,
    max_width=puw.quantity(0.15, 'angstroms**2'),
)
```

For each measurement, we asked for a gap of at most 0.15 Å² between
the lower and upper bounds. Read the `union` for the area the ball covers
from any position in the pocket. The `overlap` tells us how much of
that area can be reached both locally and from another tetrahedron.

```python
def square_angstroms(key):
    return tuple(float(puw.get_value(q, to_unit='angstroms**2'))
                 for q in coverage[key]['interval'])

covered_lo, covered_hi = square_angstroms('union')
local_lo, _ = square_angstroms('local')
remote_lo, _ = square_angstroms('remote')
_, total_hi = square_angstroms('total')
print(coverage['union']['status'], covered_lo, covered_hi)
print(square_angstroms('overlap'))
```

The probe covers **8.02–8.17 Å²** of a 13.5 Å² triangle. About 7 Å²
can be reached both ways. Even the lower bounds on the two contributions
add up to more than the entire triangle. Use the union to count each
patch once.

If a requested width is missed, the corresponding `status` is
`'unresolved'`. Its interval remains valid. The [two depth controls](../dfnd/measurements.md#covered-area-on-one-shore)
let you refine the surface and the possible center positions separately.

## How much surface would a local calculation miss?

Return to the groove at 1.4 Å. Counting eight extra polygons tells
only part of the story. On a polygon the probe can already touch,
moving the center into another tetrahedron might let the ball reach
farther along the same surface. How much area does that add?

```python
shore_areas = groove.get_feature_shore_coverage(groove_id, refine_depth=17)

def area_bounds(record):
    return tuple(float(puw.get_value(q, to_unit='angstroms**2'))
                 for q in record['interval'])

shore_lo, shore_hi = area_bounds(shore_areas['union'])
missed_lo, missed_hi = area_bounds(shore_areas['remote_only'])
missed_on_known = sum(
    area_bounds(piece['remote_only'])[0]
    for piece in shore_areas['shores'].values()
    if area_bounds(piece['local'])[0] > 0
)
print(shore_lo, shore_hi, missed_lo, missed_hi)
print(missed_on_known, shore_areas['undecided'])
```

The probe covers **65.49–82.32 Å²** across the 74 polygons. Restricting
each calculation to its wet neighbor would miss **15.24–28.00 Å²**.
At least **13.46 Å²** of that missing area lies on polygons already
known to be reachable locally. Use `remote_only` for the extra area.
The larger `remote` measure includes patches both groups can cover.

The [whole-feature measurement](../dfnd/measurements.md#coverage-across-the-shores-of-one-feature)
can take tens of seconds. An empty `undecided` list means we can
decide reach on every polygon. The area intervals still have finite
widths. These are mesh surfaces. Use the [wall measurement](#which-atoms-form-each-pocket-wall)
for contact areas on atoms.

## How far does the probe enter a dry cell?

The center cannot enter the dry tetrahedron behind our triangle.
Part of the ball can. How much of that cell does the ball sweep as
its center explores the pocket? Follow the triangle to its dry neighbor
and ask for a volume interval at most 0.5 Å³ wide.

```python
dry_sweep = wide.get_feature_dry_sweep(
    wide_id, tetrahedron_id=coverage['dry_tetrahedron_id'],
    depth=12, source_depth=2, max_width=puw.quantity(0.5, 'angstroms**3'),
)

swept_lo, swept_hi = cubic_angstroms(dry_sweep['union'])
both_lo, both_hi = cubic_angstroms(dry_sweep['shores'][triangle_id]['overlap'])
print(dry_sweep['atom_indices'], cubic_angstroms(dry_sweep['total']))
print(dry_sweep['union']['status'], swept_lo, swept_hi)
print(both_lo, both_hi)
```

The cell defined by atoms 109, 111, 113 and 127 has a volume of
13.5 Å³. The probe sweeps **7.59–7.79 Å³** inside it. Of that volume,
**6.03–6.21 Å³** can be reached both from the wet neighbor at the
triangle and from other parts of the pocket.

Read `union` once per cell. Several shores can lead to the same dry
tetrahedron. A probe can even reach around an edge into a cell with
no shared shore. To select such a target, look for entries with
`state == 'dry'` in `wide.dfnd.get_face_contacts()['cells']`.
The [volume calculation](../dfnd/measurements.md#swept-volume-in-one-dry-cell)
runs only on request.

## How much would we miss by looking only at neighboring cells?

In the groove, a sphere can extend around an edge into a dry cell
without crossing a shared face. To find out how often that happens,
include **every dry cell** in the calculation. The part of the body
sweep inside these cells is the *past-beach volume* of the pocket.

Start with a coarse survey. Setting `max_steps=0` visits every cell
once and skips further refinement.

```python
past_beach = wide.get_feature_past_beach_volume(wide_id, max_steps=0)
survey_lo, survey_hi = cubic_angstroms(past_beach['union'])
distant_reach = [
    tid for tid, cell in past_beach['cells'].items()
    if cell['reach'] == 'reached' and not cell['shore_ids']
]
print(past_beach['union']['status'], survey_lo, survey_hi)
print(len(distant_reach), len(past_beach['undecided']))
```

Some cells without a shore already have a positive lower bound.
The total interval is still wide, about 46–215 Å³. The status
`'unresolved'` tells us that the requested precision remains unmet.

For the refined calculation call
`wide.get_feature_past_beach_volume(wide_id)`. This can take a minute
or more. In the [groove](../benchlab/synthetic/surface_groove/index.md)
it gives **163.14–178.98 Å³**. Of the 44 dry cells reached, 23 have
no shore with the pocket. They account for **27–31%** of the volume.
Read `without_shore` for their combined contribution.

Two checks matter here. Read `union['status']` for the precision of
the sum. Check `undecided` separately before counting reached cells.
The [calculation](../dfnd/measurements.md#past-beach-volume-of-one-feature)
can meet its volume target while a small contribution is still uncertain.

## Can the probe cross a lattice?

Choose the two sides first. For example, can the probe enter the left
face and leave the right face without going around the block? In the
[27-sphere lattice](../benchlab/synthetic/simple_cubic_lattice/index.md)
even **one** continuous opening reaches both faces at 0.625 Å. At
1.875 Å a crossing is still possible, but the probe cannot move into
another lane while it traverses the central 3.75 Å.

What can you read from a feature name alone? Try the two bundled
lattices with atoms on three sides. Each has one regional feature.
Look up all its physical openings, including those without a registered
mouth.

```python
lattice_results = {}
for variant in ('perfect', 'jittered'):
    path = tpm.demo['synthetic'][f'pathological_{variant}_cube.pdb']
    lattice = tpm.get_topography(
        str(path), method='dfnd', connectivity_policy='shared_faces',
        probe_radius=puw.quantity(0.4, 'angstroms'),
    )
    (parent,) = [f for f in lattice.values() if f.dimensionality == 2]
    openings = lattice.get_feature_depth_profile(parent.feature_id)['openings']
    mouths = sum(o['mouth_id'] is not None for o in openings.values())
    lattice_results[variant] = (
        parent.feature_type, parent.shape_type, len(openings), mouths,
    )
    print(variant, lattice_results[variant])
```

Both parents have 49 physical openings. The regular lattice gives
`percolating`, `neutral` and zero registered mouths. The displaced
lattice gives `channel`, `concavity` and 49 registered mouths.
The [paired study](../benchlab/synthetic/pathological_jittered_cube/lattice_exposure.md)
locates each window. To establish a crossing, check that the same
connected interior reaches the selected parts of both sides. To locate
confinement, inspect where lateral escape is possible along the way.

## Can the probe leave sideways?

Choose a free point on the part of the route you want to inspect.
Supply the local direction of travel as the section normal. The
query tests four straight directions in that plane up to the first
crossing of the atomic-center hull. It uses the probe and the atomic
radii of the captured `shared_faces` result.

```{code-block} python
section_exits = topo.get_feature_section_exits(feature_id, [(position, tangent)])
station = section_exits['stations'][0]
for ray in station['rays']:
    if ray['status'] == 'clear':
        print(ray['hull_point_nm'], ray['opening_ids'])
```

The coordinates are in rational nm. A clear ray gives a concrete
route out through its listed patches. An `unresolved` station can
still reach the exterior by another direction or along a bent path.
Use a wall or connected-section check when you need evidence of
confinement over an entire interval.

If you already selected the two ends of a route, pass their free
patch IDs as `terminal_sides=(side_a, side_b)`. A transverse direction
can reach one of these ends or a different opening. Two disjoint
terminal portions can even lie in the same opening. A crossing
touching patches with different roles reports `ambiguous`.
[Compare the tube, groove and lattices in BenchLab](../benchlab/synthetic/local_exits_and_walls.md#read-straight-exits-from-topography).

## Can the probe reach an opening by turning?

Use a connected section when a straight ray misses a possible exit.
Keep the same station and normal. The probe can follow any continuous
free path in the plane.

```{code-block} python
connected = topo.get_feature_section_access(feature_id, position, tangent)
selected = connected['pieces'][connected['selected_piece_id']]
print(connected['status'], list(selected['openings']))
```

Supply `slab_limits=(lower_position, upper_position)` to give the probe
room to move out of the plane. The two points, with length units, set
the positions of parallel caps along the normal. Both caps must
straddle the station. `caps_reached` records which cap planes the
selected piece touches, and `openings` records reachable openings of
the original hull with representative witnesses.

If the selected piece has `no_hull_access`, a probe at the station
would have to leave the specified window before reaching the original
hull. The answer depends on the slab width. In the complete lattice,
four pieces remain separate when the probe just touches a wall between
them. A wider slab joins the pieces and reaches original openings.
[Compare the connected controls in BenchLab](../benchlab/synthetic/local_exits_and_walls.md#allow-a-turn-within-the-section).

## What forms the wall of a passage segment?

For a slab with explicit caps, add `include_boundary=True` to inspect
the connected piece containing the station. The `wall` record gives the
curved surface that bounds the probe center and the corresponding
limiting contact area on each source atom. Both areas are in nm².

```{code-block} python
result = topo.get_feature_section_access(
    feature_id, position, tangent, slab_limits=limits, include_boundary=True,
)
boundary = result['boundary']
print(boundary['wall']['wall']['interval'])
print(list(boundary['dry_banks']))
```

The `shores` are clipped mesh polygons between dry tetrahedra and wet
tetrahedra occupied by the selected piece. Their areas describe that
structural contact. An atom can contribute curved wall within a wet
tetrahedron and can belong to several incident banks. The limiting
contact area stays associated with the atom. [Compare the wall and
dry support in BenchLab](../benchlab/synthetic/local_exits_and_walls.md#identify-the-wall-and-dry-banks).

## Compare access along a route

Given a polyline of probe-center positions with length units, read how
far the probe can travel toward the hull within different stretches.
The query checks the entire route against the captured geometry. Each
`(segment_index, lower_fraction, upper_fraction)` selects a stretch of
one straight segment and fixes two transverse caps. Fractions run from
0 to 1 and the first segment has index 0. Omit `intervals` to use one
slab per segment.

In the complete cubic lattice at a 1.875 Å probe radius, a straight lane
from $x=-5$ to $x=5$ Å at $y=z=2.5$ Å joins two hull openings. These three
nested intervals sample the middle of that lane.

```{code-block} python
from fractions import Fraction
from topomt import pyunitwizard as puw

route = puw.quantity([[-5, 2.5, 2.5], [5, 2.5, 2.5]], 'angstroms')
half_widths = [Fraction(i, 32) for i in (5, 6, 7)]
mid = Fraction(1, 2)
profile = topo.get_feature_route_access(
    feature_id, route,
    intervals=[(0, mid - h, mid + h) for h in half_widths],
    include_boundary=True,
)
print(profile['endpoint_opening_ids'])
for interval in profile['intervals']:
    print(interval['segment_fraction'], interval['status'], len(interval['openings']))
print(profile['length_intervals']['no_hull_access'])
```

The two smaller windows isolate the lane. The larger window joins it to
16 original hull openings. Each `openings` record describes the local
window. `endpoint_opening_ids` describes where the complete route starts
and ends, and `caps_reached` records contacts with virtual cutting planes.

The length summary merges overlaps within each outcome. An overlapping
stretch can contribute to both outcomes if two window sizes give
different answers. A leg lying on the hull lacks an interior midpoint,
so its sampled length is counted as `unresolved`. Read any optional wall
and bank areas on their own intervals, where the sampled surfaces can
overlap.
[Compare the four route controls in BenchLab](../benchlab/synthetic/local_exits_and_walls.md#compare-windows-along-one-route).

(register-a-projected-interface)=
## Register a projected interface

Declare the two molecular participants on the captured frame. Then
evaluate their projected support with a supplied normal
and an inclusive limit on perpendicular separation. The operation
works with two parallel convex footprints on a strict DFND capture.
The first example uses two four-site rectangles.

Download the [planar interface fixture](../benchlab/synthetic/planar_interface_patch/index.md)
as `input.pdb`. On frame 1 the two projected rectangles overlap.

```{code-block} python
import topomt as tpm
from topomt import pyunitwizard as puw

topo = tpm.get_topography(
    'input.pdb',
    method='dfnd',
    selection='chain_id != "X"',
    structure_indices=1,
    probe_radius=puw.quantity(15, 'angstroms'),
    connectivity_policy='shared_faces',
    dry_adjacency='positive_area',
    backend='python',
    workers=1,
    min_size=0,
)
association = topo.declare_interface('chain_id == "A"', 'chain_id == "B"')
maximum_gap = puw.quantity(3.75, 'angstroms')
assessment = topo.evaluate_projected_interface(
    association, axis='x', maximum_gap=maximum_gap
)
if assessment.status == 'measured':
    interface_id = topo.register_projected_interface(
        association, axis='x', maximum_gap=maximum_gap
    )
    interface = topo[interface_id]
    support = topo.get_feature_spatial_support(interface_id)
    patch = topo.get_feature_interface_patch(interface_id)
    print(patch.area_nm2)
```

The example prints the exact projected area `1/8` nm². The patch
keeps its participant declaration, polygon and dry carrier pieces.
An edge or point has zero area. Empty overlap, an excessive gap or
unsupported geometry has its own status. You can still read the
declaration with `get_interface_association(association)`. Remove
the registered patch before removing its association.

### Supply an oblique normal

Use `normal` to supply the direction as a vector in the captured
coordinate frame. On the [oblique BenchLab capture](../benchlab/synthetic/planar_interface_patch/oblique_support.md),
`oblique_topo` contains the transformed participants in frame 1.

```{code-block} python
from topomt import pyunitwizard as puw

association = oblique_topo.declare_interface('chain_id == "A"', 'chain_id == "B"')
feature_id = oblique_topo.register_projected_interface(
    association, normal=(1, 1, 0), maximum_gap=puw.quantity(0.5625, 'nm')
)
patch = oblique_topo.get_feature_interface_patch(feature_id)
print(patch.area_squared_nm4, patch.gap_squared_nm2)  # 1/32 9/32
```

The area is $\sqrt{2}/8$ nm². The squared measurements are exact
fractions. When a length or area is irrational, its ordinary field
contains a floating-point approximation. Changing the sign or scale of
the supplied normal preserves the registration. The captured planes
must both be perpendicular to that normal.

(register-a-local-polygonal-interface)=
### Register a local polygonal interface

Each participant footprint is the convex hull of its coplanar atom
centers. The registered overlap must lie on dry carriers even if the
capture contains wet regions elsewhere. In the
[local BenchLab fixture](../benchlab/synthetic/local_polygonal_interface/index.md),
two triangular participants form a patch of `9/128` nm². Download
its `input.pdb` and retain all three chains in the query.

```{code-block} python
import topomt as tpm
from topomt import pyunitwizard as puw

topo = tpm.get_topography(
    'input.pdb',
    method='dfnd',
    probe_radius=puw.quantity(0.5, 'nm'),
    connectivity_policy='shared_faces',
    dry_adjacency='positive_area',
    backend='python',
    workers=1,
)
association = topo.declare_interface('chain_id == "A"', 'chain_id == "B"')
feature_id = topo.register_projected_interface(
    association, axis='x', maximum_gap=puw.quantity(0.25, 'nm')
)
realization = topo.get_interface_realization(feature_id)
print(realization.kind, realization.patch.area_nm2)  # realizes 9/128
```

The relation is directed from the registered interface to its captured
participant association. Read all the realizations of an association
with `get_interface_realizations(association)`. Tetrahedra supporting
the patch may contain atoms outside the declared participants.
If any tetrahedron meets the patch in positive area and has a wet
region, evaluation returns `wet_carrier` and retains the projected
polygon and the offending carrier IDs.

(register-an-explicit-union-of-footprints)=
### Register an explicit union of footprints

Supply subfootprint selections when one participant has several
known parts. Each subfootprint is the convex hull of its own
coplanar centers. The selections partition the declared atoms of
both participants. Read the union through `polygons_nm`, which
retains each positive-area piece.

Download `footprint_gap.pdb` from the
[gap control](../benchlab/synthetic/local_polygonal_interface/footprint_gap.md).

```{code-block} python
import topomt as tpm
from topomt import pyunitwizard as puw

topo = tpm.get_topography(
    'footprint_gap.pdb',
    method='dfnd',
    probe_radius=puw.quantity(1.5, 'nm'),
    connectivity_policy='shared_faces',
    dry_adjacency='positive_area',
    backend='python',
    workers=1,
)
association = topo.declare_interface('chain_id != "B"', 'chain_id == "B"')
feature_id = topo.register_projected_interface(
    association,
    axis='x',
    maximum_gap=puw.quantity(0.25, 'nm'),
    subfootprints=('chain_id == "A"', 'chain_id == "C"', 'chain_id == "B"'),
)
patch = topo.get_interface_realization(feature_id).patch
print(len(patch.polygons_nm), patch.area_nm2)  # 2 1/4
```

The projected union omits the middle gap. Parts with overlapping interiors
contribute their common area once. The returned polygons are a
decomposition of the measured union. Touching polygons can belong
to the same connected extent. If a union has several pieces,
`polygon_nm` is empty and `polygons_nm` carries the geometry.
All its positive-area carriers must qualify together in one dry bank.

(read-the-topology-of-a-projected-footprint)=
### Read the topology of a projected footprint

On the [ring control](../benchlab/synthetic/local_polygonal_interface/footprint_topology.md),
the footprint formed by the four supplied strips has one bounded
hole. Here `ring_patch` is the assessment of that projected union.

```{code-block} python
topology = ring_patch.get_footprint_topology()
print(len(topology.closed_components), len(topology.area_components), topology.hole_count)
# 1 1 1
```

The component members are indices in `ring_patch.polygons_nm`.
Closed components include a connection at a single point.
Area components require a shared segment of positive length.
The hole count measures the bounded complement in the projected
plane. Probe accessibility has its own DFND geometry and result.

(locate-individual-holes-in-a-footprint)=
### Locate individual holes in a footprint

On the [two-hole BenchLab control](../benchlab/synthetic/local_polygonal_interface/footprint_topology.md#recover-individual-boundaries-and-islands),
`two_hole_patch` is the assessment with a strip across the ring
and an island in the left opening.

```{code-block} python
boundaries = two_hole_patch.get_footprint_boundaries()
holes = sorted(boundaries.holes, key=lambda hole: hole.area_nm2)
print([str(hole.area_nm2) for hole in holes])  # ['11/128', '3/32']
print([len(hole.islands_nm) for hole in holes])  # [1, 0]
```

Each hole records its boundary walk and any island walks.
The exact squared area accounts for the islands. Walks close
implicitly, and a point contact can repeat a vertex.

(register-a-dry-relief)=
## Register a dry relief

In the [folded-roof control](../benchlab/synthetic/dry_cap_and_buried_core/competing_relief.md),
two selected atoms rise above the center hull of the remaining atoms.
On the strict dry capture `topo` of that control, the positive
`z` direction identifies the exposed side. Register their common
relief and keep the two individual hypotheses with it.

```{code-block} python
feature_id = topo.register_dry_relief(
    [14, 15], axis='z', hypotheses=([14], [15])
)
relief = topo.get_feature_dry_relief(feature_id)
support = topo.get_feature_spatial_support(feature_id)
print(relief.volume_nm3, relief.partition.status)  # 5/6 unresolved
```

The returned `Protrusion` has an exact three-dimensional support.
Its volume is the difference between the two atom-center hulls.
Each clipped piece retains its original dry tetrahedron and source
atoms. The volume measures relief on the atom-center envelope.
The hypotheses
overlap by `1/54` nm³ and leave `14/27` nm³ unassigned. They stay
with the group assessment as alternative measurements.

Use `evaluate_dry_relief` to inspect a supplied group before adding
it to the registry. Every tetrahedron contributing positive volume
must belong to the same dry bank under positive-area adjacency.
Other parts of the capture can contain wet regions. The
[dry cap beside wet cells](../benchlab/synthetic/dry_cap_and_buried_core/local_dry_relief.md)
also shows the `wet_carrier` outcome when one of the contributing
tetrahedra has a wet region.

(discover-dry-reliefs)=
### Discover dry relief candidates

Use `discover_dry_reliefs` to propose raised groups in a direction.
On the [folded-roof BenchLab capture](../benchlab/synthetic/dry_cap_and_buried_core/directional_relief.md),
the positive `z` search finds the two tips as one candidate.

```{code-block} python
discovery = topo.discover_dry_reliefs(axis='z')
for candidate in discovery.candidates:
    print(candidate.atom_indices, candidate.status, candidate.volume_nm3)
```

The candidate `(14, 15)` has a measured volume of `5/6` nm³.
Its partition record retains both individual tip hypotheses and
their common and unassigned volumes. A flat roof produces no
candidates. A candidate with a wet carrier still appears with
its assessment status. Positive-volume intersections between
measured groups appear in `discovery.overlaps`. Use the
[registration step](#register-a-dry-relief) for the candidate
and hypotheses you want to retain.

(compare-qualified-relief-extents)=
### Compare qualified relief extents

Compare two measured candidate or registered assessments in
their saved coordinates. The [resampled roof](../benchlab/synthetic/dry_cap_and_buried_core/directional_relief.md#compare-qualified-extents-in-three-dimensions)
has a different mesh and the same qualified volume. Here
`original` and `resampled` are the measured assessments from
those two captures.

```{code-block} python
comparison = original.compare_extent(resampled)
print(comparison.intersection_nm3, comparison.symmetric_difference_nm3)
# 2/3 0
```

For two independent captures, use results in the intended common
coordinate frame before comparing. The operation measures the
shared and nonshared volumes directly. An alignment or a correspondence
between atoms and tetrahedra is a separate operation.

(follow-relief-candidates-across-directions)=
### Follow relief candidates across directions

Use two discovery reports from the same captured query.
The [asymmetric roof control](../benchlab/synthetic/dry_cap_and_buried_core/directional_relief.md#follow-several-relief-candidates-across-views)
supplies `along_z` and `along_x`. It yields two measured caps
in the first view and one in the second.

```{code-block} python
comparison = along_z.compare_candidates(along_x)
for link in comparison.links:
    print(link.first_index, link.second_index, link.extents.intersection_nm3)
print(comparison.first_without_overlap)
# 1 0 1/12
# (0,)
```

The indices address the candidates of the two supplied reports.
The groups retain every measured positive-volume connection, including
cases in which one candidate intersects several alternatives.
A candidate without qualified support has its own index list. Use
`compare_extent` for a pair of qualified extents from aligned
but independently captured inputs.

## What makes this observation reproducible?

The tube example uses the frozen [42-atom PDB](../benchlab/synthetic/thin_tube_r35/index.md), all atoms in frame 0, with MolSysMT van der Waals radii and a 1.4 Å probe. The shared-face query follows connected probe-center space across adjacent cells. At 1.7 Å this tube has four enclosed regions and the end-to-end passage has closed. A feature ID refers to one result. Comparing two probes requires relating findings through their support.

The [six-carbon example](../benchlab/synthetic/separated_gates/index.md) shows why two open faces can lead to disconnected parts of the same cell. See {ref}`how the shared-face test works <shared-face-dfn>` to investigate the geometry, or [look up the public operations](../../api/users/api_users.rst) to work with other results.
