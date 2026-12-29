# A map of topographic features

A pocket is a depression in a surface. A mouth marks an opening on its boundary. Both can have an identity, a location and measured properties. A `Topography` registers these findings as **topographic features**. Two questions help you read the map. *What kind of feature is this?* And *which other features belong to this particular structure?*

(canonical-taxonomy)=
## What kind of feature is this?

`feature_type` gives a scientific name, `shape_type` a shape family and `dimensionality` its catalogue dimension. These dimensions describe the role a feature plays in the map. In the 2D families, concave, convex and mixed describe regional relief. They do not require every point of a surface to have the same curvature. A channel can have a three-dimensional probe-accessible volume and a one-dimensional path even though its catalogue entry is a 2D concavity. A mouth can be located by atoms and supported by faces with measurable area even though its catalogue role is a 1D boundary.

To check how much of a reference a feature covers, choose the relevant
volume, surface, path or site set. [Comparing feature extents](feature_extent.md)

| Catalogue dimension | Shape family | How to read it | Current examples and availability |
| --- | --- | --- | --- |
| 2D region | `concavity` | The surface recedes around empty space. | `Void`, `Pocket`, `Channel`, `OpenConcavity`, `Groove`, `Cleft` and `BranchedChannel` are registered. A certified `Chamber` can be registered within a supported DFND channel. |
| 2D region | `convexity` | The surface projects outward. | [Discover directional relief candidates](reading_topography.md#discover-dry-relief-candidates) or register a `Protrusion` explicitly for a qualified dry relief. |
| 2D region | `mixed` | A localized region combines shape characters. | Register an `Interface` with a typed participant relation and read the [connectivity and boundaries of its footprint](reading_topography.md#read-the-topology-of-a-projected-footprint). |
| 2D region | `neutral` | The method gives the region a positive classification outside the three shape descriptions above. | DFND reports `Percolating` for a resident region with zero native wall faces. Its physical openings can be inspected separately. |
| 1D boundary or line | `boundary` | An opening, rim or line can delimit or trace a regional feature. | `Mouth` is available. A `ridge` names the line of a crest. Its vocabulary entry does not provide a ridge detector. |
| 0D point | `point` | A distinguished location on a feature. | Pit, apex and saddle point are vocabulary for landmarks. The native method has no general public detector for these landmarks. |

### Can a groove be a feature in its own right?

Yes. DFND's local-capacity query can identify an open depression as a
`Groove` using elongation or a `Cleft` using depth. The thresholds are
provisional. The finding has one regional name and needs no enclosing
`Pocket`.

The query matters. In the [surface groove](../benchlab/synthetic/surface_groove/index.md),
the strict shared-face query returns a `Pocket` with one `Mouth` at
1.4 Å. Here the name describes how the region connects to the exterior.
The probe can leave vertically from the middle of the groove.

Now consider a groove leading into a deeper recess. A long, shallow
stretch can describe part of the approach. To count it as a second
feature, look for its own ID, its spatial extent and its relation to
the larger finding. In the [stepped example](../benchlab/synthetic/wet_morphology_controls/parent_shape_observations.md)
two stretches have different shapes along a single opening. The strict
result still has one regional feature. DFND currently leaves these
stretches without separate `Groove` or `Cleft` IDs.

Read the [classification rules](../dfnd/classification.md) when
comparing methods. In a [saved CASTp result](interpreting_results.md),
more than two mouths can give a `BranchedChannel` under the reader's
count-based convention. That label alone does not locate a branch point.

The [DFND bank view](../dfnd/dry_topography.md) describes cells that
exclude the probe center. Changing how neighboring cells are grouped can
change the number of banks while the same passage stays open. A bank
alone establishes neither a protrusion nor the lining atoms of a pocket.

## Which atoms form the wall?

DFND records the atoms at the vertices of a finding's supporting
tetrahedra. Only some of those atoms may line the wall. In
[separated gates](../benchlab/synthetic/separated_gates/index.md), the two
pockets at 1.4 Å have the same six supporting atoms. Only four atoms
per pocket contribute a positive contact area, with two in common.
An atom outside a wet tetrahedron can also limit the probe.
The native `accessible_atom_indices` lists candidates. Measuring
contact from a particular pocket requires a separate geometric check.
See [where the probe body can reach](../dfnd/measurements.md).

## Can a passage also confine a probe?

Yes. A probe can cross a tube from end to end while the walls restrict
sideways motion. Ask three questions about the same finding.

| Question | Where to look |
| --- | --- |
| What did the method register? | A regional topographic feature such as `Channel` or `Percolating`, with its own identity and any registered children. |
| Which sides communicate? | The connected space available to the chosen probe. The entry and exit can even be parts of one opening. |
| Where does the passage narrow or open to the side? | Measurements along a specified route. [Check straight exits](reading_topography.md#can-the-probe-leave-sideways) or [let the probe turn within the section](reading_topography.md#can-the-probe-reach-an-opening-by-turning). A different route through the same feature can give a different profile. |

The name `Percolating` records a DFND classification rule. In the
[lattice example](reading_topography.md#can-the-probe-cross-a-lattice),
the name stays the same when a lateral barrier appears. Crossing and
local confinement describe the feature without adding children to it.

(uml-diagram)=
## Which features are related in this structure?

The [tube result](reading_topography.md) is small enough to draw from the registered IDs.

```text
CHA-1  Channel
├── MOU-1  Mouth at one end
└── MOU-2  Mouth at the other end
```

Here each branch means “is an opening of this channel”. It does not mean “is a kind of channel”.

One channel can offer several routes. In the [helix](../benchlab/synthetic/helical_tube/routes.md)
a shortcut and a wider passage connect the same mouths. Each describes
a way through that channel. A [void](../benchlab/synthetic/toroidal_void/circuit.md)
can even contain a closed circuit without any mouths. These are BenchLab
measurements on a feature. The routes have no separate public feature IDs.

| Observation | What it means in a result | How to inspect it |
| --- | --- | --- |
| A particular mouth is an opening of a particular channel. | Two identifiable findings are linked. Both mouths can share the same parent. | For the [tube](reading_topography.md), follow `children_of(channel.feature_id)`, then `parents_of(mouth.feature_id)`. |
| A certified chamber is part of a channel. | Each chamber has its own clipped support. A terminal chamber retains one original mouth and a portal. An interior chamber has two portals. | [Register the chambers](reading_topography.md#register-every-room-in-a-chain) and inspect `get_part_of_relations`. |
| Which passages belong to this feature? | Neighbors can share a face while using different parts of it. | [Trace two pockets](reading_topography.md#can-two-pockets-share-a-face) with `get_feature_face_contacts` on a shared-face DFND result. |
| What bounds the piece of a passage near a station? | The curved wall has original source atoms. Positive-area mesh shores give its structural dry neighbors. | [Measure the selected slab](reading_topography.md#what-forms-the-wall-of-a-passage-segment) with `include_boundary=True`. |
| Where can a probe leave a supplied route? | Original openings reachable inside each transverse window, with length bounds and optional walls and dry banks. | [Compare windows along the route](reading_topography.md#compare-access-along-a-route). |
| How much of the boundary is open? | A physical opening can span several faces and can exist without a registered mouth. | [Measure the openings](reading_topography.md#how-much-of-the-boundary-is-open) with `get_feature_opening_areas`. |
| Which atoms form the wall? | Two pockets with the same supporting atoms can face different atomic surfaces. | [Inspect their wall patches](reading_topography.md#which-atoms-form-each-pocket-wall) with `get_feature_wall_areas`. |
| Which atoms present most of that surface? | An atom count, a fraction of the probe-center wall and a fraction of contact area on the atoms can differ. | [Group measured patches by supplied labels](reading_topography.md#what-fraction-of-the-wall-do-these-atoms-present) with `get_feature_wall_profile`. |
| Do they form a continuous patch? | Equal areas can cover one patch or several. | [Compare ring selections](reading_topography.md#do-the-atoms-form-one-patch) with `get_feature_wall_patches`. |
| How does an aligned pose fit? | Contacts use an explicit cutoff. Occupancy uses the union of the pose balls and the empty space in the parent's resident tetrahedra. | [Inspect a pose](reading_topography.md#what-does-a-separate-pose-occupy) with `evaluate_feature_pose`. |
| Which chamber does a pose occupy? | The registered cut divides both the occupied and the empty volume. Each chamber has its own denominator. | [Move a sphere through the throat](reading_topography.md#how-does-a-pose-divide-between-chambers) with `get_feature_pose_evaluator`. |
| Which atoms line a registered chamber? | The two chambers of a channel can share a carrier and touch different patches on the same atom. | [Read the three atom roles by chamber ID](reading_topography.md#which-atoms-line-each-chamber) and the cut recorded in `part_of`. |
| Which atoms can the probe touch? | Even a single point or a curve can constrain the probe. An atom outside the supporting tetrahedra can contribute. | [Locate a possible contact](reading_topography.md#which-atoms-can-the-probe-touch) with `get_feature_atom_contacts`. |
| Where can the probe protrude? | Its body may cross a wet–dry face while its center stays on the wet side. | [Test local reach](reading_topography.md#can-the-probe-reach-beyond-a-blocked-face) with `get_feature_local_beaches`. |
| Which dry bank does the probe reach across this shore? | A saved relation identifies the incident wet region, dry bank and a certified disk on their common polygon. | [Save a local contact](reading_topography.md#save-a-local-wet-wall-contact) with `register_wet_wall_contact` and read it with `get_wet_wall_contacts`. |
| Can the same feature reach farther? | A center in another tetrahedron can reach an additional polygon or cover some of the same surface. | [Compare placements](reading_topography.md#what-changes-if-the-center-moves-through-the-whole-pocket) with `get_feature_shore_reach`. |
| How much of a shore is covered? | Count a shared patch once in the union. | [Measure one polygon](reading_topography.md#how-much-surface-does-the-probe-cover) with `get_feature_shore_areas`. |
| How much shore area would a local calculation miss? | A remote placement can reach farther on the same polygon. | [Measure the whole feature](reading_topography.md#how-much-surface-would-a-local-calculation-miss) with `get_feature_shore_coverage`. |
| How much of a dry cell can the ball reach? | The probe body can enter even where its center cannot. | [Measure one dry tetrahedron](reading_topography.md#how-far-does-the-probe-enter-a-dry-cell) with `get_feature_dry_sweep`. |
| How much of the dry mesh can the probe reach? | Include dry cells without a shared face. | [Read the past-beach volume](reading_topography.md#how-much-would-we-miss-by-looking-only-at-neighboring-cells) with `get_feature_past_beach_volume`. |
| Can probes in different pockets cover the same space? | The body can reach across a barrier to the center. | [Compare their sweeps](reading_topography.md#can-two-disconnected-pockets-reach-the-same-place) with `get_swept_volume`. |
| Which pockets reach a supplied pose? | A point can be reached by one, several or none of the selected features. | [Inspect exclusive and shared volumes](reading_topography.md#which-pocket-reaches-each-part-of-a-pose) with `evaluate_pose_reach`. |
| Where can the center of this probe fit? | One tetrahedron can contribute separate volumes to different features. | [Measure each pocket](reading_topography.md#how-much-space-belongs-to-each-pocket) with `get_feature_center_volume` on a shared-face DFND result. |
| Which region or opening does a finding describe? | A spatial reference identifies the support at its original frame and probe. | [Read the support](reading_topography.md#identify-the-space-a-finding-describes) with `get_feature_spatial_support`. |
| Can a probe travel between these two sides? | One opening can include both sides. Two openings can lead to separate spaces. | [Test the two end rings](reading_topography.md#can-the-probe-cross-the-tube-without-going-outside) with `get_boundary_passage` on a shared-face DFND result. |
| Could the probe reach the same point by another route? | Several routes can belong to one feature. | [Block crossings between two fixed positions](reading_topography.md#can-the-probe-go-around-a-blockage) with `get_point_passage` on a shared-face DFND result. |
| Can a larger probe still escape from here? | A probe can lose access while the center still fits. Its enclosing feature can change. | [Follow the tube midpoint](reading_topography.md#does-a-larger-probe-still-have-a-way-out) with `get_probe_access_profile` on a shared-face DFND result. |
| How much space communicates with the exterior? | Several exits can lead into the same space. Reporting filters can hide a whole pocket. | [Read the volume balance](reading_topography.md#how-much-space-can-the-probe-reach-from-outside) with `get_center_volume_balance()`. |
| Can the probe sit at the mean position? | The centroid can lie in an obstacle. | [Check its location](reading_topography.md#can-i-place-the-probe-at-the-centroid) with `include_centroid=True` and keep the separate free position. |
| How many crossings separate each region from the nearest exit? | A depth profile belongs to the parent. Physical openings can exist without a registered mouth. | [Inspect a pocket and two voids](reading_topography.md#how-deep-is-a-pocket-and-what-if-there-is-no-exit) with `get_feature_depth_profile` on a shared-face DFND result. |
| How far away is each mouth, and which one will a walker use first? | Two descriptors on the interior regions of one channel at a fixed probe radius. They can be measured for a bent or branched passage. | The [worked example](reading_topography.md#which-exit-can-a-walker-reach-from-here) uses `get_channel_mouth_profile` on the strict DFND result. |
| Two lobes communicate through a narrow throat. | The [dumbbell study](../benchlab/synthetic/dumbbell/index.md) localizes chamber anchors and tests communication. The native chamber and throat candidates remain provisional. | Inspect the provisional entries on the public parent's `.motifs` and their native records. These candidates have no child IDs in the public map. |
| A straight passage narrows between two openings. | The [two-chamber tube](../benchlab/synthetic/two_chamber_tube/motif_extent_audit.md#read-the-axial-narrowing-from-the-parent) locates the same clearance minimum on two meshes. | Call [`get_feature_axial_throat`](reading_topography.md#where-does-a-straight-passage-narrow) on the parent to recover the position and extent along the tested chord. |
| A supplied route bends or has several limiting sites. | The [curved tube](../benchlab/synthetic/curved_tube_120/throat_refinement.md) has different sampled minima for area and clearance. | Call [`get_feature_route_clearance`](reading_topography.md#measure-clearance-along-a-route) for the radius bounds and limiting positions along the specified polyline. |
| Which atoms limit expansion on the way through? | The limiting atoms can change several times along a straight path. | Measure [`get_feature_route_profile`](reading_topography.md#which-atoms-limit-the-journey) once, then group the length by atom labels or captured hydrophobic sites. |
| Three or four terminal arms could meet in different ways. | The [paired forks](../benchlab/synthetic/paired_channel_junctions/physical_parts.md) test the distinction between common graph incidence and spatial extent. | Call [`get_feature_junction_candidates`](reading_topography.md#inspect-candidate-junctions) to inspect the supported alternatives on the parent. |
| Several spatial cuts could delimit one three-arm junction. | Each cut must leave separate original arms and a connected center that meets all three. | Call [`evaluate_feature_junction`](reading_topography.md#do-these-cuts-delimit-a-junction) with a proposed center and cut triples on the parent. |
| A junction, connector or side arm can occupy part of a channel. | Physical cuts and original mouth incidence support a motif with its own extent on the parent. | Call [`get_feature_channel_motifs`](reading_topography.md#find-junctions-and-side-arms) to infer these supports from the captured channel. |
| A wet feature can have several local maxima of depth. | The fixed-probe graph gives their plateaus and the joining passes, with support tied to the captured mesh. | Call [`get_feature_depth_motifs`](reading_topography.md#find-depth-cores-and-saddles) to inspect the motifs and a chosen depth cut on the parent. |
| Larger probes can reveal separate lobes inside one wet feature. | A radius sweep tracks their sampled appearance and interior joins independently of exterior access. | Call [`get_feature_capacity_motifs`](reading_topography.md#follow-capacity-cores-as-the-probe-radius-changes) to inspect their spatial supports and radius bounds. |
| Two surface depressions can meet through one or more wall passes. | The exposed wall height and continuous wall support determine the joining level. | Call [`get_feature_surface_passes`](reading_topography.md#does-the-saddle-lie-on-a-continuous-wall) on a supported wall and inspect its passes and the independent interior route. |
| A raised or overhanging wall can separate its basins at one level. | Passage can depend on height, and a route can change height inside a confined volume. | Call [`get_feature_layer_passage`](reading_topography.md#can-the-probe-pass-through-a-cut-in-a-noncoplanar-wall) with chosen basin points and optional separator planes. |
| A gap on a wall opens or closes at a particular height. | A limiting contact gives a position and source atoms. Nearby sections show which basins can reach the gap. | Call [`get_feature_wall_events`](reading_topography.md#where-does-a-gap-open-or-close-on-a-wall) with a window and named separators. |
| Chamber peaks and an interior throat can be localized on a certified tube axis. | The same physical limit can have different graph support on different meshes. | Call [`get_feature_axial_capacity`](reading_topography.md#locate-a-chamber-peak-and-the-throat-between-chambers) on a supported axial parent. |
| A chamber can have a measured extent within a channel. | A certified cut and the original mouth bound the connected support of each motif. Each side has its own spatial reference. | Use [`include_chambers=True`](reading_topography.md#measure-the-two-chambers-at-the-captured-probe) to recover both rooms and their portal. |
| Several chambers can lie in series. | Measure them on the Channel, then register the complete chain if you need individual IDs. | Use [`include_chamber_chain=True`](reading_topography.md#read-several-chambers-in-order) for volume contributions and shared areas. Use [chamber IDs](../benchlab/synthetic/two_chamber_tube/axial_chain.md#which-atoms-line-the-two-interior-chambers) for atom contacts. |
| A localized wall pass can join two basins. | The same two atoms limit the event and bound the connected gap, with positive wall area on the incident wet regions. | Call [`infer_feature_wall_separators`](reading_topography.md#find-the-wall-from-two-basin-tracks) with the basin tracks and look for wall-pass motifs on a resolved wall. |
| A proposed section could block a passage or leave a bypass. | The [paired side arms](../benchlab/synthetic/curved_tube_120/section_partition.md#blind-and-rejoining-arms) retain the other free patches of the same plane. | Call [`get_feature_section_partition`](reading_topography.md#does-a-physical-section-separate-the-passage) to inspect connected pieces, openings and optional clipped volumes. |
| Several cuts can support different chamber extents. | The common volume belongs to every admitted alternative. The disputed volume depends on the choice of windows. | Use [`evaluate_feature_chamber`](reading_topography.md#how-much-of-a-chamber-is-shared-by-several-cuts) on the captured Channel. |
| Several proposed sections can jointly delimit space within a passage. | The four selected windows of the [four-window chamber](../benchlab/synthetic/chamber_with_four_windows/joint_partition.md) jointly separate a central volume from the arms. | Call [`get_feature_joint_partition`](reading_topography.md#what-space-do-several-sections-delimit-together) on the original feature. The pieces and separating patches belong to this query. |
| An arm leaves a chamber and narrows farther along. | The chamber window marks the transition into the arm. A throat can occur at a different position. | The [worked example](../dfnd/hierarchy_and_paths.md#where-a-chamber-meets-an-arm) uses known internal windows. They have no public feature IDs. |
| A pocket is elongated, has a given area or has polar lining atoms. | A quantity or annotation describes a feature on a specified support. A spatially delimited polar patch would need its own supporting evidence. | Read the value, unit, definition and source where supplied. Chemical characterization is method- and input-dependent. |
| A groove leads to a mouth and then a channel. | Continuity alone does not establish three independently localized findings or their relations. | Inspect which entries, supports and links were actually reported. General typed relations such as `part_of` are a development goal. |

A shape family groups *kinds* of finding. Parent and child IDs connect *individual* findings. Neither shared atoms nor containment in a drawing creates that link. A pocket at the contact between two chains can still be a concavity. Describing the interface itself requires identifying the partners and locating their shared patch.

The [result guide](interpreting_results.md) explains why a physical opening can exist even when the catalogue returns no `Mouth` child. The [API reference](../../api/users/api_users.rst) lists the operations available on every map.
