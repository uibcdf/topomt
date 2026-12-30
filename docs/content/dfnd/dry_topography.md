# Dry banks, relief and solid-side structure

Looking only at empty regions loses information about what separates and lines
them. The bank view records complementary structure on the same mesh, supplying
incidence, exposure and depth from which richer relief descriptors can develop.

## Two different meanings of dry

A locally nonresident cell fails the residence threshold. The implemented bank
node set is instead

$$D_p=\{T:T\notin\text{finite transit nodes at }p\}.$$

With connectors enabled, a nonresident connector belongs to the transit graph
and is excluded from $D_p$. With resident-only transit, the complement agrees
with nonresidence under the same numerical policy.

These are discrete graph roles. A bank tetrahedron spans space between atom
centers; it is not literally a piece of atomic material. Likewise, a wet carrier
tetrahedron is not entirely solvent. Their complementary node sets do not prove
a physical partition into molecular solid and accessible liquid.

The [paired lattice measurements](../benchlab/synthetic/pathological_jittered_cube/dry_banks.md)
illustrate this distinction. At 0.4 Å the regular lattice has zero banks
and the displaced lattice has two. Each structure has a single connected
set of positions excluded by the expanded atomic spheres.

With `connectivity_policy='shared_faces'`, every full-dimensional tetrahedron
with zero accessible probe-center regions belongs to a dry bank. Even when a
short geometric test proves it dry, its mesh ID, four source atoms and shared
faces remain available. Exactly flat mesh rows retain their geometric adjacency
and carry no three-dimensional bank membership.

## Bank connectivity

A dry bank is a connected component of the dry graph. Even a single
dry node without a neighbor forms a component before size filtering.
For the strict `shared_faces` query, two fully dry tetrahedra with
the same triangular face have a link. Here the same face means the
same three source atoms.

Under the default `dry_adjacency='face'`, two bank nodes connect only when
**both owner incidences** of their shared face are nonpermeable. Incidence
states can differ under `block_suspect`; a mixed pair therefore supplies neither
a wet edge nor a face-adjacent dry edge. The dry edge set is not the logical
complement of the wet edge set. Alternative edge/vertex adjacency groups nodes through shared
atom pairs or individual atoms and does not apply that face-permeability filter.
Those alternatives answer different grouping questions. The
[neighbor selectors](network_and_decomposition.md#advanced-inspection-residence-and-component-side-neighbors)
also distinguish residence-state filtering from actual wet-carrier/bank membership;
nonresident connectors belong to the former nonresident set and the latter wet set.

## When the diagonals differ

The [groove experiment](../benchlab/synthetic/surface_groove/passage_banks.md)
shows why the choice matters. The same 675 dry nodes form nine
components by face and one by edge at 1.4 Å. Opposite sides of a
planar interface can use different diagonals. Their triangles then
overlap in area even though their atom triples differ. Counting
these overlaps connects all nine components in this example.

With `connectivity_policy='shared_faces'`, select
`dry_adjacency='positive_area'` to include every common polygon of
positive area. DFND compares opposite solid faces on the same plane.
It checks that the polygons cover each interior face once. A line or
a point alone contributes no link. A flat mesh row can sit between
two sets of solid faces or along the hull. This option follows the
actual solid neighbors and the geometric hull in both cases.

A **shore** is a polygon shared by a wet and a dry cell. The center
cannot pass through it. A strictly free point in its interior would have
a small free neighborhood on both sides, including inside the dry cell.
The body can still [extend across the polygon](measurements.md#when-the-body-crosses-a-blocked-face).
The [groove example](../user/reading_topography.md#can-the-probe-reach-beyond-a-blocked-face)
shows why one shore may need more than one local reach test.
The [whole component](measurements.md#reach-from-other-tetrahedra)
can reach additional shores from other wet tetrahedra.
One triangle may border wet and dry neighbors on different pieces.

### Read the face contacts

Use `topography.dfnd.get_face_contacts()` for a complete inventory
after a `shared_faces` query. For [one feature](../user/reading_topography.md#can-two-pockets-share-a-face),
use `topography.get_feature_face_contacts(feature_id)`. This view
includes every piece incident on its carriers and the cells on both
sides. Its top-level `region_ids` identify the selected parent.

* `cells` gives the four source atoms, wet or dry state and all local
  regions in each solid tetrahedron. Count the distinct original
  `permeable_face_ids` to read `face_class`. Zero gives `sealed`, one
  to three give `coast` and four give `open`. A wet cell can be sealed.
* `pieces` gives each positive-area polygon once. Each entry in `sides`
  identifies a tetrahedron, its local face index, mesh face ID and
  three source atoms. A single side means the polygon lies on the hull.
  The five kinds are `wet_wet`, `shore`, `dry_dry`, `wet_hull` and `dry_hull`.
* `n_passages` counts all connected free patches on the polygon.
  The parent view restricts `passages` to that parent's crossings.
  Region IDs follow side order. An ordinary crossing has one patch ID.
  A crossing between different triangles has a `seam_id` and two
  patch IDs in side order. A hull passage has an `opening_id`.
  The parent view also gives the `mouth_id` when registered.
* `polygon_nm` gives structural vertices. Each `witness_nm` is one
  admissible center on a passage. Coordinates are rational strings
  in nm. For `blocked_support='whole'` the center cannot cross
  anywhere on the piece. For `'complement'` the blocked set is the
  polygon minus **all** free passages, across owners. The set is
  specified implicitly. Its area remains unmeasured.

Keep the `mesh_key` and `result_key` with these local IDs. The mesh
key includes the atom-indexed substrate and ordered tetrahedra.
The result key includes the probe and dry policy. Both readers rebuild
the subdivision on demand and reuse the captured crossing records.
For many owners, read the complete inventory once. Changing dry
grouping leaves the geometry of these contacts unchanged.

### Read the two depths

Here a large probe makes every solid cell dry. We can still ask how
far each cell lies from the hull. The second distance has no starting
cell because the system has no wet neighbor at this radius.

```python
import topomt as tpm
from topomt import pyunitwizard as puw

path = tpm.systems['parallel_passages']['parallel_passages.pdb']
topography = tpm.get_topography(
    str(path), method='dfnd', probe_radius=puw.quantity(3.0, 'angstroms'),
    connectivity_policy='shared_faces', dry_adjacency='positive_area',
)
banks = topography.dfnd.dfn.components
bank, = banks.dry
assert len(bank.node_indices) == 28
assert min(bank.hull_depth_by_tetrahedron.values()) == 0
assert all(d is None for d in bank.wet_depth_by_tetrahedron.values())
assert len(banks.interfaces) == 24
```

Both depths count dry edges from the nearest incident dry cell, which
has depth zero. The wet depth starts at shores. The hull depth starts
at exposed dry faces. `None` in either map means that source is
unreachable. The maps themselves are `None` for the older policies.
The combined `face_depth_by_tetrahedron` in the bank's `raw_record`
uses the nearer available source.

For this policy inspect `bank.raw_record['dry_edges']` for dry links and
`banks.interfaces` for shores and blocked hull pieces.
`graph.neighbors` retains the original mesh adjacency. A subdivided
contact carries both original face IDs and rational `polygon_nm` vertices.
`area_squared_nm4` stores the exact square of the polygon area as a
rational string. Take the square root before adding areas. Wet
`target_region_ids` give candidates for testing body reach.

The same fixed structure can have different valid triangulations, with
different sets of fully dry cells. Intersecting mismatched triangles
recovers contacts for the selected mesh. Compare physical space on
fixed supports when comparing different meshes.

When two captures have the same tetrahedral supports and source atom map,
match a shared-face contact by the pair of cell atom quadruplets and the
common face's atom triple. Treat the two cells as an unordered pair. In a
saved capture the native rows retain their order and local indices. For a
comparison between captures use the atom-defined contact and its geometry.

## Interpreting a bank

Connected bank components retain atom-defined tetrahedral support. Their
interfaces record hull exposure and contacts with resident/transit cells or
other banks. Unweighted face-depth propagation measures distance from selected
boundary nodes into the bank graph; it is not a physical burial distance.
A wet component without exterior-link roots retains zero depth by compatibility
convention. It has no measured exterior-distance reference at that value.

## What is implemented

Native records include bank components, interface faces, boundary/exposed shells,
lining-related supports and depth/core candidates. Wet and dry typed components
can inspect complementary lining relationships.

For `shared_faces` the registry leaves the older lining dictionaries
unpopulated because a carrier can contain multiple local regions.
An empty dictionary in that mode gives no contact count. To identify
atoms contributing positive area from a particular wet region, use
the [wall measurement](measurements.md#curved-walls-and-atomic-contact).
An atom in an adjacent dry cell can contribute a patch. It can also
touch the probe at just one point. Use [limiting contacts by atom](measurements.md#limiting-contacts-by-atom)
to recover both cases and locate the contact on that atom. The paired
lattice study reconstructs the neighboring faces separately on four
queries that each have a single wet parent.

A single bank can carry several lobes, ridges, rims and buried regions. Its
connected-component count therefore cannot be used as a protrusion count.

For a strict result, inspect `topography.dfnd.dfn.components.dry`. Each bank's
`node_indices` identifies its tetrahedra and `tetrahedron_support` records their
atom quadruplets. The bank's `raw_record['dry_edges']` gives the shared faces
linking dry cells. Use the recorded hull exposure and face depth to distinguish
the outer layer from the core before measuring outward relief.

## From bank support to relief

A reproducible relief operator needs more than a bank label:

| Intended entity | Additional definition required |
| --- | --- |
| Convex patch or protrusion | A surface support, reference neighborhood/envelope, outward prominence and a base/boundary. |
| Ridge or apex | A ridge/maximum criterion, localized support and scale/stability policy. |
| Rim | Boundary extraction and ordering around a declared contact, distinct from the aperture itself. |
| Buried core | A stated depth/material criterion; an interior region is not outward convexity. |
| Solid septum | A localized bank separating specified regions, with both side roles. |

For a supplied raised group, measure the connected
difference between the full center hull and the hull of the remaining sites.
The [dry relief registration](../user/reading_topography.md#register-a-dry-relief)
qualifies this volume on the original dry tetrahedra before exposing it as
a `Protrusion`. Each contributing tetrahedron must belong to the
same dry bank. Surrounding wet tetrahedra can share shores with
those carriers. The [directional candidate search](../user/reading_topography.md#discover-dry-relief-candidates)
uses upward hull faces and a retained rim to propose raised groups for
the same qualification. A candidate describes relief in a supplied
direction. A direction-independent surface segmentation and
automatic registration remain separate work.
The [extent comparison](../user/reading_topography.md#compare-qualified-relief-extents)
measures how much of two qualified volumes agrees across views or
aligned captures.
For a common capture, the [directional candidate comparison](../user/reading_topography.md#follow-relief-candidates-across-directions)
links measured groups that overlap in volume.

## Interpreting wall evidence

The local-capacity model can use a blocked wet–wet incidence as a
constriction descriptor. In the strict model, a blocked polygon alone
establishes neither a constriction nor a solid divider. Check the
surrounding accessible regions, alternative paths and actual wall extent.
Some compatibility field names retain older terminology; use their support and
definition when interpreting a record.

On a wet–dry shore, a strictly reached interior point of the polygon admits
a disk of positive area inside the probe body. The [local contact relation](../user/reading_topography.md#save-a-local-wet-wall-contact)
saves this disk, the incident wet region and its dry bank. The probe center
stays in the wet region throughout the placement. This is planar reach on a
mesh contact. The curved wall of the center space is measured separately.

The distinction also matters for interfaces: a bank is a geometric object, while
a molecular participant is supplied by molecular identity/selection. Their
relationship is developed in the [next chapter](interfaces.md).

**Reading check:** if two molecular chains form one dry bank, has the molecular
interface disappeared, or has the chosen geometric grouping fused its banks?

```{dropdown} Check your reasoning
The grouping has fused the bank support. It says nothing by itself about whether
a participant-to-participant interface exists. Participant identity and the
localized contact/patch criterion are additional observations, as the
[interface chapter](interfaces.md) explains.
```
