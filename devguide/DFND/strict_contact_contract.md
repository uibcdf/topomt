# DFND geometry, center connectivity and probe contact

**Decision and implementation record, 16 December 2026.** Part of
[Forgejo #180](https://git.uibcdf.org/MolI/topomt/issues/180).
This is the working contract for the three descriptions of a strict
query. The [contact study](dry_contacts_and_probe_reach.md) retains the
original experiments, including the local-capacity counterexamples.
Use [separate passage and confinement evidence](taxonomy_architecture_decision.md#passage-and-confinement).
Automatic localization remains open under [#180](../pending_proposals/dfnd_channel_wall_evidence.md).
The public catalogue and both query defaults are unchanged.

## One model, three questions

Freeze frame, selected atom identities, coordinates $a_i$, radii $R_i$,
units, the closed convex hull $H$ of the selected centers and a probe
radius $p$. The contact experiments use $p>0$. Evaluate obstruction by
**all selected atoms**, including those outside the carrier. Exact
predicates refer to the received binary values in nm. Coordinate rounding,
changing radii and choosing a different triangulation are separate experiments.

| Question | Object | What should survive a different valid triangulation of the same input? |
| --- | --- | --- |
| Which cells touch? | Ordinary Delaunay tetrahedra and their common polygons | Coverage of a fixed support under subdivision. Cell membership, dry banks and hop counts can change. |
| Where can the center go? | Connected regions of $U_p$ and their openings | The physical partition, reachability between fixed positions and opening ownership. Match by position and incidence across meshes. |
| Where can the sphere reach? | Union of balls swept by a specified set of centers | Coverage of fixed positions, physical volume and contact with a specified atom for the same physical region. The portion attributed to whole dry cells can change. |

The last two rows are invariance requirements on the mathematical sets.
Every numerical method still needs its own accuracy checks. Node IDs, route
lengths in hops and the distribution of visits by a graph walk depend on
the discretization. A change in query also changes result and component
keys. Compare supports before trying to identify a feature across queries.

## Center network and exterior

$$
U_p=\{x\in H:\ \|x-a_i\|>R_i+p\quad\forall i\}.
$$

Each connected region of $U_p$ inside a full-dimensional carrier $T$
gives one wet node. A carrier with at least one such region is wet (W).
A carrier with none contributes one dry node (D), including an isolated
cell. Preserve the four source atoms. Flat rows retain mesh identity only.
Use strict clearance at the atomic boundary. A hull position can be
admissible. An opening is a connected free patch on the hull with its
incident finite component. Removing OCEAN before grouping prevents an
exterior excursion from joining independent interior routes.

On every original triangle, test for at least one free patch. Zero,
one to three and four admitted faces give `sealed`, `coast` and `open`,
respectively. Count a subdivided triangle once. A wet carrier can be
sealed. A dry carrier is sealed by continuity. Two regions of an open
carrier may own different subsets of its exits. See
[separated gates](dry_contacts_and_probe_reach.md#an-open-face-can-be-unavailable-to-one-parent).

## One common subdivision

Pair opposite solid incidences by their three atoms. Where opposite tilings
differ, intersect coplanar triangles and require disjoint interiors and full
area coverage on both sides. A hull face must support the complete atom set.
Reject a folded or incomplete mesh. The [subdivision](../../topomt/dfnd/core/mesh_seams.py)
supplies both center connectivity and the optional [dry contacts](../../topomt/dfnd/core/dry_contacts.py).
Process each common polygon $P$ of positive area once. Edge and vertex
contacts can be inspected through the other adjacency policies.

| Sides | Record and justification |
| --- | --- |
| W–W | Join local owners on each connected common free patch. A free patch elsewhere on either triangle proves nothing about this overlap. Preserve parallel crossings and the incident region IDs. |
| W–D | A **shore** is the entire common polygon. Any strictly free relative-interior point would have a free neighborhood on both sides, contradicting dryness. The wet regions are candidates for body reach. |
| D–D | A dry edge records structural continuity. The same neighborhood argument excludes center passage. |
| W–hull | Only free patches supply openings. A blocked piece alone provides no evidence of lateral enclosure. |
| D–hull | Exposed structural boundary. No center exit. |

With `connectivity_policy='shared_faces'` and `dry_adjacency='positive_area'`,
the same D–D pieces determine the connected banks and depth links. Earlier
`face`, `edge` and `vertex` policies retain their original grouping and
interface records for comparison. The [flat target example](dry_contacts_and_probe_reach.md#follow-the-actual-neighbor-in-the-groove)
applies to the older neighbor table. Only the geometric route resolves
the opposite solid carriers or hull for every piece. Preserve the default
until compatibility and cost across the wider catalogue have been reviewed.

In `dry_edges` and `dry_interfaces`, `face_id` identifies the source
triangle. `target_face_id` identifies its opposite and takes the value
`None` on the hull. For different triples, `polygon_nm` gives the actual
vertices as rational strings. Otherwise the original triangle suffices.
For cyclic vertices $v_j$ in nm the stored `area_squared_nm4` is the
exact rational

$$
A^2=\tfrac14\left\|\sum_{j=1}^{m-2}
(v_j-v_0)\times(v_{j+1}-v_0)\right\|^2.
$$

The square root can be irrational. Sum **areas** across disjoint pieces.
The source triangle's `R_gate` remains a local diagnostic. A triangle
may have several opposite cells. Do not deduplicate by `face_id`.
`target_region_ids` lists every local region in the opposite wet cell.
Use `dry_interface_id` and the region ID together when testing reach.

Compute two multisource breadth-first distances on each bank. Assign
zero to dry nodes incident on a shore for `wet_depth_by_tetrahedron`,
and to dry nodes incident on the hull for `hull_depth_by_tetrahedron`.
A node can be both. Store `None` for an unreachable source type.
`face_depth_by_tetrahedron` takes the minimum defined depth, or `None`
if neither exists. Each step counts a dry edge. These distances measure
mesh organization. A thickness requires a spatial measurement.

### Read contacts from either side of the adapter

The [reader](../../topomt/dfnd/face_contacts.py) reconstructs the
subdivision from the captured coordinates and ordered tetrahedra.
It reuses existing free patches, seam crossings and opening membership.
No second triangulation or clearance search is involved. Only an
explicit call pays for reconstruction. Use one native call for a
whole mesh. Each feature call currently walks the mesh again.

* `topo.dfnd.get_face_contacts()` includes every solid cell and each
  polygon once, independently of dry grouping and public size filtering.
  Its `passages` have local component and physical opening IDs. This
  layer has no access to registered mouth names.
* `topo.get_feature_face_contacts(fid)` selects pieces incident on the
  parent's carriers. The view retains all incident cells and original
  face classes. Only the selected parent's passages enter the list.
  Match any mouth through its registered link and patch support.
  An unsupported policy or a missing required child raises `ValueError`.
* Locate a piece by `mesh_key`, original cell and face incidences and
  cyclic polygon vertices. The integer piece ID permits lookup across
  both views of the same calculation. Preserve the `result_key` when
  reading any passage. A seam has two original patch IDs in side order.
  Never count these again as two ordinary crossings.
* On a polygon $P$, `whole` means zero passages across all owners.
  For `complement`, the implicit blocked set is $P\setminus U_p$.
  In particular, an empty parent list with positive `n_passages` means
  that another component owns every passage there. Each witness gives
  one point of a free patch. It cannot supply its area.

See the [two pockets](../../docs/content/user/reading_topography.md#can-two-pockets-share-a-face)
and the [panel replay](../../tests/test_face_contact_panel.py).

## Body reach and contact

For a named set $C$ of admissible centers define

$$
S_p(C)=H\cap\bigcup_{x\in C}B^\circ(x,p).
$$

Specify whether $C$ is a local region, a whole component, or a component
reachable from a particular opening. A probe can be placed in a void even
when arrival from outside is impossible. A point in $S_p(C)\setminus U_p$
can be occupied by the body while being forbidden to every center.
This set includes portions of wet cells.

* For a shore $P$ and an incident local region $C_T$, the **beach** is
  $\operatorname{relint}(P)\cap S_p(C_T)$. Positive area follows from a
  single strict witness by continuity. The threshold is
  $\inf_{x\in C_T,y\in P}\|x-y\|<p$. Equality alone gives no strict reach.
  The [local reader](local_beach_existence.md) tests this for each
  incident region of the selected parent using the face inventory IDs.
* **Component coverage of a shore** uses the same intersection with
  $S_p(C)$ for the entire specified finite component. One polygon can
  have several local owners in the same component. Even when every
  incident owner misses it, another carrier can supply a placement.
  Keep the source region and the polygon identity. A common point
  covered by two placements belongs to the union once. The
  [component reader](feature_shore_reach.md) tests existence and
  records shared witnesses separately from the two reach decisions.
  The [area reader](feature_shore_areas.md) bounds both measures and
  their union and intersection on one common triangulation.
  The [aggregate reader](feature_shore_coverage.md) adds these areas
  across disjoint incident polygons. Define each exclusive part by
  set difference on that polygon before summing. The same carrier
  can be local to one shore and remote to another.
* **Past-beach** for a component $C$ measures
  $S_p(C)\cap\operatorname{int}(\bigcup_{T\in D}T)$ for the declared mesh.
  A local witness on a shore guarantees some positive penetration.
  More distant centers can contribute to the component total. Union
  overlapping sweeps before measuring. The [six-atom control](sweep_refinement.md#a-body-can-reach-past-an-edge)
  has a positive contribution from a dry cell without any shore. The
  [passage audit](passage_sweep.md) finds 38 such cells in two meshes,
  including one three dry links from the nearest shore. Include
  every dry target once per component. The [dry cell reader](feature_dry_sweep.md)
  partitions centers relative to each wet neighbor. It leaves volume
  ownership by individual shore undefined.
  The [past-beach reader](feature_past_beach_volume.md) bounds the sum
  on all dry cells and splits the targets by incidence on this parent.
  A remote center may contribute to either subtotal.
* The [full sweep](swept_volume.md) includes every wet and dry
  tetrahedron. Each selected component supplies its own centers.
  A point belongs to the shared volume when at least two components
  can cover it. Count it once regardless of multiplicity. Retain the
  component IDs even when two sweeps overlap in a single wet carrier.
* Preserve the [legacy local-capacity labels](metrics_contract.md#23-solvent-volume-estimate)
  separately. They use two exclusive incidence labels and a volume proxy.
  Neither the proxy nor a list of vertices certifies the physical sweep.

For fixed atoms and $0<q<p$, a covered point $y$ and a witnessing center
$x$ give $x'=y+(q/p)(x-y)$. The displacement is less than $p-q$.
The segment stays admissible at $q$ and inside $H$ by convexity.
Thus $y$ remains covered in the containing smaller-probe component.
This argument also works locally on a fixed face. The dry neighbor can
itself become wet. Counts of beaches need not be monotone.

### Which atoms line the component?

The [three questions per atom](wet_feature_delivery.md#three-questions-per-atom)
relate mesh support, the boundary for centers and probe contact to the
proposed reader vocabulary. Preserve the contact dimension even when
two selections contain exactly the same atoms.

Keep three pieces of evidence per atom. Mesh support records original
vertices. A delimiting wall patch lies on the sphere of radius $R_i+p$
in the closure of admissible centers of the specified component.
For such a limiting center $x$, the physical contact point is
$a_i+R_i(x-a_i)/(R_i+p)$. Establish approach from that component, all-atom
clearance in the limit, exposed surface and the reporting domain. Distinguish
positive-area patches from curves and isolated points. Simultaneous
contacts can occur along a curve or at a single point. Strictly admissible
poses always have a gap. Record limiting contact separately.
The contact point can lie inside a different carrier from the center.

In the [five-atom control](dry_contacts_and_probe_reach.md#five-atoms-give-a-threshold-we-can-solve),
keep $p=7/2$ and all radii $5/2$ in units of $1/16$ nm. Move just the
lower tip to $z=-21/8$. The base bound still forces $|z|>\sqrt{11}$,
so the lower tetrahedron is dry. On the upper axis the limiting center
is at $z=27/8>\sqrt{11}$. The other four atoms have strict slack.
Centers just above it are free, and the contact point on the lower tip
is at $z=-1/8$. Strict slack and the center's interior location persist
on a small patch of that expanded sphere. This proves a contribution
from the opposite dry vertex even though the center never crosses the base.
The [regression](../../tests/test_dfnd_contact_controls.py) checks the
all-atom topology, exact limit and admissible approaches.

The [limiting contact study](limiting_contacts.md) now classifies each
parent and atom by the largest dimension of its contact set. It checks
the result against the unsplit hull and the [flux integral](opening_shape.md).
At 1.4 Å both pockets of separated gates list the same six carrier atoms.
Only four have a positive patch per pocket. The [atom reader](feature_atom_contacts.md)
reports the three selections by wet feature ID, including the two
positions and an approach for each region and atom in contact.

The [passage sections](wall_sections.md) assign a wall patch to a
band by the limiting **center** coordinate and keep the physical
atom area on that same support. Summing over the bands recovers each
atom's uncut wall. Counting the atoms in each band and adding the
counts can count one atom several times. A contact with zero area
needs the dimension test above.

## What survives retriangulation?

Use the [square bipyramid](dry_contacts_and_probe_reach.md#change-a-diagonal-while-keeping-the-shape-fixed)
with radii $(1/4,1/4,1/4,3/4,3/2,3/2)$ and $p=5/8$ nm. The four
coplanar corners are cocircular. Each tip with the square lies on an
empty sphere, allowing either base diagonal. Change only the diagonals.

| Upper / lower | Local wet counts in mesh order | Dry cells / banks | Whole dry volume (nm³) | Finite components / openings |
| --- | --- | --- | ---: | --- |
| 02 / 02 | 2, 0, 2, 0 | 2 / 1 | 8/3 | 2 / 2 |
| 02 / 13 | 2, 0, 1, 1 | 1 / 1 | 4/3 | 2 / 2 |
| 13 / 13 | 1, 1, 1, 1 | 0 / 0 | 0 | 2 / 2 |

The independent validator receives the six spheres and the center hull.
Repeat on each individual tetrahedron, retaining all six obstacles.
Each opening joins the two hull triangles at side 01 or 12. The test
also fixes $z=1/2048$, a free center $(67/96,17/96,z)$ with a clear
segment to side 12, and two covered points $(7/16,7/16,z)$ and
$(7/16-1/512,7/16+1/512,z)$. The first two meshes put the points on
a shore and inside the dry neighbor, respectively. The last puts both
inside the same wet cell as the center. Both points remain outside the
atoms and forbidden to the center. This separates subdivision of an
interface from a change in the set of whole dry carriers.

In the [TetraRex symbolic replay](tetrarex_symbolic_replay.md) all
36 wet components of the rough surface match via node witnesses
across three triangulations. The same three meshes give 19, 38 and
39 dry banks. Preserve the provider, tie policy, atom map and actual
mesh when reporting structural counts.

## From evidence to Topography

Preserve region ownership, physical openings, method, frame, radii and
query identity under `topography.dfnd`. One component can support several
findings. A structural bank, a shore or a trial center alone cannot justify
registering a topographic feature. The public [feature contract](../topography_conceptual_contract.md)
and [DFND catalogue](feature_catalog.md) continue to govern promotion.

Evaluate four independent questions before a morphological decision.

1. Which openings can the center reach from this region?
2. Along which portion of a verified path is lateral escape excluded?
   Declare end caps, corridor, directions, scale and any untested extent.
   Allow exposed and enclosed stretches on the same component.
3. Is a blocked straight path bypassed within that corridor? A detour
   establishes obstruction. Only an escape test addresses enclosure.
4. Does a matched interior survive after losing every route to OCEAN as
   the radius grows? A sampled failure to find trapping leaves intervening
   radii open. A wider probe can also eliminate the interior altogether.

The [tube and groove](passage_banks.md) separate lateral enclosure from
upward escape. The [paired cubes](../pending_proposals/dfnd_channel_wall_evidence.md)
test the distinction between many windows and multiple arms. Dry size,
number of banks and blocked original triangles remain supporting evidence.
The existing zero-wall `Percolating` override remains a topological rule.

## Delivery and remaining checks

| Step | Current evidence and next acceptance condition |
| --- | --- |
| Structure and connectivity | [Strict contact tests](../../tests/test_dfnd_contact_controls.py) and [passage replay](../../tests/test_dfnd_contact_review.py). Compare wet geometry, dry support, separate depth sources, flat hull targets and exact overlap areas. Keep the geometric policy explicit. |
| Trial placements | [Witness replay](../../devtools/benchlab/shore_reach.py) checks node, patch and seam examples. Move toward wet, polygon and dry barycenters with weights $2^{-k}$ for $k=8,16,32,64,128$. Verify the complete center segment against all atoms and strict coverage of both points. At 1.4 Å the lower counts were 8/74 groove and 38/76 tube shores. The two depth maps differ on 595/675 and 341/402 dry cells respectively. |
| Local reach | [Whole-region bounds](shore_reach_bounds.md) settle all 280 pairs in four passage queries. At 1.4 Å the body reaches 14/74 groove and 46/76 tube shores from incident regions. Controls cover equality, a positive gap, sealed components, split ownership and subdivision. Keep unresolved decisions explicit on new inputs. |
| Component coverage | [Remote centers](component_shore_reach.md) add 22 polygons to the 129 with local reach across the same four queries. The [wider search](swept_union.md) proves overlap on all 127 reached from both sources, including 20 missed by the first test. |
| Physical measures | [Disjoint target partitions](swept_union.md#partition-the-target-once) bound union and overlap. [Source refinement](sweep_refinement.md) checks analytic controls. The [pilot](sweep_precision.md) and [complete dry sweep](passage_sweep.md) meet their respective budgets on the groove and tube. Use a common physical target for comparisons across meshes. |
| Limiting contacts | [Analytic controls and two BenchLab cases](limiting_contacts.md) cover isolated contacts, curves, positive patches, exclusion and split ownership. The [public reader](feature_atom_contacts.md) preserves the three selections. [Passage sections](wall_sections.md) check positive patches, cost and area conservation across two grids for the groove and tube at two probes each. Review the lining convention with the maintainer. Retain separate ownership proofs for multiple parents. |
| Confinement and promotion | Follow [spatial step 4](spatial_characterization_itinerary.md#4-follow-a-corridor) and #180. The [fixed mesh comparison](mesh_sections.md) distinguishes physical wall atoms from wet vertices on the groove and paired cubes. The [planar replay](lattice_opening_bands.md) verifies 49 aperture profiles independently of the old incomplete provider run. Discuss discrepancies and catalogue changes with the maintainer. Preserve unresolved morphology. |
| Final method record | Before closing the redesign, reconcile this decision, derivations, source paths, examples, glossary, units, migration of legacy names, negative controls and remaining limitations with the [method book](../../docs/content/dfnd/index.md), [documentation checkpoint](documentation_checkpoint.md) and the owning issues. Recheck public readers and saved results. Record what changed and why for each adopted rule. |
