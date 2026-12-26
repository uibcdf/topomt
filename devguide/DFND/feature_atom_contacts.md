# Which atoms can a probe in this feature touch?

**18 December 2026 · [Step 2d](wet_feature_delivery.md#2d-attribute-the-boundary)
· [#180](https://git.uibcdf.org/MolI/topomt/issues/180) and
[#37](https://git.uibcdf.org/MolI/topomt/issues/37).** Baseline `c8829886`.
The [public example](../../docs/content/user/reading_topography.md#which-atoms-can-the-probe-touch)
uses the same inputs as the [limiting contact study](limiting_contacts.md).

The [registered chamber extension](registered_axial_chambers.md#atom-roles-on-both-sides-of-the-throat)
applies these roles after clipping to the child's side of a certified throat.
The protocol below establishes the parent control.

## Acceptance protocol

Fix one registered wet parent of a captured `shared_faces` calculation.
Require distinct centers, unique source IDs, positive atom radii and
a positive probe. Retain the frame, component, mesh and result keys.
Use the received coordinates and radii without a tolerance on contact.
Test the following observations separately.

* Recover the original carrier vertices and leave registered atom
  lists, candidate lists, classification and relations intact. Match
  the two gates by the sign of their positions. A shared tetrahedron
  must admit different answers for its two free regions.
* Compare every contact dimension and both area bounds with the
  [study checker](../../devtools/benchlab/limiting_contacts.py) on
  the six-atom split, opposite tip and belt. The checker repeats its
  construction on the whole hull and local carriers. Use the analytic
  thresholds below to check the underlying geometric criterion.
  Check the exact signs on the defining point or chord, simultaneous
  ties and the free approach. Require one limiting center and physical
  contact point per region and atom with a contact. Check displayed
  distances to within $10^{-12}$ nm on the small inputs.
* Repeat on Python and Rust graphs. Check all three [bipyramid meshes](strict_contact_contract.md#what-survives-retriangulation),
  a void with unequal radii and nonconsecutive indices, the frozen
  groove, both [moving-wall controls](feature_wall_areas.md#additional-moving-wall-protocol),
  nonstandard display units, renaming, changed support, attribution
  and an inconsistent wall table. Stop for review on a physical conflict.

## Reading the result

Call `topo.get_feature_atom_contacts(feature_id)`. Source indices
are zero based for the PDB examples. Use the indices of the supplied
model for a selection. A single atom may satisfy several tests.

| Field | Decision on this parent |
| --- | --- |
| `support_atom_indices` | Vertex of at least one carrier with a selected local region |
| `wall_atom_indices` | A two-dimensional wall patch with positive area |
| `contactable_atom_indices` | A limiting contact of dimension 0, 1 or 2 |

`atoms[i]` covers every selected input atom. `support_region_ids`
identifies carrier membership. `region_ids` identifies all regions
with a possible contact, including those with zero area. In
`regions[rid]['atoms'][i]` read the **local** kind, dimension,
areas and a representative placement. Omission from a completed
region table means exclusion there. The parent keeps the maximum
dimension across those regions. `excluded` has dimension `None`.
Classification uses exact signs. Each of `wall` and `contact` keeps
the [area status](feature_wall_areas.md) and its outward bounds
in nm², even if numerical precision is unresolved. A failed query
supplies no evidence of absence.

These are geometric descriptors for a probe **in** one feature.
A sealed void can have contactable atoms. They need no path from
the ocean. For a chemical summary specify the selection and weighting
before grouping by residue. A contact in a supplied ligand pose
requires separate coordinates and criteria. Keep *lining atoms*
under review as shorthand for a specified selection.

The [local atom roles study](../../docs/content/benchlab/synthetic/wet_morphology_controls/local_atom_roles.md)
under [#37](https://git.uibcdf.org/MolI/topomt/issues/37)
qualifies two explicit boxes inside single-parent controls. For a
local scope, measure strictly free volume in each intersected carrier
and evaluate physical contact within the same bounds on the center
position. Reversing the source selection preserves the source IDs
and dimensions of contacts while changing the carrier union in both
cases. The study retains an occurrence-bound companion record. Contact
queries restricted to arbitrary registered supports still need an
admission and readback contract.

The [two-parent replay](../../docs/content/benchlab/synthetic/separated_gates/local_atom_ownership.md)
adds a recut across shared carriers, an empty box, and point and
curve controls. An independent all-atom certificate checks the
free components of the box and the contact dimensions. On this
tested scope, the parent-specific records survive save and readback.
Supported contacts, empty supports and rejected context bindings
remain distinct outcomes.

## Recovering a representative tangency

The [reader](../../topomt/dfnd/atom_contacts.py) uses the same
verified local labels and power partition as the [area calculation](../../topomt/dfnd/wall_areas.py).
One carrier at a time, include all siblings when assigning the free
vertices. Only selected regions receive contact rows. The ordinary
area query streams the cells and skips the contact calculation.

The [geometric kernel](../../topomt/dfnd/core/region_contacts.py)
uses the [approach condition](limiting_contacts.md#how-to-decide-contact-from-the-correct-side)
in two ways.

1. In a solid power cell of site $j$ with a free vertex $v$, a strictly
   negative power somewhere gives a blocked interior point by moving
   slightly toward the vertex mean. The segment from $v$ has one
   sphere crossing in the cell interior, hence a patch belonging
   to the region of $v$. A zero minimum gives a unique closest point.
   A positive minimum gives no contact here. Compute the minimum when
   needed using the site itself or projections onto closed facets,
   including their edges and vertices.
2. A second atom $i$ may touch on the tied face even without a solid
   cell of its own. Keep corner power ties. Intersect the common
   face with the polar half-space of each eligible free vertex.
   On that convex subset of dimension $d$, both power signs give
   a section of dimension $d-1$. An extremum exactly zero gives
   isolated points. A site with a patch in this region already has
   maximum dimension. Verify the patch set against the independent
   positive-area predicate used by the flux integral.

For a rational point read `limit_nm`. Otherwise `chord_nm` gives
two rational points $a,b$ with strictly positive and negative power.
For $d=b-a$, $s=\pi_i(a)$ and $u=d\cdot(a_i-a)$, the unique crossing
is $x=a+t d$ with
$t=(s/u)/(1+\sqrt{1-s\|d\|^2/u^2})$. The display calculation
bounds the dimensionless square root on a 192-bit grid and uses
its midpoint. The physical contact is $a_i+R_i(x-a_i)/(R_i+p)$.
Use the exact strings for reconstruction. Rounded vectors alone
cannot certify tangency. The approach vertex `approach_nm` belongs to
the cell of `approach_atom_index`, which can differ from $i$.
Only one contact of maximal dimension is returned for each pair.

## Observations on the selected controls

| Control | Observation |
| --- | --- |
| Six atoms, probe 1.4 Å | Both pockets have all six support atoms. The negative side touches PDB serials 1–4, the positive side 1, 2, 5, 6. Each has 13.491480 Å² of center wall and 4.057271 Å² on the atoms. |
| [Opposite tip](limiting_contacts.md#the-opposite-dry-tip) | In units of 1/16 nm, $h=5/2$ gives a single contact at $z=-1/2$ with center $z=15/4$. The tip lies outside the wet support. Moving it closer by $2^{-24}$ gives a patch. Moving it farther by the same amount gives exclusion. |
| [Belt](limiting_contacts.md#a-curve-between-absence-and-positive-area) | For expanded radius $31/8,4,33/8$ the middle site goes from excluded to a quarter circle to a patch. Both wet regions recover the curve through another site. |
| Bipyramid | Each of two parents keeps its contact kinds and compatible area intervals as the count of dry tetrahedra falls from two to one to zero. Representatives can change. |
| Regular tetrahedron | The four atomic contributions match the analytic wall through pair overlap and closure. The moving-wall balance uses the expanded area. No parent remains for the two probes after loss of fit. |
| Groove, 2.2 Å | The 33 regions have 28 support atoms and 40 wall atoms. Of the latter 22 are outside the carrier union. All 40 contributions overlap the original area intervals. The archive checks positive areas only. |

The reference and reader share the mathematical model. Separate
implementations, whole-hull checks and exact examples are complementary.
The groove replay does not independently certify absence of point
contacts on all remaining atoms. Arbitrary subregions, coincident
centers, a general precision claim and a change to feature names
remain outside this delivery.

## Cost and replay

Ixtlilton, Xeon E5-2630 v4, Python 3.14.10 in `MolI_dev@3.14`,
NumPy 2.5.5 and SciPy 1.18.1. One idle-priority CPU, one worker and
one numerical thread. Limits per process were 4 GiB of address space,
120 CPU seconds and 135 elapsed seconds. On prebuilt Python graphs,
one timed query per parent took 0.096 and 0.068 s for the gates
and 6.351 s for the groove. The complete process including imports
and input preparation took 12.72 s with peak RSS 305,728 KiB.
These are single shared-machine observations. The measurement runs
in Python on either graph backend, only when requested.

The [atom tests](../../tests/test_feature_atom_contacts.py) use the
[developer checker](limiting_contacts.md), graph controls and
[original groove archive](../../tests/test_opening_shape.py). Rebuild
the optional Rust companion offline for the second graph path.
Using the serial limits above and a temporary build, the following
groups passed 43, 31, 36, 24 and 6 tests respectively.

```bash
python -m pytest --noconftest --receptor=llm tests/test_feature_atom_contacts.py tests/test_feature_moving_wall.py tests/test_limiting_contacts.py
python -m pytest --noconftest --receptor=llm tests/test_reading_topography.py tests/test_feature_face_contacts.py tests/test_feature_depth_profile.py
python -m pytest --noconftest --receptor=llm tests/test_comparative_findings.py tests/test_reporting_protocol.py tests/test_public_projection_audit.py tests/test_dfnd_documentation.py tests/test_center_volume_balance.py
python -m pytest --noconftest --receptor=llm tests/test_feature_wall_areas.py -k 'not original_wall_by_atom_and_feature'
python -m pytest --noconftest --receptor=llm tests/test_feature_wall_areas.py::test_original_wall_by_atom_and_feature
```

Ruff, targeted mypy including the public query examples, the two
offline register checks and serial Sphinx HTML with warnings as errors
passed. The build used temporary links to installed documentation
extensions, with notebook execution off. The reader example ran in
pytest. Leave full-suite, installed distribution, platform matrix and
remote CI evidence for the regular validation checkpoint.
