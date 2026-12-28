# Curved wall and atomic contact areas by wet feature

**Step 2b · 17 December 2026 · [#180](https://git.uibcdf.org/MolI/topomt/issues/180),
[#37](https://git.uibcdf.org/MolI/topomt/issues/37) and
[#179](https://git.uibcdf.org/MolI/topomt/issues/179).** Baseline
`255a498c`. Keep the [three atom roles](wet_feature_delivery.md#which-boundary-atoms-belong-to-this-finding)
and the [earlier limiting-contact study](limiting_contacts.md) distinct.

The [two-chamber extension](registered_axial_chambers.md#atom-roles-on-both-sides-of-the-throat)
measures each side of a certified cut and checks that the two surfaces
recover the parent totals. The cut itself contributes no atomic area.

## Composition on the measured wall

**26 December 2026.** First reduction under
[#151](https://git.uibcdf.org/MolI/topomt/issues/151), following the
[provider review](../provider_observations.md#which-surface-is-polar).
Use [the public profile](../../docs/content/user/reading_topography.md#what-fraction-of-the-wall-do-these-atoms-present)
when assigning categories to the same measured geometry more than once.
The [contract and formulas](../../docs/content/dfnd/measurements.md#wall-composition)
separate the three populations and give the bounds under incomplete annotation.

### Scope and identity

`Topography.get_feature_wall_profile` calls the existing wall query once.
It keeps the capture ID, selected original index namespace, supporting
region IDs, chamber relation where present and both per-atom area intervals.
It drops the per-region geometric tables. No work or cache is added to
default detection. A detached profile continues to describe its original frame
and feature ID across a rename or reload. Reacquire it for a current
feature, changed geometry, radii or probe.

Pass the original index map to `composition`. Names in `label_source`
describe the assignment. Use `source_id` from the annotation's original
capture to reject a different occurrence, even with the same identifiers
and mesh. Omitting it checks index membership only. This route cannot
authenticate the provenance of caller-supplied labels. Keep their original
evidence. A name present only on non-wall atoms receives zero measured
area. An omitted atom on the wall remains unknown.

The [implementation](../../topomt/topography/wall_profile.py) sums the
outward binary64 area endpoints as rationals. Its sum may be wider than
the total rounded directly from the original integral. For each label
remove its own endpoint sums from the corresponding known sums to recover
the disjoint remainder. Propagate the shared numerator once. Round the
final fraction outwards. Do not collapse the interval of possible
assignments to a point estimate.

### Independent checks

* On the [unequal tetrahedron](../../tests/test_wall_profile.py) the four
  disjoint expanded balls have the same solid angle. Label source atoms
  25 and 4. They contribute 2/4 by count, 13/54 by expanded area and
  5/30 by contact area. Withhold atom 4 and check the two extreme
  assignments independently for all three measures.
* Reverse the input order on all three [chamber controls](../../docs/content/benchlab/synthetic/two_chamber_tube/chamber_atom_roles.md).
  Sum the archived triangle-flux reference directly per group with the
  original squared-radius conversion per atom. The six chamber results
  overlap these intervals. A buried site contributes zero. The shared
  ring contributes unequal areas to the two offset chambers. Equal
  totals for an adjacent pair and a diagonal pair retain different atom
  sets. Neither test establishes patch connectivity.
* In `separated_gates` at 1.4 Å, mark atom 2 alone. Both pockets have
  the same supporting vertices. Only one includes atom 2 in its wall.
  On the other, known coverage is zero, the conditional fraction is
  undefined and the possible fraction spans zero to one.

### Reference-state chemistry

The [executable control](../../docs/content/dfnd/examples/wall_sites.py)
calls MolSysMT on complete propane and ethanol graphs in the reference
state and maps matches to the four carbon centers selected for DFND. The test uses
the MolSysMT checkout `942c8483cfcd`, its runtime version
`0.23.0+1045.gbe9aadc06` and RDKit `2026.09.2`. The owner reports
`smarts_hydrophobic_atoms`, chemical state 0 and two matched source
indices, 1 and 7. The four centers present equal areas. The original
chemical record and the TopoMT reduction both survive as outputs.
The [example guard](../../tests/test_dfnd_documentation.py)
checks the same half-wall under nm and pm defaults. The optional example
introduces no runtime RDKit requirement for TopoMT.

The older [pocket helpers](../../topomt/tools/features/pockets/physicochemistry.py)
use different denominators. A supplied mask counts atoms. The O/N/S
rule uses whole-atom SASA. The residue lookup summarizes unique residues
and uses zero for several unknown scale entries. None supplies an
atom-level polarity assignment on a clipped wall. MolSysMT's
`physchem.get_polarity` is a group scale. Its hydrophobic site rule is
an atomic match, whose complement includes a range of environments.
Use a separately supported definition for polarity.

With `wall_chemistry='hydrophobic_sites'`, the [receiver](../../topomt/topography/wall_chemistry.py)
uses the same full, single-frame MolSysMT conversion as the mesh.
Require the owner's full-source scope and complete graph evidence.
Bind the reference state index and ID, element and isotope axis, typed
attributes including null masks, bonds and completeness to an ordered
chemical key. Bind selected IDs, coordinates and radii to a separate
geometry key. A verified read reconstructs both keys using the original
frame, selection and radius policy. A historical read uses the captured
assignment. Neither runs site recognition again.

The [chemical controls](../../tests/test_wall_chemistry.py) exchange the
outer groups. This moves the matches from (1, 7) to (4, 10) while preserving
the mesh, result and total fractions. They also change one bond, the
reference state, the coordinates or the radius provider independently.
An incomplete graph fails the requested recognition. A certified empty
match has full coverage. The two matched sites of the original case give
two separate patches. Other state selection policies remain open.

### Polarity of the groups facing a chamber

**26 December 2026, synthetic sensitivity study for [#151](https://git.uibcdf.org/MolI/topomt/issues/151).**
Can the order of two chambers change when the user chooses a scale or
weighting? Keep the geometry at 0.215 nm, register both axial chambers
and reuse their measured walls. Attach one synthetic group to each ring
of four atoms, from left to right. The group names are deliberate table
inputs on abstract spheres. There is no peptide, assigned protonation,
inferred hydrogen-bond role or affinity measurement here.

Run [the study](../../devtools/benchlab/chamber_polarity.py) with
`python -m devtools.benchlab.chamber_polarity` in `MolI_dev@3.14`.
MolSysMT checkout `942c8483cfcd63ad5dc864c6caf76323359f27c1`,
runtime `0.23.0+1045.gbe9aadc06`, supplied the group scores via
`msm.physchem.get_polarity(element='group', definition=...)`. The
owner identifies the Grantham (1974) and Zimmerman et al. (1968)
tables. Treat their entries as separate dimensionless scales. Compare
the order within a row. Magnitudes across scales have different meanings.

For each group g, take its share of known weight from the captured
`FeatureWallProfile.composition` and multiply by the tabulated value
for g. Sum over groups. Weights count positive-area lining atoms, measure
the probe-center wall or measure contact area on the original atoms.
The count gives each lining atom one vote, even when several belong to
the same group. The two area measures give the same atom different
weights on different chambers. Multiply both ends of each interval by
the nonnegative decimal score and sum outwards. Compare only disjoint
intervals under a common definition, weighting and adequate coverage.

| Geometry and ring labels | Scale | Mean by atom count, left / right | Mean by wall area, left / right | Mean by contact area, left / right |
| --- | --- | --- | --- | --- |
| Original ASP / ALA / ARG | Grantham | 10.55 / 9.30 | 10.827 / 9.435 | 10.590 / 9.320 |
| Original ASP / ALA / ARG | Zimmerman | 24.85 / 26.00 | 27.655 / 28.935 | 25.256 / 26.425 |
| Original HIS / ALA / ARG | Zimmerman | 25.80 / 26.00 | 28.712 / 28.935 | 26.221 / 26.425 |
| Offset HIS / ALA / ARG | Zimmerman | 25.80 / 26.00 | 28.922 / 28.555 | 26.433 / 26.040 |

Both chambers have complete coverage in this table. **Changing the
scale reverses the order** in the first two rows. In the last row,
**changing the weighting reverses the order**. Moving the middle ring
by 1/32 nm changes the areas presented by the ends while leaving their
atom counts unchanged. Adding the buried sites instead preserves the
means of the original tube. Compare the [different response of the
resident volume](resident_pose_evaluation.md#what-the-tube-measures).

**Missing groups.** Filter `DUM` and `X` before lookup, regardless of
case. MolSysMT returns a neutral placeholder value of zero for these
names. ALA and GLY have actual zero entries in the Zimmerman table.
For GLY / DUM / ARG on the original tube the known means by wall area
are 0 and 52 with only 55.644% coverage on each side. A chamber with
no recognized group has an undefined mean. Leave the four hidden atoms
unassigned. They contribute zero wall area. Other unsupported names
retain the owner's diagnostic.

**Checks and limits.** The [tests](../../devtools/tests/test_chamber_polarity.py)
reconstruct the HIS / ALA / ARG averages on all three geometries from
the independent per-atom triangle flux intervals in
[the frozen record](../../docs/content/benchlab/synthetic/two_chamber_tube/chamber_atom_roles_v1.json.gz).
The geometric intervals enclose those references with width below
10⁻¹² in scale units. These bounds describe numerical error only.
They cannot establish which scale best describes an interaction.

**Before public use.** Require an explicit model, weighting and
original group-to-atom mapping, plus coverage, known means and the
contributing group records. Preserve the method, citation and state
on saved and verified reads. Test reordering, a changed group at fixed
coordinates, repeated residue names, partial coverage and a mixed wall.
Evaluate an atom-level model independently if the question concerns
specific sites. A residue mean cannot answer which atoms donate or
accept a hydrogen bond. No default polarity, threshold or family change
follows from these synthetic labels.

## Ordered group annotations

**Control defined before measurement, 26 December 2026.** Use a
single frame with four equally exposed carbon sites at the alternating
corners of a cube of side 0.8 nm. Request atoms 10, 7, 4 and 1 of a
twelve-atom MolSysMT source. Each of the four successive groups owns
three atoms. Only its middle site contributes. Keep the original
source indices even when the selection resolves to a different order.
Give groups 0 through 3 the names ALA, ASP, ALA and DUM. These are
authored table inputs on a synthetic source.

Symmetry predicts 3/4 known by atom count, wall and contact area.
The two ALA groups have different indices and each contributes a
third of the known measure. Expect 49.7/3 with Zimmerman and
(8.1 + 13 + 8.1)/3 with Grantham. Replace ASP by GLY to obtain a
known Zimmerman zero without moving the wall. Dropping all names
must leave the mean undefined. Preserve each assignment independently
and reject a changed atom map, group identity, reference state or
selected geometry on a verified read. Reading the historical values
must never rerun the table lookup.

### Results on the tetrahedral wall

The [mapped experiment](../../devtools/benchlab/mapped_wall_polarity.py)
uses a real MolSysMT source with authored labels and an explicit frame.
It applies the [molecular input order](../topography_input_context.md#molecular-atom-order)
to a selection with hydrogens included. The wall belongs to `PRC-1`.
The two ALA contributions are original atom 1 of group 0 (ID 101)
and atom 7 of group 2 (ID 103). The group index identifies a row.
The residue name chooses the table value. The between-group check
also assigns two sites to the same group and leaves an unsupported
group outside the wall. Only wall groups enter the lookup.

| Group names in source order | Model | Known fraction by all three weights | Known mean by all three weights |
| --- | --- | ---: | ---: |
| ALA / ASP / ALA / DUM | Zimmerman | 75% | 16.566667 |
| ALA / ASP / ALA / DUM | Grantham | 75% | 9.733333 |
| ALA / GLY / ALA / DUM | Zimmerman | 75% | 0 |
| Missing / dum / X / DUM | Zimmerman requested | 0% | Undefined |

The nonzero intervals enclose the independent means with width
below $10^{-12}$. Changing ASP to GLY on the same feature preserves
the recorded coverage, mesh, result and component keys. The
[checks](../../devtools/tests/test_mapped_wall_polarity.py) round-trip
a local snapshot, change the returned data and recover the original
scores and references without another lookup. A verified read checks
the selected geometry, full reference state and ordered group map,
including IDs, names and membership. It rejects the exchange of
identically named groups. A historical read needs none of these
live inputs. The chemistry describes the supplied annotation at
capture. Matching geometry cannot authenticate its biological origin.

The [attribution contract](../attribution.md#method-and-route-inventory)
keeps the selected scale and MolSysMT lookup separate from the wall
and composition calculations. A wholly unassigned wall has no table
execution. The source has no biochemical interpretation. A public
reader still needs molecular controls, including a residue exposing
different chemical groups and missing or nonstandard annotations.

## Connected wall patches

The [patch reader](../../topomt/dfnd/wall_patches.py) intersects each
requested site's power cell with the hull and all certified chamber
half-spaces. For an [interior chamber](registered_axial_chambers.md#registering-the-complete-chain),
clip both the solid and its facet constraints at both portals.
Every other site still supplies a clipping plane. Each
positive-area spherical piece has a strictly free side and a strictly
blocked side inside that convex cell. Choose an interior blocked point.
Rays from it cross the sphere once on their way to any free point.
Projecting a path of free points onto the sphere stays in the cell.
Conversely a path in its interior spherical patch can be moved a little
outward along those rays. This pairs the open patches with strict free
components, using the existing edge skeleton and wall integrals. Locate
each free witness in the captured graph to select the requested owner.

On a common facet the two powers coincide. A negative minimum and
a positive vertex certify a separating arc of positive length in the
facet interior. Follow the same free vertex on both sides. Convexity
connects it towards the blocked side, and each free sector has a free
vertex. Pairing arbitrary sectors of a polygon would connect unrelated
pieces. Deduplicate pairs before taking connected components. IDs are
local to one measurement. The contact areas follow the same directions
on the original atoms and have no implied atomic-surface adjacency.

[Controls](../../tests/test_feature_wall_patches.py) include a single atom
with two pieces in one component, the two gate pockets, a third sphere
obscuring a seam, exact tangency and the next representable radius.
For both chambers the pairs (4, 5) and (4, 7) each present 5.4433 Å²
and form one and two patches respectively. Check area intervals against
the independent decomposition by resident tetrahedron. Restricting
the requested sites saves cell construction. Full-hull clipping and
large-system costs remain to be profiled before protein use.

## Acceptance protocol

Use a captured `shared_faces` parent. Fix the original support, exact
received geometry and atom indices. Measure the limiting surface on
expanded spheres and the corresponding area on the atoms. Preserve
each atom's contribution in each local region, including atoms outside
the carrier. Sum once per parent and reconcile in both orders. Retain
the supporting vertices separately. Leave atom selections, feature
classification and the default calculation unchanged.

* For each reported positive area require outward bounds with a positive
  lower endpoint and width at most 1e-12 nm² including binary64
  conversion. Wider or sign-indeterminate results must retain bounds
  without a point estimate. Separate geometrically empty area from
  missing evidence. Point and curve contacts have zero area.
* At the four alternating corners of the cube with coordinates ±1 nm,
  use original IDs 25, 4, 31 and 7, atom radii 1, 2, 3 and 4 eighths
  of a nm and a probe of 1/8 nm. The four expanded balls are disjoint.
  Each occupies solid angle $2\arctan(\sqrt{2}/5)$ at its vertex. Multiply
  by the squared expanded and original radii for the two areas. Test each
  source separately and their sums against independent interval arithmetic.
* Match the [two original PDB controls](limiting_contacts.md#results-on-two-benchlab-inputs)
  on both Python and Rust graphs. Check each atom and both totals
  against the developer reference, including the enclosed tetrahedron.
  In the 1.4 Å gates recover the four atoms of each pocket separately,
  with two common atoms and six carrier vertices per parent.
* Check the [opposite vertex](../../tests/test_limiting_contacts.py)
  through positive area, isolated contact and exclusion. Resolve a
  small patch just before tangency. A line contact alone contributes
  zero. Do not infer contact dimension or impossibility from a zero.
* Replay the six [frozen archives](../../tests/test_opening_shape.py)
  using their original hashes, source records and protocols. Check
  per-atom intervals and totals against the 3D wall flux integral.
  At baseline the seven parents have the following expected values.

| Input | Probe (Å) | Parent | Atoms with area | Center wall (Å²) |
| --- | ---: | --- | ---: | ---: |
| Blind well | 1.4 | POC-1 | 24 | 117.071379 |
| Blind well | 2.2 | POC-1 | 13 | 11.808982 |
| Blind well | 2.2 | POC-2 | 5 | 2.613004 |
| Groove | 1.4 | POC-1 | 60 | 251.682346 |
| Groove | 2.2 | POC-1 | 40 | 134.615874 |
| Dense tube | 1.4 | CHA-1 | 73 | 37.997638 |
| Dense tube | 1.2 | CHA-1 | 81 | 68.838384 |

Check alternate unit policy, original source indices, attribution,
a renamed parent, incorrect support and absence of optional recording.
Stop for review on a physical disagreement. Keep the balances over
probe radius as separate tests. Use one pinned low-priority CPU,
one numerical thread, 4 GiB address space, 120 s CPU and 135 s elapsed
per process. Time the optional reader separately from graph creation.

## Additional moving-wall protocol

With the static controls passing, take the first finite-interval test
in [the probe plan](probe_thermodynamics_and_kinetics.md#wall-area-from-the-change-in-habitable-volume).
Use the hash-checked [regular tetrahedron input](../../docs/content/benchlab/synthetic/regular_tetrahedron/artifacts/regular_tetrahedron_v1/input.json)
and its explicit atom radii. Preserve the received binary geometry,
including the exact squared half edge $d^2$. Use 0.70 through 1.20 Å
in steps of 0.10 Å. All six radii have a single wet component.
Require one hull opening before first pair contact and four after it.
Independently compare the sector area per atom and the loss of available
volume with analytic formulas below. Keep the 1e-12 nm² and 1e-12 nm³
limits on the static quantities. Require both loss residuals against
the analytic change and the integrated measured area to contain zero
within 1e-12 nm³ total width. Test 0.70–0.90, 1.00–1.20 and 0.70–1.20 Å.

For an expanded radius $s$, the center-wall area per vertex is

$$W(s)=\Omega s^2-3\theta s(s-d)_+,$$

where $\theta=\arccos(1/3)$ is the internal dihedral angle and
$\Omega=3\theta-\pi$. After first overlap each adjacent sphere
removes a cap of height $u=(s-d)_+$, clipped to azimuth $\theta$
around the edge. The caps are disjoint for $s<2d/\sqrt{3}$. The
occupied volume per vertex, assigned by nearest center, is the
sector less three clipped caps,

$$B(s)=\Omega s^3/3-3\theta u^2(s-u/3)/2.$$

Integrate the measured areas as two quadratics through three samples
each. Split exactly at $d$, including the short unsampled interval
between the third and fourth probe. Keep interpolation weights signed
and propagate their intervals. Compare with the difference in public
center volumes on the fixed hull and with $4[B(s_2)-B(s_1)]$. This
control covers splitting of the exterior opening. Sealing of the void
and the disappearance of all free centers require separate checks.

## Implementation and geometric decisions

The [public query](../../topomt/dfnd/wall_areas.py) takes a registered
parent. The [worked example](../../docs/content/user/reading_topography.md#which-atoms-form-each-pocket-wall)
uses the two gates. `atoms` contains one record per original source ID
with a two-dimensional patch. The records in `regions` retain the same
IDs, the original tetrahedron vertices and the DFN
witness. A local region can have an empty table. Each level carries
both `wall` and `contact` with status, area and outward interval in nm².
A wall patch on the sphere of radius $\rho$ maps radially to its atom
of radius $R$. Multiply its area by $(R/\rho)^2$ before summing.
Read [the physical interpretation](limiting_contacts.md#definition-and-units)
before using these numbers to select atoms. In particular an absent
entry cannot distinguish isolation, curve contact or exclusion.

Reuse the [volume partition](../../topomt/dfnd/core/region_volume.py)
with its strict region and incident patch witnesses. Verify every
sibling before retaining the parent. Use the same exact sixfold
volume check on each original tetrahedron. Distinct atomic centers,
unique source IDs and positive expanded radii are required. Restrict
each contribution to a full-dimensional power cell. A plane can
intersect a sphere in at most a circle. Cell boundaries therefore
contribute zero spherical area. This also explains why lower-dimensional
ties need a separate contact test.

The [wall integrator](../../topomt/dfnd/core/region_walls.py) needs
a strict free vertex and a strictly blocked point in that cell. Test
the minimum distance to the atom center using the center, vertices,
projections onto facet interiors and closest points on edges. Equality
alone gives zero area. When both signs exist, use a small open ball
of strictly blocked interior points. For each free vertex, segments to
this ball stay inside the convex power cell. They approach a spherical
patch through the vertex's own free region and span a positive solid
angle. Conversely any free point inside the cell connects to a free
vertex by maximizing its radial linear functional. Every local region
with a wall patch is therefore represented. This sign test makes the
area support independent of any numerical area cutoff.

Use the [wall flux identity](opening_shape.md#measuring-the-curved-boundary)
on each cell. Combine the edge terms for $hS-3V$ before dividing by
$\rho$. The linear terms cancel. With the [volume edge coordinates](feature_center_volume.md#implementation-and-arithmetic),
let $h$ be the signed facet height, $a$ the squared edge length,
$d_2$ the squared distance in the plane from the projected site to
the edge line, and $q$ the squared dot product of the edge with the
endpoint relative to the site. Put $t=q/(a d_2)$. The primitive is

$$
P(q)=\rho\min(|h|,\rho)\arctan\sqrt{t}
     -\rho^2\arctan\sqrt{\frac{t h^2}{h^2+d_2+q/a}} .
$$

Zero height or zero projected distance gives zero flux. Reuse the
oriented endpoint signs, radial cuts and 192-bit outward arithmetic
from the volume calculation. Accumulate signed contributions before
intersecting each site-region bound with nonnegative area. A nonpositive
upper endpoint on a proven patch fails the measurement. A lower endpoint
reaching zero or excessive width gives `unresolved`. All reductions
precede outward conversion. A parent can have a bounded total even
when a very small contribution has insufficient precision.

## Results

The [static tests](../../tests/test_feature_wall_areas.py) matched
both surfaces on each PDB control with both graph backends. Each
1.4 Å pocket in the gates has 13.491480 Å² of wall and 4.057271 Å²
of limiting atomic contact. At 1.0 Å the single parent has 29.204489 Å²
and 11.577637 Å². All seven archived parents matched the signed flux
reference per atom on Python graphs. The analytic disjoint sectors,
the collinear belt and the remote tip controls passed, including
the small patch $2^{-24}$ before the tip threshold in the original
dimensionless parameter. No public contact dimension or automatic
lining selection follows.

The [finite-interval test](../../tests/test_feature_moving_wall.py)
uses the full precision fixture. Keep the rounded PDB measurements
above separate.

| Probe (Å) | Free volume (Å³) | Center wall (Å²) | Physical openings |
| ---: | ---: | ---: | ---: |
| 0.70 | 7.384027 | 12.701620 | 1 |
| 0.80 | 6.060206 | 13.782140 | 1 |
| 0.90 | 4.626128 | 14.906763 | 1 |
| 1.00 | 3.126930 | 14.081334 | 4 |
| 1.10 | 1.866554 | 11.084281 | 4 |
| 1.20 | 0.918451 | 7.835901 | 4 |

The available volume decreases throughout. The area starts decreasing
after adjacent spheres overlap. Each of the six loss residuals contained
zero with width below $2.3\times10^{-18}$ nm³. The analytic cap check
is independent of the power-cell integral. The native volume and wall
queries share a partition, so their mutual agreement alone would be a
weaker check. The loss of exterior access at a larger radius lies
outside the two quadratic pieces used here.

## Cost of the optional query

Single observations on Ixtlilton, Xeon E5-2630 v4, Python 3.14.10,
MolI_dev@3.14. Use the locked offline Rust companion to build each
network. Use `_result` from the [contact tests](../../tests/test_feature_face_contacts.py)
with `min_size=0` for the two PDBs, and `study.receive` from
[opening shape](../../devtools/benchlab/opening_shape.py) for the
archived tube and groove. In order below, time one call per input on
the first registered parent using process and elapsed clocks. Exclude
graph construction. Both backends use the same Python area integrator.

| Case and probe (Å) | Regions | Sites | Site-region pairs | CPU (ms) | Elapsed (ms) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Gates 1.0 | 4 | 6 | 16 | 86.96 | 86.60 |
| Gates 1.4 | 3 | 4 | 10 | 51.00 | 51.02 |
| Tetrahedron 1.2 | 1 | 4 | 4 | 15.00 | 15.60 |
| Tetrahedron 1.4 | 1 | 4 | 4 | 18.00 | 17.83 |
| Dense tube 1.4 | 43 | 73 | 364 | 12020.14 | 12021.27 |
| Groove 1.4 | 64 | 60 | 353 | 5086.73 | 5087.03 |

The entire run including input preparation and networks used 24.29 s
elapsed and 317152 KiB peak RSS. These observations give a local cost
estimate. The tube took longer despite having fewer regions than the
groove. Keep the measurement opt-in. Neither throughput on proteins
nor the fraction of time attributable to each kernel is established.

## Reproduction

The following serial source checks passed 36, 6, 34, 49 and 18 tests
respectively with the companion available. The second group covers
all six profiles omitted from the first.

```bash
python -m pytest --noconftest --receptor=llm tests/test_feature_wall_areas.py -k 'not original_wall_by_atom_and_feature' tests/test_feature_moving_wall.py tests/test_reading_topography.py tests/test_dfnd_documentation.py
python -m pytest --noconftest --receptor=llm tests/test_feature_wall_areas.py::test_original_wall_by_atom_and_feature
python -m pytest --noconftest --receptor=llm tests/test_feature_center_volume.py tests/test_feature_centroid.py
python -m pytest --noconftest --receptor=llm tests/test_feature_opening_areas.py tests/test_exposed_walls.py tests/test_limiting_contacts.py
python -m pytest --noconftest --receptor=llm tests/test_comparative_findings.py tests/test_reporting_protocol.py tests/test_public_projection_audit.py
```

Targeted mypy and serial offline Sphinx HTML with warnings as errors
passed. Notebook execution was off. Defer the full suite, installed
artifact and platform matrix to the regular checkpoint.
