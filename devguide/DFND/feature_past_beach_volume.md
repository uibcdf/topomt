# The past-beach volume of one wet feature

**18 December 2026 · Step 2c · [#180](https://git.uibcdf.org/MolI/topomt/issues/180)
and [#37](https://git.uibcdf.org/MolI/topomt/issues/37).** Baseline
`248c8aa0`. Extend the [single target](feature_dry_sweep.md) to all
full-dimensional dry cells in the same captured result.

## Acceptance protocol

* Hold the positive-radius `shared_faces` query, finite wet component,
  source atoms and original mesh fixed. Verify the mesh partition,
  membership in exactly one dry bank and exclusion of free centers in
  every dry target. Include a cell once even with several shores or
  none. Reuse source partitions and bound the union within each cell.
* Require exact zero for empty support, a contribution of at least
  5/432 nm³ across the sealed edge, one target behind both shores in
  the asymmetric control and separate contributions for split carriers.
  Check intervals against the [small controls](sweep_refinement.md#sum-over-dry-cells).
  Require honest budget exhaustion, conservative rounding, checked units,
  attribution and Python and Rust graph compatibility.
* Then compare with the [frozen passage survey](passage_sweep.md) by
  mesh row and atom quadruplet. Check every interval for compatibility,
  all 1,106 reach decisions, both subtotals and the total. Require the
  archived aggregate width criterion, 38 reached cells without a shore
  and 33 excluded cells with one. Keep signs separate from precision.
  Stop for discussion on a scientific discrepancy. No changes to
  detection, connections, promotion or atomic roles.
* Run a single process at idle priority on one CPU with single-threaded
  numerical libraries, 4 GiB address space and bounded elapsed and
  CPU time on Ixtlilton. Check pressure before each longer replay.
  Use disposable scratch and the active MolI development environment.

## Partition and ownership

The [public reader](../../topomt/dfnd/past_beach.py) uses
`topo.get_feature_past_beach_volume(feature_id)`. For the finite
center component $C$ it computes the [past-beach sum](passage_sweep.md#what-we-measured).
The ocean supplies no centers. All sources belong to the selected
parent, even when a wet tetrahedron supports more than one parent.
Its current ID, source region map, mesh and result keys and original
scientific attribution accompany the result. Credit component
analysis once per call. Detection does no integration.

The [contact inventory](../../topomt/dfnd/face_contacts.py) checks
every full-dimensional carrier and its source atoms before filtering
by parent. Opposite interior faces cancel in pairs. For a mismatch
of diagonals the [seam construction](../../topomt/dfnd/core/mesh_seams.py)
certifies the same cancellation on a common subdivision. Each remaining
exterior face supports the convex hull of all sites.

These conditions make the number of superposed tetrahedron interiors
constant almost everywhere inside the hull. Join two generic interior
points by a path in the convex interior that avoids edges, vertices
and intersections of noncoplanar faces. Every transverse crossing of
an interior face loses as many cells as it gains. A change of coverage
across an exterior face is impossible along this path. To determine
the constant, take the centroid of the first solid tetrahedron and
require it to lie outside every other **closed** solid cell. Use
integer plane tests on four times the centroid. The resulting open
neighborhood has multiplicity one. Any overlap of interiors or gap
in the hull interior would contain an open set of a different
multiplicity. This extra linear scan depends on the **full** prior
face check. In isolation a single witness would be insufficient.

This gives an alternative check to the study's exact pairwise
separation and hull volume comparison. Recheck the complete partition
of dry IDs into banks and the absence of center regions in every dry
target. Flat mesh rows do not contribute. Preserve the union on each
target once. The subtotals use the presence of a shore **with this
parent**. A remote center can reach a cell of either class.

## Work and precision

Build the [center enclosures](feature_dry_sweep.md#numerical-checks)
once per eligible power cell and owner. Cull distant targets by sorted
box endpoints and conservative box and supporting-plane gaps. The
projected box test includes the two-step rounding allowance. The
selector never restricts sources by graph distance or shore incidence.
Pool their enclosures in a single group for the union. A separate
single-cell query retains groups for the overlap analysis. Different
partitions and budgets can give compatible but unequal intervals.

The initial depth is the smaller of 3 and `depth`. Sum exact dyadic
leaf contributions scaled by rational cell volumes before rounding
the total outwards. Prioritize cells by decreasing remaining width,
breaking ties by mesh ID. Increase the chosen depth by up to three
levels until it reaches the cap. Intersect each new interval with
the previous one. Fail on disjoint bounds.

Use the [passage stopping rule](passage_sweep.md#checks-refinement-and-stopping)
by default. For a dry support of volume $V_D$, lower public bound $L$
and probe radius $p$, the full width target in nm³ is

$$
\min(V_D/100, L/10, 4\pi_- p^3/3).
$$

Use the lower endpoint of four times the existing interval for
$\arctan(1)$ and round the target down. Compare with the public
outward endpoints at every step. A volume quantity in `max_width`
replaces this target. An exact value or a satisfied explicit request
with positive lower bound gives a point value. Keep the interval
when the sum is unresolved.

After the sum succeeds, prioritize only cells whose interval still
straddles the decision between zero and positive sweep. Both phases
share `max_steps` (default 250). The initial survey consumes no steps.
Cell reach is separate from a requested width on the sum. Inspect
`undecided` even when `union['status']` is bounded. No inference
about a minimum biological effect follows from a tiny positive bound.

## Results on the two passages

The [tests](../../tests/test_feature_past_beach_volume.py) recapture
the original Python graphs at positive-area dry adjacency. They check
the model and archive digests, probe, parent, total dry volume and
all source quadruplets. Every cell decision agrees with the archived
study, each cell interval intersects its reference, and both subtotals
and the sum agree within their bounds. The tests use the saved
independent evidence. They do not generate new validator certificates.

| Quantity | Surface groove, 2.2 Å | Narrow tube, 1.4 Å |
| --- | ---: | ---: |
| Dry cells | 704 | 402 |
| Reached / excluded / undecided | 44 / 660 / 0 | 56 / 346 / 0 |
| Reached without a shore | 23 | 15 |
| Excluded with a shore | 16 | 17 |
| Sweep in dry cells (Å³) | [163.1402, 178.9738] | [39.8404, 43.5677] |
| In cells with a shore (Å³) | [116.9171, 126.4221] | [34.4105, 37.3724] |
| In cells without a shore (Å³) | [46.2230, 52.5517] | [5.4298, 6.1954] |
| Refinements for width / additional for reach | 78 / 4 | 98 / 3 |
| Public call, elapsed / CPU (s) | 74.34 / 73.83 | 164.02 / 162.98 |
| Process peak including preparation (KiB) | 337248 | 327544 |

Intervals are rounded outward. Timings are individual observations
on one idle-priority CPU after capture. The measured calls include
validation of dry support and the return of all rows. They do not
predict the cost of detection, a larger system or a trajectory.
Keep the integration optional. A future optimization can reuse the
proven target subdivisions across depth increments if it retains
the same enclosures and honest budget accounting.

## Reproduction and scope

With the offline locked Rust companion, 138 selected tests passed in
six serial groups (34, 1, 1, 31, 35 and 36). These include the small
synthetic controls, distinct parents on shared carriers, crossed
diagonals, a duplicate covering, budget exhaustion and inconsistent
interval rejection. The public reader page runs from the groove PDB.
For the two full passage replays allow up to 300 CPU seconds and 350 s
elapsed each. Other commands used limits of 120 CPU seconds and 135 s
elapsed. Apply the resource limits and single-thread policy above.

```bash
python -m pytest --noconftest --receptor=llm tests/test_feature_past_beach_volume.py tests/test_feature_dry_sweep.py tests/test_passage_sweep.py tests/test_swept_component.py -k 'not frozen and not refined'
python -m pytest --noconftest --receptor=llm -s tests/test_feature_past_beach_volume.py -k 'frozen and groove'
python -m pytest --noconftest --receptor=llm -s tests/test_feature_past_beach_volume.py -k 'frozen and tube'
python -m pytest --noconftest --receptor=llm tests/test_reading_topography.py tests/test_feature_face_contacts.py tests/test_feature_depth_profile.py
python -m pytest --noconftest --receptor=llm tests/test_passage_sweep.py tests/test_dfnd_contact_controls.py tests/test_dfnd_shared_faces.py tests/test_feature_shore_areas.py -k 'complete_passage or diagonal or tilings or missing_interior_face or test_feature_shore_areas'
python -m pytest --noconftest --receptor=llm tests/test_comparative_findings.py tests/test_reporting_protocol.py tests/test_public_projection_audit.py tests/test_dfnd_documentation.py tests/test_center_volume_balance.py
```

Ruff, the Topography typing contract, targeted mypy and serial Sphinx
HTML with warnings as errors passed. The temporary build directory
holds the offline companion, type cache, site and temporary links to
missing documentation packages from the local Python 3.14
`topomt-dev` environment. Retire it after the site check. The regular
validation checkpoint retains full-suite, notebook execution, installed
artifact and platform checks.

Continue [step 2c](wet_feature_delivery.md#2c-measure-body-reach-on-demand)
with the full sweep inside the hull. Use `separated_gates` first.
Shared body volume in a wet cell can exist even when past-beach is
zero. Check the predicted overlap and separation on the received model
before considering an aggregate over independent parents.
