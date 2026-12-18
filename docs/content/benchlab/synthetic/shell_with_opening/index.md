# Shell with an opening

With the [strict depth query](../../../user/reading_topography.md#how-deep-is-a-pocket-and-what-if-there-is-no-exit)
at 1.4 Å the pocket has 22 local regions and one registered mouth.
Four regions tie at a greatest depth of eight interior crossings.
Closing the shell leaves the enclosed void with undefined depth.

The [three-pocket comparison](../blind_well_d6_r6/escape.md) keeps this
shell fixed and increases the probe. The origin loses its exit near
2.01 Å and can still accommodate a sphere approaching 4.168 Å.

Does removing a cap open a path through the same atomic wall? This exact
66-atom subset preserves its parent coordinates, radii and source atom identities.

The [joint six-case review](../six_case_review.md) adds current source receiving
while preserving the parent/child references and original notebook outputs.

**Start here:** [current public study v2](public_topography_v2.ipynb), then use
[the system](system.ipynb) and [original DFND study](dfnd.ipynb) for their
frozen predictions and dated observations.

```{figure} artifacts/shell_with_opening_v1/system_geometry.png
:alt: Atomic-ball geometry of the unchanged shell with opening input.
:width: 75%

The frozen atomic-ball input; full-precision quantities, source mapping and
probe-specific reference statements are retained in the system stage.
```

## Current observations

The {ref}`complete reference inventory <complete-topology-across-the-six-original-systems-2026-11-15-utc>`
now certifies exactly one free region at 1.4 Å (one hull patch), one enclosed
region at 3 Å and none at 5 Å. This adds a global inventory to the original
named-origin references; requested region-volume precision is separate.

| Question / probe | Independent expectation | Native / public observation | Current conclusion / owner |
| --- | --- | --- | --- |
| Access and localization, 1.4 Å | One connected hull patch and an origin-to-exterior ray. | One `Pocket`, one `Mouth` on the certified face. | Count/location qualified; physical support [#151](https://github.com/uibcdf/topomt/issues/151); aperture area and global bottleneck unavailable. |
| Enclosure, 3 Å | Free origin and covered hull. | `Void`, no exterior link / `Mouth`. | Enclosure qualified; tighter transition/path scope [#76](https://github.com/uibcdf/topomt/issues/76). |
| Exclusion, 5 Å | No free center in the finite hull. | No resident wet component or public feature. | Empty resident result; [domain-aware volume comparison](../volume_measurements.md) preserves the parent hull separately. |

The [public support and robustness continuation](../public_support_and_robustness.md)
recovers resident/connector supports, dry banks, coast relations, depth context
and source identities on this same input. Its availability table separates native
proxies, physical certificates and broader public/interface work.

The later [origin-access bracket](../origin_access_brackets.md) narrows the
access-to-enclosure transition to 2.009745–2.014745 Å. Independent full-path and
complete-cover certificates agree with actual public DFND at both endpoints;
an exact maximum bottleneck remains unavailable.

In the BenchLab point-location test, both the Python and Rust strict DFNs
recover the three outcomes above and both endpoints of that bracket. The 1.4 Å
opening lies on the triangle formed by parent atoms 6, 7 and 8. At 3 Å the
origin belongs to a free component with zero openings. At 5 Å a probe
centered there overlaps the atomic balls. The molecular reader's carbon
radius is one binary64 step larger in nm than the reference value. Both
models give the same decisions at these five tested radii.

## How long does the center stay enclosed?

The [fixed-position query](../../../dfnd/scale_and_dynamics.md#escape-from-one-fixed-position)
follows the origin in the 66-atom opened shell. Each row uses the same
atomic coordinates and radii. The two intermediate radii below are rounded
for display. The test uses the full values in the
{download}`verification record <artifacts/access_bracket_v2/verification.json>`.

| Probe radius (Å) | Fit at the origin | Exit from the origin | Public parent |
| ---: | --- | --- | --- |
| 1.4 | Free | One opening | Pocket |
| 2.009745 | Free | One opening | Pocket |
| 2.014745 | Free | Enclosed | Void |
| 3 | Free | Enclosed | Void |
| 5 | Overlap | Inapplicable | None |

The last open and first enclosed samples bracket the loss of access
within 0.005 Å. The clearance at the origin is about 4.16806 Å.
Between the first enclosed sample and the lower bound on that clearance,
the center stays free and enclosed. The calculation uses the molecular
reader's radii. The independent path and cover apply to the original
reference model.

## How much space gains an exit?

At 3 Å the shell contains **9.8284 Å³** where the probe center fits. All of
it is enclosed. At 1.4 Å the mouth leads to **119.9340 Å³**. Of that volume,
**110.1056 Å³** became habitable as the probe shrank. The other **9.8284 Å³**
already accommodated the larger probe and gained a way out. At 5 Å the
habitable volume is zero.

Taking the center of the chamber as the destination changes the answer. All
9.8284 Å³ already communicated with that point at 3 Å. The
[volume notebook](access_volumes.ipynb) follows the same branch under both
choices of destination, shows how much each half of the shell contributes,
and checks why more than 9.82 Å³ stay enclosed **at every radius from 2.02
to 2.99 Å**. It uses the full-precision reference atoms and the fixed center
hull for every measurement.

```{figure} artifacts/access_volumes_v1/accessible_volume_curve.png
:alt: Probe-center volume versus probe radius in the whole shell, with a close-up at 2.00 and 2.02 angstroms. The externally reachable volume vanishes while the interior still fits the probe.
:width: 95%

The filled circles measure volume reachable from a mouth. The open circles
include every position where the probe fits. The pale green rectangles give
the possible range of reachable volume between measurements. Increasing the
probe from 2.00 to 2.02 Å takes the reachable volume from 57.5308 Å³ to
zero, while 55.9755 Å³ still accommodate the larger probe. Select either
half of the shell in the notebook to see its curve on the same radius axis.
```

## Reading the original studies

The [three-volume query](../../../user/reading_topography.md#how-much-space-can-the-probe-reach-from-outside)
recovers the full-hull values in the figure at all seven radii
on the archived ball model. For this comparison, use the original
coordinates and radii. The spatial half-hulls in the notebook use
the same exterior paths as the whole shell.

What changes when we remove six atoms from the [sampled closed shell](../closed_shell/index.md)?
This unit keeps the remaining **66 atomic balls**, their **1.7 Å** radii and
their parent atom identities unchanged. A strict **35° cap around +Y** defines
the deletion. The geometry is nonperiodic and no coordinates are regenerated.

**Volume continuation — 2026-11-10:** [matched independent and public measurements](../volume_measurements.md)
now distinguish carrier, bare empty and probe-center volumes, with conditional
intervals, convergence/error states and recoverable support. The #75 source
correction is `b7b5a60`; it does not make the fast local stencil an exact integral
or qualify every installed release. Earlier frozen notebook values keep their
original date/source. Wider model/support qualification remains #76.

| Stage | Question | Status |
| --- | --- | --- |
| [System and independent references](system.ipynb) | Does the deletion permit a continuous escape path, and which larger probes remain enclosed or excluded? | Executed in a fresh kernel without importing DFND; reference committed before native observation. |
| [DFND experiments](dfnd.ipynb) | How do raw supports, exterior contacts and public reporting change? | Executed in another fresh kernel; declared controls pass. |
| Original-method comparisons | How do eligible original tools describe the same declared atomic model? | Planned separately; no provider or server execution in these notebooks. |

```{toctree}
:maxdepth: 1

Current public study v2 <public_topography_v2>
system
dfnd
Public Topography receiving <topography>
Connected opening at 1.4 Å <opening_connectivity>
Chamber volume and access <access_volumes>
```

## Independent controls and native observations

| Input / probe | Independent evidence | Current DFND observation |
| --- | --- | --- |
| Closed parent / 1.4 Å | Its expanded vertex balls cover every hull triangle; the origin remains free and strictly inside. | Central `void`, 33 resident cells, no exterior link. |
| Opened child / 1.4 Å | The +Y ray has minimum all-atom clearance **1.819726 Å**, above the probe radius. A conservative cap bound also exceeds 1.4 Å. | Central `pocket`, 35 resident cells, one exterior-link cluster. |
| Opened child / 3 Å | The larger expanded balls cover the child hull boundary while the origin remains free. | Central `void`, nine resident cells, no exterior link. |
| Opened child / 5 Å | An enclosing-ball/convex-combination bound covers the whole finite hull with expanded atomic balls. | No resident wet component in the finite hull. |

Deleting the cap isolates a change in access at the **same 1.4 Å probe**.
The references establish origin access/enclosure and finite-hull exclusion,
rather than an exact global cavity count. The newer
[boundary-connectivity certificate](opening_connectivity.md) additionally
establishes one connected strict-clearance opening on the declared hull at
1.4 Å. A failed sufficient bound leaves other questions unresolved.

## Contact location and interpretation

At 1.4 Å, every unchanged parent hull triangle remains covered by its retained
vertex balls. Any genuine free exterior contact on the child hull must therefore
lie on a newly exposed triangle. DFND's single contact cluster uses parent atom
IDs **[6, 7, 8]** (zero-based), one of those new triangles. Its native gate
radius is **2.010131 Å**; its geometric triangle area is **16.148008 Å²**.
That area is not a measured free aperture area.

This agrees with the independent contact-location constraint. One deleted cap,
one continuous ray and one native cluster alone do not prove mouth cardinality;
the separate [connectivity study](opening_connectivity.md) now verifies one
free boundary patch using complete wall and convex-intersection certificates.
The result uses this explicit hull/probe convention. The 49-point sweep's native change between 2.0
and 2.1 Å is an observation, not an independently established exact physical
transition. Unresolved intervals remain visible in the report.

The constructor's public `atom_indices` mapping keeps the original parent atom
IDs in raw output; local array offsets remain separate. Parent and child
tetrahedron IDs cannot be equated after retriangulation. At `min_size=36`, the
reported child pocket disappears while its raw support and physical result key
remain unchanged. This reporting operation does not close the opening.

## Downloadable input and evidence

The {download}`quantity-aware input <artifacts/shell_with_opening_v1/input.json>`
contains full-precision coordinates, explicit radii, the cap rule and atom mapping.
The {download}`PDB exchange subset <artifacts/shell_with_opening_v1/input.pdb>`
retains the parent rows and serial/residue numbers 7–72. Its rounded coordinates
and dummy atom names do not encode the full JSON ball model or biological chemistry.

The {download}`protocol <artifacts/shell_with_opening_v1/protocol.json>` was
committed at `b6fe6e2`, and the
{download}`independent reference <artifacts/shell_with_opening_v1/system_reference.json>`
at `2ca133d`, before the first child DFND execution. The
{download}`native observations <artifacts/shell_with_opening_v1/dfnd_observations.json>`
retain source/software identities, dimensional measurements, raw/public counts,
mapped contacts, the sweep and reporting control. The
{download}`execution receipt <artifacts/shell_with_opening_v1/execution_receipt.json>`
records notebook/artifact hashes and bounded resource measurements.

Standalone figures: {download}`matched input geometry <artifacts/shell_with_opening_v1/system_geometry.png>`,
{download}`independent probe bounds <artifacts/shell_with_opening_v1/system_certificates.png>`,
{download}`native supports and contacts <artifacts/shell_with_opening_v1/dfnd_contacts.png>`
and {download}`native sweep <artifacts/shell_with_opening_v1/dfnd_sweep.png>`.
Ordinary notebook reruns display recomputed records without overwriting artifacts.
All parent scientific artifacts and notebook bytes remain unchanged.

## What follows

The original controls required no kernel change at their recorded source.
Later physical and numerical deliveries qualify separate hull patches, supported
paths and conditional volumes on these inputs. General native-path validity,
exact aperture areas, the full synthetic inventory and molecular characterization
retain their own gates under #76 and the relevant support/interface owners.
The [joint six-case review](../six_case_review.md) now includes both tubes and
the dumbbell, with explicit remaining scientific owners and correction order.
The [public receiving audit](topography.md) checks the actual `Pocket`, child
`Mouth`, `Void` and empty registry on this same atomic model.
Original-method comparisons can be added separately, after
reviewing each tool's input model and the observable being compared.

See the [current comparator disposition](../comparison_disposition.md) for retained
original results, unmatched observables and issue-owned eligibility work.

## Physical implementation and retained receiving

**Physical source increment — 2026-11-10:** the bounded DFND record now
computes separate hull patches and path-supported contacts. The independent
five-row panel gives tetrahedron 4/0/0 at 1.2/1.4/1.7 Å, closed shell zero at
0.2 Å and opened shell one at 1.4 Å. Native links, public classes and Mouth
promotion are preserved. The [method chapter](../../../dfnd/exterior_and_boundaries.md)
explains recovery and unresolved availability; wider path/geometry qualification
remains [#76](https://github.com/uibcdf/topomt/issues/76). Earlier versioned
reader outputs retain their source/date; they do not establish a present absence
of this capability. The fixing source is `4fc2353`.

Formal source receiving: {download}`protocol <artifacts/physical_refinement_v1/protocol.json>`
and {download}`complete physical observations <artifacts/physical_refinement_v1/observations.json>`.
These records are fixed-unit nm evidence with explicit schema, source context,
clipped support and attribution; they are not a saved Topography interchange API.

The [finite three-case acceptance](../three_case_disposition.md) records what
these controls establish and the explicit boundaries for the next study.
