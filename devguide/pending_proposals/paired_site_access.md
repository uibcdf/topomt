---
summary: Separate partner occlusion from a changed receptor gate at a mapped probe center.
issue: https://git.uibcdf.org/MolI/topomt/issues/204
status: partial
opened: 2026-12-26
closed:
severity: medium
verification: measured
area: [dfnd, benchlab, validation]
guard:
normative:
blocked_by: []
supersedes: []
---

# Can the partner alone prevent escape from this site?

## What

The [tested example](../../devtools/benchlab/paired_access.py) uses existing
public operations. Hold one mapped center and one structure fixed. Build
DFND twice from the original MolSysMT system, first selecting the receptor
alone, then adding the specified assembly copies. Deleting points from a
computed graph would leave the wrong tessellation. Use the same probe and
require identical receptor coordinates and radii by source index. Test one
radius per pair so that every feature and wall belongs to its own capture.

## How

For each selection and frame use the following public calls. The
[regression](../../devtools/tests/test_paired_access.py) builds its own
MolSysMT input, original index map and unit-bearing center.

```python
import molsysmt as msm
import topomt as tpm
from topomt import pyunitwizard as puw

def read_site(system, indices, frame, center_nm, probe_angstrom):
    topo = tpm.get_topography(
        system, selection=msm.select(system, selection=indices),
        structure_indices=frame, method='dfnd', hydrogen_policy='include',
        probe_radius=puw.quantity(probe_angstrom, 'angstroms'),
        connectivity_policy='shared_faces', dry_adjacency='positive_area',
        min_size=0, workers=1, backend='python',
    )
    profile = topo.get_probe_access_profile(
        puw.quantity(center_nm, 'nm'), backend='python'
    )
    sample, = profile['samples']
    wall = None
    if sample['feature_id'] is not None:
        wall = topo.get_feature_atom_contacts(sample['feature_id'])
    return profile, wall
```

The selection already excludes hydrogens. Keep the input map, mesh and
result keys, structure, probe, exact received position, signed fit interval,
point membership, opening support and source attribution. Map opening and
positive-area wall atoms separately to (assembly copy, atom identity).
Within-copy labels in the fixture are group IDs because it has one carbon
per group. A protein needs full atom keys.

Only compare free, interior centers with assigned access in both views.
An empty opening map means enclosure. A null map means that this
assignment is unavailable. Excluded centers retain contact or overlap.
Missing positions, ambiguous matches, failed queries, outside points and
unresolved region ownership have distinct evidence. Preserve the surviving
view. Unexpected input inconsistencies stop the comparison.

Each view uses its own convex hull. A free point on a hull face can move
outward along a supporting normal without reducing its distance to any
selected center. Conversely, escape to infinity from an interior point must
cross that hull. This explains why the **existence** of an exit can be
compared on complete, finite, nonperiodic inputs even when the opening
triangles change. It does not make the openings equivalent. Adding excluded
balls cannot restore a lost path at fixed receptor geometry. Investigate
any apparent reversal before interpreting the pair.

## Why

The chamber has a carbon apex 320 pm above the origin and a three-carbon
rim at −70 pm. The near partner is at −340 pm on the axis. At 1.4 Å the
expanded radius is 310 pm to within 0.001 pm. The origin is free in all
four views.

| Receptor gate | Receptor only | With near partner | Interpretation |
| --- | --- | --- | --- |
| Wide | Open through A1, A2 and A3 | Enclosed with B1 on the wall | Direct occlusion at identical receptor coordinates |
| Narrow | Enclosed | Enclosed without B1 on the wall | The receptor alone suffices for closure. A second obstruction may be masked. |

On the wide rim every vertex clears the negative axial ray. With the near
partner present, every triangular face of the bipyramid has circumradius
below the expanded radius. For any point of a triangle, the barycentric
mean of its squared distances to the vertices equals the squared
circumradius minus the squared distance to the circumcenter. Some expanded
atom therefore covers the point. The narrow rim also covers the whole
section at −20 pm, 50 pm above its plane, before the first possible touch
of B1 at about −30 pm. The test checks these inequalities with rational
arithmetic on the specified coordinates.

## What was refuted

* The same local fit limit of 1.5 Å accompanies both wide-gate decisions.
  Fit does not determine access. At a 1.0 Å probe both wide views are open.
* Moving B1 to −1200 pm preserves access while changing opening support.
  A free path follows the negative axis to −500 pm and then moves sideways.
  B1 even contributes to the full wall. Wall overlap alone cannot establish
  obstruction. At −280 pm the partner excludes the center itself.
* In a second fixture two opposing walls form an open cleft around the
  origin. Removing one half leaves the point outside the receptor hull.
  Keep both participants on the joint finding. There is no comparable
  interior site in A at this point. This is a geometric description,
  independent of any catalogue subtype.

## Scope and exclusions

Use the supplied positions on [#154](https://git.uibcdf.org/MolI/topomt/issues/154)
parent edges. In `[-1, 0, 0, 2, 1]` compare 0→1, 0→2, 2→3 and 1→4.
Swapping siblings and carrying their identities preserves all four edges.
The last child lacks a mapped position and keeps an unknown comparison.
Frame order supplies no time axis. A site with an excluded center may
have other free positions. Component splits, wall matching and the exact
limiting throat require additional evidence.

### Procedure for the proposed 3PGF case

1. Reuse the [ElastNetMT input](https://git.uibcdf.org/MolI/elastnetmt/issues/10)
   with SHA-256 `6ceaf66481bccd5d820f14ea74146532b4f3329843df43cdf84e525b0e3ffa80`,
   structure 0, identity assembly, observed heavy atoms, blank/A alternatives,
   no solvent or additives. Verify the archive chain and assembly-copy map
   in MolSysMT. Retain D as the source for mapping the sugar site.
2. Lock the 63 A atoms within 4.5 Å of either sugar unit before removing D.
   Predeclare the center and its transfer rule, for example the position
   of one uniquely mapped ring atom from D carried by a fit on those
   receptor atoms. Retain the reference atom key, alignment residual,
   candidates and uncertainty. Use the identical transferred position
   in both views of each structure. Do not pick a center by its outcome.
3. Exclude D from both runs. Use the full A and A+B+C selections, the
   same MolSysMT van der Waals radii on A, and repeat at 1.4 and 1.0 Å.
   Verify each received coordinate, radius and index. Save the reachable
   openings even when they lie outside the 63-atom mapping set.
4. Count each matched site at most once per structure and radius. Keep
   branch parents and rejected matches. A receptor extracted from a bound
   structure is a geometric control. Experimental apo provenance and
   mechanical effects require separate observations.

## Acceptance criteria

On 26 December 2026 the paired controls, public probe profiles and
captured inputs passed 44 tests on Ixtlilton in `MolI_dev@3.14`
(one CPU, 35.23 s pytest, 409504 KiB peak RSS). The controls include
rigid motion with source reordering, two copies, a deliberate query
failure and rejection of a shifted receptor. Reproduce with

```bash
python -m pytest --receptor=llm devtools/tests/test_paired_access.py tests/test_probe_access_profile.py tests/test_dfnd_input_context.py
```

The synthetic example is ready for the consumer. Keep #204 open for
agreement on the molecular anchor and receipt of the paired uncut
observations after synthetic qualification. The 3PGF outcome is unknown.
