# DFND and the independent reference on the two tubes

We asked two questions. Does the probe fit through either tube when the
clearance is checked against every atom? What can we infer about the paths
and features that DFND reports on those same inputs?

We ran fresh DFND for all three probes on the
[narrow tube](straight_tube_narrow_dense/index.md) and the
[wide tube](straight_tube_wide_sparse/index.md). The rounded PDB supplies
topology. DFND receives the stored full-precision coordinates directly in
nanometers, retaining the original query settings. The independent verifier
uses the exact binary values of DFND's received centers, assigned vdW radii
and probe, with the closed convex hull of those centers as its observation
domain. The radii differ at the binary64 level from the supplied-radius
references. Each received model is therefore recorded separately.

The saved cell partitions serve as proposals. Every power inequality is
compared exactly on the two inputs, and the target proof recomputes strict
free vertices, edges, region connectivity and boundary incidence. A fresh
checker also integrates the target volume and checks the original precision
request for the total and every region. Source identity, volume definition
and exact bounds are retained in the comparison artifacts.

## Reading the comparison

- A **region** consists of connected positions where the probe center has
  strict clearance from all atoms. A **hull patch** is a connected opening
  on the specified boundary. A checked path connects the two openings in each
  positive control.
- DFND's **wet groups** and public **Mouth** objects describe the local
  graph and its links. Their counts describe separate observables.
  An unavailable physical count is shown as unknown.
- The **selected centerline** is the sequence of points returned by the
  native graph routine. We check segment clearance and exact hull containment
  separately, and retain the existing native collision-validation flag.
  A clear interior polyline establishes clearance along those segments.
  Its attachment to each end needs its own evidence.
- A free point inside a group's tetrahedra proves that their union
  contains some free space. A complete cover can prove the union empty.
  An unresolved union has neither kind of evidence in this comparison.

The control is the strict free set within the finite center hull. The
calculation does not classify the unbounded exterior.

## Six retained profiles

The reference returns one connected free region with a checked path between
two hull patches at each of the four smaller probes. It certifies exact
zero free volume for the two largest probes. The four positive volumes
below are rounded for display. The original precision request passes for
the total and each region in all six profiles.

| Tube and probe | Reference regions / hull patches | Reference volume (nm³) | DFND wet groups | DFND physical patch count | Selected DFND centerline clearance |
| --- | ---: | ---: | ---: | --- | --- |
| Narrow, 1.2 Å | 1 / 2 | 0.0153698025 | 2 | Unknown · work budget | All segments clear of atoms |
| Narrow, 1.4 Å | 1 / 2 | 0.0046673315 | 2 | Unknown · work budget | Five segments blocked inside the hull |
| Narrow, 2.5 Å | 0 / 0 | 0 exactly | 3 | Unknown · work budget | No Channel centerline |
| Wide, 1.4 Å | 1 / 2 | 0.5493622459 | 6 | 2 · both Channel contacts resolved | All segments clear of atoms |
| Wide, 2.5 Å | 1 / 2 | 0.1946383914 | 9 | Unknown · numerical ordering | All segments clear of atoms |
| Wide, 5.0 Å | 0 / 0 | 0 exactly | 1 | Unknown · work budget | No Channel centerline |

DFND reports one `Channel` in each of the four positive profiles and none
in the two exclusion controls. An exactly located free resident point
lies in each of those Channel carriers. The independent paths prove that
the physical passages exist. The fifteen other wet groups in the positive
profiles remain unresolved at carrier scope. The comparison retains them
as local observations.

All four selected native centerlines have one vertex outside the exact
hull by less than `3e-16 nm`, measured as the maximum perpendicular excess
over a violated hull plane. The exact containment test records those
vertices without snapping. Three centerlines are clear of every expanded
ball along all their segments. The narrow 1.4 Å centerline has five blocked
segments with endpoints inside the hull. This steric failure is separate
from endpoint roundoff. The validator supplies a separate clear bent path
for the same model and probe.

The narrow 2.5 Å profile still reports `OpenConcavity`, `Groove` and two
`Mouth` objects. The wide 5 Å profile still reports `OpenConcavity` and one
`Mouth`. The full exclusion proof covers every tetrahedron in the four
wet groups of these controls, including the narrow connector-only group.
This makes the physical qualification of the promoted local objects an
explicit review question. The checked volume describes the complete
probe-center free set, so it should be compared with a physical volume
defined on that same set.

## What to inspect in BenchLab

The channel detection and exclusion controls give a reproducible baseline
for manual inspection. For a positive case, inspect the Channel, its
Mouth links, the physical boundary status and the selected centerline
individually. Use the bent reference path for the narrow 1.4 Å control
to see why a channel can exist while the selected centerline collides.
For an exclusion control, inspect which native features still appear
and how clearly the interface communicates their local meaning.

The public physical qualification remains open in
[Forgejo #136](https://git.uibcdf.org/MolI/topomt/issues/136).
[Forgejo #135](https://git.uibcdf.org/MolI/topomt/issues/135) owns physical
boundary work limits, and [Forgejo #139](https://git.uibcdf.org/MolI/topomt/issues/139)
owns the wide-tube numerical boundary ambiguity.

Download the {download}`complete comparison capsule <artifacts/tube_reference_comparison_v1/receiving.zip>`
and the {download}`profile summary <artifacts/tube_reference_comparison_v1/summary.json>`.
The capsule includes the six exact received models and certificates,
public observations with support and relation records, exact point and
path checks, source identities, replay scripts and resource receipts.

```{toctree}
:hidden:

Evidence and reproduction <artifacts/tube_reference_comparison_v1/README>
```
